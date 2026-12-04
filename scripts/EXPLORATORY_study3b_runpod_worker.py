#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3B — RUNPOD GPU WORKER (1x NVIDIA A100-SXM4-80GB).

Executes 572 real-human-ATC-patient CellGemma (google/cellgemma-e4b, pinned rev
6212145e0131d3744171739ea5232afc6aaa7c76) generations in native bfloat16 across
all 4 perturbation modalities (small molecules + drug combos, single/dual CRISPRi,
single/dual CRISPRa, cytokines).

Safeguards:
  - Pinned model revision & native bf16
  - _FiniteTripwire checks every decoding step for NaN / +Inf logits
  - Length-grouped batching (48 short / 32 medium / 24 long) with automatic
    halve-and-retry on CUDA OOM
  - Continuous CSV flush + fsync after every batch
  - Hard 32-minute wall-clock kill-switch to stay strictly below $1.50 budget cap
"""

from __future__ import annotations

import csv
import datetime
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

WORK = Path(os.environ.get("STUDY3B_WORK", "/workspace/study3b_job"))
PROMPTS_JSONL = WORK / "study3b_prompts.jsonl"
OUT_CSV = WORK / "study3b_cellgemma_raw_outputs.csv"
STATUS_JSON = WORK / "status.json"
SUMMARY_JSON = WORK / "study3b_worker_summary.json"
SHA_FILE = WORK / "study3b_cellgemma_raw_outputs.csv.sha256"

MODEL_ID = "google/cellgemma-e4b"
MODEL_REV = "6212145e0131d3744171739ea5232afc6aaa7c76"
MAX_NEW_TOKENS = 1024
TEMPERATURE = 0.7
TOP_K = 64
TOP_P = 0.95
MAX_WALL_SECONDS = 32 * 60  # Hard budget safety guard (< $1.20 at $2.19/hr)

BATCH_SIZES = {"short": 48, "medium": 32, "long": 24}

CSV_FIELDS = [
    "row_id", "patient_id", "hospital_cohort", "cond_id", "label",
    "modality", "decoder", "is_combo", "rep", "seed",
    "prompt_tokens", "new_tokens", "finished_eos", "finite_ok",
    "gen_seconds_batch", "batch_size", "peak_mem_gb",
    "n_up", "n_down", "raw_text", "utc_time", "error",
]


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def write_status(state: str, **extra: Any) -> None:
    payload = {"state": state, "utc": utc_now(), **extra}
    tmp = STATUS_JSON.with_suffix(".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    os.replace(tmp, STATUS_JSON)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def parse_signed(text: str) -> tuple[list[str], list[str]]:
    toks = text.split()
    up = [t[1:].upper() for t in toks if t.startswith("+") and len(t) > 1]
    dn = [t[1:].upper() for t in toks if t.startswith("-") and len(t) > 1]
    return up, dn


def ensure_deps() -> str:
    write_status("INSTALLING_DEPS")
    need = False
    try:
        import transformers
        if transformers.__version__ != "5.25.0":
            need = True
    except Exception:
        need = True
    if need:
        subprocess.run(
            [sys.executable, "-m", "pip", "install", "-q", "--no-cache-dir", "transformers==5.25.0", "accelerate", "huggingface_hub"],
            check=True,
        )
    import torch
    import transformers
    return f"transformers {transformers.__version__}; torch {torch.__version__}"


def main() -> None:
    t_start = time.time()
    WORK.mkdir(parents=True, exist_ok=True)
    os.environ["HF_HOME"] = "/tmp/hf_cache"
    os.environ["TOKENIZERS_PARALLELISM"] = "false"

    libs = ensure_deps()

    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer, LogitsProcessor, LogitsProcessorList

    class FiniteTripwire(LogitsProcessor):
        def __init__(self) -> None:
            self.bad = None

        def __call__(self, input_ids, scores):
            b = (torch.isnan(scores) | torch.isposinf(scores)).any()
            self.bad = b if self.bad is None else (self.bad | b)
            return scores

    gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
    assert torch.cuda.is_available(), "CUDA GPU required"

    write_status("LOADING_MODEL", gpu=gpu_name, libs=libs, elapsed_s=round(time.time() - t_start, 1))
    t_dl = time.time()
    tok = AutoTokenizer.from_pretrained(MODEL_ID, revision=MODEL_REV)
    tok.padding_side = "left"
    if tok.pad_token_id is None:
        tok.pad_token = tok.eos_token
    eot_id = tok.convert_tokens_to_ids("<turn|>")
    eos_ids = [tok.eos_token_id] + ([eot_id] if isinstance(eot_id, int) and eot_id >= 0 else [])

    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID,
        revision=MODEL_REV,
        dtype=torch.bfloat16,
        device_map="cuda:0",
    ).eval()
    load_s = round(time.time() - t_dl, 1)
    print(f"[MODEL] Loaded {MODEL_ID}@{MODEL_REV[:10]} on {gpu_name} in {load_s}s ({libs})", flush=True)

    rows = [json.loads(line) for line in open(PROMPTS_JSONL, encoding="utf-8") if line.strip()]
    total_rows = len(rows)

    # Resume support if restarted
    done_ids: set[str] = set()
    if OUT_CSV.exists():
        with open(OUT_CSV, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                done_ids.add(r["row_id"])
    todo = [r for r in rows if r["row_id"] not in done_ids]

    # Build length-matched batches preserving order
    batches: list[list[dict[str, Any]]] = []
    cur_grp = None
    cur_batch: list[dict[str, Any]] = []
    for r in todo:
        grp = r["batch_group"]
        limit = BATCH_SIZES.get(grp, 32)
        if cur_grp is not None and (grp != cur_grp or len(cur_batch) >= limit):
            batches.append(cur_batch)
            cur_batch = []
        cur_grp = grp
        cur_batch.append(r)
    if cur_batch:
        batches.append(cur_batch)

    new_file = not OUT_CSV.exists()
    csv_f = open(OUT_CSV, "a", newline="", encoding="utf-8")
    writer = csv.DictWriter(csv_f, fieldnames=CSV_FIELDS)
    if new_file:
        writer.writeheader()

    def run_subbatch(sub: list[dict[str, Any]]) -> list[dict[str, Any]]:
        wrapped = [f"<bos><|turn>user\n{r['prompt']}<turn|>\n<|turn>model\n" for r in sub]
        enc = tok(wrapped, return_tensors="pt", padding=True, add_special_tokens=False)
        enc = {k: v.to("cuda:0") for k, v in enc.items()}
        plen_padded = int(enc["input_ids"].shape[1])
        real_lens = enc["attention_mask"].sum(dim=1).tolist()

        fin = FiniteTripwire()
        torch.cuda.reset_peak_memory_stats(0)
        batch_seed = int(sub[0]["seed"])
        torch.manual_seed(batch_seed)
        torch.cuda.manual_seed_all(batch_seed)
        torch.cuda.synchronize(0)
        t0 = time.perf_counter()
        with torch.no_grad():
            out = model.generate(
                **enc,
                max_new_tokens=MAX_NEW_TOKENS,
                do_sample=True,
                temperature=TEMPERATURE,
                top_k=TOP_K,
                top_p=TOP_P,
                pad_token_id=tok.pad_token_id,
                eos_token_id=eos_ids,
                logits_processor=LogitsProcessorList([fin]),
            )
        torch.cuda.synchronize(0)
        dt = time.perf_counter() - t0
        peak_gb = torch.cuda.max_memory_allocated(0) / 1e9
        finite_ok = int(not (fin.bad is not None and bool(fin.bad.item())))

        out_records = []
        ts = utc_now()
        for i, r in enumerate(sub):
            gen_ids = out[i, plen_padded:]
            nonpad = [int(x) for x in gen_ids.tolist() if int(x) != tok.pad_token_id]
            fin_eos = int(any(x in eos_ids for x in nonpad))
            txt = tok.decode(gen_ids, skip_special_tokens=True).strip()
            up, dn = parse_signed(txt)
            out_records.append({
                "row_id": r["row_id"],
                "patient_id": r["patient_id"],
                "hospital_cohort": r["hospital_cohort"],
                "cond_id": r["cond_id"],
                "label": r["label"],
                "modality": r["modality"],
                "decoder": r["decoder"],
                "is_combo": r["is_combo"],
                "rep": r["rep"],
                "seed": batch_seed,
                "prompt_tokens": int(real_lens[i]),
                "new_tokens": len(nonpad),
                "finished_eos": fin_eos,
                "finite_ok": finite_ok,
                "gen_seconds_batch": round(dt, 2),
                "batch_size": len(sub),
                "peak_mem_gb": round(peak_gb, 2),
                "n_up": len(up),
                "n_down": len(dn),
                "raw_text": txt,
                "utc_time": ts,
                "error": "",
            })
        return out_records

    t_gen_start = time.time()
    n_done = len(done_ids)
    n_calls = 0
    all_finite_ok = True
    peak_mems: list[float] = []
    time_stopped = False

    write_status("RUNNING", done=n_done, total=total_rows, gpu=gpu_name, load_s=load_s)
    try:
        for bi, batch in enumerate(batches, 1):
            if (time.time() - t_start) > MAX_WALL_SECONDS:
                time_stopped = True
                print(f"[GUARD] Hit {MAX_WALL_SECONDS}s wall guard at {n_done}/{total_rows}; stopping cleanly.", flush=True)
                break

            queue = [batch]
            while queue:
                sub = queue.pop(0)
                try:
                    recs = run_subbatch(sub)
                except torch.cuda.OutOfMemoryError:
                    torch.cuda.empty_cache()
                    if len(sub) > 1:
                        mid = len(sub) // 2
                        print(f"[OOM] Splitting batch of {len(sub)} -> {mid} + {len(sub)-mid}", flush=True)
                        queue = [sub[:mid], sub[mid:]] + queue
                        continue
                    raise
                n_calls += 1
                for rec in recs:
                    writer.writerow(rec)
                    if not rec["finite_ok"]:
                        all_finite_ok = False
                    peak_mems.append(float(rec["peak_mem_gb"]))
                csv_f.flush()
                os.fsync(csv_f.fileno())
                n_done += len(recs)
                elapsed = time.time() - t_start
                gen_el = time.time() - t_gen_start
                rate = (n_done - len(done_ids)) / max(gen_el, 1e-6)
                eta_s = (total_rows - n_done) / max(rate, 1e-6)
                print(
                    f"[BATCH {bi}/{len(batches)}] +{len(recs)} ({n_done}/{total_rows}) "
                    f"grp={sub[0]['batch_group']} dt={recs[0]['gen_seconds_batch']}s "
                    f"peak={recs[0]['peak_mem_gb']}GB fin={recs[0]['finite_ok']} ETA={eta_s/60:.1f}m",
                    flush=True,
                )
                write_status(
                    "RUNNING",
                    done=n_done,
                    total=total_rows,
                    batch=bi,
                    n_batches=len(batches),
                    last_batch_s=recs[0]["gen_seconds_batch"],
                    peak_mem_gb=recs[0]["peak_mem_gb"],
                    all_finite_ok=all_finite_ok,
                    elapsed_s=round(elapsed, 1),
                    eta_s=round(eta_s, 1),
                )
    finally:
        csv_f.close()

    csv_sha = sha256_file(OUT_CSV)
    SHA_FILE.write_text(f"{csv_sha}  {OUT_CSV.name}\n", encoding="utf-8")
    wall_total = round(time.time() - t_start, 1)
    summary = {
        "status": "TIME_STOPPED" if time_stopped else "DONE",
        "model_id": MODEL_ID,
        "model_revision": MODEL_REV,
        "gpu": gpu_name,
        "libs": libs,
        "load_s": load_s,
        "gen_wall_s": round(time.time() - t_gen_start, 1),
        "wall_total_s": wall_total,
        "rows_written": n_done,
        "rows_expected": total_rows,
        "n_gpu_calls": n_calls,
        "all_finite_ok": all_finite_ok,
        "peak_mem_gb_range": [min(peak_mems), max(peak_mems)] if peak_mems else [],
        "csv_sha256": csv_sha,
        "csv_bytes": OUT_CSV.stat().st_size,
        "finished_utc": utc_now(),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    write_status(summary["status"], **summary)
    print(f"[COMPLETE] {n_done}/{total_rows} rows in {wall_total}s | sha256={csv_sha}", flush=True)


if __name__ == "__main__":
    main()
