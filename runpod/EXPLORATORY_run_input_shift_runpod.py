#!/usr/bin/env python3
"""EXPLORATORY PRE-REGISTRATION III (notes/PREREG_INPUT_SHIFT.md):
GPU runner for the 720 A549 5 uM input-shift generations (Arms T, M, D x 24 drugs x 10 generations).

Built on modal/cellgemma_core.py and the hash-checked frozen notebooks/run_cellgemma.py inside run_bundle.zip.
Resumable per-batch CSV checkpointing (append + fsync), OOM batch halving, native bf16 guard, and per-step
NaN/+inf logits tripwire. Set CG_FAKE=1 for CPU-only logic testing (no GPU, no weights).

Frozen decoding settings (notes/PREREGISTRATION.md & notes/PREREG_INPUT_SHIFT.md §2):
  * Model: google/cellgemma-e4b, pinned revision 6212145e0131d3744171739ea5232afc6aaa7c76
  * Precision: native torch.bfloat16 (weights + compute)
  * Concentration: 5.0 uM
  * Decoding: do_sample=True, temperature=0.7, top_k=64, top_p=0.95 (verified from generation_config.json),
    max_new_tokens=1024
  * Prompt: build_prompt() + wrap_turn() from frozen notebooks/run_cellgemma.py (drug name & SMILES from
    frozen drug_panel.csv via inputs/drugs_24.csv)

Exact seed derivation (fixed here before running):
  * BASE_SEED = 20261206
  * Grid of 720 generation slots (canonical order: arm in [T, M, D], tahoe_drug asc, profile_idx asc, rep asc):
      - Arm T: 24 drugs x profile_idx 0..9 x rep 0   (240 generations, 1 per control profile)
      - Arm M: 24 drugs x profile_idx 0    x rep 0..9 (240 generations, 10 seeds)
      - Arm D: 24 drugs x profile_idx 0    x rep 0..9 (240 generations, 10 seeds)
  * Per-slot key and seed:
      slot_key  = f"20261206|{arm}|{profile_idx}|{gdsc_drug_id}|{rep}"
      slot_seed = zlib.crc32(slot_key.encode("utf-8")) & 0x7FFFFFFF
  * Per-generate-call seed passed to torch.manual_seed():
      - If batch size == 1: call_seed = slot_seed
      - If batch size >  1: call_seed = zlib.crc32(("20261206|batch|" + ";".join(slot_keys)).encode("utf-8")) & 0x7FFFFFFF
    Batches are formed deterministically by sorting pending slots by (prompt_tokens, grid_index) and slicing
    into chunks of <= --seqs-per-call (default 48, matching the 16 conds x 3 reps = 48 seqs/call proven on
    A100-80GB in runpod/run_shard_runpod.py). On OOM, the batch splits in halves with distinct deterministic
    call_seeds. Each sequence in a batched generate() call draws sequentially from the seeded RNG stream.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import tempfile
import time
import zlib
from pathlib import Path

BASE_SEED = 20261206
CONC_UM = 5.0
TEMPERATURE = 0.7
MAX_NEW_TOKENS = 1024
EXPECTED_TOP_K = 64
EXPECTED_TOP_P = 0.95
EXPECTED_TOTAL_SLOTS = 720

FIELDS = [
    "arm",
    "profile_idx",
    "cell_id",
    "model_id",
    "cell_line",
    "tahoe_drug",
    "gdsc_drug_id",
    "panel_drug_name",
    "conc_uM",
    "rep",
    "seed",
    "slot_seed",
    "mode",
    "prompt_tokens",
    "new_tokens",
    "finished_eos",
    "gen_seconds_batch",
    "batch_size",
    "n_up",
    "n_down",
    "raw_text",
    "utc_time",
    "finite_ok",
    "agg_tok_per_s",
    "steps_per_s",
    "peak_mem_gb",
    "platform",
    "compute",
    "libs",
    "error",
    "gpu_name",
    "run_id",
]


def slot_key(arm: str, profile_idx: int, gdsc_drug_id: int, rep: int) -> str:
    return f"{BASE_SEED}|{arm}|{int(profile_idx)}|{int(gdsc_drug_id)}|{int(rep)}"


def slot_seed_for(arm: str, profile_idx: int, gdsc_drug_id: int, rep: int) -> int:
    return zlib.crc32(slot_key(arm, profile_idx, gdsc_drug_id, rep).encode("utf-8")) & 0x7FFFFFFF


def call_seed_for(batch: list[dict]) -> int:
    if len(batch) == 1:
        return int(batch[0]["slot_seed"])
    joined = ";".join(b["slot_key"] for b in batch)
    return zlib.crc32(f"{BASE_SEED}|batch|{joined}".encode("utf-8")) & 0x7FFFFFFF


def row_done_key(r: dict) -> tuple[str, int, str, int]:
    return (str(r["arm"]).strip(), int(float(r["profile_idx"])), str(r["tahoe_drug"]).strip(), int(float(r["rep"])))


def load_grid(inputs_dir: Path) -> list[dict]:
    """Load the exact 720-slot grid from built Arms T, M, D and drugs_24.csv."""
    drugs_path = inputs_dir / "drugs_24.csv"
    t_path = inputs_dir / "arm_T_profiles.json"
    m_path = inputs_dir / "arm_M_profile.json"
    d_path = inputs_dir / "arm_D_profile.json"
    for p in (drugs_path, t_path, m_path, d_path):
        if not p.exists():
            raise FileNotFoundError(
                f"Missing required input file {p}. Ensure Gate G1 is cleared and build_inputs.py has built Arms T, M, D."
            )

    with open(drugs_path, newline="", encoding="utf-8") as fh:
        drugs = sorted(list(csv.DictReader(fh)), key=lambda r: r["tahoe_drug"].strip())
    assert len(drugs) == 24, f"Expected 24 drugs in {drugs_path}, got {len(drugs)}"

    arm_t = json.loads(t_path.read_text(encoding="utf-8"))
    arm_m = json.loads(m_path.read_text(encoding="utf-8"))
    arm_d = json.loads(d_path.read_text(encoding="utf-8"))
    assert len(arm_t) == 10, f"Expected 10 Arm T profiles, got {len(arm_t)}"

    slots: list[dict] = []
    # Arm T: 24 drugs x 10 profiles (rep=0)
    for dr in drugs:
        for prof in arm_t:
            pidx = int(prof["profile_idx"])
            did = int(dr["gdsc_drug_id"])
            sk = slot_key("T", pidx, did, 0)
            slots.append(
                {
                    "arm": "T",
                    "profile_idx": pidx,
                    "cell_id": str(prof.get("cell_id", "")),
                    "model_id": str(prof["model_id"]),
                    "cell_line": str(prof["cell_line"]),
                    "tahoe_drug": dr["tahoe_drug"].strip(),
                    "gdsc_drug_id": did,
                    "panel_drug_name": dr["panel_drug_name"].strip(),
                    "smiles": dr["smiles"].strip(),
                    "conc_uM": CONC_UM,
                    "rep": 0,
                    "slot_key": sk,
                    "slot_seed": slot_seed_for("T", pidx, did, 0),
                    "source": prof["source"],
                    "mean_global": prof["mean_global"],
                }
            )
    # Arms M and D: 24 drugs x 1 profile x 10 replicates (rep=0..9)
    for arm_name, prof in [("M", arm_m), ("D", arm_d)]:
        for dr in drugs:
            did = int(dr["gdsc_drug_id"])
            for rep in range(10):
                sk = slot_key(arm_name, 0, did, rep)
                slots.append(
                    {
                        "arm": arm_name,
                        "profile_idx": 0,
                        "cell_id": f"arm_{arm_name}_mean100" if arm_name == "M" else str(prof.get("sequencing_id", "")),
                        "model_id": str(prof["model_id"]),
                        "cell_line": str(prof["cell_line"]),
                        "tahoe_drug": dr["tahoe_drug"].strip(),
                        "gdsc_drug_id": did,
                        "panel_drug_name": dr["panel_drug_name"].strip(),
                        "smiles": dr["smiles"].strip(),
                        "conc_uM": CONC_UM,
                        "rep": rep,
                        "slot_key": sk,
                        "slot_seed": slot_seed_for(arm_name, 0, did, rep),
                        "source": prof["source"],
                        "mean_global": prof["mean_global"],
                    }
                )
    assert len(slots) == EXPECTED_TOTAL_SLOTS, f"Expected {EXPECTED_TOTAL_SLOTS} slots, got {len(slots)}"
    return slots


def read_valid_rows(path: Path) -> list[dict]:
    rows = []
    if not path.exists():
        return rows
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if None in r or any(v is None for v in r.values()):
                continue
            if not r.get("arm") or not r.get("tahoe_drug") or r.get("rep") in (None, ""):
                continue
            rows.append(r)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Run the 720 A549 5 uM input-shift generations on GPU (or CG_FAKE=1 CPU).")
    ap.add_argument("--work", default="/root/st", help="Working dir containing cellgemma_core.py and run_bundle.zip")
    ap.add_argument("--inputs", required=True, help="Directory with drugs_24.csv, arm_T_profiles.json, arm_M_profile.json, arm_D_profile.json")
    ap.add_argument("--weights", default="/root/weights", help="Local directory with pinned CellGemma weights")
    ap.add_argument("--out-dir", required=True, help="Output directory for CSV, state JSON, and logs")
    ap.add_argument("--seqs-per-call", type=int, default=48, help="Sequences per batched HF generate call (default 48)")
    ap.add_argument("--run-id", default="input_shift_runpod")
    ap.add_argument("--limit", type=int, default=0, help="Optional cap on slots to run (testing only)")
    args = ap.parse_args()

    work_dir = Path(args.work)
    repo_modal = Path(__file__).resolve().parent.parent / "modal"
    for p in (work_dir, repo_modal):
        s = str(p)
        if s not in sys.path:
            sys.path.insert(0, s)
    import cellgemma_core as C  # noqa: E402

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "cellgemma_raw_outputs.csv"
    state_path = out_dir / "runner_state.json"
    logf = open(out_dir / "runner.log", "a", encoding="utf-8")

    def log(*xs) -> None:
        line = f"[{C.now_utc()}] " + " ".join(str(x) for x in xs)
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    t0_wall = time.time()
    fake = os.environ.get("CG_FAKE") == "1"

    bundle_zip = work_dir / "run_bundle.zip"
    if not bundle_zip.exists():
        bundle_zip = Path(__file__).resolve().parent.parent / "run_bundle.zip"

    with tempfile.TemporaryDirectory(prefix="cg_is_bundle_") as tmpdir:
        bdir = C.verify_bundle(bundle_zip, tmpdir)
        rc = C.import_frozen(bdir)
        slots = load_grid(Path(args.inputs))
        if args.limit > 0:
            slots = slots[: args.limit]

        C.repair_tail(csv_path)
        done = {row_done_key(r) for r in read_valid_rows(csv_path)}
        log(
            f"bundle verified ({len(C.EXPECTED_SHA256)} files + MANIFEST); total slots={len(slots)}; "
            f"already done={len(done)}; fake={fake}"
        )

        st = C.read_json(state_path, default=None) or {
            "run_id": args.run_id,
            "n_slots": len(slots),
            "base_seed": BASE_SEED,
            "calls": [],
            "sessions": [],
        }
        sess = {"start_utc": C.now_utc(), "rows_done_at_start": len(done)}
        st["sessions"].append(sess)

        if fake:
            import random

            class _FakeTok:
                pad_token_id = 0

                def __call__(self, s, add_special_tokens=False):
                    return {"input_ids": [2] + [5] * (len(s) // 10)}

            tok = _FakeTok()
            gpu = "FAKE_CPU"
            libs = "fake"

            def gen_batch(batch: list[dict], seed: int):
                rnd = random.Random(seed)
                out = []
                for _ in batch:
                    ups = " ".join(f"+G{rnd.randint(0, 900)}" for _ in range(30))
                    dns = " ".join(f"-G{rnd.randint(901, 1800)}" for _ in range(30))
                    out.append((ups + " " + dns, rnd.choice([300, 1024]), rnd.random() < 0.2))
                return out, 0.01, max(b["plen"] for b in batch), len(batch), True, 0.0

        else:
            import torch
            import transformers
            from transformers import AutoModelForCausalLM, AutoTokenizer, LogitsProcessor, LogitsProcessorList

            t_load = time.time()
            tok = AutoTokenizer.from_pretrained(args.weights)
            model = AutoModelForCausalLM.from_pretrained(
                args.weights, dtype=torch.bfloat16, device_map="cuda", low_cpu_mem_usage=True
            ).eval()
            torch.cuda.synchronize()
            assert {str(p.dtype) for p in model.parameters()} == {"torch.bfloat16"}
            assert torch.cuda.is_bf16_supported(including_emulation=False), "Native bf16 GPU required"
            gcfg = model.generation_config
            assert getattr(gcfg, "top_k", None) == EXPECTED_TOP_K, f"Unexpected top_k: {gcfg.top_k}"
            assert abs(float(getattr(gcfg, "top_p", -1.0)) - EXPECTED_TOP_P) < 1e-6, f"Unexpected top_p: {gcfg.top_p}"
            rc.preflight_finite(tok, model)
            gpu = torch.cuda.get_device_name(0)
            libs = f"transformers {transformers.__version__}; torch {torch.__version__}"
            sess["load_s"] = round(time.time() - t_load, 1)
            log(f"model loaded on {gpu} | {libs} | load {sess['load_s']} s | top_k={gcfg.top_k} top_p={gcfg.top_p}")

            class _Trip(LogitsProcessor):
                def __init__(self):
                    self.bad = None

                def __call__(self, ids, scores):
                    b = (torch.isnan(scores) | torch.isposinf(scores)).any()
                    self.bad = b if self.bad is None else (self.bad | b)
                    return scores

            def gen_batch(batch: list[dict], seed: int):
                tw = _Trip()
                torch.cuda.reset_peak_memory_stats()
                # Adapt each slot as a 1-rep item for C.generate_batched
                cg_batch = [{"ids": b["ids"], "todo": [0]} for b in batch]
                per, dt, plen, n = C.generate_batched(
                    tok,
                    model,
                    cg_batch,
                    seed,
                    max_new_tokens=MAX_NEW_TOKENS,
                    temperature=TEMPERATURE,
                    do_sample=True,
                    logits_processor=LogitsProcessorList([tw]),
                )
                flat = [x[0] for x in per]
                fin_ok = not (tw.bad is not None and bool(tw.bad.item()))
                peak_gb = torch.cuda.max_memory_allocated() / 1e9
                return flat, dt, plen, n, fin_ok, peak_gb

        # Prepare pending items
        pending: list[dict] = []
        for s in slots:
            if (s["arm"], s["profile_idx"], s["tahoe_drug"], s["rep"]) in done:
                continue
            prompt = rc.build_prompt(s["panel_drug_name"], s["smiles"], s["conc_uM"], s["source"], s["mean_global"])
            ids = tok(rc.wrap_turn(prompt), add_special_tokens=False)["input_ids"]
            assert ids[0] == 2, f"First token must be <bos> (2), got {ids[0]}"
            pending.append({**s, "ids": ids, "plen": len(ids)})

        # Sort by prompt length (stable) to minimize left-padding waste, then slice into batches
        batches = C.make_batches(pending, args.seqs_per_call)
        log(f"pending slots={len(pending)} in {len(batches)} calls of <= {args.seqs_per_call}")

        def is_oom(exc: Exception) -> bool:
            return "out of memory" in str(exc).lower() or type(exc).__name__ == "OutOfMemoryError"

        def run_batch(batch: list[dict]) -> None:
            seed = call_seed_for(batch)
            try:
                res, dt, plen, n, fin_ok, peak = gen_batch(batch, seed)
            except Exception as exc:
                if not is_oom(exc) or len(batch) == 1:
                    raise
                if not fake:
                    import torch

                    torch.cuda.empty_cache()
                log(f"OOM with {len(batch)} seqs -> splitting")
                half = len(batch) // 2
                run_batch(batch[:half])
                run_batch(batch[half:])
                return

            newtoks = [x[1] for x in res]
            steps = max(newtoks) if newtoks else 0
            rows = []
            for item, (text, ntok, fin) in zip(batch, res):
                up, dn = rc.parse_signed(text)
                rows.append(
                    {
                        "arm": item["arm"],
                        "profile_idx": item["profile_idx"],
                        "cell_id": item["cell_id"],
                        "model_id": item["model_id"],
                        "cell_line": item["cell_line"],
                        "tahoe_drug": item["tahoe_drug"],
                        "gdsc_drug_id": item["gdsc_drug_id"],
                        "panel_drug_name": item["panel_drug_name"],
                        "conc_uM": f"{item['conc_uM']:g}",
                        "rep": item["rep"],
                        "seed": seed,
                        "slot_seed": item["slot_seed"],
                        "mode": "fake-cpu" if fake else "bf16-runpod-batched",
                        "prompt_tokens": item["plen"],
                        "new_tokens": ntok,
                        "finished_eos": int(fin),
                        "gen_seconds_batch": round(dt, 2),
                        "batch_size": n,
                        "n_up": len(up),
                        "n_down": len(dn),
                        "raw_text": text,
                        "utc_time": C.now_utc(),
                        "finite_ok": int(fin_ok),
                        "agg_tok_per_s": round(sum(newtoks) / max(dt, 1e-6), 2),
                        "steps_per_s": round(steps / max(dt, 1e-6), 2),
                        "peak_mem_gb": round(peak, 2),
                        "platform": "cpu_fake" if fake else "runpod",
                        "compute": "fake" if fake else f"bf16 native weights+compute, 1x {gpu}, HF batched generate (left pad), {n} seq/call",
                        "libs": libs,
                        "error": "" if fin_ok else "nonfinite_logits",
                        "gpu_name": gpu,
                        "run_id": args.run_id,
                    }
                )
            C.append_rows(csv_path, rows, FIELDS)
            n_done = len(read_valid_rows(csv_path))
            st["calls"].append(
                {
                    "utc": C.now_utc(),
                    "rows": len(rows),
                    "seconds": round(dt, 2),
                    "padded_len": plen,
                    "peak_gb": round(peak, 2),
                    "finite_ok": fin_ok,
                    "seed": seed,
                }
            )
            st["rows_done"] = n_done
            st["updated_utc"] = C.now_utc()
            C.write_json_atomic(state_path, st)
            log(
                f"call {len(st['calls'])}: {len(rows)} seqs in {dt:.1f}s ({dt/len(rows):.2f}s/gen), "
                f"peak {peak:.1f} GB, finite={fin_ok}; total {n_done}/{len(slots)}"
            )

        for b in batches:
            run_batch(b)

        done_final = {row_done_key(r) for r in read_valid_rows(csv_path)}
        missing = [
            (s["arm"], s["profile_idx"], s["tahoe_drug"], s["rep"])
            for s in slots
            if (s["arm"], s["profile_idx"], s["tahoe_drug"], s["rep"]) not in done_final
        ]
        sess.update(end_utc=C.now_utc(), wall_s=round(time.time() - t0_wall, 1))
        st.update(
            complete=(len(missing) == 0),
            missing_count=len(missing),
            rows_done=len(done_final),
            csv_sha256=C.sha256_file(csv_path) if csv_path.exists() else "",
            updated_utc=C.now_utc(),
        )
        C.write_json_atomic(state_path, st)
        log(f"DONE rows={len(done_final)}/{len(slots)} missing={len(missing)} wall={sess['wall_s']}s sha256={st['csv_sha256']}")
    logf.close()


if __name__ == "__main__":
    main()
