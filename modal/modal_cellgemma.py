"""CellGemma thyroid screen on Modal: native bf16, HF batched generate, per-condition checkpoints on a Volume.

NOTHING here has run on Modal yet (built 2 Dec 2026, Asia/Makassar, without a token). See README_MODAL.md.

Modal entrypoints (need MODAL_TOKEN_ID / MODAL_TOKEN_SECRET in the environment):
  modal run modal/modal_cellgemma.py::download                      # weights -> Volume (CPU only)
  modal run modal/modal_cellgemma.py::speedtest --gpu 'H100!'       # 2 conditions, timing + cost estimate
  modal run --detach modal/modal_cellgemma.py::run_tier_a --n-shards 10 --gpu H100 --max-usd 25
  modal run modal/modal_cellgemma.py::status --run-id tierA_v1      # reads the Volume only (no GPU)
  modal run modal/modal_cellgemma.py::gather --run-id tierA_v1      # merge shards -> local CSV (no GPU)
Local, no Modal calls at all:
  python modal/modal_cellgemma.py plan --n-shards 10 --gpu H100 --max-usd 25     # = the --dry-run
  python modal/modal_cellgemma.py validate --csv <merged or speedtest csv>       # compare with results/pilot
  python modal/modal_cellgemma.py merge --dir <folder with shards/>                # offline gather
  python modal/modal_cellgemma.py check-env                                       # token present? (never printed)
"""
from __future__ import annotations

import argparse, csv, io, json, math, os, sys, tempfile, time, uuid
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cellgemma_core as C  # noqa: E402

import modal  # noqa: E402

APP_NAME = "cellgemma-thyroid"
PROJECT = HERE.parent
ZIP_LOCAL = PROJECT / "run_bundle.zip"
PILOT_LOCAL = PROJECT / "results/pilot/cellgemma_raw_outputs.csv"

# container resources (billed in addition to the GPU; see C.usd_per_second)
CPU_CORES = 2.0
MEM_GIB = 24
BOOT_S_EST = 60.0            # ESTIMATE: container boot + image pull billed before our code starts (unmeasured)
LOAD_S_FALLBACK = 180.0      # ESTIMATE used only until a speedtest has measured the model load
DEFAULT_CONDS_PER_BATCH = 8  # 8 conditions x 3 reps = 24 sequences per generate call (fits 80 GB on paper; OOM -> split)
MODE_NAME = "bf16-modal-batched"
WEIGHTS_DIR = f"/weights/cellgemma-e4b/{C.MODEL_REVISION}"
RESULTS = Path("/results")
MAX_CONCURRENCY = 10         # Modal Starter plan: 10 GPU concurrency (modal.com/pricing, 2 Dec 2026)

image = (
    modal.Image.debian_slim(python_version="3.12")
    # same library versions as the Kaggle pilot rows (libs column): transformers 5.25.0, torch 2.11.0
    .uv_pip_install("torch==2.11.0", "transformers==5.25.0", "accelerate", "safetensors", "huggingface_hub",
                    "tokenizers", "numpy", "pandas")
    .env({"HF_HUB_DISABLE_TELEMETRY": "1", "TOKENIZERS_PARALLELISM": "false"})
)
if modal.is_local():   # these local paths exist only on the machine that launches the run
    image = (image.add_local_file(str(HERE / "cellgemma_core.py"), "/root/cellgemma_core.py")
                  .add_local_file(str(ZIP_LOCAL), "/root/run_bundle.zip")
                  .add_local_file(str(PILOT_LOCAL), "/root/pilot_raw_outputs.csv"))

app = modal.App(APP_NAME, image=image)
weights_vol = modal.Volume.from_name("cellgemma-weights", create_if_missing=True)
results_vol = modal.Volume.from_name("cellgemma-results", create_if_missing=True)
# google/cellgemma-e4b is public (gated=false on 2 Dec 2026): no HF token needed. If you ever want one (rate limits),
# create a Modal Secret holding HF_TOKEN and export CELLGEMMA_HF_SECRET=<secret name> before `modal run`.
HF_SECRETS = [modal.Secret.from_name(os.environ["CELLGEMMA_HF_SECRET"])] if os.environ.get("CELLGEMMA_HF_SECRET") else []


# =================================================================================================================
# helpers that run inside containers
# =================================================================================================================
def _bundle():
    bdir = C.verify_bundle("/root/run_bundle.zip", tempfile.mkdtemp(prefix="bundle_"))
    rc = C.import_frozen(bdir)
    print(f"[bundle] hash check vs frozen manifest: OK ({len(C.EXPECTED_SHA256)} files + zip sha256)")
    return bdir, rc


def _load_model(rc):
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer
    man = Path(WEIGHTS_DIR) / "weights_manifest.json"
    if not man.exists():
        raise SystemExit("weights not on the Volume yet: run `modal run modal/modal_cellgemma.py::download` first")
    m = json.loads(man.read_text())
    for rel, info in m["files"].items():
        p = Path(WEIGHTS_DIR) / rel
        assert p.exists() and p.stat().st_size == info["size"], f"weights file {rel} missing or wrong size"
    t0 = time.perf_counter()
    tok = AutoTokenizer.from_pretrained(WEIGHTS_DIR)
    try:
        model = AutoModelForCausalLM.from_pretrained(WEIGHTS_DIR, dtype=torch.bfloat16, device_map="cuda",
                                                     low_cpu_mem_usage=True)
    except TypeError:
        model = AutoModelForCausalLM.from_pretrained(WEIGHTS_DIR, torch_dtype=torch.bfloat16, device_map="cuda",
                                                     low_cpu_mem_usage=True)
    model.eval()
    torch.cuda.synchronize()
    load_s = time.perf_counter() - t0
    dts = {str(p.dtype) for p in model.parameters()}
    assert dts == {"torch.bfloat16"}, f"expected native bf16 weights only, got {dts}"
    assert torch.cuda.is_bf16_supported(), "GPU lacks native bf16"
    rc.preflight_finite(tok, model)          # frozen fp-overflow guard from run_cellgemma.py
    return tok, model, load_s


def _tripwire():
    import torch
    from transformers import LogitsProcessor, LogitsProcessorList

    class FiniteTripwire(LogitsProcessor):       # same as the Kaggle notebook: NaN / +inf in scores at any step
        def __init__(self): self.bad = None
        def __call__(self, input_ids, scores):
            b = (torch.isnan(scores) | torch.isposinf(scores)).any()
            self.bad = b if self.bad is None else (self.bad | b)
            return scores
    tw = FiniteTripwire()
    return tw, LogitsProcessorList([tw])


def _libs():
    import torch, transformers
    return f"transformers {transformers.__version__}; torch {torch.__version__}"


def _items(tok, rc, conds, done=frozenset()):
    """conditions -> batch items with token ids of the frozen prompt and the reps still missing."""
    items = []
    for ln, dr in conds:
        todo = C.missing_reps(ln, dr, done)
        if not todo:
            continue
        p = rc.build_prompt(dr["drug_name"], dr["smiles"], C.CONC_UM, ln["source"], ln["mean_global"])
        ids = tok(rc.wrap_turn(p), add_special_tokens=False)["input_ids"]
        assert ids[0] == 2, "first token must be <bos>"
        items.append(dict(ln=ln, dr=dr, todo=todo, ids=ids, plen=len(ids)))
    return items


def _gen_with_fallback(tok, model, batch):
    """Batched sampling with the frozen settings. On failure (e.g. OOM) split the batch in halves; a single
    condition that still fails is retried one rep at a time (seed + k + 1, as the notebook does)."""
    import torch
    seed = C.batch_seed(batch)
    tw, lp = _tripwire()
    torch.cuda.reset_peak_memory_stats()
    try:
        per, dt, plen, nrows = C.generate_batched(tok, model, batch, seed, logits_processor=lp)
        fin_ok = not (tw.bad is not None and bool(tw.bad.item()))
        peak = torch.cuda.max_memory_allocated() / 1e9
        return [dict(batch=batch, per=per, dt=dt, nrows=nrows, seed=seed, finite_ok=fin_ok, peak=peak, err="")]
    except Exception as e:  # noqa: BLE001
        msg = f"{type(e).__name__}: {str(e)[:160]}"
        torch.cuda.empty_cache()
        print("[warn] batch failed ->", msg)
        if len(batch) > 1:
            h = len(batch) // 2
            out = _gen_with_fallback(tok, model, batch[:h]) + _gen_with_fallback(tok, model, batch[h:])
            for o in out:
                o["err"] = (o["err"] + " | " if o["err"] else "") + "split after: " + msg
            return out
        b = batch[0]
        res, dt, fin_ok, peak = [], 0.0, True, 0.0
        for k, r in enumerate(b["todo"]):
            one = dict(b, todo=[r])
            tw, lp = _tripwire()
            per, d1, _, _ = C.generate_batched(tok, model, [one], seed + k + 1, logits_processor=lp)
            res += per[0]; dt += d1
            fin_ok &= not (tw.bad is not None and bool(tw.bad.item()))
            peak = max(peak, torch.cuda.max_memory_allocated() / 1e9)
        return [dict(batch=batch, per=[res], dt=dt, nrows=len(b["todo"]), seed=seed, finite_ok=fin_ok, peak=peak,
                     err="batch failed, ran one-by-one: " + msg)]


def _rows(o, rc, gpu_name, shard, run_id, libs):
    rows = []
    batch, per, dt = o["batch"], o["per"], o["dt"]
    for b, res in zip(batch, per):
        for r, (text, ntok, fin) in zip(b["todo"], res):
            up, down = rc.parse_signed(text)
            rows.append(dict(
                model_id=b["ln"]["model_id"], cell_line=b["ln"]["cell_line"], drug_id=b["dr"]["drug_id"],
                drug_name=b["dr"]["drug_name"], conc_uM=f"{C.CONC_UM:g}", rep=r, seed=o["seed"], mode=MODE_NAME,
                prompt_tokens=b["plen"], new_tokens=ntok, finished_eos=int(fin), gen_seconds_batch=round(dt, 2),
                batch_size=o["nrows"], n_up=len(up), n_down=len(down), raw_text=text, utc_time=C.now_utc(),
                finite_ok=int(o["finite_ok"]),
                agg_tok_per_s=round(sum(x[1] for rr in per for x in rr) / dt, 2) if dt else "",
                steps_per_s=round(max(x[1] for rr in per for x in rr) / dt, 2) if dt else "",
                peak_mem_gb=round(o["peak"], 2), platform="modal",
                compute=f"bf16 native weights+compute, 1x {gpu_name}, HF batched generate (left pad), {len(batch)} cond/call",
                libs=libs, error=o["err"], conds_in_batch=len(batch),
                s_per_condition_amortized=round(dt / len(batch), 2), gpu_name=gpu_name, shard=shard, run_id=run_id))
    return rows


# =================================================================================================================
# Modal functions
# =================================================================================================================
@app.function(volumes={"/weights": weights_vol}, cpu=2.0, memory=4096, timeout=3600, secrets=HF_SECRETS)
def download_weights_remote():
    """Downloads google/cellgemma-e4b (pinned revision, only the files we use) to the weights Volume once."""
    from huggingface_hub import snapshot_download
    man = Path(WEIGHTS_DIR) / "weights_manifest.json"
    if man.exists():
        m = json.loads(man.read_text())
        if all((Path(WEIGHTS_DIR) / r).exists() and (Path(WEIGHTS_DIR) / r).stat().st_size == i["size"] for r, i in m["files"].items()):
            print("weights already on the Volume:", WEIGHTS_DIR); return m
    t0 = time.time()
    snapshot_download(C.MODEL_ID, revision=C.MODEL_REVISION, local_dir=WEIGHTS_DIR, allow_patterns=C.MODEL_ALLOW_PATTERNS)
    files = {}
    for p in sorted(Path(WEIGHTS_DIR).rglob("*")):
        if p.is_file() and ".cache" not in p.parts and p.name != "weights_manifest.json":
            files[str(p.relative_to(WEIGHTS_DIR))] = dict(size=p.stat().st_size, sha256=C.sha256_file(p))
    m = dict(model_id=C.MODEL_ID, revision=C.MODEL_REVISION, utc=C.now_utc(), download_s=round(time.time() - t0, 1),
             total_gb=round(sum(f["size"] for f in files.values()) / 1e9, 2), files=files)
    C.write_json_atomic(man, m)
    weights_vol.commit()
    print(f"downloaded {m['total_gb']} GB in {m['download_s']} s -> {WEIGHTS_DIR}")
    return m


@app.function(gpu="H100!", cpu=CPU_CORES, memory=MEM_GIB * 1024, timeout=3600, scaledown_window=2,
              volumes={"/weights": weights_vol, "/results": results_vol})
def speedtest_remote(gpu_req: str, conditions: str = "pair2", conds_per_batch: int = DEFAULT_CONDS_PER_BATCH,
                     probe: bool = True, tag: str = ""):
    import torch
    T0 = time.time()
    bdir, rc = _bundle()
    t_verify = time.time() - T0
    conds = C.load_tier_a_conditions(rc, bdir)
    assert len(conds) == C.TIER_A_N_CONDITIONS
    pilot_rows = list(csv.DictReader(open("/root/pilot_raw_outputs.csv", newline="")))
    if conditions == "pair2":
        # both are in results/pilot; different prompt lengths (4212 vs 4134 tokens) so left padding is exercised
        want = [("B-CPAP", "Docetaxel"), ("B-CPAP", "Gemcitabine")]
        sel = [next((ln, dr) for ln, dr in conds if ln["cell_line"] == c and dr["drug_name"] == d) for c, d in want]
    elif conditions == "pilot12":
        keys = {(r["model_id"], r["drug_id"]) for r in pilot_rows}
        sel = [(ln, dr) for ln, dr in conds if (ln["model_id"], dr["drug_id"]) in keys]
    else:
        raise SystemExit("conditions must be pair2 or pilot12")
    tok, model, load_s = _load_model(rc)
    gpu_name = torch.cuda.get_device_name(0)
    items = _items(tok, rc, sel)
    libs = _libs()
    # 1) prefill only (max_new_tokens=1) on the first batch, not saved
    first = C.make_batches(items, conds_per_batch)[0]
    _, prefill_s, _, prefill_rows = C.generate_batched(tok, model, first, 1, max_new_tokens=1)
    # 2) real generations with the frozen settings, saved under speedtests/ (NOT part of any tier-A run)
    rows, gen_s, n_new, batches = [], 0.0, [], []
    for batch in C.make_batches(items, conds_per_batch):
        for o in _gen_with_fallback(tok, model, batch):
            rows += _rows(o, rc, gpu_name, "speedtest", tag or "speedtest", libs)
            gen_s += o["dt"]; batches.append(dict(conds=len(o["batch"]), seqs=o["nrows"], seconds=round(o["dt"], 2), peak_gb=round(o["peak"], 2)))
    steps = max(int(r["new_tokens"]) for r in rows)
    first_dt = batches[0]["seconds"]
    decode_steps_per_s = (steps - 1) / max(1e-6, first_dt - prefill_s)
    # 3) left-padding sanity (greedy, 32 new tokens, diagnostic only): condition A alone vs A batched with B
    pad_check = None
    if len(items) >= 2:
        a, b = sorted(items[:2], key=lambda x: -x["plen"])[::-1]      # put the SHORTER prompt first -> it gets padded
        one = dict(a, todo=[0]); two = [dict(a, todo=[0]), dict(b, todo=[0])]
        s_alone, _, _, _ = C.generate_batched(tok, model, [one], 0, max_new_tokens=32, do_sample=False)
        s_batch, _, _, _ = C.generate_batched(tok, model, two, 0, max_new_tokens=32, do_sample=False)
        ta = tok(s_alone[0][0][0], add_special_tokens=False)["input_ids"]; tb = tok(s_batch[0][0][0], add_special_tokens=False)["input_ids"]
        agree = 0
        for x, y in zip(ta, tb):
            if x != y: break
            agree += 1
        pad_check = dict(padded_len_diff=abs(a["plen"] - b["plen"]), identical_prefix_tokens=agree,
                         of=max(len(ta), len(tb)), identical=(ta == tb))
    # 4) throughput probe at the production batch size (prompts repeated to fill the batch), sampled, not saved
    probe_res = None
    if probe and conds_per_batch > len(first):
        fill = [dict(items[i % len(items)]) for i in range(conds_per_batch)]
        tw, lp = _tripwire()
        torch.cuda.reset_peak_memory_stats()
        try:
            _, pdt, _, prow = C.generate_batched(tok, model, fill, 12345, logits_processor=lp)
            probe_res = dict(conds=conds_per_batch, seqs=prow, seconds=round(pdt, 2), s_per_cond=round(pdt / conds_per_batch, 2),
                             peak_gb=round(torch.cuda.max_memory_allocated() / 1e9, 2))
        except Exception as e:  # noqa: BLE001
            probe_res = dict(conds=conds_per_batch, error=f"{type(e).__name__}: {str(e)[:200]}")
            torch.cuda.empty_cache()
    gk = C.gpu_key(gpu_req)
    rate = C.usd_per_second(gpu_req, CPU_CORES, MEM_GIB)
    wall = time.time() - T0
    res = dict(utc=C.now_utc(), gpu_requested=gpu_req, gpu_key=gk, gpu_name=gpu_name, libs=libs, conditions=conditions,
               n_conditions=len(items), conds_per_batch=conds_per_batch, verify_s=round(t_verify, 1), load_s=round(load_s, 1),
               prefill_s_first_batch=round(prefill_s, 2), prefill_rows=prefill_rows, gen_s_total=round(gen_s, 2),
               s_per_cond_measured=round(gen_s / len(items), 2), batches=batches, decode_steps_per_s=round(decode_steps_per_s, 2),
               agg_tok_per_s=round(sum(int(r["new_tokens"]) for r in rows) / max(1e-6, gen_s), 1),
               probe=probe_res, padding_check=pad_check, function_wall_s=round(wall, 1),
               usd_per_hour=round(rate * 3600, 4), cost_this_speedtest_est=round((wall + BOOT_S_EST) * rate, 3),
               prices=C.PRICES_FETCHED, measured=True)
    cmp = C.compare_to_pilot(rows, pilot_rows, rc.parse_signed)
    res["pilot_compare"] = dict(verdict=cmp["verdict"], flags=cmp["flags"], new=cmp["new"], pilot=cmp["pilot"])
    out = RESULTS / "speedtests" / gk
    tag = tag or time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    C.append_rows(out / f"{tag}_rows.csv", rows, C.fields_for(rc))
    C.write_json_atomic(out / f"{tag}.json", res)
    C.write_json_atomic(out / "latest.json", res)
    results_vol.commit()
    print(json.dumps({k: v for k, v in res.items() if k != "pilot_compare"}, indent=1))
    print(C.format_compare(cmp))
    return res


@app.function(gpu="H100", cpu=CPU_CORES, memory=MEM_GIB * 1024, timeout=3600, scaledown_window=2,
              volumes={"/weights": weights_vol, "/results": results_vol})
def shard_worker(run_id: str, shard_idx: int, n_shards: int, launch_id: str, budget_s: float, rate_usd_per_s: float,
                 s_per_cond_hint: float, conds_per_batch: int = DEFAULT_CONDS_PER_BATCH, takeover: bool = False):
    import torch
    T0 = time.time()
    run_dir = RESULTS / "runs" / run_id
    results_vol.reload()
    st_path = C.shard_state_path(run_dir, shard_idx, n_shards)
    csv_path = C.shard_csv_path(run_dir, shard_idx, n_shards)
    st = C.read_json(st_path, {}) or {}
    # lease: another live launch of this shard? (heartbeat < 15 min) -> exit without touching anything
    if not takeover and st.get("status") == "running" and st.get("launch_id") not in (None, launch_id):
        hb = st.get("heartbeat_epoch", 0)
        if time.time() - hb < 900:
            return dict(shard=shard_idx, status="skipped_other_launch_active", other=st.get("launch_id"))
    if st.get("launch_id") == launch_id:      # Modal restarted this input (e.g. preemption): keep the same budget
        billed_before = float(st.get("billed_seconds_this_launch", 0.0))
    else:
        st["billed_seconds_prev_launches"] = float(st.get("billed_seconds_total", 0.0))
        st["usd_prev_launches"] = float(st.get("usd_total_est", 0.0))
        billed_before = 0.0
    # budget_s = execution seconds this shard may use in this launch; the guard also counts an estimated boot per
    # container start and any seconds already billed by an earlier (preempted) attempt of the same launch
    guard = C.CostGuard(budget_s + BOOT_S_EST, rate_usd_per_s, billed_before=billed_before + BOOT_S_EST, t0=T0)
    bdir, rc = _bundle()
    conds = C.load_tier_a_conditions(rc, bdir)
    assert len(conds) == C.TIER_A_N_CONDITIONS
    mine = C.shard_conditions(conds, n_shards)[shard_idx]
    done = C.done_keys_in_run(run_dir)
    removed = C.repair_tail(csv_path)

    def save_state(status, **kw):
        this = guard.billed_total() if status != "init" else billed_before
        st.update(dict(run_id=run_id, shard=shard_idx, n_shards=n_shards, launch_id=launch_id, status=status,
                       heartbeat_epoch=time.time(), heartbeat_utc=C.now_utc(), billed_seconds_this_launch=this,
                       billed_seconds_total=st.get("billed_seconds_prev_launches", 0.0) + this,
                       usd_total_est=st.get("usd_prev_launches", 0.0) + this * rate_usd_per_s,
                       rate_usd_per_s=rate_usd_per_s, budget_s_this_launch=guard.budget_s, **kw))
        C.write_json_atomic(st_path, st)
        results_vol.commit()

    tok = model = None
    n_done_now = 0
    try:
        if not [1 for ln, dr in mine if C.missing_reps(ln, dr, done)]:
            save_state("done", conditions_in_shard=len(mine), remaining=0, tail_bytes_repaired=removed)
            return dict(shard=shard_idx, status="done", new_conditions=0)
        save_state("running", conditions_in_shard=len(mine), tail_bytes_repaired=removed)
        tok, model, load_s = _load_model(rc)
        gpu_name, libs = torch.cuda.get_device_name(0), _libs()
        st["load_s"] = round(load_s, 1)
        items = _items(tok, rc, mine, done)
        status, n_done_now, secs_per_cond = C.process_shard(
            run_dir, shard_idx, n_shards, mine, items,
            gen_fn=lambda batch: _gen_with_fallback(tok, model, batch),
            rows_fn=lambda o: _rows(o, rc, gpu_name, shard_idx, run_id, libs),
            fields=C.fields_for(rc), guard=guard, conds_per_batch=conds_per_batch, s_per_cond_hint=s_per_cond_hint,
            on_checkpoint=lambda d: save_state(d.pop("status"), conditions_in_shard=len(mine), gpu_name=gpu_name, **d))
        left = C.remaining_in(mine, run_dir)
        save_state(status, conditions_in_shard=len(mine), remaining=left)
        return dict(shard=shard_idx, status=status, new_conditions=n_done_now, remaining=left,
                    usd_this_launch_est=round(guard.usd_total(), 3))
    except Exception as e:  # noqa: BLE001
        save_state("error", error=f"{type(e).__name__}: {str(e)[:300]}")
        raise


# =================================================================================================================
# local side: reading the results Volume without starting any container
# =================================================================================================================
def _vol_bytes(path):
    try:
        return b"".join(results_vol.read_file(path))
    except Exception:  # noqa: BLE001  (missing file)
        return None


def _mirror_run(run_id, dest):
    """Copy runs/<run_id>/shards/* from the Volume to a local folder (no compute)."""
    d = Path(dest) / "shards"
    d.mkdir(parents=True, exist_ok=True)
    try:
        entries = results_vol.listdir(f"runs/{run_id}/shards")
    except Exception:  # noqa: BLE001
        entries = []
    for e in entries:
        name = e.path.rsplit("/", 1)[-1]
        if name.endswith(".tmp"):
            continue
        b = _vol_bytes(e.path)
        if b is not None:
            (d / name).write_bytes(b)
    return Path(dest)


def _local_bundle():
    bdir = C.verify_bundle(ZIP_LOCAL, tempfile.mkdtemp(prefix="bundle_local_"))
    return bdir, C.import_frozen(bdir)


def _latest_speedtest(gk):
    b = _vol_bytes(f"speedtests/{gk}/latest.json")
    return json.loads(b) if b else None


def estimate_table(st_by_gpu, n_conditions, n_shards, conds_per_batch=DEFAULT_CONDS_PER_BATCH):
    """Rows for H100 and B200 (and any GPU with a speedtest). Measured when a speedtest exists for that GPU."""
    out = []
    h100 = st_by_gpu.get("H100")
    for gk in ["H100", "B200"] + [g for g in st_by_gpu if g not in ("H100", "B200")]:
        st = st_by_gpu.get(gk)
        if st:
            spc = (st.get("probe") or {}).get("s_per_cond") or st["s_per_cond_measured"]
            label, load = "measured (speedtest)", st["load_s"]
            rngs = [(spc, label)]
        elif gk == "B200" and h100:
            hs = (h100.get("probe") or {}).get("s_per_cond") or h100["s_per_cond_measured"]
            # UNMEASURED: B200 has ~2.4x H100 memory bandwidth but HF generate is partly Python/launch bound
            rngs = [(hs / 1.6, "estimate: H100 measured / 1.6 (optimistic)"), (hs / 1.0, "estimate: same as H100 (pessimistic)")]
            load = h100["load_s"]
        else:
            spc = C.T4_PILOT_S_PER_COND / C.FALLBACK_SPEEDUP.get(gk, 7.0)
            rngs = [(spc, f"estimate: T4 pilot 344 s / {C.FALLBACK_SPEEDUP.get(gk, 7.0):g} (unbatched, unmeasured)")]
            load = LOAD_S_FALLBACK
        for spc, label in rngs:
            p = C.plan_cost(n_conditions, spc, n_shards, gk, CPU_CORES, MEM_GIB, load, BOOT_S_EST)
            p["label"] = label
            out.append(p)
    return out


def print_estimates(rows):
    print(f"{'GPU':6} {'s/cond':>7} {'$/h':>6} {'GPU-h':>6} {'$ est':>7} {'wall min':>8}  basis")
    for p in rows:
        print(f"{p['gpu']:6} {p['s_per_cond']:7.1f} {p['usd_per_hour']:6.2f} {p['billed_gpu_hours']:6.2f} {p['usd']:7.2f} "
              f"{p['wall_minutes']:8.1f}  {p['label']}")


# =================================================================================================================
# local entrypoints (modal run ...)
# =================================================================================================================
@app.local_entrypoint()
def download():
    m = download_weights_remote.remote()
    print(f"weights: {m['total_gb']} GB, revision {m['revision']}")


@app.local_entrypoint()
def speedtest(gpu: str = "H100!", conditions: str = "pair2", conds_per_batch: int = DEFAULT_CONDS_PER_BATCH,
              probe: bool = True, n_shards: int = 10):
    if C.gpu_key(gpu) not in ("H100", "B200", "H200", "A100-80GB", "RTX-PRO-6000", "L40S"):
        raise SystemExit("pick a >=48 GB GPU")
    fn = speedtest_remote.with_options(gpu=gpu)
    res = fn.remote(gpu, conditions, conds_per_batch, probe, "")
    print("\n=== speedtest (MEASURED on", res["gpu_name"], ") ===")
    for k in ["verify_s", "load_s", "prefill_s_first_batch", "decode_steps_per_s", "agg_tok_per_s", "s_per_cond_measured",
              "probe", "padding_check", "function_wall_s", "cost_this_speedtest_est"]:
        print(f"  {k:24} {res[k]}")
    print("  pilot comparison:", res["pilot_compare"]["verdict"], res["pilot_compare"]["flags"])
    st = {g: s for g in ("H100", "B200") if (s := _latest_speedtest(g))}
    st[res["gpu_key"]] = res
    print(f"\n=== tier A ({C.TIER_A_N_CONDITIONS} conditions) on {n_shards} parallel GPUs ===")
    print_estimates(estimate_table(st, C.TIER_A_N_CONDITIONS, n_shards, conds_per_batch))


@app.local_entrypoint()
def run_tier_a(run_id: str = "tierA_v1", n_shards: int = 10, gpu: str = "H100", conds_per_batch: int = DEFAULT_CONDS_PER_BATCH,
               max_usd: float = 25.0, max_gpu_hours: float = 6.0, s_per_cond: float = 0.0, allow_partial: bool = False,
               dry_run: bool = False, takeover: bool = False):
    """--takeover: resume immediately even if a previous launch of this run was killed <15 min ago (only use it
    when `modal app list` shows no running cellgemma-thyroid app)."""
    if n_shards < 1 or n_shards > MAX_CONCURRENCY:
        raise SystemExit(f"--n-shards must be 1..{MAX_CONCURRENCY} (Starter plan GPU concurrency)")
    gk = C.gpu_key(gpu)
    bdir, rc = _local_bundle()
    conds = C.load_tier_a_conditions(rc, bdir)
    assert len(conds) == C.TIER_A_N_CONDITIONS
    tmp = Path(tempfile.mkdtemp(prefix=f"run_{run_id}_"))
    _mirror_run(run_id, tmp)
    done = C.done_keys_in_run(tmp)
    spent, billed_h = C.spent_usd_so_far(tmp), C.billed_seconds_so_far(tmp) / 3600
    shards = C.shard_conditions(conds, n_shards)
    todo_per = [sum(1 for ln, dr in s if C.missing_reps(ln, dr, done)) for s in shards]
    active = [k for k, n in enumerate(todo_per) if n]
    st = _latest_speedtest(gk)
    if s_per_cond > 0:
        spc, basis, load = s_per_cond, "--s-per-cond (user supplied)", (st or {}).get("load_s", LOAD_S_FALLBACK)
    elif st:
        spc = (st.get("probe") or {}).get("s_per_cond") or st["s_per_cond_measured"]
        basis, load = f"measured speedtest {st['utc']} on {st['gpu_name']}", st["load_s"]
    else:
        spc = C.T4_PILOT_S_PER_COND / C.FALLBACK_SPEEDUP.get(gk, 7.0)
        basis, load = "UNMEASURED fallback (no speedtest yet)", LOAD_S_FALLBACK
        if not dry_run:
            raise SystemExit(f"no speedtest for {gk} on the Volume: run ::speedtest --gpu {gpu} first, or pass --s-per-cond")
    rate = C.usd_per_second(gpu, CPU_CORES, MEM_GIB)
    n_todo = sum(todo_per)
    ok, plan, why = C.prelaunch_check(n_todo, spc, max(1, len(active)), gpu, CPU_CORES, MEM_GIB, load, max_usd,
                                      max_gpu_hours, spent, billed_h, allow_partial, MAX_CONCURRENCY)
    print(f"run {run_id}: {len(done)} rows already done; {n_todo} conditions to run on {len(active)} shard(s) of {n_shards}; "
          f"s/cond {spc:.1f} ({basis}); {gk} ${rate * 3600:.2f}/h incl. {CPU_CORES:g} cores + {MEM_GIB} GiB")
    print(f"estimate: {plan.get('billed_gpu_hours', 0):.2f} GPU-h, ${plan.get('usd', 0):.2f}, ~{plan.get('wall_minutes', 0):.0f} min wall; "
          f"spent so far ${spent:.2f}; cap ${max_usd:.2f} / {max_gpu_hours:g} GPU-h -> {why}")
    print_estimates(estimate_table({gk: st} if st else {}, n_todo, max(1, len(active)), conds_per_batch))
    if dry_run or not ok:
        print("dry run: nothing launched" if dry_run else "NOT launched"); return
    budget_s = C.per_shard_budget_seconds(max_usd - spent, max_gpu_hours - billed_h, len(active), rate, BOOT_S_EST)
    if budget_s < load + 2 * spc * conds_per_batch:
        raise SystemExit(f"per-shard budget {budget_s:.0f}s is below load + 2 batches; use fewer shards or a larger cap")
    timeout = int(min(24 * 3600, max(300, budget_s)))        # HARD stop per container (Modal kills it)
    launch_id = uuid.uuid4().hex[:12]
    w = shard_worker.with_options(gpu=gpu, timeout=timeout, max_containers=len(active))
    print(f"launch {launch_id}: {len(active)} containers, per-shard budget {budget_s:.0f}s (~${budget_s * rate:.2f}), hard timeout {timeout}s")
    calls = [(k, w.spawn(run_id, k, n_shards, launch_id, budget_s, rate, spc, conds_per_batch, takeover)) for k in active]
    for k, c in calls:
        try:
            print(f"shard {k}:", c.get())
        except Exception as e:  # noqa: BLE001
            print(f"shard {k}: FAILED/TIMEOUT {type(e).__name__}: {str(e)[:200]} (rows so far are checkpointed)")
    _mirror_run(run_id, tmp)
    print(f"after launch: {len(C.done_keys_in_run(tmp))} rows done; spent ~${C.spent_usd_so_far(tmp):.2f} (estimate from container wall time)")


@app.local_entrypoint()
def status(run_id: str = "tierA_v1"):
    tmp = _mirror_run(run_id, tempfile.mkdtemp(prefix="status_"))
    for p in sorted((tmp / "shards").glob("*.state.json")):
        s = json.loads(p.read_text())
        print(f"{p.name:34} {s.get('status'):12} remaining {s.get('remaining')} | ~${s.get('usd_total_est', 0):.2f} | "
              f"{s.get('avg_s_per_condition', '')} s/cond | {s.get('heartbeat_utc')}")
    print(f"rows done: {len(C.done_keys_in_run(tmp))} / {C.TIER_A_N_CONDITIONS * C.REPEATS}; spent est ${C.spent_usd_so_far(tmp):.2f}")
    for gk in ("H100", "B200"):
        st = _latest_speedtest(gk)
        if st: print(f"speedtest {gk}: {st['s_per_cond_measured']} s/cond (probe {st.get('probe')}) load {st['load_s']} s, {st['utc']}")


@app.local_entrypoint()
def gather(run_id: str = "tierA_v1", dest: str = ""):
    dest = Path(dest) if dest else HERE / "outputs" / run_id
    _mirror_run(run_id, dest)
    bdir, rc = _local_bundle()
    conds = C.load_tier_a_conditions(rc, bdir)
    out = dest / "cellgemma_raw_outputs.csv"
    n = C.merge_shards(dest, out, C.fields_for(rc))
    rows = list(csv.DictReader(open(out, newline="")))
    print(f"merged {n} rows -> {out}")
    print("completeness:", C.completeness(rows, conds))
    pilot = list(csv.DictReader(open(PILOT_LOCAL, newline="")))
    print(C.format_compare(C.compare_to_pilot(rows, pilot, rc.parse_signed, restrict_to_overlap=True)))
    print("next: python scripts/score_cellgemma_outputs.py", out, "<out_prefix>   (run from the project root)")


# =================================================================================================================
# plain-python CLI (no Modal calls): plan / validate / check-env
# =================================================================================================================
def _cli():
    ap = argparse.ArgumentParser(description="local tools (no Modal calls)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan", help="dry run: shard plan + cost estimate, no Modal")
    p.add_argument("--n-shards", type=int, default=10); p.add_argument("--gpu", default="H100")
    p.add_argument("--max-usd", type=float, default=25.0); p.add_argument("--max-gpu-hours", type=float, default=6.0)
    p.add_argument("--s-per-cond", type=float, default=0.0); p.add_argument("--load-s", type=float, default=LOAD_S_FALLBACK)
    p.add_argument("--speedtest-json", default="", help="a downloaded speedtests/<GPU>/latest.json")
    p.add_argument("--conds-per-batch", type=int, default=DEFAULT_CONDS_PER_BATCH)
    v = sub.add_parser("validate", help="compare a CSV with results/pilot diagnostics")
    v.add_argument("--csv", required=True); v.add_argument("--all", action="store_true", help="do not restrict to overlapping conditions")
    mg = sub.add_parser("merge", help="merge shard CSVs downloaded with `modal volume get` (expects <dir>/shards/*.csv)")
    mg.add_argument("--dir", required=True)
    sub.add_parser("check-env", help="report whether Modal token env vars are set (values never printed)")
    a = ap.parse_args()
    if a.cmd == "check-env":
        for k in ("MODAL_TOKEN_ID", "MODAL_TOKEN_SECRET"):
            print(f"{k}: {'set' if os.environ.get(k) else 'NOT set'}")
        print("CELLGEMMA_HF_SECRET:", os.environ.get("CELLGEMMA_HF_SECRET") or "(none; model is public)")
        return
    bdir, rc = _local_bundle()
    print(f"bundle hash check: OK ({len(C.EXPECTED_SHA256)} files + zip)")
    if a.cmd == "merge":
        conds = C.load_tier_a_conditions(rc, bdir)
        out = Path(a.dir) / "cellgemma_raw_outputs.csv"
        n = C.merge_shards(a.dir, out, C.fields_for(rc))
        rows = list(csv.DictReader(open(out, newline="")))
        print(f"merged {n} rows -> {out}; completeness {C.completeness(rows, conds)}")
        pilot = list(csv.DictReader(open(PILOT_LOCAL, newline="")))
        print(C.format_compare(C.compare_to_pilot(rows, pilot, rc.parse_signed)))
        return
    if a.cmd == "validate":
        rows = list(csv.DictReader(open(a.csv, newline="")))
        pilot = list(csv.DictReader(open(PILOT_LOCAL, newline="")))
        print(C.format_compare(C.compare_to_pilot(rows, pilot, rc.parse_signed, restrict_to_overlap=not a.all)))
        return
    conds = C.load_tier_a_conditions(rc, bdir)
    shards = C.shard_conditions(conds, a.n_shards)
    print(f"tier A: {len(conds)} conditions x {C.REPEATS} reps = {len(conds) * C.REPEATS} generations; {a.n_shards} shards")
    for k, s in enumerate(shards):
        print(f"  shard {k:2d}: {len(s):3d} conditions | first {s[0][0]['cell_line']} x {s[0][1]['drug_name']} | "
              f"last {s[-1][0]['cell_line']} x {s[-1][1]['drug_name']}")
    st = json.loads(Path(a.speedtest_json).read_text()) if a.speedtest_json else None
    gk = C.gpu_key(a.gpu)
    if a.s_per_cond > 0:
        spc, basis, load = a.s_per_cond, "--s-per-cond", a.load_s
    elif st:
        spc, basis, load = (st.get("probe") or {}).get("s_per_cond") or st["s_per_cond_measured"], "measured speedtest", st["load_s"]
    else:
        spc, basis, load = C.T4_PILOT_S_PER_COND / C.FALLBACK_SPEEDUP.get(gk, 7.0), "UNMEASURED fallback (T4 344 s / 11)", a.load_s
    ok, plan, why = C.prelaunch_check(len(conds), spc, a.n_shards, a.gpu, CPU_CORES, MEM_GIB, load, a.max_usd, a.max_gpu_hours,
                                      allow_partial=False, max_concurrency=MAX_CONCURRENCY)
    rate = C.usd_per_second(a.gpu, CPU_CORES, MEM_GIB)
    print(f"\n{gk}: ${rate * 3600:.4f}/h (GPU ${C.MODAL_GPU_USD_PER_S[gk] * 3600:.4f}/h + {CPU_CORES:g} cores + {MEM_GIB} GiB; {C.PRICES_FETCHED})")
    print(f"s/cond {spc:.1f} [{basis}] -> {plan.get('billed_gpu_hours', 0):.2f} GPU-h, ${plan.get('usd', 0):.2f}, "
          f"~{plan.get('wall_minutes', 0):.0f} min wall | guard: {'WOULD LAUNCH' if ok else 'WOULD NOT LAUNCH'} ({why})")
    if ok:
        b = C.per_shard_budget_seconds(a.max_usd, a.max_gpu_hours, a.n_shards, rate, BOOT_S_EST)
        print(f"per-shard budget {b:.0f}s (~${b * rate:.2f}); hard container timeout {int(min(86400, max(300, b)))}s")
    print("\nestimates for tier A (all ESTIMATES unless a speedtest json is given):")
    print_estimates(estimate_table({gk: st} if st else {}, len(conds), a.n_shards, a.conds_per_batch))
    print("\nscenario table (s/cond is the unknown; batched HF on H100 is unmeasured):")
    for spc_s in (31.3, 15.0, 8.0, 5.0):
        for g in ("H100", "B200"):
            pc = C.plan_cost(len(conds), spc_s if g == "H100" else spc_s / 1.3, a.n_shards, g, CPU_CORES, MEM_GIB, load, BOOT_S_EST)
            print(f"  {g:5} {pc['s_per_cond']:5.1f} s/cond -> {pc['billed_gpu_hours']:5.2f} GPU-h  ${pc['usd']:6.2f}  ~{pc['wall_minutes']:5.1f} min wall")


if __name__ == "__main__":
    _cli()
