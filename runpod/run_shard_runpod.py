"""Tier-A shard runner for a plain GPU pod (Runpod). Uses ../modal/cellgemma_core.py (same grid + round-robin sharding
as the Modal wrapper / tier-A notebook: rc.load_conditions(max_run_order=50, controls=True) = 663 conditions,
shard k of N = conds[k::N]). Frozen settings: CONC 5 uM, T 0.7, 1024 new tokens, SEED 20261202, R=3, native bf16.
Checkpoint: every generate call's rows are appended + fsynced to <work>/<run_id>/shards/shard_KK.nNN.csv before the next
call; state JSON rewritten atomically. Resumable: on restart only conditions/reps missing from the shard CSV run.
OOM -> the batch is split in halves (recursively). CG_FAKE=1 swaps the model for a fake generator (CPU logic test)."""
import argparse, json, os, sys, tempfile, time
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--work", default="/root/st")
ap.add_argument("--weights", default="/root/weights")
ap.add_argument("--shard", type=int, required=True)
ap.add_argument("--n-shards", type=int, default=2)
ap.add_argument("--cpb", type=int, default=16, help="conditions per generate call")
ap.add_argument("--run-id", default="tierA_runpod")
ap.add_argument("--price-per-h", type=float, default=0.0)
ap.add_argument("--limit", type=int, default=0, help="only first N conditions of the shard (testing)")
ap.add_argument("--grid", choices=["tierA", "rest_gdsc2"], default="tierA",
                help="tierA = run_order<=50 + DMSO (663 conds, as run 2 Dec 2026); rest_gdsc2 = GDSC2 drugs with run_order>50, "
                     "no DMSO (96 drugs x 13 lines = 1248 conds), completing the preregistered 142-drug GDSC2 set")
a = ap.parse_args()
W = Path(a.work); sys.path.insert(0, str(W)); sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "modal"))
import cellgemma_core as C  # noqa: E402

FAKE = os.environ.get("CG_FAKE") == "1"
run_dir = W / a.run_id
csv_path = C.shard_csv_path(run_dir, a.shard, a.n_shards)
state_path = C.shard_state_path(run_dir, a.shard, a.n_shards)
csv_path.parent.mkdir(parents=True, exist_ok=True)
logf = open(run_dir / f"shard_{a.shard:02d}.log", "a")
def P(*x):
    s = f"[{C.now_utc()}] " + " ".join(str(y) for y in x); print(s, flush=True); logf.write(s + "\n"); logf.flush()

T0 = time.time()
bdir = C.verify_bundle(W / "run_bundle.zip", tempfile.mkdtemp(prefix="bundle_"))
rc = C.import_frozen(bdir)
if a.grid == "tierA":
    conds = C.load_tier_a_conditions(rc, bdir)
    assert len(conds) == C.TIER_A_N_CONDITIONS, len(conds)
else:
    import pandas as _pd
    _pn = _pd.read_csv(Path(bdir) / "drug_panel.csv")
    _rest = {str(i) for i in _pn[(_pn.run_order > 50) & (_pn.gdsc_dataset == "GDSC2")].gdsc_drug_id}
    conds = [c for c in C.load_tier_a_conditions(rc, bdir, max_run_order=10**6, gdsc2_only=True, controls=False)
             if c[1]["drug_id"] in _rest]
    assert len(conds) == C.REST_GDSC2_N_CONDITIONS, len(conds)
mine = C.shard_conditions(conds, a.n_shards)[a.shard]
if a.limit:
    mine = mine[:a.limit]
fields = C.fields_for(rc)
C.repair_tail(csv_path)
done = {C.row_key(r) for r in C.read_rows(csv_path)}
P(f"bundle verified (zip sha256 + {len(C.EXPECTED_SHA256)} files + MANIFEST); grid {a.grid}: {len(conds)} conds; shard {a.shard}/{a.n_shards} "
  f"= {len(mine)} conds; rows already done {len(done)}")

st = C.read_json(state_path, default=None) or dict(run_id=a.run_id, shard=a.shard, n_shards=a.n_shards, n_conditions=len(mine),
                                                  calls=[], sessions=[])
sess = dict(start_utc=C.now_utc(), rows_done_at_start=len(done))
st["sessions"].append(sess)

if FAKE:
    import random
    class _T:
        pad_token_id = 0
        def __call__(self, s, add_special_tokens=False): return {"input_ids": [2] + [5] * (len(s) // 10)}
    tok = _T(); model = None; gpu = "FAKE"; libs = "fake"
    def gen(batch, seed):
        rnd = random.Random(seed)
        per = [[(" ".join(f"+G{rnd.randint(0,900)}" for _ in range(30)) + " " + " ".join(f"-G{rnd.randint(0,900)}" for _ in range(30)),
                 rnd.choice([1024, 300]), rnd.random() < 0.2) for _ in b["todo"]] for b in batch]
        return per, 0.01, max(b["plen"] for b in batch), sum(len(b["todo"]) for b in batch), True, 0.0
else:
    import torch, transformers
    from transformers import AutoModelForCausalLM, AutoTokenizer, LogitsProcessor, LogitsProcessorList
    t = time.time()
    tok = AutoTokenizer.from_pretrained(a.weights)
    model = AutoModelForCausalLM.from_pretrained(a.weights, dtype=torch.bfloat16, device_map="cuda", low_cpu_mem_usage=True).eval()
    torch.cuda.synchronize()
    assert {str(p.dtype) for p in model.parameters()} == {"torch.bfloat16"} and torch.cuda.is_bf16_supported()
    rc.preflight_finite(tok, model)
    gpu = torch.cuda.get_device_name(0); libs = f"transformers {transformers.__version__}; torch {torch.__version__}"
    sess["load_s"] = round(time.time() - t, 1)
    P(f"model {gpu} | {libs} | load {sess['load_s']} s")
    class Trip(LogitsProcessor):
        def __init__(self): self.bad = None
        def __call__(self, ids, scores):
            b = (torch.isnan(scores) | torch.isposinf(scores)).any(); self.bad = b if self.bad is None else (self.bad | b); return scores
    def gen(batch, seed):
        tw = Trip(); torch.cuda.reset_peak_memory_stats()
        per, dt, plen, n = C.generate_batched(tok, model, batch, seed, logits_processor=LogitsProcessorList([tw]))
        return per, dt, plen, n, not (tw.bad is not None and bool(tw.bad.item())), torch.cuda.max_memory_allocated() / 1e9

items = []
for ln, dr in mine:
    todo = C.missing_reps(ln, dr, done)
    if not todo:
        continue
    p = rc.build_prompt(dr["drug_name"], dr["smiles"], C.CONC_UM, ln["source"], ln["mean_global"])
    ids = tok(rc.wrap_turn(p), add_special_tokens=False)["input_ids"]
    assert ids[0] == 2
    items.append(dict(ln=ln, dr=dr, todo=todo, ids=ids, plen=len(ids)))
batches = C.make_batches(items, a.cpb)
P(f"todo: {len(items)} conditions in {len(batches)} calls of <= {a.cpb}")

def is_oom(e):
    return "out of memory" in str(e).lower() or type(e).__name__ == "OutOfMemoryError"

def run_batch(batch):
    seed = C.batch_seed(batch)
    try:
        per, dt, plen, n, fin_ok, peak = gen(batch, seed)
    except Exception as e:
        if not is_oom(e) or len(batch) == 1:
            raise
        import torch; torch.cuda.empty_cache()
        P(f"OOM with {len(batch)} conds -> splitting"); h = len(batch) // 2
        run_batch(batch[:h]); run_batch(batch[h:]); return
    newtok = [x[1] for r in per for x in r]; steps = max(newtok)
    rows = []
    for b, rr in zip(batch, per):
        for r, (text, ntok, fin) in zip(b["todo"], rr):
            up, dn = rc.parse_signed(text)
            rows.append(dict(model_id=b["ln"]["model_id"], cell_line=b["ln"]["cell_line"], drug_id=b["dr"]["drug_id"],
                             drug_name=b["dr"]["drug_name"], conc_uM=f"{C.CONC_UM:g}", rep=r, seed=seed, mode="bf16-runpod-batched",
                             prompt_tokens=b["plen"], new_tokens=ntok, finished_eos=int(fin), gen_seconds_batch=round(dt, 2),
                             batch_size=n, n_up=len(up), n_down=len(dn), raw_text=text, utc_time=C.now_utc(), finite_ok=int(fin_ok),
                             agg_tok_per_s=round(sum(newtok) / dt, 2), steps_per_s=round(steps / dt, 2), peak_mem_gb=round(peak, 2),
                             platform="runpod", compute=f"bf16 native weights+compute, 1x {gpu}, HF batched generate (left pad), "
                             f"{len(batch)} cond/call", libs=libs, error="" if fin_ok else "nonfinite_logits",
                             conds_in_batch=len(batch), s_per_condition_amortized=round(dt / len(batch), 2), gpu_name=gpu,
                             shard=f"{a.shard}/{a.n_shards}", run_id=a.run_id))
    C.append_rows(csv_path, rows, fields)
    st["calls"].append(dict(utc=C.now_utc(), conds=len(batch), rows=len(rows), seconds=round(dt, 2), padded_len=plen,
                            peak_gb=round(peak, 2), finite_ok=fin_ok, seed=seed))
    st["rows_done"] = len(C.read_rows(csv_path)); st["updated_utc"] = C.now_utc()
    C.write_json_atomic(state_path, st)
    P(f"call {len(st['calls'])}: {len(batch)} conds/{len(rows)} rows in {dt:.1f} s ({dt/len(batch):.2f} s/cond), peak {peak:.1f} GB, "
      f"finite {fin_ok}; shard rows {st['rows_done']}/{3*len(mine)}")

for i, b in enumerate(batches):
    run_batch(b)
done = {C.row_key(r) for r in C.read_rows(csv_path)}
missing = [(ln["cell_line"], dr["drug_name"]) for ln, dr in mine if C.missing_reps(ln, dr, done)]
sess.update(end_utc=C.now_utc(), wall_s=round(time.time() - T0, 1))
st.update(complete=not missing, missing=missing, rows_done=len(done), updated_utc=C.now_utc())
C.write_json_atomic(state_path, st)
P(f"SHARD DONE rows {len(done)}/{3*len(mine)} missing_conditions {len(missing)} wall {sess['wall_s']} s")
