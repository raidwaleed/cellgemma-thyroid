#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2 (notes/EXPLORATORY_PROTOCOL_thyroid_round2.md, section 7): GPU runner for the
13 new CellGemma conditions (13 x 3 repeats = 39 generations, all at 5 uM). LOCKED (hashes in notes/EXPLORATORY_thyroid_round2_LOCK_SHA256.txt), NOT RUN. Running it costs money and
needs Raidh's approval of a quote (protocol D5).

Built on modal/cellgemma_core.py and the hash-checked frozen run_cellgemma.py inside run_bundle.zip, exactly as
runpod/run_shard_runpod.py (same prompt builder, decoding settings, seed formula, batching, checkpointing). Differences:
  * the grid is data/EXPLORATORY_thyroid_round2/new_run_conditions.tsv (13 line-drug conditions): 10 conditions with the 7 drugs
    that are not in the 146-drug panel (structures from new_drug_smiles.tsv) and 3 bridging conditions with panel drugs
    (regenerated only to check drift; their prompts must equal the original ones: verified by --plan);
  * one shard; run id EXPLORATORY_round2; new drugs get drug_id 'R2_<NAME>'.
Frozen settings: model google/cellgemma-e4b at revision 6212145e0131d3744171739ea5232afc6aaa7c76, native bf16, CONC 5 uM, T 0.7,
top_k 64 and top_p 0.95 (from the model's generation config), 1024 new tokens, base seed 20261202, 3 repeats, transformers==5.25.0.

  --plan      no model, no GPU: print and hash the 13 prompts, check the bridging prompts against the original runs; exit.
  CG_FAKE=1   swap the model for a fake generator (CPU logic test; writes rows that look real but carry no model output).
Resumable: only missing conditions/repeats run on restart (rows are appended and fsynced after every generate call).
"""
import argparse, csv, hashlib, json, os, sys, tempfile, time
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--work", default="/root/st")
ap.add_argument("--weights", default="/root/weights")
ap.add_argument("--cpb", type=int, default=16, help="conditions per generate call (13 conditions fit in one call)")
ap.add_argument("--run-id", default="EXPLORATORY_round2")
ap.add_argument("--price-per-h", type=float, default=0.0)
ap.add_argument("--plan", action="store_true", help="print and hash the prompts, check the bridging prompts, then exit")
ap.add_argument("--conditions", default="", help="override path of new_run_conditions.tsv")
ap.add_argument("--smiles", default="", help="override path of new_drug_smiles.tsv")
a = ap.parse_args()
HERE = Path(__file__).resolve().parent
REPO = HERE.parent
W = Path(a.work)
sys.path.insert(0, str(W))
sys.path.insert(0, str(REPO / "modal"))
import cellgemma_core as C  # noqa: E402


def data_file(arg, name):
    for p in ([Path(arg)] if arg else []) + [W / name, REPO / "data" / "EXPLORATORY_thyroid_round2" / name]:
        if p.exists():
            return p
    raise SystemExit("cannot find %s (looked in %s and the repo data folder)" % (name, W))


FAKE = os.environ.get("CG_FAKE") == "1"
run_dir = W / a.run_id
csv_path = C.shard_csv_path(run_dir, 0, 1)
state_path = C.shard_state_path(run_dir, 0, 1)
csv_path.parent.mkdir(parents=True, exist_ok=True)
logf = open(run_dir / "shard_00.log", "a")


def P(*x):
    s = f"[{C.now_utc()}] " + " ".join(str(y) for y in x)
    print(s, flush=True)
    logf.write(s + "\n")
    logf.flush()


T0 = time.time()
bdir = Path(C.verify_bundle(W / "run_bundle.zip", tempfile.mkdtemp(prefix="bundle_")))
rc = C.import_frozen(bdir)


def build_conditions():
    import pandas as pd
    cond = pd.read_csv(data_file(a.conditions, "new_run_conditions.tsv"), sep="\t", dtype=str)
    smi = pd.read_csv(data_file(a.smiles, "new_drug_smiles.tsv"), sep="\t", dtype=str).set_index("drug")
    panel = pd.read_csv(bdir / "drug_panel.csv")
    lines = {}
    for f in sorted((bdir / "cellgemma_inputs_tahoe_scale").glob("ACH-*.json")):
        d = json.load(open(f))
        lines[d["cell_line"]] = d
    out = []
    for r in cond.itertuples():
        ln = lines[r.line]
        if r.drug_source == "panel":
            row = panel[panel.drug_name == r.drug]
            assert len(row) == 1, r.drug
            row = row.iloc[0]
            dr = dict(drug_id=str(row.gdsc_drug_id), drug_name=row.drug_name, smiles=row.smiles)
        else:
            dr = dict(drug_id="R2_" + r.drug.upper(), drug_name=r.drug, smiles=smi.loc[r.drug, "model_smiles"])
            assert r.drug not in set(panel.drug_name), "a 'new' drug is already in the panel: " + r.drug
        out.append((ln, dr))
    assert len(out) == 13 and len({(l["model_id"], d["drug_id"]) for l, d in out}) == 13
    return out


conds = build_conditions()


def prompt_of(ln, dr):
    return rc.build_prompt(dr["drug_name"], dr["smiles"], C.CONC_UM, ln["source"], ln["mean_global"])


if a.plan:
    orig = {}
    for ln, dr in C.load_tier_a_conditions(rc, bdir, max_run_order=10 ** 6, gdsc2_only=False, controls=True):
        orig[(ln["model_id"], dr["drug_name"])] = prompt_of(ln, dr)
    ok_all = True
    for ln, dr in conds:
        p = prompt_of(ln, dr)
        h = hashlib.sha256(p.encode()).hexdigest()
        same = None
        if (ln["model_id"], dr["drug_name"]) in orig:
            same = orig[(ln["model_id"], dr["drug_name"])] == p
            ok_all &= bool(same)
        print("%-7s %-10s id=%-14s prompt sha256 %s... chars %6d | identical to the original run's prompt: %s" % (
            ln["cell_line"], dr["drug_name"], dr["drug_id"], h[:16], len(p), same))
    print("bridging prompts identical to the originals:", ok_all, "| conditions:", len(conds), "| generations:", 3 * len(conds))
    sys.exit(0 if ok_all else 1)

fields = C.fields_for(rc)
C.repair_tail(csv_path)
done = {C.row_key(r) for r in C.read_rows(csv_path)}
P(f"bundle verified; {len(conds)} conditions; rows already done {len(done)}")
st = C.read_json(state_path, default=None) or dict(run_id=a.run_id, shard=0, n_shards=1, n_conditions=len(conds), calls=[], sessions=[])
sess = dict(start_utc=C.now_utc(), rows_done_at_start=len(done))
st["sessions"].append(sess)

if FAKE:
    import random

    class _T:
        pad_token_id = 0

        def __call__(self, s, add_special_tokens=False):
            return {"input_ids": [2] + [5] * (len(s) // 10)}

    tok = _T()
    model = None
    gpu = "FAKE"
    libs = "fake"

    def gen(batch, seed):
        rnd = random.Random(seed)
        per = [[(" ".join(f"+G{rnd.randint(0, 900)}" for _ in range(30)) + " " + " ".join(f"-G{rnd.randint(0, 900)}" for _ in range(30)),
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
    gpu = torch.cuda.get_device_name(0)
    libs = f"transformers {transformers.__version__}; torch {torch.__version__}"
    sess["load_s"] = round(time.time() - t, 1)
    P(f"model {gpu} | {libs} | load {sess['load_s']} s")

    class Trip(LogitsProcessor):
        def __init__(self):
            self.bad = None

        def __call__(self, ids, scores):
            b = (torch.isnan(scores) | torch.isposinf(scores)).any()
            self.bad = b if self.bad is None else (self.bad | b)
            return scores

    def gen(batch, seed):
        tw = Trip()
        torch.cuda.reset_peak_memory_stats()
        per, dt, plen, n = C.generate_batched(tok, model, batch, seed, logits_processor=LogitsProcessorList([tw]))
        return per, dt, plen, n, not (tw.bad is not None and bool(tw.bad.item())), torch.cuda.max_memory_allocated() / 1e9

items = []
st["prompt_sha256"] = {}
for ln, dr in conds:
    todo = C.missing_reps(ln, dr, done)
    p = prompt_of(ln, dr)
    st["prompt_sha256"]["%s|%s" % (ln["cell_line"], dr["drug_name"])] = hashlib.sha256(p.encode()).hexdigest()
    if not todo:
        continue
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
        import torch
        torch.cuda.empty_cache()
        P(f"OOM with {len(batch)} conds -> splitting")
        h = len(batch) // 2
        run_batch(batch[:h])
        run_batch(batch[h:])
        return
    newtok = [x[1] for r in per for x in r]
    steps = max(newtok)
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
                             shard="0/1", run_id=a.run_id))
    C.append_rows(csv_path, rows, fields)
    st["calls"].append(dict(utc=C.now_utc(), conds=len(batch), rows=len(rows), seconds=round(dt, 2), padded_len=plen,
                            peak_gb=round(peak, 2), finite_ok=fin_ok, seed=seed))
    st["rows_done"] = len(C.read_rows(csv_path))
    st["updated_utc"] = C.now_utc()
    C.write_json_atomic(state_path, st)
    P(f"call {len(st['calls'])}: {len(batch)} conds/{len(rows)} rows in {dt:.1f} s ({dt / len(batch):.2f} s/cond), peak {peak:.1f} GB, "
      f"finite {fin_ok}; rows {st['rows_done']}/{3 * len(conds)}")


for b in batches:
    run_batch(b)
done = {C.row_key(r) for r in C.read_rows(csv_path)}
missing = [(ln["cell_line"], dr["drug_name"]) for ln, dr in conds if C.missing_reps(ln, dr, done)]
sess.update(end_utc=C.now_utc(), wall_s=round(time.time() - T0, 1))
st.update(complete=not missing, missing=missing, rows_done=len(done), updated_utc=C.now_utc())
C.write_json_atomic(state_path, st)
P(f"DONE rows {len(done)}/{3 * len(conds)} missing_conditions {len(missing)} wall {sess['wall_s']} s")
