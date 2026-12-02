"""CellGemma speed test on a plain GPU box (Runpod pod). Port of modal/modal_cellgemma.py::speedtest_remote, no Modal.
Conditions: B-CPAP x Docetaxel + B-CPAP x Gemcitabine, R=3, frozen settings (CONC 5 uM, T 0.7, 1024 new tokens,
SEED 20261202), native bf16. Generations use the batched left-padded runner in cellgemma_core.py.
Usage (on the pod): python speedtest_runpod.py --work /workspace/st [--probe 8,16]"""
import argparse, csv, json, os, sys, time, tempfile
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--work", default="/workspace/st")
ap.add_argument("--weights", default="/workspace/weights")
ap.add_argument("--probe", default="8", help="comma list of conds-per-call throughput probes (not saved as results)")
ap.add_argument("--no-download", action="store_true", help="weights already fetched (parallel curl, sha256-checked) into --weights")
ap.add_argument("--price-per-h", type=float, default=0.0)
a = ap.parse_args()
W = Path(a.work); sys.path.insert(0, str(W))
import cellgemma_core as C  # noqa: E402

T0 = time.time()
log = open(W / "speedtest_log.txt", "a")
def P(*x):
    s = " ".join(str(y) for y in x); print(s, flush=True); log.write(s + "\n"); log.flush()

res = dict(utc_start=C.now_utc(), price_per_h=a.price_per_h)
# 1) weights (pinned revision, only the files we use)
from huggingface_hub import snapshot_download
t = time.time()
if a.no_download:
    wdir = a.weights; res["download_s"] = None
else:
    wdir = snapshot_download(C.MODEL_ID, revision=C.MODEL_REVISION, local_dir=a.weights, allow_patterns=C.MODEL_ALLOW_PATTERNS)
    res["download_s"] = round(time.time() - t, 1)
res["weights_gb"] = round(sum(p.stat().st_size for p in Path(wdir).rglob("*") if p.is_file()) / 1e9, 2)
P(f"[weights] {res['weights_gb']} GB in {res['download_s']} s")
# 2) frozen bundle hash check + import
t = time.time()
bdir = C.verify_bundle(W / "run_bundle.zip", tempfile.mkdtemp(prefix="bundle_"))
rc = C.import_frozen(bdir)
res["verify_s"] = round(time.time() - t, 2)
P(f"[bundle] hash check vs frozen manifest: OK ({len(C.EXPECTED_SHA256)} files + zip sha256)")
conds = C.load_tier_a_conditions(rc, bdir)
assert len(conds) == C.TIER_A_N_CONDITIONS
want = [("B-CPAP", "Docetaxel"), ("B-CPAP", "Gemcitabine")]
sel = [next((ln, dr) for ln, dr in conds if ln["cell_line"] == c and dr["drug_name"] == d) for c, d in want]
# 3) model, native bf16
import torch, transformers
from transformers import AutoModelForCausalLM, AutoTokenizer, LogitsProcessor, LogitsProcessorList
t = time.time()
tok = AutoTokenizer.from_pretrained(wdir)
model = AutoModelForCausalLM.from_pretrained(wdir, dtype=torch.bfloat16, device_map="cuda", low_cpu_mem_usage=True).eval()
torch.cuda.synchronize(); res["load_s"] = round(time.time() - t, 1)
dts = {str(p.dtype) for p in model.parameters()}
assert dts == {"torch.bfloat16"} and torch.cuda.is_bf16_supported(), dts
rc.preflight_finite(tok, model)
gpu = torch.cuda.get_device_name(0); libs = f"transformers {transformers.__version__}; torch {torch.__version__}"
res.update(gpu_name=gpu, libs=libs, weights_mem_gb=round(torch.cuda.memory_allocated() / 1e9, 2))
P(f"[model] {gpu} | {libs} | load {res['load_s']} s | weights on GPU {res['weights_mem_gb']} GB")

class Trip(LogitsProcessor):
    def __init__(self): self.bad = None
    def __call__(self, ids, scores):
        b = (torch.isnan(scores) | torch.isposinf(scores)).any(); self.bad = b if self.bad is None else (self.bad | b); return scores

items = []
for ln, dr in sel:
    p = rc.build_prompt(dr["drug_name"], dr["smiles"], C.CONC_UM, ln["source"], ln["mean_global"])
    ids = tok(rc.wrap_turn(p), add_special_tokens=False)["input_ids"]; assert ids[0] == 2
    items.append(dict(ln=ln, dr=dr, todo=[0, 1, 2], ids=ids, plen=len(ids)))
P("[prompts]", [(i["ln"]["cell_line"], i["dr"]["drug_name"], i["plen"]) for i in items])
# 4) prefill timing (max_new_tokens=1, same 6-row padded batch), not saved
_, prefill_s, plen, nrows = C.generate_batched(tok, model, items, 1, max_new_tokens=1)
_, prefill_s, plen, nrows = C.generate_batched(tok, model, items, 1, max_new_tokens=1)    # 2nd = warm
res.update(prefill_s=round(prefill_s, 2), prefill_rows=nrows, padded_len=plen,
           prefill_tok_per_s=round(sum(i["plen"] * 3 for i in items) / prefill_s, 0))
P(f"[prefill] {nrows} rows x {plen} padded tokens: {prefill_s:.2f} s ({res['prefill_tok_per_s']:.0f} prompt tok/s)")
# 5) THE speed test: both conditions x 3 reps in ONE batched call, frozen sampling; saved
seed = C.batch_seed(items); tw = Trip(); torch.cuda.reset_peak_memory_stats()
per, dt, plen, nrows = C.generate_batched(tok, model, items, seed, logits_processor=LogitsProcessorList([tw]))
peak = torch.cuda.max_memory_allocated() / 1e9
fin_ok = not (tw.bad is not None and bool(tw.bad.item()))
newtok = [x[1] for r in per for x in r]
steps = max(newtok)
rows = []
for b, rr in zip(items, per):
    for r, (text, ntok, fin) in zip(b["todo"], rr):
        up, dn = rc.parse_signed(text)
        rows.append(dict(model_id=b["ln"]["model_id"], cell_line=b["ln"]["cell_line"], drug_id=b["dr"]["drug_id"], drug_name=b["dr"]["drug_name"],
                         conc_uM=f"{C.CONC_UM:g}", rep=r, seed=seed, mode="bf16-runpod-batched", prompt_tokens=b["plen"], new_tokens=ntok,
                         finished_eos=int(fin), gen_seconds_batch=round(dt, 2), batch_size=nrows, n_up=len(up), n_down=len(dn), raw_text=text,
                         utc_time=C.now_utc(), finite_ok=int(fin_ok), agg_tok_per_s=round(sum(newtok) / dt, 2),
                         steps_per_s=round(steps / dt, 2), peak_mem_gb=round(peak, 2), platform="runpod",
                         compute=f"bf16 native weights+compute, 1x {gpu}, HF batched generate (left pad), {len(items)} cond/call",
                         libs=libs, error="", conds_in_batch=len(items), s_per_condition_amortized=round(dt / len(items), 2),
                         gpu_name=gpu, shard="speedtest", run_id="runpod_speedtest"))
C.append_rows(W / "speedtest_rows.csv", rows, C.fields_for(rc))
res.update(gen_s=round(dt, 2), seqs=nrows, new_tokens=newtok, finite_ok=fin_ok, peak_mem_gb=round(peak, 2),
           s_per_cond_batched2=round(dt / len(items), 2), decode_steps_per_s=round((steps - 1) / max(1e-6, dt - prefill_s), 2),
           agg_tok_per_s=round(sum(newtok) / dt, 1))
P(f"[gen] 2 cond x 3 reps in one call: {dt:.1f} s -> {dt/2:.1f} s/condition | new tokens {newtok} | decode {res['decode_steps_per_s']} steps/s, "
  f"{res['agg_tok_per_s']} tok/s aggregate | peak {peak:.1f} GB | finite {fin_ok}")
# 6) padding sanity on the real model: greedy 32 tokens, shorter prompt alone vs padded next to the longer one
sh, lo = sorted(items, key=lambda x: x["plen"])
s1, _, _, _ = C.generate_batched(tok, model, [dict(sh, todo=[0])], 0, max_new_tokens=32, do_sample=False)
s2, _, _, _ = C.generate_batched(tok, model, [dict(lo, todo=[0]), dict(sh, todo=[0])], 0, max_new_tokens=32, do_sample=False)
ta, tb = s1[0][0][0].split(), s2[1][0][0].split()
agree = next((i for i, (x, y) in enumerate(zip(ta, tb)) if x != y), min(len(ta), len(tb)))
res["padding_check"] = dict(pad_tokens=lo["plen"] - sh["plen"], identical=(ta == tb), identical_prefix_words=agree, of=max(len(ta), len(tb)))
P("[padding check, greedy 32 tok]", res["padding_check"])
# 7) throughput probes at production batch sizes (prompts repeated), sampled, NOT saved as results
res["probes"] = []
for n in [int(x) for x in a.probe.split(",") if x.strip()]:
    fill = [dict(items[i % len(items)]) for i in range(n)]
    torch.cuda.reset_peak_memory_stats()
    try:
        _, pdt, _, prow = C.generate_batched(tok, model, fill, 12345 + n)
        pr = dict(conds=n, seqs=prow, seconds=round(pdt, 2), s_per_cond=round(pdt / n, 2), peak_gb=round(torch.cuda.max_memory_allocated() / 1e9, 2))
    except Exception as e:
        pr = dict(conds=n, error=f"{type(e).__name__}: {str(e)[:200]}"); torch.cuda.empty_cache()
    res["probes"].append(pr); P("[probe]", pr)
    json.dump(res, open(W / "speedtest.json", "w"), indent=1)
# 8) pilot comparison (small n!)
pilot = list(csv.DictReader(open(W / "pilot_raw_outputs.csv", newline="")))
cmp = C.compare_to_pilot(rows, pilot, rc.parse_signed)
res["pilot_compare"] = dict(verdict=cmp["verdict"], flags=cmp["flags"], new=cmp["new"], pilot=cmp["pilot"])
P(C.format_compare(cmp))
res["script_wall_s"] = round(time.time() - T0, 1); res["utc_end"] = C.now_utc()
json.dump(res, open(W / "speedtest.json", "w"), indent=1)
P("SPEEDTEST DONE", res["script_wall_s"], "s")
