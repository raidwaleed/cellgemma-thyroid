# %% [markdown]
# # CellGemma thyroid virtual drug screen: generation only (Stage 1 text), resumable
# NOT executed on a GPU as of 2 Dec 2026 (Asia/Makassar). See notes/PREREGISTRATION.md for the frozen design.
#
# Kaggle (GPU T4 x2): Settings > Accelerator > GPU T4 x2; Internet on. Upload `cellgemma-thyroid-run/` (this file,
#   drug_panel.csv, cellgemma_inputs_tahoe_scale/*.json) as a Kaggle Dataset or via the notebook "Add data".
# Colab (free T4, 1 GPU, 15 GB): use --mode 4bit.
# Model repo google/cellgemma-e4b is public/not gated (checked 2 Dec 2026): no HF token needed.
#
# %% Setup (uncomment in a notebook)
# !pip install -q -U "transformers>=5.20" accelerate safetensors huggingface_hub tokenizers
# !pip install -q -U bitsandbytes          # only for --mode 4bit
#
# %% Usage
#   python run_cellgemma.py --selftest                       # 1 prompt on the shipped A549 control cell; checks format + finiteness
#   python run_cellgemma.py --dry-run                        # CPU only: builds all prompts, counts tokens, loads no model
#   python run_cellgemma.py --pilot 10 --mode fp16-2gpu      # time 10 conditions first, then decide repeats/tier
#   python run_cellgemma.py --max-run-order 50 --repeats 3   # tier A of the panel x 13 lines x 3 repeats
#   (re-run the same command after a crash/timeout: finished conditions are skipped)
import argparse, csv, json, os, re, sys, time, zlib, datetime, glob
from pathlib import Path

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)  # verbatim from google/cellgemma-e4b model card; do not edit

MODEL_ID = "google/cellgemma-e4b"
FIELDS = ["model_id", "cell_line", "drug_id", "drug_name", "conc_uM", "rep", "seed", "mode", "prompt_tokens",
          "new_tokens", "finished_eos", "gen_seconds_batch", "batch_size", "n_up", "n_down", "raw_text", "utc_time"]


def safe_name(name: str) -> str:  # same sanitiser as the official Space (engine.py)
    return re.sub(r"[^A-Za-z0-9 \-()_/+]", "", name or "Custom Compound")[:60].strip()


def build_prompt(drug_name, smiles, conc_uM, source_genes, meanglobal_genes) -> str:
    # Exactly the model-card template: PREAMBLE \n\n perturbation \n\n Source: ... \n\n Mean Global prediction: ... \n Target: 
    pert = f"Drug name: {safe_name(drug_name)}\nDrug SMILES: {smiles}\nConcentration: {conc_uM:g} uM"
    return (f"{PREAMBLE}\n\n{pert}\n\n"
            f"Source: {' '.join(source_genes)}\n\n"
            f"Mean Global prediction: {' '.join(meanglobal_genes)}\n"
            "Target: ")


def wrap_turn(prompt: str) -> str:
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def parse_signed(text: str):
    up, down, seen = [], [], set()
    for t in text.split():
        if len(t) > 1 and t[0] in "+-":
            g = t[1:].upper()
            if g not in seen:
                seen.add(g); (up if t[0] == "+" else down).append(g)
    return up, down


def load_conditions(args):
    import pandas as pd
    panel = pd.read_csv(args.panel).sort_values("run_order")
    panel = panel[panel.run_order <= args.max_run_order]
    if args.gdsc2_only:
        panel = panel[panel.gdsc_dataset == "GDSC2"]
    drugs = [dict(drug_id=str(r.gdsc_drug_id), drug_name=r.drug_name, smiles=r.smiles) for r in panel.itertuples()]
    if args.controls:  # vehicle-like negative control prompt (pre-registered)
        drugs.append(dict(drug_id="CTRL_DMSO", drug_name="DMSO", smiles="CS(C)=O"))
    lines = {}
    for f in sorted(glob.glob(os.path.join(args.inputs, "ACH-*.json"))):
        d = json.load(open(f)); lines[d["model_id"]] = d
    if args.lines:
        keep = set(args.lines.split(","))
        lines = {k: v for k, v in lines.items() if k in keep or v["cell_line"] in keep}
    conds = []
    # order: drugs outer (so a partial run covers many drugs across all lines), lines inner
    for dr in drugs:
        for mid, ln in lines.items():
            conds.append((ln, dr))
    return conds


def done_keys(path):
    keys = set()
    if os.path.exists(path):
        with open(path, newline="") as f:
            for r in csv.DictReader(f):
                keys.add((r["model_id"] if "model_id" in r else "", r["drug_id"], r["conc_uM"], r["rep"]))
    return keys


def load_model(mode):
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer
    tok = AutoTokenizer.from_pretrained(MODEL_ID)
    kw = dict(low_cpu_mem_usage=True)
    def _load(**extra):
        dt = extra.pop("dtype", None)
        try:
            return AutoModelForCausalLM.from_pretrained(MODEL_ID, dtype=dt, **kw, **extra)
        except TypeError:   # older transformers spell it torch_dtype
            return AutoModelForCausalLM.from_pretrained(MODEL_ID, torch_dtype=dt, **kw, **extra)
    if mode == "bf16":              # A10/L4/A100 etc.: ~18 GB (official inference note)
        model = _load(dtype=torch.bfloat16, device_map="auto")
    elif mode == "fp16-2gpu":       # Kaggle 2xT4: layers split across both cards; T4 has no native bf16
        n = torch.cuda.device_count()
        mm = {i: "13GiB" for i in range(n)}
        model = _load(dtype=torch.float16, device_map="auto", max_memory=mm)
    elif mode == "4bit":            # Colab free T4 (single 15 GB card); accuracy vs bf16 not benchmarked by the authors
        from transformers import BitsAndBytesConfig
        q = BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_quant_type="nf4",
                               bnb_4bit_compute_dtype=torch.float16, bnb_4bit_use_double_quant=True)
        model = _load(quantization_config=q, device_map={"": 0}, dtype=torch.float16)
    else:
        raise SystemExit(f"unknown mode {mode}")
    return tok, model.eval()


def preflight_finite(tok, model):
    """Forward one short prompt; abort if logits are not finite (fp16 overflow guard)."""
    import torch
    ids = tok(wrap_turn("Source: ACTB GAPDH\nTarget: "), return_tensors="pt", add_special_tokens=False).to(model.device)
    with torch.no_grad():
        out = model(**ids)
    ok = bool(torch.isfinite(out.logits).all().item())
    print(f"[preflight] logits finite: {ok}; dtype={out.logits.dtype}")
    if not ok:
        raise SystemExit("Non-finite logits: fp16 overflow. Use --mode 4bit (fp16 compute may also overflow) or a bf16 GPU.")


def generate_batch(tok, model, prompt, n, seed, max_new_tokens, temperature):
    import torch
    inputs = tok(wrap_turn(prompt), return_tensors="pt", add_special_tokens=False).to(model.device)
    eot_id = tok.convert_tokens_to_ids("<turn|>")
    torch.manual_seed(seed)
    t0 = time.perf_counter()
    with torch.no_grad():
        out = model.generate(**inputs, max_new_tokens=max_new_tokens, do_sample=True, temperature=temperature,
                             num_return_sequences=n, pad_token_id=tok.pad_token_id,
                             eos_token_id=[tok.eos_token_id, eot_id])   # top_k=64, top_p=0.95 from generation_config.json
    dt = time.perf_counter() - t0
    plen = inputs["input_ids"].shape[1]
    res = []
    for i in range(out.shape[0]):
        gen = out[i, plen:]
        pad = tok.pad_token_id
        ids = [int(x) for x in gen if int(x) != pad]
        finished = any(x in (tok.eos_token_id, eot_id) for x in ids)
        text = tok.decode(gen, skip_special_tokens=True).strip()
        res.append((text, len(ids), finished))
    return res, plen, dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", default="drug_panel.csv")
    ap.add_argument("--inputs", default="cellgemma_inputs_tahoe_scale")
    ap.add_argument("--out", default="cellgemma_raw_outputs.csv")
    ap.add_argument("--mode", default="fp16-2gpu", choices=["fp16-2gpu", "4bit", "bf16"])
    ap.add_argument("--conc", type=float, default=5.0, help="uM; pre-registered primary = 5, secondary = 0.5")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--max-new-tokens", type=int, default=1024)
    ap.add_argument("--temperature", type=float, default=0.7)
    ap.add_argument("--seed", type=int, default=20261202)
    ap.add_argument("--max-run-order", type=int, default=10**6)
    ap.add_argument("--gdsc2-only", action="store_true")
    ap.add_argument("--lines", default="", help="comma list of ModelIDs or names; default all 13")
    ap.add_argument("--controls", action="store_true", help="add DMSO negative-control prompt per line")
    ap.add_argument("--pilot", type=int, default=0, help="only run the first N conditions, then print timing")
    ap.add_argument("--dry-run", action="store_true", help="CPU only: build prompts + count tokens; no model")
    ap.add_argument("--tokenizer-json", default="tokenizer.json")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest(args)

    conds = load_conditions(args)
    if args.pilot:
        conds = conds[:args.pilot]
    print(f"conditions (line x drug): {len(conds)}; repeats: {args.repeats}; total generations: {len(conds) * args.repeats}")

    if args.dry_run:
        from tokenizers import Tokenizer
        tk = Tokenizer.from_file(args.tokenizer_json)
        lens = []
        for ln, dr in conds[:: max(1, len(conds) // 40)]:
            p = build_prompt(dr["drug_name"], dr["smiles"], args.conc, ln["source"], ln["mean_global"])
            e = tk.encode(wrap_turn(p), add_special_tokens=False)
            assert e.ids[0] == 2, "first token must be <bos>"
            lens.append(len(e.ids))
        print(f"prompt tokens (sampled {len(lens)}): min {min(lens)} median {sorted(lens)[len(lens)//2]} max {max(lens)}")
        ln, dr = conds[0]
        print(build_prompt(dr["drug_name"], dr["smiles"], args.conc, ln["source"][:8], ln["mean_global"][:8]))
        return

    tok, model = load_model(args.mode)
    preflight_finite(tok, model)
    done = done_keys(args.out)
    new_file = not os.path.exists(args.out)
    f = open(args.out, "a", newline="")
    w = csv.DictWriter(f, fieldnames=FIELDS)
    if new_file:
        w.writeheader()
    t_start = time.perf_counter(); n_gen = 0
    for ci, (ln, dr) in enumerate(conds):
        todo = [r for r in range(args.repeats) if (ln["model_id"], dr["drug_id"], f"{args.conc:g}", str(r)) not in done
                and (ln["model_id"], dr["drug_id"], str(args.conc), str(r)) not in done]
        if not todo:
            continue
        prompt = build_prompt(dr["drug_name"], dr["smiles"], args.conc, ln["source"], ln["mean_global"])
        seed = zlib.crc32(f"{args.seed}|{ln['model_id']}|{dr['drug_id']}|{args.conc:g}|{todo[0]}|{len(todo)}".encode()) & 0x7FFFFFFF
        try:
            res, plen, dt = generate_batch(tok, model, prompt, len(todo), seed, args.max_new_tokens, args.temperature)
        except Exception as e:  # OOM etc.: retry reps one at a time
            import torch; torch.cuda.empty_cache()
            print(f"[warn] batch failed ({type(e).__name__}); retrying one by one")
            res, dt = [], 0.0
            for k, r in enumerate(todo):
                one, plen, d1 = generate_batch(tok, model, prompt, 1, seed + k + 1, args.max_new_tokens, args.temperature)
                res += one; dt += d1
        for r, (text, ntok, fin) in zip(todo, res):
            up, down = parse_signed(text)
            w.writerow(dict(model_id=ln["model_id"], cell_line=ln["cell_line"], drug_id=dr["drug_id"], drug_name=dr["drug_name"],
                            conc_uM=f"{args.conc:g}", rep=r, seed=seed, mode=args.mode, prompt_tokens=plen, new_tokens=ntok,
                            finished_eos=int(fin), gen_seconds_batch=round(dt, 2), batch_size=len(todo), n_up=len(up), n_down=len(down),
                            raw_text=text, utc_time=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")))
        f.flush(); os.fsync(f.fileno())
        n_gen += len(todo)
        el = time.perf_counter() - t_start
        print(f"[{ci+1}/{len(conds)}] {ln['cell_line']} x {dr['drug_name']}: {len(todo)} reps, {dt:.1f}s, "
              f"prompt {plen} tok, new {[x[1] for x in res]}; avg {el/n_gen:.1f}s/generation")
    f.close()
    print("done. rows in", args.out)


def selftest(args):
    """Official-format check on the shipped A549 control cell (tahoe) vs the Space's own preset (Trametinib-like MEK inhibitor)."""
    import numpy as np
    from huggingface_hub import hf_hub_download
    ctl = json.load(open(hf_hub_download(MODEL_ID, "controls_sample.json")))["tahoe"]
    delta = {k.upper(): float(v) for k, v in json.load(open(hf_hub_download(MODEL_ID, "decoders/tahoe/mean_delta_global.json"))).items()}
    genes = [g.upper() for g in ctl["genes"]]
    x = np.array(ctl["cells"][0]["expression"], dtype=np.float32)
    base = np.maximum(0, x + np.array([delta.get(g, 0.0) for g in genes], dtype=np.float32))
    top = lambda v: [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:1000]
    prompt = build_prompt("Trametinib", "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1", 0.5, top(x), top(base))
    tok, model = load_model(args.mode); preflight_finite(tok, model)
    res, plen, dt = generate_batch(tok, model, prompt, 1, 1, 400, 0.7)
    up, down = parse_signed(res[0][0])
    print(f"prompt tokens {plen}; {res[0][1]} new tokens in {dt:.1f}s; up {len(up)} down {len(down)}")
    print(res[0][0][:400])
    assert len(up) + len(down) > 10, "model did not emit signed gene tokens: check dtype/transformers version"
    print("SELFTEST OK")


if __name__ == "__main__":
    main()
