# Cells specific to the Kaggle T4x2 notebook (precision ladder, MLP/PLE overflow fixes, layer-by-layer preflight, fidelity vs bf16).

PLATFORM_PARAMS = r'''# ---- precision (see notes/COMPUTE_PLAN.md section 0 for why) ----
PRECISION = "bf16-2gpu"
#   "bf16-2gpu"  : DEFAULT / PRIMARY (Kaggle run 2, 2 Dec 2026). bfloat16 weights+compute split over both T4s. Numerics match the model card. T4 has no native bf16 (PyTorch emulates it); the 48 s reference run confirmed this configuration works.
#   "fp16-fix"   : 2-GPU fp16 + targeted fp32 fixes (CPU-validated, not yet used for a pilot on GPU).
#   "4bit-bf16" / "4bit-fp16" / "4bit-fp16-naive": DEPRECATED fallbacks. Run 2 crashed in bitsandbytes on a quantized lm_head (see notes/COMPUTE_PLAN.md). If you set one of these, lm_head is now skipped and a crash no longer auto-starts from the bf16 path.
#   "fp16-naive" : the configuration that FAILED on 2 Dec 2026 (NaN at layer 0). Diagnostic only.
USE_FP32_FIXES = False         # only applies if you opt into a 4-bit-fp16 PRECISION
RUN_FP16_DIAGNOSTIC = False    # optional: load plain fp16, print the first non-finite module, free it. Already confirmed on Kaggle run 2 (first non-finite: model.layers.0.mlp.down_proj). Leave False so the pilot starts sooner.
if USE_FP32_FIXES and PRECISION == "4bit-fp16-naive": PRECISION = "4bit-fp16"
RUN_FIDELITY = True            # before loading the candidate: run the real pilot prompt #0 in bf16 (emulated) as a reference, then compare (extra ~3-5 min)
FIDELITY_GREEDY_TOKENS = 32
RUN_SPACE_FIDELITY = False     # greedy outputs for the 3 official-Space presets (A549 Trametinib, A549 Dasatinib, K562 MYC knockdown), reference bf16 and candidate; see fidelity/README_FIDELITY.md
SPACE_MAX_NEW_TOKENS = 180     # the Space's default (temperature 0.0 = greedy)
SPACE_TEXTS = {}               # OPTIONAL, fill in BEFORE running if you already ran the presets by hand on the Space: {"A549_trametinib": "<raw output text>", "A549_dasatinib": "...", "K562_MYC_knockdown": "..."}
                               # when given, the notebook also scores the Space's tokens by teacher forcing (does our model assign the same next token given the Space's own prefix?)
MODE_NAMES = {"fp16-fix": "fp16fix-2gpu", "bf16-2gpu": "bf16-2gpu", "4bit-bf16": "4bit-nf4-bf16", "4bit-fp16": "4bit-nf4-fp16fix", "4bit-fp16-naive": "4bit-nf4-fp16", "fp16-naive": "fp16-naive"}
COMPUTE_LABELS = {"fp16-fix": "fp16 weights+compute, 2 GPUs, MLP-scale + fp32 PLE-branch fixes",
                  "bf16-2gpu": "bf16 weights+compute (emulated on T4), 2 GPUs",
                  "4bit-bf16": "nf4 double-quant, bf16 compute (emulated; the official guide's T4 recipe), 1 GPU",
                  "4bit-fp16": "nf4 double-quant, fp16 compute + fixes, 1 GPU",
                  "4bit-fp16-naive": "nf4 double-quant, fp16 compute, no fixes, 1 GPU",
                  "fp16-naive": "fp16 UNFIXED (expected to fail)"}
AUTO_FALLBACK = True           # if preflight fails, try the next rung. bf16-2gpu has NO automatic fallback to 4-bit (4-bit crashed on Kaggle run 2 and must not block a bf16 run).
FALLBACK_NEXT = {"fp16-fix": "bf16-2gpu", "4bit-fp16-naive": "4bit-bf16", "4bit-fp16": "4bit-bf16"}  # no entry for bf16-2gpu
MODE_NAME, COMPUTE_LABEL = MODE_NAMES[PRECISION], COMPUTE_LABELS[PRECISION]
CKPT_EVERY = 1
DRIVE_DIR = None'''

INSTALL_EXTRA = ''', "bitsandbytes"'''

FIXES = r'''#@title Fix + probe + fidelity code (definitions only) {display-mode: "form"}
import gc, re, math
FP16_MAX = 65504.0
_PROBE = None          # when a list: the patched MLP appends (name, raw fp32 max of act(gate)*up) per call

def install_mlp_patch():
    """CLASS-LEVEL patch, must run BEFORE the model is loaded (accelerate captures bound forwards at dispatch time).
    Problem (measured on the real prompt, notes/FP16_DIAGNOSIS.md): in layers 0-13 (+ a few later ones) the product act(gate)*up reaches 1e5-3e7 and down_proj
    output reaches up to 1e8, far above the fp16 maximum 65504, for a small set of tokens. The MLP output is then consumed ONLY by post_feedforward_layernorm
    (an RMSNorm, computed in fp32), which is invariant to a positive per-token scale. So: compute act*up in fp32, scale each token by a power of two so that its
    max is <= 256 (lossless in binary floating point), run down_proj in fp16 on the scaled rows, and return the scaled output; the norm removes the scale.
    Tokens whose max is already <= 256 are untouched (shift 0). bf16/fp32 inputs take the original path."""
    import torch
    from transformers.models.gemma4 import modeling_gemma4 as mg
    if getattr(mg.Gemma4TextMLP, "_cg_patched", False): return
    orig = mg.Gemma4TextMLP.forward
    def fwd(self, x):
        if x.dtype != torch.float16: return orig(self, x)
        g = self.gate_proj(x); u = self.up_proj(x)
        m = self.act_fn(g.float()) * u.float()
        rowmax = m.abs().amax(dim=-1, keepdim=True)
        if _PROBE is not None: _PROBE.append((f"layers.{getattr(self, '_cg_layer', '?')}.mlp act*up (raw fp32, before scaling)", rowmax.max()))
        sh = torch.ceil(torch.log2(rowmax.clamp_min(1e-30) / 256.0)).clamp_min_(0.0)
        m = (m * torch.exp2(-sh)).to(torch.float16)
        return self.down_proj(m)
    mg.Gemma4TextMLP.forward = fwd; mg.Gemma4TextMLP._cg_orig_forward = orig; mg.Gemma4TextMLP._cg_patched = True

def uninstall_mlp_patch():
    from transformers.models.gemma4 import modeling_gemma4 as mg
    if getattr(mg.Gemma4TextMLP, "_cg_patched", False):
        mg.Gemma4TextMLP.forward = mg.Gemma4TextMLP._cg_orig_forward; mg.Gemma4TextMLP._cg_patched = False

def _layers(model):
    m = getattr(model, "model", model)
    return m.layers if hasattr(m, "layers") else m.language_model.layers

def install_ple_patch(model):
    """Instance-level patch after loading. The per-layer-embedding branch (per_layer_input_gate -> gelu -> * per_layer_input -> per_layer_projection ->
    post_per_layer_input_norm) overflows in fp16 in layers 0, 9, 11, 12, 15, 16, 22, 23, 30 (output up to 2.8e5). These two Linear layers are tiny (2560x256), so run them in fp32
    (fp32 copy of the weights, ~5 MB/layer) and return to fp16 only after the fp32 RMSNorm."""
    import torch, torch.nn as nn, torch.nn.functional as F
    class _F32Linear(nn.Module):
        def __init__(self, lin):
            super().__init__(); self.register_buffer("w32", lin.weight.detach().float().clone(), persistent=False)
        def forward(self, a): return F.linear(a.float(), self.w32)
    class _NormToHalf(nn.Module):
        def __init__(self, norm): super().__init__(); self.norm = norm
        def forward(self, x): return self.norm(x).to(torch.float16)
    n = 0
    for i, layer in enumerate(_layers(model)):
        layer.mlp._cg_layer = i
        if hasattr(layer, "per_layer_input_gate") and not isinstance(layer.per_layer_input_gate, _F32Linear):
            layer.per_layer_input_gate = _F32Linear(layer.per_layer_input_gate)
            layer.per_layer_projection = _F32Linear(layer.per_layer_projection)
            layer.post_per_layer_input_norm = _NormToHalf(layer.post_per_layer_input_norm); n += 1
    print(f"PLE-branch fp32 patch installed on {n} layers; MLP patch active: {getattr(__import__('transformers.models.gemma4.modeling_gemma4', fromlist=['x']).Gemma4TextMLP, '_cg_patched', False)}")

@@T4_LOAD@@

def load_model_for(precision):
    import os
    os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig
    tok = AutoTokenizer.from_pretrained(rc.MODEL_ID)
    def _load(**kw):
        dt = kw.pop("dtype")
        try: return AutoModelForCausalLM.from_pretrained(rc.MODEL_ID, dtype=dt, low_cpu_mem_usage=True, **kw)
        except TypeError: return AutoModelForCausalLM.from_pretrained(rc.MODEL_ID, torch_dtype=dt, low_cpu_mem_usage=True, **kw)
    mm = t4x2_max_memory()
    if precision in ("fp16-fix", "4bit-fp16"): install_mlp_patch()
    else: uninstall_mlp_patch()
    if precision in ("fp16-fix", "fp16-naive", "bf16-2gpu"):
        dt = torch.bfloat16 if precision == "bf16-2gpu" else torch.float16
        # FIRST attempt is device_map="auto" + 13 GiB caps — this is what the 48 s bf16 reference in run 2 used.
        # The previous explicit map (run 3) missed model.per_layer_model_projection and model.per_layer_projection_norm,
        # then leaked ~7.4 GiB and the auto fallback OOM'd. Never retry a load while memory is still short.
        release_cuda()
        require_free_memory("before load")
        model = None
        try:
            print(f"{precision}: trying device_map='auto' with max_memory={mm} (the configuration that worked in the 48 s bf16 reference)")
            model = _load(dtype=dt, device_map="auto", max_memory=mm)
        except Exception as e_auto:
            print(f"[warn] device_map='auto' failed: {type(e_auto).__name__}: {str(e_auto)[:400]}")
            release_cuda(model); model = None
            require_free_memory("after failed auto load + cleanup")
            dm = t4x2_device_map(model_id=rc.MODEL_ID)
            print(f"{precision}: retrying with a complete explicit device_map ({len(dm)} keys, includes per_layer_model_projection / per_layer_projection_norm)")
            try:
                model = _load(dtype=dt, device_map=dm, max_memory=mm)
            except Exception as e_exp:
                release_cuda(model)
                raise SystemExit(f"{precision} load failed after auto ({type(e_auto).__name__}: {str(e_auto)[:200]}) and explicit map ({type(e_exp).__name__}: {str(e_exp)[:200]}). {RESTART_MSG}")
    elif precision in ("4bit-bf16", "4bit-fp16", "4bit-fp16-naive"):
        print("NOTE: 4-bit is a DEPRECATED fallback. The primary route is PRECISION='bf16-2gpu'.")
        cdt = torch.bfloat16 if precision == "4bit-bf16" else torch.float16
        # Always skip the output head: Kaggle run 2 crashed in bitsandbytes (modules.py:498, weight.shape[1] == 1)
        # when a quantized lm_head was invoked from Gemma4ForCausalLM. Also skip the embedding tables.
        skip = ["lm_head", "embed_tokens", "embed_tokens_per_layer"]
        if precision != "4bit-bf16":
            skip += ["per_layer_input_gate", "per_layer_projection"]
        q = BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_quant_type="nf4", bnb_4bit_compute_dtype=cdt, bnb_4bit_use_double_quant=True, llm_int8_skip_modules=skip)
        try:
            model = _load(dtype=cdt, quantization_config=q, device_map={"": 0}, modules_to_not_convert=skip)
        except TypeError:
            model = _load(dtype=cdt, quantization_config=q, device_map={"": 0})
        print("4-bit placement: all quantized weights on cuda:0 (measured ~9 GiB in run 2; fits one 14.6 GiB T4). cuda:1 is unused. hf_device_map may be empty when everything is placed on cuda:0; that is expected.")
    else: raise SystemExit(f"unknown PRECISION {precision}")
    model.eval()
    if precision in ("fp16-fix", "4bit-fp16"): install_ple_patch(model)
    dm = getattr(model, "hf_device_map", {})
    assert not any(str(v) in ("cpu", "disk") for v in dm.values()), "weights offloaded to CPU/disk: too slow; check Accelerator = GPU T4 x2"
    return tok, model

def real_prompt_inputs(tok_):
    ln, dr = PILOT_CONDS[0]
    prompt = rc.build_prompt(dr["drug_name"], dr["smiles"], CONC_UM, ln["source"], ln["mean_global"])
    return tok_(rc.wrap_turn(prompt), return_tensors="pt", add_special_tokens=False)

def layerwise_probe(model, tok_, label):
    """Forward the real ~4.2k-token pilot prompt with a hook on every decoder-layer submodule that matters. Reports the FIRST module (in execution order) whose
    output is NaN/inf, and the modules closest to the fp16 limit. Inputs are finite, so the first non-finite output is the module that overflowed."""
    import torch
    global _PROBE
    pat = re.compile(r"layers\.(\d+)(\.self_attn\.(q_proj|k_proj|v_proj|o_proj)|\.mlp\.(gate_proj|up_proj|down_proj)|\.(per_layer_input_gate|per_layer_projection|post_per_layer_input_norm|input_layernorm|post_attention_layernorm|pre_feedforward_layernorm|post_feedforward_layernorm)|)$")
    recs, handles = [], []
    def mk(name):
        def hook(mod, inp, out):
            o = out[0] if isinstance(out, tuple) else out
            recs.append((name, o.detach().abs().amax()))
        return hook
    for name, mod in model.named_modules():
        if pat.search(name): handles.append(mod.register_forward_hook(mk(name)))
    _PROBE = []
    ids = real_prompt_inputs(tok_).to(model.device)
    try:
        with torch.no_grad(): out = model(**ids, output_hidden_states=True, use_cache=False, logits_to_keep=1)   # output_hidden_states forces the full-length path through the KV-shared layers
        logits_ok = bool(torch.isfinite(out.logits).all())
    finally:
        for h in handles: h.remove()
    extra = list(_PROBE); _PROBE = None
    vals = [(n, float(t)) for n, t in recs] + [(n, float(t)) for n, t in extra]
    bad = [(n, v) for n, v in vals if not math.isfinite(v)]
    print(f"[{label}] prompt tokens {ids['input_ids'].shape[1]} | {len(vals)} probed outputs | final logits finite: {logits_ok}")
    if bad: print(f"[{label}] FIRST NON-FINITE MODULE OUTPUT (execution order): {bad[0][0]}   ({len(bad)} non-finite outputs in total)")
    fin = sorted([(v, n) for n, v in vals if math.isfinite(v)], reverse=True)[:8]
    print(f"[{label}] largest finite outputs (limit {FP16_MAX:.0f}): " + "; ".join(f"{n.replace('layers.', 'L')} {v:.3g}" for v, n in fin))
    over = [(n, v) for n, v in vals if "raw fp32" in n and v > FP16_MAX]
    if over: print(f"[{label}] {len(over)} MLPs have act*up above the fp16 limit (handled by the scaling fix): " + ", ".join(n.split('.mlp')[0].replace('layers.', 'L') + f" {v:.2g}" for n, v in over[:14]))
    return dict(finite=(not bad) and logits_ok, first_bad=bad[0] if bad else None, top=fin)

SUBPOS = None
def snapshot(model, tok_):
    """Last-position log-probs, hidden states at fixed sample positions for every layer, and a greedy continuation, on the real pilot prompt #0."""
    import torch
    ids = real_prompt_inputs(tok_).to(model.device); T = ids["input_ids"].shape[1]
    pos = torch.tensor(sorted(set([0, 1, 3, 7, 13, 29, 71, 162, 198, 454, T - 1] + list(np.random.RandomState(0).choice(T, 120, replace=False)))))
    with torch.no_grad():
        out = model(**ids, output_hidden_states=True, use_cache=False, logits_to_keep=1)
        lp = torch.log_softmax(out.logits[0, -1].float(), -1).cpu()
        hs = [h[0, pos.to(h.device)].float().cpu() for h in out.hidden_states[1:-1]]
        eot = tok_.convert_tokens_to_ids("<turn|>")
        g = model.generate(**ids, max_new_tokens=FIDELITY_GREEDY_TOKENS, do_sample=False, pad_token_id=tok_.pad_token_id, eos_token_id=[tok_.eos_token_id, eot])
    del out
    return dict(lp=lp, hs=hs, greedy=g[0, T:].cpu().tolist(), text=tok_.decode(g[0, T:], skip_special_tokens=True))

def compare_snapshots(ref, cand):
    import torch
    res = {}
    lr, lc = ref["lp"], cand["lp"]
    fin = bool(torch.isfinite(lc).all())
    res["kl_ref_to_cand"] = float((lr.exp() * (lr - lc)).sum()) if fin else float("nan")
    res["top1_agree"] = bool(lr.argmax() == lc.argmax()) if fin else False
    res["top10_overlap"] = len(set(torch.topk(lr, 10).indices.tolist()) & set(torch.topk(lc, 10).indices.tolist())) if fin else 0
    cos, rel = [], []
    for a_, b_ in zip(ref["hs"], cand["hs"]):
        a_, b_ = a_.double(), b_.double()
        if not torch.isfinite(b_).all(): cos.append(float("nan")); rel.append(float("nan")); continue
        c = (a_ * b_).sum(-1) / (a_.norm(dim=-1) * b_.norm(dim=-1) + 1e-30)
        cos.append(float(c.min())); rel.append(float((a_ - b_).norm() / a_.norm()))
    res["layer_cos_min"], res["layer_rel_err"] = cos, rel
    gr, gc_ = ref["greedy"], cand["greedy"]
    lcp = next((i for i, (x, y) in enumerate(zip(gr, gc_)) if x != y), min(len(gr), len(gc_)))
    res["greedy_common_prefix"] = lcp; res["greedy_len"] = len(gr)
    res["greedy_pos_agree"] = float(np.mean([x == y for x, y in zip(gr, gc_)])) if gr else float("nan")
    return res

def print_fidelity(res, ref_label, cand_label):
    rel = np.array(res["layer_rel_err"]); cos = np.array(res["layer_cos_min"])
    print(f"FIDELITY of {cand_label} vs {ref_label} on the real pilot prompt #0 (heuristic thresholds are mine, not the preprint's):")
    print(f"  next-token KL(ref||cand) = {res['kl_ref_to_cand']:.2e} | top-1 agree {res['top1_agree']} | top-10 overlap {res['top10_overlap']}/10")
    print(f"  hidden states (layers 1-41, {len(cos)} layers): min cosine {np.nanmin(cos):.5f}, max rel L2 err {np.nanmax(rel):.4f}, median {np.nanmedian(rel):.4f}")
    print(f"  greedy {res['greedy_len']}-token continuation: identical prefix {res['greedy_common_prefix']} tokens, position-wise agreement {res['greedy_pos_agree']:.0%}")
    print("  reference for scale (CPU simulation of this same prompt, fp32 weights as truth): bf16 numerics rel err ~0.005 per layer, KL ~5e-8; fp16+fixes sim: see notes/FP16_DIAGNOSIS.md")
    bad = (not np.isfinite(rel).all()) or (not res["top1_agree"]) or np.nanmin(cos) < 0.98 or res["kl_ref_to_cand"] > 1e-2
    warn = np.nanmax(rel) > 0.05 or res["kl_ref_to_cand"] > 1e-3 or res["greedy_common_prefix"] < min(16, res["greedy_len"])
    print("  VERDICT:", "FAIL - do not use this precision" if bad else ("WARN - differences larger than expected; inspect" if warn else "PASS"))
    return "FAIL" if bad else ("WARN" if warn else "PASS")
'''

REFERENCE = r'''#@title Reference run: real pilot prompt #0 in bf16 (emulated on T4) {display-mode: "form"}
REF = None; SPACE_REF = None
if RUN_FIDELITY and PRECISION != "bf16-2gpu":
    import torch
    t0 = time.time()
    try:
        tok_ref, m_ref = load_model_for("bf16-2gpu")
        REF = snapshot(m_ref, tok_ref)
        print(f"bf16 reference done in {time.time() - t0:.0f}s | greedy continuation: {REF['text'][:160]!r}")
        if RUN_SPACE_FIDELITY:
            try:
                SPACE_REF = space_run(m_ref, tok_ref, "bf16-ref")
                json.dump(SPACE_REF, open(WORK / "space_fidelity_bf16_reference.json", "w"), indent=1)
            except Exception as e: print("[warn] Space-preset reference run failed:", type(e).__name__, str(e)[:300])
    except Exception as e:
        print("[warn] bf16 reference failed, fidelity check will be skipped:", type(e).__name__, str(e)[:300])
    finally:
        for nm in ("m_ref", "tok_ref"): globals().pop(nm, None)
        gc.collect(); torch.cuda.empty_cache()
else:
    print("reference run skipped (RUN_FIDELITY False or PRECISION is bf16 itself)")
'''

MODEL = r'''#@title Load the candidate model for PRECISION (downloads are cached from the reference step) {display-mode: "form"}
import torch, transformers, collections
t0 = time.time()
tok, model = load_model_for(PRECISION)
print(f"{PRECISION}: loaded in {time.time() - t0:.0f}s | param dtypes {collections.Counter(str(p.dtype) for p in model.parameters())}")
dm = getattr(model, "hf_device_map", {}); print("layers per device:", dict(collections.Counter(str(v) for v in dm.values())))
for i in range(torch.cuda.device_count()): print(f"  cuda:{i} allocated {torch.cuda.memory_allocated(i) / 2**30:.1f} GiB")
try: import bitsandbytes as _bnb; _b = f"; bitsandbytes {_bnb.__version__}"
except Exception: _b = ""
LIBS = f"transformers {transformers.__version__}; torch {torch.__version__}{_b}"
'''

PREFLIGHT = r'''#@title Layer-by-layer preflight on the real prompt (reports the first non-finite module; falls back down the ladder) {display-mode: "form"}
while True:
    pf = layerwise_probe(model, tok, PRECISION)
    if pf["finite"]: break
    nxt = FALLBACK_NEXT.get(PRECISION) if AUTO_FALLBACK else None
    if nxt is None:
        raise SystemExit(f"NON-FINITE at {pf['first_bad']}: do not run. Primary is PRECISION='bf16-2gpu'; do not switch to 4-bit unless that is already running and you have read notes/COMPUTE_PLAN.md.")
    print(f"!! preflight FAILED for {PRECISION} (first non-finite: {pf['first_bad']}). AUTO_FALLBACK -> {nxt}")
    del model; gc.collect(); torch.cuda.empty_cache()
    PRECISION = nxt; MODE_NAME, COMPUTE_LABEL = MODE_NAMES[PRECISION], COMPUTE_LABELS[PRECISION]
    if PRECISION == "bf16-2gpu": REF = None            # reference and candidate would be the same configuration
    tok, model = load_model_for(PRECISION)
    dm = getattr(model, "hf_device_map", {}); print(f"{PRECISION} loaded; layers per device:", dict(collections.Counter(str(v) for v in dm.values())))
print(f"preflight PASSED for PRECISION={PRECISION} (mode label {MODE_NAME}): all probed outputs and the final logits are finite.")
'''

FIDELITY = r'''#@title Fidelity vs the bf16 reference on the real prompt {display-mode: "form"}
FID = "skipped"
if REF is not None:
    snap = snapshot(model, tok)
    FID = print_fidelity(compare_snapshots(REF, snap), "bf16 (emulated, 2 GPUs)", PRECISION)
    print("candidate greedy continuation:", repr(snap["text"][:160]))
    open(WORK / "fidelity_report.json", "w").write(json.dumps(dict(precision=PRECISION, verdict=FID, **{k: v for k, v in compare_snapshots(REF, snap).items()}), default=float))
    if FID == "FAIL" and not PRECISION.startswith("4bit"): raise SystemExit("fidelity FAIL: use PRECISION='bf16-2gpu' (or investigate) before running the pilot.")
    if FID != "PASS" and PRECISION.startswith("4bit"): print(f"NOTE: 4-bit fidelity verdict {FID} vs bf16 on one prompt: the official guide says 4-bit accuracy is not benchmarked; the run continues, read the pilot diagnostics and treat 4-bit outputs with caution.")
else:
    print("fidelity check skipped")
'''


SPACE_DEFS = r'''#@title Space-fidelity definitions: exact prompts of the official Space presets, greedy run, teacher-forced scoring {display-mode: "form"}
import hashlib
__SPACE_PROMPT_SRC__
SPACE_SPEC = json.loads(__SPACE_SPEC__)

def space_prompts():
    from huggingface_hub import hf_hub_download
    out = {}; cache = {}
    ctl_all = json.load(open(hf_hub_download(rc.MODEL_ID, "controls_sample.json")))
    kg = None
    for c in SPACE_SPEC["conditions"]:
        ds = c["dataset"]
        if ds not in cache:
            cache[ds] = {k.upper(): float(v) for k, v in json.load(open(hf_hub_download(rc.MODEL_ID, f"decoders/{ds}/mean_delta_global.json"))).items()}
        if c["kind"] == "crispr" and kg is None: kg = json.load(open(hf_hub_download(rc.MODEL_ID, "kg_sentences.json")))
        pr = build_space_prompt(c, ctl_all[ds], cache[ds], kg)
        assert hashlib.sha256(pr.encode()).hexdigest() == c["prompt_sha256"], f"prompt for {c['id']} differs from the one built offline (assets changed?)"
        out[c["id"]] = pr
    return out

def _gene_tokens(text):
    return [t for t in text.split() if len(t) > 1 and t[0] in "+-"]

def space_run(model, tok_, label):
    """Greedy (do_sample=False, = Space temperature 0) continuation of each Space preset, plus teacher-forced scoring of the Space's own text if SPACE_TEXTS has it."""
    import torch
    prompts = space_prompts(); res = {}
    eot = tok_.convert_tokens_to_ids("<turn|>")
    for c in SPACE_SPEC["conditions"]:
        cid = c["id"]; t0 = time.time()
        ids = tok_(wrap_turn(prompts[cid]), return_tensors="pt", add_special_tokens=False).to(model.device); T = ids["input_ids"].shape[1]
        assert T == c["prompt_tokens"], f"{cid}: local prompt tokens {T} != expected {c['prompt_tokens']} (the Space shows this number in 'Encoding Single Cell #0 (N tokens)')"
        with torch.no_grad():
            g = model.generate(**ids, max_new_tokens=SPACE_MAX_NEW_TOKENS, do_sample=False, pad_token_id=tok_.pad_token_id, eos_token_id=[tok_.eos_token_id, eot])
        new = g[0, T:]; text = tok_.decode(new, skip_special_tokens=True).strip()
        r = dict(label=label, prompt_tokens=T, new_tokens=int(new.numel()), seconds=round(time.time() - t0, 1), text=text, gene_tokens=_gene_tokens(text))
        st = SPACE_TEXTS.get(cid, "").strip()
        if st:
            sid = tok_(st, add_special_tokens=False, return_tensors="pt")["input_ids"].to(model.device); n = sid.shape[1]
            full = torch.cat([ids["input_ids"], sid], dim=1)
            with torch.no_grad(): lg = model(input_ids=full, use_cache=False, logits_to_keep=n + 1).logits[0, :-1].float()   # position i predicts token T+i
            lp = torch.log_softmax(lg, -1); tgt = sid[0].to(lp.device)
            top1 = lp.argmax(-1); r["tf"] = dict(n_tokens=int(n), top1_agree=float((top1 == tgt).float().mean()), mean_logprob=float(lp[torch.arange(n), tgt].mean()),
                                                 top5_agree=float((lp.topk(5, -1).indices == tgt[:, None]).any(-1).float().mean()), finite=bool(torch.isfinite(lp).all()))
            del lg, lp
        res[cid] = r
        print(f"[{label}] {cid}: prompt {T} tok, {r['new_tokens']} new tok in {r['seconds']}s, {len(r['gene_tokens'])} signed genes; first: {' '.join(r['gene_tokens'][:8])}" + (f" | teacher-forced vs Space: top1 {r['tf']['top1_agree']:.1%}, mean logp {r['tf']['mean_logprob']:.3f}" if 'tf' in r else ""))
    return res
'''

SPACE_RUN = r'''#@title Space-fidelity run on the candidate + comparison with the bf16 reference {display-mode: "form"}
SPACE_CAND = None
if RUN_SPACE_FIDELITY:
    SPACE_CAND = space_run(model, tok, PRECISION)
    def _jac(a, b): a, b = set(a), set(b); return len(a & b) / max(1, len(a | b))
    rows = []
    for cid, cr in SPACE_CAND.items():
        if SPACE_REF and cid in SPACE_REF:
            rr = SPACE_REF[cid]; a, b = rr["gene_tokens"], cr["gene_tokens"]
            pre = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
            rows.append((cid, len(a), len(b), pre, _jac(a, b)))
            print(f"{cid}: candidate vs bf16 reference (both greedy): identical leading signed genes {pre}/{min(len(a), len(b))}, Jaccard of signed-gene sets {_jac(a, b):.2f}")
    json.dump(dict(precision=PRECISION, mode=MODE_NAME, libs=LIBS, max_new_tokens=SPACE_MAX_NEW_TOKENS, candidate=SPACE_CAND, reference=SPACE_REF), open(WORK / f"space_fidelity_{MODE_NAME}.json", "w"), indent=1)
    print(f"saved {WORK / ('space_fidelity_' + MODE_NAME + '.json')}  -> compare with the Space outputs: python fidelity/compare_space_vs_local.py (see fidelity/README_FIDELITY.md)")
else:
    print("Space-fidelity run skipped")
'''


FP16_DIAG = r'''#@title Step 1 - plain fp16 layer-by-layer preflight (diagnostic only: where does it first go non-finite?) {display-mode: "form"}
FP16_DIAG_RESULT = None
if RUN_FP16_DIAGNOSTIC:
    import torch
    t0 = time.time()
    try:
        tok_d, m_d = load_model_for("fp16-naive")
        FP16_DIAG_RESULT = layerwise_probe(m_d, tok_d, "fp16-naive")
        print(f"fp16 diagnostic done in {time.time() - t0:.0f}s: finite={FP16_DIAG_RESULT['finite']} first non-finite={FP16_DIAG_RESULT['first_bad']}")
        json.dump(dict(finite=FP16_DIAG_RESULT["finite"], first_bad=str(FP16_DIAG_RESULT["first_bad"]), largest=[(n, v) for v, n in FP16_DIAG_RESULT["top"]]), open(WORK / "fp16_diagnostic.json", "w"), indent=1)
    except Exception as e:
        print("[warn] fp16 diagnostic failed to run:", type(e).__name__, str(e)[:300])
    finally:
        for nm in ("m_d", "tok_d"): globals().pop(nm, None)
        gc.collect(); torch.cuda.empty_cache()
else:
    print("fp16 diagnostic skipped")
'''
