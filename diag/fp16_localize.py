#!/usr/bin/env python3
"""CPU reference/localisation of the fp16 overflow in CellGemma (Gemma4 E4B text) on the REAL pilot prompt #0.
Runs the model layer by layer from the real bf16 safetensors weights in fp32 (reference) or with fp16 rounding after every op
('sim' = emulates fp16 storage with fp32 accumulation, which is what T4 tensor cores do). Reports max|activation| per op and the first
non-finite op. Optional fixes: --fp32-ops to keep selected ops in fp32.
Usage: python fp16_localize.py --mode fp32|sim [--layers 42] [--fix mlp32:0,1] """
import os, sys, json, time, struct, argparse, concurrent.futures as cf
import numpy as np, torch, requests
from safetensors import safe_open
torch.set_grad_enabled(False)
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "run_bundle"))
import run_cellgemma as rc
from tokenizers import Tokenizer
from transformers.models.gemma4.configuration_gemma4 import Gemma4TextConfig
from transformers.models.gemma4.modeling_gemma4 import Gemma4TextRotaryEmbedding, apply_rotary_pos_emb, repeat_kv

ap = argparse.ArgumentParser()
ap.add_argument("--mode", default="fp32"); ap.add_argument("--layers", type=int, default=42)
ap.add_argument("--fix", default="", help="e.g. 'mlp32:0,1;res32:all' ; ops kept in fp32 for given layers (comma list or all)")
ap.add_argument("--tag", default=""); ap.add_argument("--line", default="ACH-000456"); ap.add_argument("--drug-order", type=int, default=1); ap.add_argument("--case", default=""); ap.add_argument("--compare", default="", help="npz from a fp32 run to compare per-layer outputs/logits against"); ap.add_argument("--tokens", type=int, default=0, help="truncate prompt to first N tokens (0 = full)")
a = ap.parse_args()
SIM = a.mode in ("sim", "bf16sim"); BF = a.mode == "bf16sim"
MD = os.path.join(HERE, "model"); IDX = json.load(open(os.path.join(HERE, "index.json")))["weight_map"]
cfg = Gemma4TextConfig.from_pretrained(os.path.join(HERE, "cfg")); eps = cfg.rms_norm_eps
NL = cfg.num_hidden_layers; E = cfg.hidden_size; PD = cfg.hidden_size_per_layer_input
fixes = {}
for part in filter(None, a.fix.split(";")):
    k, v = part.split(":"); fixes[k] = set(range(NL)) if v == "all" else {int(x) for x in v.split(",")}
def R(x, layer=None, op=None):
    if not SIM: return x
    if layer is not None and op in fixes and layer in fixes[op]: return x
    return x.bfloat16().float() if BF else x.half().float()

# ---------- prompt ----------
import glob
ln = json.load(open(glob.glob(os.path.join(ROOT, f"data/processed/cellgemma_inputs_tahoe_scale/{a.line}_*.json"))[0]))
import pandas as pd
dr = pd.read_csv(os.path.join(ROOT, "drug_panel.csv")).sort_values("run_order").iloc[a.drug_order - 1]
prompt = rc.build_prompt(dr.drug_name, dr.smiles, 5.0, ln["source"], ln["mean_global"])
tk = Tokenizer.from_file(os.path.join(ROOT, "data/cellgemma_assets/tokenizer.json"))
ids = tk.encode(rc.wrap_turn(prompt), add_special_tokens=False).ids
if a.tokens: ids = ids[:a.tokens]
T = len(ids); print("prompt tokens", T, "drug", dr.drug_name, "line", ln["cell_line"], flush=True)

# ---------- weights ----------
shards = {}
def sf(name):
    fn = IDX[name]
    if fn not in shards: shards[fn] = safe_open(os.path.join(MD, fn), "pt")
    return shards[fn]
def W(name, half_round=True):
    t = sf(name).get_tensor(name).float()
    return t.half().float() if (SIM and not BF and half_round) else t
def remote_rows(name, rows, cache):
    """rows of a 2-D bf16 tensor from the shard that is not stored locally, via HTTP range requests"""
    if os.path.exists(cache): return np.load(cache)
    url = "https://huggingface.co/google/cellgemma-e4b/resolve/main/" + IDX[name]
    n = struct.unpack("<Q", requests.get(url, headers={"Range": "bytes=0-7"}).content)[0]
    hdr = json.loads(requests.get(url, headers={"Range": f"bytes=8-{8+n-1}"}).content)[name]
    rows_n, cols = hdr["shape"]; base = 8 + n + hdr["data_offsets"][0]; rb = cols * 2
    def one(r):
        for _ in range(5):
            try:
                c = requests.get(url, headers={"Range": f"bytes={base + r*rb}-{base + (r+1)*rb - 1}"}, timeout=60).content
                if len(c) == rb: return r, c
            except Exception: pass
        raise RuntimeError("range fetch failed")
    out = np.zeros((len(rows), cols), dtype=np.uint16)
    with cf.ThreadPoolExecutor(24) as ex:
        for k, (r, c) in enumerate(ex.map(one, rows)): out[k] = np.frombuffer(c, dtype=np.uint16)
    np.save(cache, out); return out
def bf16_to_f32(u16): return (torch.from_numpy(u16.astype(np.uint32) << 16)).view(torch.float32)

uniq = sorted(set(ids)); pos = {t: i for i, t in enumerate(uniq)}; cid = torch.tensor([pos[t] for t in ids])
emb = sf("model.embed_tokens.weight").get_slice("model.embed_tokens.weight")
embw = torch.stack([emb[t].float() if False else emb[t:t+1].float()[0] for t in uniq])      # [U, E]
if SIM and not BF: embw = embw.half().float()
ple = bf16_to_f32(remote_rows("model.embed_tokens_per_layer.weight", uniq, os.path.join(HERE, f"ple_rows_{T}_{hash(tuple(ids)) & 0xffffff}.npy")))
if SIM and not BF: ple = ple.half().float()
print("unique tokens", len(uniq), flush=True)

stats = {}; first_bad = {}
def rec(layer, op, x):
    m = x.abs().max().item() if torch.isfinite(x).all() else float("nan")
    stats.setdefault(layer, {})[op] = m
    if m != m and "first" not in first_bad: first_bad["first"] = (layer, op)
    return x
def rms(x, w, layer, op, fix_key=None):
    xf = x.float(); y = xf * torch.pow(xf.pow(2).mean(-1, keepdim=True) + eps, -0.5)
    if w is not None: y = y * w
    return rec(layer, op, R(y, layer, fix_key))
SCALE_TARGET = 256.0
def gelu(x): return torch.nn.functional.gelu(x, approximate="tanh")

# embeddings (scaled)
h = R(embw[cid][None] * (E ** 0.5)); rec(-1, "embed*sqrt(E)", h)
ple_tok = R(ple[cid] * (PD ** 0.5)).reshape(T, NL, PD)[None]                                  # [1,T,NL,PD]
pm = W("model.per_layer_model_projection.weight"); pn = W("model.per_layer_projection_norm.weight")
proj = R((h @ pm.T) * (E ** -0.5)).reshape(1, T, NL, PD); rec(-1, "ple_proj", proj)
pli_all = R(rms(proj, pn, -1, "ple_proj_norm") + ple_tok) * (2.0 ** -0.5); pli_all = R(pli_all); rec(-1, "ple_in", pli_all)
rope = Gemma4TextRotaryEmbedding(cfg); posid = torch.arange(T)[None]
rot = {lt: rope(h, posid, lt) for lt in set(cfg.layer_types)}
idx = torch.arange(T); causal = idx[None, :] <= idx[:, None]
masks = {"full_attention": causal, "sliding_attention": causal & (idx[None, :] > idx[:, None] - cfg.sliding_window)}
shared = {}
SUB = np.unique(np.concatenate([[0, 1, 3, 7, 13, 29, 30, 71, 73, 162, 198, 454, T - 1], np.random.RandomState(0).choice(T, 243, replace=False)]))
sub_out = []; cmp_ref = np.load(a.compare)["layers"] if a.compare else None; cmp_rows = []
t0 = time.time()
for L in range(min(a.layers, NL)):
    P = f"model.layers.{L}."; lt = cfg.layer_types[L]; lc = cfg.per_layer_config[L]; hd, nkv = lc.head_dim, lc.num_key_value_heads
    nh = cfg.num_attention_heads; mode = cfg.kv_sharing_modes[L]
    res = h
    x = rms(h, W(P + "input_layernorm.weight", False), L, "in_ln")
    q = R(x @ W(P + "self_attn.q_proj.weight").T).view(1, T, nh, hd); rec(L, "q_proj", q)
    q = rms(q, W(P + "self_attn.q_norm.weight", False), L, "q_norm"); q = R(apply_rotary_pos_emb(q, *rot[lt], unsqueeze_dim=2)).transpose(1, 2)
    if mode == "reuse": k, v = shared[lt]
    else:
        k = R(x @ W(P + "self_attn.k_proj.weight").T).view(1, T, nkv, hd); v = R(x @ W(P + "self_attn.v_proj.weight").T).view(1, T, nkv, hd)
        rec(L, "k_proj", k); rec(L, "v_proj", v)
        k = rms(k, W(P + "self_attn.k_norm.weight", False), L, "k_norm"); k = R(apply_rotary_pos_emb(k, *rot[lt], unsqueeze_dim=2)).transpose(1, 2)
        v = rms(v, None, L, "v_norm").transpose(1, 2)
        if mode == "store": shared[lt] = (k, v)
    kk, vv = repeat_kv(k, nh // nkv), repeat_kv(v, nh // nkv)
    outs = []; smax = 0.0
    for hh in range(nh):                                                    # per head to bound RAM
        sc = R(q[:, hh] @ kk[:, hh].transpose(1, 2), L, "scores")           # scaling = 1.0
        smax = max(smax, sc.abs().max().item() if torch.isfinite(sc).all() else float("nan"))
        sc = sc.masked_fill(~masks[lt][None], torch.finfo(torch.float32).min)
        pr = R(torch.softmax(sc, dim=-1, dtype=torch.float32)); outs.append(R(pr @ vv[:, hh]))
    stats[L]["attn_scores"] = smax
    if smax != smax: first_bad.setdefault("first", (L, "attn_scores"))
    ao = torch.stack(outs, 1).transpose(1, 2).reshape(1, T, nh * hd); rec(L, "attn_ctx", ao)
    o = R(ao @ W(P + "self_attn.o_proj.weight").T); rec(L, "o_proj", o)
    x = rms(o, W(P + "post_attention_layernorm.weight", False), L, "post_attn_ln"); h = rec(L, "h_after_attn", R(res + x))
    res = h
    x = rms(h, W(P + "pre_feedforward_layernorm.weight", False), L, "pre_ff_ln")
    g = R(x @ W(P + "mlp.gate_proj.weight").T, L, "mlp32"); u = R(x @ W(P + "mlp.up_proj.weight").T, L, "mlp32"); rec(L, "gate", g); rec(L, "up", u)
    wpf = W(P + "post_feedforward_layernorm.weight", False)
    if "mlpscale" in fixes and L in fixes["mlpscale"]:
        # targeted fix: act*up in fp32, per-token power-of-two scaling into fp16 range, fp16 down_proj, un-scale in fp32, RMSNorm in fp32
        m = gelu(g.float()) * u.float(); rec(L, "act*up(fp32)", m)
        rowmax = m.abs().amax(dim=-1, keepdim=True).clamp_min(1e-30)
        sh = torch.clamp(torch.ceil(torch.log2(rowmax / SCALE_TARGET)), min=0.0)
        ms = R(m * torch.exp2(-sh)); rec(L, "act*up scaled", ms)
        d = R(ms @ W(P + "mlp.down_proj.weight").T); rec(L, "down_proj scaled", d)
        x = rms(d * torch.exp2(sh), wpf, L, "post_ff_ln")
        stats[L]["scaled_tokens"] = int((sh > 0).sum()); stats[L]["max_shift"] = float(sh.max())
    else:
        m = R(gelu(g) * u, L, "mlp32"); rec(L, "act*up", m)
        d = R(m @ W(P + "mlp.down_proj.weight").T, L, "mlp32"); rec(L, "down_proj", d)
        x = rms(d, wpf, L, "post_ff_ln")
    h = rec(L, "h_after_mlp", R(res + x, L, "res32"))
    res = h
    p = R(h @ W(P + "per_layer_input_gate.weight").T, L, "ple32"); rec(L, "ple_gate", p); p = R(gelu(p), L, "ple32"); p = R(p * pli_all[:, :, L], L, "ple32"); rec(L, "ple_act*pli", p)
    p = R(p @ W(P + "per_layer_projection.weight").T, L, "ple32"); rec(L, "ple_out", p)
    p = rms(p, W(P + "post_per_layer_input_norm.weight", False), L, "post_ple_ln"); h = R(res + p)
    ls = sf(P + "layer_scalar").get_tensor(P + "layer_scalar").float(); h = rec(L, "layer_out", R(h * ls)); stats[L]["layer_scalar"] = ls.item()
    sub_out.append(h[0, SUB].numpy().copy())
    if cmp_ref is not None and L < len(cmp_ref):
        r_, y_ = cmp_ref[L].astype(np.float64), h[0, SUB].numpy().astype(np.float64)
        if np.isfinite(y_).all():
            cos = ((r_ * y_).sum(-1) / (np.linalg.norm(r_, axis=-1) * np.linalg.norm(y_, axis=-1) + 1e-30)); rel = np.linalg.norm(y_ - r_) / np.linalg.norm(r_)
            cmp_rows.append((L, float(cos.min()), float(cos.mean()), float(rel))); stats[L]["cos_min_vs_ref"] = float(cos.min()); stats[L]["rel_err_vs_ref"] = float(rel)
        else: cmp_rows.append((L, float("nan"), float("nan"), float("nan"))); stats[L]["rel_err_vs_ref"] = float("nan")
    imax = h.abs().amax(dim=-1)[0]
    stats[L]["argmax_token_pos"] = int(imax.argmax()) if torch.isfinite(imax).all() else -1
    print(f"L{L:02d} {lt[:4]} hd{hd} out max {stats[L]['layer_out']:.1f} (pos {stats[L]['argmax_token_pos']}) | scores {smax:.1f} q {stats[L]['q_proj']:.1f} gate {stats[L]['gate']:.1f} up {stats[L]['up']:.1f} act*up {stats[L].get('act*up', stats[L].get('act*up(fp32)')):.1f} down {stats[L].get('down_proj', stats[L].get('down_proj scaled')):.1f} h_mlp {stats[L]['h_after_mlp']:.1f} | {time.time()-t0:.0f}s", flush=True)
    if "first" in first_bad and SIM: print("FIRST NON-FINITE:", first_bad["first"]); break
# final norm + tied lm_head at the last position (softcap)
logit_info = {}
if len(sub_out) == NL and torch.isfinite(h).all():
    hn = rms(h, W("model.norm.weight", False), 99, "final_norm")[0, -1]
    ev = sf("model.embed_tokens.weight").get_slice("model.embed_tokens.weight"); V = cfg.vocab_size; logits = torch.zeros(V)
    for i0 in range(0, V, 20000):
        blk = ev[i0:i0 + 20000].float(); blk = blk.half().float() if (SIM and not BF) else blk
        logits[i0:i0 + 20000] = blk @ hn
    logits = R(logits) if SIM else logits
    logits = 30.0 * torch.tanh(logits / 30.0); lp = torch.log_softmax(logits.float(), -1)
    top = torch.topk(lp, 10); logit_info = dict(top_ids=top.indices.tolist(), top_logp=[round(x, 4) for x in top.values.tolist()], top_tokens=[tk.id_to_token(i) for i in top.indices.tolist()],
                                              entropy=float(-(lp.exp() * lp).sum()), logits_finite=True)
    np.save(os.path.join(HERE, f"logp_{a.mode}{('_' + a.tag) if a.tag else ''}{a.case}.npy"), lp.numpy())
    refp = os.path.join(HERE, f"logp_fp32{a.case}.npy")
    if a.mode != "fp32" and os.path.exists(refp):
        lr = torch.from_numpy(np.load(refp)); logit_info["KL(ref||this)"] = float((lr.exp() * (lr - lp)).sum()); logit_info["top1_agree"] = bool(lr.argmax() == lp.argmax())
        logit_info["top10_overlap"] = len(set(torch.topk(lr, 10).indices.tolist()) & set(top.indices.tolist()))
    print("LAST-POSITION NEXT-TOKEN:", logit_info)
if a.mode == "fp32": np.savez(os.path.join(HERE, f"ref_fp32_layers{a.case}.npz"), layers=np.stack(sub_out), sub=SUB)
if cmp_rows:
    print("per-layer agreement with fp32 reference (cos min / cos mean / rel L2 err on %d positions):" % len(SUB))
    for r_ in cmp_rows: print("  L%02d  %.5f  %.5f  %.4f" % r_)
out = dict(mode=a.mode, logit_info=logit_info, fix=a.fix, tokens=T, first_nonfinite=first_bad.get("first"), stats={str(k): v for k, v in stats.items()})
fn = os.path.join(HERE, f"localize_{a.mode}{('_' + a.tag) if a.tag else ''}{a.case}.json"); json.dump(out, open(fn, "w"), indent=1); print("wrote", fn)
