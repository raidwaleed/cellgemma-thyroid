# Why fp16 gave NaN on the Kaggle T4s, and the fix (written 2 Dec 2026, Asia/Makassar)

## 0. Confirmed on Kaggle run 2 (2 Dec 2026, Raidh's T4 x2 session)
Verbatim, transformers 5.25.0, bitsandbytes 0.50.2, torch 2.11.0+cu130, 2x Tesla T4 14.6 GiB:
- `[fp16-naive] FIRST NON-FINITE MODULE OUTPUT (execution order): model.layers.0.mlp.down_proj (585 non-finite outputs)`; largest finite was `v_proj 6.26e+03`.
- The GPU hooks see module *outputs*. The raw `act*up` product lives inside the MLP and is not hooked unless the fix is installed, so the first non-finite hooked output is `down_proj`. That matches the CPU simulation (first non-finite op = layer 0 `act*up`; `down_proj` then overflows; fp32-reference `v_proj` max 6,265).
- **bf16 across both T4s is finite and produces a real gene list:** `bf16 reference done in 48s | greedy continuation: +EREG -MT-ATP8 +S100P -TGFBI +DCLK1 -GNAS +MTHFD2L -KRT7 +TCEA1 -HMGA1 +GARS1 -MT2A +NUPR1 -TRIM28 +TRIB3 -APLP2`. Decision: bf16-2gpu is the primary precision (`notebooks/cellgemma_kaggle_bf16.ipynb`). The targeted fp16 fix remains opt-in and has not been used for a pilot on GPU.
- 4-bit (`4bit-fp16-naive`) crashed in bitsandbytes on a quantized `lm_head` (`AssertionError` at `modules.py:498`, from `modeling_gemma4.py:1920 logits = self.lm_head(...)`); it is a deprecated fallback only.


## 1. The failure (verbatim from Raidh's Kaggle T4 x2 session, transformers 5.25.0, torch 2.11.0+cu130, fp16, layers split 36/13)
`prompt tokens 4182 | last-position logits finite: False (min nan, max nan) | all hidden states finite: False` /
`max |hidden| = nan at layer-output 1` / `SystemExit: NON-FINITE activations/logits: fp16 overflow. Do not run.`
(`hidden_states[1]` is the output of decoder layer 0, so layer 0 already produced NaN/inf.)

## 2. How I localised it (CPU only, real weights, the very same prompt)
`diag/fp16_localize.py` re-implements the 42-layer forward pass on the box from the real bf16 safetensors (shards 1 and 3 downloaded, 8.8 GB, plus 1,135 PLE rows fetched by HTTP range) and runs the *real pilot prompt #0* (Navitoclax x B-CPAP, **4,182 tokens, identical to Kaggle's count**). Modes: `fp32` (reference truth), `sim` = fp16 with rounding to fp16 after every op and fp32 accumulation (what a T4 does in fp16), `bf16sim`.
- fp32 reference: the model predicts `+` as the first token with p~1 (finite, healthy).
- Naive fp16 simulation: **first non-finite = layer 0, MLP product `act(gate_proj x) * up_proj x`**: the same place and symptom as Kaggle's "NaN at layer-output 1".
- Where fp32 values exceed the fp16 maximum 65,504 (fp32 reference, this prompt): `act*up` in layers 0-9, 11-13 (max 3.0e7, layer 1); `down_proj` output in layers 0-15 (max 1.06e8, layer 1); the per-layer-embedding (PLE) branch output in layers 0, 9, 11, 12, 15, 16, 22, 23 (max 2.8e5) and its gelu(gate)*per_layer_input product in layer 23 (8.3e4). **Everything else is safe**: q/k/v/o projections (max 6.3e3), attention scores (max 45; scaling=1 with q/k norm), gate/up (max 7.6e3), residual stream after each sub-block (max 9.8e3), final logits are soft-capped at 30.
- So the overflow is *not* the embedding scale, attention logits or the residual stream. It is a few huge intermediate activations ("massive activations") inside the MLP of the first 16 layers and the PLE side-branch. The MLP output is consumed only by `post_feedforward_layernorm` (RMSNorm in fp32), which cancels a per-token scale; the large numbers are an artefact of the unnormalised intermediate.
- Quirk worth knowing: the earlier planning assumption (Unsloth PR #4875: Gemma-4 text activations "max ~2,080") does not hold for this fine-tune on a 4k-token prompt.

## 3. The fix (implemented in `scripts/nb_cells_t4.py`, tested on CPU)
1. **MLP exact rescaling** (class-level patch, installed *before* the model loads): compute `act(gate)*up` in fp32; per token, divide by the power of two `2^ceil(log2(rowmax/256))` (exact in binary floating point, shift 0 for tokens already <= 256); `down_proj` in fp16 on the scaled row; return the scaled output. `post_feedforward_layernorm` removes the scale (RMSNorm is scale-invariant; its eps is negligible at these magnitudes: row RMS >> sqrt(eps)). On the pilot prompt all 4,182 tokens are rescaled in layers 0-15 (shift up to 2^17), 418 / 2,052 / 3,262 of the 4,182 tokens in layers 21 / 22 / 23, 123 in layer 16, a handful elsewhere.
2. **PLE branch in fp32**: `per_layer_input_gate`, gelu*`per_layer_input`, `per_layer_projection` and `post_per_layer_input_norm` in fp32 (two 2560x256 matrices per layer, ~5 MB each), cast to fp16 after the norm.
3. Everything else stays fp16 weights + fp16 compute, native Tensor-Core speed on the T4.
A progressive CPU simulation shows each fix is needed: naive fails at layer 0 (MLP) -> MLP fix only fails at layer 0 (PLE output) -> with PLE projection in fp32 only it still fails at layer 23 (gelu*per_layer_input = 8.3e4) -> all three fixes: finite through all 42 layers and the logits.

## 4. Accuracy of the fixed fp16 path vs fp32 truth (CPU simulation, per decoder layer, 41+ sampled positions; "sim" rounds after every op but is not a GPU run)
| prompt (tokens) | per-layer rel. L2 error: median / max | min cosine | next-token KL(fp32 -> sim) | top-10 identical |
|---|---|---|---|---|
| Navitoclax x B-CPAP (4,182) | 6e-4 / 1.1e-3 | 0.99992 | ~0 (-3e-11, numerical noise) | 10/10 |
| Docetaxel x 8505C (4,212) | 6e-4 / 1.2e-3 | 0.99999 | 4.6e-10 | 10/10 |
| 3rd prompt (drug-order 120, line ACH-001321) (see `diag/loc_*_c3.log`) | 6.4e-04 / 1.1e-03 | 0.99996 | 9.0e-13 | 10/10 |
| **bf16 simulation (the official numerics)**, prompt 1 | 5.1e-3 / 1.2e-2 | 0.99967 | 5.5e-8 | 10/10 |
So on these prompts the fixed fp16 path is ~8-10x closer to the fp32 truth than the bf16 the authors use, per layer, because fp16 has 3 more mantissa bits. Caveats: prefill only (no decode steps simulated); 3 prompts of the same kind; simulation = round-after-op with fp32 accumulation, which real GPU kernels approximate but do not replicate bit-for-bit; large-magnitude tokens never hit the fp16 limit in the fixed path on these prompts, but a different prompt could contain a bigger one: that is why the notebook probes the real prompt on the GPU (preflight) and checks logits are finite at every decoding step of every generation.

## 5. Option analysis (the three options you asked about)
- **(a) 4-bit nf4.** Verified from the official guide (gemma.ai/models/cellgemma/inference/, read 2 Dec 2026): for a 16 GB T4 it says to install bitsandbytes and use `BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_compute_dtype=torch.bfloat16)`, and that "4-bit quantization is intended for lightweight demos - its accuracy has not been formally benchmarked". Two consequences: (i) the official recipe is **bf16** compute, not fp16; (ii) with **fp16 compute the activations are fp16 as well, so nf4+fp16 overflows at layer 0 exactly like the failed run** (weights are dequantised on the fly, the MLP intermediate is still fp16) unless the same fixes are applied. bitsandbytes accepts bf16 compute on a T4 (sm75): a bitsandbytes discussion (github.com/bitsandbytes-foundation/bitsandbytes/discussions/1903, Mar 2026) reports it loads and runs correctly but is slower and uses more memory than fp16 (emulated bf16). Notebook options `4bit-bf16` (official recipe) and `4bit-fp16` (nf4 + my fixes, per-layer-embedding linears un-quantised) are included; neither is the default because quantisation error adds to the numerics and nobody has benchmarked it.
- **(b) targeted fp32 upcast: works on CPU simulation; opt-in in the notebook** (`USE_FP32_FIXES=True` or `PRECISION="fp16-fix"`, off by default pending a GPU test) (see sections 2-4).
- **(c) fp32 on 2 x 14.6 GiB: does not fit.** 8.45B parameters x 4 B = 33.8 GB > 29.2 GB, and the per-layer-embedding table alone (282,240 x 10,752 = 3.03B parameters) is 12 GB in fp32. (Mixed: the fix above *is* the mixed solution at ~16 GB.) **bf16 on 2 T4s** fits (same 16 GB) and has the right numerics but T4 has no native bf16 (PyTorch emulates it: slower matmuls/attention); it is rung 2 of the fallback ladder (`bf16-2gpu`).

## 6. What was and was not verified
Verified on this box (CPU): the diagnosis, the fix's numerics on 3 real prompts (3/3 finite through all 42 layers; naive fp16 fails at layer 0 act*up on the 2 prompts it was run on), a tiny real-class Gemma4 model test (naive fp16 non-finite -> fixed finite, KL 7.7e-7), notebook flow harness (all tests pass). **Not verified (needs the T4s): that `transformers` 5.25.0 + accelerate dispatch + my monkey-patches run as intended on GPU, speed, memory.** The notebook's layer-by-layer preflight is the gate; with `AUTO_FALLBACK = True` it frees the model and tries `bf16-2gpu`, then `4bit-bf16`, and labels every output row with the precision that actually ran.
