# Paid GPU options for the CellGemma main run

**Date:** 2 December 2026, Asia/Makassar (UTC+8).  
**Scope:** research only. **Nothing was purchased, no accounts were created, and no payment details were entered.** Prices below are copied from public pages fetched on this date (or, where marked, from dated third-party writeups of those pages). They can change; re-check the cited URL before spending. Hours and dollars in the cost table are **estimates**, except the T4 wall-clock baseline, which was measured.

This note supersedes the older paid-GPU paragraph in `notes/COMPUTE_PLAN.md` for this question.

## 1. Workload (from the Kaggle pilot)

Source: `results/pilot/cellgemma_raw_outputs.csv` and `results/pilot/run_state.json` (12 conditions, `bf16-2gpu` on Kaggle 2× T4).

| Quantity | Value |
|---|---|
| Model | `google/cellgemma-e4b`, Gemma4ForCausalLM, 7.73B effective / 8.45B params, **BF16 weights ~15.5 GB** |
| Prompt | ~4,102–4,212 tokens (median 4,137) |
| Sampling | `max_new_tokens=1024` (frozen), T=0.7, R=3 in the pilot (`num_return_sequences=3`) |
| Wall clock | **mean 343.73 s/condition** (median 343.54; max 344.47). Use **344 s**. |
| Tokens | 11/12 conditions emitted 1024 new tokens × 3 (no EOS). One condition (B-CPAP / Olaparib) finished shorter. |
| Aggregate tok/s | Typical 1024-token case: 3072 / 344 s ≈ **8.9 tok/s** including prefill. CSV mean of `agg_tok_per_s` is 8.23 because of the short run. |
| Single-sequence decode | **7.7 tok/s** (pilot figure from the brief; not a separate CSV column). Implies ~1024/7.7 ≈ **133 s decode** and 344−133 ≈ **211 s prefill** (~61% prefill). |
| Peak allocated memory | `max` over devices of `torch.cuda.max_memory_allocated` / 1e9: **13.61–13.87 GB on the busier of the two T4s** (decimal GB, per device — not the sum). Weights are split across both cards. |
| Why 2× T4 is not 2× fast | The model is layer-split; cards run in sequence. Effective memory bandwidth ≈ **one T4**, not two. |
| T4 BF16 | T4 (sm75) has **no native BF16**. PyTorch emulates it. Official T4 page lists **320+ GB/s** memory bandwidth and 65 FP16 Tensor TFLOPS; it does not list a BF16 Tensor figure. |

Panel sizes (prereg allows R ≥ 1; `max_new_tokens=1024` is frozen):

| Workload | Conditions | T4 hours at 344 s/cond |
|---|---:|---:|
| Tier A | 650 | **62.1 h** |
| Full panel | 2,054 | **196.3 h** |

Free Kaggle comparison (not a paid option): 30 GPU-h/week and an 11 h session cap. Full panel ≈ **7 weeks** of quota; tier A ≈ **3 weeks**. $0 if that wait is acceptable.

### R=1 is not 3× cheaper than R=3

The current notebook generates `R` sequences in one `model.generate(..., num_return_sequences=R)` call. Prefill of the ~4,160-token prompt is shared. Decode is **memory-bandwidth bound** for a 7.7B BF16 model, so a batch of 3 barely changes step time versus a batch of 1. Almost every pilot condition already hit the 1024-token cap. **R=1 therefore has nearly the same wall clock as R=3** on this setup (perhaps a few percent faster if batch-1 reduces KV traffic; not 3×). The cost table uses the same hours for R=1 and R=3.

## 2. Throughput estimates (labelled estimates)

Decode of a 7.7B BF16 model is limited by **weight streaming**, so a first-order speedup versus the 2× T4 run is the official memory-bandwidth ratio versus T4’s 320 GB/s. Because T4 BF16 was **emulated**, prefill (the majority of the 344 s) may speed up by **more** than the bandwidth ratio on GPUs with native BF16 Tensor Cores. That extra prefill gain is **not measured** here.

Official bandwidth used (fetched 2 Dec 2026):

| GPU | Memory | Official bandwidth | Source |
|---|---|---|---|
| T4 | 16 GB | **320+ GB/s** | https://www.nvidia.com/en-us/data-center/tesla-t4/ |
| L4 | 24 GB | **300 GB/s**; BF16 Tensor 242 TFLOPS *with sparsity* (121 dense) | https://www.nvidia.com/en-us/data-center/l4/ |
| RTX A6000 | 48 GB | **768 GB/s** | https://www.nvidia.com/content/dam/en-zz/Solutions/products/workstations/nvidia-rtx-a6000-datasheet.pdf |
| L40S | 48 GB | **864 GB/s** | https://www.nvidia.com/en-us/data-center/l40s/ (page text: “Memory Bandwidth 864GB/s”) |
| A100 80 GB PCIe / SXM | 80 GB | **1,935 / 2,039 GB/s**; BF16 Tensor 312 TFLOPS (624 with sparsity) | NVIDIA A100 datasheet, https://www.nvidia.com/content/dam/en-zz/Solutions/Data-Center/a100/pdf/nvidia-a100-datasheet-nvidia-us-2188504-web.pdf |
| H100 SXM / NVL | 80 / 94 GB | **3.35 TB/s / 3.9 TB/s**; SXM BF16 Tensor 1,979 TFLOPS *with sparsity* | https://www.nvidia.com/en-us/data-center/h100/ |

**Not verified in this research (no hours built from these figures):** A100 40 GB bandwidth (the fetched datasheet is the 80 GB SKU; 40 GB has enough VRAM but may be slower than 80 GB); H100 PCIe bandwidth (the H100 product table extracted here listed SXM and NVL, not PCIe); NVIDIA A40 bandwidth (official datasheet URLs returned 404). A40 48 GB is treated only as a **rough Ampere-48 GB peer** of the A6000 for hours.

### Assumed seconds per condition (HF `generate`, one condition at a time, same loop as the notebook)

Let P = 211 s (implied T4 prefill) and D = 133 s (implied T4 decode).

- **Low (conservative):** scale the whole 344 s by `max(1, BW / 320)`. Ignores any native-BF16 prefill win. For L4 (300/320 < 1) low = no faster than T4.
- **Likely:** decode scales with bandwidth; prefill uses a modest native-BF16 factor of **3× (L4, A6000/A40), 4× (L40S), 8× (A100), 12× (H100)** versus emulated T4 BF16. These factors are assumptions, not benchmarks.
- **High:** start from likely, then assume a **vLLM (or HF batched) rewrite** that batches many conditions: **1.5× (L4, if it fits), 2× (48 GB), 2.5× (A100), 3× (H100)**. Unmeasured. Requires changing the loop, not the frozen sampling parameters.

| GPU | BW / T4 | Low s/cond (speedup) | Likely s/cond (speedup) | High s/cond (speedup) | Likely hours, full 2,054 |
|---|---:|---:|---:|---:|---:|
| 2× T4 (measured) | 1.0 | 344 (1.0×) | 344 (1.0×) | — | **196.3** |
| L4 | 0.94 | 344 (1.0×) | 212 (1.6×) | 141 (2.4×) | **121** |
| RTX A6000 (A40 peer) | 2.40 | 143 (2.4×) | 126 (2.7×) | 63 (5.5×) | **72** |
| L40S | 2.70 | 127 (2.7×) | 102 (3.4×) | 51 (6.7×) | **58** |
| A100 80 GB PCIe | 6.05 | 57 (6.0×) | 48 (7.1×) | 19 (18×) | **28** |
| A100 80 GB SXM | 6.37 | 54 (6.4×) | 47 (7.3×) | 19 (18×) | **27** |
| H100 SXM | 10.47 | 33 (10.5×) | 30 (11.4×) | 10 (34×) | **17** |
| H100 NVL | 12.19 | 28 (12.2×) | 28 (12.1×) | 9 (36×) | **16** |

Hours = `n_conditions × seconds / 3600`. No extra time for first-time weight download, environment setup, or idle; add a buffer (see recommendation).

### VRAM caution (L4 / other 24 GB cards)

vLLM’s Gemma 4 recipe states E4B-IT BF16 wants **at least one 24 GB+ GPU**, so an L4 is the official minimum on paper. This run’s working set is **unproven on one 24 GB card**: weights alone are 15.5 GB, and the 2× T4 pilot already peaked at ~13.8 GB **on one of two split devices**. Treat L4 / A10 (24 GB) as **tight / maybe OOM** for 4k-prefill + 1024 decode, especially at R=3. Prefer **≥40–48 GB** unless a one-GPU memory plan is measured first.

### vLLM and Gemma 4 / CellGemma

- vLLM documents **`Gemma4ForCausalLM` as a supported architecture** (https://docs.vllm.ai/en/stable/models/supported_models/ — the HTML fetch later returned HTTP 429; this is from the public supported-models list / search snapshot). CellGemma uses that architecture.
- Gemma 4 recipes: E4B IT BF16 minimum **1× 24 GB+** (https://docs.vllm.ai/en/stable/getting_started/examples/gemma4_recipe/).
- Fine-tuned E2B/E4B checkpoints can omit `k_norm.weight` on the 18 KV-shared layers (`transformers` prunes them; original Google checkpoints ship the tensors redundantly). That broke older vLLM loaders. **PR https://github.com/vllm-project/vllm/pull/54917 was merged 7 September 2026** (commit `f2d45f26`), superseding closed PR/issue https://github.com/vllm-project/vllm/issues/41504. A **recent** vLLM build should load fine-tuned E4B checkpoints. This was **not tested** on `google/cellgemma-e4b`.
- High-end tok/s assumes a short load+generate test passes, then a batched rewrite. Do not treat high-end dollars as a quote.

## 3. Public prices (fetched 2 Dec 2026)

All USD except where noted. Per-GPU-hour unless stated.

### Google Colab (Pay As You Go / Pro)

- Official: https://colab.research.google.com/signup and https://colab.research.google.com/signup/pricing  
  PAYG: no subscription, pay only for compute units used. **Pro includes 100 compute units/month; Pro+ includes 600/month.** Units **expire after 90 days** and are **not refundable**. Paid Colab is listed as available in Indonesia.
- This fetch of the official signup page was **localized and did not show a USD pack price** (an earlier pass rendered **CA$67.20/month for Pro+**). **Google does not publish compute units per hour** on that page.
- Third-party reads of Google’s US page (not official; dated): **US$9.99 per 100 compute units**, Pro **US$9.99/month**, Pro+ **US$49.99/month** — Fastero, checked 1 Dec 2026, https://fastero.com/blog/colab-compute-units (cites Android Authority / Tom’s Guide). Treat USD list prices as **unconfirmed on the official HTML this session**.
- User-reported CU/hour (same writeup and earlier notes; **not official**, and several reports say rates rose after late October 2026): L4 about **1.54–1.94 CU/h**; A100 40 GB about **5.3–7 CU/h**; A100 80 GB about **6.8–8.9 CU/h**. Check the live rate in the Colab resource panel. H100 (and some newer GPUs) have been Pro+ only since August 2026.
- Implied unofficial $/hour if $9.99/100 CU still holds: L4 ~**$0.15–0.19/h**; A100 40 GB ~**$0.53–0.70/h**. Sessions are capped (commonly 12 h, Pro+ background longer); a 28 h A100 job needs **multiple sessions**. Units expire in 90 days, so a slow stretch-out can waste leftover units.

### Runpod (official spelling)

- Pricing page, updated **26 November 2026**: https://www.runpod.io/pricing  
- GPU-model list (Community/Secure attributes; page “Last Published: Tue Dec 01 2026 17:40:45 GMT”): https://www.runpod.io/gpu-models  
- Billing: https://docs.runpod.io/accounts-billing/billing — **per-second**, no commitment, credits prepaid, **can start with as little as $10**. To deploy a Pod you need **at least one hour of credits** for that configuration. Docs suggest prepaid cards deposit **≥ $100** (a card tip, not a $100 platform minimum). Default spend cap $80/h. Storage is extra (~$0.10–0.20/GB/month; check the billing page). Credits are non-refundable.

Prices from those two official pages (Community from gpu-models; Secure matches the pricing page):

| GPU | VRAM | Community $/h | Secure $/h |
|---|---:|---:|---:|
| L4 | 24 GB | 0.44 | 0.69 |
| RTX A6000 | 48 GB | **0.33** | 0.69 |
| A40 | 48 GB | 0.35 | 0.59 |
| L40 | 48 GB | 0.69 | 0.82 |
| L40S | 48 GB | 0.79 | 1.09 |
| RTX 6000 Ada | 48 GB | 0.74 | 1.09 |
| A100 PCIe | 80 GB | 1.19 | 2.09 |
| A100 SXM | 80 GB | 1.39 | 2.19 |
| H100 PCIe | 80 GB | 1.99 | 2.89 |
| H100 SXM | 80 GB | 2.69 | 4.39 |
| H100 NVL | 94 GB | 2.59 | 3.19 |

Community is cheaper (partner-hosted). Secure is Runpod’s data-center offering. Both are on-demand in the docs consulted here; Community availability and host quality vary. Confirm the live offer in the console — these are list prices on the marketing pages, not a reserved quote.

### Lambda GPU Cloud

- Official: https://lambdalabs.com/service/gpu-cloud#pricing  
- Pay **by the minute**, no egress fees stated, plus tax. **No minimum top-up was stated** on the pricing section fetched.

1× instance table (per GPU-hour):

| GPU | $/h |
|---|---:|
| Quadro RTX 6000 24 GB | 0.69 |
| A6000 | 1.09 |
| A10 | 1.29 |
| A100 SXM 40 GB | 1.99 |
| A100 PCIe 40 GB | 1.99 |
| GH200 | 2.59 |
| H100 PCIe | 3.79 |
| H100 SXM | 4.89 |
| B200 | 7.99 |

There is **no 1× A100 80 GB** in that 1× table (80 GB appears on 8× HGX A100 at $3.19/GPU/h). A10 is 24 GB — same VRAM caution as L4.

### Modal

- Official: https://modal.com/pricing  
- Billed **per second**. **No pre-purchase required.** Starter plan is $0 plus **$30/month free compute credits**. CPU and memory are billed separately; some regions are 1.15–1.75×; non-preemptible is 3×. GPU-only dollars below are therefore a **lower bound**.

Per-second rates from the official GPU price table on that page, and ×3600:

| GPU | Official $/s | Implied $/h (= ×3600) |
|---|---:|---:|
| L4 | 0.000206 | **0.74** |
| A10 | 0.000275 | 0.99 |
| L40S | 0.000553 | **1.99** |
| A100 40 GB | 0.000608 | **2.19** |
| A100 80 GB | 0.000747 | **2.69** |
| H100 SXM5 | 0.001192 | **4.29** |

**Ambiguity on the same official page:** a worked example uses **“$3.95 / GPU-hr”** for H100 (`Avg 50 GPUs × 24 hrs × $3.95 / GPU-hr`). That does not match 0.001192 × 3600 = $4.29. Both figures are on https://modal.com/pricing. This note uses the **per-second table × 3600** for the cost rows, and shows the $3.95 example as a footnote, not a resolved official hourly.

### Vast.ai

- Pricing (marketplace, JS-rendered): https://vast.ai/pricing — **this session could not read live offer prices** (static fetch had no numbers; public API endpoints returned 403 / bad request). **No Vast $/hour is quoted here.**
- Billing: https://docs.vast.ai/guides/reference/billing — pre-payment required, per-second, no minimum hours. Storage and bandwidth are extra and vary by host. Unspent credit-card credits are often refundable; crypto is not.
- Official minimum deposit: **$5** — https://docs.vast.ai/guides/get-started/quickstart (“What is a minimum deposit amount? The minimum deposit amount on Vast.ai is $5.”).
- If using Vast later, read live offers in the console. Third-party snapshots are not used as prices in this note.

## 4. Cost table (likely hours; R=1 ≈ R=3)

Hours are the **likely** column from §2. Dollars = hours × listed $/h, **GPU time only** (no storage, tax, Modal CPU/RAM, or retry). Low–high dollar bands for the full panel use the low/high hour estimates × the same $/h.

`*` = hours borrowed from H100 SXM because official H100 PCIe bandwidth was not in the fetched product table; if PCIe bandwidth is lower, cost is higher.  
`~` = A100 40 GB hours use the A100 80 GB PCIe likely time as a stand-in (40 GB bandwidth not in the fetched datasheet).  
`†` = A40 hours use the A6000 bandwidth model as a rough 48 GB Ampere peer (A40 official bandwidth not fetched).

| GPU | Provider | $/h | Tier A (650), R=1 or R=3 | Full (2,054), R=1 or R=3 | Full panel $ low–high |
|---|---|---:|---|---|---|
| 2× T4 (baseline) | Kaggle free | 0 | 62.1 h / $0 | 196.3 h / $0 | $0 |
| L4 24 GB | Runpod Community | 0.44 | 38.3 h / $17 | 121 h / $53 | $36–86 |
| L4 24 GB | Runpod Secure | 0.69 | 38.3 h / $26 | 121 h / $84 | $56–135 |
| L4 24 GB | Modal (GPU only) | 0.74 | 38.3 h / $28 | 121 h / $90 | $60–146 |
| RTX A6000 48 GB | **Runpod Community** | **0.33** | **22.7 h / $7.50** | **72 h / $24** | **$12–27** |
| RTX A6000 48 GB | Runpod Secure | 0.69 | 22.7 h / $16 | 72 h / $49 | $25–56 |
| A40 48 GB † | Runpod Community | 0.35 | 22.7 h / $8 | 72 h / $25 | $13–29 |
| A40 48 GB † | Runpod Secure | 0.59 | 22.7 h / $13 | 72 h / $42 | $21–48 |
| RTX A6000 48 GB | Lambda | 1.09 | 22.7 h / $25 | 72 h / $78 | $39–89 |
| L40S 48 GB | Runpod Community | 0.79 | 18.4 h / $15 | 58 h / $46 | $23–57 |
| L40S 48 GB | Runpod Secure | 1.09 | 18.4 h / $20 | 58 h / $63 | $32–79 |
| L40S 48 GB | Modal (GPU only) | 1.99 | 18.4 h / $37 | 58 h / $116 | $58–145 |
| A100 80 GB PCIe | Runpod Community | 1.19 | 8.7 h / $10 | 28 h / $33 | $13–39 |
| A100 80 GB PCIe | Runpod Secure | 2.09 | 8.7 h / $18 | 28 h / $58 | $23–68 |
| A100 80 GB SXM | Runpod Community | 1.39 | 8.5 h / $12 | 27 h / $37 | $15–43 |
| A100 40 GB ~ | Lambda | 1.99 | 8.7 h / $17 | 28 h / $55 | $22–65 |
| A100 40 GB ~ | Modal (GPU only) | 2.19 | 8.7 h / $19 | 28 h / $60 | $24–71 |
| A100 80 GB | Modal (GPU only) | 2.69 | 8.7 h / $23 | 28 h / $74 | $30–87 |
| H100 PCIe * | Runpod Community | 1.99 | 5.5 h / $11 | 17 h / $34 | $12–37 |
| H100 SXM | Runpod Community | 2.69 | 5.5 h / $15 | 17 h / $46 | $15–50 |
| H100 NVL | Runpod Community | 2.59 | 5.1 h / $13 | 16 h / $42 | $14–42 |
| H100 PCIe * | Lambda | 3.79 | 5.5 h / $21 | 17 h / $65 | $22–71 |
| H100 SXM | Lambda | 4.89 | 5.5 h / $27 | 17 h / $84 | $28–92 |
| H100 SXM5 | Modal (GPU only) | 4.29 | 5.5 h / $23 | 17 h / $74 | $25–80 |

Colab (unofficial $/h, not in the main grid): if $9.99/100 CU and ~5.3–7 CU/h for an A100 40 GB still hold, a likely **~28 h** full-panel job is roughly **$15–20** of units — possibly the cheapest money, but CU/h is unpublished, rates were reported to have risen in late 2026, and you would need several capped sessions. L4 Colab looks cheap per hour (~$0.15–0.19) but may not fit and is only ~1.6× faster in the likely estimate (still ~121 h).

## 5. Recommendation (do not buy yet)

**Cheapest sensible paid option:** a **single ≥48 GB native-BF16 GPU** on **Runpod Community Cloud**, preferably **RTX A6000 at $0.33/h** (or Community **A40 at $0.35/h**).

| | |
|---|---|
| Likely full-panel cost (R=1 or R=3) | **about $24** GPU time (72 h × $0.33) |
| Estimated range | **$12–27** (high/vLLM vs low/bandwidth-only) |
| Practical prepaid | Runpod can start at **$10**, but the job itself needs ~$24 plus storage and a buffer. Plan on a **$30–40** credit balance so the Pod can start (1 hour of credits required) and finish without hitting zero. |
| If Community host quality is a concern | **Secure A40 $0.59/h ≈ $42** likely, or **Secure A6000 $0.69/h ≈ $50** likely. |

Faster, still reasonable: **Runpod Community A100 PCIe $1.19/h**, likely **~28 h / $33** for the full panel (about one long day plus setup). H100 Community is similar money (~$34–46) and fewer hours (~16–17) if you want it done sooner.

**Not recommended as first paid pick:** L4 (VRAM may be too tight; likely still >100 h); Lambda and Modal for this script-shaped job (higher $/h than Runpod Community; Modal also bills CPU/RAM); Colab as the primary plan (unpublished CU/h, session caps) unless you already have units and can babysit sessions.

**Suggested paid procedure, only if later approved:** rent the A6000 (or A40), run **1–2 conditions** with the existing HF notebook, compare s/condition to 344 s, then either finish the panel or try a short vLLM load of `google/cellgemma-e4b` before any batched rewrite. Keep using **free Kaggle** if a ~7-week full panel (or ~3-week tier A) is acceptable.

## 6. Sources

Fetched or opened 2 December 2026 unless a page itself carries an earlier update date.

1. NVIDIA T4: https://www.nvidia.com/en-us/data-center/tesla-t4/  
2. NVIDIA L4: https://www.nvidia.com/en-us/data-center/l4/  
3. NVIDIA L40S: https://www.nvidia.com/en-us/data-center/l40s/  
4. NVIDIA RTX A6000 datasheet: https://www.nvidia.com/content/dam/en-zz/Solutions/products/workstations/nvidia-rtx-a6000-datasheet.pdf  
5. NVIDIA A100 datasheet (80 GB): https://www.nvidia.com/content/dam/en-zz/Solutions/Data-Center/a100/pdf/nvidia-a100-datasheet-nvidia-us-2188504-web.pdf  
6. NVIDIA H100: https://www.nvidia.com/en-us/data-center/h100/  
7. Runpod pricing (updated 26 Nov 2026): https://www.runpod.io/pricing  
8. Runpod GPU models (published 1 Dec 2026 17:40 GMT): https://www.runpod.io/gpu-models  
9. Runpod billing: https://docs.runpod.io/accounts-billing/billing  
10. Lambda GPU Cloud pricing: https://lambdalabs.com/service/gpu-cloud#pricing  
11. Modal pricing: https://modal.com/pricing  
12. Vast.ai pricing (no live numbers this session): https://vast.ai/pricing  
13. Vast.ai billing: https://docs.vast.ai/guides/reference/billing  
14. Vast.ai official $5 minimum deposit: https://docs.vast.ai/guides/get-started/quickstart  
15. Colab signup / pricing: https://colab.research.google.com/signup , https://colab.research.google.com/signup/pricing  
16. Third-party Colab unit prices and CU/h (1 Dec 2026): https://fastero.com/blog/colab-compute-units  
17. vLLM supported models: https://docs.vllm.ai/en/stable/models/supported_models/  
18. vLLM Gemma 4 recipe: https://docs.vllm.ai/en/stable/getting_started/examples/gemma4_recipe/  
19. vLLM fine-tune loader fix, merged 7 Sep 2026: https://github.com/vllm-project/vllm/pull/54917 (supersedes https://github.com/vllm-project/vllm/issues/41504)  
20. Pilot measurements: `results/pilot/cellgemma_raw_outputs.csv`, `results/pilot/run_state.json`
