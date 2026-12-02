# Runpod speed test — CellGemma e4b, B-CPAP x {Docetaxel, Gemcitabine}, R=3 (2 Dec 2026, WITA = UTC+8)

## What ran
- Pod `[redacted-pod-id]`: 1x NVIDIA A100-SXM4-80GB, **SECURE cloud, $2.19/h**, US-MD-1, 50 GB container disk, no volume,
  image runpod/pytorch:1.0.2-cu1281-torch280-ubuntu2404 (torch 2.8.0+cu128) + transformers 5.25.0.
  Community A100 SXM ($1.39) and H100 SXM ($2.69) create calls failed with "no instances available" (community stock NONE),
  A100 PCIe community was also NONE, so secure A100 SXM was used.
- Created 23:34:56 WITA, terminated 23:50 WITA (~15 min). list-pods afterwards: empty.
- Balance $15.00 -> $14.46 (**test cost ~$0.54, measured from balance**).
- Access via exec-pod only (no SSH key registered, no account settings touched).
- Frozen settings: CONC 5 uM, T 0.7, max_new_tokens 1024, SEED 20261202, R=3, native bf16 (all params bf16, preflight finite).
  Frozen bundle zip sha256 + 15-file manifest verified on the pod; local frozen files unchanged.

## Measured
| item | value |
|---|---|
| pod create -> container answering exec | ~9 s |
| pip install transformers 5.25.0 + accelerate | first try stalled (~6 min, killed); retry ~2.5 min (PyPI slow while weights downloaded) |
| weights download (15.57 GB, 24 parallel ranged curls, pinned rev) | 211 s (~74 MB/s); single stream was ~2.6 MB/s; sha256 check 11 s, all OK |
| model load to GPU | 15.4 s (15.47 GB on GPU) |
| prefill, 6 rows x 4212 padded tokens | 1.21 s (~20.6k prompt tok/s) |
| **2 conditions x 3 reps, one batched call** | **72.3 s -> 36.1 s/condition**; decode 14.4 steps/s, 59.4 tok/s aggregate; peak 19.8 GB |
| throughput probe 8 cond/call (24 seqs, repeated prompts, not saved) | 76.3 s -> 9.53 s/cond, peak 32.9 GB |
| throughput probe 16 cond/call (48 seqs, not saved) | 82.9 s -> 5.18 s/cond, peak 50.3 GB |
| GPU util during decode (nvidia-smi) | 45-63 % (HF generate is per-step-overhead bound, not GPU bound) |
| pilot reference (Kaggle 2xT4) | 343.8 s/cond |

Padding sanity (greedy 32 tok, shorter prompt alone vs left-padded by 78 tokens): first 10 of 16 words identical, then diverges —
consistent with bf16 near-tie flips seen in CPU tests (not bitwise identical; equivalent in distribution).

## Output sanity vs pilot (same 2 conditions; n = 6 generations each -> weak evidence)
format_scorable 0.667 vs 0.667; truncation 0.667 vs 0.833; mean_n_up 215.5 vs 170.5; mean_n_down 130.2 vs 250.2;
within-repeat Jaccard 0.032 vs 0.034; drug-specificity ratio 0.195 vs 0.597. Tripwire verdict: REVIEW (small sample).
The flags come from 1-2 atypical reps in each set (runpod: two early-EOS Gemcitabine reps of 49/147 tokens and one Docetaxel rep 456 up/33 down;
pilot: one 23-token Gemcitabine rep and one Docetaxel rep 11 up/497 down). Format (+GENE/-GENE signed lists, ~250/250 when truncated) matches the pilot.
Not a sign of breakage, but not proof of equivalence; a larger-n check (e.g. the 12 pilot conditions) would settle it.

## Tier A (663 conditions) — ESTIMATES extrapolated from the measured numbers above
Assumes 16 cond/call (5.18 s/cond, measured on repeated prompts), 42 calls x ~83 s, plus ~10 min setup per pod (pip + weights + load, as measured here).
| plan | wall time (est.) | cost at secure $2.19/h | at community $1.39/h (if stock) |
|---|---|---|---|
| 1 pod | ~58 min gen + ~10 min setup = ~70 min | ~$2.5 | ~$1.6 |
| 2 pods | ~29 + 10 = ~40 min | ~$2.9 | ~$1.9 |
| 4 pods | ~15 + 10 = ~25 min | ~$3.7 | ~$2.3 |
| 1 pod at 8 cond/call (9.53 s/cond) | ~105 + 10 = ~115 min | ~$4.2 | ~$2.7 |
24 cond/call might fit (~68 GB est.) and be a bit faster; not measured. Add margin (+20-30 %) for stock/pip hiccups.
