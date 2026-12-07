# EXPLORATORY — PREREG IV Addendum A (unsubsampled A549 ladder) and Addendum B (HT-29 replication)

**Status:** EXPLORATORY. Designs, decision rules and inputs frozen and pushed before generation
(`notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md`, `_B.md`); analysis script committed before any result
existed. 960 generations on one A100-80GB (raw sha256 `f9b38a8c…ce8d`, 960/960 rows, no duplicate keys,
no errors, all finite; 71-86% hit the 1,024-token cap, which earlier work showed does not shorten the
scored top-100 lists). Pod cost $1.56 (cap $2.00). Not published; no wet-lab; mRNA, not viability.
Numbers: `analysis/EXPLORATORY_addenda_summary.json`. Intervals are 95% bootstrap over the 24 drugs.

**Read this first.** (1) "k1" profiles are ~20-cell micro-pseudobulks, not raw single cells (see
`../line2/PHASE0_REPORT.md`). (2) A549 and HT-29 at these drugs are Tahoe-100M conditions, and the
project's earlier notes treat the shipped A549 profiles as exact training prompts, so everything below is
most safely read as **in-distribution behaviour**, not generalisation to unseen cells or drugs.

## Addendum A — pooling without resampling (A549)
| point | k1 | u3 | u10 | u30 | u100 |
|---|---|---|---|---|---|
| M1 | 0.932 | 0.934 | 0.932 | 0.933 | 0.936 |
| M2 | -0.016 | 0.008 | 0.000 | 0.006 | 0.013 |
| M3 | 0.055 | 0.054 | 0.052 | 0.053 | 0.053 |

- **A1 / A1-eq: equivalent within 0.02.** M1(k1) - M1(u100) = -0.0035 [-0.009, +0.0015]; Spearman(M1,
  log k) = +0.50, so no degradation. Pooling 60 to 2,000 raw cells' worth of counts does not lower
  directional accuracy.
- **A2: "unresolved" under the frozen rule**, because the rule did not anticipate the direction found.
  d_u = M2(k1) - mean M2(unsubsampled pools) = -0.023 [-0.035, -0.010] (pooling *raises* M2 slightly);
  d_k for the resampled pools = +0.052 [0.020, 0.086]; d_k - d_u = +0.074 [0.041, 0.108]. Descriptively:
  the earlier M2 drop belongs to multinomial resampling to 1,543 counts, not to pooling.
- Paired unsubsampled-minus-resampled M1 differences are all within ±0.003 with intervals spanning 0.

## Addendum B — second cell line (HT-29)
M1: h_k1 0.922, h_u100 0.928, h_d500 0.902; Baseline G 0.691.
- **B1 validity: replicated.** h_k1 - G = +0.232, permutation p = 0.0001.
- **B2 drug identification: replicated.** Top-1 accuracy 0.667 [0.458, 0.833] for h_k1 (rule: lower bound
  > 0.25; chance 0.042); 0.708 for h_u100 and 0.750 for h_d500. Right-drug vs wrong-drug M1: 0.922 vs 0.647.
- **B3 pooling: equivalent within 0.02.** M1(h_k1) - M1(h_u100) = -0.005 [-0.010, -0.001]; the pool is,
  if anything, marginally better.
- **B4 low depth: replicated.** M1(h_u100) - M1(h_d500) = +0.026 [0.011, 0.046] (depth and resampling
  are confounded in this contrast, as pre-stated).
Four tests, no multiplicity correction.

## Post hoc cross-line control (not pre-registered)
Scoring each line's k1 generations against the *other* line's measured truth for the same drug:
| generations | own-line truth | other-line truth | difference |
|---|---|---|---|
| A549 | 0.932 | 0.802 | +0.130 [0.104, 0.158] |
| HT-29 | 0.922 | 0.815 | +0.108 [0.083, 0.134] |

Own-line truth wins for 23/24 drugs in both directions. Measured truths for the same drug agree in sign
across the two lines on only 59% of genes, and the model's output gene lists for the same drug overlap
0.13 (Jaccard) across lines vs 0.41 within HT-29 and 0.08 across drugs. So the output is specific to the
cell line as well as to the drug.

## What this supports, and what it does not
Supported on two lines: CellGemma's predicted direction of expression change matches measured Tahoe-100M
responses far above a drug-agnostic baseline, identifies the drug and the cell line, is unaffected by how
many control cells are pooled into the input, and loses about 0.02-0.03 M1 when the input is cut to 500
counts. Not supported or not tested: generalisation outside Tahoe-100M conditions; agreement on effect
magnitude (M2 about 0, M3 about 0.05 everywhere); a bulk-RNA-seq anchor for HT-29 (not obtainable);
viability; anything thyroid. HT-29 controls come from one plate and an approximated pooling rule.
