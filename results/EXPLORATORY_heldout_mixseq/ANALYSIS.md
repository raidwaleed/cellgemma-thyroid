# EXPLORATORY — Held-out cell-line test of CellGemma on MIX-Seq (PRE-REGISTRATION V)

**Status:** EXPLORATORY, pre-registered (`notes/PREREG_HELDOUT_MIXSEQ.md`, sha256 `6ed4a109…`, frozen and pushed in
commit `e1f90b0` before any generation). Not part of Paper 1. No wet-lab validation. Nothing published.
All numbers below are from `analysis/EXPLORATORY_heldout_summary.json`, produced by the frozen script
`scripts/EXPLORATORY_heldout_mixseq_analyse.py` without modification.

## What was run
328 generations of google/cellgemma-e4b (rev `6212145e…`, bf16, T=0.7, top_k=64, top_p=0.95, max 1024 new tokens) on one
Runpod A100-SXM4-80GB: trametinib x 66 MIX-Seq lines x 3 reps, dabrafenib x 65 lines x 2 reps, prompt concentration 0.5 uM.
Raw outputs `raw/cellgemma_raw_outputs.csv`, sha256 `cef77e6c…66df` (matches the runner log). Integrity: 328/328 rows,
no duplicates, no errors, finite logits, concentration/line/seed all match the frozen grid.
"Held out" means only: line not in Tahoe-100M and MIX-Seq not among the ten listed fine-tuning datasets. The split
manifest is unpublished, so absence from training is not proven.

## Result (primary: trametinib, 62 held-out lines; M1 = sign agreement, chance 0.50)
| quantity | value |
|---|---|
| CellGemma M1 | **0.677** |
| G, drug-agnostic prior | 0.509 |
| DM, Tahoe average trametinib response (same list for every line) | **0.771** |
| truth noise ceiling (cross-experiment, 18 lines) | about 0.89 |

* **H1 (model > G): supported.** +0.169, 56/62 lines positive, permutation p = 0.0001.
* **H2 (model > DM): NOT supported; the model is worse.** Model minus DM = **-0.094** (95% bootstrap -0.116 to -0.073);
  55 of 62 lines negative. Same against the 5 uM list (-0.088).
* **H3 (line specificity): supported, small.** Own-line truth 0.677 vs other lines' truth 0.649; gap +0.029
  (95% bootstrap 0.010 to 0.046; 44/62 lines positive). The truth's own within-vs-across-line gap is 0.142.
* **Pre-registered reading (H1 yes, H2 no):** on unseen lines the model adds nothing beyond a generic drug response;
  a line-specific component is detectable but does not lift it above the generic list.
* **H4 (descriptive, n = 4, no inference):** the four lines that are in Tahoe score 0.787 (DM 0.809; model minus DM
  -0.023) against 0.677 (-0.094) for held-out lines. Direction is consistent with an unseen-line penalty on top of the
  assay/dose shift, but four lines cannot establish it.
* **H5 (dabrafenib, 7 BRAF-flagged lines): not supported.** Model 0.426, DM 0.442, G 0.533: the model is below chance and
  below the drug-agnostic prior. Its dabrafenib output does not separate BRAF-flagged from unflagged lines
  (top-100 Jaccard within-minus-between -0.019).
* **Thyroid lines (descriptive):** 8505C trametinib 0.626 (DM 0.743, G 0.512); CAL62 0.642 (DM 0.739, G 0.492).
  8505C dabrafenib 0.466 (DM 0.474).

## Things to keep in mind
* 99.7% of generations hit the 1024-token cap (earlier runs: 66-97%). 2 of 198 trametinib generations were unscorable
  (1%); every line has at least one scorable rep.
* Inputs are far from the model's training style (10x v2 vs Parse; top-1000 overlap with Tahoe controls about 0.08),
  the truth dose is 0.1 uM while the prompt says 0.5 uM, and truth is one replicate per line. The result therefore
  cannot separate "fails on unseen lines" from "fails under platform shift"; H4 hints at both.
* DM is built from Tahoe DE that the model was trained on, so the comparison is "model vs the average of its own
  training labels", which is the fair simple baseline.
* Five tests, uncorrected. M1 is sign agreement of top lists, not effect size.

## Deviations and costs
* A first pod was created at 08:36 UTC and sat idle for about three hours after the controlling session restarted; it
  produced no generations and consumed the remaining balance (about $0.83, above the $0.70 cap). No model output
  existed before the run reported here.
* The run reported here cost about $0.44 (balance 9.927 to 9.485), within the $0.70 cap. The pod carried its own
  shutdown timer and was terminated after download; no pods remain.
* The runner was invoked exactly as pre-registered. No analysis was changed after outputs existed.
