# EXPLORATORY — Follow-up to the held-out MIX-Seq test: input platform and prompt dose (PRE-REGISTRATION VI)

**Status:** EXPLORATORY, pre-registered (`notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md`, sha256
`ce9481d90169f2e7da2d2fb44619f86ad51f06c6210536be49bfc9dc680ebf11`, frozen in commit `40fe44c` before any generation).
Not part of Paper 1. No wet-lab validation. Nothing published.
All numbers in the tables below come from `analysis/EXPLORATORY_followup_summary.json`, produced by the frozen script
`scripts/EXPLORATORY_heldout_followup_analyse.py` without modification. Numbers marked **post hoc** come from
`posthoc/posthoc_summary.json` (script `scripts/EXPLORATORY_heldout_followup_posthoc.py`), were not pre-registered, and carry no
inferential weight.

## What was run
328 generations of CellGemma (same model, revision, bf16 and decoder settings as PREREG V: T=0.7, top_k=64, top_p=0.95, max 1024 new
tokens) on one Runpod A100-SXM4-80GB, drug trametinib only:
* `xo_tahoe`: 17 lines x 6 reps, 0.5 uM prompt, input = 20-cell pool of Tahoe-100M DMSO control cells (plate 12). 102 generations.
* `xo_mix`: same 17 lines x 6 reps, 0.5 uM, input = 20-cell pool of MIX-Seq DMSO singlets, built by the identical rule. 102 generations.
* `dose005`: 62 held-out MIX-Seq lines x 2 reps, 0.05 uM, input identical to PREREG V (all-cell MIX-Seq profile). 124 generations.

The 17 crossover lines are in both Tahoe-100M and MIX-Seq (10 use MIX-Seq expt 3, 7 use expt 10). No extra-drug arm (gate failed) and
no longer-token arm.
Integrity (script output): 328/328 rows, no duplicates, no errors, finite logits; concentration, line and slot seed match the frozen
grid; 100% of generations scorable in every arm. 95.4% of generations hit the token cap (15 of 328 ended with EOS).
Raw outputs `raw/cellgemma_raw_outputs.csv`, sha256 `cefac773…fb20` (matches the runner log).

## Results
Scoring is the PREREG V rule. M1 = sign agreement of the first 100 up and 100 down genes (chance 0.50). Tests: one-sided sign-flip
permutation (10,000 permutations), alpha 0.05, uncorrected.

| id | contrast | n lines | mean A | mean B | difference (95% bootstrap) | lines positive | p | decision |
|---|---|---|---|---|---|---|---|---|
| H-X1 | Tahoe-style input minus MIX-style input, Tahoe 0.5 uM truth | 17 | 0.986 | 0.890 | **+0.096** (0.071 to 0.120) | 17/17 | 0.0001 | supported |
| H-X2 | Tahoe-style input minus leave-line-out drug-mean list DM, Tahoe truth | 17 | 0.986 | 0.937 | **+0.048** | 15/17 | 0.0007 | supported |
| H-D1 | model 0.05 uM minus model 0.5 uM (PREREG V reps 0-1), MIX-Seq truth | 62 | 0.602 | 0.680 | **-0.078** (-0.101 to -0.055) | 15/62 | 1.0 | not supported |
| H-D2 | model 0.05 uM minus DM, MIX-Seq truth | 62 | 0.602 | 0.771 | **-0.169** (-0.200 to -0.136) | 4/62 | 1.0 | not supported |

Pre-registered readings (codes from the summary's `decision`):
* Crossover: **PLATFORM_SHIFT_COSTS_AND_NATIVE_INPUT_BEATS_DM.** On lines the model has plausibly seen, a Tahoe-style input scores above
  the MIX-Seq-style input and above the leave-line-out generic list. Holm-adjusted p (descriptive): 0.0004 and 0.0021.
* Dose: **NO_DOSE_EFFECT_BELOW_BEST_DM.** The lower prompt dose is worse, not better, and stays far below DM.
  The result is in the opposite direction to H-D1 (47 of 62 lines lower at 0.05 uM).
* Sensitivities (not hypotheses): H-X1 on the 10 expt-3 lines only +0.115 (10/10 positive). H-D1 with all 3 PREREG V reps at 0.5 uM -0.075.

### Descriptive results (no inference unless stated)
Crossover, 17 lines, Tahoe truth, mean M1:

| | M1 |
|---|---|
| random | 0.500 |
| G (drug-agnostic prior) | 0.751 |
| NN (nearest Tahoe line) | 0.828 |
| DM5 (5 uM list) leave-line-out | 0.903 |
| DM leave-line-out | 0.937 |
| model, MIX-style input | 0.890 |
| model, Tahoe-style input | 0.986 |

* Tahoe-style minus MIX-style by experiment: expt 3 (10 lines) +0.115 (0.977 vs 0.862); expt 10 (7 lines) +0.068 (0.998 vs 0.930).
* MIX-style input vs DM (post hoc): -0.047, below DM on 14 of 17 lines; above G (+0.139) and above NN (+0.062).
* The four lines that also have a MIX-Seq truth (J82, LoVo, MIA PaCa-2, NCI-H23), scored on the MIX-Seq truth, n = 4: Tahoe-style input
  0.766, MIX-style pool input 0.765, PREREG V all-cell input 0.787, DM leave-line-out 0.809.

Dose bracket, 62 held-out lines, MIX-Seq truth, mean M1:

| | M1 |
|---|---|
| G | 0.509 |
| DM005 (Tahoe drug mean built at 0.05 uM) | 0.613 |
| NN (nearest Tahoe line) | 0.682 |
| DM (0.5 uM) | 0.771 |
| model, 0.05 uM prompt | 0.602 |
| model, 0.5 uM prompt (PREREG V reps 0-1) | 0.680 |

* Model at 0.05 uM vs DM005 (post hoc): -0.011 (bootstrap -0.042 to 0.021; 33 of 62 lines above). It is level with the list built for its own dose, and 0.169 below DM.
* Model vs NN (post hoc): at 0.5 uM -0.002 (-0.029 to 0.025); at 0.05 uM -0.080 (-0.114 to -0.044). At 0.5 uM the model equals a nearest-Tahoe-line transfer.
* Thyroid lines (model 0.05 uM / 0.5 uM reps 0-1 / DM): 8505C 0.687 / 0.632 / 0.743; CAL62 0.656 / 0.649 / 0.739. Two lines, no inference.

## Verification by an independent reviewer (post hoc)
* Frozen analysis re-run into a scratch directory: all five output files byte-identical to the committed ones.
* The four contrasts recomputed from the raw text with the frozen scorer and separate aggregation and test code: +0.0957, +0.0483, -0.0778, -0.1692; same signs and counts.
* Hashes: prereg, analysis script, build script, runner, all run inputs, baselines, base runner and run bundle match the table in prereg section 12 and `run_inputs/MANIFEST.json`.
* Implementation matches the prereg: lines, reps, seeds, tests, one-sided direction, truths (Tahoe 0.5 uM entry per line; MIX-Seq truth for dose and the 4 lines), 0.5 uM comparison on PREREG V reps 0-1, DM fixed as "best DM". No discrepancy found.

## What this does and does not show
**Shows.**
* On 17 lines present in Tahoe-100M, the same model scores much higher when its input is a Tahoe-style control pool than when it is a MIX-Seq-style pool built by the same rule (17 of 17 lines, +0.096). Input platform changes the output a lot.
* Lowering the prompt dose to 0.05 uM does not rescue the held-out result. It lowers M1 by 0.078. The dose mismatch (0.5 vs the 0.1 uM truth) is not what separates the model from DM in PREREG V.
* At 0.5 uM on held-out lines the model sits at the nearest-Tahoe-line baseline (0.680 vs 0.682). That is "equivalent to a nearest-line transfer", not evidence of line-specific biology beyond it.
* Together with PREREG V: the platform cost on seen lines (+0.096) is numerically about the size of the PREREG V gap to DM on held-out lines (-0.094). The two numbers use different lines and different truths, so this is a rough size comparison, not an equality.

**Does not show.**
* It does not show that the model works on unseen lines. No unseen-line test with native-platform input exists in these data, because unseen lines are by construction not in Tahoe.
* It does not show that the PREREG V failure is only a platform problem. The seen-line crossover shows a platform cost; it cannot say how much of the held-out gap is platform and how much is "unseen line". Both readings remain open.
* Tahoe-style input scoring 0.986 against Tahoe truth is compatible with memorisation of the training labels for these lines, and with real generalisation from the controls. These data cannot separate the two. H-X2 therefore says only that on lines the model has probably seen, native input gets above a generic list; it is not a test of biology.
* The Tahoe advantage is tied to the Tahoe truth. On the four lines with a MIX-Seq truth the Tahoe-style input does not beat the MIX-style input (0.766 vs 0.765, n = 4). So the gain may reflect agreement between a Tahoe-style input and a Tahoe-style truth, not a better prediction of the cell's response in general.
* It does not support any wet-lab or clinical claim.

## Checks for artefacts (post hoc, not pre-registered)
* **Circularity of the Tahoe input.** The input pool is 20 DMSO cells from plate 12. The truth entries are on plate 8 (16 lines) and plate 2 (NCI-H23). So the input cells are not the same-plate controls of the truth entry. Whether the DE control arm was plate-matched is not recorded in the truth files, so shared cells cannot be fully excluded. The cell line itself is shared by construction.
* **MIX-style input vs DM.** Model(MIX input) minus DM leave-line-out: -0.047 (bootstrap -0.080 to -0.015), 3 of 17 lines positive. Model(Tahoe input) minus DM: +0.048 (0.024 to 0.068).
* **Experiment 3 vs 10.** Platform cost +0.115 (0.090 to 0.143) on the 10 expt-3 lines, +0.068 (0.034 to 0.104) on the 7 expt-10 lines. Difference 0.047, permutation p = 0.071 (two-sided), so no clear chemistry effect. The cost is positive in both strata. The Tahoe-style score on expt-10 lines is 0.998, near the ceiling, which compresses that stratum. Experiment and line identity are confounded.
* **Four MIX-truth lines (model M1 on MIX truth):** Tahoe-style input, MIX-style pool input, PREREG V all-cell input, DM leave-line-out.
  J82 0.707, 0.697, 0.720, 0.824. LoVo 0.818, 0.816, 0.820, 0.843. MIA PaCa-2 0.715, 0.725, 0.795, 0.780. NCI-H23 0.823, 0.823, 0.811, 0.792.
  Input type makes no visible difference against this truth.
* **Output overlap (top-100 lists, Jaccard, mean of up and down, mean over 17 lines).** Rep to rep within one input: 0.506 (Tahoe-style), 0.413 (MIX-style). Same line, Tahoe-style vs MIX-style input: 0.104. Different lines, same input: 0.073 (Tahoe-style), 0.083 (MIX-style). So the two inputs give almost different gene lists for the same line, barely more alike than lists for different lines. Overlap of either input's lists with the generic all-line DM top-100: 0.043 and 0.047, so the Tahoe-style outputs are not just the generic list.

## Limits
* The training split is unpublished. "Seen" for the 17 crossover lines and "held out" for the 62 are assumptions.
* The Tahoe truth is from the data family the model was trained on. Scores on it are not comparable with PREREG V scores, and DM leave-line-out (0.937) is a high bar.
* Input pools are 20 cells on both platforms. PREREG V used all cells.
* 7 of 17 crossover lines use MIX-Seq expt 10 (10x v3); the rest use expt 3. Tahoe controls come from plate 12 only. The two platforms differ in more than chemistry (cell state, culture, pooled-sample design).
* One drug, trametinib. The extra-drug gate failed for all candidates.
* M1 is sign agreement of top lists, not effect size. MIX-Seq truth is one replicate per line.
* The truth dose is 0.1 uM; 0.05 and 0.5 uM bracket it but neither equals it.
* Four tests, uncorrected. Holm-adjusted p is descriptive. H-X1's p of 0.0001 is the floor of 10,000 permutations.
* 95.4% of generations hit the 1,024-token cap.
* Post hoc checks used a fresh random seed (20270301) and were not pre-registered.

## Deviations and costs
* Run on one A100-SXM4-80GB as pre-registered. Wall time about 700 s for 328 generations.
* Cost about $0.64 (balance 9.485 to 8.842). The pre-registered cap was $4.00.
* The pod carried its own self-terminating timer and was also terminated manually after download.
* The runner was used as pre-registered. No analysis was changed after outputs existed. No deviation from the pre-registration was found.
* The prereg file text still says "DRAFT"; the frozen file's sha256 matches the recorded hash, so the text was not edited after freezing.
