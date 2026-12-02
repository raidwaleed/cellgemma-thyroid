# Step 4: CellGemma tier-A predictions vs GDSC drug sensitivity in 13 thyroid cancer lines
Written 3 Dec 2026, 00:44 WITA (UTC+8). Script: `scripts/step4_compare_gdsc.py` (+ `scripts/step4_summary_table.py`),
run with `venv_analysis/bin/python` from the project root. All numbers below come from `step4_summary.json`.
Deviations from the preregistration: `notes/STEP4_DEVIATIONS.md` (PREREGISTRATION.md itself was not edited).

## The question in plain words
CellGemma was given each thyroid line's gene-expression profile plus a drug, and it wrote a list of genes it expects
to go up or down. We turned each list into one number, **S1**: higher means "more cell-death/stress genes up and
more cell-division genes down". The pre-registered bet (H1) was: drugs with higher S1 should be the ones that actually
kill the line in the GDSC lab screen, which means a **lower GDSC AUC** (AUC = how much of the cells survive across the
tested doses; 1 = no effect, lower = more killing). If H1 were right, the correlation between S1 and AUC inside each
line would be **negative**.

"Spearman rho" measures whether two rankings line up: -1 = perfectly opposite, 0 = unrelated, +1 = identical. A
"permutation test" asks how often a value this extreme would show up if we shuffled which drug goes with which score.

## Headline result: no association (H1 not supported)
| Test (prereg role) | Result |
|---|---|
| **Primary (confirmatory):** mean over 13 lines of per-line Spearman(S1, AUC), 44-46 GDSC2 drugs per line | **T = +0.032**, one-sided permutation p = **0.645** (10,000 drug-label shuffles; shuffled T: mean 0.001, SD 0.085). rho < 0 in **7/13** lines. |
| Prereg success rule (T < 0, p < 0.05, rho < 0 in >= 9 lines) | **Not met** on any of the three parts. |
| Baseline B1 (each drug's average AUC in ~730-950 non-thyroid lines) vs thyroid AUC | mean rho **+0.78**: how potent a drug is everywhere predicts thyroid response well. |
| Partial Spearman of S1 with AUC after removing B1 | mean **-0.016**: no added information. |
| Secondary 1 (exploratory): within each drug, do lines CellGemma scores higher respond better? (line-centred, 46 drugs, 11-13 lines each) | median rho_d = **+0.003**, p = 0.52 (Holm-adjusted 1.0); 23/46 negative. |
| Secondary 2 (exploratory): S1_alt (other proliferation gene set) | T = +0.047, p = 0.70 (Holm 1.0) |
| Secondary 2 (exploratory): S_len (length of the gene list) | T = +0.122, p = 0.96 (Holm 1.0); wrong sign. |

Per line (Spearman S1 vs AUC, 95% bootstrap CI, descriptive only; `step4_results_per_line.csv`, `bar_rho_per_line_CI.png`):
8305C +0.11 (-0.19, 0.41) · 8505C -0.09 (-0.42, 0.25) · ASH-3 -0.01 · B-CPAP +0.11 · BHT-101 -0.03 · CAL-62 -0.02 ·
FTC-133 +0.17 · HTC-C3 +0.12 · IHH-4 -0.05 · ML-1 +0.23 (-0.05, 0.49) · RO82-W-1 -0.09 · TT -0.16 (-0.47, 0.18) ·
TT2609-C02 +0.12. Every CI crosses zero. No line agrees in a way that stands out from chance, and with 13 lines tested
one line at |rho| ~0.2 is expected anyway.

**Plainly: the correlations are near zero.** CellGemma's S1 does not rank drugs by how well they kill these thyroid
lines, and it carries nothing beyond "this drug is potent in most cancer lines".

## Multiple testing
There is one confirmatory test (the primary); it is null. The three secondary p-values were Holm-adjusted as the
prereg says (all 1.0). Everything else (per-line p, Pearson, strata, class tables, flags) is descriptive. With this
many looks, a few "p < 0.05" numbers would appear by chance; none were treated as findings.

## Robustness and sensitivity (descriptive; no tests)
| Variant | mean rho (T) |
|---|---|
| LN_IC50 instead of AUC | +0.028 |
| only the 30 drugs whose GDSC top dose is >= 5 uM on all 13 lines (prompt dose inside the tested window) | -0.048 |
| R=1 (first repeat only) instead of mean of 3 | +0.022 |
| EXPLORATORY: drop the 107 generations that stopped early (EOS before 1,024 tokens) | +0.038 |
| EXPLORATORY: Pearson instead of Spearman | -0.068 (largest single line: BHT-101 -0.32, driven by one very potent drug) |
| by seen_tier: drug seen in single-cell training data (19 drugs) / L1000 only (14) / unseen in checked sources (12) | +0.089 / +0.069 / -0.125 |
| EXPLORATORY: drug level, mean S1 over lines vs mean AUC over lines (n=46) | rho = +0.008 (two-sided p 0.96) |
Nothing changes the conclusion. The -0.125 for "unseen" drugs is the opposite of what you would expect if training
exposure helped, and it rests on 12 drugs, so I read it as noise.
Missing data: 4 conditions had no scorable repeat (ML-1 Pyridostatin, B-CPAP Camptothecin, B-CPAP LY2109761, B-CPAP
Doxorubicin [GDSC1]); 3 GDSC2 pairs have no GDSC curve (ML-1 HKMTI-1-005, TT LY2109761, TT Niraparib). They were dropped
for that line only (592/598 pairs used). Removing 6 of 598 pairs cannot move a near-zero mean much.
GDSC1 drugs (Cabozantinib, Doxorubicin, Pazopanib, Ponatinib; different assay, never pooled): 4 drugs is too few for a
correlation; values are listed in `gdsc1_drugs_descriptive.csv`.

## Is the model ignoring the drug? (prereg diagnostics)
No. S1 varies with the drug: a line + drug additive model explains 66% of the variance of condition S1 (line alone
32%, drug alone 34%). Top-100 "up" lists overlap little between drugs in the same line (mean Jaccard 0.026), versus
0.256 between repeats of the same condition. DMSO controls score lower on average (S1 0.054) than drugs (0.125).
94.5% of generations hit the 1,024-token cap; 95.1% were scorable; median repeat SD of S1 = 0.051.
So the model does give drug-specific answers. They just do not line up with measured viability.

## Drug classes (EXPLORATORY; 2-5 drugs per class, so this is weak)
Percentile gap = (model rank of S1) - (GDSC rank of sensitivity), both within line, averaged over lines; > 0 means
the model rates the class as more lethal than GDSC shows (`EXPLORATORY_drug_class_gap.csv`).
- **Under-rated by the model:** Chemo / DNA replication (Gemcitabine, Pyridostatin, Epirubicin, Camptothecin; n=4)
  gap -0.43. These are among the most potent drugs in GDSC here, and the model gives them low S1. PI3K/AKT/mTOR (n=4)
  -0.17.
- **Over-rated by the model:** Genome integrity / DDR / PARP (n=5) +0.19, Epigenetic (n=5) +0.13, Other mechanisms
  (n=4) +0.14, Cell cycle & mitosis (n=5) +0.08.
- Pattern I can check in our own data: S1 is mostly its proliferation part. Across drugs the mean CD (death/stress)
  component is 0.016 and the mean P (proliferation-down) component is 0.097. So S1 mostly says "fewer
  division genes". Drugs that stop division without killing within 72 h can score high, and drugs whose predicted
  signature does not hit these gene sets score low (prereg threat 7).

## Step 5 draft: disagreement flags (rule frozen in prereg section 5)
Rule: within each line, rank drugs by S1 (pm) and by GDSC sensitivity -AUC (pg), both as 0-1 percentiles.
*Model-over* = pm >= 0.80 and pg <= 0.20; *model-under* = pm <= 0.20 and pg >= 0.80; must be repeat-stable (S1 SD <=
panel median 0.052). F2 = same flag in >= 8/13 lines.
- Counts: 35 over / 24 under before the stability filter, 11 / 17 after, out of 592 pairs. **Chance alone predicts ~24
  per direction**, so the overall number of mismatches is what you would expect from unrelated scores.
- **F2 (consistent across >= 8 lines): none.** Closest: Epirubicin model-under in 7/13 lines (10/13 before the
  stability filter).
- Recurrent F1 drugs (stable flags; in brackets the count before the stability filter). Each comes with a **HYPOTHESIS**
  (not a finding; only facts from our own files are stated as facts):
  - **Epirubicin, model-under, 7 [10] lines.** S1 is negative on all 13 lines (-0.14 to -0.01), yet GDSC shows
    strong killing (mean AUC 0.74; non-thyroid mean 0.70). Doxorubicin (GDSC1, same anthracycline class) also has
    negative S1 (-0.08), so the model behaves consistently for the class. *Hypothesis:* the model's predicted anthracycline
    response puts death/stress genes in the "down" list (mean CD -0.064), which the score reads as protective. The 5 uM
    prompt is also 5x above GDSC's top dose (1 uM on 12 lines).
  - **Camptothecin, model-under, 2 [4]; Bortezomib, model-under, 2 [2].** GDSC top doses are 0.1 uM and 0.02 uM,
    50-250x below the 5 uM prompt, and both are still potent in GDSC. *Hypothesis:* a dose mismatch, plus a predicted
    response that lands outside the S1 gene sets (S1 ~0.05-0.06, close to DMSO).
  - **Refametinib (MEK1/2), model-under, 2 [2].** *Hypothesis:* MEK inhibition may cut viability in MAPK-driven lines
    through growth arrest. In our data the model gives it mostly P and slightly negative CD. Mutation status of the
    lines was not checked here.
  - **Lenalidomide (CRBN), model-over, 2 [5].** GDSC shows almost no effect in thyroid (mean AUC 0.97) or other lines
    (non-thyroid mean 0.976). *Hypothesis:* the model returns a generic "division down" answer (P 0.19) for a drug that
    is largely inactive in these cell types in this assay.
  - **Palbociclib (CDK4/6), model-over, 2 [2]; highest drug-level S1 (0.45, almost all from P = 0.43).** *Hypothesis:*
    the model's prediction (E2F/G2M genes down) fits what CDK4/6 inhibition does transcriptionally, but arrest without
    death leaves the 72 h AUC high (mean 0.94). This is a mismatch between the score and the assay, not obviously a
    model error.
  - Before the stability filter, also recurrent model-over: **SGC0946** (DOT1L; 5 lines; GDSC top dose 0.5 uM, 10x
    below the prompt; unseen in checked training sources) and **Nutlin-3a (-)** (MDM2; 5 lines; its S1 comes mostly
    from P = 0.17, CD only 0.035). *Hypothesis for Nutlin-3a:* the viability effect depends on the lines' TP53 status,
    which this analysis did not use.
- F3 (line-specific, within-drug rank difference >= 9 of 13): 64 cases (`step5_F3_line_specific.csv`). Secondary 1
  shows no within-drug signal, so these are best treated as noise until replicated.
- Per-line top-10 lists per direction: `step5_F1_top10_per_line_direction.csv`. Full table: `step4_long_line_x_drug.csv`.

## Limits
- One model, one dose (5 uM), 3 repeats, 46 GDSC2 drugs (tier A only), 13 lines. Low power within a drug (13 lines).
- 58% of line x drug AUCs are > 0.9 (little effect in GDSC), so many GDSC ranks among "inactive" drugs are close to
  noise. That limits any score, but B1 still reaches rho 0.78, so a real signal would have had room to show up.
- S1 is our own summary of the gene list. A different summary might do better, but changing it now would be
  significance hunting; it would need a new preregistration.
- Input shift (bulk DepMap RNA-seq fed to a model trained on single-cell pseudobulk), 24 h transcription vs 72 h
  viability, and dose-window mismatch (16/46 GDSC2 drugs have top dose < 5 uM on some or all lines) are all declared threats.
- bf16 A100 run instead of the prereg's fp16/4-bit; it agreed with the pilot on the 12 overlapping conditions.

## Files
`step4_results_tests.csv` (one row per test), `step4_results_per_line.csv`, `step4_summary.json`, `secondary1_per_drug_rho.csv`,
`EXPLORATORY_drug_class_gap.csv`, `gdsc1_drugs_descriptive.csv`, `step5_*.csv`, `step4_long_line_x_drug.csv`, plots
`scatter_S1_vs_AUC_per_line.png`, `bar_rho_per_line_CI.png`, `EXPLORATORY_drug_level_meanS1_vs_meanAUC.png`.
Input hashes are in `step4_summary.json` (raw CSV sha256 ad5dfd11…fc803).
