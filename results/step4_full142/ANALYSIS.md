# Step 4 on the full preregistered GDSC2 set: 142 drugs x 13 thyroid lines
Written 3 Dec 2026, ~02:45 WITA (UTC+8). All numbers come from `step4_summary.json` / `step4_results_tests.csv` in this folder.
Script: `scripts/step4_compare_gdsc.py` (same code as tier-A step 4; run with `STEP4_MAX_RUN_ORDER=158` and the combined inputs, see
"Reproduce" below). Previous tier-A-only analysis: `results/step4_comparison/ANALYSIS.md` (unchanged).

## Why this exists, and what is not confirmatory about it
- The preregistration (section 2, section 4) names **all 142 GDSC2 panel drugs** for the primary test. Only tier A (46 GDSC2
  drugs) had been run when step 4 was first done; that was deviation 1 in `notes/STEP4_DEVIATIONS.md`.
- On 3 Dec 2026 Raidh approved running the remaining 96 GDSC2 drugs (cap $8). **This decision was made after the tier-A
  result (null) was known.** Nothing else changed: same frozen model inputs, prompt, decoding settings (5 uM, T 0.7,
  1,024 tokens, seed 20261202, R=3), frozen scorer, gene sets, GDSC2 8.5 file (sha256 73d96883…b4, identical to step 4),
  tests and success rule. The 12 remaining GDSC1-only drugs were not run (they are descriptive-only in the prereg).
- So this is the preregistered analysis on the preregistered drug set, completed late. It is reported alongside, not
  instead of, the tier-A analysis.

## Run (details in `results/rest_gdsc2_runpod/run_state.json`)
2x A100-SXM4-80GB (Runpod secure cloud, $2.19/h each), native bf16, same image and library versions as tier A.
3,744 / 3,744 generations present (1,248 conditions x 3), 0 missing; every batch passed the finite-logits check.
Cost **$4.37** (measured from account balance, $12.47 -> $8.10). Output quality matches tier A: 96.4% of generations
scorable (tier A 95.1%), 94.3% hit the 1,024-token cap (tier A 94.6%).

## Headline: still no association (H1 not supported)
| Test | Tier A (46 drugs) | **Full set (142 drugs)** |
|---|---|---|
| **Primary:** T = mean per-line Spearman(S1, AUC) | +0.032, p = 0.645, 7/13 lines < 0 | **-0.013, p = 0.399, 8/13 lines < 0** |
| Permutation null SD of T | 0.085 | 0.047 |
| Prereg success rule (T < 0, p < 0.05, >= 9/13 lines) | not met | **not met** (sign right, p and line count not) |
| Baseline B1 (drug's non-thyroid mean AUC) vs AUC, mean rho | +0.78 | **+0.79** |
| Partial Spearman S1 vs AUC given B1 | -0.016 | **+0.018** |
| Secondary 1 (within drug, line-centred), median rho_d | +0.003, p 0.52 | **+0.014, p 0.66** (142 drugs; Holm 1.0) |
| Secondary 2, S1_alt (Whitfield proliferation) | +0.047, p 0.70 | **+0.008, p 0.57** (Holm 1.0) |
| Secondary 2, S_len (list length) | +0.122, p 0.96 | **+0.137, p 0.9998** (wrong sign; Holm 1.0) |

1,798 of 1,846 line x drug pairs had both a scorable S1 and a GDSC2 curve (dropped pairwise per line; ML-1 128 and TT 115
drugs had the most missing GDSC curves).

**Plainly:** with three times as many drugs, the estimate moved from +0.03 to -0.01, i.e. it stayed at zero. The test
is now tighter (null SD 0.047), so roughly a T of about -0.08 or lower would have reached p < 0.05; the observed -0.013
is far from that. Knowing how potent a drug is in other cancers (B1, rho 0.79) predicts thyroid response; CellGemma's
S1 adds nothing to it.

## Per line (Spearman S1 vs AUC, 95% bootstrap CI; descriptive)
8305C +0.18 (0.02, 0.32) · 8505C -0.12 · ASH-3 -0.02 · B-CPAP -0.10 · BHT-101 -0.08 · CAL-62 -0.01 · FTC-133 +0.06 ·
HTC-C3 +0.02 · IHH-4 -0.17 (-0.33, -0.01) · ML-1 +0.16 · RO82-W-1 +0.07 · TT -0.10 · TT2609-C02 -0.06.
Two CIs exclude zero, one in each direction (8305C the wrong way, IHH-4 the expected way). With 13 lines and no
correction this is what scattered noise looks like; neither is treated as a finding.

## Robustness (descriptive, no tests)
LN_IC50 instead of AUC -0.022 · only drugs with GDSC top dose >= 5 uM on all lines (105 drugs) -0.054 · R=1 -0.019 ·
EXPLORATORY drop 320 early-EOS generations -0.010 · EXPLORATORY Pearson -0.025 · seen_tier: single-cell-seen (50) +0.038,
L1000-only (52) -0.057, unseen (39) +0.007 · EXPLORATORY drug level (mean S1 vs mean AUC, n=142) +0.010.
None of these changes the conclusion. The "dose inside GDSC window" subset is the most negative (-0.054) in both the
tier-A and full analyses, which fits the dose-mismatch threat but is small and untested.

## Step 5 flags (prereg section 5; hypotheses, not findings)
- F1 before the stability filter: 64 model-over, 75 model-under out of 1,798 pairs. **Chance alone predicts ~72 per
  direction** (0.04 x 1,798), so the number of mismatches is what unrelated scores would give. After the stability
  filter: 23 over, 49 under.
- **F2 (same direction in >= 8/13 lines): Epirubicin, model-under, 8 lines.** This is the only drug that meets the
  preregistered F2 rule (it was 7/13 in tier A). Same hypotheses as in the tier-A analysis: the model's predicted
  anthracycline response puts death/stress genes in the "down" list, and the 5 uM prompt is far above GDSC's top dose.
  It is one drug out of 142 flagged under a rule with no multiplicity control, so it is a lead, not a result.
- Next most recurrent: Staurosporine model-under 6 lines; A-366 model-over 4; AZD7762 model-under 4; Dinaciclib and
  SCH772984 model-under 3 each (`step5_F2_drug_counts.csv`).
- EXPLORATORY class pattern (`EXPLORATORY_drug_class_gap.csv`) repeats tier A: chemo / DNA replication (13 drugs) is
  rated much less lethal by the model than GDSC shows (gap -0.23), MAPK (-0.13) and PI3K/AKT/mTOR (-0.10) also under;
  "other mechanisms" (+0.18), other kinases (+0.14) and epigenetic (+0.10) over. Consistent with S1 being mostly the
  proliferation component and with growth arrest vs killing (see `notes/LITERATURE.md`, Niepel 2017, Hafner 2016).

## Caveats specific to this extension
- Run decided after seeing the tier-A null (see above). Because the drug set, scorer and tests were fixed in advance,
  this cannot have been tuned toward any result, but it should be stated in any write-up.
- Re-running the tier-A step 4 in this environment gives T = +0.03220 vs the committed +0.03227 (p 0.644 vs 0.645): tiny
  differences in floating-point ties between library versions. Conclusions are unaffected.
- JSON key `n_gdsc2_drugs_tierA` in `step4_summary.json` holds 142 here (name kept from the original script).
- All threats in prereg section 6 still apply (bulk vs single-cell input, 24 h transcription vs 72 h viability, fixed
  5 uM, truncation, low per-drug power, no wet-lab validation).

## Reproduce
```bash
python runpod/merge_rest.py      # needs results/rest_gdsc2_runpod/pulled/shards/*.csv; writes the combined raw CSV
python scripts/score_cellgemma_outputs.py results/full142_combined/cellgemma_raw_outputs.csv results/full142_combined/scores
R=$PWD; C=$R/results/full142_combined
STEP4_RAW=$C/cellgemma_raw_outputs.csv STEP4_COND=$C/scores_per_condition.csv STEP4_GEN=$C/scores_per_generation.csv \
  STEP4_OUT=$R/results/step4_full142 STEP4_MAX_RUN_ORDER=158 python scripts/step4_compare_gdsc.py
STEP4_OUT=$R/results/step4_full142 python scripts/step4_summary_table.py
```
Needs `data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv` (not in git; converted from the public .xlsx, sha256 73d96883…b4).
The combined raw CSV is not committed (rebuildable; sha256 12b992d7e8478cf2d90c537893310c84d6f707d84e4101fed5d086f20c95916c).
