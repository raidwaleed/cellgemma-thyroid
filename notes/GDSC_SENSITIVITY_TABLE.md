# GDSC 8.5 measured sensitivity table for the 13 thyroid lines × 158 panel drugs

**Written:** Wednesday 2 December 2026, 04:25 (Asia/Makassar, UTC+8).
**Scope:** extract and tabulate fitted GDSC values only. No comparison to CellGemma (no model output exists). `notes/PREREGISTRATION.md` was not edited.

## Sources (already on disk; release 8.5, 27 Oct 2023)
- `data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv` (242,036 curves, 969 models, 295 drugs)
- `data/gdsc/GDSC1_fitted_dose_response_27Oct23.csv` (333,161 curves, 970 models, 402 drugs)
- `data/gdsc/Cell_Lines_Details.xlsx` (annotation only)
- `drug_panel.csv` (assigned dataset per drug: 142 GDSC2, 16 GDSC1)
- `data/processed/depmap_26q3_thyroid_gdsc_overlap.csv` (the 13 lines)

Official column definitions: [GDSC fitted data description](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Fitted_Data_Description.pdf) (local copy `notes/GDSC_Fitted_Data_Description.pdf`) and the [Sanger DepMap drug-sensitivity page](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/). AUC is “the fraction of the total area between the highest and lowest screening concentration.” LN_IC50 is the natural log of the fitted IC50 (µM = exp(LN_IC50)); a companion `IC50_uM` column is provided. Lower AUC / lower LN_IC50 = more sensitive.

## Matching and dataset rule (as frozen in the prereg)
- Cell lines are matched **only** on `SANGER_MODEL_ID`. The 13 lines are 8305C, 8505C, ASH-3, B-CPAP, BHT-101, CAL-62, FTC-133, HTC-C3, IHH-4, ML-1, RO82-W-1, TT, TT2609-C02.
- Each panel drug uses **only its assigned dataset** from `drug_panel.csv` (`gdsc_dataset`). GDSC1 and GDSC2 are different assays (resazurin/Syto60 vs CellTiter-Glo; processed independently) and are never pooled.
- `Cell_Lines_Details.xlsx` has no Sanger ID. It is joined **by COSMIC**, using the Passports / GDSC-details COSMIC in the overlap file, **not** by name. This avoids the known T-T (esophageal) vs TT (medullary thyroid, COSMIC 930299) collision. DepMap 26Q3 leaves TT’s COSMIC blank; 930299 is used. B-CPAP is listed as `BCPAP` in the details sheet (same COSMIC 924104). All 13 annotate as tissue `thyroid`, TCGA `THCA`. Every matched curve has `CANCER_TYPE = Thyroid Gland Carcinoma`.

## Duplicate-curve rule
Checked `(SANGER_MODEL_ID, DRUG_ID)` uniqueness inside each 8.5 file: **0 duplicate pairs** in GDSC1 (333,161 unique) and **0** in GDSC2 (242,036 unique), including the thyroid × panel subset.

Reserved rule (coded in `scripts/step3_build_gdsc_sensitivity_table.py`, not triggered): if a pair had ever had more than one row, keep the lowest RMSE, then the lowest `NLME_CURVE_ID`.

## Z-score
The tidy column `z_score` is the official `Z_SCORE` from the assigned dataset file: the z-score of that curve’s LN_IC50 against the mean and standard deviation of LN_IC50 for the **same drug over all models treated in that dataset** (Sanger docs). It is **not** a thyroid-only z-score, and GDSC1/GDSC2 are not pooled.

I recomputed `(LN_IC50 − mean) / sample SD (ddof=1)` within each `DRUG_ID` in each file. Maximum absolute difference vs the official column: 1.41×10⁻⁶ (GDSC1, 402 drugs) and 1.18×10⁻⁶ (GDSC2, 295 drugs). The 8.5 PDF typesets the denominator as σ²; that formula does not match the column, and the sample-SD form does. The number of models in the denominator is in `n_models_for_zscore` (per drug, assigned dataset).

## Coverage (13 × 158 = 2,054 cells)

| Assigned dataset | Cells | Filled | Missing |
|---|---:|---:|---:|
| GDSC2 (142 drugs) | 1,846 | 1,804 (97.7%) | 42 |
| GDSC1 (16 drugs) | 208 | 208 (100%) | 0 |
| **Panel total** | **2,054** | **2,012 (98.0%)** | **42** |

All 42 gaps are GDSC2, and they are exactly the drugs that were allowed into the panel with 11/13 or 12/13 curves (6 drugs missing 2 lines + 30 missing 1 line = 42). No unexpected holes.

**Gaps by line**
- **TT** (27 drugs): LY2109761, Niraparib, PRIMA-1MET, LMP744, Picolinici-acid, WZ4003, OTX015, LCL161, Ibrutinib, Mirin, Entospletinib, Topotecan, OF-1, KRAS (G12C) Inhibitor-12, Ruxolitinib, Entinostat, AZD1208, XAV939, Mitoxantrone, AZD1332, Dinaciclib, Leflunomide, Uprosertib, PCI-34051, I-BET-762, AZD2014, CZC24832
- **ML-1** (12): HKMTI-1-005, LMP744, A-366, Topotecan, MIM1, AZD1208, AZD8055, Mitoxantrone, UNC0638, AZD1332, CPI-637, AZD2014
- **FTC-133** (3): LJI308, VX-11e, AT13148
- The other 10 lines: no gaps

Drugs missing on two lines (always TT and ML-1): AZD1208, AZD1332, AZD2014, LMP744, Mitoxantrone, Topotecan. Full gap list: `data/processed/gdsc85_thyroid13_panel158_coverage_gaps.csv`.

**Cross-dataset curves not used in the primary table** (kept in `data/processed/gdsc85_thyroid13_panel_unassigned_cross_dataset_curves.csv`, 639 rows): 50 of the 142 GDSC2-assigned drugs also have a GDSC1 curve on these lines (633 rows); two GDSC1-assigned drugs have sparse GDSC2 curves (TW 37 on 5 lines; SB505124 on ML-1 only). These are archived only. They are not in the tidy file or the wide matrices, and they must not be pooled with the assigned-dataset values.

## Quality flags (RMSE)
Official QC: “Curves with RMSE > 0.3 are excluded prior to release” (GDSC fitted-data description; Vis et al. 2016, *Pharmacogenomics* 17:691–700, empirical basis for the 0.3 cutoff). Every released curve already satisfies this. In this table, all 2,012 filled cells have `official_rmse_qc_pass = 1`; maximum RMSE is 0.293677.

Soft flag, **not an official cutoff**: `flag_rmse_ge_0.2 = 1` marks the upper tail of released curves (RMSE ≥ 0.2). **25 curves** (20 GDSC2, 5 GDSC1), listed in `data/processed/gdsc85_thyroid13_panel158_high_rmse_ge0.2.csv`. Highest: TT × HG6-64-1 (GDSC1, 0.294). RMSE quartiles among filled cells: 0.051 / 0.076 / 0.103 (Q1 / median / Q3); 90th percentile 0.132; 95th 0.156.

## Prompt dose (5 µM) vs GDSC screening range
`max_conc_uM` / `min_conc_uM` are the per-curve values from the assigned dataset (they are **not always constant** across the 13 lines: 22 GDSC2 drugs have more than one MAX_CONC). `prompt_5uM_within_gdsc_range` is 1 when `min_conc_uM ≤ 5 ≤ max_conc_uM`.

Among 2,012 filled cells: **1,584 (78.7%)** have 5 µM inside the GDSC range; **428** do not, all because MAX_CONC < 5 µM (no curve has MIN_CONC > 5).

Per drug (`data/processed/gdsc85_panel_maxconc_vs_5uM.csv`):
- **119 / 158** drugs: 5 µM is inside the range on every line that has a curve.
- **28 / 158** drugs: every curve has MAX_CONC < 5 µM, so the 5 µM prompt is above the GDSC window on all available lines. GDSC2: Docetaxel (0.0125), Paclitaxel (0.01 or 0.1), Bortezomib (0.02), Camptothecin (0.1), Dactolisib (0.25), SGC0946 (0.5), Dinaciclib (1), Fulvestrant (1), Methotrexate (1), Savolitinib (1), Tanespimycin (1), Trametinib (1), Venetoclax (1), AZD3759 (1), AZD8055 (2; 12 lines), Bosutinib (2), Dasatinib (2), Lestaurtinib (2), Ribociclib (2), Staurosporine (2), PD0325901 (2.5), LMP744 (3; 11 lines), Mitoxantrone (3; 11), Topotecan (3; 11), AGK2 (4), MG-132 (4). GDSC1: Doxorubicin (1.024), Ponatinib (0.512).
- **11 / 158** drugs: mixed — some lines MAX_CONC < 5, others ≥ 5 (all GDSC2): Navitoclax (2, 5, 10; 1 line <5), Gemcitabine (1, 10), Palbociclib (4, 10), Pictilisib (4, 10), AZD7762 (2, 10), Epirubicin (1, 10; 12 lines <5), AZD4547 (1, 10; 12), SN-38 (0.01, 10; 12), Erlotinib (2, 10; 12), OSI-027 (4, 10; 7), Nilotinib (2, 10; 12).

This is a dose-window mismatch for later Step 4 robustness (the prereg already names “drugs with GDSC max conc ≥ 5 µM only” as a sensitivity cut). It is recorded here, not analysed against any model score.

## Output files
| File | What it is |
|---|---|
| `data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv` | 2,054 rows (one per line × panel drug). Response columns are empty when `has_curve=0`. |
| `data/processed/gdsc85_thyroid13_panel158_AUC_wide.csv` | 13 rows × 158 drug columns (panel `run_order`); line IDs on the left; 42 empty cells. |
| `data/processed/gdsc85_thyroid13_panel158_LN_IC50_wide.csv` | Same shape; values are LN_IC50. |
| `data/processed/gdsc85_thyroid13_panel158_coverage_gaps.csv` | The 42 missing assigned-dataset curves. |
| `data/processed/gdsc85_thyroid13_panel158_high_rmse_ge0.2.csv` | 25 soft-flagged curves. |
| `data/processed/gdsc85_panel_maxconc_vs_5uM.csv` | One row per panel drug: MAX_CONC values and 5 µM-in-range counts. |
| `data/processed/gdsc85_thyroid13_panel_unassigned_cross_dataset_curves.csv` | 639 unused cross-dataset curves (see above). |
| `scripts/step3_build_gdsc_sensitivity_table.py` | Rebuild script. |

Tidy columns: `cell_line_name`, `sanger_model_id`, `depmap_model_id`, `cosmic_id`, Cell_Lines_Details fields, `gdsc_cancer_type`, `gdsc_drug_id`, `drug_name`, `dataset`, `run_order`, `run_tier`, `pathway_group`, `has_curve`, `nlme_curve_id`, `min_conc_uM`, `max_conc_uM`, `LN_IC50`, `IC50_uM`, `AUC`, `RMSE`, `z_score`, `n_models_for_zscore`, `prompt_dose_uM`, `prompt_5uM_within_gdsc_range`, `flag_rmse_ge_0.2`, `official_rmse_qc_pass`.

Wide matrices were checked against the tidy file: zero numeric disagreement; missing cells in the same 42 positions. Line order follows the overlap file; drug column order follows `run_order`.

## SHA-256 (2 Dec 2026)
```
629b6827d8f2febc2de65e06ccb712da507ebf1a704480b1e3b658e63d06032e  data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv
dc2f8517eb9283017f944166bb4d1bf7ffa39e0cec6284f0fd6d17bfe9ef89ea  data/processed/gdsc85_thyroid13_panel158_AUC_wide.csv
6c5aae7e24cf9763a57f4f42fd50768f3740e113cb09c154765683541e206974  data/processed/gdsc85_thyroid13_panel158_LN_IC50_wide.csv
fe588677d6cf38c6bbac134479951474074defba9eab148d5dfe164d2bdfa266  data/processed/gdsc85_thyroid13_panel158_coverage_gaps.csv
15c02cf5f09b450cfe32509c55b302fe903b1629d5dc2c1a53561864646e205e  data/processed/gdsc85_thyroid13_panel158_high_rmse_ge0.2.csv
ff1514a6202f1c028b3a3a2998de45f5a33969d940068ec6892ce646a6010258  data/processed/gdsc85_panel_maxconc_vs_5uM.csv
0e413c987f76902c10c57267ef37315aecb9e739eacb26a352176705c17c46a0  data/processed/gdsc85_thyroid13_panel_unassigned_cross_dataset_curves.csv
```
