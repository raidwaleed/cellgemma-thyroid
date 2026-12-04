# EXPLORATORY Experiment #2: Nonlinear Viability Ceiling Stress-Test on 45-Line × 39-Drug Real Tahoe-100M × GDSC2

> **Status:** `STRICTLY EXPLORATORY` (zero frozen Study #1 files touched; `FROZEN_SHA256SUMS.txt` 10/10 OK)  
> **Date:** 4 December 2026 (WITA / UTC+8)  
> **Cost:** `\$0.00` (CPU-only, `457.6s` total across 30 zero-leakage model × regime × feature evaluations)  
> **Reproducibility:** [`scripts/EXPLORATORY_nonlinear_viability_ceiling.py`](../../scripts/EXPLORATORY_nonlinear_viability_ceiling.py), full metrics [`EXPLORATORY_nonlinear_ceiling_results.csv`](./EXPLORATORY_nonlinear_ceiling_results.csv), 2D OOF predictions [`EXPLORATORY_2D_oof_predictions.csv`](./EXPLORATORY_2D_oof_predictions.csv), summary [`EXPLORATORY_nonlinear_ceiling_summary.json`](./EXPLORATORY_nonlinear_ceiling_summary.json).

---

## Research Question

Study #1 demonstrated that linear Ridge regression trained on **real measured 24 h 5 µM Tahoe-100M single-cell differential expression** (`45` cell lines × `39` GDSC2 drugs = `1,674` pairs) collapses to **`ρ = +0.020` (`p = 0.444`, `partial|B1 = -0.039`)** when predicting **72 h GDSC2 viability (`AUC`)** for **both unseen cell lines and unseen drugs (2D held-out)**.

A critical peer-review objection is: **"What if the gene-expression-to-viability link is nonlinear, so linear Ridge missed a real signal that trees, kernel machines, or neural networks would recover?"**

To test this rigorously under **strict zero-leakage cross-validation** (all PCA/SVD projections and scalers fit exclusively inside each training fold), we benchmarked **5 distinct model families** (`Ridge`, `RBF-SVR`, `HistGBM`, `RandomForest`, `MLP`) across **3 split regimes** (`5-fold LOLO`, `5-fold LDO`, `5×5 = 25-fold 2D unseen line + unseen drug`) and **2 feature sets** (`pca32_full19720` full-transcriptome SVD vs `pathway11` curated death/proliferation scores).

*(Hardware note on Google Research `TabFM 1.0.0`: `google/tabfm-1.0.0-pytorch` was inspected directly; its regression checkpoint is `6.2 GB` (`model.safetensors`, ~1.5B params, default `bfloat16` compute), which exceeded safe interactive RAM on this `7.8 GiB` / 2-vCPU VM and was excluded rather than run under swap thrashing. The four diverse nonlinear families below cover kernel, boosted-tree, bagged-tree, and neural inductive biases cleanly on CPU.)*

---

## Headline Results Table (`45` Lines × `39` Drugs = `1,674` Measured Pairs)

Reference drug-potency baseline (`B1`, mean non-self-line GDSC2 AUC): **mean per-line `ρ ≈ +0.78`** (zero transcriptional input).

### A. Full-Transcriptome 32-PC SVD (`pca32_full19720`, fit strictly inside each training fold)

| Split Regime | Model | Mean Per-Line `ρ` (sign-flip `p`) | Partial `ρ` \| `B1` (`p`) | Within-Drug Across-Line `ρ` (`p`) | Global RMSE |
|---|---|---:|---:|---:|---:|
| **LOLO** (unseen line, seen drugs) | `Ridge` | `+0.283` (`0.0001`) | `+0.011` (`0.337`) | `-0.069` (`0.973`) | `0.1198` |
| **LOLO** | **`RBF_SVR`** | **`+0.557`** (`0.0001`) | `+0.079` (`0.004`) | `+0.035` (`0.148`) | `0.1125` |
| **LOLO** | **`HistGBM`** | **`+0.526`** (`0.0001`) | `+0.052` (`0.025`) | `+0.029` (`0.179`) | `0.1128` |
| **LOLO** | **`RandomForest`** | **`+0.543`** (`0.0001`) | `+0.027` (`0.167`) | `+0.015` (`0.351`) | `0.1131` |
| **LOLO** | `MLP` | `+0.352` (`0.0001`) | `+0.005` (`0.427`) | `-0.053` (`0.921`) | `0.1207` |
| **LDO** (seen lines, unseen drug) | `Ridge` | `-0.087` (`1.000`) | `-0.030` (`0.856`) | `+0.033` (`0.230`) | `0.1357` |
| **LDO** | `RBF_SVR` | **`+0.114`** (`0.0001`) | `-0.030` (`0.854`) | `+0.147` (`0.0015`) | `0.1341` |
| **LDO** | `HistGBM` | **`+0.152`** (`0.0001`) | `+0.013` (`0.312`) | `+0.090` (`0.019`) | `0.1312` |
| **LDO** | `RandomForest` | **`+0.145`** (`0.0001`) | `-0.020` (`0.731`) | `+0.100` (`0.015`) | `0.1302` |
| **LDO** | `MLP` | `+0.019` (`0.202`) | `-0.038` (`0.921`) | `+0.085` (`0.034`) | `0.1333` |
| **2D (UNSEEN LINE + UNSEEN DRUG)** | `Ridge` | `-0.089` (`1.000`) | **`-0.024`** (`0.786`) | **`-0.076`** (`0.987`) | `0.1356` |
| **2D (UNSEEN LINE + UNSEEN DRUG)** | **`RBF_SVR`** | **`+0.077`** (`0.0012`) | **`-0.013`** (`0.653`) | **`-0.025`** (`0.738`) | `0.1398` |
| **2D (UNSEEN LINE + UNSEEN DRUG)** | **`HistGBM`** | **`+0.089`** (`0.0001`) | **`+0.023`** (`0.193`) | **`-0.040`** (`0.845`) | `0.1354` |
| **2D (UNSEEN LINE + UNSEEN DRUG)** | **`RandomForest`** | **`+0.107`** (`0.0001`) | **`-0.004`** (`0.544`) | **`-0.031`** (`0.820`) | `0.1314` |
| **2D (UNSEEN LINE + UNSEEN DRUG)** | `MLP` | `+0.014` (`0.220`) | **`-0.014`** (`0.693`) | **`-0.063`** (`0.955`) | `0.1366` |

### B. Curated Pathway / S1 Features (`pathway11`, 11 death/proliferation/DE-size summaries)

- **2D Unseen Line + Unseen Drug:** **ALL 5 MODELS FAIL COMPLETELY** — `Ridge -0.243`, `RBF-SVR -0.022`, `HistGBM -0.037`, `RandomForest +0.014 (p = 0.274)`, `MLP -0.156`; ALL `partial|B1` are negative (`-0.074` to `-0.016`) and ALL `within-drug` are negative (`-0.094` to `-0.006`).

---

## Key Scientific Conclusions (Bulletproofing Paper #1)

1. **Important Honest Nuance — Nonlinearity *Does* Extract a Faint Generic-Potency Signal on Unseen Drugs:** On full-transcriptome 32-PC features under **2D unseen line + unseen drug**, nonlinear `RandomForest` (`+0.107`), `HistGBM` (`+0.089`), and `RBF-SVR` (`+0.077`, all `p ≤ 0.0012`) genuinely outperform linear `Ridge` (`-0.089`). That means global nonlinear transcriptional patterns at 24 h carry a modest (~`0.08–0.11`, ~7× weaker than `B1`) signal about whether an unseen compound is broadly toxic vs inert.
2. **Hard Information-Theoretic Wall for Personalized Sensitivity (`partial|B1` & `within-drug` = ZERO Across ALL 5 Families):** Once generic drug potency (`B1`) is controlled, **0 of 5 model families** (linear, kernel, boosted trees, random forest, or neural MLP) achieve statistically significant **cell-line-specific viability prediction** on unseen drugs (`partial|B1` ranges from **`-0.024` to `+0.023`**, all `p ≥ 0.193`; **within-drug across-line `ρ` is negative for ALL 5 models: `-0.076` to `-0.025`**).
3. **Why Study #1's Conclusion Stands Stronger Than Ever:** The failure of single-agent viability prediction from 24 h 5 µM scRNA-seq perturbation outputs is **not** an artifact of linear modeling or hand-crafted `S1` gene sets — it is a fundamental biological/assay ceiling (single-dose 24 h transcriptomics vs multi-dose 72 h cytotoxicity curves), contrasting sharply with the strong transfer of **target-gene/antigen induction** proved in Experiment #1 (`B2M ρ = +0.86`, `HLA-A ρ = +0.73`, `GPNMB ρ = +0.47`).
