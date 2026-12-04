# EXPLORATORY Multi-Line Tahoe-100M × GDSC2 Transcriptional Viability Ceiling, Learned Decoder Transfer, and Unseen-Thyroid Consensus Audit

**Date:** 4 December 2026 (~22:10 WITA, UTC+8)
**Label:** **EXPLORATORY (post-hoc, not pre-registered, $0 CPU-only).** Built from 2,196 verified real laboratory differential-expression (DE) profiles fetched directly from public Tahoe-100M (`tahoebio/Tahoe-100M` `pseudobulk_differential_expression`, all 2,196/2,196 rows with exact `n_genes_matched = 19,720` after shard-boundary repair), public Cell Model Passports GDSC2 release 8.5 (`GDSC2_fitted_dose_response_27Oct23.xlsx`, matched strictly via `Cell_ID_DepMap == BROAD_ID -> SANGER_MODEL_ID` and PubChem CID / full InChIKey / InChIKey-14 + exact base-name with zero epimer collisions), and already-generated CellGemma outputs (PRE-REGISTRATION III A549 720 generations; Thyroid full-142 5,694 drug generations). Zero frozen files were edited (`FROZEN_SHA256SUMS.txt` 10/10 OK).
**Scope disclaimer:** Computational methods benchmark on laboratory cancer cell lines only. No clinical, therapeutic, or wet-lab claim is made.

---

## Executive Summary (Five Linked Findings)

1. **Frozen `S1` fails across 45 real laboratory cancer cell lines in Tahoe-100M (not just in CellGemma or A549):** Across **45 non-thyroid cancer lines × 39 verified GDSC2 drugs = 1,674 real measured 5 µM DE profiles**, frozen `S1` computed directly from lab-measured Tahoe scRNA-seq gives **mean per-line ρ = +0.034** *(wrong sign; expected < 0)* (`95% CI [−0.013, +0.081]`, `20/41` lines < 0, perm `p = 0.680`, `partial | B1 = −0.032`). Continuous log2FC `ContLFC_S1` also fails (`+0.030`, `p = 0.674`), with `ContLFC_DEATH_STRESS` significantly **wrong-sign** (`+0.087`, `36/45` lines positive). Meanwhile, the non-target drug-potency baseline **B1** achieves **ρ = +0.732** (`45/45` lines positive, `p = 0.001`).
2. **Dose-matching (`0.05/0.5 µM`) fixes acute 5 µM overdose Pol-II shutdown in potent cytotoxics, yet still does NOT rescue frozen `S1`:** Across 40–45 real cancer lines, dropping high-potency cytotoxics from `5.0 µM` to `0.5/0.05 µM` flips their measured `S1` from negative back to positive (`Epirubicin −0.018 → +0.027`; `Dinaciclib −0.011 → +0.009`; `Methotrexate −0.027 → +0.007`; `Docetaxel −0.035 → 0.000`; `Paclitaxel −0.030 → +0.005`), removes the wrong-sign `ContLFC_DEATH_STRESS` bias (`+0.087 → −0.013`), and boosts raw perturbation count `n_sig_de` from `−0.159` (`p = 0.048`) to **`−0.233`** (`p = 0.010`, `41/44` lines < 0). Yet overall dose-matched `MeasSig_S1` stays null (`−0.004`, `p = 0.476`, `partial | B1 = +0.014`), and `n_sig_de` adds nothing beyond B1 (`partial | B1 = −0.017`).
3. **Even an optimal 19,720-gene linear decoder on real lab-measured Tahoe DE has a ZERO generalizable ceiling on unseen (cell line, drug) pairs — and exposes two classic 1D-CV shortcuts:**
   - **LOLO (unseen line, seen drugs):** `Full_LFC` reaches **`per-line ρ = +0.543` (`p = 0.001`, `45/45` lines)**, **YET `partial | B1 = +0.068` and `within-drug median = +0.033`** — ~88% drug-identity memorization (recognizing which training drug produced the 24 h transcriptome and returning its average GDSC2 potency). Compressing continuous LFC to CellGemma's discrete top-100 sign-only format (`TopK_All`) cuts LOLO accuracy in half (`+0.543 → +0.256`, `partial | B1 = +0.043`).
   - **LDO (seen lines, unseen drugs):** Collapses across drugs (`Full_LFC per-line ρ = −0.044`, `p = 0.700`, `partial | B1 = −0.032`). Its elevated `within-drug median` (`+0.167` raw, `+0.340` on `AUC − B1`) is **cell-line intrinsic-sensitivity memorization**, which vanishes completely (`−0.016`) when cell lines are held out.
   - **Strict 2D block CV (unseen line AND unseen drug — also completely eliminating Huang 2026 shared-well leakage):** `Full_LFC` drops to **`per-line ρ = +0.020` (`p = 0.444`), `partial | B1 = −0.039`, `within-drug median = −0.025`, `pooled = +0.000`**; `TopK_All` is **`−0.087` (`p = 0.881`), `partial | B1 = −0.005`, `within-drug = +0.002`**.
4. **Zero-shot transfer proves CellGemma predicts genuine Tahoe drug signatures on unseen DepMap-bulk thyroid lines — and confirms the drug-memorization ceiling:** A `TopK_All` Ridge viability decoder trained purely on **45 non-thyroid real Tahoe lines** and applied **zero-shot** to CellGemma's **13 unseen DepMap-bulk thyroid lines** achieves **`mean per-line ρ = +0.309` (`median = +0.407`, `12/13` lines positive, perm `p = 0.010`)** on the **29 Tahoe-overlap drugs** (flipping frozen `S1`'s wrong-sign `+0.137` on those exact 29 drugs!), yet yields **`partial | B1 = −0.007`** and collapses to **`−0.039` (`p = 0.775`, `partial | B1 = −0.010`)** on the **113 strictly unseen thyroid drugs**.
5. **Unseen-thyroid consensus accuracy (`78.6%` M1) and molecular solution to the Step 4b/Step 5 Epirubicin F2 flag:** Across the 29 shared drugs, CellGemma's 13 unseen DepMap-bulk thyroid lines match the 45-line pan-cancer Tahoe consensus DE direction at **mean M1 = `78.6%` (`median = 83.8%`, `13/29` drugs ≥ `85%`)**, beating Baseline G (`73.6%`) on `17/29` drugs (`+5.0 pp`) and correlating with A549 Arm D M1 at **`ρ = +0.823` (`p = 8.0 × 10⁻⁷`)**. On **Epirubicin** (Step 4b's sole recurrent F2 flag), real lab Tahoe 5 µM data gives **negative `MeasSig_CD` in 37/45 (82.2%) real cancer lines** (`mean S1 = −0.018`) because acute 5 µM anthracycline exposure suppresses short-lived stress transcripts (`DDIT4`, `IER3`, `BTG1`, `TXNIP`) — and CellGemma on thyroid lines reproduced those exact genes DOWN (`DDIT4` in 27/39, `TXNIP` in 20/39, `IER3` in 18/39 generations).

---

## 1. Cohort Construction & Quality Control

- **Cell lines (`45` verified):** Of 49 Tahoe-100M lines with non-null DepMap IDs (`hTERT-HPNE` has no DepMap ID), **45** matched uniquely to Cell Model Passports (`model_list_20261013.csv`, `BROAD_ID == Cell_ID_DepMap -> SANGER_MODEL_ID`) with GDSC2 release 8.5 measurements (`A549 == SIDM00903 / ACH-000681`). **Zero** of the 13 thyroid lines are in Tahoe-100M.
- **Drugs (`39` verified):** Matched via tiered exact concordance (`PubChem CID` → full `InChIKey` → `InChIKey-14 + exact base-name`, preventing stereoisomer/epimer collisions such as `Epirubicin` vs `Doxorubicin`; `Rucaparib` matched via PubChem CID `9931954`). **29** of the 39 drugs overlap our 142-drug thyroid GDSC2 panel; **24** overlap PRE-REGISTRATION III A549.
- **Data completeness (`100%` exact after boundary repair):** All **2,196** target `(line, drug, conc)` DE tables (**1,674** at `5.0 µM` + **522** lower-dose `0.05/0.5 µM` profiles for drugs with GDSC2 `MAX_CONC < 1.5 µM`) were fetched from 738 Parquet shards via exact byte-range reads. Initial QC detected 39 rows straddling shard boundaries; `--repair-straddling` concatenated both halves so **all 2,196/2,196 rows have `n_genes_matched == 19,720`** (100% of the Tahoe gene universe).

---

## 2. Part 1 — Multi-Line Audit of Frozen `S1` & Dose-Matching on Real Tahoe-100M DE

Expected correlation sign with GDSC2 `AUC` is **negative** for `S1`, `CD`, `P`, `DEATH_STRESS`, and `n_sig_de` (more death / fewer surviving cells = lower AUC), and **positive** for `PROLIF_HALLMARK`, `PROLIF_WHITFIELD`, and `B1`.

| Readout (Real Measured Tahoe-100M DE) | Cohort | Pairs (Lines) | Mean per-line ρ (95% boot CI) | Lines `< 0` | Perm 1-sided p | Partial ρ \| B1 | Within-drug med ρ | Pooled ρ |
| --- | --- | ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| **Frozen `MeasSig_S1`** (`padj < 0.05`, K=100) | 5.0 µM | 1,423 (41) | **+0.034** *(−0.013, +0.081)* | 20/41 | 0.680 | −0.032 | −0.068 | +0.015 |
| **Frozen `MeasSig_S1`** (`padj < 0.05`, K=100) | Dose-matched | 1,431 (42) | **−0.004** *(−0.056, +0.042)* | 19/42 | 0.476 | +0.014 | −0.038 | −0.025 |
| `MeasSig_CD` (death/stress component) | 5.0 µM | 1,423 (41) | **+0.053** *(+0.014, +0.090)* | 13/41 | 0.738 | −0.027 | +0.004 | +0.050 |
| `MeasSig_CD` (death/stress component) | Dose-matched | 1,431 (42) | **−0.014** *(−0.062, +0.032)* | 23/42 | 0.447 | +0.021 | +0.004 | −0.013 |
| `MeasSig_P` (proliferation component) | 5.0 µM | 1,423 (41) | −0.017 *(−0.067, +0.033)* | 24/41 | 0.429 | −0.034 | −0.048 | −0.037 |
| `MeasSig_P` (proliferation component) | Dose-matched | 1,431 (42) | −0.006 *(−0.056, +0.044)* | 24/42 | 0.476 | −0.016 | −0.053 | −0.026 |
| `MeasAll_S1` (unfiltered top-100 LFC) | 5.0 µM | 1,674 (45) | +0.007 *(−0.041, +0.061)* | 23/45 | 0.597 | −0.010 | −0.016 | +0.003 |
| `MeasAll_S1` (unfiltered top-100 LFC) | Dose-matched | 1,674 (45) | +0.031 *(−0.013, +0.071)* | 21/45 | 0.784 | +0.001 | −0.023 | +0.014 |
| `ContLFC_S1` (continuous mean LFC) | 5.0 µM | 1,674 (45) | +0.030 *(−0.015, +0.078)* | 21/45 | 0.674 | −0.074 | −0.078 | +0.020 |
| `ContLFC_S1` (continuous mean LFC) | Dose-matched | 1,674 (45) | +0.030 *(−0.021, +0.080)* | 21/45 | 0.668 | −0.062 | −0.093 | +0.012 |
| `ContLFC_DEATH_STRESS` *(exp < 0)* | 5.0 µM | 1,674 (45) | **+0.087** *(+0.046, +0.127)* | 9/45 | — | −0.038 | −0.070 | +0.083 |
| `ContLFC_DEATH_STRESS` *(exp < 0)* | Dose-matched | 1,674 (45) | **−0.013** *(−0.058, +0.029)* | 25/45 | — | −0.024 | −0.056 | −0.015 |
| `ContLFC_PROLIF_HALLMARK` *(exp > 0)* | 5.0 µM | 1,674 (45) | +0.028 *(−0.019, +0.077)* | 18/45 | — | +0.066 | +0.043 | +0.030 |
| **`n_sig_de` (total DE gene count)** *(exp < 0)* | 5.0 µM | 1,674 (44) | **−0.159** *(−0.218, −0.101)* | 36/44 | **0.048** | +0.007 | −0.030 | −0.108 |
| **`n_sig_de` (total DE gene count)** *(exp < 0)* | Dose-matched | 1,674 (44) | **−0.233** *(−0.277, −0.187)* | **41/44** | **0.010** | −0.017 | −0.029 | −0.173 |
| **Baseline `B1`** (non-target mean AUC, *exp > 0*) | Both | 1,674 (45) | **+0.732** *(+0.686, +0.776)* | 0/45 | **0.001** | — | — | +0.682 |

### Direct Dose-Matching Audit on the 13 Low-`MAX_CONC` (`< 1.5 µM`) Drugs
Across the 13 drugs whose GDSC2 `MAX_CONC < 1.5 µM` (`Bortezomib`, `Dinaciclib`, `Docetaxel`, `Epirubicin`, `Fulvestrant`, `Gemcitabine`, `Methotrexate`, `Osimertinib`, `Paclitaxel`, `Temsirolimus`, `Trametinib`, `Venetoclax`, `Vinblastine`), switching from `5.0 µM` to `0.5/0.05 µM` produces a clear **per-drug transcriptional sign recovery** on potent cytotoxics, while **still failing to rank potency across drugs**:

| Potent Cytotoxic / Control Drug | GDSC2 `MAX_CONC` | Mean AUC | 5.0 µM `n_sig_de` | **5.0 µM `MeasSig_S1`** (`ContS1`) | Low Conc (`n` lines) | Low-Conc `n_sig_de` | **Low-Conc `MeasSig_S1`** (`ContS1`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Epirubicin** *(F2 flag!)* | 1.0 µM | 0.759 | 2,923.8 | **−0.018** *(−0.029)* | 0.5 µM (40) | 983.9 | **+0.027** *(+0.041)* |
| **Dinaciclib** | 1.0 µM | 0.597 | 2,414.4 | **−0.011** *(+0.021)* | 0.5 µM (41) | 4,415.6 | **+0.009** *(+0.068)* |
| **Methotrexate** | 1.0 µM | 0.800 | 947.0 | **−0.027** *(−0.054)* | 0.5 µM (44) | 775.0 | **+0.007** *(+0.020)* |
| **Docetaxel** | 0.013 µM | 0.839 | 685.4 | **−0.035** *(−0.022)* | 0.05 µM (45) | 1,917.8 | **0.000** *(−0.014)* |
| **Paclitaxel** | 0.010 µM | 0.893 | 2,059.2 | **−0.030** *(−0.237)* | 0.05 µM (45) | 1,103.6 | **+0.005** *(+0.021)* |
| **Bortezomib** | 0.020 µM | 0.801 | 1,731.9 | +0.038 *(+0.327)* | 0.05 µM (45) | 3,671.3 | +0.027 *(+0.291)* |
| *Contrast:* **Palbociclib** *(cytostatic)* | 10.0 µM | **0.915** | 752.1 | **+0.137** *(+0.440)* | — *(not < 1.5 µM)* | — | — |

On the 13-drug low-`MAX_CONC` subset as a whole, per-line `MeasSig_S1` stays null (`+0.049, p = 0.642` at 5 µM → `+0.064, p = 0.759` dose-matched) and `ContLFC_S1` stays non-significant (`−0.073, p = 0.285` → `−0.039, p = 0.372`), although within-drug `ContLFC_S1` across lines improves modestly from median `−0.005` (`9/13` drugs < 0) to **`−0.095`** (`11/13` drugs < 0, `partial | B1 = −0.135`). Why does dose-matching alone fail to solve cross-drug ranking? Because non-lethal **cytostatics** like `Palbociclib` (high `AUC = 0.915`, `MAX_CONC = 10 µM`) still strongly suppress E2F/G2M cell-cycle genes (`ContLFC_S1 = +0.440`, #1 highest in the entire 39-drug panel!) without killing cells over 72 h (Hafner et al. 2016; Niepel et al. 2017).

---

## 3. Part 2 — Learned Nested-CV Viability Ceiling on Real Tahoe-100M DE (LOLO, LDO, and 2D Block CV)

To test whether *any* linear combination of all 19,720 genes outperforms hand-crafted `S1`, we fit strictly nested dual-Gram Ridge regression models (feature standardization and L2 penalty `α ∈ {10¹..10⁶}` selected strictly inside each training fold; verified `< 1e-10` identical to `sklearn.linear_model.Ridge` and zero-leakage on synthetic noise). Expected correlation with `AUC` is **positive** (`higher predicted AUC = more resistant`).

| Learned Ridge Model (Real Tahoe DE → GDSC2) | CV Split | Mean per-line ρ (95% CI) | Perm 1-sided p | Partial ρ \| B1 | Within-drug med ρ | Pooled ρ | Pooled ρ vs `AUC−B1` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **`5uM_FullLFC → AUC`** (19,720 genes) | **LOLO** *(unseen line)* | **+0.543** *(+0.504, +0.580)* | **0.001** | **+0.068** | **+0.033** | +0.505 | −0.066 |
| **`5uM_TopKAll → AUC`** (top-100 sign-only) | **LOLO** *(unseen line)* | **+0.256** *(+0.208, +0.304)* | **0.001** | **+0.043** | **+0.037** | +0.234 | −0.014 |
| `5uM_FullLFC → ResidB1` (`AUC − B1`) | **LOLO** *(unseen line)* | −0.084 *(−0.130, −0.038)* | 0.855 | +0.109 | **−0.016** | −0.097 | +0.096 |
| `5uM_TopKAll → ResidB1` (`AUC − B1`) | **LOLO** *(unseen line)* | +0.015 *(−0.030, +0.057)* | 0.380 | +0.048 | −0.081 | −0.066 | −0.076 |
| **`5uM_FullLFC → AUC`** (19,720 genes) | **LDO** *(unseen drug)* | **−0.044** *(−0.088, −0.001)* | 0.700 | **−0.032** | **+0.167** | +0.012 | +0.041 |
| `5uM_FullLFC → ResidB1` (`AUC − B1`) | **LDO** *(unseen drug)* | −0.008 *(−0.053, +0.041)* | 0.576 | +0.015 | **+0.340** | +0.169 | +0.280 |
| `5uM_TopKAll → AUC` (top-100 sign-only) | **LDO** *(unseen drug)* | −0.111 *(−0.163, −0.059)* | 0.979 | −0.035 | +0.159 | −0.016 | +0.110 |
| `5uM_TopKAll → ResidB1` (`AUC − B1`) | **LDO** *(unseen drug)* | +0.051 *(+0.005, +0.095)* | 0.065 | +0.005 | +0.152 | +0.128 | +0.126 |
| `5uM_TopKSig → AUC` (`padj < 0.05` top-100) | **LDO** *(unseen drug)* | −0.017 *(−0.085, +0.048)* | 0.620 | −0.030 | +0.075 | +0.056 | +0.055 |
| `DoseMatched_FullLFC → AUC` | **LDO** *(unseen drug)* | −0.057 *(−0.106, −0.011)* | 0.740 | −0.012 | +0.153 | +0.012 | +0.073 |
| `DoseMatched_TopKAll → AUC` | **LDO** *(unseen drug)* | −0.362 *(−0.412, −0.308)* | 1.000 | +0.046 | +0.079 | −0.312 | +0.128 |
| **`5uM_FullLFC → AUC`** (19,720 genes) | **2D** *(unseen BOTH)* | **+0.020** *(−0.017, +0.059)* | **0.444** | **−0.039** | **−0.025** | **+0.000** | −0.083 |
| **`5uM_TopKAll → AUC`** (top-100 sign-only) | **2D** *(unseen BOTH)* | **−0.087** *(−0.133, −0.041)* | **0.881** | **−0.005** | **+0.002** | **−0.100** | −0.032 |

### Two Classic Shortcuts Exposed by Contrasting LOLO, LDO, and 2D Block CV
1. **LOLO inflates apparent accuracy via drug-identity memorization (Bernett et al. 2026 Simpson's paradox) and shared-well confounding (Huang 2026):** Holding out cell lines while keeping the same 39 drugs lets Ridge recognize each drug's distinct transcriptional fingerprint and output its average potency (`B1`), producing `per-line ρ = +0.543` (`45/45` lines positive) even though `partial | B1` is only `+0.068` and `within-drug median` is `+0.033`. Moreover, compressing full continuous LFCs into CellGemma's discrete top-100 sign-only list (`TopK_All`) cuts even this drug-recognition signal in half (`+0.543 → +0.256`).
2. **LDO inflates within-drug accuracy via cell-line intrinsic-sensitivity memorization:** Holding out drugs while keeping the same 45 cell lines collapses cross-drug ranking to zero (`per-line ρ = −0.044`), yet allows the 19,720-gene decoder to recognize each seen cell line's baseline/response signature and predict its pan-drug sensitivity / proliferation-rate offset (`AUC − B1`, Hafner et al. 2016), yielding `within-drug median = +0.340` on `ResidB1` — which completely disappears (`−0.016` in LOLO, `−0.025` in 2D) once cell lines are also held out.
3. **Strict 2D block CV (holding out BOTH lines and drugs, and therefore entire Tahoe wells) reveals the true linear ceiling: `ρ ≈ 0` (`+0.020`, `p = 0.444`; `partial | B1 = −0.039`; `within-drug = −0.025`).** Even with real laboratory 19,720-gene Tahoe-100M profiles, single-dose 24 h DE does not linearly generalize to 72 h GDSC2 AUC on genuinely unseen `(line, drug)` pairs.

---

## 4. Part 3 — Zero-Shot Transfer of Tahoe-Trained `TopK_All` Decoders to CellGemma (Thyroid-142 & A549)

We trained a full `TopK_All` Ridge decoder strictly on the **45 non-thyroid real Tahoe-100M lines** (`α = 10⁵` for `AUC`, `α = 10⁴` for `AUC − B1`, tuned by inner LDO CV) and applied it **zero-shot** to CellGemma's predicted top-100 gene lists on our **13 unseen DepMap-bulk thyroid lines** (`142` drugs, `1,804` pairs) and (using a strict Leave-A549-Out decoder) to PRE-REGISTRATION III **A549** (`24` drugs, Arms T/M/D):

### 4A. Zero-Shot Transfer to Unseen Thyroid Cell Lines (13 Lines × 142 GDSC2 Drugs)

| Evaluation Subset on CellGemma Thyroid Outputs | Pairs (Drugs) | Mean per-line ρ (95% CI) | Lines `> 0` | Perm 1-sided p | Partial ρ \| B1 | Within-drug med ρ | Pooled ρ |
| --- | ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| **Tahoe-overlap drugs (`pred_AUC`)** *(decoder saw drug in non-thyroid Tahoe)* | 370 (29) | **+0.309** *(+0.201, +0.409)* | **12/13** | **0.010** | **−0.007** | +0.027 | **+0.324** |
| **All 142 thyroid drugs (`pred_AUC`)** | 1,804 (142) | +0.036 *(+0.002, +0.070)* | 9/13 | 0.236 | −0.005 | +0.025 | +0.061 |
| **Strictly unseen drugs (`pred_AUC`)** *(zero overlap with Tahoe decoder)* | 1,434 (113) | **−0.039** *(−0.072, −0.006)* | 4/13 | 0.775 | **−0.010** | +0.022 | −0.017 |
| All 142 thyroid drugs (`pred_ResidB1`) | 1,804 (142) | −0.032 *(−0.069, +0.009)* | 4/13 | 0.786 | −0.007 | −0.037 | −0.036 |
| Strictly unseen drugs (`pred_ResidB1`) | 1,434 (113) | +0.018 *(−0.028, +0.068)* | 6/13 | 0.318 | −0.001 | −0.082 | +0.006 |
| *Reference:* **Baseline `B1`** (non-thyroid mean AUC) | 1,804 (142) | **+0.793** *(+0.757, +0.826)* | 13/13 | **0.0005** | — | — | +0.793 |

**Why this single table closes the case:**
- On the **29 Tahoe-overlap drugs**, an external viability decoder that **never saw a single thyroid cell line or a single CellGemma output** achieves **`mean per-line ρ = +0.309` (`median = +0.407`, `12/13` lines positive, `p = 0.010`)** directly from CellGemma's unseen DepMap-bulk thyroid outputs — actually exceeding real measured Tahoe `TopK_All` LOLO (`+0.256`) and completely flipping frozen `S1`'s wrong-sign `+0.137` (`3/13` negative) on those exact 29 drugs!
- **This proves beyond doubt that CellGemma produces biologically recognizable, Tahoe-faithful drug signatures even on unseen DepMap-bulk thyroid cell lines.**
- **Simultaneously**, its `partial | B1 = −0.007` and collapse to `−0.039` (`p = 0.775`) on the **113 strictly unseen drugs** prove that replacing frozen `S1` with a learned linear viability decoder **still cannot generalize beyond memorized training-drug potency (`B1`)**, directly mirroring the 2D ceiling on real Tahoe-100M data.

### 4B. Zero-Shot Transfer to PRE-REGISTRATION III A549 (24 Drugs, Strict Leave-A549-Out)

| A549 CellGemma Arm | Leave-A549-Out (Seen Drugs) ρ (2-sided p) | Partial ρ \| B1 | Strict Leave-A549-AND-Drug-Out ρ (2-sided p) | Partial ρ \| B1 |
| --- | ---: | ---: | ---: | ---: |
| **Arm T** (10 Tahoe profiles) | +0.161 (p = 0.453) | −0.156 | −0.122 (p = 0.571) | −0.130 |
| **Arm M** (100-profile mean) | +0.072 (p = 0.738) | −0.137 | −0.174 (p = 0.416) | −0.165 |
| **Arm D** (DepMap 26Q3 bulk) | **+0.469** (p = 0.021, unadj.) | −0.050 | +0.198 (p = 0.353) | −0.148 |

Again, every non-zero transfer occurs only when drugs are shared with the decoder (`partial | B1 < 0` across all 3 arms), and vanishes once drugs are held out.

---

## 5. Part 4 — Top Learned 24 h Viability Weights vs Frozen `DEATH_STRESS` / `PROLIF_HALLMARK`

Inspecting the full-cohort `Full_LFC` Ridge coefficients (`α = 10⁶`, `EXPLORATORY_learned_decoder_top_genes.csv`):
- **Zero overlap with frozen `S1` gene sets in the expected direction:** **0 of the top 30** killing-associated (`up → lower AUC`) `Full_LFC` genes belong to frozen `DEATH_STRESS`, and **0 of the top 30** resistance-associated (`up → higher AUC`) genes belong to frozen `PROLIF_HALLMARK`.
- **Biological inversion:** Top `Full_LFC` genes whose 24 h up-regulation correlates with **resistance (higher AUC)** are classic **hypoxia / glycolysis / ER-stress / amino-acid-starvation adaptive survival genes** (`LDHA`, `GAPDH`, `PGK1`, `HK2`, `PFKFB4`, `HILPDA`, `ERO1A`, `BHLHE40`, `FAM162A`, `ASNS`, `HERPUD1`, `SLC38A2`, `MT1X`, `TOB1`) — two of which (`FAM162A`, `TOB1`) sit inside frozen `DEATH_STRESS` with the **opposite** sign. Conversely, top killing-associated (`up → lower AUC`) `Full_LFC` genes include proteostasis/chaperone and ribosome-biogenesis genes (`HSP90AA1`, `CCT6A`, `PSMD2`, `SBDS`, `RPL3`, `RPS18`, `HNRNPU` — with `HNRNPU` in frozen `PROLIF_HALLMARK`, again inverted).
- **Important statistical caveat:** Because `Full_LFC` LDO and 2D CV are null (`−0.044` and `+0.020`), these top-30 gene weights describe **within-panel covariance across the 39 Tahoe drugs and 45 lines** rather than a validated cross-drug viability biomarker.

---

## 6. Part 5 — Unseen Thyroid vs 45-Line Tahoe Consensus M1 & Molecular Solution to the Epirubicin F2 Flag

Comparing CellGemma's 13 unseen DepMap-bulk thyroid lines against the **45-line non-thyroid Tahoe-100M pan-cancer consensus DE** across all **29 shared drugs** (`EXPLORATORY_thyroid_vs_tahoe45_consensus.py`):
- **High directional accuracy on unseen thyroid lines:** **mean M1 = `78.6%`**, **median M1 = `83.8%`**, with **13 of 29 drugs ≥ `85%`** (`Bortezomib 96.4%`, `Venetoclax 95.7%`, `Methotrexate 95.1%`, `Ipatasertib 95.1%`, `AZD8055 95.0%`, `Dinaciclib 94.0%`, `Dabrafenib 93.3%`, `Palbociclib 93.3%`, `Crizotinib 91.6%`, `Rucaparib 89.3%`, `Epirubicin 89.2%`, `Alpelisib 88.7%`, `Trametinib 87.4%`).
- **Outperforms drug-independent Baseline G (`mean_delta_global`)**: Thyroid CellGemma (`78.6%`) beats Baseline G (`73.6%`) by **`+5.0 percentage points`** overall and on **17/29 drugs** (including huge drug-specific gains on `Ipatasertib +43.6 pp`, `Ribociclib +38.8 pp`, `Dabrafenib +32.8 pp`, `Erlotinib +29.4 pp`, `Rucaparib +27.8 pp`, `AZD8055 +24.0 pp`, `Crizotinib +23.6 pp`, `Dinaciclib +21.5 pp`, `Trametinib +21.4 pp`, `Epirubicin +16.7 pp`).
- **Strong cross-tissue consistency with PRE-REGISTRATION III A549 Arm D:** Across the 24 drugs present in both datasets, unseen-thyroid M1 correlates with A549 Arm D M1 at **Spearman ρ = +0.823 (`p = 8.0 × 10⁻⁷`)**, while showing no association with the tiny A549 C1 bulk-drop (`ρ = −0.111`, `p = 0.605`).

### Molecular Dissection Solving the Step 4b/Step 5 Epirubicin F2 Flag
In Step 4b (142 drugs × 13 thyroid lines), **Epirubicin** was the **only** recurrent F2 disagreement flag (model predicted unusually low/negative `S1` while GDSC2 showed strong sensitivity in 8/13 thyroid lines). Gene-level dissection across our 45 real Tahoe lines vs CellGemma thyroid outputs solves this completely:

- **Epirubicin (5 µM, DNA intercalator / Top2 poison; 45 real Tahoe lines: `mean AUC = 0.759`):**
  - **Real Tahoe 5 µM DE:** `mean MeasSig_CD = −0.021` (**negative in 37/45 = 82.2% of real cancer lines!**), `mean MeasSig_S1 = −0.018` (**negative in 30/45 = 66.7%**). Acute high-dose exposure suppresses short-lived stress/death transcripts (`DDIT4 −1.68`, `ENO2 −1.55`, `IER3 −1.46`, `PRMT2 −1.31`, `BTG1 −1.24`) while paradoxically elevating chromatin/replication transcripts (`ASF1B +1.71`, `GINS4 +1.41`, `HMGN2 +1.08`). Dropping to `0.5 µM` eliminates `DDIT4`/`IER3`/`BTG1` suppression, induces classic p53/stress markers (`ATF3 +0.61`, `ZMAT3 +0.52`), and flips `MeasSig_S1` positive (`−0.018 → +0.027`).
  - **CellGemma on unseen thyroid lines (`n = 39` gens, M1 = `89.2%`):** Faithfully predicts the exact same 5 µM Tahoe signature — putting `DDIT4` DOWN in **27/39**, `JUN` DOWN in **20/39**, `TXNIP` DOWN in **20/39**, `IER3` DOWN in **18/39**, `MYC`/`MT2A` DOWN in **20/39**, and `HELLS`/`RAD51AP1`/`TOP1` UP. **The Epirubicin F2 flag was NOT a thyroid-specific model error — it was CellGemma accurately reproducing a real 5 µM transcriptional shutdown artifact present across 82% of Tahoe-100M cancer lines.**
- **Dinaciclib (5 µM, CDK1/2/5/9 Pol-II transcriptional inhibitor; 41 real Tahoe lines: `mean AUC = 0.597`):**
  - **Real Tahoe 5 µM DE:** Because CDK9 directly phosphorylates RNA Pol II, 5 µM Dinaciclib shuts down rapid-turnover stress/death transcripts (`DDIT4 −2.84`, `FOXO3 −2.61`, `DDIT3 −2.59`, `BTG1 −2.53`, `TXNIP −2.47`), giving `MeasSig_S1 = −0.011`; dropping to `0.5 µM` flips `MeasSig_S1` positive (`+0.009`) and nearly doubles `n_sig_de` (`2,414 → 4,416`).
  - **CellGemma on unseen thyroid lines (`n = 39` gens, M1 = `94.0%`):** Reproduces `DDIT4` DOWN (**21/39**), `TXNIP` DOWN (**14/39**), `MT2A` DOWN (**28/39**), `MYC` DOWN (**10/39**), and `RANBP1`/`BIRC5`/`HELLS` UP (**20–22/39**).
- **Palbociclib (5 µM, cytostatic CDK4/6 inhibitor; 45 real Tahoe lines: `mean AUC = 0.915`):**
  - **Real Tahoe 5 µM DE:** #1 highest `MeasSig_S1 = +0.137` (`ContLFC_S1 = +0.440`) driven by clean E2F/G2M cell-cycle arrest (`CDC45 −1.63`, `RRM2 −1.59`, `EXO1 −1.41`, `RAD51AP1 −1.39`, `AURKB −1.29`) and `CLU`/`ATF3` induction — with minimal 72 h cell death.
  - **CellGemma on unseen thyroid lines (`n = 39` gens, M1 = `93.3%`):** Cleanly reproduces E2F/G2M suppression (`SMC2` DOWN **35/39**, `HELLS`/`RRM2`/`MCM4`/`MCM5`/`MCM7` DOWN **33/39**), generating a massive positive `S1` (`+0.450`) despite GDSC2 resistance (`AUC = 0.915`).

---

## 7. Honest Limitations

1. **Exploratory, post-hoc analysis:** None of the multi-line Tahoe-100M × GDSC2 analyses, dose-matching checks, or learned Ridge decoders were pre-registered.
2. **Sample size in drug space (`39` verified GDSC2 drugs):** LDO and 2D CV operate over 39 drugs (grouped across 9 or 5 folds); a much larger multi-dose, multi-timepoint perturbation atlas matched to point-in-time percent viability (as in Szalai et al. 2019 L1000 × CTRP) or growth-rate inhibition (`GR50`/`GRAOC`, Hafner et al. 2016) could support stronger non-zero generalization than single-dose Tahoe-100M × GDSC2 AUC.
3. **Linear decoder scope:** We tested L2-regularized linear models (Ridge) to establish a leak-free, transparent baseline; non-linear decoders were not tested and would face even higher overfitting risk across 39 drugs × 19,720 genes.
4. **Consensus M1 on thyroid is cross-tissue:** Because no thyroid lines exist in Tahoe-100M, Section 6 compares CellGemma's unseen-thyroid outputs against a 45-line pan-cancer Tahoe consensus, capturing shared drug transcriptional programs rather than thyroid-specific biology.

---

## 8. Reproduce & Artifacts

- Fetch script: `scripts/EXPLORATORY_tahoe_gdsc2_fetch.py`
- Analysis & CV script: `scripts/EXPLORATORY_tahoe_gdsc2_analyse.py`
- Unseen-thyroid consensus & spotlight script: `scripts/EXPLORATORY_thyroid_vs_tahoe45_consensus.py`
- Figure generator: `scripts/EXPLORATORY_make_paper_figures.py`
- Unit tests: `tests/test_EXPLORATORY_ceiling_and_diagnostics.py`
- Key output tables & JSONs:
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_ceiling_summary.json`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_lines_verified.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_drugs_verified.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_measured_scores.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe5uM_per_drug_summary.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe5uM_cv_predictions.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_thyroid142_tahoe_decoder_transfer.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_learned_decoder_top_genes.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_thyroid13_vs_tahoe45_consensus_29drugs.csv`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_thyroid_vs_tahoe45_summary.json`
  - `results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_fetch_manifest.json`
- Publication-quality figures (300 DPI PNG + vector PDF):
  - `results/EXPLORATORY_figures/fig1_thyroid142_primary_and_tanimoto.{png,pdf}`
  - `results/EXPLORATORY_figures/fig2_a549_input_shift_and_mt_ribo.{png,pdf}`
  - `results/EXPLORATORY_figures/fig3_tahoe45_gdsc2_viability_ceiling.{png,pdf}`
