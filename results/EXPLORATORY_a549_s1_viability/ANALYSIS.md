# EXPLORATORY Post-Hoc Decomposition: Predicted Genes → S1 → GDSC2 AUC in A549

**Date:** 4 December 2026 (~20:46 WITA, UTC+8)
**Label:** **EXPLORATORY (post-hoc, not pre-registered, $0 CPU-only).** Run on the already-generated 720 A549 outputs from PRE-REGISTRATION III (`results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv`), the already-fetched measured Tahoe A549 5 µM DE table, and public GDSC2 release 8.5 (`GDSC2_fitted_dose_response_27Oct23.xlsx`, SHA-256 `0e99120a…dbc1c899`, matched strictly on `SANGER_MODEL_ID == SIDM00903`). No frozen file was edited (`FROZEN_SHA256SUMS.txt` 10/10 OK).
**Scope disclaimer:** Small-sample (`n = 24` drugs) exploratory check on one laboratory lung adenocarcinoma line (A549). No clinical, therapeutic, or thyroid-specific claim is made.

---

## 1. Question
PRE-REGISTRATION III showed that on A549 5 µM (24 Tahoe-matched GDSC2 drugs), CellGemma achieves **93.2%** (Arm T), **93.6%** (Arm M), and **91.6%** (Arm D, DepMap bulk) directional gene-prediction accuracy vs **69.3%** for Baseline G. Here we ask an exploratory question across the same 24 drugs: **where does the chain `CellGemma Predictions → Frozen Score S1 → 72 h GDSC2 AUC` break on A549 itself?**

- **Link 1 (`Predicted Genes → S1`):** Does CellGemma's frozen `S1` (computed with `scripts/score_cellgemma_outputs.py`) agree with `S1` computed on the **real lab-measured Tahoe A549 5 µM DE** gene lists (`padj < 0.05`, top-100 up / top-100 down)?
- **Link 2 (`S1 → 72 h GDSC2 AUC`):** Does `S1` — from Arms T, M, D, **or from the real lab-measured Tahoe DE genes themselves** — correlate negatively with A549's GDSC2 AUC (`SIDM00903`, 24/24 drugs present, 0 duplicates)?

---

## 2. Headline Findings

### Link 1 works moderately (CellGemma `S1` tracks lab-measured Tahoe `S1`)
All three arms correlate positively with the frozen `S1` computed from measured significant Tahoe A549 DE genes (`n = 24` drugs):

| CellGemma Arm vs Measured Tahoe DE (`padj < 0.05`) | **S1** Spearman ρ (2-sided p) | **CD** Spearman ρ (2-sided p) | **P** Spearman ρ (2-sided p) |
| --- | ---: | ---: | ---: |
| **Arm T** (10 Tahoe profiles) | **+0.456** (p = 0.025) | +0.508 (p = 0.011) | +0.343 (p = 0.100) |
| **Arm M** (100-profile mean) | **+0.366** (p = 0.079) | +0.472 (p = 0.020) | +0.315 (p = 0.134) |
| **Arm D** (DepMap 26Q3 bulk) | **+0.411** (p = 0.046) | +0.479 (p = 0.018) | **+0.570** (p = 0.004) |

Arm-to-arm `S1` consistency across the 24 drugs is high: `T vs M` ρ = **+0.926**, `M vs D` ρ = **+0.748**, `T vs D` ρ = **+0.695**.

### Link 2 breaks down (`S1` fails to predict A549 GDSC2 AUC — even using real measured Tahoe DE genes or training-like Arm T)
Expected direction under the viability hypothesis is **negative** (higher death/stress + lower proliferation = lower AUC = more sensitive). Meanwhile, the non-A549 pan-cancer drug-potency baseline **B1** correlates with A549 GDSC2 AUC at **ρ = +0.925** (`p = 9.9 × 10⁻¹¹`).

| Source of `S1` (`n = 24` drugs) | ρ(`S1`, A549 AUC) | 2-sided p | 1-sided perm p (expected < 0) | Partial ρ(`S1`, AUC \| B1) (2-sided p) | ρ(`S1`, LN_IC50) (2-sided p) |
| --- | ---: | ---: | ---: | ---: | ---: |
| **Measured Tahoe DE (`padj < 0.05`)** | **+0.093** *(wrong sign)* | 0.665 | 0.671 | −0.043 (p = 0.843) | +0.114 (p = 0.595) |
| **Arm T** (training-like Tahoe) | **−0.073** | 0.734 | 0.374 | −0.163 (p = 0.445) | +0.028 (p = 0.897) |
| **Arm M** (100-profile mean) | **−0.178** | 0.405 | 0.205 | −0.191 (p = 0.371) | −0.106 (p = 0.622) |
| **Arm D** (DepMap 26Q3 bulk) | **−0.390** | 0.059 | 0.030 *(unadj.)* | −0.278 (p = 0.188) | −0.295 (p = 0.162) |
| *Sensitivity:* Measured Tahoe DE (unfiltered `log2FC`) | −0.285 | 0.176 | 0.091 | −0.339 (p = 0.105) | −0.406 (p = 0.049, unadj.) |
| *Reference:* **B1** (non-A549 mean AUC) | **+0.925** | 9.9 × 10⁻¹¹ | 0.0001 *(> 0)* | — | — |

### What concrete drugs illustrate why `S1 → AUC` breaks
- **Cytostasis without killing:** `palbociclib` (CDK4/6 inhibitor) gets the **highest measured Tahoe `S1` (+0.150)** and highest Arm D `S1` (+0.086), yet A549 is largely resistant in 72 h viability (`A549_AUC = 0.847`) — matching Niepel et al. (2017) and Hafner et al. (2016).
- **Potent cytotoxics with negative `S1`:** The most lethal drug on A549 in this set, `Dinaciclib` (`A549_AUC = 0.477`), gets a **negative `S1`** in measured Tahoe DE (`−0.030`), Arm T (`−0.083`), and Arm M (`−0.075`). Similarly `Docetaxel` (`AUC = 0.737`, GDSC `MAX_CONC = 0.013 µM`), `Bortezomib` (`AUC = 0.777`, `MAX_CONC = 0.020 µM`), and `Paclitaxel` (`AUC = 0.860`, `MAX_CONC = 0.010 µM`) all score negative (`−0.030` to `−0.050`) on measured 5 µM Tahoe `S1`, whereas inactive `olaparib` (`AUC = 0.941`) scores `+0.070`.

### Honest caveats on the exploratory table
1. **Small sample (`n = 24`) and unadjusted exploratory tests:** Every p-value above is unadjusted across multiple exploratory comparisons. In particular, the borderline negative lean in Arm D (`ρ = −0.390`, two-sided `p = 0.059`, partial given B1 `−0.278`, `p = 0.188`) and in unfiltered `MeasAll_S1` vs `LN_IC50` (`−0.406`, `p = 0.049`) are not statistically robust — and **none** of the five `S1` sources reaches statistical significance after controlling for the potency baseline B1 (`p ≥ 0.105`).
2. **Arm D > Arm T contradicts "bulk input broke S1 → AUC":** If bulk RNA-seq input were what broke the viability mapping, training-like Arm T would predict AUC strongly and Arm D would fail. Instead, training-like Arm T (`ρ = −0.073`, `p = 0.734`) and real lab-measured significant Tahoe DE (`ρ = +0.093`, `p = 0.665`) both fail completely on A549.
3. **Dose mismatch remains visible:** Several potent cytotoxics (`Docetaxel`, `Paclitaxel`, `Bortezomib`) have GDSC `MAX_CONC` 250–500× below the fixed 5 µM Tahoe concentration.

---

## 3. Bottom-Line Interpretation (Exploratory)
Combined with PRE-REGISTRATION III, this diagnostic localizes the failure sharply: even on **A549** (a Tahoe training line where CellGemma's directional gene accuracy is **92–93%** and its `S1` correlates with real lab-measured Tahoe `S1` at **ρ = 0.37–0.46**), the fixed ~24 h Hallmark death/proliferation score **`S1` fails to predict 72 h GDSC2 AUC — even when computed directly from real measured Tahoe DE genes (`ρ = +0.093`)**. Together with the negligible bulk-input penalty (`Δ₁ = +0.0195 < 0.02`), this points squarely to the **transcriptional-response-to-viability step (and fixed 5 µM dose / fixed `S1` definition)** as a primary bottleneck, rather than a pipeline bug or catastrophic bulk-input collapse.

## 4. Reproduce & Artifacts
- Script: `scripts/EXPLORATORY_a549_s1_vs_gdsc2.py`
- Per-drug table: `results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_vs_gdsc2_24drugs.csv`
- Per-generation scores: `results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_per_generation_s1.csv`
- Summary JSON: `results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_summary.json`
