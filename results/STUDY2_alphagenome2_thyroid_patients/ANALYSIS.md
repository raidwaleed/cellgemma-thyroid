# Study #2 (Pre-Registered): Zero-Shot Chromatin & Regulatory Modeling of Primary Human Thyroid Cancer Dedifferentiation (`GSE193581`) with AlphaGenome 2 & Atlas

> **Status:** `PRE-REGISTERED STUDY #2 COMPLETE` (all primary and benchmark endpoints evaluated as locked in [`notes/PREREG_ALPHAGENOME2.md`](../../notes/PREREG_ALPHAGENOME2.md), SHA-256 `9e234589a68ac1df464ec77b945a715469c32104c9a828b42baf010804bb212e`, locked in [`notes/STUDY2_PREREG_SHA256.txt`](../../notes/STUDY2_PREREG_SHA256.txt) **prior** to downloading `GSE193581_RAW.tar`).  
> **Study #1 frozen files:** `FROZEN_SHA256SUMS.txt` **10/10 OK** (100% untouched).  
> **Date:** 5 December 2026 (WITA, UTC+8) / 4 December 2026 (UTC).  
> **Cost & Compute:** `\$0.00` CPU-only (`441.4 s`, free non-commercial AlphaGenome 2 `v2.1.0` & AlphaGenome Atlas APIs + public NCBI GEO `GSE193581`).  
> **Compliance:** Zero ML models trained on AlphaGenome outputs (strictly parameter-free geometry and rank/permutation tests); **strict 13-gene masked-gene ablation** (`assert masked_umi_sum == 0`) on every `cell_conditioning=` call; **strictly basic computational biology research — zero clinical, diagnostic, or treatment claims**.  
> **Reproducibility:** [`scripts/STUDY2_alphagenome2_thyroid_patients.py`](../../scripts/STUDY2_alphagenome2_thyroid_patients.py), [`scripts/STUDY2_plot_patient_progression.py`](../../scripts/STUDY2_plot_patient_progression.py), [`tests/test_STUDY2_alphagenome2_thyroid_patients.py`](../../tests/test_STUDY2_alphagenome2_thyroid_patients.py), figure [`fig_study2_patient_progression.png`](./fig_study2_patient_progression.png) / [`.pdf`](./fig_study2_patient_progression.pdf), summary [`STUDY2_summary.json`](./STUDY2_summary.json).

---

## Executive Scorecard — Pre-Registered Hypotheses

| Aim / Hypothesis | Pre-Registered Endpoint & Rule | Measured Result | Verdict |
|---|---|---|---|
| **Aim 1 — `H1a`** | Patient-centroid `encode_cells` distance: `Epithelial/Malignant (19)` vs same-organ `Fibroblast (4)` (`10,000`-perm `p < 0.01`) | `d = 0.172`, cosine `0.658`, LOO bal acc `89.5%`, **`p = 0.0021`** (`Normal vs Fib`: `100%` LOO, cosine `0.406`; `ATC vs Fib` cosine `0.796`, reflecting EMT) | **PASS** |
| **Aim 1 — `H1b`** | Patient-centroid `encode_cells` distance: `ATC (8)` vs `Normal (5)` (`10,000`-perm `p < 0.05`) | `d = 0.208`, **`100.0%` LOO accuracy on every stage pair**, **`p = 0.0005`**; zero-leakage LOO progression axis **`ρ = +0.937 (p = 3.45 × 10⁻⁹)`** | **PASS** |
| **Aim 1 — `H1c`** | Primary-tumor bulk modality cliff: `d(DepMap Bulk ATC, Patient ATC) > d(Patient Normal, Patient ATC)` | `Bulk 2k`: `0.213` (**`1.02×`**, `p = 0.0021`); `Bulk 50k`: `0.270` (**`1.30×`**, `p = 0.0020`); `100%` LOO separated (`cosine 0.54–0.56`) | **PASS** |
| **Aim 2a — `H2a` (PRIMARY)** | Strictly 13-gene-masked **TDS Promoter `SC_ATAC` (`TSS ± 500 bp`)** across `Normal (5) → PTC (6) → ATC (8)`: `Spearman ρ < 0 (1-sided p < 0.05)` **AND** `MW ATC < Normal (p < 0.05)` | `Normal +0.792 → PTC +0.155 → ATC −0.611` (`Fibroblast −0.949`); **`ρ = −0.924 (1-sided p = 8.22 × 10⁻⁹)`**; **`MW p = 0.000777`**; zero-shot vs unseen empirical RNA **`ρ = +0.895 (p = 2.35 × 10⁻⁷)`** | **PASS** |
| **Aim 2b — `H2b` (Secondary)** | Strictly masked CAR-T (`GPNMB`, `ICAM1`) & MHC-I (`HLA-A`, `B2M`, `CD274`) chromatin accessibility & stromal safety across `N = 19` patients + `4` Fibroblasts | `GPNMB` (`+0.81 log2`, empirical RNA `0.71→5.44 p = 0.0043`) & `ICAM1` (`+0.55 log2`, stage `ρ = +0.55`, Holm `p = 0.045`, RNA val `ρ = +0.79`) **open in ATC** (with high Fibroblast stromal expression flagged honestly!); **`B2M` drops (`−0.21`, stage `ρ = −0.59`, Holm `p = 0.032`)** while `HLA-A` rises (`+0.33`) | **INFORMATIVE** *(secondary descriptive)* |
| **Aim 3a — `H3a-1`** | Strictly masked `TERT C228T` (`chr5:1295113:G>A`) `SC_ATAC > 0` across `N = 19` patients (`Wilcoxon p < 0.05`) | **`19/19` positive** for BOTH `SC_ATAC` (**`p = 1.91 × 10⁻⁶`**) and `TERT SC_EXPR` (**`p = 1.91 × 10⁻⁶`**); **PLUS ATC amplification (`stage ρ = +0.708, p = 0.00070`; `MW ATC vs Norm p = 0.0062`)** | **PASS** |
| **Aim 3b — `H3b`** | **AlphaGenome Atlas** unbiased `TERT` core-promoter scan (`1,503` SNVs, `UBERON:0002046`): BOTH `C228T` & `C250T` `≥ 99.0th` percentile | **`TERT C250T` ranked `#1/1,503` (`100.00th %ile`, `ATAC +1.465`)**; **`TERT C228T` ranked `#3/1,503` (`99.87th %ile`, `ATAC +0.971`)** | **PASS** |

---

## 1. Aim 1 (`H1`): Patient Embedding Geometry & Bulk-to-Primary-Tumor Modality Cliff

Using purely parameter-free patient-centroid geometry (`client.encode_cells`, 256-D embeddings, `≤ 128` raw-UMI cells per patient, `1` centroid per patient to prevent cell-count pseudoreplication; [`STUDY2_aim1_group_distances.csv`](./STUDY2_aim1_group_distances.csv), [`STUDY2_aim1_patient_pca.csv`](./STUDY2_aim1_patient_pca.csv)):

| Comparison | `n_A` | `n_B` | Centroid Euclidean | Centroid Cosine | LOO Patient Bal. Acc. | 10,000-Perm `p` |
|---|---:|---:|---:|---:|---:|---:|
| `Epithelial/Malignant` vs `Fibroblast` (`H1a`) | 19 | 4 | `0.1717` | `0.658` | `89.5%` | **`0.0021`** |
| `Normal` vs `Fibroblast` | 5 | 4 | `0.2490` | `0.406` | **`100.0%`** | **`0.0084`** |
| `ATC` vs `Fibroblast` | 8 | 4 | `0.1345` | `0.796` | `81.3%` | `0.0217` |
| `ATC` vs `Normal` (`H1b`) | 8 | 5 | `0.2080` | `0.527` | **`100.0%`** | **`0.0005`** |
| `PTC` vs `Normal` | 6 | 5 | `0.1240` | `0.855` | **`100.0%`** | **`0.0013`** |
| `ATC` vs `PTC` | 8 | 6 | `0.1745` | `0.650` | **`100.0%`** | **`0.0006`** |
| `DepMap Bulk ATC 2k` vs `Patient ATC` (`H1c`) | 4 | 8 | `0.2126` (**`1.02×`**) | `0.557` | **`100.0%`** | **`0.0021`** |
| `DepMap Bulk ATC 50k` vs `Patient ATC` (`H1c`) | 4 | 8 | `0.2704` (**`1.30×`**) | `0.543` | **`100.0%`** | **`0.0020`** |

**Key biological & methodological insights:**
1. **Clean, zero-leakage progression trajectory:** Every clinical stage pair separates with **`100.0%` leave-one-patient-out accuracy**, and the LOO `Normal → ATC` projection axis correlates with ordinal clinical stage (`0, 1, 2`) at **`ρ = +0.937 (p = 3.45 × 10⁻⁹)`**.
2. **Mesenchymal convergence of lethal ATC:** `Normal` thyroid epithelium sits far from same-organ `Fibroblast` (`cosine = 0.406`), whereas lethal `ATC` shifts dramatically closer to mesenchymal `Fibroblast` (`cosine = 0.796`), mirroring epithelial-to-mesenchymal transition (EMT) during anaplastic transformation.
3. **Bulk cell-line modality cliff confirmed directly against primary human tumors:** DepMap 26Q3 bulk ATC cell lines (`8505C`, `8305C`, `BHT-101`, `CAL-62`) converted to multinomial pseudocells lie **`1.02×` (`2k` UMI) to `1.30×` (`50k` UMI) farther** from real human ATC single cells than healthy normal thyroid cells lie from lethal ATC (`100%` separated on PC1, `44.5%` variance). This proves at the primary human tumor level why Study #1's bulk-vs-scRNA input shift cannot be ignored in single-cell-conditioned foundation models.

---

## 2. Aim 2a (`H2a`, PRIMARY CONFIRMATORY ENDPOINT): Strictly 13-Gene-Masked Chromatin Shutdown of Thyroid Differentiation

Every `predict_interval` call (`23` human groups × `13` loci = `299` calls) passed an `AnnData` whose **all 13 target panel genes were strictly zeroed (`assert masked_umi_sum == 0`)**, eliminating direct target-gene input leakage.

### 2.1 Primary Composite Endpoint (`TDS_SC_ATAC_Z`, 7 TDS Loci)
- **Group means ([`STUDY2_aim2_patient_tds_composite.csv`](./STUDY2_aim2_patient_tds_composite.csv)):**
  - **Normal (`n = 5`):** **`+0.792`** (`range +0.584 to +1.038`)
  - **PTC (`n = 6`):** **`+0.155`** (`range −0.091 to +0.356` — **zero overlap** with Normal!)
  - **ATC (`n = 8`):** **`−0.611`** (`range −0.921 to −0.047`)
  - **Fibroblast negative control (`n = 4`):** **`−0.949`** (`range −1.112 to −0.787`)
- **Pre-registered confirmation:**
  - Stage Spearman (`N = 19`): **`ρ = −0.924`, one-sided `p = 8.22 × 10⁻⁹`** (`PASS`).
  - Mann-Whitney `ATC < Normal`: **`p = 0.000777`** (`PASS`).
  - Lineage specificity `Normal > Fibroblast`: **`p = 0.00794`**.
- **Zero-shot validation against unseen full-patient empirical TDS RNA (`N = 19`, zero TDS UMIs given to AG2!):**
  - Masked `TDS_SC_ATAC_Z` vs unseen empirical `TDS_EMP_RNA_Z`: **`r = +0.923, ρ = +0.895 (p = 2.35 × 10⁻⁷)`**.
  - Masked `TDS_SC_EXPR_Z` vs unseen empirical `TDS_EMP_RNA_Z`: **`r = +0.878, ρ = +0.863 (p = 1.96 × 10⁻⁶)`**.
- **Matched intra-patient Normal → PTC pairs:** Both matched pairs show near-identical promoter chromatin loss:
  - `NORM03 (+0.665) → PTC03 (−0.091)`: **`Δ = −0.757`** (empirical RNA `+0.935 → +0.299`).
  - `NORM07 (+1.038) → PTC07 (+0.299)`: **`Δ = −0.739`** (empirical RNA `+0.886 → +0.307`).
- **Fine-grained intra-ATC heterogeneity captured zero-shot:** Without seeing a single TDS transcript, AlphaGenome 2 separated deeply dedifferentiated ATC tumors (`ATC08–ATC13`, `TDS_SC_ATAC_Z = −0.568` to `−0.921`, matching unseen empirical RNA `−0.29` to `−1.51`) from two partially differentiated / transitional ATC tumors (`ATC14 = −0.047`, `ATC15 = −0.245`, matching their positive unseen empirical RNA `+0.314` and `+0.312`)!

### 2.2 Per-Gene Breakdown Across All 7 TDS Loci & Honest `SLC5A5` Failure Spotlight

| Gene | Window | `Δ log2(SC_ATAC)` (`ATC − Norm`) | Stage `SC_ATAC` `ρ` | Holm `p` (`ATC < Norm`) | Masked `SC_ATAC` vs Unseen RNA `ρ` (`p`) | Masked `SC_EXPR` vs Unseen RNA `ρ` | Unseen Empirical RNA `Norm → PTC → ATC` (`log2(CPM+1)`) |
|---|---|---:|---:|---:|---:|---:|---|
| **`PAX8`** | `100KB` | **`−3.79`** | **`−0.937`** | **`0.0054`** | **`+0.823`** (`1.5e-5`) | **`+0.858`** | `9.23 → 8.28 → 4.11` |
| **`FOXE1`** | `100KB` | **`−1.11`** | **`−0.756`** | **`0.0054`** | **`+0.868`** (`1.4e-6`) | **`+0.856`** | `6.72 → 5.66 → 2.21` |
| **`TG`** | `500KB` | **`−0.79`** | **`−0.924`** | **`0.0054`** | **`+0.760`** (`1.6e-4`) | `+0.523` | `13.75 → 11.06 → 4.20` |
| **`NKX2-1`** | `100KB` | **`−0.76`** | **`−0.680`** | **`0.0054`** | **`+0.779`** (`8.5e-5`) | **`+0.729`** | `8.31 → 8.23 → 2.48` |
| **`TSHR`** | `500KB` | **`−0.66`** | **`−0.924`** | **`0.0054`** | **`+0.770`** (`1.1e-4`) | **`+0.854`** | `8.85 → 8.16 → 3.29` |
| **`TPO`** | `500KB` | **`−0.31`** | **`−0.638`** | **`0.0054`** | **`+0.773`** (`1.1e-4`) | **`+0.716`** | `11.54 → 5.32 → 2.73` |
| **`SLC5A5`** *(NIS)* | `100KB` | **`+0.37`** *(inverted!)* | `+0.712` | `0.997` | **`−0.553`** (`0.014`) | `−0.256` | `3.36 → 0.34 → 0.07` (`ρ = −0.838`) |

> **Honest Locus-Level Failure (`SLC5A5 / NIS`):** Six of seven canonical thyroid differentiation promoters (`PAX8`, `FOXE1`, `TG`, `NKX2-1`, `TSHR`, `TPO`) closed dramatically in ATC (`Holm p = 0.0054`) and tracked unseen patient RNA at **`ρ = +0.76 to +0.87`**. However, **`SLC5A5` (NIS, the sodium/iodide symporter)** failed outright: real patient RNA crashed from `3.36 → 0.34 → 0.07` (`ρ = −0.838`), yet AlphaGenome 2 predicted **slightly higher** `TSS ± 500 bp` `SC_ATAC` (`+0.37 log2`) and `SC_EXPR` in ATC than in Normal (and `Normal` was indistinguishable from `Fibroblast`, `p = 0.72`). Two biologically grounded mechanisms likely explain this specific blind spot: (1) `SLC5A5` regulation in thyroid follicular cells is controlled primarily by the distal **NIS Upstream Enhancer (`NUE`, ~9 kb upstream)** rather than the minimal core promoter (`TSS ± 500 bp`), and (2) `SLC5A5` has low UMI abundance in adult scRNA-seq (`3.36` vs `13.75` for `TG`), making rare iodide-transporting follicular states harder for the single-cell encoder to resolve zero-shot.

---

## 3. Aim 2b (`H2b`, Secondary): CAR-T Surfaceome & MHC-I Chromatin Landscape in Real Human ATC

Connecting Study #1 Experiment #1 (`results/EXPLORATORY_cart_immune_bridge/ANALYSIS.md`) directly to primary human patient tumors under strict 13-gene masking ([`STUDY2_aim2_gene_level_stats.csv`](./STUDY2_aim2_gene_level_stats.csv)):

| Gene | Role | `Δ log2(SC_ATAC)` (`ATC − Norm`) | `Δ log2(SC_ATAC)` (`ATC − Fib`) | Stage `SC_ATAC` `ρ` (`Holm p`) | Masked `SC_ATAC` vs Unseen RNA `ρ` (`p`) | Masked `SC_EXPR` vs Unseen RNA `ρ` | Empirical RNA `Norm → PTC → ATC \| Fib` (`log2(CPM+1)`) |
|---|---|---:|---:|---:|---:|---:|---|
| **`GPNMB`** | DeepMind × UPenn CAR-T target | **`+0.81`** (`SD 0.94`) | **`+0.52`** | `+0.341` (`0.307`) | **`+0.518`** (`0.023`) | **`+0.588`** (`0.008`) | **`0.71 → 3.11 → 5.44`** (`MW p=0.0043`) \| **`7.46`** *(high stroma!)* |
| **`ICAM1`** | AIC100 ATC CAR-T (`NCT04420754`) | **`+0.55`** (`SD 0.59`) | `−0.13` | **`+0.549`** (**`0.045`**) | **`+0.789`** (`5.8e-5`) | **`+0.796`** (`4.5e-5`) | `3.00 → 5.72 → 5.12` \| `5.06` |
| **`HLA-A`** | MHC-I heavy chain | **`+0.33`** (`SD 0.39`) | `−0.30` | **`+0.607`** (**`0.029`**) | `+0.447` (`0.055`) | `+0.391` | `9.70 → 9.74 → 9.36` \| `10.55` |
| **`B2M`** | **MHC-I invariant subunit** | **`−0.21`** (`SD 0.17`) | `−0.13` | **`−0.588`** (**`0.032`**) | `+0.061` (`0.803`) | **`+0.507`** (`0.027`) | `11.77 → 11.89 → 11.61` \| `12.89` |
| **`CD274`** | `PD-L1` checkpoint | `−0.05` (`SD 0.45`) | `+0.22` | `+0.222` (`0.361`) | `+0.388` (`0.100`) | `+0.341` | `1.44 → 2.05 → 2.28` \| `1.64` |

**Three translational insights (preclinical hypotheses only — zero clinical claims):**
1. **`GPNMB` and `ICAM1` stay chromatin-open and elevated in primary human ATC — opposite to TDS collapse:** While differentiation genes crash in lethal ATC, `GPNMB` (`+0.81 log2 SC_ATAC`; empirical RNA `0.71 → 5.44`, `p = 0.0043`, `stage ρ = +0.775`) and `ICAM1` (`+0.55 log2 SC_ATAC`, `Holm p = 0.045`, zero-shot RNA validation `ρ = +0.789`) open across human progression, with marked patient-to-patient variability (`GPNMB` ATC `SD = 0.94`). This explains why baseline-low ATC patients are the exact subpopulation where drug-induced antigen priming (`Palbociclib` / `Foretinib` in Study #1 Exp #1) could matter most.
2. **Honest stromal on-target/off-tumor safety flag (`Fibroblast` control):** Same-organ human thyroid fibroblasts express **very high empirical `GPNMB` (`7.46 log2(CPM+1)`) and `ICAM1` (`5.06`)** — even higher than ATC malignant cells for `GPNMB` RNA (though `GPNMB` promoter `SC_ATAC` is `+0.52 log2` higher in ATC than Fibroblast). Any CAR-T or antigen-priming strategy targeting `GPNMB` or `ICAM1` in ATC must explicitly evaluate cancer-associated fibroblast (CAF) / stromal toxicity in preclinical models.
3. **`HLA-A` vs `B2M` MHC-I chromatin divergence in human ATC:** While `HLA-A` promoter chromatin modestly opens (`+0.33`, `Holm p = 0.029`), **`B2M` — required to assemble and export every MHC-I molecule to the cell surface — shows significant promoter chromatin contraction across progression (`−0.21`, `stage ρ = −0.588`, `Holm p = 0.032`; `MW ATC < Normal p = 0.015`)**. Because `Palbociclib` was `#1` out of 142 drugs for `B2M` upregulation (`+0.507` in `93.3%` of Tahoe lines; `33/39` thyroid CellGemma repeats) alongside `GPNMB`, Study #2 directly anchors Study #1 Experiment #1's hypothesis in primary human ATC chromatin biology.

---

## 4. Aim 3 (`H3a` & `H3b`): Patient-Conditioned `TERT C228T` Amplification & `AlphaGenome Atlas` Unbiased Saturation Scan

### 4.1 Aim 3a (`H3a`): `TERT C228T` (`chr5:1295113:G>A`) Across 19 Real Human Patients (Strictly 13-Gene-Masked)
- **`H3a-1` (`PASS`):** `TERT C228T` produced positive activation in **`19/19` (`100%`) primary patients** for BOTH `SC_ATAC` (**`Wilcoxon p = 1.91 × 10⁻⁶`**) and `TERT SC_GENE_EXPRESSION_DENOISED` (**`19/19 > 0, p = 1.91 × 10⁻⁶`**), with zero neighboring `CLPTM1L` off-target spillover (`mean −0.002`).
- **`H3a-2` — Cellular-State Amplification of `TERT C228T` in Lethal ATC:** Even though **identical reference DNA** and the **identical single-base `G>A` edit** are scored in every patient (with `TERT` masked to `0` UMIs in `adata.X`), the predicted promoter chromatin activation from `TERT C228T` **intensifies significantly along clinical progression**:
  - **Normal (`n = 5`):** `SC_ATAC = +0.603` (`TERT SC_EXPR = +0.226`)
  - **PTC (`n = 6`):** `SC_ATAC = +0.646` (`TERT SC_EXPR = +0.178`)
  - **Lethal ATC (`n = 8`):** **`SC_ATAC = +0.751`** (`ATC09 +0.859`, `ATC13 +0.812`, `ATC11 +0.809`, `ATC10 +0.801`; **`TERT SC_EXPR = +0.325`**, peaking at `ATC13 +0.452`)
  - **Fibroblast (`n = 4`):** `SC_ATAC = +0.544` (`TERT SC_EXPR = +0.212`)
  - **Statistics (`N = 19`):** `SC_ATAC` stage **`Spearman ρ = +0.708 (p = 0.00070)`**, `MW ATC vs Normal p = 0.0062`; `TERT SC_EXPR` stage **`ρ = +0.491 (p = 0.0326)`** (`MW ATC vs Normal p = 0.065`; `Epi vs Fib p = 0.138` n.s.).
  - Alongside this, wild-type strictly masked `TERT SC_EXPR` tracked progression at **`ρ = +0.927 (p = 1.21 × 10⁻⁸)`** and unseen empirical `TERT` RNA (`0.0` in Normal/PTC/Fib → `0.21` in ATC) at **`ρ = +0.485 (p = 0.0355)`** (whereas WT `TERT` promoter `SC_ATAC` alone was flat/negative at `ρ = −0.25`, highlighting how mutant `C228T` vs WT `TERT` chromatin behave distinctly).

### 4.2 Aim 3b (`H3b`): `AlphaGenome Atlas` Unbiased Promoter Saturation Scan (`UBERON:0002046`, Human Thyroid)
Querying the precomputed 9-billion-variant **AlphaGenome Atlas** across **every single possible base substitution (`N = 1,503` SNVs)** within `TSS ± 250 bp` of `TERT` (`chr5:1294836-1295337`) in human thyroid (`UBERON:0002046`; [`STUDY2_aim3b_atlas_tert_saturation.csv`](./STUDY2_aim3b_atlas_tert_saturation.csv)):
- **`TERT C250T` (`chr5:1295135:G>A`, `-49 bp` from TSS):** **`#1 out of 1,503 SNVs` (`100.00th percentile`)** for thyroid `ATAC` (`+1.4652`), **`#3/1,503` (`99.87th %ile`)** for thyroid `TERT RNA_SEQ` (`+0.7066`), `AVI_SCORE = 0.772`.
- **`TERT C228T` (`chr5:1295113:G>A`, `-27 bp` from TSS):** **`#3 out of 1,503 SNVs` (`99.87th percentile`)** for thyroid `ATAC` (`+0.9710`), **`#10/1,503` (`99.40th %ile`)** for thyroid `TERT RNA_SEQ` (`+0.4400`), `AVI_SCORE = 0.646`.
- **`H3b` Verdict:** **DECISIVE PASS** (both clinical hotspots exceed the pre-registered `≥ 99.0th` percentile benchmark, placing `#1` and `#3` out of `1,503` unbiased mutations!).
- **Hypothesis-generating exploratory Atlas scans (`SLC5A5`, `FOXE1`, `GPNMB`, [`STUDY2_aim3b_atlas_top_promoter_hits.csv`](./STUDY2_aim3b_atlas_top_promoter_hits.csv)):**
  - `SLC5A5`: top thyroid chromatin-opening SNVs cluster at `+32..+36 bp` (`chr19:17871974:C>G`, `ATAC +2.34, RNA_SEQ +0.63, AVI 1.26`) and `-29 bp` (`chr19:17871910:G>A`, `RNA_SEQ +1.46, #1/1503` for `RNA_SEQ`).
  - `FOXE1`: top thyroid loss-of-function core-promoter cluster sits squarely in the canonical TATA/core-promoter element `-24..-27 bp` (`chr9:97853202:A>T`, `ATAC −1.34, RNA_SEQ −1.08, AVI 1.42`; `chr9:97853201:A>C`, `RNA_SEQ −1.19`).
  - `GPNMB`: strongest thyroid promoter-opening variant at `+94 bp` (`chr7:23236061:G>A`, `ATAC +2.80, AVI 1.01`) and chromatin-closing cluster at `+158..+164 bp` (`chr7:23236127:A>G`, `ATAC −1.94`). *(All exploratory — unvalidated computational candidates.)*

---

## 5. Deviations Log & Limitations

- **Technical normalization (zero change to cohort, hypotheses, or statistics):** In `GSM5814592_ATC18_UMI.txt.gz` (used solely for the `ATC18T_Fib` negative control), raw column barcodes carried the prefix `ATC18_` while `GSE193581_celltype_annotation.txt.gz` used `ATC18T_`. Normalizing `ATC18_` → `ATC18T_` matched `4,417/4,417` (`100.0%`) barcodes. All 19 primary patients matched `100.0%` directly without modification.
- **Limitations:**
  1. `GSE193581` has `N = 19` independent primary patients (`5 Normal, 6 PTC, 8 ATC`), no measured `scATAC-seq`, and no DNA genotyping of somatic `TERT` mutations; all chromatin outputs are zero-shot computational predictions validated indirectly via strict 13-gene masking against unseen empirical RNA and via Atlas saturation benchmarking.
  2. `SLC5A5 (NIS)` core-promoter `SC_ATAC` inverted relative to empirical RNA (`ρ = −0.553`), demonstrating that locus-level inspection remains mandatory even when a composite chromatin score reaches `ρ = −0.924`.
  3. High `GPNMB` and `ICAM1` expression in thyroid fibroblasts cautions against assuming tumor-exclusive targeting without stromal safety testing.
  4. Zero wet-lab validation and zero clinical/treatment claims.
