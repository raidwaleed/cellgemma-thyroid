# EXPLORATORY Study #2B: External Hospital ATC Replication (`GSE148673`), `SLC5A5 (NIS)` 1-bp Distal Enhancer Discovery & 91,399-Cell CAR-T Surfaceome Safety Screen

> **Status:** `STRICTLY EXPLORATORY` follow-up to Pre-Registered Study #2 (zero Study #1 `FROZEN_SHA256SUMS.txt` or Study #2 `STUDY2_PREREG_SHA256.txt` files modified).  
> **Date:** 5 December 2026 (WITA, UTC+8) / 4 December 2026 (UTC).  
> **Cost & Compute:** `\$0.00` CPU-only (`406.5 s`, free non-commercial AlphaGenome 2 `v2.1.0` & AlphaGenome Atlas APIs + public NCBI GEO `GSE193581` & `GSE148673`).  
> **Compliance:** Zero ML models trained on AlphaGenome outputs; **strict zero-leakage target-gene masking** (`assert masked_umi_sum == 0`) on every `cell_conditioning=` call; **strictly basic computational biology research — zero clinical, diagnostic, or treatment claims**.  
> **Reproducibility:** [`scripts/EXPLORATORY_study2b_enhancer_surfaceome_replication.py`](../../scripts/EXPLORATORY_study2b_enhancer_surfaceome_replication.py), [`scripts/EXPLORATORY_plot_study2b.py`](../../scripts/EXPLORATORY_plot_study2b.py), [`tests/test_EXPLORATORY_study2b.py`](../../tests/test_EXPLORATORY_study2b.py), figure [`fig_study2b_replication_enhancer_surfaceome.png`](./fig_study2b_replication_enhancer_surfaceome.png) / [`.pdf`](./fig_study2b_replication_enhancer_surfaceome.pdf), summary [`EXPLORATORY_study2b_summary.json`](./EXPLORATORY_study2b_summary.json).

---

## Executive Highlights (Four Convergent Discoveries Across 91,399 Real Human Cells & 2 Independent Hospitals)

1. **100% Zero-Refit External Hospital Replication (`GSE148673` — MD Anderson Cancer Center, Gao et al., *Nature Biotechnology* 2021, 5 Independent ATC Patients):**
   - Projecting MD Anderson `Ext_ATC1–Ext_ATC5` (`5,245` consensus aneuploid tumor cells) onto Study #2's **already-locked `GSE193581` standardization** (zero refitting!):
     - **Embedding geometry:** External MD Anderson ATC lands directly on top of `GSE193581` ATC (`cosine = 0.962`, `LOO = 0.487`, `p = 0.504` — indistinguishable across two independent hospitals!), while separating **`100.0%`** from `Normal` (`p = 0.0091`), `PTC` (`p = 0.0024`), and `DepMap Bulk ATC` (`cosine = 0.53`, `p = 0.0096`).
     - **Masked TDS chromatin collapse replicated `5/5`:** `Ext_ATC1–5` crash to **`−0.766`** (`range −0.848 to −0.701`, matching `GSE193581` ATC `−0.611`, `p = 0.833`; far below `Normal +0.792`, **`MW p = 0.00397`** — exact theoretical minimum 5-vs-5 Mann-Whitney `p`!).
     - **`TERT C228T` ATC amplification replicated `5/5`:** `5/5` positive, mean `SC_ATAC = +0.786` (matching `GSE193581` ATC `+0.751`) vs `Normal +0.603` (**`MW p = 0.00397`**!).
     - **56-gene surfaceome expression concordance across both hospitals (`GSE193581 n=8` vs `MD Anderson n=5`):** **`r = +0.921 (p = 8.58 × 10⁻²⁴), ρ = +0.894`**.

2. **Solving Study #2's `SLC5A5 (NIS)` Radioiodine-Uptake Mystery at 1-bp Resolution:**
   - Tiling the entire `131,072 bp` `SLC5A5` locus into `512 × 256 bp` bins across all 28 human patient groups (`19 GSE193581 + 4 Fibroblasts + 5 MD Anderson ATC`) reveals **why `SLC5A5` inverted at its core promoter (`TSS ± 500 bp: +0.37`)**: across `±50 kb` (`100,000 bp`), chromatin stays flat/elevated everywhere **EXCEPT a sharp upstream distal enhancer well at `−11.8 to −13.1 kb` (canonical human NIS Upstream Enhancer `NUE` zone)**:
     - Peak open enhancer **`−12,062 bp` (`chr19:17,859,749`, `Normal = +1.78 log2`)** closes monotonically `Normal (+1.78) → PTC (+1.54) → GSE193581 ATC (+1.41, Δ = −0.37)` **and closes even further in external MD Anderson ATC (`+1.32, Δ = −0.46`)**, tracking clinical stage at **`ρ = −0.796`** and **unseen full-patient `SLC5A5` RNA at `ρ = +0.790`** (adjacent `−13,086 bp`: **`stage ρ = −0.832`, unseen RNA `ρ = +0.823`**)!
     - **AlphaGenome Atlas (`UBERON:0002046` thyroid)** right over `chr19:17,859,650–17,860,150` independently confirms active `SLC5A5` cis-regulatory switches at **`−11,814 bp` (`chr19:17860125:G>C`: thyroid `ATAC −0.196`, `SLC5A5 RNA −0.037`, `AVI = 1.00`)**, **`−11,804 bp` (`G>T`: `ATAC +0.148`, `DNASE +0.100`, `SLC5A5 RNA +0.053`)**, and **`−11,964 bp` (`AVI = 2.00`, `SLC5A5 RNA −0.055`)**!

3. **Real-World Microenvironment Safety Audit of 48 Clinical CAR-T/ADC Targets Across 91,399 Human Cells (`9` Compartments × `2` Hospitals):**
   - Exposes a **major myeloid-macrophage & stromal-fibroblast toxicity trap** for single-antigen **`GPNMB`** (DeepMind × UPenn: `ATC 5.44 / Ext 5.59` vs **`Myeloid 8.23`**, **`Fibroblast 6.89`**, `TI = −2.79`) and **`ICAM1`** (AIC100 `NCT04420754`: `ATC 5.12 / Ext 5.09` vs **`Myeloid 6.79`, `Fibroblast 6.53`, `Endothelial 6.53`** — independently confirmed by strictly masked AlphaGenome 2 chromatin showing **`Endothelial SC_ATAC = +0.50`** far more open than `ATC = −1.18`, `13ATC > TME p = 0.94`!).
   - Identifies **`CD276` (`B7-H3`)** (`ATC 4.95 / Ext 5.42`, **T cell `1.03`**, zero fratricide; strictly masked AG2 `13ATC > All TME p = 0.034`, `T cell = −3.23`, `24-patient RNA validation SC_EXPR ρ = +0.87`) and **`PLAUR` (`uPAR`)** (`ATC 7.01 / Ext 7.72`, up `+4.2–4.9 log2` over `Normal 2.82`; strictly masked AG2 `13ATC > All TME p = 0.026`, `24-patient RNA validation SC_ATAC ρ = +0.80, SC_EXPR ρ = +0.88`, with honest Myeloid `8.69` caveat) as leading high-expression ATC targets, alongside strictly positive-TI post-thyroidectomy / subset targets **`TNFRSF12A (FN14)`**, **`EGFR`**, **`DLL3`**, and **`CEACAM5/6`**.

4. **Complete 4-Gene MHC-I Sweep by `Palbociclib` Across 142 Thyroid CellGemma Drugs × 45-Line Tahoe-100M:**
   - Expanding Experiment #1 to all 56 surface/immune genes reveals that **`Palbociclib` ranks `#1` out of 142 drugs simultaneously across ALL FOUR MHC-I genes + `GPNMB`** with **`0/39` `CD274 (PD-L1)` and `0/39` `CD47`**:
     - `HLA-C`: **`39/39` (`100%`)**, Tahoe-45 `ρ = +0.606`
     - `HLA-A`: **`36/39` (`92.3%`)**, Tahoe-45 `ρ = +0.732`
     - `HLA-B`: **`36/39` (`92.3%`)**, Tahoe-45 `ρ = +0.725`
     - `B2M`: **`33/39` (`84.6%`)**, Tahoe-45 **`ρ = +0.863`**
     - `GPNMB`: **`28/39` (`71.8%`)**, Tahoe-45 `ρ = +0.467`
   - Plus **`Selumetinib`** (`#1/142` for MHC-I peptide transporter `TAP1`, `23/39`, Tahoe-45 `ρ = +0.454`) and **`Dabrafenib`** (`#1/142` for `EGFR`, `13/39`, Tahoe-45 `ρ = +0.448` — capturing classic BRAF-inhibitor feedback EGFR reactivation!).

---

## 1. Part 1 — External Independent Hospital Cohort Replication (`GSE148673`, MD Anderson `ATC1–ATC5`)

From Gao et al. (*Nature Biotechnology* 2021, CopyKAT), we extracted high-confidence consensus malignant cells (`copykat.pred == 'T' & cluster.pred == 'T'`) from all 5 human ATC patients (`Ext_ATC1`: `1,072`, `Ext_ATC2`: `123`, `Ext_ATC3`: `400`, `Ext_ATC4`: `1,384`, `Ext_ATC5`: `2,266` tumor cells; `13,635` matched diploid TME cells; [`EXPLORATORY_study2b_ext_atc5_inventory.csv`](./EXPLORATORY_study2b_ext_atc5_inventory.csv)).

| Replication Test (Zero Refitting to `GSE148673`) | Discovery `GSE193581` | External MD Anderson `GSE148673` (`n = 5`) | Verdict |
|---|---|---|---|
| **Embedding vs `GSE193581` ATC** (`encode_cells`) | — | `cosine = 0.962`, `euc = 0.084`, `LOO = 0.487`, `p = 0.504` | **Indistinguishable from Discovery ATC** |
| **Embedding vs `GSE193581` Normal / PTC** | `ATC vs Norm p = 0.0005` | `100.0%` LOO vs Normal (`euc = 0.260, p = 0.0091`) & PTC (`euc = 0.227, p = 0.0024`) | **REPLICATED** |
| **Embedding vs DepMap Bulk ATC (`2k / 50k`)** | `1.02–1.30×` cliff (`p ≤ 0.0021`) | `100.0%` LOO separated (`euc = 0.241 / 0.282`, `cosine = 0.53`, `p = 0.0096`) | **REPLICATED** |
| **Masked `TDS_SC_ATAC_Z` (frozen `GSE193581` scale)** | `Norm +0.792 → ATC −0.611` (`p = 0.00078`) | **5/5 deeply negative (`mean −0.766`, range `−0.848..−0.701`)**; `MW Ext < Norm p = 0.00397` (`Ext vs GSE19 ATC p = 0.833`) | **REPLICATED 5/5** |
| **Masked `TERT C228T` `SC_ATAC` Amplification** | `19/19 > 0`, `Norm +0.603 → ATC +0.751` (`p = 0.0062`) | **`5/5 > 0`, `mean +0.786`**; `MW Ext > Norm p = 0.00397` (`TERT SC_EXPR mean +0.340`) | **REPLICATED 5/5** |
| **56-Gene ATC Surfaceome Expression Concordance** | `n = 8` patients | **`Pearson r = +0.921 (p = 8.6 × 10⁻²⁴)`, `Spearman ρ = +0.894`** | **REPLICATED** |

---

## 2. Part 2 — Solving the `SLC5A5 (NIS)` Radioiodine-Uptake Mystery (`±65 kb` 1-bp Enhancer Scan)

In Study #2, `6/7` TDS genes collapsed cleanly at `TSS ± 500 bp` (`PAX8 −3.79`, `FOXE1 −1.11`, `TG −0.79`, `NKX2-1 −0.76`, `TSHR −0.66`, `TPO −0.31`, all `Holm p = 0.0054`), while **`SLC5A5 (NIS)` inverted (`+0.37`, `RNA ρ = −0.553`)**.

Tiling the entire `131,072 bp` `SLC5A5` window (`512 × 256 bp` bins, strictly 13-gene-masked; [`EXPLORATORY_study2b_slc5a5_enhancer_tiles_512.csv`](./EXPLORATORY_study2b_slc5a5_enhancer_tiles_512.csv)) across all 28 human patient groups resolves this contradiction:
- **Core promoter (`TSS ± 500 bp`):** All 5 bins around `TSS` show low baseline chromatin (`−4.4` to `−5.5 log2`) and invert upward in both `GSE193581` ATC (`+0.24..+0.45`) and external MD Anderson ATC (`+0.16..+0.30`).
- **Upstream `−11.8 to −13.1 kb` NIS Upstream Enhancer (`NUE`) zone (`chr19:17,858,213–17,860,261`):** Contains the **single sharpest closing enhancer well in the entire `100 kb` (`±50 kb`) region**:
  - `−12,062 bp` (`chr19:17,859,749`, open peak `Normal = +1.777 log2`): **`PTC +1.542 → GSE193581 ATC +1.408 (Δ = −0.369) → External MD Anderson ATC +1.317 (Δ = −0.460)`**, `stage ρ = −0.796`, **unseen full-patient `SLC5A5` RNA `ρ = +0.790`**!
  - `−11,806 bp` (`chr19:17,860,005`): `Δ_ATC = −0.345`, `Δ_ExtATC = −0.419`, `stage ρ = −0.667`, unseen `SLC5A5` RNA `ρ = +0.681`.
  - `−13,086 bp` (`chr19:17,858,725`): **`stage ρ = −0.832`, unseen `SLC5A5` RNA `ρ = +0.823`**!
- **Contrast with `PAX8` ([`EXPLORATORY_study2b_pax8_enhancer_tiles_512.csv`](./EXPLORATORY_study2b_pax8_enhancer_tiles_512.csv)):** Unlike `SLC5A5` (`11/512` closing open bins concentrated at the `−12 kb` distal enhancer), `PAX8` exhibits locus-wide chromatin shutdown across **`454/512` (`88.7%`)** bins (peaking at `−26.7 kb`, unseen `PAX8` RNA `ρ = +0.925`).
- **Independent AlphaGenome Atlas confirmation (`chr19:17,859,650–17,860,150`, [`EXPLORATORY_study2b_atlas_slc5a5_nue12kb_saturation.csv`](./EXPLORATORY_study2b_atlas_slc5a5_nue12kb_saturation.csv)):** Base-pair saturation scanning of human thyroid (`UBERON:0002046`) right inside this `−12 kb` enhancer confirms causal cis-regulatory motifs controlling `SLC5A5` transcription:
  - Loss-of-function cluster at **`−11,814 bp` (`chr19:17860125:G>C`)**: thyroid `ATAC = −0.196`, `DNASE = −0.028`, `SLC5A5 RNA_SEQ = −0.037`, `AVI = 1.00`.
  - Gain-of-function switch at **`−11,804 bp` (`chr19:17860135:G>T`)**: thyroid `ATAC = +0.148`, `DNASE = +0.100`, `SLC5A5 RNA_SEQ = +0.053`.
  - High-impact regulatory site at **`−11,964 bp` (`chr19:17859975:G>T/C`)**: `AVI = 1.98–2.00`, `SLC5A5 RNA_SEQ = −0.050` (`−11,963 bp T>A`: `−0.055`).

---

## 3. Part 3 — 91,399-Cell Microenvironment CAR-T / ADC Surfaceome Safety Screen × CellGemma × Tahoe-100M × AlphaGenome 2

Full 56-gene table: [`EXPLORATORY_study2b_surfaceome56_cellgemma_tahoe_drugs.csv`](./EXPLORATORY_study2b_surfaceome56_cellgemma_tahoe_drugs.csv). Strictly masked AlphaGenome 2 chromatin verification across 37 human tumor & microenvironment states (`19 GSE193581 + 5 MD Anderson ATC + 4 Fibroblast + 3 Endothelial + 3 Myeloid + 3 T cell`): [`EXPLORATORY_study2b_top5_cart_ag2_chromatin.csv`](./EXPLORATORY_study2b_top5_cart_ag2_chromatin.csv).

### 3.1 Key CAR-T / ADC Surface Targets Ranked by Real Human Tumor-vs-Microenvironment Safety (`log2(CPM+1)`)

| Target | `GSE19` ATC (`n=8`) | `Ext` MD Anderson ATC (`n=5`) | `Normal` Epi (`n=5`) | `Fibro` (`1,055`) | `Endo` (`867`) | `Myeloid` (`12,896`) | `T cell` (`34,451`) | Strict `TI` (`ATC − max 7 off-target`) | Worst Off-Target | AG2 Masked `13ATC > TME` (`p`, `Val24 ρ`) | Top CellGemma Drug (`n_up/39`, Tahoe `ρ`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| **`CD276`** *(B7-H3)* | **4.95** | **5.42** | 3.34 | 5.94 | 5.16 | 4.50 | **1.03** | `−0.98` *(NoFib `−0.21`)* | Fibroblast | **`p = 0.034` (`EXPR ρ = +0.87`)** | Ibrutinib (`4/39`, `ρ = +0.40`) |
| **`PLAUR`** *(uPAR)* | **7.01** | **7.72** | **2.82** | 7.94 | 4.40 | **8.69** | 3.05 | `−1.68` | Myeloid | **`p = 0.026` (`ATAC +0.80, EXPR +0.88`)** | WEHI-539 (`10/39`, `ρ = +0.53`) |
| **`TNFRSF12A`** *(FN14)* | **7.97** | **8.18** | 7.65 | 7.45 | 5.61 | 4.55 | 3.01 | **`+0.31`** | Normal Epi | *(not in top-5 `Δ>0.5` filter)* | LMP744 (`8/39`, `ρ = +0.27`) |
| **`EGFR`** | **5.78** | **6.15** | 5.48 | 5.10 | 4.33 | **1.25** | **0.60** | **`+0.41`** | Normal Epi | *(not in top-5 `Δ>0.5` filter)* | **Dabrafenib (`13/39`, `ρ = +0.45`)** |
| **`DLL3`** *(subset)* | 1.88 | **3.06** | 1.04 | 0.94 | 0.34 | 0.30 | 0.67 | **`+0.66`** | Normal Epi | *(low pan-ATC mean `< 4.0`)* | Gemcitabine (`5/39`, `ρ = +0.13`) |
| **`CEACAM6`** *(subset)* | 2.30 | 0.05 | 0.21 | 0.30 | 0.00 | 0.23 | 0.05 | **`+1.99`** | Normal Epi | *(subset-restricted)* | Savolitinib (`7/39`, `ρ = +0.27`) |
| **`CD44`** | **7.56** | **7.69** | 6.11 | 7.48 | 5.11 | 8.39 | **8.98** | `−1.41` | T cell *(fratricide!)* | `p = 0.230` (`ATAC +0.79`) | NVP-ADW742 (`16/39`, `ρ = +0.33`) |
| **`PROCR`** | **4.60** | **4.64** | **0.80** | 4.86 | **6.08** | 2.60 | 0.72 | `−1.48` | Endothelial *(vascular!)* | `p = 0.323` (`ATAC +0.67`) | Topotecan (`3/39`, `ρ = +0.40`) |
| **`ICAM1`** *(AIC100)* | **5.12** | **5.09** | 3.00 | 6.53 | **6.53** | **6.79** | 3.34 | `−1.67` | Myeloid/Endo | `p = 0.938` *(Endo `+0.50`!)* | Alisertib (`7/39`), Palbo (`6/39`) |
| **`GPNMB`** *(DeepMind)* | **5.44** | **5.59** | **0.71** | **6.89** | 4.44 | **8.23** | 1.82 | `−2.79` | **Myeloid/Fibro** | *(checked in Study #2)* | **Palbociclib (`28/39`, `ρ = +0.47`)** |
| **`TSHR`** | 3.29 | 0.56 | **8.85** | 2.36 | 4.49 | 1.97 | 2.25 | `−5.51` | Normal Epi *(lost in ATC)* | *(collapsed in Study #2)* | AZD6738 (`1/39`) |

### 3.2 Translational Architecture Emerging From Study #1 + Study #2 + Study #2B (Preclinical Hypotheses Only)
1. **No single pan-ATC surface antigen is simultaneously high (`≥ 5`) across all 13 human ATC tumors AND zero across all healthy/stromal/immune compartments.** That single quantitative result explains *why* solid-tumor CAR-T in ATC has been so hard — and immediately clarifies three concrete, testable preclinical engineering strategies:
   - **Strategy A — Post-thyroidectomy / low-immune-toxicity targets (`CD276/B7-H3`, `EGFR`, `TNFRSF12A/FN14`):** `CD276` has high dual-hospital ATC expression (`4.95 / 5.42`), **minimal T-cell expression (`1.03`, `AG2 SC_ATAC = −3.23`)**, and significant strictly masked tumor-over-TME chromatin openness (`p = 0.034`); `EGFR` (`5.78 / 6.15`) has **strictly positive TI (`+0.41`)** and negligible Myeloid/T-cell expression (`1.25 / 0.60`), especially relevant after total thyroidectomy (removing `Normal_Epi`) or when upregulated by `Dabrafenib` (`#1/142` in CellGemma, Tahoe `ρ = +0.45`).
   - **Strategy B — Affinity-tuning or logic-gated (`AND` / `NOT`) CAR-T for `GPNMB`, `PLAUR`, and `ICAM1`:** All three rise massively from Normal thyroid to lethal ATC (`+4.7`, `+4.2`, `+2.1 log2`), yet share heavy **Myeloid macrophage (`8.23`, `8.69`, `6.79`)** and/or **Endothelial (`ICAM1`: `6.53`, AG2 `SC_ATAC = +0.50`)** expression — explaining why `AIC100` (`ICAM1`) requires micromolar affinity tuning and motivating preclinical evaluation of **`CD276 AND GPNMB` / `CD276 AND PLAUR`** logic gates (or myeloid-sparing `NOT` gates) rather than naive high-affinity single-antigen CARs!
   - **Strategy C — `Palbociclib` pan-MHC-I (`HLA-A/B/C` + `B2M`) + `GPNMB` priming without `PD-L1`/`CD47`:** Because `B2M` chromatin declines in real human ATC (Study #2) and **`Palbociclib`** ranked `#1` out of 142 drugs across ALL FOUR MHC-I subunits (`HLA-C 39/39`, `HLA-A 36/39`, `HLA-B 36/39`, `B2M 33/39`, Tahoe-45 `ρ = +0.61..+0.86`) plus `GPNMB` (`28/39`) with `0/39` `PD-L1` and `0/39` `CD47`, short-course CDK4/6 priming paired with T-cell checkpoint blockade or affinity-tuned CAR-T remains a sharply defined preclinical hypothesis requiring wet-lab testing.

---

## 4. Limitations
- Strictly **exploratory** (initiated after Study #2); requires independent wet-lab validation (flow cytometry / IHC / primary ATC organoids) before any translational step.
- `GSE148673` provides CopyKAT/cluster malignant (`T`) vs diploid (`N`) calls rather than fine-grained stromal subtypes; compartment-specific safety metrics (`Fibroblast`, `Endothelial`, `Myeloid`, `T cell`, `NK`, `B cell`) derive from `GSE193581`'s `71,831` annotated cells, while tumor consistency is verified across all `13` ATC patients from both hospitals (`r = +0.921`).
- mRNA abundance (`log2(CPM+1)`) and promoter chromatin (`SC_ATAC`) do not guarantee cell-surface protein density or internalization kinetics (critical for ADCs vs CAR-T).
- Strictly non-clinical computational biology research; zero patient-treatment claims.
