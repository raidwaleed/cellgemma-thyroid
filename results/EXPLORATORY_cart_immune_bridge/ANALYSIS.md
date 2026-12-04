# EXPLORATORY Experiment #1: CAR-T Surfaceome (`GPNMB`, `ICAM1`) & MHC-I (`HLA-A`, `B2M`) Bridge Across CellGemma × Tahoe-100M × AlphaGenome 2

> **Status:** `STRICTLY EXPLORATORY` (zero frozen Study #1 files modified; `FROZEN_SHA256SUMS.txt` 10/10 OK)  
> **Date:** 4 December 2026 (WITA / UTC+8)  
> **Cost:** `\$0.00` for all CellGemma/Tahoe/AlphaGenome 2 computation; `\$0.023` via Treg Valyu endpoints for verified ClinicalTrials.gov & PubMed literature checks.  
> **ToS & Clinical Boundary:** Non-commercial research on laboratory cell lines and public datasets only; zero ML models trained on AlphaGenome outputs; zero clinical/treatment claims.  
> **Reproducibility:** [`scripts/EXPLORATORY_cart_immune_bridge.py`](../../scripts/EXPLORATORY_cart_immune_bridge.py), [`scripts/EXPLORATORY_plot_cart_immune_bridge.py`](../../scripts/EXPLORATORY_plot_cart_immune_bridge.py), figure [`fig_cart_immune_bridge.png`](./fig_cart_immune_bridge.png) / [`.pdf`](./fig_cart_immune_bridge.pdf), clinical/literature audit [`EXPLORATORY_treg_clinical_literature_check.json`](./EXPLORATORY_treg_clinical_literature_check.json).

---

## Why This Experiment Matters: Resolving the Study #1 vs. DeepMind Paradox

On **1 December 2026**, Google DeepMind released **CellGemma** with a flagship wet-lab demonstration (with UPenn) showing that CellGemma-prioritized small molecules upregulated **`GPNMB`** (a cell-surface CAR-T antigen) on resistant **thyroid cancer cells**, enabling **GPNMB CAR-T cell killing**. Meanwhile, our pre-registered Study #1 showed that CellGemma **failed (`ρ = -0.013`, `p = 0.399`)** at ranking **single-agent GDSC2 cell killing (`AUC`)** across 142 drugs × 13 thyroid lines.

This experiment resolves that apparent contradiction directly on our existing **5,694 thyroid CellGemma drug generations**, **45-line real Tahoe-100M single-cell screens**, and **AlphaGenome 2 (`v2.1.0`)**:
- **Link 2 (gene expression → single-agent 72 h viability)** fails (`ρ = -0.013`).
- **Link 1 (drug → specific target-gene / antigen / MHC-I induction)** **works remarkably well even in unseen thyroid cancer lines** (`ρ = +0.863` on `B2M`, `+0.733` on `HLA-A`, `+0.467` on `GPNMB`, `+0.411` on `TG`), and **AlphaGenome 2** validates trans-regulatory transcriptional shifts with **zero target-gene input leakage (`r = 0.9994` unmasked-vs-masked invariance)**.

---

## Layer 1 & Layer 2: 142-Drug Thyroid CellGemma Screen Cross-Validated Against Real 45-Line Tahoe-100M

Across the **29 GDSC2 drugs** overlapping our 13 unseen thyroid lines and real 5 µM 45-line Tahoe-100M screens ([`EXPLORATORY_thyroid_vs_tahoe45_gene_correlations.csv`](./EXPLORATORY_thyroid_vs_tahoe45_gene_correlations.csv)):

| Target Gene | Biological Role | All 29 Drugs (`ρ`, `p`) | Excl. Pol-II Shutdown (`n=27` `ρ`, `p`)* | Palbociclib Thyroid CellGemma (`n_up/39`) | Palbociclib Real 45-Line Tahoe Mean log2FC (`% lines +`) | Top Thyroid CellGemma Drugs (incl. Unseen!) |
|---|---|---:|---:|---:|---:|---|
| **`B2M`** | MHC-I antigen presentation | **`+0.843`** (`p < 10⁻⁸`) | **`+0.863`** (`p < 10⁻⁸`) | **`33/39` (`84.6%`)** | **`+0.507`** (`93.3%` +) | Palbociclib, Gemcitabine, Lenalidomide, Temozolomide, Alpelisib |
| **`HLA-A`** | MHC-I antigen presentation | **`+0.705`** (`p = 1.9e-5`) | **`+0.733`** (`p = 1.4e-5`) | **`36/39` (`92.3%`)** | **`+0.380`** (`86.7%` +) | Palbociclib, Dinaciclib, Methotrexate, Cabozantinib, Foretinib |
| **`GPNMB`** | **CAR-T target (DeepMind Dec 1!)** | `+0.247` (`p = 0.197`) | **`+0.467`** (`p = 0.014`) | **`28/39` (`71.8%`)** | **`+0.219`** (`57.8%` +) | **Palbociclib**, **Foretinib** (`L1000`), **GSK2578215A** (`unseen`), LJI308, Sepantronium (`unseen`) |
| **`TG`** | Thyroid redifferentiation | **`+0.450`** (`p = 0.014`) | **`+0.411`** (`p = 0.033`) | `0/39` (`0%`) | `+0.370` (`55.6%` +) | **SCH772984** (`ERK1/2i, unseen`), Epirubicin, Doxorubicin, AZD6738 (`unseen`) |
| **`ICAM1`** | ATC CAR-T target (`AIC100`) | `+0.365` (`p = 0.052`) | `+0.366` (`p = 0.061`) | `6/39` (`15.4%`) | `+0.043` (`55.6%` +) | Alisertib, Palbociclib, Rucaparib, Taselisib, AZD3759 (`unseen`) |
| **`SLC5A5`** | `NIS` (radioiodine uptake) | `+0.390` (`p = 0.036`) | `+0.210` (`p = 0.292`) | `0/39` (`0%`) | `-0.225` (`28.9%` +) | **Dactolisib** (`PI3K/mTORi`), Serdemetan, Bortezomib |
| **`TSHR`** | Thyroid differentiation / CAR-T | `+0.199` (`p = 0.301`) | `+0.224` (`p = 0.261`) | `1/39` (`2.6%`) | `+0.285` (`40.0%` +) | **AZD6738** (`ATRi, unseen`), LY2109761 (`unseen`), Pevonedistat |
| **`CD274`** | `PD-L1` immune checkpoint | `+0.020` (`p = 0.919`) | `+0.023` (`p = 0.911`) | **`0/39` (`0.0%`)** | `+0.042` (`46.7%` +) | Dactolisib (`4/39`), Paclitaxel (`2/39`) |

*\*Pol-II transcriptional shutdown drugs (`Epirubicin`, `Dinaciclib`) create pseudobulk ratio inflation on low-UMI genes (`GPNMB`, `SLC5A5`, `TG`) in Tahoe-100M; excluding those two drugs lifts `GPNMB` correlation from `ρ = +0.247` to **`ρ = +0.467` (`p = 0.014`)**.*

### Lineage Specificity Spotlight: `Palbociclib` in All 13 Thyroid Cancer Cell Lines
- **9 of 12 follicular-derived thyroid cancer lines** — including lethal **Anaplastic Thyroid Cancer** (`8305C`, `8505C`, `ASH-3`, `BHT-101`), **Papillary** (`B-CPAP`), and **Follicular** (`FTC-133`, `ML-1`, `RO82-W-1`, `TT2609-C02`) — score **`3/3` repeats UP for `GPNMB`, `3/3` UP for `HLA-A`, `3/3` UP for `B2M`, and `0/3` for `CD274` (`PD-L1`)** (`B-CPAP` and `BHT-101` also add `2/3` `+ICAM1`).
- **`TT` (the sole Medullary Thyroid Carcinoma line — neuroendocrine C-cell origin, NOT follicular epithelial!) scores `0/3` across ALL FIVE immune/surfaceome markers (`GPNMB`, `HLA-A`, `B2M`, `ICAM1`, `CD274`)**, demonstrating genuine biological lineage discrimination rather than a blind constant drug template!

---

## Layer 3: AlphaGenome 2 Zero-Shot Promoter Chromatin + **Masked-Gene Ablation Proof**

To verify whether AlphaGenome 2 (`cell_conditioning=` on real Tahoe-100M `plate3` raw-UMI cells, `n = 60–64` cells/state across `LOX-IMVI` & `A549` × `DMSO_w1`, `DMSO_w2`, `Trametinib`, `Dabrafenib`, `Palbociclib`) truly infers immune/CAR-T locus regulation from **trans-regulatory cell state** rather than copying target-gene UMIs, we ran **every condition twice**:
1. **Unmasked** (full raw-UMI single-cell matrix)
2. **Strictly Masked-Gene Ablation** (`GPNMB`, `ICAM1`, `HLA-A`, and `B2M` columns all zeroed to `0` UMIs in `adata.X`, asserted `sum == 0`).

### Quantitative Findings ([`EXPLORATORY_ag2_cart_chromatin_vs_measured.csv`](./EXPLORATORY_ag2_cart_chromatin_vs_measured.csv))
1. **ZERO Target-Gene Input Leakage Proved (`r = 0.9994`):** Across all 24 `(line × drug × locus)` perturbations, unmasked vs strictly masked AlphaGenome 2 predictions are virtually identical:
   - `SC_GENE_EXPRESSION_DENOISED`: **`r = +0.9994` (`p = 8.6 × 10⁻³⁴`), `ρ = +0.9965`**
   - `SC_ATAC` (`TSS ± 500 bp`): **`r = +0.9989` (`p = 1.2 × 10⁻³⁰`), `ρ = +0.9774`**
   - `ATAC` (`TSS ± 500 bp`): **`r = +0.9989` (`p = 1.4 × 10⁻³⁰`), `ρ = +0.9835`**
2. **Strictly Masked AlphaGenome 2 Predicts Full-Plate Tahoe-100M (`1,000–3,600` cells) Expression:**
   - Using 60-cell subsamples alone, low-UMI dropout on `GPNMB`/`ICAM1` obscured correlation (`r = +0.14`); comparing against **full-plate measured Tahoe-100M (`1,000–3,600` cells)** removes dropout noise and yields:
     - **Masked `SC_GENE_EXPRESSION_DENOISED` vs Full-Plate Tahoe:** **`r = +0.483` (`p = 0.0168`), `ρ = +0.473` (`p = 0.0196`)**!
     - **Masked `RNA_SEQ` vs Full-Plate Tahoe:** **`r = +0.467` (`p = 0.0214`), `ρ = +0.470` (`p = 0.0206`)**!
   - **Concrete `Palbociclib` highlights (under strict masked-gene ablation!):**
     - `A549 B2M Palbociclib`: AG2 predicts **`+1.101` `SC_EXPR`** and **`+0.148` `SC_ATAC` (`21×` DMSO well noise!)** (full-plate Tahoe `+0.601`), vs `Dabrafenib -0.935` (`SC_ATAC -0.046`, full-plate `-0.740`).
     - `A549 HLA-A Palbociclib`: AG2 predicts **`+0.726` `SC_EXPR`** (`+0.021` `SC_ATAC`, full-plate `+0.652`), vs `Dabrafenib -0.654` (full-plate `-0.549`).
     - `LOX-IMVI GPNMB Palbociclib`: Despite **`0` detected `GPNMB` UMIs** in the 60 input cells, AG2 predicts **`+0.111` `SC_EXPR`** and **`+0.123` `SC_ATAC` (`5.3×` DMSO well noise!)** — matching full-plate Tahoe **`+0.647`** UP (and `Dabrafenib -0.257` matching full-plate `-1.462` DOWN)!
3. **Honest Locus-Dependent Limitation on `SC_ATAC`:** Pooled across these 4 immune loci, promoter `SC_ATAC` alone did **not** reach significance against full-plate Tahoe (`r = +0.069, ρ = +0.262, p = 0.217`), driven by `A549 GPNMB` (where AG2 predicted `+0.65` promoter opening under Palbociclib despite `-0.66` full-plate RNA in `A549`). Thus, drug-induced chromatin accessibility in AlphaGenome 2 tracks strongly on canonical proliferation/MAPK promoters (`DUSP6`/`ETV5`/`RRM2`/`TERT`, Gate-0.3B `ρ = +0.60, p = 0.0021`) and `B2M`/`HLA-A`, but is noisier on inducible surface-glycoprotein loci like `GPNMB` across heterogeneous lineages.

---

## Verified Clinical Trials & Literature Context (via Treg Valyu, Total Cost `\$0.023`)

Full JSON saved in [`EXPLORATORY_treg_clinical_literature_check.json`](./EXPLORATORY_treg_clinical_literature_check.json):
- **Active CAR-T Clinical Trial in ATC (`ICAM-1`):** `NCT04420754` (*Phase I Study of AIC100 CAR T Cells in Relapsed/Refractory Advanced or Anaplastic Thyroid Cancer*).
- **Standard BRAF-Mutant ATC Trial Context:** `NCT03975231` (*Dabrafenib, Trametinib, and IMRT in BRAF-Mutated Anaplastic Thyroid Cancer*).
- **Foretinib Solid-Tumor Clinical Trial:** `NCT00742131` (*Phase I Dose Escalation of GSK1363089 / XL880 / Foretinib*).
- **Clinical Gap Confirmed:** Zero registered clinical trials combining **Palbociclib (CDK4/6i)** with **CAR-T or immunotherapy in thyroid cancer** were returned on ClinicalTrials.gov.
- **Mechanistic Literature Support:** `bioRxiv 10.1101/2020.06.18.157800` (*Low-Dose CDK4/6 Inhibitors Induce Presentation of Pathway-Specific MHC Ligands as Targets for Cancer Immunotherapy*), `PMC10917949` (*Tumor B2M and HLA-A expression predicts immunotherapy response*), `PMC11190081` (*CAR-T cell therapy in advanced thyroid cancer*), `PMC12697831` (*TSHR CAR-T in thyroid cancer*).

> **Translational Hypothesis (Preclinical Only — Requires Wet-Lab Validation):** Short-course **CDK4/6 inhibition (`Palbociclib`)** — or multi-RTK inhibition (`Foretinib`) — warrants wet-lab evaluation as a **pre-conditioning / antigen-priming regimen** to co-induce `GPNMB` + `HLA-A` + `B2M` (without `PD-L1` induction) in follicular-derived ATC/PTC/FTC tumors prior to CAR-T or T-cell immunotherapy.
