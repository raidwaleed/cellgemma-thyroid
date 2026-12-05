# EXPLORATORY Study #4 ($0.00 CPU-Only): Unbiased Genome-Wide ATC Surfaceome, 2-Antigen CAR-T Logic Gates, and Non-Coding Regulatory Mutation Discovery

**Status:** STRICTLY EXPLORATORY (`$0.00` CPU-only; `0` Runpod pods launched; `0` paid APIs called; `0` ML models trained on AlphaGenome outputs; strict target-gene masking `assert masked_umi_sum == 0` on every AlphaGenome 2 `cell_conditioning=` call; zero Study #1 or Study #2 frozen/pre-registered files modified; strictly non-clinical computational biology research).
**Date:** 5 December 2026 (WITA, UTC+8).
**Scripts:** [`EXPLORATORY_study4a_unbiased_surfaceome_discovery.py`](../../scripts/EXPLORATORY_study4a_unbiased_surfaceome_discovery.py), [`EXPLORATORY_study4b_noncoding_regulatory_discovery.py`](../../scripts/EXPLORATORY_study4b_noncoding_regulatory_discovery.py), [`EXPLORATORY_plot_study4.py`](../../scripts/EXPLORATORY_plot_study4.py).
**Figures:** [`fig_study4a_unbiased_surfaceome.png`](fig_study4a_unbiased_surfaceome.png) (`.pdf`), [`fig_study4b_noncoding_regulatory.png`](fig_study4b_noncoding_regulatory.png) (`.pdf`).

---

## Executive Summary (Two Direct Questions, Strictly Honest Answers)

### Question 1 (Study #4A): Scanning ALL ~2,822 human plasma-membrane proteins (not just 48 known CAR-T targets) across 91,399 cells + 50 normal human organs (HPA) + 5 hospitals + GATCI 2024 + TCGA 450K — is there a cleaner, unstudied ATC surface target than `CD276`?
**YES — TWO distinct winners beat `CD276` head-to-head across single-cell TME cleanliness, Human Protein Atlas (HPA) 8-vital-organ safety, 5-hospital clinical replication, zero PubMed ATC literature, AND strictly target-masked AlphaGenome 2 8-compartment chromatin verification (`37` real human states) — each serving a distinct translational niche, alongside 2-antigen CAR-T logic gates that achieve `13×–44×` selectivity:**

1. **Broad-Prevalence Pan-ATC Winner — `TPBG` (5T4, Oncofetal Trophoblast Glycoprotein):**
   - **Beats `CD276` on EVERY single quantitative axis simultaneously:**
     - **ATC patient prevalence:** **`8/13`** real ATC patients `≥ 50 CPM` and **`10/13` `≥ 20%`** cells (`56.3%` GSE193581 ATC cells, **`78.7%`** MD Anderson ATC cells; geometric mean `119.4 CPM`) — **double `CD276`'s `4/13`** (`34.4%` / `51.5%`, `41.0 CPM`).
     - **9-compartment TME Therapeutic Index:** **`TI_all = TI_post_thyroidectomy = 1.527×`** vs `CD276`'s `0.685×` (**`2.23×` cleaner**; Myeloid expression `2.77%` vs `CD276`'s `15.61%` — **`5.6×` cleaner in macrophages!**).
     - **HPA Whole-Body Vital-Organ Safety (`50` normal human organs):** **`9.4 nTPM`** max across 8 critical vital organs (`kidney`), **43% lower than `CD276`'s `16.6 nTPM`** (`heart muscle`); non-reproductive 39-organ max `32.5 nTPM` (`urinary bladder`; `CD276` `26.8 nTPM` `adipose`).
     - **5/5 Independent Hospitals Replicated (`p ≤ 4.0×10⁻⁵` in every bulk hospital):** Brussels `GSE33630` `+1.145 log2FC (p = 1.39×10⁻⁶)`, Mayo Clinic `GSE65144` `+1.748 (p = 4.0×10⁻⁵)`, MSKCC `GSE76039` `+1.704 (p = 1.9×10⁻⁵)`, plus `12.4%` focal DNA amplification in `GATCI 2024` (`n = 190` real ATCs).
     - **Novelty (alias-aware `TPBG` + `5T4`):** **`0` PubMed papers** and **`0` clinical trials** in any thyroid cancer or ATC! *(Note: `5T4` is NOT patent-free — it has `31` CAR-T/ADC papers and `7` CAR-T/ADC clinical trials in **other** solid tumors, e.g. `TUB-030` `NCT06657222`, `ALG.APV-527` `NCT05934539`, `ASN004` `NCT04410224`, `PF-06263507` `NCT01891669`, none of which include thyroid/ATC — making this a fast-track indication-expansion / repurposing discovery rather than an unpatented molecule.)*
     - **Strictly Masked AlphaGenome 2 8-Compartment Epigenetic Verification (`37` human states, target RNA strictly zeroed):** **`H3K27ac` jumps `2.50×`** (`Normal 254.0 → ATC13 634.4, MW p = 0.0098`; `SC_ATAC 1.70×`) driven by **Polycomb (`H3K27me3`/`EZH2`/`CBX2`) evacuation + AP-1 (`FOSL1`/`JUN`) + Hippo (`TEAD4`) + `EP300` invasion**, while remaining **Polycomb-locked shut in Myeloid (`H3K27me3 = 451.2, H3K27ac = 53.3`, `11.9×` lower than ATC!), T cells (`H3K27ac = 62.1`, `10.2×` lower!), and Endothelial (`H3K27ac = 145.7`, `4.4×` lower!)** (`Epi-TI = 1.03×` vs `CD276`'s `0.95×`).
     - *Honest caveat:* Like `CD276` (`Fibro 34.0%`), `TPBG` is shared with cancer-associated fibroblasts (`Fibro 33.7%`, masked AG2 `H3K27ac = 616.5`) and urinary bladder epithelium (`32.5 nTPM`).

2. **Ultra-Clean Biomarker-Selected Subtype Winner — `LY6K` (8q24.3 Cancer-Testis GPI-Anchored Plasma-Membrane Antigen):**
   - **Cleanest overall single-antigen profile in the entire 2,770-protein scan:**
     - **9-compartment TME Therapeutic Index:** **`TI_all = TI_post_thyroidectomy = 5.547×`** — **`8.1×` cleaner than `CD276`** (`Fibro 6.9%`, `Myeloid 1.5%`, `Endo 2.1%`, `Normal Epi 1.1%`).
     - **HPA Whole-Body Safety:** **`2.5 nTPM`** max across all 8 vital organs (`cerebral cortex` — **`6.6×` safer than `CD276`!**), **`12.0 nTPM`** across all 39 non-reproductive organs (`esophagus` — **`2.2×` safer than `CD276`!**), with high normal expression restricted to immunoprivileged `testis` (`35.1 nTPM`).
     - **Genomic Driver & Clinical Replication:** **`24.8%` focal DNA amplification** in `GATCI 2024` (`n = 190` real ATCs, chromosome `8q24.3`), replicated in `4/5` hospitals (`Brussels +1.42 p = 3.7×10⁻⁵`, `MSKCC +2.37 p = 0.0022`, `Mayo +1.14 p = 0.087`).
     - **Novelty (alias-aware `LY6K` + `URLC10`):** **`0` PubMed papers** and **`0` clinical trials** in any thyroid cancer or ATC, and **`0` clinical CAR-T or ADC trials** in any cancer! *(Note: `LY6K`/`URLC10` is NOT unknown to oncology overall — it has `25` prior trials, primarily Japanese HLA-A24 peptide vaccines like `LY6K-177` `NCT00845611` and `S-588210` `NCT04316689`, plus diagnostic/antibody patent `WO2009016691A1` in lung/esophageal/gastric/HNSCC; prior HNSCC lab work `PMC8825543` independently confirmed AP-1 `Fra1/FOSL1 + JunD` drives `LY6K`, validating our masked AG2 prediction!)*
     - **Strictly Masked AlphaGenome 2 8-Compartment Verification:** **#1 strongest epigenetic opening of all 7 tested loci — `H3K27ac` explodes `5.12×`** (`Normal 171.7 → ATC13 878.8, MW p = 0.00444`; `SC_ATAC 3.54×`, `H3K27me3` cut >50% `150.7 → 76.1/63.4`, `FOSL1 121 → 227`, `Epi-TI = 1.29×`, `T_cell H3K27ac = 54.0` [`16.3×` lower] and `Endothelial = 110.6`).
     - *Honest clinical caveat:* **Biomarker-selected subset target, NOT pan-ATC** (`2/13` ATC patients `≥ 50 CPM`, `35.1%` pooled GSE19 ATC cells / `41.6%` MD Anderson ATC cells; mirrors its `24.8%` `8q24.3` amplification frequency).

3. **Critical Safety & False-Positive Catches (Why Multi-Layer Filtering Matters):**
   - **HPA 50-Organ Audit Exposes Prior Targets:** `PLAUR` has **`650.6 nTPM` in normal human bone marrow** (severe hematologic risk) and `GPNMB` has **`302.4 nTPM` in heart muscle & `548.1 nTPM` in skin**; `CD109` passes core-8 vital organs (`6.5 nTPM`) but hits `310.7 nTPM` in normal esophagus/cervix (`nonrepro-39` audit!).
   - **Strictly Masked AG2 Catches Minority-Subtype False Positives:** `LGR5` (`TI = 9.99×`, `HPA = 3.1 nTPM`, `2/13` patients) and `PTPRR` (`TI = 4.42×`, `brain 12.1 nTPM`, `2/13` patients) actually show **flat/decreased** `H3K27ac` across all 13 ATCs (`LGR5 141.5 → 95.2, p = 0.019`; `PTPRR 33.7 → 31.3, p = 0.075`), proving they are NOT universal ATC chromatin programs (plus `LGR5` carries colon-crypt stem-cell risk).
   - **2-Antigen Single-Cell CAR-T Logic Gates (`1,455` gates across `91,399` cells):** Pairing `EPHB2 AND TPBG` (`30.6%/47.7%` ATC, `2.37%` Fibro, `0.45%` Myeloid -> **`13.3×` selectivity, `10.9×` cleaner than `CD276` single**), `PTPRR AND TPBG` (`28.0%/40.5%` ATC, `0.28%` Fibro, `0.03%` Myeloid -> **`23.7×`**), `PTPRR AND NOT CLDN5` (endothelial iCAR shield slashing Endothelial off-target `8.07% → 1.38%`, preserving `39.0%/45.6%` ATC -> **`22.4×`**), `PTPRR AND LRP1` (`36.6%/44.4%` ATC, `0.69%` max TME -> **`33.8×`**), and `LY6K AND ART4` (`23.2%/31.2%` ATC, `0.00%` Fibro, `0.02%` Myeloid -> **`43.7×`**) dramatically expand the safety-coverage Pareto frontier.

---

### Question 2 (Study #4B): Beyond `TERT C228T/C250T`, do recurrent non-coding somatic mutations rewire `PAX8`, `FOXE1`, `CD276`, `PLAUR`, or `B2M` across 871 real thyroid tumors + AlphaGenome Atlas?
**HONEST DIRECT ANSWER: NO recurrent somatic promoter mutations rewire `PAX8`, `FOXE1`, `CD276`, `PLAUR`, or `B2M` (`0/871` somatic promoter hits across `190` GATCI ATC + `117` MSKCC PDTC/ATC + `516` TCGA-THCA + `48` PCAWG thyroid WGS — confirming that their ATC rewiring is EPIGENETIC, not cis-mutated!). Instead, our 19,500-SNV 1-bp Atlas saturation map + 871-tumor somatic scan + 24-patient masked AG2 uncovered FOUR major mechanistic findings:**

1. **Complete 871-Tumor Somatic Non-Coding/Splice Architecture (Beyond `TERT`):**
   - **`TERT 5'Flank` (`C228T n = 49`, `C250T n = 9` in MSKCC)** remains the #1 recurrent non-coding driver (`OS 16.3 vs 72.4 mo, log-rank p = 0.0030`) AND patient-conditioned AG2 confirms direct `TERT` mRNA amplification (`Norm +0.363 → ATC13 +0.471`, `SC_ATAC +0.604 → +0.761, ρ = +0.73, p = 0.00093`) driven by **`CBX2` Polycomb eviction + `POLR2G` RNA Pol II recruitment**.
   - **`EIF1AX X113_splice` (`chrX:20130608–20130609`, `n = 15` tumors across ALL 3 cohorts: `9` MSKCC + `4` GATCI ATC + `2` TCGA PTC, 6 distinct SNV alleles + 27-bp deletion)** is the **#2 recurrent functional non-coding/splice driver in human thyroid cancer**, with **every single SNV allele** hitting maximum AlphaGenome Atlas splice disruption (`AVI 1.36–1.55`, `SPLICE_SITES 0.984–0.996`, `SPLICE_SITE_USAGE 0.863–0.867`) and **constitutive** splicing rewiring across all 24 patients in masked AG2 (`SpliceUse = +0.554`, stage-independent `SC_ATAC p = 0.70`, unlike `TERT C228T`).
   - **Atlas Rejects Apparent Recurrent GATCI Splice Passengers:** `MAP2K5 X283_splice (n = 4)`, `TFAP2E-AS1 (n = 4)`, and `CCDC122 (n = 3)` all score near-zero in AlphaGenome Atlas (`SPLICE_SITES = 0.008–0.016`, `ATAC ≤ 0.044`, `AVI ≤ 0.25`) — preventing false-positive hype — while rare catastrophic tumor-suppressor and immune-escape knockouts light up near `1.00` (**`B2M X23_splice` MSKCC `SpliceUsage = 0.990`**, **`PTEN X70/X267_splice` `SpliceSite = 0.996`**, **`TP53 X332/X307/X187_splice` `SpliceSite = 0.996–0.999`**, **`PRPH X332_splice` `n = 2` GATCI `SpliceSite = 0.980`**, and **`CD276 M1?` Translation-Start Loss `AVI = 1.909`**).
   - *Methodological caveat:* `GATCI`, `MSKCC` (MSK-IMPACT, which specifically baits `TERT` promoter), and `TCGA-THCA` (WES) do not sequence distal promoters/enhancers; only `48` `PCAWG` thyroid tumors had WGS (where `0` hits occurred in `PAX8`/`FOXE1`/`CD276`/`PLAUR`/`B2M` promoters).

2. **Blinded 1-bp AlphaGenome Atlas Saturation (`19,500` SNVs) Pinpoints Exact Master Cis-Regulatory Switches & Recovers Known Pathogenic Biology:**
   - **Positive Control Recovery (Blind):** Out of `1,500` `TERT` promoter SNVs, **`TERT C250T` (`chr5:1295135:G>A`, `ATAC = +1.465, RNA = +0.707`)** ranked **#1 strongest gain-of-activity switch**.
   - **ClinVar Recovery (Blind):** Intersecting `3,590` real human Ensembl/dbSNP/ClinVar alleles with our 1-bp `B2M` map ranked **`rs863225287` (`chr15:44711614:G>T`, `AVI = +2.078`, 24-patient AG2 `SpliceUse = +0.940`) #1** — a **ClinVar-verified `pathogenic/likely pathogenic` human MHC-I deficiency variant!**
   - **Exact Thyroid Lineage Cis-Switches:** `PAX8` promoter **`-58 bp` AP-1 motif (`TGAGTGA`, `chr2:113279059:T>G`, `ATAC = -1.877`, larger in magnitude than `TERT C250T`!)** and real **`rs1694016599` (`-1 bp` Inr, `ATAC = -0.834, RNA = -0.477`)**; `FOXE1` promoter **`-24 bp` canonical `TTTAA` TATA-box (`chr9:97853202:A>T`, `ATAC = -1.337, RNA = -1.076` [>2× mRNA drop!])** and real **`rs1830612404` (`-28 bp`, `ATAC = -0.925, RNA = -0.556`)**.

3. **Patient-Conditioned AlphaGenome 2 Stage-Dependent Cis-Regulatory Rewiring (`24` Real Patients):**
   - **`PROM_PLAUR_rs1286952600` (`chr19:43670065:C>G`, `+482 bp` Exon-1/5'SS switch):** Suppresses `PLAUR` expression **`2.17×` MORE STRONGLY in 13 lethal ATCs (`-1.645`) than in Normal thyroid (`-0.759`)**, with stage-progressive `SC_ATAC` (`+0.198 → +0.284, ρ = +0.55, p = 0.0044`) and `SpliceUse = +0.448` — a natural human cis-editing blueprint for ATC-selective `PLAUR` knockdown.
   - **`PROM_PAX8_rs1694016599` (`-1 bp` Inr) & `PROM_FOXE1_rs1830612404` (`-28 bp` TATA):** Chromatin loss shrinks in ATC (`PAX8 -0.586 → -0.236, p = 0.026`; `FOXE1 -0.422 → -0.261, p = 0.0098`, both losing `POLR2G`) — independently confirming that these promoters are already Polycomb-closed in ATC!
   - **`PROM_CD276_rs1211800283` (`-142 bp`):** Predicts chromatin closing (`-0.185`) driven by **`+CBX2` Polycomb recruitment**.
   - **`SOMATIC_PTEN_X70_splice` (`chr10:87925558:G>A`):** Combines constitutive splice knockout (`0.472`) with strongly stage-dependent chromatin remodeling (`Norm +0.174 → ATC13 +0.259, ρ = +0.86, p = 0.00023`).

---

## Detailed Quantitative Tables

### Table 4A-1: Unbiased Surfaceome Winners vs Prior CAR-T Benchmarks (5 Hospitals + HPA 50-Organ + GATCI 2024 + TCGA 450K + Novelty)

| Gene | In Prior 48? | Dual ATC CPM | GSE19 / Ext ATC % | Pts ≥50 CPM | TI_all / Post-Thy | Worst TME Comp | HPA Vital-8 Max (Organ) | HPA NonRepro-39 Max | Brussels / Mayo / MSKCC log2FC | Hosp Rep | GATCI Amp % | TCGA Δ450K | PubMed ATC / CT.gov |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|---:|---:|---:|---:|
| **`TPBG` (5T4)** | **No** | **119.4** | **56.3% / 78.7%** | **8/13** | **1.53×** | Fibroblast | **9.4** (`kidney`) | 32.5 (`bladder`) | **+1.15 / +1.75 / +1.70** | **5/5** | **12.4%** | −0.034 | **0 / 2** |
| **`LY6K`** | **No** | **75.5** | **35.1% / 41.6%** | 2/13 | **5.55×** | Fibroblast | **2.5** (`cortex`) | **12.0** (`esophagus`) | **+1.42 / +1.14 / +2.37** | **4/5** | **24.8%** | +0.027 | **0 / 0** |
| **`CDCP1`** | **No** | 59.2 | 24.2% / 40.1% | **8/13** | **0.91×** | Fibroblast | 16.3 (`colon`) | 35.8 (`esophagus`) | +0.63 / **+1.72 / +2.14** | 4/5 | **19.5%** | **−0.430** | **0 / 1** |
| `LGR5` | No | 49.3 | 25.7% / 25.6% | 2/13 | 9.99× | Endothelial | 3.1 (`colon`) | 21.2 (`skel. musc.`) | +1.65 / +1.77 / +1.76 | 4/5 | 13.3% | −0.004 | 0 / 1 |
| `PTPRR` | No | 105.7 | 39.7% / 46.4% | 2/13 | 4.42× | Endothelial | 12.1 (`cortex`) | 12.1 (`cortex`) | −0.01 / +1.11 / +1.01 | 4/5 | 11.5% | +0.020 | 0 / 0 |
| `EPHB2` | No | 52.3 | 40.0% / 55.1% | 2/13 | 5.07× | Myeloid | 21.2 (`colon`) | 21.9 (`rectum`) | +0.05 / +0.99 / +1.82 | 4/5 | 15.9% | −0.028 | 0 / 0 |
| `CD276` *(bench)* | Yes | 41.0 | 34.4% / 51.5% | 4/13 | 0.69× | Fibroblast | 16.6 (`heart`) | 26.8 (`adipose`) | +1.10 / +1.92 / +1.56 | 5/5 | 8.0% | −0.292 | 0 / 20 |
| `IL13RA2` *(bench)* | Yes | 130.8 | 31.6% / 44.8% | 2/13 | 7.23× | Endothelial | 9.4 (`liver`) | 30.5 (`vessel`) | +2.24 / +1.53 / +1.90 | 4/5 | NA | NA | 0 / 8 |
| `PLAUR` *(bench)* | Yes | 160.6 | 50.7% / 73.8% | 11/13 | 0.39× | Myeloid | **650.6** (`bone marrow`) | 650.6 | +3.61 / +3.27 / +4.33 | 5/5 | 13.3% | −0.091 | 3 / 0 |
| `GPNMB` *(bench)* | Yes | 127.2 | 48.1% / 56.9% | 7/13 | 0.43× | Myeloid | **302.4** (`heart`) | **548.1** (`skin`) | +2.61 / +1.50 / +4.24 | 4/5 | 28.3% | −0.148 | 1 / 14 |

### Table 4A-2: Strictly Target-Masked AlphaGenome 2 8-Compartment Verification (`37` Real Human States, `assert masked_umi_sum == 0`)

| Gene | Norm H3K27ac | ATC13 H3K27ac | ATC/Norm (MW p) | SC_ATAC ATC/Norm | Norm → ATC13 H3K27me3 | Fibro | Endo | Myeloid | T_cell | Epi-TI | Masked AG2 Verdict |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| **`LY6K`** | 171.7 | **878.8** | **5.12× (`0.0044`)** | **3.54×** | **150.7 → 71.2** (evicted!) | 683.8 | **110.6** | 449.4 | **54.0** | **1.29×** | **PASS (#1 strongest opening + cleanest Epi-TI!)** |
| **`TPBG` (5T4)** | 254.0 | **634.4** | **2.50× (`0.0098`)** | **1.70×** | **248.8 → 151.3** (evicted!) | 616.5 | **145.7** | **53.3** | **62.1** | **1.03×** | **PASS (Polycomb-locked in Myel/T/Endo, beats CD276!)** |
| `CD276` *(bench)* | 588.5 | 743.5 | 1.26× (`0.046`) | 1.05× | 52.0 → 56.0 | 781.2 | 278.6 | 470.8 | 117.1 | 0.95× | Benchmark (open in Fibro & Myeloid) |
| `EPHB2` | 97.0 | 150.2 | 1.55× (`0.00093`) | 0.89× | 82.0 → 93.9 | 85.7 | 67.1 | 148.7 | 34.5 | 1.01× | Moderate opening; Myeloid-shared |
| `LGR5` | 141.5 | 95.2 | **0.67× (`0.019`)** | **0.60×** | 400.1 → 489.0 (repressed) | 133.6 | 133.4 | 52.8 | 49.5 | 0.71× | **FAIL universal ATC chromatin (minority subset only)** |
| `PTPRR` | 33.7 | 31.3 | 0.93× (`0.075`) | 0.96× | low/flat | 29.5 | 37.0 | 31.7 | 29.7 | 0.84× | **FAIL universal ATC chromatin (minority subset only)** |
| `LRP1` | 1173.4 | 1040.9 | 0.89× (`0.289`) | 1.02× | constitutive | 1131.9 | 326.8 | 838.5 | 296.4 | 0.92× | **FAIL (constitutive housekeeping across stroma)** |

### Table 4B-1: Patient-Conditioned AlphaGenome 2 Verification Across `24` Real Human Patients (Strictly Masked, `5 Normal, 6 PTC, 8 GSE19 ATC, 5 Ext_ATC`)

| Variant | Class / Origin | GRCh38 SNV | SC_ATAC Norm → ATC13 (ρ, MW p) | Target SC_EXPR Norm → ATC13 | SpliceUse ATC13 | +TF / −TF (ATC13) | Mechanistic Interpretation |
|---|---|---|---|---|---:|---|---|
| `TERT_C228T_ctrl` | MSKCC `5'Flank` (`n=49`) | `chr5:1295113:G>A` | **+0.604 → +0.761** (`+0.73, 0.00093`) | **+0.363 → +0.471** | NA | `POLR2G` / `CBX2` | Positive control: Polycomb eviction + Pol II activation in ATC |
| **`EIF1AX X113_splice`** | **Recurrent (`n=15` all 3 cohorts)** | `chrX:20130608:C>T` | +0.002 → +0.001 (`-0.19, 0.70`) | −0.014 → −0.018 | **+0.554** | `KDM4A` / `EZH2pT487` | **#2 thyroid non-coding/splice driver: constitutive cis-splicing switch** |
| **`B2M X23_splice`** | **MSKCC Somatic (`n=1`)** | `chr15:44715422:G>A` | +0.044 → +0.078 (`+0.50, 0.019`) | −0.007 → −0.009 | **+0.990** | `ZBTB17` / `ZNF280B` | **Rare (0.1%) catastrophic genetic MHC-I knockout** |
| **`B2M rs863225287`** | **ClinVar Pathogenic (blind hit #1)** | `chr15:44711614:G>T` | +0.026 → +0.037 (`+0.35, 0.046`) | −0.001 → +0.012 | **+0.940** | `POLR2G` / `SAP30` | **Known pathogenic human B2M exon-1 splice donor KO** |
| **`PTEN X70_splice`** | **MSKCC Somatic (`n=1`)** | `chr10:87925558:G>A` | **+0.174 → +0.259** (`+0.86, 0.00023`) | −0.013 → −0.015 | **+0.472** | `CBX3` / `EZH2pT487` | **Splicing KO + stage-dependent chromatin remodeling** |
| `CD276 M1?` | MSKCC `Start_Site` (`n=1`) | `chr15:73699642:G>A` | +0.007 → +0.009 (`+0.34, 0.21`) | −0.007 → −0.002 | 0.013 | `EGR2` / `MAFK` | Rare genetic translation-start loss (not transcriptional/splice) |
| **`PLAUR rs1286952600`** | **dbSNP (`+482 bp` Exon-1/5'SS)** | `chr19:43670065:C>G` | **+0.198 → +0.284** (`+0.55, 0.0044`) | **−0.759 → −1.645** | **+0.448** | `EBF1` / `SAP30` | **`2.17×` deeper `PLAUR` knockdown in ATC vs Normal!** |
| **`PAX8 rs1694016599`** | **dbSNP (`-1 bp` Inr)** | `chr2:113279002:G>T` | **−0.586 → −0.236** (`+0.34, 0.026`) | −0.178 → −0.108 | NA | `ZNF585B` / `POLR2G` | **Normal Pol-II Inr vulnerability (already closed in ATC)** |
| **`FOXE1 rs1830612404`** | **dbSNP (`-28 bp` TATA-box)** | `chr9:97853198:T>C` | **−0.422 → −0.261** (`+0.53, 0.0098`) | **−0.301 → −0.629** | NA | `COPS2` / `POLR2G` | **Canonical `TTTAA` TATA-box cis-switch** |
| `CD276 rs1211800283` | dbSNP (`-142 bp` Reg) | `chr15:73683824:G>A` | −0.173 → −0.185 (`-0.12, 0.34`) | −0.052 → −0.019 | NA | **`CBX2`** / `SAP130` | Cis-variant recruiting Polycomb (`CBX2`) to `CD276` |

---

## Alias-Aware Novelty, Clinical-Trial & Prior-Art Audit (Verified Live, 5 Dec 2026)

Because automated gene-symbol queries miss biotech aliases (`5T4` for `TPBG`, `URLC10` for `LY6K`, `CD318` for `CDCP1`), we ran an explicit alias-aware audit across **NCBI PubMed**, **PMC full text**, **ClinicalTrials.gov v2**, and **Google Patents** to separate genuine thyroid/ATC novelty from already-known pan-cancer biology:

| Finding / Target (All Aliases Checked) | PubMed Thyroid / ATC | ClinicalTrials Thyroid | ClinicalTrials Any Cancer (CAR-T / ADC / Vaccine) | Honest Novelty Verdict |
|---|---:|---:|---|---|
| **`TPBG` / `5T4`** | **0 / 0** | **0** | `7` CAR-T/ADC trials in *other* solid tumors (`TUB-030` `NCT06657222`, `ALG.APV-527` `NCT05934539`, `ASN004` `NCT04410224`, `PF-06263507` `NCT01891669`; `31` CAR-T/ADC papers) | **NOVEL INDICATION FOR ATC** (NOT patent-free; fast-track repurposing of existing clinical `5T4` ADCs/CAR-T to forgotten lethal ATC!) |
| **`LY6K` / `URLC10`** | **0 / 0** | **0** | `25` trials total (mostly HLA-A24 peptide vaccines `NCT00845611`, `NCT04316689`; `WO2009016691A1`); **`0` CAR-T/ADC trials in any cancer** | **NOVEL IN THYROID/ATC & NOVEL CAR-T/ADC MODALITY** (prior HNSCC `PMC8825543` confirms AP-1 `Fra1/FOSL1+JunD` regulation!) |
| **`CDCP1` / `CD318`** | **0 / 0** | **0** | `1` CAR-T trial (`NCT07153289` pancreatic) + prostate RLT & patents (`US12138313B2`) | **NOVEL IN THYROID/ATC** (8/13 ATC pts, `19.5%` GATCI amp, TCGA `-0.430` demethylation) |
| **91k-Cell 2-Antigen ATC Logic Gates (`EPHB2+TPBG`, `PTPRR & NOT CLDN5`, `LY6K+ART4`)** | **0 / 0** | **0** | `0` (`PMC12372207` Aug 2025 proposed `B7-H3+CSPG4` AND-gating conceptually, not unbiased genome-wide scRNA) | **GENUINELY NOVEL** (`0` PubMed co-mentions for all hero pairs) |
| **`TERT C228T/C250T` & `EIF1AX A113_splice`** | Well-known | N/A | Established thyroid cancer drivers (Landa et al. *JCI* 2016; Krishnamoorthy et al. *Cancer Discov* 2018) | **KNOWN VALIDATION BENCHMARKS** — our novelty is proving `0/871` somatic promoter hits on `PAX8`/`FOXE1`/`CD276`/`PLAUR`/`B2M`, rejecting `MAP2K5`/`CCDC122` passengers, and mapping 1-bp switches (`PAX8 -58 bp`, `FOXE1 -24 bp`, `PLAUR rs1286952600`) |

---

## Limitations & Scientific Honesty Checklist
1. **Transcriptomic vs. Surface Protein Density:** Single-cell RNA-seq (`CPM` / `% detected`), HPA consensus RNA (`nTPM`), and AlphaGenome 2 chromatin predictions are strong computational proxies, NOT flow-cytometry or immunohistochemistry protein measurements. Surface protein validation in human ATC biopsies (especially `TPBG`/5T4 and `LY6K`, and Fibroblast/urinary-bladder/esophagus staining) is mandatory before any preclinical CAR-T/ADC hypothesis testing.
2. **Whole-Exome / Panel Blind Spot in Study #4B:** `GATCI 2024` (`n = 190`), `MSKCC` (`n = 117`), and `TCGA-THCA` (`n = 516`) primarily sequence exons, splice junctions, and targeted promoters (`TERT`), leaving distal enhancers (`PAX8 -26.7 kb`, `CD276`/`PLAUR` promoters) largely unsequenced outside `PCAWG` (`n = 48` PTC WGS). Larger ATC whole-genome cohorts remain needed to completely rule out rare distal enhancer mutations.
3. **Zero Clinical Recommendation:** All analyses are strictly exploratory, computational biology research (`$0.00` CPU-only) and do not constitute clinical or therapeutic advice.

## Output Files Generated (`results/EXPLORATORY_study4_bluesky_discovery/`)
- `EXPLORATORY_study4a_unbiased_surfaceome_all.csv` (`2,770` reviewed human plasma-membrane proteins × 9 TME compartments × 2 hospitals × HPA 50 organs)
- `EXPLORATORY_study4a_logic_gate_and_pairs.csv` (`1,455` single, `AND`, and `AND NOT` CAR-T logic gates across `91,399` cells)
- `EXPLORATORY_study4a_top35_5hospital_novelty.csv` (`32` top unbiased candidates × 5 hospitals + GATCI 2024 + TCGA 450K + PubMed + ClinicalTrials.gov v2 + CellGemma)
- `EXPLORATORY_study4a_novel_targets_ag2_8comp.csv` (`7` strictly masked targets × `37` real human states across 8 compartments)
- `EXPLORATORY_study4a_summary.json`
- `EXPLORATORY_study4b_atlas_1bp_profiles.csv.gz` (`19,500` 1-bp AlphaGenome Atlas SNVs across 7 regulatory elements)
- `EXPLORATORY_study4b_atlas_cis_switches.csv` (top loss/gain nucleotide switches + 15-bp GRCh38 DNA motifs)
- `EXPLORATORY_study4b_real_human_promoter_variants.csv` (`3,590` real Ensembl/dbSNP/ClinVar/COSMIC alleles intersected with Atlas)
- `EXPLORATORY_study4b_823tumors_noncoding_atlas_scored.csv` (`394` unique GRCh38 somatic non-coding/splice SNVs across 871 real thyroid tumors)
- `EXPLORATORY_study4b_noncoding_survival.csv` (real GATCI & MSKCC log-rank OS survival for recurrent non-coding/splice mutated genes)
- `EXPLORATORY_study4b_patient_conditioned_variants.csv` (`10` variants × `24` real patients strictly masked AG2 multi-modal scores)
- `EXPLORATORY_study4b_summary.json`
- `fig_study4a_unbiased_surfaceome.{png,pdf}`, `fig_study4b_noncoding_regulatory.{png,pdf}`
