# Pre-Registration — Study #2: Zero-Shot Chromatin & Regulatory Modeling of Human Thyroid Cancer Dedifferentiation (`GSE193581`) with Google DeepMind AlphaGenome 2 & Atlas

- **Document status:** LOCKED PRE-REGISTRATION (written and SHA-256 hashed **before** downloading `GSE193581_RAW.tar` raw UMI counts or executing any Study #2 AlphaGenome 2 / AlphaGenome Atlas API call).
- **Date locked:** 5 December 2026 (WITA, UTC+8) / 4 December 2026 (UTC).
- **Owner:** Raidh Shaaz Waleed (`raidwaleed/cellgemma-thyroid`).
- **Companion hash file:** `notes/STUDY2_PREREG_SHA256.txt` (kept strictly separate from Study #1's frozen `FROZEN_SHA256SUMS.txt`, which remains 100% untouched).
- **Budget & compliance:** `$0.00` CPU-only using the free non-commercial AlphaGenome 2 (`alphagenome==2.1.0`) and AlphaGenome Atlas APIs plus public NCBI GEO data (`GSE193581`). Strictly non-commercial basic research; **zero machine-learning models trained on AlphaGenome outputs** (purely parameter-free geometry, rank/linear correlations, and nonparametric statistical tests); **zero clinical, diagnostic, or treatment claims**.

---

## 1. Scientific Motivation & Link to Study #1

Study #1 (`notes/PREREGISTRATION.md`, `notes/PAPER_DRAFT.md`) demonstrated across 142 GDSC2 drugs and 13 thyroid cancer cell lines (`5,694` CellGemma generations) plus 45 real Tahoe-100M lines that:
1. Bulk-RNA cell-line inputs (`DepMap 26Q3` TPM) suffer a severe domain shift relative to real single-cell RNA-seq (`scRNA-seq`), replicated directly in AlphaGenome 2 Gate-0 (`results/EXPLORATORY_alphagenome2_gate0/ANALYSIS.md`: `6.35–7.37×` modality cliff on `A549`, injecting fake `+1.04` log2FC `TERT` promoter opening).
2. While 24 h transcriptional responses fail to predict 72 h single-agent cytotoxicity (`Link 2` null across 5 linear/nonlinear model families), single-cell transcriptional state **does** predict gene-level regulatory and surfaceome programs (`Link 1`: `B2M ρ = +0.863`, `HLA-A ρ = +0.733`, `GPNMB ρ = +0.467`), and AlphaGenome 2's `cell_conditioning=` predicts zero-shot promoter chromatin (`SC_ATAC`) even when target genes are completely masked from the input transcriptome (`r = +0.9994` unmasked vs masked in Experiment #1).

**Study #2 moves from immortalized bulk cell lines to real primary human thyroid tumors** using **`GSE193581`** (Lu et al., *Nature Communications* 2023, *"Anaplastic Transformation Model in Thyroid Cancer Revealed by Single Cell Lineage and Fate Analysis"*), which profiles single-cell transcriptomes across the entire clinical malignancy continuum:
- **Normal human thyroid follicular epithelium** (`Normal`),
- **Differentiated Papillary Thyroid Carcinoma** (`PTC`), and
- **Lethal, dedifferentiated Anaplastic Thyroid Carcinoma** (`ATC`),
plus **same-organ human thyroid fibroblasts** as an internal non-epithelial stromal negative control.

Crucially, `GSE193581` measured **only single-cell RNA (`scRNA-seq`)** — it contains **zero measured chromatin accessibility (`scATAC-seq`)** and **zero somatic DNA sequencing**. Study #2 asks whether Google DeepMind's **AlphaGenome 2 (`v2.1.0`)**, conditioned solely on a patient's masked single-cell transcriptome (with all 13 target genes strictly zeroed out to prevent input leakage), can infer **zero-shot, 1-bp-resolution DNA promoter chromatin states** across human normal-to-anaplastic progression, characterize the chromatin druggability of CAR-T/MHC-I loci (`GPNMB`, `ICAM1`, `HLA-A`, `B2M`, `CD274`) in real human ATC, and quantify patient-conditioned `TERT C228T` somatic promoter activation alongside an unbiased **AlphaGenome Atlas** promoter saturation scan.

---

## 2. Blinding & Inclusion Criteria (Locked Pre-Download)

Prior to writing this document, **only** the public cell-type metadata file `GSE193581_celltype_annotation.txt.gz` (`71,831` cell barcodes × author-assigned cell type, containing zero gene expression counts) was inspected to verify sample sizes and enforce AlphaGenome 2's recommended minimum conditioning cell count (`≥ 16` cells). `GSE193581_RAW.tar` (`188.9 MB`) has **not** been downloaded, unpacked, or inspected.

### 2.1 Locked Patient Inclusion Rule
Include every independent patient sample in `GSE193581_celltype_annotation.txt.gz` with **`n ≥ 20` annotated cells** of the primary follicular/tumor lineage (`Epithelial cell` for `NORM*`; `Malignant cell` for `PTC*` and `ATC*`):

| Cohort Group | Ordinal `stage_code` | Locked Patients (`n` target cells) | `N` Patients | Excluded Pre-Download (Reason) |
|---|---|---|---:|---|
| **Normal Follicular (`Normal`)** | `0` | `NORM03` (168), `NORM07` (165), `NORM18` (127), `NORM19` (297), `NORM20` (29) | **5** | `NORM21` (9 cells < 20) |
| **Papillary (`PTC`)** | `1` | `PTC01` (3,630), `PTC03` (160), `PTC04` (1,601), `PTC05` (760), `PTC06` (457), `PTC07` (2,696) | **6** | `PTC02` (0 Malignant cells) |
| **Anaplastic (`ATC`)** | `2` | `ATC08` (235), `ATC09` (933), `ATC10` (70), `ATC11` (200), `ATC12` (1,395), `ATC13` (3,824), `ATC14` (23), `ATC15` (56) | **8** | `ATC17` (9 cells < 20), `ATC18T` (0 Malignant cells) |
| **Primary Progression Total** | `0, 1, 2` | All 19 independent patient samples above *(includes 2 matched normal–tumor pairs: `NORM03/PTC03`, `NORM07/PTC07`)* | **19** | — |
| **Same-Organ Stromal Negative Controls (`Fibroblast`)** | `control` | `ATC09` (426), `ATC13` (134), `PTC01` (126), `ATC18T` (122) — all samples with `n ≥ 100` `Fibroblast` cells | **4** | — |
| **Bulk ATC Cell-Line Modality Controls (`DepMap 26Q3`)** | `bulk_ctrl` | `8505C`, `8305C`, `BHT-101`, `CAL-62` (`32` multinomial pseudocells each at `2,000` UMI and `50,000` UMI, `seed = 42`, identical to Gate-0) | **4 lines × 2 depths = 8** | — |

### 2.2 Subsampling, Gene Mapping, and Zero-Leakage Masking Protocol
1. **Gene-ID mapping:** Map raw integer UMI gene symbols in each patient's `GSM*_UMI.txt.gz` to canonical GRCh38 Ensembl gene IDs (`ENSG...`) using the verified Tahoe-100M/GRCh38 `gene_metadata.parquet` table (`62,710` genes), supplemented by Ensembl-verified fallback mapping for any exact symbol alias among the 13 panel genes. Preserve raw non-negative integer UMI counts (`adata.X`).
2. **Cell subsampling caps (deterministic `seed = 42`, without replacement):**
   - `client.encode_cells` (Aim 1): up to `128` cells per patient (`all` cells if `n ≤ 128`); `32` pseudocells per DepMap bulk condition.
   - `cell_conditioning=` in `predict_interval` / `score_variant` (Aims 2 & 3): up to `64` cells per patient (`all` cells if `n ≤ 64`).
3. **Full-patient empirical RNA reference:** Patient-level empirical expression (`CPM` and `log2(CPM + 1)`) for validation against AlphaGenome 2 is computed across **100% of annotated target cells** per patient (avoiding 64-cell dropout noise observed in Experiment #1).
4. **STRICT MASKED-GENE ABLATION (Zero-Leakage Guarantee):** Before passing **any** patient `AnnData` to `cell_conditioning=` in Aims 2 or 3, **all 13 target panel genes** (Table 3) are **strictly zeroed out** (`adata.X[:, target_mask] = 0`). The script asserts `masked_umi_sum == 0` for every conditioned object before every API call. Thus, AlphaGenome 2 **never sees** the patient's measured expression of any of the 13 evaluated genes; every chromatin and expression prediction is strictly zero-shot from genome-wide trans-regulatory context + local 100–500 kb DNA sequence.

---

## 3. Locked Genomic Loci (13 Ensembl-GRCh38-Verified Loci)

All coordinates, strands, Ensembl IDs, and TSS positions were verified via the Ensembl GRCh38 REST API prior to locking. Loci `< 100 kb` use `SEQUENCE_LENGTH_100KB` (`131,072 bp`); loci `> 100 kb` (`TG`, `TPO`, `TSHR`) use `SEQUENCE_LENGTH_500KB` (`524,288 bp`) so both the full gene body and `TSS ± 500 bp` promoter sit cleanly within the sequence window.

| # | Panel | Gene | Ensembl ID | GRCh38 Interval | Strand | TSS (GRCh38) | Length (bp) | AG2 Window |
|---:|---|---|---|---|---:|---:|---:|---|
| 1 | **H2a (TDS)** | `SLC5A5` *(NIS)* | `ENSG00000105641` | `chr19:17871939-17895174` | `+` | `17,871,939` | 23,236 | `100KB` |
| 2 | **H2a (TDS)** | `TG` | `ENSG00000042832` | `chr8:132866953-133134903` | `+` | `132,866,953` | 267,951 | `500KB` |
| 3 | **H2a (TDS)** | `TPO` | `ENSG00000115705` | `chr2:1373933-1543711` | `+` | `1,373,933` | 169,779 | `500KB` |
| 4 | **H2a (TDS)** | `TSHR` | `ENSG00000165409` | `chr14:80954989-81146306` | `+` | `80,954,989` | 191,318 | `500KB` |
| 5 | **H2a (TDS)** | `FOXE1` | `ENSG00000178919` | `chr9:97853226-97856717` | `+` | `97,853,226` | 3,492 | `100KB` |
| 6 | **H2a (TDS)** | `NKX2-1` *(TTF-1)* | `ENSG00000136352` | `chr14:36516392-36521149` | `-` | `36,521,149` | 4,758 | `100KB` |
| 7 | **H2a (TDS)** | `PAX8` | `ENSG00000125618` | `chr2:113215997-113279001` | `-` | `113,279,001` | 63,005 | `100KB` |
| 8 | **H2b (CAR-T)** | `GPNMB` | `ENSG00000136235` | `chr7:23235967-23275111` | `+` | `23,235,967` | 39,145 | `100KB` |
| 9 | **H2b (CAR-T)** | `ICAM1` | `ENSG00000090339` | `chr19:10271093-10286617` | `+` | `10,271,093` | 15,525 | `100KB` |
| 10 | **H2b (MHC-I)** | `HLA-A` | `ENSG00000206503` | `chr6:29941260-29949606` | `+` | `29,941,260` | 8,347 | `100KB` |
| 11 | **H2b (MHC-I)** | `B2M` | `ENSG00000166710` | `chr15:44711253-44718851` | `+` | `44,711,253` | 7,599 | `100KB` |
| 12 | **H2b (Checkpoint)** | `CD274` *(PD-L1)* | `ENSG00000120217` | `chr9:5450503-5470566` | `+` | `5,450,503` | 20,064 | `100KB` |
| 13 | **H3 (Driver)** | `TERT` | `ENSG00000164362` | `chr5:1253147-1295086` | `-` | `1,295,086` | 41,940 | `100KB` |

For every `predict_interval` call, we extract:
- `ag2_sc_atac_prom_mean`: mean 1-bp `SC_ATAC` across `TSS ± 500 bp` (averaged across all 5 `SC_ATAC` tracks) — **primary chromatin readout**;
- `ag2_atac_prom_mean`: mean 1-bp bulk `ATAC` across `TSS ± 500 bp`;
- `ag2_sc_expr_denoised`: strand-matched `SC_GENE_EXPRESSION_DENOISED` for the target gene;
- `ag2_rna_seq_body`: mean strand-matched 1-bp `RNA_SEQ` across the gene body.

---

## 4. Pre-Registered Hypotheses & Exact Statistical Decision Rules

### Aim 1 — H1: Embedding Validity & Bulk-to-Primary-Tumor Modality Cliff (`client.encode_cells`)
All patient embeddings are summarized at the **patient centroid** level (`1` vector per patient, preventing pseudoreplication from unequal cell counts).
- **H1a (Lineage Separation):** Patient-level Euclidean centroid distance between thyroid `Epithelial/Malignant` (`N = 19`) and same-organ `Fibroblast` (`N = 4`) passes a `10,000`-permutation label test at **`p < 0.01`**.
- **H1b (Clinical Progression Shift):** Patient-level Euclidean centroid distance between `ATC (n = 8)` and `Normal (n = 5)` passes a `10,000`-permutation label test at **`p < 0.05`**.
- **H1c (Primary-Tumor Modality Cliff):** Mean Euclidean centroid distance from DepMap 26Q3 bulk ATC pseudocells (`4` ATC lines × `2k`/`50k` UMI) to real human `ATC` patient single-cell centroids (`n = 8`) **exceeds** the biological centroid distance between real `Normal (n = 5)` and real `ATC (n = 8)` human patients (`d(Bulk_ATC, Patient_ATC) > d(Patient_Normal, Patient_ATC)`).

### Aim 2 — H2a (PRIMARY CONFIRMATORY ENDPOINT): Strictly Masked Chromatin Shutdown of Thyroid Differentiation Across `Normal → PTC → ATC`
- **Composite score construction:** For each of the 7 TDS loci (`SLC5A5`, `TG`, `TPO`, `TSHR`, `FOXE1`, `NKX2-1`, `PAX8`), transform `x_{p,g} = log2(ag2_sc_atac_prom_mean_{p,g} + 1e-4)` across the `N = 19` primary patients, z-score each gene across the 19 patients (`z_{p,g}`), and define each patient's **Masked TDS Promoter Chromatin Score** as `TDS_SC_ATAC_Z_p = mean_{g in 7 TDS}(z_{p,g})`.
- **Primary decision rule (BOTH criteria required for H2a PASS):**
  1. One-sided Spearman rank correlation between `TDS_SC_ATAC_Z` and ordinal progression `stage_code` (`Normal = 0, PTC = 1, ATC = 2`) across `N = 19` independent patients: **`ρ < 0` AND `p < 0.05`**; **AND**
  2. One-sided Mann-Whitney U test comparing `ATC (n = 8)` vs `Normal (n = 5)` (`H1: ATC < Normal`): **`p < 0.05`**.
- **Pre-registered companion checks (non-gating, reported transparently):**
  - *Stromal lineage specificity:* One-sided Mann-Whitney U confirming `Normal` epithelial `TDS_SC_ATAC_Z > Fibroblast (n = 4)` (using the same 19-patient mean/SD standardization).
  - *Per-gene decomposition:* One-sided Spearman (`stage_code`) and Mann-Whitney (`ATC < Normal`) for each of the 7 TDS loci individually, Holm-Bonferroni corrected across 7 genes.
  - *Zero-shot empirical RNA validation:* Across `N = 19` patients, Spearman correlation between **strictly masked** `ag2_sc_atac_prom_mean` (and masked `ag2_sc_expr_denoised`) and unseen full-patient empirical `log2(CPM + 1)` for each gene and for the composite TDS score.
  - *Within-patient paired check:* Direction of `TDS_SC_ATAC_Z` change in both matched pairs (`NORM03 → PTC03` and `NORM07 → PTC07`).

### Aim 2B — H2b (Secondary): Strictly Masked CAR-T Surfaceome & MHC-I Chromatin Landscape in Real Human ATC
Across the same `N = 19` primary patients + `4` Fibroblast negative controls (strictly 13-gene-masked):
- **H2b-1 (CAR-T Target Accessibility & Stromal Safety):** Compare `GPNMB` and `ICAM1` promoter `SC_ATAC`, masked `SC_GENE_EXPRESSION_DENOISED`, and full-patient empirical RNA across `Normal (5)`, `PTC (6)`, `ATC (8)`, and `Fibroblast (4)` (two-sided Mann-Whitney U `ATC vs Normal` and `ATC vs Fibroblast`, Holm-Bonferroni across the 5 H2b loci). Specifically evaluate whether `GPNMB` and `ICAM1` stay chromatin-open/elevated in ATC (unlike the collapsed TDS genes) and whether `Fibroblast` stroma poses an on-target/off-tumor chromatin liability.
- **H2b-2 (MHC-I & PD-L1 Inter-Patient Heterogeneity):** Quantify `HLA-A`, `B2M`, and `CD274` (`PD-L1`) promoter chromatin and empirical RNA across `Normal → PTC → ATC`, reporting per-patient distributions across all 8 ATC tumors to test whether MHC-I chromatin suppression is uniform or patient-specific.

### Aim 3 — H3: Patient-Conditioned `TERT C228T` Activation & `AlphaGenome Atlas` Promoter Saturation Scan
- **H3a (Patient-Conditioned `TERT C228T` Across Progression):** Score `chr5:1295113:G>A` (`TERT C228T`, `SEQUENCE_LENGTH_100KB`, strictly 13-gene-masked `adata.X`) using `SC_GENE_EXPRESSION_DENOISED`, `RNA_SEQ`, `SC_ATAC`, and `ATAC` across all `19` primary patients + `4` Fibroblasts, alongside WT `TERT` promoter `SC_ATAC` (`TSS ± 500 bp`).
  - *H3a-1 (Consistent Activation):* One-sided Wilcoxon signed-rank test that `TERT C228T` `SC_ATAC` effect is `> 0` across the `N = 19` primary patients (`p < 0.05`).
  - *H3a-2 (Progression / Lineage Modulation):* Two-sided Spearman correlation of `TERT C228T` `SC_ATAC` (and `TERT` `SC_GENE_EXPRESSION_DENOISED`) effect with `stage_code` across `N = 19` patients, plus two-sided Mann-Whitney `ATC vs Normal` and `Epithelial/Malignant vs Fibroblast`. (Both a stage-invariant positive effect and a stage-modulated effect are biologically informative and will be reported plainly.)
- **H3b (`AlphaGenome Atlas` Unbiased Promoter Saturation Scan):** Query the precomputed 9-billion-variant **AlphaGenome Atlas** (`alphagenome.atlas`) across every possible single-nucleotide substitution (`3 × 501 ≈ 1,503` SNVs per promoter) within `TSS ± 250 bp` of `TERT` (`chr5:1294836-1295336`) using scorers `ATAC`, `RNA_SEQ`, `CHIP_HISTONE`, `DNASE` filtered to human thyroid (`UBERON:0002046`) plus `AVI_SCORE`.
  - *Pre-registered Atlas Benchmark (PASS rule):* Both canonical clinical thyroid cancer mutations **`TERT C228T` (`chr5:1295113:G>A`)** and **`TERT C250T` (`chr5:1295135:G>A`)** rank at or above the **99th percentile (`≥ 99.0%`, top 1%)** of all ~1,503 possible single-base substitutions in the 500 bp `TERT` core promoter for human thyroid (`UBERON:0002046`) `ATAC` (and `RNA_SEQ` on `TERT` reported alongside).
  - *Hypothesis-generating companion Atlas scans (explicitly exploratory):* Run the identical `TSS ± 250 bp` thyroid (`UBERON:0002046`) saturation scan on `SLC5A5`, `FOXE1`, and `GPNMB` to catalog top predicted cis-regulatory variants for future follow-up.

---

## 5. Known Limitations & Reporting Commitments

1. **Sample size (`N = 19` independent patients: `5 Normal, 6 PTC, 8 ATC`):** Adequate for large progression effects (e.g., canonical ATC dedifferentiation), underpowered for small-to-moderate inter-stage effects (`|ρ| < 0.45`). All null or borderline results will be reported prominently with exact effect sizes and 95% bootstrap/exact uncertainty where appropriate.
2. **No measured `scATAC-seq` or DNA genotyping in `GSE193581`:** AlphaGenome 2 chromatin predictions (`SC_ATAC`) are validated indirectly via (a) strict zero-leakage masked-gene correlation against unseen empirical RNA, (b) known biology of ATC dedifferentiation and stromal negative controls, and (c) Atlas benchmarking on `TERT C228T/C250T`. They are computational regulatory hypotheses, not measured chromatin assays.
3. **No somatic `TERT` mutation genotypes in `GSE193581`:** `H3a` tests how each patient's *transcriptional cellular state* modulates the predicted cis-regulatory impact of introducing `TERT C228T` into reference GRCh38 DNA — it does not genotype which patients actually carry `C228T`.
4. **No deviations without explicit documentation:** Any unavoidable technical deviation discovered after unpacking `GSE193581_RAW.tar` (e.g., missing gene symbol in the raw matrix or an API schema change) will be logged in a separate dated deviations section in `results/STUDY2_alphagenome2_thyroid_patients/ANALYSIS.md` — this pre-registration file will remain unchanged once hashed.
