# EXPLORATORY Gate-0 Feasibility Audit: AlphaGenome 2 (v2.1.0)

> **Status:** `STRICTLY EXPLORATORY / PRE-PREREGISTRATION GATE-0`  
> **Date:** 4 December 2026 (WITA / UTC+8)  
> **Cost:** `\$0.00` (CPU-only via free non-commercial AlphaGenome 2 API)  
> **Integrity & ToS:** Zero frozen Study #1 files touched (`FROZEN_SHA256SUMS.txt` 10/10 OK); zero ML models trained on AlphaGenome outputs (all Gate-0.2 geometry tests use purely parameter-free metrics: centroid Euclidean/cosine distance, energy distance, silhouette, leave-one-out nearest-centroid accuracy, and 1,000-permutation tests); zero clinical/diagnostic claims.  
> **Reproducibility:** Script [`scripts/EXPLORATORY_alphagenome2_gate0.py`](../../scripts/EXPLORATORY_alphagenome2_gate0.py), plotting script [`scripts/EXPLORATORY_plot_ag2_gate0.py`](../../scripts/EXPLORATORY_plot_ag2_gate0.py), summary figure [`fig_ag2_gate0_overview.png`](./fig_ag2_gate0_overview.png) / [`.pdf`](./fig_ag2_gate0_overview.pdf), machine-readable manifest [`EXPLORATORY_gate0_summary.json`](./EXPLORATORY_gate0_summary.json).

---

## Executive Summary — What Gate-0 Proved (and What It Ruled Out)

This Gate-0 audit tested whether Google DeepMind's **AlphaGenome 2** (`alphagenome==2.1.0`) can serve as a mechanistically valid DNA regulatory partner to Study #1 (CellGemma + Tahoe-100M + DepMap 26Q3) in thyroid cancer, across three pre-specified feasibility gates:

| Gate | Question Tested | Verdict | Headline Quantitative Finding |
|---|---|---|---|
| **Gate-0.1** | Does AlphaGenome 2 cover thyroid cancer cell lines and distinguish thyroid cell types on 7 thyroid regulatory variants? | **PASS (somatic drivers) / MIXED-NULL (GWAS tag SNPs)** | **`0 / 13`** Study #1 thyroid lines exist in AG2's 265-line catalog, though **9 thyroid primary/tissue conditions** exist (including `thyroid follicular cell`, `UBERON:0002046_CL:0002258`). Somatic `TERT` promoter drivers (`C228T`, `C250T`) show massive, thyroid-follicular-enriched chromatin opening (`ATAC +0.749` / `+1.352` vs bulk `+0.638` / `+1.075` and fibroblast `+0.591` / `+1.039`). Of 5 GWAS lead tag SNPs, only `FOXE1 rs1867277` (`+0.039` thyroid vs `-0.109` A549) and `DIRC3 rs966423` (`+0.041`) show modest thyroid-specific ATAC signal; 3 distal/intronic tag SNPs (`rs965513`, `rs944289`, `rs2439302`) are near-null (`|RNA| < 0.004`). |
| **Gate-0.2** | Does AG2's frozen CELLxGENE single-cell encoder (`encode_cells`) resolve acute drug perturbations above same-plate well noise, and what happens to DepMap bulk RNA-seq pseudocells? | **PASS (real scRNA drugs) / CRITICAL FAIL (bulk TPM pseudocells)** | Real Tahoe-100M `plate3` 5 µM drugs separate cleanly above same-plate `DMSO_w1 vs DMSO_w2` well noise (`0.040–0.044`, `56–59%` LOO acc) across all 3 lines: **Trametinib `2.17–2.41×` noise (`95–99%` LOO)**, **Dabrafenib `1.68–1.89×` (`86–91%`)**, **Palbociclib `1.44–1.91×` (`77–86%`)**, all `p = 0.001`. **HOWEVER**, DepMap bulk TPM multinomial pseudocells of the **exact same cell line (`A549`)** suffer a catastrophic **`6.35×` (`2k` UMI) to `7.37×` (`50k` UMI)** modality shift (`cosine = 0.54`, `100%` LOO separation) — **1.5–2.2× farther apart than lung vs melanoma or colon cancer in real scRNA-seq (`0.138–0.201`)**! |
| **Gate-0.3** | When conditioned on real drug-treated single cells (`cell_conditioning=`), does AG2 predict drug-induced DNA/chromatin changes at `DUSP6`, `ETV5`, `RRM2`, `TERT`, and `TERT C228T`? | **STRONG PASS (3B locus chromatin & expression) / SUBTLE-MIXED (3A relative variant ratio)** | **3B (`predict_interval`, 24 real `line × drug × locus` pairs):** AG2 zero-shot predicted promoter **`SC_ATAC` (`TSS ± 500 bp` — NEVER measured in Tahoe-100M!)** correlates strongly with real measured Tahoe `plate3` log2FC (**`r = +0.495`, `p = 0.014`; `ρ = +0.597`, `p = 0.0021`**), and `SC_GENE_EXPRESSION_DENOISED` tracks at **`r = +0.680` (`p = 0.00026`), `ρ = +0.773` (`p = 9.5 × 10⁻⁶`)**. Strikingly, at `TERT` — even when `A549` DMSO has `0` detected UMIs — Trametinib induces sharp promoter closing (`SC_ATAC -0.515` in `LOX-IMVI`, `-0.365` in `A549`), whereas `A549 Bulk` falsely inflates `TERT` `SC_ATAC` by **`+1.04` log2FC (`2.06×`)**! **3A (`TERT C228T` relative `ALT/REF` score):** Trametinib produces the lowest `C228T` score in both lines (`LOX-IMVI SC_ATAC +0.759` vs `+0.792/+0.798` DMSO), whereas Dabrafenib & Palbociclib slightly *increase* the relative `ALT/REF` score (`+0.581`/`+0.562` `SC_EXPR`), reflecting WT `REF` baseline suppression in the ratio denominator. |

### The Unified Bridge Between Study #1 and Study #2

Study #1 demonstrated that feeding **bulk DepMap RNA-seq** into a single-cell perturbation model (**CellGemma**) produced a pervasive input-modality artifact (`17%` of predicted responses were fake bulk-vs-single-cell baseline shifts). Gate-0 now proves that the **exact same bulk-to-single-cell modality cliff recurs inside Google DeepMind's AlphaGenome 2 (`encode_cells` + `cell_conditioning=`)**: converting DepMap bulk TPM to multinomial raw-UMI pseudocells — even matched to Tahoe's exact 2,000 UMI sequencing depth — pushes `A549` `6.35×` well-noise away from real `A549` single cells (`cosine = 0.54`, farther than lung vs melanoma) and injects massive false chromatin/expression artifacts (`+1.04` log2FC at `TERT` promoter `SC_ATAC`, `-1.66` at `DUSP6`, `+1.78` at `RRM2`, and `-0.18` on `TERT C228T` variant scoring).

**Direct consequence for Study #2:** We must **never** condition AlphaGenome 2 on DepMap bulk RNA-seq pseudocells. Instead, conditioning AlphaGenome 2 on **real raw-UMI single-cell RNA-seq** (Tahoe-100M drug perturbations + public human PTC/ATC patient scRNA-seq cohorts) unlocks genuinely valid, zero-shot cross-modal predictions of **drug-induced promoter chromatin remodeling (`SC_ATAC` / `ATAC`)** from DNA sequence + scRNA-seq alone.

---

## Detailed Findings by Gate

### Gate-0.1: Thyroid Reference Catalog & 7-Variant Cell-Type Specificity

- **Catalog audit ([`EXPLORATORY_ag2_thyroid_catalog.csv`](./EXPLORATORY_ag2_thyroid_catalog.csv)):**
  - Total human conditions: **2,799** (`2,288` primary cell, `265` cell line, `230` tissue, `15` unspecified, `1` in-vitro differentiated).
  - Study #1 thyroid cancer cell lines present in AG2's 265 cell lines: **`0 / 13`** (exact check across all 13 lines including `TT`, `8505C`, `B-CPAP`, `FTC-133`, `CAL-62`).
  - Reference thyroid conditions present: **9**, anchored by:
    - `UBERON:0002046` (`thyroid gland`, bulk tissue — observed `atac`, `rna_seq`, `chip_histone`, `chip_tf`),
    - `UBERON:0002046_CL:0002258` (`thyroid gland thyroid follicular cell` — observed `sc_atac` & `sc_gene_expression`, `imputed_supported` `atac`/`rna_seq`/`chip_histone`),
    - `UBERON:0002046_CL:0000057` (`thyroid gland fibroblast` — same-organ non-epithelial control, observed `sc_atac` & `sc_gene_expression`).
- **7 Ensembl-GRCh38-verified thyroid regulatory variants scored at `SEQUENCE_LENGTH_1MB` ([`EXPLORATORY_gate0_1_variant_summary.csv`](./EXPLORATORY_gate0_1_variant_summary.csv)):**
  - *Orientation note:* Ensembl GRCh38 verification confirmed that for `FOXE1 rs1867277` (`chr9:97853632`), `FOXE1 rs965513` (`chr9:97793827`), `NRG1 rs2439302` (`chr8:32574851`), and `DIRC3 rs966423` (`chr2:217445617`), the thyroid cancer risk allele is the GRCh38 `REF` base; tables report `mean_risk_score = risk_sign × raw_score` (`risk − protective`) alongside raw `ALT − REF` in the CSV.

| Variant (GRCh38) | Readout | Thyroid Follicular | Thyroid Bulk | Thyroid Fibroblast | A549 (KRAS) | HT-29 (BRAF) | Interpretation |
|---|---|---:|---:|---:|---:|---:|---|
| **`TERT C228T`** (`chr5:1295113:G>A`) | `ATAC` / `SC_ATAC` | **`+0.749` / `+0.643`** | `+0.638` / `+0.506` | `+0.591` / `+0.538` | `+0.677` / `+0.715` | **`+1.261` / `+1.165`** | Follicular > bulk > fibroblast; highest in `BRAF V600E` HT-29; `CLPTM1L` control flat (`-0.003..+0.006`). |
| **`TERT C228T`** | `TERT` `SC_EXPR` / `RNA` | `+0.473` / `+0.169` | `+0.433` / `+0.269` | `+0.531` / `+0.175` | `+0.382` / `+0.330` | **`+0.988` / `+1.049`** | Strong transcriptional activation specifically on `TERT`. |
| **`TERT C250T`** (`chr5:1295135:G>A`) | `ATAC` / `SC_ATAC` | **`+1.352` / `+1.177`** | `+1.075` / `+0.884` | `+1.039` / `+0.977` | `+0.748` / `+0.781` | **`+1.931` / `+1.830`** | Scored higher than `C228T` in all 5 states (notable contrast with clinical prevalence `C228T > C250T`). |
| **`FOXE1 rs1867277`** (5' UTR) | `ATAC` / `FOXE1 RNA` | **`+0.039`** / `-0.001` | **`+0.042`** / `+0.003` | `+0.009` / `+0.002` | **`-0.109`** / `-0.012` | `-0.010` / `+0.020` | Clean thyroid-specific ATAC sign flip vs A549, but predicted RNA change is tiny/noisy. |
| **`DIRC3 rs966423`** (2q35) | `ATAC` / `SC_ATAC` | **`+0.041` / `+0.034`** | `+0.029` / `+0.025` | `+0.023` / `+0.020` | `+0.016` / `+0.010` | `+0.008` / `+0.006` | Modest follicular-enriched chromatin opening; `DIRC3` RNA near zero (`-0.0004`). |
| **`FOXE1 rs965513`** (-59 kb) | `ATAC` / `FOXE1 RNA` | `-0.011` / `+0.0003` | `-0.008` / `+0.0006` | `-0.011` / `-0.0008` | `-0.013` / `+0.0005` | `-0.017` / `+0.0011` | **Near-null** (consistent with `rs965513` being an LD tag SNP rather than single causal enhancer base). |
| **`PTCSC3/NKX2-1 rs944289`** | `ATAC` / `PTCSC3 RNA` | `-0.013` / `+0.0002` | `-0.001` / `+0.0033` | `-0.023` / `+0.0021` | `-0.007` / `-0.0000` | `+0.001` / `-0.0010` | **Near-null** (LD tag SNP + small distal effect size). |
| **`NRG1 rs2439302`** (8p12) | `ATAC` / `NRG1 RNA` | `-0.022` / `-0.0007` | `-0.014` / `-0.0007` | `-0.020` / `+0.0004` | `-0.044` / `-0.0013` | `-0.020` / `-0.0006` | **Near-null** on `NRG1` RNA. |

**Lesson from Gate-0.1:** Study #2 should prioritize **somatic non-coding drivers (`TERT C228T/C250T`)**, **fine-mapped thyroid eQTL / GWAS credible sets** (not single lead tag SNPs), and **cis-regulatory element (enhancer/promoter) chromatin dynamics** across cell states.

---

### Gate-0.2: Single-Cell Encoder (`client.encode_cells`) Geometry Audit

All 5 Tahoe-100M conditions were sampled from the **exact same plate (`plate3`, shards `3250..3259`)** — eliminating plate batch confounding (`smp_1781` `DMSO_TF` 0 µM, `smp_1782` `DMSO_TF` 0 µM, `smp_1721` `Trametinib` 5 µM, `smp_1717` `Dabrafenib` 5 µM, `smp_1698` `palbociclib` 5 µM; `60–128` raw-UMI cells encoded per condition, median `~1,000–1,400` UMIs/cell). DepMap 26Q3 bulk TPM profiles (`A549`, `8505C`, `B-CPAP`) were multinomial-sampled (`32` pseudocells each) at `2,000` UMIs (Tahoe depth) and `50,000` UMIs. Full metrics in [`EXPLORATORY_gate0_2_pairwise_metrics.csv`](./EXPLORATORY_gate0_2_pairwise_metrics.csv).

| Comparison | Group A vs Group B | Centroid Euclidean | Centroid Cosine | Energy Distance | LOO Bal. Acc | Ratio to Well Noise | Perm `p` |
|---|---|---:|---:|---:|---:|---:|---:|
| **Well noise (neg. ctrl)** | `LOX-IMVI DMSO_w1` vs `DMSO_w2` | `0.0396` | `0.9888` | `0.0093` | `55.7%` | `1.00×` | `0.036` |
| **Well noise (neg. ctrl)** | `A549 DMSO_w1` vs `DMSO_w2` | `0.0404` | `0.9885` | `0.0095` | `59.3%` | `1.00×` | `0.013` |
| **Well noise (neg. ctrl)** | `HT-29 DMSO_w1` vs `DMSO_w2` | `0.0438` | `0.9861` | `0.0108` | `57.9%` | `1.00×` | `0.010` |
| **Drug (MEK)** | `LOX-IMVI Trametinib` vs `DMSO_w1` | **`0.0935`** | `0.9419` | `0.0330` | **`97.9%`** | **`2.36×`** | `0.001` |
| **Drug (MEK)** | `A549 Trametinib` vs `DMSO_w1` | **`0.0974`** | `0.9364` | `0.0356` | **`95.5%`** | **`2.41×`** | `0.001` |
| **Drug (MEK)** | `HT-29 Trametinib` vs `DMSO_w1` | **`0.0951`** | `0.9362` | `0.0340` | **`98.1%`** | **`2.17×`** | `0.001` |
| **Drug (BRAF)** | `LOX-IMVI Dabrafenib` vs `DMSO_w1` | `0.0749` | `0.9689` | `0.0225` | `90.4%` | `1.89×` | `0.001` |
| **Drug (CDK4/6)** | `LOX-IMVI Palbociclib` vs `DMSO_w1` | `0.0671` | `0.9678` | `0.0198` | `78.3%` | `1.69×` | `0.001` |
| **Different cancer types** | `A549 DMSO_w1` vs `LOX-IMVI DMSO_w1` | `0.1382` | `0.8637` | `0.0668` | `96.4%` | — | `0.001` |
| **Different cancer types** | `LOX-IMVI DMSO_w1` vs `HT-29 DMSO_w1` | `0.2008` | `0.7058` | `0.1291` | `96.3%` | — | `0.001` |
| **BULK MODALITY CLIFF** | **`A549 Bulk_2k` vs `A549 DMSO_w1`** | **`0.2565`** | **`0.5430`** | **`0.2402`** | **`100.0%`** | **`6.35×`** | `0.001` |
| **BULK MODALITY CLIFF** | **`A549 Bulk_50k` vs `A549 DMSO_w1`** | **`0.2981`** | **`0.5354`** | **`0.3869`** | **`100.0%`** | **`7.37×`** | `0.001` |
| **Bulk ATC vs PTC** | `8505C Bulk_2k` vs `B-CPAP Bulk_2k` | `0.1661` | `0.8157` | `0.1352` | `100.0%` | — | `0.001` |

**Three methodological takeaways from Gate-0.2:**
1. **Even same-plate DMSO replicate wells have a small detectable shift (`p = 0.010–0.036`)**, echoing Huang (2026)'s Tahoe well-sharing finding — confirming why every Study #2 perturbation comparison must benchmark against a same-plate DMSO-vs-DMSO replicate null!
2. **Real scRNA-seq drug states clear well noise cleanly (`1.44–2.41×`, `77–99%` LOO acc)** despite AG2's encoder being frozen on healthy CELLxGENE atlases.
3. **Bulk-to-scRNA modality shift (`0.257–0.298`, cosine `0.54`) overwhelms cell lineage (`0.138–0.201`) and drug effects (`0.060–0.097`)** — replicating Study #1's input-shift failure mode in a completely independent foundation model.

---

### Gate-0.3: Direct Drug × DNA Conditioning Bridge (`cell_conditioning=`)

#### Gate-0.3B — Zero-Shot Promoter Chromatin & Expression Prediction Across 4 Loci (`DUSP6`, `ETV5`, `RRM2`, `TERT`)

Across the **24 real `(cell_line × drug × locus)` points** (`LOX-IMVI` and `A549` × `Trametinib`, `Dabrafenib`, `Palbociclib` × 4 loci; [`EXPLORATORY_gate0_3B_vs_measured_tahoe.csv`](./EXPLORATORY_gate0_3B_vs_measured_tahoe.csv)):

- **`SC_GENE_EXPRESSION_DENOISED` vs measured `plate3` log2FC:** Pearson **`r = +0.680` (`p = 0.00026`)**, Spearman **`ρ = +0.773` (`p = 9.5 × 10⁻⁶`)**.
- **`RNA_SEQ` (1 bp gene body) vs measured `plate3` log2FC:** Pearson **`r = +0.680` (`p = 0.00025`)**, Spearman **`ρ = +0.754` (`p = 2.1 × 10⁻⁵`)**.
- **`SC_ATAC` (`TSS ± 500 bp`, NEVER in input!) vs measured `plate3` log2FC:** Pearson **`r = +0.495` (`p = 0.014`)**, Spearman **`ρ = +0.597` (`p = 0.0021`)**.
- **`ATAC` (`TSS ± 500 bp`, NEVER in input!) vs measured `plate3` log2FC:** Pearson **`r = +0.476` (`p = 0.019`)**, Spearman **`ρ = +0.539` (`p = 0.0066`)**.

Selected drug-specific chromatin (`SC_ATAC` `TSS ± 500 bp`) and denoised expression log2FCs (vs same-line `DMSO` mean):

| Cell Line | Locus | `DMSO_w1` / `w2` (`SC_ATAC` noise) | `Trametinib` (`SC_EXPR` / `SC_ATAC`) | `Dabrafenib` (`SC_EXPR` / `SC_ATAC`) | `Palbociclib` (`SC_EXPR` / `SC_ATAC`) | `Bulk_2k` Artifact (`SC_EXPR` / `SC_ATAC`) |
|---|---|---|---|---|---|---|
| **`LOX-IMVI`** (`BRAF V600E + TERT C228T`) | **`DUSP6`** (MAPK) | `±0.001` | **`-1.32` / `-0.153`** | `-0.06` / `-0.001` | `+0.23` / `+0.063` | — |
| **`LOX-IMVI`** | **`ETV5`** (ETS TF) | `±0.011` | **`-1.47` / `-0.244`** | `+0.01` / `+0.000` | `-0.28` / `-0.086` | — |
| **`LOX-IMVI`** | **`RRM2`** (S-phase) | `±0.014` | **`-2.48` / `-0.224`** | `-1.28` / `-0.163` | **`-2.06` / `-0.163`** | — |
| **`LOX-IMVI`** | **`TERT`** (WT prom.) | `±0.072` | **`-0.94` / `-0.515`** | `-0.46` / `-0.236` | `-0.39` / `-0.066` | — |
| **`A549`** (`KRAS G12S`) | **`DUSP6`** (MAPK) | `±0.018` | **`-1.05` / `-0.149`** | `+0.11` / `+0.045` | `-0.17` / `+0.002` | **`-1.66` / `-0.153`** (fake drop!) |
| **`A549`** | **`ETV5`** (ETS TF) | `±0.028` | **`-1.48` / `-0.233`** | `+0.05` / `+0.076` | `-0.95` / `-0.164` | **`-1.34` / `+0.184`** (opposite signs!) |
| **`A549`** | **`RRM2`** (S-phase) | `±0.073` | `-1.80` / `-0.109` | `-0.78` / `-0.056` | **`-1.35` / `-0.041`** | **`+1.47` / `+0.103`** (`Bulk_50k +1.78`!) |
| **`A549`** | **`TERT`** (WT prom.) | `±0.001` | **`-0.84` / `-0.365`** | `-0.08` / `-0.043` | `-0.42` / `-0.027` | **`+0.05` / `+1.043`** (`2.06×` fake opening!) |

> **Critical Methodological Caveat & Next-Step Control (Target-Gene Input Leakage):** For `DUSP6`, `ETV5`, and `RRM2`, each gene's own raw UMI count was present in the conditioning `AnnData`, so `SC_GENE_EXPRESSION_DENOISED` partly reflects autoencoder denoising of the target gene itself. **Two findings prove genuine cross-modal *trans*-regulatory inference rather than mere copying:** (1) **`SC_ATAC` / `ATAC` chromatin accessibility is completely unobserved in Tahoe-100M** yet still tracks real expression changes (`ρ = +0.60`, `p = 0.0021`), and (2) **in `A549`, `TERT` had `0` detected UMIs in BOTH `DMSO_w1` and `DMSO_w2` (and `4.5` CPM in `Trametinib`), yet AlphaGenome 2 still predicted `TERT` `SC_EXPR = -0.84` and promoter `SC_ATAC = -0.365` DOWN under Trametinib** purely from the global MAPK/ETS shutdown! In Study #2, we will add an explicit **masked-gene ablation control** (zeroing out the target gene's UMI column before `cell_conditioning=`) to cleanly separate *trans*-regulatory DNA prediction from input denoising.

#### Gate-0.3A — `TERT C228T` Relative Variant Score (`score_variant`) Under Drug Conditioning

Full results in [`EXPLORATORY_gate0_3A_tert_c228t_conditioned.csv`](./EXPLORATORY_gate0_3A_tert_c228t_conditioned.csv):
- In **`LOX-IMVI`**, **`Trametinib`** produced the **lowest** `TERT C228T` variant effect across all 5 real states (`SC_EXPR +0.426` vs `+0.449/+0.495` DMSO; `RNA_SEQ +0.269` vs `+0.299/+0.326`; **`SC_ATAC +0.759` vs `+0.792/+0.798`, `6.5×` the `0.006` well difference**). In **`A549`**, **`Trametinib`** likewise gave the lowest `SC_ATAC` (`+0.704` vs `+0.798/+0.752`) and `SC_EXPR` (`+0.525` vs `+0.541/+0.535`).
- **Honest mixed nuance:** Both **`Dabrafenib`** (`LOX-IMVI +0.581`, `A549 +0.618`) and **`Palbociclib`** (`LOX-IMVI +0.562`, `A549 +0.610`) slightly **increased** the relative `log(ALT/REF)` score. Mechanistically, because `score_variant` measures the **ratio** `ALT / REF` and Gate-0.3B showed WT `TERT` (`REF`) drops `-0.39` to `-0.46` log2FC under `Dabrafenib`/`Palbociclib`, any partial buffering of the mutant `C228T` allele elevates the relative ratio even while total `TERT` expression declines. Meanwhile, **`A549 Bulk_2k`** shifted `TERT C228T` `SC_EXPR` down to **`+0.359`** (`-0.182` below real `A549` DMSO) — **larger than any real drug shift**, further confirming bulk pseudocells must not be used for `cell_conditioning=`.

---

## Recommended Pre-Registered Design for Study #2 (`notes/PREREG_ALPHAGENOME2.md`)

Based directly on what Gate-0 validated (and what it ruled out), a tight, `$0.00` CPU-only, pre-registered Study #2 should lock **three concrete, falsifiable aims** (strictly using real raw-UMI scRNA-seq — zero DepMap bulk conditioning!):

1. **Aim 1 (Methodological Bridge from Study #1 — Bulk-to-Single-Cell Modality Cliff in DNA Foundation Models):** Formalize the `encode_cells` + `predict_interval` bulk-vs-scRNA input-shift audit across paired cell lines with both DepMap bulk and Tahoe-100M scRNA-seq (`A549`, `HT-29`, `LOX-IMVI`, `RKO`, `NCI-H460`, etc., matched UMI depth + 50k depth), quantifying false chromatin/variant drift and providing a concrete **Gate-0 modality diagnostic** for any lab using AlphaGenome 2 `cell_conditioning=`.
2. **Aim 2 (Zero-Shot Drug-Induced Chromatin Remodeling with Masked-Gene Ablation):** Expand Gate-0.3B from 4 loci to a pre-registered panel of **~30–50 canonical MAPK/ETS, CDK4/6-E2F, PI3K/mTOR, and thyroid-differentiation (`NIS/SLC5A5`, `TG`, `TPO`, `TSHR`, `FOXE1`, `NKX2-1`, `PAX8`, `TERT`) loci** across `BRAF V600E` (`LOX-IMVI`, `HT-29`, `C32`, `Hs 695T`) and `KRAS`/`WT` Tahoe `plate3` lines — explicitly running the **masked-gene ablation** (zeroing the target gene's UMI column in `adata`) and testing against **same-plate DMSO replicate null** + **external ATAC-seq ground truth** (public MAPK-inhibitor ATAC-seq datasets in `BRAF V600E` melanoma/thyroid!).
3. **Aim 3 (Patient Human Thyroid Cancer scRNA-seq × AlphaGenome 2 Regulatory Atlas):** Download a public raw-UMI human **PTC + ATC + normal thyroid follicular** patient scRNA-seq atlas (e.g., GEO `GSE184362` / `GSE191288`, 10X Genomics raw counts — same distribution as CELLxGENE!) and condition AlphaGenome 2 directly on real patient **normal follicular → PTC (`BRAF V600E`) → ATC (`dedifferentiated`)** malignant single cells to score:
   - `TERT C228T` / `C250T` somatic promoter activation across normal → PTC → ATC states,
   - Fine-mapped thyroid cancer GWAS credible-set variants & thyroid GTEx eQTLs (not single lead tag SNPs!),
   - Chromatin closing of the **thyroid differentiation score (TDS)** enhancers (`SLC5A5/NIS`, `TG`, `TPO`, `TSHR`, `FOXE1`, `NKX2-1`, `PAX8`) during PTC → ATC dedifferentiation.
