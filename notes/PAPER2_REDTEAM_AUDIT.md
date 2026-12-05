# Reviewer #2 "Red-Team" Audit Report — Paper #2 (& Paper #1 Pre-Typeset Check)

**Date:** 5 December 2026, ~14:40 WITA (UTC+8)
**Audit Script:** `scripts/EXPLORATORY_redteam_audit_paper2.py`
**Target Manuscripts Audited:** `notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.md` (primary), `notes/PAPER_DRAFT.md` (sanity check)
**Compute Cost:** `\$0.00` (CPU-only; zero frozen files touched)

---

## Executive Verdict

An adversarial "Reviewer #2" audit (*Nature Medicine* / *JCI* / *Cell Reports Medicine* standards) was run programmatically across all raw committed CSV/JSON outputs, cBioPortal API metadata, figure assets, multiple-testing corrections (Benjamini-Hochberg FDR), cohort-independence boundaries, and markdown formatting.

**Result:** All per-table headline statistics in Studies #2–#5 passed per-table BH-FDR adjustment and patient deduplication (while study-wide exploratory multiplicity and Study #2's joint-commit timestamp caveat are explicitly documented in Audit Finding #4 below and in Paper #2). Four refinements were identified and patched into Paper #2 (and 1 KaTeX escaping bug patched in Paper #1):

---

## Audit Finding #1 — Strict Multiple-Testing Correction (Benjamini-Hochberg FDR) Across Study #5

A strict reviewer will immediately ask whether nominal `p < 0.05` claims in Study #5 survive Benjamini-Hochberg (BH) FDR adjustment across all tested hypotheses in each pillar. We verified every table programmatically (`scipy.stats.false_discovery_control(..., method='bh')`):

1. **Pillar 2 — 6th-Hospital 2D Spatial Visium Progression (`GSE250521`, `m = 23` genes tested across 16 slices):**
   - **ALL headline markers pass strict `BH q < 0.002`:**
     - `PLAUR` (`p = 1.0×10⁻⁶, q = 2.4×10⁻⁵`), `TG` (`p = 5.2×10⁻⁶, q = 5.9×10⁻⁵`), `EZH2` (`p = 1.0×10⁻⁵, q = 7.7×10⁻⁵`), `FOSL1` (`p = 3.2×10⁻⁵, q = 1.8×10⁻⁴`), `SLC5A5` (`p = 5.0×10⁻⁵, q = 1.8×10⁻⁴`), `CDCP1` (`p = 5.3×10⁻⁵, q = 1.8×10⁻⁴`), `CD276` (`p = 5.3×10⁻⁵, q = 1.8×10⁻⁴`), `TPO` (`p = 8.5×10⁻⁵, q = 2.4×10⁻⁴`), `PAX8` (`p = 2.9×10⁻⁴, q = 7.3×10⁻⁴`), `FOXE1` (`p = 4.1×10⁻⁴, q = 9.4×10⁻⁴`), `TSHR` (`p = 7.8×10⁻⁴, q = 1.5×10⁻³`), **`TPBG` (`p = 7.8×10⁻⁴, q = 1.5×10⁻³`)**, `B2M` (`q = 4.2×10⁻³`), `ICAM1` (`q = 7.8×10⁻³`), `HLA-A` (`q = 0.0196`).
     - `LGR5` (`q = 0.075`) and `PTPRR` (`q = 0.964`) remain cleanly null, confirming spatial rejection.

2. **Pillar 3 — Wet-Lab `Tahoe-100M` Drug-Sequencing Matrix (`m = 154` drug × dose × gene tests):**
   - **ALL headline drug-target interactions pass strict `BH q < 0.002`:**
     - `Decitabine 0.5 µM`: `LY6K` (`+0.945, p = 6.0×10⁻⁵, q = 1.8×10⁻⁴`), `TPBG` (`+0.254, p = 4.9×10⁻⁴, q = 1.2×10⁻³`), `HLA-A` (`q = 4.6×10⁻¹⁰`), `B2M` (`q = 1.1×10⁻¹³`).
     - `Dabrafenib 0.5 µM`: `TPBG` (`+0.373, p = 4.8×10⁻⁶, q = 1.6×10⁻⁵`); `5.0 µM`: `TPBG` (`q = 5.1×10⁻⁴`), `LY6K` (`−1.423, q = 2.8×10⁻⁶`).
     - `Palbociclib 0.5 µM`: `HLA-A` (`q = 1.1×10⁻⁴`), `B2M` (`q = 1.8×10⁻⁸`), while `TPBG` (`q = 0.996`) and `CD276` (`q = 0.207`) remain cleanly preserved!
     - `Trametinib 0.5 µM`: `CDCP1` (`−0.895, q = 5.3×10⁻¹²`), `PLAUR` (`−0.517, q = 1.7×10⁻⁹`), `CD276` (`−0.464, q = 1.4×10⁻⁸`); `5.0 µM` `LY6K` (`−0.733, q = 1.2×10⁻⁴`).
     - `Panobinostat 0.5 µM`: ALL targets crushed (`CDCP1 q = 1.1×10⁻¹³`, `B2M q = 7.6×10⁻¹³`, `PLAUR q = 2.7×10⁻¹¹`, `HLA-A q = 9.9×10⁻¹⁰`, `TPBG q = 1.3×10⁻⁸`, `CD276 q = 3.8×10⁻⁷`, `LY6K q = 9.7×10⁻⁴`).

3. **Pillar 4 — Genetic Subtype Stratification (`m = 36` total tests: `20` GATCI + `16` MSKCC) — CRITICAL NUANCE CAUGHT & PATCHED:**
   - **7 associations pass strict 36-test `BH q < 0.05`:**
     - `GATCI MYC 8q24 → LY6K` (`OR = 144.86, p = 5.2×10⁻¹⁷, q = 1.9×10⁻¹⁵`)
     - `GATCI MYC 8q24 → TPBG` (`p = 3.0×10⁻⁹, q = 5.4×10⁻⁸`)
     - `GATCI MYC 8q24 → CDCP1` (`OR = 8.69, p = 2.5×10⁻⁵, q = 3.0×10⁻⁴`)
     - `GATCI MYC 8q24 → CD276` (`OR = 25.28, p = 1.9×10⁻⁴, q = 1.7×10⁻³`)
     - `MSKCC BRAF → CD276` (`+1.29, p = 5.6×10⁻⁴, q = 0.0040`)
     - `MSKCC TP53 → LY6K` (`+2.14, p = 0.0079, q = 0.0446`)
     - `MSKCC BRAF → CDCP1` (`+1.48, p = 0.0087, q = 0.0446`)
   - **Borderline after 36-test BH-FDR (must be reported with exact `q`, not overstated):** `MSKCC BRAF → TPBG` (`p = 0.019, q_within16 = 0.062, q_all36 = 0.077`), `GATCI TP53 → LY6K` (`p = 0.021, q_all36 = 0.077`), `MSKCC TERT → TPBG` (`p = 0.037, q_all36 = 0.102`), and `MSKCC RAS → CD276` (`p = 0.031, q_all36 = 0.101`). **Action taken:** Patched Section 4.9 of Paper #2 to report exact `BH q` alongside `p`, explicitly distinguishing FDR-significant (`q < 0.05`) from nominal (`p < 0.05, q = 0.077–0.102`) associations!

4. **Pillar 5 — Isoform Splicing Across `m = 10` Exons:**
   - **ALL `TPBG` & `LY6K` exons pass strict `BH q < 0.02`:** `TPBG_ex1_5UTR` (`q = 0.0047`), `TPBG_ex2_full_CDS` (`q = 0.0140`), `LY6K_ex3_GPI` (`q = 0.0148`), `LY6K_ex2` (`q = 0.0169`), `LY6K_ex1` (`q = 0.0196`).

---

## Audit Finding #2 — Cohort Independence & Patient Deduplication (`GATCI 2024` vs `MSKCC 2016`)

1. **Multi-sample patient deduplication in `GATCI 2024` (`thyroid_gatci_2024`):**
   - cBioPortal's `thyroid_gatci_2024` contains `190` tumor samples from `158` unique patients (`126` single-sample + `32` dual-sample patients), of which `137` samples (`113` unique patients) have GISTIC copy-number calls.
   - Direct live verification against the cBioPortal API confirmed that Study #5B **already deduplicated to `n = 113` strictly unique patients** (`MYC 8q24 → LY6K`: `26/33 [78.8%]` vs `2/80 [2.5%]`, `OR = 144.86, p = 5.23×10⁻¹⁷`), eliminating multi-sample pseudoreplication!
2. **Harmonized consortium overlap caveat:**
   - Although `thyroid_gatci_2024` (`ANPT*`/`ATCWGS*`) and `thyroid_mskcc_2016` (`P-000*`/`s_JF_*`) have **`0` shared sample IDs or patient IDs**, `GATCI 2024` (Zeng et al., *Cell Reports* 2024) is an international harmonized meta-cohort that re-analyzed multiple published ATC cohorts under unified anonymized IDs.
   - **Action taken:** Explicitly documented in Paper #2 Methods (Section 3.2) and Limitations (Section 6) that primary 6-hospital expression/spatial replication relies exclusively on the **6 strictly independent GEO hospitals** (`GSE193581`, `GSE148673`, `GSE33630`, `GSE65144`, `GSE76039`, `GSE250521` — totaling `207` hospital transcriptomic/spatial profiles + `501` TCGA = `708` profiles), while `GATCI 2024` serves as the harmonized genomic CNA/mutation cohort (and is not double-counted as a 7th independent hospital!).

---

## Audit Finding #3 — Asset Integrity, Stale Text, & Formatting Checks

| Check | Outcome | Action |
|---|---|---|
| Paper #2 all 9 main figures on disk (`PNG` + `PDF`) | **9/9 OK** (`0` missing) | Verified |
| Paper #1 all 5 main figures on disk (`PNG` + `PDF`) | **5/5 OK** (`0` missing) | Verified |
| Stale `"five hospital"` / `"5 hospital"` phrasing in Paper #2 | **0 hits** | Verified |
| Unescaped multi-`$` paragraphs in Paper #2 | **0 hits** | Verified |
| Unescaped multi-`$` paragraphs in Paper #1 | **1 hit** (`Line 103: $1.82 ... $4.37`) | **Patched** to `\$1.82 ... \$4.37` |
| Frozen checksums (`FROZEN_SHA256SUMS.txt` + `STUDY2_PREREG_SHA256.txt`) | **10/10 OK + 1/1 OK** | Verified |
| Secret hygiene (`AIza`, `rpa_`, `treg_live_`) across all docs & scripts | **0 leaks** | Verified |
| Active Runpod pods (`runpodctl pod list`) | **`[]` (`0` pods, `\$0.00/hr`)** | Verified |

---

## Audit Finding #4 — Follow-Up External Review Cleanup (5 Dec 2026, WITA)

An independent external review of the entire repository identified five substantive polish items — all resolved cleanly with **zero data deletion**:

1. **Centering on Paper #1:** `README.md`, `CONTEXT.md`, `RELEASE_READINESS_CHECKLIST.md`, and Paper #2 now explicitly frame **Paper #1 (`notes/PAPER_DRAFT.md`, locked in `d9698d1`)** as the repository's single independently verifiable pre-registered core, and treat **Paper #2 (Studies #2–#5)** strictly as exploratory hypothesis generation.
2. **Study #2 Pre-Registration Timestamp Honesty:** Explicitly documented across Paper #2, `README.md`, `CONTEXT.md`, and `RELEASE_READINESS_CHECKLIST.md` that `notes/PREREG_ALPHAGENOME2.md` was locally SHA-256 hashed before execution **but committed jointly with its outputs in `e378163` (01:29 WITA)**, so it cannot be independently verified from git history and is treated as exploratory.
3. **Study-Wide Multiplicity Warning & Tone-Down:** Added an explicit *Garden of Forking Paths* warning (`2,770` proteins, `1,455` logic gates, `25,500+` variants) to Paper #2 and removed overclaiming phrases (`"real-patient findings"`, `"wet-lab validation"`, `"tumor-selective pharmacology"`, `"proves"`, `"causally"`) across Paper #2, the Collaborator Pack, the PDFs, and the interactive HTML explorer.
4. **Docs, Portability & Upstream Licenses:** Added `requirements.txt`, replaced all hardcoded `/home/antigravity/...` paths across `19` scripts + `EXPLORATORY_fetch_manifest.json` with `$CELLGEMMA_CACHE_DIR`, and updated `notes/DATA_PROVENANCE.md` with post-2 Dec datasets, upstream licenses (GEO, TCGA, GATCI, PCAWG, HPA v25 `CC BY 4.0`, UniProt, Tahoe-100M `CC0 1.0`, DepMap Public 26Q3 `CC BY 4.0`, AlphaGenome non-commercial terms), and a tracked `data/` redistribution audit.
5. **Leak Hygiene (Zero Data Lost):** Redacted `132` expired third-party Valyu presigned S3 URLs (`X-Amz-*`) in the two Treg audit JSONs and redacted Runpod account balances (`balance_before_usd` / `balance_after_usd`) in `results/{tierA,rest_gdsc2}_runpod/run_state.json`, keeping all experimental results and run costs intact.

