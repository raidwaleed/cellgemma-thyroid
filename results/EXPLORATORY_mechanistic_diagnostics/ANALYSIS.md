# EXPLORATORY Mechanistic Diagnostics: Bulk Input Shift Anatomy, Output Truncation, and Chemical-Space Generalisation

**Date:** 4 December 2026 (~21:17 WITA, UTC+8)
**Label:** **EXPLORATORY (post-hoc, not pre-registered, $0 CPU-only).** Computed exclusively from already-generated CellGemma outputs (A549 PRE-REGISTRATION III: 720 generations; Thyroid full-142: 5,694 drug generations), frozen DepMap inputs (`data/processed/cellgemma_inputs_tahoe_scale/`), pinned Tahoe control assets (`controls_sample.json`), and public compound SMILES (`data/seen_sets/`, `drug_panel.csv`). Zero frozen files were edited (`FROZEN_SHA256SUMS.txt` 10/10 OK).
**Scope disclaimer:** Computational methods diagnostics on laboratory cancer cell lines only. No clinical or treatment claim is made.

---

## 1. Mechanism of the Bulk vs Single-Cell `Source:` Input Shift (Why Top-1,000 Overlap Is Only 11–14%)

Comparing the top-1,000 `Source:` gene lists across Tahoe-100M single-cell A549 controls (`controls_sample.json`), A549 Arm M (100-profile log1p mean), A549 Arm D (DepMap 26Q3 bulk), and all 13 thyroid DepMap 26Q3 bulk lines reveals a stark, systematic assay-normalization shift:

| Profile Group | `MT-*` in Top-10 | `MT-*` in Top-100 | Ribosomal (`RPL*/RPS*`) in Top-100 | Ribosomal in Top-1,000 | Mean Jaccard vs Arm M | Mean Jaccard vs Arm D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Tahoe 100 A549 single-cell controls** | 1.14 | 4.54 | **1.91** | 30.8 | 0.567 | 0.129 |
| **A549 Arm M** (100-profile mean) | 2 | 6 | **2** | 39 | 1.000 | 0.144 |
| **A549 Arm D** (DepMap 26Q3 bulk) | **9** | 13 | **40** *(21× Tahoe)* | 81 | 0.144 | 1.000 |
| **Thyroid 13 lines** (DepMap 26Q3 bulk) | **5.38** (0–10) | 11.0 | **54.0** *(28× Tahoe; up to 71 in IHH-4)* | 79.7 | **0.117** | **0.501** |

### Two concrete takeaways
1. **Assay shift dwarfs tissue shift:** The 13 thyroid DepMap bulk profiles share **0.501** top-1,000 Jaccard with **DepMap bulk lung A549 (Arm D)** (virtually identical to the **0.506** pairwise Jaccard *among* the 13 thyroid lines), but only **0.117** with Tahoe single-cell A549 (Arm M) and **0.108** with Tahoe's 100 single-cell controls.
2. **Physical cause (length-normalized TPM vs Parse Evercode UMI counts):** In Tahoe single-cell A549 controls, the top-10 `Source:` genes are dominated by very long transcripts (`PDE4D`, `AKAP12`, `FNDC3B`, `EFNA5`, `MYO1E`, `SMAD3`), with fewer than **2** ribosomal genes in the top 100 — reflecting random-hexamer/whole-cell capture length bias in Parse Biosciences Evercode. In DepMap bulk RNA-seq, TPM normalizes by transcript length, propelling short, hyper-abundant **mitochondrial (`MT-*`)** and **ribosomal (`RPL*/RPS*`)** mRNAs into **53–65% of the top 100 `Source:` slots** (`13 MT + 40 Ribo = 53` in A549 Arm D; mean `11 MT + 54 Ribo = 65` in thyroid DepMap).

---

## 2. How Bulk Input Alters CellGemma's Output Composition — and Why 1,024-Token Truncation Does NOT Break `S1`

Comparing emitted outputs across A549 Arms T, M, D and the 5,694 thyroid full-142 drug generations shows that **DepMap A549 (Arm D) reproduces the exact output-shift signature seen in Thyroid**:

| Output Metric | A549 Arm T (Tahoe) | A549 Arm M (Tahoe) | **A549 Arm D (DepMap)** | **Thyroid Full-142 (DepMap)** |
| --- | ---: | ---: | ---: | ---: |
| 1,024-token truncation rate | 66.3% | 70.0% | **97.1%** | **94.4%** |
| Mean unique genes emitted (`n_up` / `n_down`) | 460.8 (249 / 212) | 458.0 (242 / 216) | 453.9 (235 / 219) | 468.9 (248 / 221) |
| Up-gene share in 1st half vs 2nd half of tokens | 50.1% / 59.1% | 50.1% / 56.2% | 51.0% / 53.3% | 51.7% / 54.6% |
| Top-100 `MT-*` UP / DOWN | 1.23 / 3.86 | 1.54 / 3.64 | **0.28 / 5.80** | **0.13 / 4.99** |
| Top-100 Ribosomal UP / DOWN | **15.96 / 7.38** *(2.2:1 UP)* | **17.43 / 9.13** *(1.9:1 UP)* | **10.79 / 12.03** *(flips DOWN)* | **5.38 / 13.35** *(2.5:1 DOWN)* |
| Top-100 frozen `DEATH` / `PROLIF` gene hits | 9.85 / 5.42 | 10.23 / 4.93 | 9.54 / 3.40 | 10.56 / 12.50 |

### What this rules in and rules out
- **Truncation at 1,024 tokens is ruled out as a structural breaker of `S1`:** CellGemma interleaves `+` and `-` genes nearly 50/50 from start to finish (`51.7%` up in the first half, `54.6%` in the second half), emitting on average **248 unique up-genes and 221 unique down-genes** before hitting 1,024 tokens. Truncation therefore clips only ranks **> 215** — far past the `K = 100` cutoff used by frozen `S1` (which also matches Step 4's sensitivity check where dropping non-truncated/early-EOS generations left thyroid `T = −0.010`).
- **Bulk-induced `MT-*` / ribosomal regression-to-the-mean:** Because DepMap places `MT-*` and `RPL*/RPS*` at the top of `Source:`, CellGemma suppresses `MT-*` almost exclusively downward (`0.13–0.28` up vs `5.0–5.8` down) and flips ribosomal genes from net-UP (~2:1 in Tahoe Arms T/M) to net-DOWN (especially in thyroid: `5.4` up vs `13.3` down).
- **Predictors of the small A549 Arm D drop (`C1 = M − D` across 24 drugs):** The only nominally significant correlate of `C1` (`n = 24`, unadjusted) was the fraction of a drug's significant measured DE genes appearing in Tahoe Arm M's `Source:` list (`ρ = +0.415`, `p = 0.044`), with a weak non-significant trend toward larger drops on drugs with fewer significant DE genes (`n_sig_de`, `ρ = −0.333`, `p = 0.112`). Truncation change (`ρ = −0.157`, `p = 0.46`) and `MT-*` emission change (`ρ = −0.156`, `p = 0.47`) did not explain which drugs dropped.

---

## 3. Chemical-Space Similarity (RDKit ECFP4 Tanimoto) Across All 142 Thyroid GDSC2 Drugs

Computing Morgan/ECFP4 (radius 2, 2,048-bit) maximum Tanimoto similarity of all 142 thyroid GDSC2 panel drugs against CellGemma's checked training compound sets (`377` Tahoe-100M, `22,122` L1000, `188` sci-Plex 3) yields a decisive mechanistic result:

### CellGemma clearly recognizes Tahoe-like drug SMILES on unseen thyroid lines...
- Higher Tanimoto similarity to Tahoe-100M (`max_tan_tahoe`) correlates **strongly and highly significantly** with **repeat-to-repeat top-100 output Jaccard stability** across the 13 thyroid lines: **ρ = +0.362 (`p = 9.8 × 10⁻⁶`, `n = 142`)**.
  - Tahoe exact/near matches (`≥ 0.85`, `n = 29` drugs): mean `R = 3` repeat Jaccard = **`0.306`** (up to `0.521` for Bortezomib, `0.485` for Palbociclib, `0.482` for Methotrexate).
  - Moderate Tahoe analogs (`0.40–0.85`, `n = 22`): **`0.259`**.
  - Structurally novel vs Tahoe (`< 0.40`, `n = 91`): **`0.205`**.
- Higher `max_tan_tahoe` also predicts **significantly tighter `S1` repeat-to-repeat SD**: **ρ = −0.281 (`p = 0.00069`)** (`0.060` for Tahoe `≥ 0.85` vs `0.092` for `< 0.40`).

### ...yet `S1` viability accuracy is WORST (wrong sign!) on the very drugs CellGemma recognizes best
Stratifying the 13-line thyroid `mean per-line Spearman ρ(S1, GDSC2 AUC)` (expected **negative**) by chemical similarity:

| Chemical Similarity Stratum | `n` drugs | Repeat Top-100 Jaccard | Mean `S1` SD | **Mean per-line ρ(`S1`, AUC)** *(expected < 0)* | Lines `< 0` |
| --- | ---: | ---: | ---: | ---: | :---: |
| **Tahoe exact/near (`≥ 0.85`)** | 29 | **0.306** | **0.060** | **+0.137** *(wrong sign!)* | 3 / 13 |
| Tahoe moderate analog (`0.40–0.85`) | 22 | 0.259 | 0.084 | −0.132 | 10 / 13 |
| Tahoe structurally novel (`< 0.40`) | 91 | 0.205 | 0.092 | −0.037 | 9 / 13 |
| **Any checked source (`≥ 0.85`)** | 105 | 0.243 | 0.083 | **−0.030** | 7 / 13 |
| Any moderate analog (`0.40–0.85`) | 17 | 0.185 | 0.094 | +0.046 | 5 / 13 |
| Any structurally novel (`< 0.40`) | 20 | 0.229 | 0.084 | +0.090 | 5 / 13 |

**Why this matters:** Even on unseen thyroid lines, CellGemma is not "confused by unfamiliar SMILES" — it responds to Tahoe training SMILES with 50% higher repeat-to-repeat gene reproducibility (`p = 9.8 × 10⁻⁶`), for instance assigning cytostatic `Palbociclib` a remarkably consistent `mean S1 = +0.450` (`S1_sd = 0.043`, repeat Jaccard `0.485`) across all 13 lines while assigning cytotoxic `Bortezomib` (`+0.054`), `Methotrexate` (`−0.027`), and `Venetoclax` (`−0.056`) far lower scores. Thus, chemical novelty cannot rescue the frozen `S1` readout: on the exact compounds CellGemma knows best (`max_tan_tahoe ≥ 0.85`), `S1` points in the wrong direction (`+0.137`).

---

## 4. Artifacts
- Script: `scripts/EXPLORATORY_bulk_mt_and_tanimoto_diagnostic.py`
- Summary JSON: `results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_mechanistic_summary.json`
- Source MT/ribosomal table: `results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_source_profile_mt_ribo.csv`
- A549 C1 drop diagnostics: `results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_a549_c1_drop_diagnostics.csv`
- Thyroid 142-drug Tanimoto table: `results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_thyroid142_tanimoto_diagnostics.csv`
