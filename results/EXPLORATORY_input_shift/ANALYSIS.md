# EXPLORATORY Input-Shift Test (PRE-REGISTRATION III) — Analysis & Results

**Date:** 4 December 2026 (~20:22 WITA, UTC+8)
**Label:** **EXPLORATORY** with respect to the original thyroid study (`notes/PREREGISTRATION.md` remains frozen and untouched). Pre-registered blind in [`notes/PREREG_INPUT_SHIFT.md`](../../notes/PREREG_INPUT_SHIFT.md); all scripts and unit tests were committed before any model generation ran.
**Scope disclaimer:** Methods test on one laboratory lung adenocarcinoma cell line (A549). No claim is made about thyroid cell lines directly, drug sensitivity/viability, or treating any disease or person.

---

## 1. Headline Result (Pre-registered §5–6 Verdict)

Switching CellGemma's control input on A549 from Tahoe single-cell micro-pseudobulks to rescaled DepMap 26Q3 bulk RNA-seq (**our exact thyroid input pipeline**) causes a **statistically detectable but practically negligible** drop in directional gene-prediction accuracy:

| Pre-registered Test (M1, primary) | Contrast | Mean Δ (24 drugs) | Median Δ | Sign (+ / − / 0) | One-sided perm p | Holm p | Pre-registered Status |
| --- | --- | ---: | ---: | :---: | ---: | ---: | --- |
| **V** (validity gate) | `T − G` | **+0.2399** | +0.2252 | 22 / 2 / 0 | **0.0001** | — | **PASS** (p < 0.05, Δ > 0) |
| **C1** (bulk input shift, primary) | `M − D` | **+0.0195** | +0.0070 | 17 / 5 / 2 | 0.0197 | **0.0394** | **Statistically supported** (Holm p < 0.05), **but NEGLIGIBLE practical size** (\|Δ₁\| = 0.0195 < 0.02) |
| **C2** (exact training prompt vs mean) | `T − M` | **−0.0032** | −0.0008 | 5 / 13 / 6 | 0.8856 | 0.8856 | **Not supported** (and negligible) |

### Interpretation strictly via §5–6 of `notes/PREREG_INPUT_SHIFT.md`
- **§6 Table Row 2 (`V` passes, `C1` statistically supported, `C2` not supported):** *"The bulk input degrades gene predictions in A549. Threat 1 becomes a likely contributor to the thyroid null and the paper must say so prominently."*
- **§5 Pre-declared Practical-Size Rule (`< 0.02`):** *"A difference in M1 below 0.02 (two percentage points of directional agreement) is called negligible whatever its p-value."* Here **Δ₁ = +0.01946** (1.95 percentage points; median **+0.0070**), sitting just below the declared `0.0200` cutoff.
- **Plain-language synthesis (reporting both rules together without spin):**
  1. CellGemma **genuinely works on A549 5 µM directional gene prediction**: Arm T reaches **93.2%** directional agreement (M1 = `0.9324`), beating the drug-independent `mean_delta_global` baseline G (`0.6925`) by **+24.0 percentage points** (V passes, p = `0.0001`, 22/24 drugs positive). Averaging the 100 Tahoe controls (Arm M) performs just as well (`0.9356`; C2 is null, Holm p = `0.8856`).
  2. Replacing Tahoe single-cell A549 with DepMap 26Q3 bulk A549 (Arm D) — even though DepMap bulk shares only **252 of its top 1,000 `Source:` genes** with Arm M (Jaccard `0.144`) — reduces directional agreement by only **1.95 percentage points** on average (`0.9356 → 0.9161`, median drop `0.70` percentage points). That drop is statistically consistent across drugs (17/24 positive, Holm p = `0.0394`), **but falls below our pre-registered 2.0-percentage-point negligible-size bar**.
  3. Crucially, **Arm D still achieves 91.6% directional agreement** — beating Baseline G by **+22.4 percentage points** (22/24 drugs positive) — and achieves slightly **higher** top-100 DE overlap **M3** (`0.0625`) than both Arm M (`0.0529`) and Arm T (`0.0551`).
  4. **Side effect on output length:** Arm D raised the 1,024-token truncation rate from **66.3%** (Arm T) / **70.0%** (Arm M) to **97.1%** (Arm D), closely mirroring the **94.6%** truncation rate observed in the DepMap-prompted thyroid runs.
  5. **What this means for Threat 1 in the thyroid paper:** The bulk RNA-seq input shift has a real, detectable effect on CellGemma's outputs (borderline ~2 pp M1 drop concentrated in a subset of drugs, slightly worse within-sign rank order M2, and a large jump in 1,024-token truncation), so Threat 1 should still be reported clearly. However, because DepMap bulk still retains **91.6%** directional accuracy (+22.4 pp above Baseline G) and intact top-100 overlap in A549, **bulk-input degradation alone is very unlikely to explain the complete thyroid viability null (`T = −0.013`, p = `0.399`)** — pointing more strongly toward the gene-activity → 72 h viability step and/or unseen cell-line generalisation outside Tahoe.

---

## 2. Run Verification & Completeness

- **Execution:** 1 × `NVIDIA A100-SXM4-80GB` Secure Cloud pod (`$2.19/hr`, CUDA ≥ 12.8, `runpod/pytorch:1.0.2-cu1281-torch280-ubuntu2404`, `transformers 5.25.0`, `torch 2.8.0+cu128`, native `bfloat16`), 4 Dec 2026 `11:55:52Z–12:19:18Z` (`1,410.6 s` total pod wall time, `1,271.3 s` generation wall across 15 batches of 48, peak `48.03–50.32 GB` VRAM).
- **Estimated cost:** **~$0.86** GPU (`$0.8581` from exact wall time × `$2.19/hr`, plus ~$0.003 disk), well below the approved **$3.00** cap. Pod deleted immediately after SHA-256 verification; `runpodctl pod list` verified empty (`[]`).
- **Completeness & integrity:**
  - **720 / 720** generations present (`0` missing, `0` duplicate, `0` extra), **720 / 720 (`100.0%`)** format-scorable (≥ 20 up and ≥ 20 down genes), **720 / 720** `finite_ok = 1`, `0` errors.
  - All **24 / 24** drugs eligible for M1, M2, and M3 (`0` dropped from M3).
  - Byte-for-byte pod-vs-local CSV SHA-256 match: `da689069079565696ed2142c53c7dcf8e835d3c3c0686640982f4b1408413ab0`.
  - Frozen checksums (`FROZEN_SHA256SUMS.txt`): **10/10 `OK`**.

---

## 3. Summary Across Arms & Metrics (24 Drugs)

| Arm | Generations (scorable) | Truncated at 1,024 tok | Within-drug Jaccard | **M1** mean ± SD (median) | M1 up / down | **M2** mean ± SD (median) | **M3** mean ± SD (median) |
| --- | :---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **T** (10 Tahoe profiles) | 240 (100%) | 66.25% | 0.467 | **0.9324** ± 0.1023 (0.9750) | 0.9260 / 0.9387 | −0.0160 ± 0.1260 (−0.0398) | 0.0551 ± 0.0376 (0.0479) |
| **M** (100-profile mean) | 240 (100%) | 70.00% | 0.646 | **0.9356** ± 0.0976 (0.9777) | 0.9332 / 0.9380 | −0.0003 ± 0.1454 (−0.0228) | 0.0529 ± 0.0381 (0.0400) |
| **D** (DepMap 26Q3 bulk) | 240 (100%) | **97.08%** | 0.514 | **0.9161** ± 0.1077 (0.9620) | 0.9036 / 0.9286 | −0.0798 ± 0.1237 (−0.0515) | **0.0625** ± 0.0322 (0.0631) |
| **G** (`mean_delta_global`) | — | — | — | **0.6925** ± 0.1331 (0.7025) | — | +0.1271 ± 0.1324 (+0.1718) | 0.0191 ± 0.0177 (0.0127) |

*Random directional baseline mean across the 24 drugs: `0.5000`. M2 sign convention: `Spearman(-output_position, |log2FC|)` so `+1` means largest-effect measured genes are emitted earliest.*

### Descriptive Secondary Contrasts (no hypothesis tests, per §5)
- **M2 (within-sign rank agreement):**
  - `V (T − G)`: Δ = **−0.1431** (SD `0.1731`, median `−0.1840`, 4/24 positive) — CellGemma's output order within sign-matched genes does not track measured `|log2FC|` magnitude even with training-like Tahoe inputs (unlike `mean_delta_global`, which orders by global effect size).
  - `C1 (M − D)`: Δ = **+0.0796** (SD `0.1806`, median `+0.0700`, 16/24 positive).
  - `C2 (T − M)`: Δ = **−0.0157** (SD `0.0528`, median `−0.0164`, 8/24 positive).
- **M3 (top-100 Jaccard overlap with significant DE genes):**
  - `V (T − G)`: Δ = **+0.0360** (SD `0.0334`, median `+0.0279`, 23/24 positive) — nearly 3× Baseline G.
  - `C1 (M − D)`: Δ = **−0.0096** (SD `0.0299`, median `−0.0067`, 11/24 positive) — Arm D is slightly **higher** than Arm M.
  - `C2 (T − M)`: Δ = **+0.0022** (SD `0.0057`, median `+0.0006`, 13/24 positive).

---

## 4. Per-Drug Breakdown (Sorted by Primary Contrast `C1 = M − D` on M1)

| Drug (Tahoe name) | G (M1) | T (M1) | M (M1) | D (M1) | **C1 (M−D)** | C2 (T−M) | M (M3) | D (M3) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fulvestrant | 0.7700 | 0.9405 | 0.9545 | 0.8500 | **+0.1045** | −0.0140 | 0.0133 | 0.0220 |
| Ribociclib | 0.4400 | 0.8425 | 0.8505 | 0.7489 | **+0.1016** | −0.0080 | 0.1167 | 0.0653 |
| Irinotecan | 0.8000 | 0.6188 | 0.6611 | 0.5649 | **+0.0962** | −0.0423 | 0.0194 | 0.0169 |
| Capivasertib | 0.7100 | 0.8915 | 0.8915 | 0.8012 | **+0.0903** | 0.0000 | 0.0596 | 0.0543 |
| olaparib | 0.6550 | 0.9710 | 0.9725 | 0.9148 | +0.0577 | −0.0015 | 0.0794 | 0.0608 |
| Dinaciclib | 0.6700 | 0.9985 | 0.9995 | 0.9625 | +0.0370 | −0.0010 | 0.0197 | 0.0580 |
| Erlotinib | 0.4150 | 0.9099 | 0.9270 | 0.8994 | +0.0276 | −0.0171 | 0.0344 | 0.0281 |
| Gemcitabine | 0.8450 | 0.9940 | 0.9950 | 0.9680 | +0.0270 | −0.0010 | 0.1134 | 0.1062 |
| Vismodegib | 0.7650 | 0.9659 | 0.9695 | 0.9500 | +0.0195 | −0.0036 | 0.0965 | 0.0719 |
| venetoclax | 0.8000 | 1.0000 | 0.9995 | 0.9800 | +0.0195 | +0.0005 | 0.0242 | 0.0463 |
| palbociclib | 0.6950 | 1.0000 | 1.0000 | 0.9905 | +0.0095 | 0.0000 | 0.0394 | 0.0925 |
| Bortezomib | 0.8000 | 0.9980 | 0.9965 | 0.9879 | +0.0086 | +0.0015 | 0.0320 | 0.0778 |
| Rucaparib (phosphate) | 0.5800 | 0.9790 | 0.9830 | 0.9775 | +0.0055 | −0.0040 | 0.1313 | 0.1107 |
| AZD-8055 | 0.6900 | 1.0000 | 1.0000 | 0.9945 | +0.0055 | 0.0000 | 0.0406 | 0.0974 |
| Ipatasertib | 0.5000 | 1.0000 | 1.0000 | 0.9985 | +0.0015 | 0.0000 | 0.0267 | 0.0416 |
| crizotinib | 0.6400 | 0.9995 | 0.9985 | 0.9970 | +0.0015 | +0.0010 | 0.1027 | 0.0747 |
| Alpelisib | 0.7500 | 0.9995 | 1.0000 | 0.9995 | +0.0005 | −0.0005 | 0.0419 | 0.1024 |
| Methotrexate | 0.8800 | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 0.0000 | 0.0850 | 0.0834 |
| Dabrafenib | 0.5850 | 1.0000 | 1.0000 | 1.0000 | 0.0000 | 0.0000 | 0.0023 | 0.0092 |
| Docetaxel (plate 14) | 0.7900 | 0.9415 | 0.9535 | 0.9614 | −0.0079 | −0.0120 | 0.0458 | 0.1023 |
| Trametinib (DMSO_TF solvate) | 0.5350 | 0.8910 | 0.9025 | 0.9110 | −0.0085 | −0.0115 | 0.0363 | 0.0546 |
| 5-Fluorouracil | 0.7900 | 0.9245 | 0.9130 | 0.9305 | −0.0175 | +0.0115 | 0.0184 | 0.0286 |
| LJI308 | 0.9000 | 0.8390 | 0.8110 | 0.8395 | −0.0285 | +0.0280 | 0.0808 | 0.0873 |
| Paclitaxel | 0.6150 | 0.6725 | 0.6755 | 0.7593 | −0.0838 | −0.0030 | 0.0089 | 0.0068 |

The `0.0195` mean C1 drop is concentrated primarily in four drugs (`Fulvestrant`, `Ribociclib`, `Irinotecan`, `Capivasertib`, each dropping 9–10.5 pp), while 14 of the 24 drugs retain `M1 ≥ 0.95` under DepMap bulk and 5 drugs score slightly higher under DepMap bulk (notably `Paclitaxel`, +8.4 pp).

---

## 5. Limitations (Must Accompany Any Mention of This Result)

1. **Single cell line (A549, lung adenocarcinoma):** This test cannot speak directly for thyroid cancer lines, nor does it test unseen-line generalisation. Because A549 and these 24 drugs come from Tahoe-100M (CellGemma's training corpus), CellGemma may rely heavily on memorised drug-level or A549-specific priors even when the control `Source:` list shifts to DepMap bulk (which may cushion bulk-input degradation more strongly on A549 than on unseen thyroid lines).
2. **Tahoe-100M well-dependence (recorded 3 Dec 2026):** As noted in `notes/PREREG_INPUT_SHIFT.md` (alphaXiv `2611.01604`, abstract-level note), pooled cell lines sharing a Tahoe well are not independent observations. This limits how far Tahoe pseudobulk DE reflects pure A549-specific ground truth, though all three arms are evaluated against the same measured profiles so the within-drug arm comparison is not biased by it.
3. **Ceiling effect on M1:** Because M1 averages `0.932–0.936` (median `0.975–0.978`, with 7 drugs at `≥ 0.999` in Arm M), M1 has limited headroom at the top; small drops in M1 near 1.0 are bounded by ceiling effects, though Arm D's M3 (which has no ceiling at `0.053–0.063`) did not degrade at all (`0.0625` vs `0.0529`).
4. **No viability / sensitivity test here:** This test measures agreement with Tahoe ~24 h transcriptional DE only, not GDSC 72 h viability or clinical response.

---

## 6. Artifacts & Checksums

- Raw 720-row outputs: `results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv` (`da689069…413ab0`)
- Run metadata (pod ID redacted): `results/EXPLORATORY_input_shift/run_state.json`
- Analysis outputs:
  - `results/EXPLORATORY_input_shift/analysis/EXPLORATORY_summary.json`
  - `results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_drug_metrics.csv` (`6e75ebcb…38aa041`)
  - `results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_generation_metrics.csv` (`901ec42d…b2ec6f`)
- Inputs & measured truth: `results/EXPLORATORY_input_shift/inputs/inputs_manifest.json`, `results/EXPLORATORY_input_shift/truth/truth_manifest.json`
