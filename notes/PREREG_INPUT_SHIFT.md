# PRE-REGISTRATION III (EXPLORATORY): does a DepMap bulk input degrade CellGemma's gene predictions?

**Written:** 3 December 2026 (Asia/Makassar, UTC+8), by an AI assistant (Claude Code) for Raidh Shaaz Waleed.
**Status:** written, **not approved, not run.** No CellGemma output for any prompt in this document exists, and no
measured Tahoe expression has been downloaded. Nothing is spent until Raidh approves a specific figure (§8).
**Relation to other files:** `notes/PREREGISTRATION.md` stays frozen and untouched. This replaces Test B of
`notes/PREREG_FOLLOWUP.md`, whose held-out part B2 failed its feasibility gate (`results/testB_B0/B0_FEASIBILITY.md`).
**Label:** EXPLORATORY with respect to the original study, per `CONTEXT.md`. Unlike Test A, it is **blind**: the measured
data it compares against has never been loaded in this project, so its own result is not known to anyone writing it.

## 1. The question, and why it matters for the main result
For the 13 thyroid lines, CellGemma was prompted with a DepMap **bulk RNA-seq** profile rescaled to Tahoe's depth,
because no thyroid line is in any training source. But the model was trained on control **micro-pseudobulks** from
single-cell screens (preprint M.2: pseudobulked, library-size normalised, log1p; `Source:` = top 1,000 genes). That
mismatch is declared threat 1 in the original pre-registration, and it has never been tested.

If the bulk input degrades the model's gene predictions, the thyroid null may partly reflect *our input*, not the model
or the score, and the paper must say so. If it does not, that threat is answered and the null is about the step from
genes to viability. Either outcome changes how the paper is written, which is why this test is worth running.

## 2. Design: one cell line, three input arms, the same drugs
**Cell line: A549 only.** It is the only Tahoe line whose control profiles are distributed with the model (all 100
`tahoe` control profiles in `controls_sample.json`, frozen hash `3b8508d7…d935`, are A549 / CVCL_0023), and it is in
DepMap (ACH-000681). Building controls for other Tahoe lines would need the raw single-cell data (~100 GB), so other
lines are out of scope here. One lung adenocarcinoma line cannot speak for thyroid lines; that limit is restated
wherever this is reported.

**Drugs:** the 24 GDSC2 panel drugs that match a Tahoe drug by exact PubChem CID
(`results/testB_B0/tahoe_matched_gdsc2_panel_drugs.csv`), at **5 µM**, keeping those with a measured A549 5 µM result
(confirmed at gate G2). The list is fixed by data availability, not by any result.

**Three arms**, each differing only in the control profile placed in `Source:` (and the `Mean Global prediction:`
derived from it):
| Arm | Control profile | Generations per drug |
|---|---|---|
| **T** (training-like) | each of the first 10 A549 profiles in `controls_sample.json`, in file order (indices 0–9; fixed here, not chosen) | 10 (one per profile) |
| **M** (distribution-matched, not a training prompt) | the mean of all 100 shipped A549 profiles on the log1p scale | 10 (seeds) |
| **D** (our thyroid pipeline) | DepMap 26Q3 A549 log2(TPM+1) → TPM → renormalised over the 19,720-gene tahoe universe to depth 1,543 → log1p, by the **same code** as `scripts/step2d_build_model_inputs.py` | 10 (seeds) |

Arm M exists to separate two explanations. Arm T is as close as possible to the prompts the model was trained on (Tahoe
A549 with these drugs may well be training data). A drop from T to D could therefore mean "bulk input hurts" *or*
"any prompt that is not a memorised training prompt does worse". M is from the same distribution as T but is not any
single training prompt, so:
- D < M ≈ T → the **bulk input** is the problem;
- M ≈ D < T → **departure from exact training prompts** is the problem, not bulk per se;
- T ≈ M ≈ D → the input shift does not matter in this setting.

Everything else is fixed by the original pre-registration: model revision `6212145e…`, model-card prompt template,
tahoe `mean_delta_global.json` (hash `a1aede84…8407`), `Mean Global prediction = max(0, control + mean_delta_global)`,
temperature 0.7, top-k 64, top-p 0.95, `max_new_tokens = 1024`, native bf16. Seeds derived from (20261206, arm, profile
index, drug, replicate). 24 drugs × 3 arms × 10 = **720 generations**.

## 3. Measured truth
Tahoe-100M `metadata/pseudobulk_differential_expression/`, rows with `Cell_Name_Vevo = A549`, the drug, and
`concentration = 5.0`, fetched by row group (§3 of the B0 report). Restricted to the tahoe gene universe.
- Measured up set = the 100 genes with the largest `log2FoldChange` among genes with `padj < 0.05` and `log2FoldChange > 0`;
  measured down set likewise with the most negative. If fewer than 100 qualify, all that qualify are used; if fewer than
  20 qualify in either direction, the drug is dropped from M3 only (reported).
- If Tahoe has several A549 5 µM results for a drug (e.g. plates), the one with the most treated cells is used.

## 4. Metrics (per generation; generations with < 20 up or < 20 down genes are unscored, as in the main study)
With U, D = the first 100 predicted up and down genes:
- **M1 directional agreement (primary):** mean of (fraction of U with measured log2FC > 0) and (fraction of D with
  measured log2FC < 0), over genes present in the measured table.
- **M2 rank agreement:** Spearman between output position and measured |log2FC| over predicted genes with matching sign.
- **M3 overlap:** mean of Jaccard(U, measured up set) and Jaccard(D, measured down set).
Per (arm, drug) the metric is the mean over scored generations.

**Baseline G (drug-independent):** U_G and D_G = the 100 most positive and 100 most negative genes of
`mean_delta_global`, scored with the same metrics. It is the same for every arm and drug, and it is what the model is
told before anything drug-specific.

## 5. Tests
**V (validity gate, must pass for C1/C2 to be interpreted):** arm T versus Baseline G on M1. Per-drug difference, mean over
drugs, one-sided sign-flip permutation over drugs, 10,000 draws, seed 20261207; passes if p < 0.05 and the mean
difference > 0. If V fails, the model does not beat a drug-independent answer even with training-like inputs, C1/C2 are
reported but not interpreted, and the pipeline is checked for errors before anything else is said.

**C1 (primary):** M1(arm M) − M1(arm D) per drug; statistic Δ₁ = mean over drugs; one-sided (expected > 0) sign-flip
permutation over drugs, 10,000 draws, seed 20261208.
**C2:** M1(arm T) − M1(arm M), same procedure, seed 20261209.
C1 and C2 are Holm-adjusted together. A contrast is "supported" if Holm p < 0.05 and Δ > 0.
**Practical size, declared now:** a difference in M1 below 0.02 (two percentage points of directional agreement) is
called negligible whatever its p-value.
M2 and M3 versions of V, C1 and C2 are reported descriptively, without tests.

## 6. Interpretation, fixed in advance
| V | C1 (M − D) | C2 (T − M) | What we may say |
|---|---|---|---|
| fails | — | — | No interpretable result; check the pipeline. Nothing is concluded about input shift. |
| passes | supported | not | **The bulk input degrades gene predictions** in A549. Threat 1 becomes a likely contributor to the thyroid null and the paper must say so prominently. |
| passes | not | supported | Prompts that are not exact training prompts do worse, bulk or not. The thyroid predictions were made in that regime anyway (no thyroid training data), so the null cannot be pinned on bulk input specifically. |
| passes | supported | supported | Both effects; report both sizes. |
| passes | not | not | Input shift does not measurably matter here; threat 1 is weakened (in one lung line), and the thyroid null is more likely about the genes → viability step. |

No outcome is a claim about thyroid lines directly, about drug sensitivity, or about treating anyone.

## 7. Gates before anything is computed or spent
- **G1 — DepMap A549 expression (needs Raidh).** `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` (DepMap 26Q3) is not in
  this container; it was downloaded through a browser after accepting the DepMap Terms (`notes/DATA_PROVENANCE.md`), and
  only the 13-thyroid-line subset was kept in the repository. It will not be fetched by working around the Terms. Raidh
  either re-downloads it, or extracts the single A549 row (ACH-000681) and adds it with its source file's SHA-256.
  Substituting the older CCLE 2019 file is **not** allowed: arm D must match the thyroid pipeline exactly.
- **G2 — measured data present.** Index the Tahoe DE footers (free; ≈ 6 GB of range reads, ~20 min), confirm which of the
  24 drugs have an A549 5 µM result, fix the drug list, and write it down before any metric is computed.
- **G3 — frozen hashes.** `FROZEN_SHA256SUMS.txt`, `controls_sample.json` and `mean_delta_global.json` verify.

## 8. Cost and approval
720 generations. At the measured project rate (≈ $0.0035 per condition at R = 3, i.e. ≈ $0.0012 per generation, from
`results/rest_gdsc2_runpod/run_state.json`), the generations themselves are ≈ $0.85. Pod start-up (image pull, ~15.5 GB
weights) is proportionally larger on a run this small. **Requested cap: $3.** Nothing is rented until Raidh approves a
figure; the balance is read before and after, and the pod is terminated and confirmed gone at the end, as for the
earlier runs.

## 9. Order of operations and commitments
1. Raidh approves or rejects this document, and the budget, separately.
2. G1, G2, G3, each written down. 3. Generate (all three arms, one run). 4. Fetch measured data. 5. Compute V, C1, C2.
6. Append the result to this file in a dated section; never edit the text above.
- No metric, threshold, arm, drug rule, seed or test above changes once G2 is written down. Deviations are appended with
  date and reason.
- A null or opposite result is reported as such.
- Nothing from this test is published, posted or submitted without Raidh's explicit approval.

---
## Appended 3 Dec 2026 (WITA): approval and gates — text above unchanged
- **Design approved by Raidh** ("yes", 3 Dec 2026). The $3 budget is **not yet confirmed**, and nothing has been rented.
- **G3 PASS.** `FROZEN_SHA256SUMS.txt` 10/10 OK; `controls_sample.json` → `3b8508d7…d935` ✓; `decoders/tahoe/mean_delta_global.json`
  at revision `6212145e…` → `a1aede84…8407` ✓.
- **G2 PASS, drug list now fixed.** Footer-only index of all 1,026 Tahoe DE shards (`scripts/EXPLORATORY_tahoe_de_index.py`; no
  expression values read): 66,224 results, 50 lines, 379 drugs, doses 0.05/0.5/5 µM. **All 24 matched drugs have an A549 5 µM
  result.** Docetaxel has two (plates 6 and 14); per §3 the one with more treated cells is used: **plate 14** (2,292 cells vs 1,216).
  None of the 24 selected results spans a shard boundary. Full list: `results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv`.
- Implementation note, not a design change: some Parquet row groups straddle two results at a boundary, so each result's fetch
  range is widened by one row group per side and rows are filtered by (drug, line, concentration, plate) on read.
- **G1 OPEN.** DepMap 26Q3 `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` is still absent (`data/depmap_26q3/` holds only
  `Model.csv`). Arm D cannot be built until Raidh supplies it (or the A549 row ACH-000681 with the full file's SHA-256).

## Appended 3 Dec 2026 (WITA): an added limitation, no design change
A preprint found during a novelty search, "Cell lines that share a well are not independent observations in the
Tahoe-100M drug screen" (alphaXiv 2611.01604; abstract read only, not yet checked), argues that pooled lines in the same
Tahoe well are not independent. Our measured truth is Tahoe A549 pseudobulk DE, so its noise and any well-level effects
may not be independent of other lines. This affects how far the measured profiles can be read as A549-specific truth. It
does not bias the arm comparison: all three arms are scored against the same measured profiles. It must be listed in the
limitations of any write-up. The design, metrics and tests above are unchanged.

## Appended 4 Dec 2026 (~19:50 WITA): G1 PASS — Arm D built, text above unchanged
- **G1 PASS.** Raidh supplied `data/depmap_26q3/A549_26Q3.csv` (commit `5b9bda23aec161db8e80f36562f196320e75efe9`, 2 lines, 449,311 bytes, SHA-256 `9aefc211fdae2c0385c86e2d7f9ed90e73ac5c2e84462364f6926a9177683af9`), extracted from his browser-downloaded DepMap Public 26Q3 `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` after accepting the DepMap Terms.
- **Full source SHA-256 verified:** Raidh's reported full-file SHA-256 (`252d1fedc7014953b19ffe5d68151b4df973c8078b12c9e5ccd97e292548d177`) matches the recorded 26Q3 hash in `notes/DATA_PROVENANCE.md` identically.
- **Row and gene-column verification:** `ModelID == ACH-000681` (`SequencingID = CDS-E6386u`, `ModelConditionID = MC-000681-VvEX`, `IsDefaultEntryForMC = Yes`, `IsDefaultEntryForModel = Yes`); 19,218 protein-coding gene columns match the thyroid 26Q3 table identically, with 18,937 genes mapped into the 19,720-gene tahoe universe (15,838 non-zero after rescaling to exact depth `sum(expm1(ctrl)) = 1543.0`, `max_ctrl = 4.1727`).
- **Arm D built and verified** via `scripts/EXPLORATORY_input_shift_build_inputs.py` (exact `scripts/step2d_build_model_inputs.py` pipeline): `results/EXPLORATORY_input_shift/inputs/arm_D_profile.json` (SHA-256 `c824d6e8920bfb6d02c343b12f1dd97f18e3d27bc380cf4c799f97523f86794e`), manifest updated (`results/EXPLORATORY_input_shift/inputs/inputs_manifest.json`). All 288 unique prompts across Arms T (240), M (24), and D (24) pass frozen `build_prompt`/`wrap_turn` and pinned tokenizer checks (4,119–4,214 tokens, token 0 == `<bos>` id 2). Unit tests (`tests/test_EXPLORATORY_input_shift.py`): 8/8 passed.
- **Input-only descriptive note (no model outputs exist yet):** Top-1,000 `Source:` gene Jaccard overlap is 0.583 (mean) for T vs M, 0.144 (252/1,000 shared) for M vs D, and 0.119 (mean) for T vs D.
- **Budget status:** The $3 GPU cap is still **not yet confirmed** by Raidh. Nothing has been rented and no model output exists yet. All three gates (G1, G2, G3) now pass.

## Appended 4 Dec 2026 (~20:22 WITA): COMPLETED — Result (EXPLORATORY), text above unchanged
- **Budget approval & run:** Raidh explicitly approved up to $3 on Runpod (4 Dec 2026, ~19:52 WITA). All 720 generations ran on 1 × `NVIDIA A100-SXM4-80GB` Secure Cloud (`$2.19/hr`, CUDA ≥ 12.8, native bf16, `transformers 5.25.0`, `torch 2.8.0+cu128`, `11:55:52Z–12:19:18Z`, `1,410.6 s` pod wall, estimated cost **~$0.86** GPU + ~$0.003 disk). Pod deleted immediately after verifying byte-for-byte CSV SHA-256 (`da689069079565696ed2142c53c7dcf8e835d3c3c0686640982f4b1408413ab0`); `runpodctl pod list` confirmed empty (`[]`). Record: `results/EXPLORATORY_input_shift/run_state.json`.
- **Completeness:** 720/720 present (`0` missing, `0` duplicate, `0` extra), 720/720 (100%) scorable, 720/720 `finite_ok = 1`, 24/24 drugs eligible for M1, M2, and M3. Truncation at 1,024 tokens: Arm T `66.25%`, Arm M `70.00%`, Arm D `97.08%`.
- **Primary M1 (directional agreement, 24 drugs):**
  - Baseline G (`mean_delta_global`): `0.6925` (SD `0.1331`, median `0.7025`; random base rate `0.5000`).
  - Arm T: `0.9324` (SD `0.1023`, median `0.9750`).
  - Arm M: `0.9356` (SD `0.0976`, median `0.9777`).
  - Arm D (DepMap bulk): `0.9161` (SD `0.1077`, median `0.9620`).
- **Pre-registered tests (§5, 10,000 sign-flip permutations):**
  - **V (`T − G`, seed 20261207):** Δ = `+0.2399` (SD `0.1644`, median `+0.2252`, 22/24 positive), one-sided p = `0.0001` → **PASS**.
  - **C1 (`M − D`, seed 20261208):** Δ₁ = `+0.0195` (SD `0.0442`, median `+0.0070`, 17/24 positive, 5 negative, 2 zero), raw p = `0.0197`, **Holm p = `0.0394`** → **statistically supported**, **but below the declared 0.02 negligible-size threshold** (`|Δ₁| = 0.01946 < 0.02`).
  - **C2 (`T − M`, seed 20261209):** Δ₂ = `−0.0032` (SD `0.0120`, median `−0.0008`, 5/24 positive, 13 negative, 6 zero), raw p = `0.8856`, **Holm p = `0.8856`** → **not supported**.
- **Descriptive secondaries (no tests):** M2 mean `T = −0.0160`, `M = −0.0003`, `D = −0.0798`, `G = +0.1271` (`C1 M − D = +0.0796`). M3 mean `T = 0.0551`, `M = 0.0529`, `D = 0.0625`, `G = 0.0191` (`C1 M − D = −0.0096`; Arm D slightly higher than M and T).
- **§6 Interpretation:** Literally **Row 2** (`V` passes, `C1` statistically supported, `C2` not supported) **qualified directly by §5's negligible-size rule** (`Δ₁ = +0.0195 < 0.02`, median `+0.0070`; Arm D still retains `91.6%` M1, `+22.4` pp over Baseline G, and `0.0625` M3). Full report: `results/EXPLORATORY_input_shift/ANALYSIS.md`. Limits: single Tahoe-seen lung line (A549) and Tahoe-100M well-dependence (alphaXiv `2611.01604`). No frozen files changed (`FROZEN_SHA256SUMS.txt` 10/10 OK).
