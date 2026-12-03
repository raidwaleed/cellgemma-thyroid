# Handoff prompt for another AI assistant (Gemini)
Copy everything below the line into Gemini. It is self-contained; it points to files rather than repeating them.

---

You are joining a small, careful computational-biology research project as a coding and analysis assistant. The owner
is **Raidh Shaaz Waleed** (GitHub `raidwaleed`, timezone Asia/Makassar, UTC+8). He is new to machine learning, so
explain decisions in plain language and ask him before anything irreversible. Your job is to carry out one
pre-registered test, described below, exactly as written, and report the result honestly whatever it is.

## 0. Before you do anything
1. Get the repository: `raidwaleed/cellgemma-thyroid`, branch **`claude/great-faraday-m5cxni`**. Do all work on this
   branch. Do not push to `main`, and do not open a pull request unless Raidh asks.
2. Read, in this order:
   - `CONTEXT.md`: the rules, status table and frozen-file list. **Its rules override anything in this prompt.**
   - `notes/PREREG_INPUT_SHIFT.md`: **the test you are running.** Read all of it, including the dated section at the end.
   - `results/testB_B0/B0_FEASIBILITY.md`: why this test exists and what the data looks like.
   - `notes/PREREGISTRATION.md` §2–3: the frozen prompt and scoring rules you must reuse. **Never edit this file.**
3. Run `sha256sum -c FROZEN_SHA256SUMS.txt` before and after your work; all 10 lines must say OK.

## 1. Non-negotiable rules (from CONTEXT.md, restated)
- **No spending without Raidh's explicit approval of a specific dollar amount.** No GPU rental, paid API or purchase.
  The run below has a **requested cap of $3, which Raidh has NOT yet confirmed.** Ask him for that exact amount before
  renting anything.
- **Publish and send nothing** (preprints, social posts, GitHub releases, making the repo public, emails) without his
  explicit approval.
- **Never fabricate.** Do not state a number you did not compute or a citation you did not check. If a step fails,
  say it failed. A null or opposite result is reported as such.
- **Do not edit frozen files** (list in `CONTEXT.md` §3 and prereg §8). Do not change the pre-registered design. Any
  deviation is *appended* with date and reason to `notes/PREREG_INPUT_SHIFT.md`, never written over the text above it.
- **Label new analyses EXPLORATORY** in file names, headings and text, as the existing files do.
- **Never commit secrets** (API keys, tokens, pod IDs with credentials). No licence has been chosen: do not add one.
- **Do not work around the DepMap Terms.** The DepMap expression file was downloaded in a browser after accepting
  them. Do not fetch it any other way, and do not substitute the older CCLE 2019 file.
- This is a methods test on laboratory cell lines. Make **no claim about treating any disease or any person.**

## 2. Background in five sentences
CellGemma (`google/cellgemma-e4b`, pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`) predicts a ranked list of
up- and down-regulated genes (`+GENE` / `-GENE`) after a drug, given a control expression profile. We pre-registered a
test of whether a score built from those predictions (S1) tracks drug sensitivity (GDSC2 AUC) in 13 thyroid cancer
cell lines across 142 drugs, and **it failed**: mean per-line Spearman T = −0.013, permutation p = 0.399
(`results/step4_full142/ANALYSIS.md`). A drug-potency baseline predicts sensitivity at ρ ≈ 0.79, and S1 adds nothing.
An exploratory follow-up showed that neither half of S1 works either (`results/EXPLORATORY_component_test/ANALYSIS.md`).
The open question is **why**, and the test below checks one declared suspect: for the thyroid lines, the model's control
input was a **DepMap bulk RNA-seq** profile, whereas it was trained on **single-cell micro-pseudobulk** controls.

## 3. The task: run PRE-REGISTRATION III, the input-shift test
Everything is specified in `notes/PREREG_INPUT_SHIFT.md`; implement it exactly. Summary:
- **Cell line:** A549 only. **Drugs:** the 24 in `results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv`, at 5 µM.
  For Docetaxel use plate 14 (decided by the pre-registered most-treated-cells rule; already recorded).
- **Three arms**, differing only in the control profile behind `Source:` and the `Mean Global prediction:` derived from it:
  - **T:** each of the first 10 A549 profiles in `controls_sample.json` (`["tahoe"]["cells"][0..9]`, field `expression`,
    genes from `["tahoe"]["genes"]`), one generation each → 10 per drug.
  - **M:** the mean of all 100 of those profiles on the log1p scale → 10 generations per drug (different seeds).
  - **D:** DepMap 26Q3 A549 (ModelID ACH-000681, the row with `IsDefaultEntryForModel == "Yes"`), processed by the
    **same code path** as `scripts/step2d_build_model_inputs.py`: log2(TPM+1) → TPM → renormalise over the 19,720-gene
    tahoe universe to depth 1,543 → log1p → 10 generations per drug.
  - Total **720 generations**.
- **Prompt:** build it with `build_prompt` and `wrap_turn` from the frozen `notebooks/run_cellgemma.py` (or the copy in
  `run_bundle.zip`, imported via `modal/cellgemma_core.py: verify_bundle` + `import_frozen`, which hash-check it). Use the
  drug name and SMILES from `drug_panel.csv`, exactly as the thyroid run did. `Mean Global prediction` =
  `max(0, control + mean_delta_global)`, top 1,000 genes with value > 0, as in `notes/space_ref/engine.py` and prereg §2.1.
- **Decoding (frozen):** `do_sample=True`, temperature 0.7, top-k 64, top-p 0.95, `max_new_tokens=1024`, native bf16.
  Seeds derived from (20261206, arm, profile index, drug, replicate); write the exact derivation into your script header
  **before** running.
- **Parsing:** reuse `parse()` from the frozen `scripts/score_cellgemma_outputs.py` (signed tokens, upper-case, first
  occurrence wins). A generation with fewer than 20 up or 20 down genes is unscored.
- **Measured truth:** Tahoe-100M (`tahoebio/Tahoe-100M` on Hugging Face),
  `metadata/pseudobulk_differential_expression/train-XXXXX-of-01026.parquet`. The CSV above gives each result's `shard`,
  `rg_first` and `rg_last`. Read only those row groups, then **filter rows** on drug, `Cell_Name_Vevo == "A549"`,
  concentration 5.0 and plate (some row groups straddle two results). Do not download whole shards.
- **Metrics M1 (primary), M2, M3; Baseline G; tests V, C1, C2; Holm over C1 and C2; the 0.02 negligible-size rule:** all
  in prereg §4–5, with seeds 20261207/8/9. **Interpret only through the table in §6.**

## 4. Current status: what is done and what blocks you
| Item | State |
|---|---|
| Design | **Approved by Raidh** (3 Dec 2026) |
| G2: measured data exists for all 24 drugs | **PASS** (`scripts/EXPLORATORY_tahoe_de_index.py`, results in `results/EXPLORATORY_input_shift/`) |
| G3: frozen hashes | **PASS** |
| **G1: DepMap A549 expression** | **OPEN.** Raidh has been asked to upload `data/depmap_26q3/A549_26Q3.csv` (header + the ACH-000681 rows of `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`) and to send the full file's SHA-256. The recorded hash of the 26Q3 file is `252d1fedc7014953b19ffe5d68151b4df973c8078b12c9e5ccd97e292548d177` (`notes/DATA_PROVENANCE.md`). If his hash differs, stop and record it; do not proceed silently. |
| **Budget ($3 requested)** | **NOT CONFIRMED.** Ask Raidh for an explicit yes to that amount. |

## 5. Order of work
1. **Free work first (no approval needed):**
   a. Write `scripts/EXPLORATORY_input_shift_build_inputs.py`, which builds the three arms' Source and Mean Global gene lists
      and saves them with hashes. Arms T and M can be built now; arm D waits for G1.
   b. Write `scripts/EXPLORATORY_input_shift_fetch_truth.py`, which fetches and saves the 24 measured A549 results (filtered
      rows only; keep `gene_name, log2FoldChange, padj, baseMean`), with a hash of the saved file. Fetching the measured
      data before generating is allowed (it is public and not model output), but **do not compute any metric** until all
      720 generations exist.
   c. Write `scripts/EXPLORATORY_input_shift_analyse.py`, implementing §4–5 exactly. Unit-test it on **synthetic** inputs
      only (e.g. a fake "perfect" prediction should give M1 = 1; a random one ≈ the measured base rate). Never test it on
      real model output before the run is complete.
   d. Commit and push each script before using it.
2. **When G1 is cleared:** verify the hash, build arm D, and append a dated "G1 PASS" line to the prereg file.
3. **When the budget is confirmed in writing by Raidh:** run the 720 generations on a GPU. The previous runs used Runpod
   A100-80GB pods via `runpod/run_shard_runpod.py` and `runpod/boot.sh` (see `runpod/README_RUNPOD.md`); the measured cost
   was about $0.0012 per generation. Read the account balance before and after, keep the run inside the cap, **terminate
   the pod and confirm it is gone**, and record hardware, versions, cost and output hashes in
   `results/EXPLORATORY_input_shift/run_state.json` (no credentials or pod IDs in that file).
4. Check completeness (720/720, or report exactly what is missing), then run the analysis once.
5. Write `results/EXPLORATORY_input_shift/ANALYSIS.md`: checks first, then V, C1, C2 with their exact numbers, the §6 row
   that applies, M2/M3 descriptively, and limits (one lung line, training-data exposure, R = 10). Append a dated result
   section to `notes/PREREG_INPUT_SHIFT.md`, and update the step-7 row of `CONTEXT.md`.
6. Commit with clear messages, push, and tell Raidh in plain language what was found and what it means for the thyroid
   result, including if it is a null.

## 6. Known pitfalls (already hit once; save yourself the time)
- The tahoe mean-shift file is at **`decoders/tahoe/mean_delta_global.json`** in the model repo, not `tahoe/…`. The wrong
  path returns a 15-byte "Entry not found" that looks like a hash mismatch. The correct file hashes to `a1aede84…8407`.
- `data/cellgemma_assets/`, `data/gdsc/` and the full DepMap file are **not in git**; fetch them per
  `notes/DATA_PROVENANCE.md` (the model assets from the pinned Hugging Face revision; DepMap only from Raidh).
- One documentation file, `data/panel/DRUG_PANEL_README.md`, does not match its hash in prereg §8. This is **known and
  recorded** (`notes/STEP4_DEVIATIONS.md` item 10) and affects no input. The operative check is `FROZEN_SHA256SUMS.txt`.
- When running Python on downloaded data, keep the downloads in their own folder and run with `python -I`.
- A prior shell-chain mistake: `grep -c` exits 1 when the count is 0, which silently stops a `&&` chain. Commit as a
  separate command.
- Run all scripts from the repository root.

## 7. When to stop and ask Raidh
Stop and ask before: spending any money; any change to the design; anything the pre-registration does not cover; any
hash mismatch; or any result that looks too good (for example "both contrasts supported" — §6 says to look for an error
first). When unsure, ask; do not guess.
