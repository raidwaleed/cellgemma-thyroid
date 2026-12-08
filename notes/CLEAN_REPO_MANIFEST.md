# Clean public repository: manifest and plan

**Status: PLAN ONLY. Nothing has been published, pushed, created or committed by this document or by `scripts/build_clean_repo.py`.** EXPLORATORY project, public data only, no wet-lab work, no medical advice.

Prepared 2026-12-08 against the working tree of the current branch (881 tracked files, 97 commits at the time of counting). If more commits land, re-run the classification before use: the build script copies only the explicit allowlist and does not notice new files.

## 1. Purpose
The owner may later publish a separate repository holding only the rigorous, pre-registered work. This file (a) classifies every tracked file, (b) records what was screened and found, (c) states what the git history contains and what that means for publishing, (d) drafts the README, and (e) lists the owner decisions and the hand steps. The tool is `scripts/build_clean_repo.py` (allowlist embedded, no globs, no git, no network).

## 2. Counts
| Class | Files | Size |
|---|---|---|
| INCLUDE (copied by the script, plus a generated `README.md` and `MANIFEST.sha256`) | 399 | 206.4 MB |
| EXCLUDE | 367 | 100.5 MB |
| OWNER DECISION (not copied until decided) | 115 | 9.3 MB |
| Total tracked | 881 | 316 MB |

One included file is over 50 MB (`results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_tahoe_matched_lines_3drugs_3doses.parquet`, 55.7 MB; the host warns above 50 MB and blocks above 100 MB). Other large included files: 24.8 MB and two 17.7 MB parquet tables in the same track, 14.5 MB and 7.7 MB raw model outputs of the original benchmark.

## 3. The original frozen Paper-1 benchmark materials: recommendation INCLUDE
The frozen set is the pre-registration `notes/PREREGISTRATION.md`, the runner `notebooks/run_cellgemma.py` (and its copy in `run_bundle/`), `run_bundle.zip`, `drug_panel.csv` (and copy), two notebooks, `data/genesets/preregistered_genesets_frozen.json` and `scripts/score_cellgemma_outputs.py`. Recommendation: **include**, because:
1. `FROZEN_SHA256SUMS.txt` can only be checked if these files are present; all 10 entries verify in the clean build.
2. The first benchmark is the project's one clean null (T = -0.013, p = 0.399) and is cited in `SUMMARY.md`; readers need its rules and runner to judge it.
3. The held-out and input-shift runners are built on the frozen runner (`modal/cellgemma_core.py` is included for that reason).
4. All are small (about 1.1 MB without the zip contents) and none is on the corrections register.

Also included for Paper 1: `results/step4_full142/` (analysis, tables, figures), `results/full142_combined/` scores, the two raw-output tables, `notes/STEP4_DEVIATIONS.md`, `results/testB_B0/`, `scripts/step4_compare_gdsc.py` and `scripts/step4_summary_table.py`. Excluded for Paper 1: the manuscript draft and PDF, the data-build scripts (steps 1 to 3) and the third-party data tables they read (see owner decisions Q3), pod logs and shards.
Caveat: `PAPER_DRAFT.md` line 19, 200, 202 and 252 use "real laboratory" for Tahoe-100M (register, "Not corrected here"); the draft is excluded, so this does not travel.

## 4. INCLUDE (399 files)
| Group | Files | Why |
|---|---|---|
| `SUMMARY.md`, `notes/CORRECTIONS.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`, `LICENSING.md`, `requirements.txt`, `.gitignore` | 7 | Summary with nulls, the register that supersedes overstated wording, licences as chosen (not changed) |
| Frozen Paper-1 set (section 3), including `run_bundle/` (15 files) | 26 | Hash verification and provenance |
| Paper-1 results and scripts (section 3) | 27 | Headline null behind the summary |
| 13 pre-registrations and 11 hash companions (`notes/PREREG_*`; not the Study 2 plan) | 24 | The rules, written before the analyses |
| `notes/EXPLORATORY_PRIOR_ART_CELLGEMMA*.md`, `EXPLORATORY_CITATION_CHECK.md`, `EXPLORATORY_NOTE_aggregation_invariance.md`, `DESIGN_INPUT_SHIFT_LAW.md` | 5 | Prior-art scope notes with stated limits; design note; already corrected in place |
| `results/EXPLORATORY_heldout_mixseq/` and `_followup/` | 71 | Held-out model test: tables, raw outputs, truth, analysis write-ups |
| `results/EXPLORATORY_atc_*` (dependencies, patient expression x2, drug sensitivity, adhesion x2, BRAFi, genotype, public_data) | 124 | Six disease-side tracks with write-ups |
| `results/EXPLORATORY_input_shift/`, `_input_shift_law/`, `_component_test/` | 78 | Pre-registered A549 input-shift tests and addenda (the law write-up carries its own post-review corrections) |
| Analysis, build, fetch and runner scripts for the tracks above (30 in `scripts/`, 4 in `runpod/`, `modal/cellgemma_core.py`; the scorer is counted in the frozen set) | 35 | Code that produced the tables |
| `tests/test_EXPLORATORY_input_shift.py` | 1 | Passes (section 6) |
| `data/genesets/h.all.v2026.1.Hs.symbols.gmt` | 1 | Read by the patient-expression script; terms per repo note only (Q3) |

Exact paths: the `ALLOWLIST` tuple in `scripts/build_clean_repo.py`.

## 5. EXCLUDE (367 files) and OWNER DECISION (115 files)
| Excluded group | Files | Reason |
|---|---|---|
| Files named in the "Locations" blocks of `notes/CORRECTIONS.md`: `CONTEXT.md`, `notes/PAPER2_*` (md, pdf, red-team audit), `PREREG_ALPHAGENOME2.md`, collaborator pack, Study 2 to 5 write-ups, scripts, tests, JSON/CSV/PDF/PNG, the explorer page (44 in all; 1 of them, `notes/DATA_PROVENANCE.md`, sits in the owner-decision group) | 43 | Overstated wording (C-1 to C-6); the script fails if any is present |
| Rest of Studies 2, 2B, 3, 3B, 3C, 3D, 4, 5: results, code, plotting, tests, Study 2 plan hash | 127 | Same family of claims; AlphaGenome outputs carry non-commercial terms; hospital-count and novelty claims |
| `EXPLORATORY_alphagenome2_gate0`, `cart_immune_bridge`, `tahoe_gdsc2_ceiling` and their code and tests | 47 | Listed or dependent on listed work; trial-record JSON with third-party contact lines; paid-API content |
| Manuscript drafts and PDFs, unsent messages, hand-off prompt, release checklist, manuscript PDF builder | 7 | Unpublished drafts and private planning |
| Third-party verbatim copies: `notes/cellgemma/` (model card, config, report text with author contact lines), `notes/space_ref/` | 9 | Third-party copyright; contact details |
| Infrastructure: `diag/`, other `runpod/` and `modal/`, `fidelity/`, `results/runpod_speedtest/`, pod logs and shards, non-frozen notebooks | 86 | Engineering, vendor and cost detail; no result |
| Operational and background notes: `COMPUTE_PLAN`, `MORE_GPU_OPTIONS`, `PAID_GPU_OPTIONS`, `KAGGLE_RUNBOOK`, `FP16_DIAGNOSIS`, `NOVELTY_CHECK` (novelty from one-query searches, cf. C-4), `EXPLORATORY_OTHER_GOOGLE_MODELS` | 7 | Vendor pricing, runbooks, novelty framing |
| `data/` third-party raw tables (CCLE, DepMap models, GDSC, passports, MSigDB c2, seen-set metadata) | 28 | Redistribution terms not verified; re-fetch instead |
| `README.md` (stale: private banner, Paper 2, hospital claims), `STEP2_README.md`, `STEP3_README.md`, Paper-1 data-build steps 1 to 3, the build script itself | 13 | Stale framing, or need excluded data |

Owner-decision files (not copied): 115. Groups: derived third-party tables under `data/processed/` and `data/panel/` (56 files, inputs of step 4 and of one included test); `notes/DATA_PROVENANCE.md` (listed in the register); 15 files of `results/step4_comparison/`; post-hoc follow-ups not reviewed here (`results/EXPLORATORY_a549_s1_viability/`, `_mechanistic_diagnostics/`, `_gpnmb_audit/`, their scripts and `notes/EXPLORATORY_GPNMB_AUDIT.md`); `results/EXPLORATORY_nonlinear_viability_ceiling/` and the Paper-1 re-draw figures (depend on the listed ceiling analysis); the pilot output; `notes/LITERATURE.md`, `notes/GDSC_SENSITIVITY_TABLE.md`; patient-level calls; one third-party table copy; the frozen-notebook builders and their tests (need torch or excluded data). The full list is the `OWNER_DECISION` tuple in the script.

## 6. Build and test result (test output only under the scratchpad build directory)
`python3 scripts/build_clean_repo.py --out <scratch>/out`: copied 399 files (206.4 MB), exit 0, screens passed; 23 hash checks ok (10 frozen sums, 13 companion entries), 0 mismatches. Refusals verified: `--out` inside the repo (exit 2) and non-empty `--out` (exit 2). A planted test (email-like string, key-like string, PDF, corrections-listed path) was caught on all four screens.
Self-tests run inside a copy of the clean build (venv with pandas/scipy/pyarrow; the git-ignored fetch caches `data/cellgemma_assets/` and one `.npz` were copied in because those are untracked inputs, not excluded files):
| Script | Result |
|---|---|
| `EXPLORATORY_atc_adhesion_replication_analyse.py` | PASS |
| `EXPLORATORY_atc_brafi_resistance_analyse.py` | PASS (19 checks) |
| `EXPLORATORY_atc_dependencies_analyse.py` | PASS |
| `EXPLORATORY_atc_drug_sensitivity_analyse.py` | PASS |
| `EXPLORATORY_atc_genotype_dependencies_analyse.py` | PASS |
| `EXPLORATORY_atc_patient_expression_analyse.py` | PASS |
| `EXPLORATORY_heldout_mixseq_analyse.py` | PASS (needs git-ignored `data/cellgemma_assets/`) |
| `EXPLORATORY_heldout_followup_analyse.py` | PASS (also needs the git-ignored `run_inputs/crossover_pool_expression.npz`; without it, FileNotFoundError) |
| `notebooks/run_cellgemma.py` | NOT RUN (needs torch, not installed) |
| `tests/test_EXPLORATORY_input_shift.py` | 7 passed, 1 skipped; if the asset cache is present the skipped test runs and fails because it reads `data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv` (owner decision Q3) |
Removed from INCLUDE after testing: `build_run_notebooks.py` (asserts 13 inputs in `data/processed/`), notebook-cell modules, `t4_load.py` and three tests (need torch/transformers or excluded data).
The 8 pre-registered ATC and held-out analyses pass their self-tests with no excluded tracked file missing; the dependence on git-ignored caches is the same as in the source repository.

## 7. Screening results by category (every tracked file; values never reproduced)
Method: regex scans of all text, gz and zip members, byte-level scan of parquet, `pdftotext` for all 17 PDFs (all readable). Not text-searchable: 20 PNG, 1 xlsx (`data/gdsc/Cell_Lines_Details.xlsx`), parquet content beyond byte scan.

| Category | Findings |
|---|---|
| (a) Contact details of third parties | e-mail: `notes/cellgemma/cellgemma-report.txt:18` ([email redacted] x2, author contact line); `results/EXPLORATORY_study3_full_scope_multiomic/EXPLORATORY_treg_study3_clinical_fda_patent_audit.json:28` ([email redacted] and a labelled phone number, from a trial record). Both files are EXCLUDED. No researcher-contact list, postal address or other phone found. Third-party names appear only as citations. Owner's own name: in 46 tracked files (copyright line, pre-registrations, notes), in 4 commit identities. |
| (b) Secrets | No API key, token, private key, SSH key, password, bearer value or pod URL matches at HEAD. Pod identifiers and account balances are `[redacted]` in six `run_state.json` files. Absolute home paths: `notes/DATA_PROVENANCE.md:11`, `notes/PAPER2_REDTEAM_AUDIT.md:84` (both excluded). Compute-account balance figures remain in 4 INCLUDED files: `results/EXPLORATORY_heldout_mixseq/ANALYSIS.md:54`, `results/EXPLORATORY_heldout_mixseq_followup/ANALYSIS.md:118`, `results/step4_full142/ANALYSIS.md`, `notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md` (hash-pinned). The script reports these as a warning (Q5). |
| (c) Third-party material | PDFs: 17, none is a third-party paper (3 manuscript/collaborator PDFs and 14 project figures); all excluded. Verbatim third-party text: `notes/cellgemma/README.md`, `notes/cellgemma/cellgemma-report.txt` (717 KB), `notes/space_ref/*`: excluded. Datasets in INCLUDED files and their terms: Tahoe-100M derived tables (CC0 1.0, confirmed on the provider page fetched 2026-12-08); cBioPortal-derived aggregate frequencies (cBioPortal FAQ page fetched: ODC Open Database License, some studies restrict commercial use; per-study terms for the two thyroid studies not verified); DepMap-derived tables and the DepMap-based run inputs (portal terms page fetched states no licence text; repo note `DATA_PROVENANCE.md` says CC BY 4.0, not verified); MSigDB Hallmark file (repo note says CC BY 4.0, not verified); PRISM, GDSC, CTRPv2 per-entry tables in `results/EXPLORATORY_atc_drug_sensitivity/` (about 6 MB, terms not verified); MIX-Seq pseudobulk truth parquet (terms not verified); raw CellGemma outputs (model licence per repo note Apache-2.0, not verified). `LICENSING.md` already states these are outside the project licences. |
| (d) Corrections-listed files | 44 tracked files; none copied (43 EXCLUDE, 1 owner-decision); `CORRECTIONS.md` itself is included. Included files carry no listed wording; a keyword scan of the output for "proves", "causally", "real-patient", "independent hospitals" finds only quotes in the register and negations. |
| (e) Drafts and collaborator packs | `notes/PAPER_DRAFT.md`, `PAPER_OUTLINE.md`, `PAPER2_*` (md, pdf, red-team audit), `PAPER1_*.pdf`, `WETLAB_COLLABORATOR_PACK.*`, `notes/drafts/` (2 unsent messages, now carrying placeholders), `RELEASE_READINESS_CHECKLIST.md`: all excluded. |
| (f) Assistant or tool names in prose | 22 files at HEAD. In INCLUDED files (12): header lines of the pre-registrations and design note ("written by an AI assistant ... for the owner"), `results/EXPLORATORY_input_shift_law/line2/PHASE0_REPORT.md:36`, `results/EXPLORATORY_input_shift/run_state.json:4`. Pre-registrations and their companions are hash-pinned, so editing them breaks the hashes (Q4). |
| (g) Patient-level derivatives | `results/EXPLORATORY_atc_genotype_dependencies/design_inputs/patient_level_calls.csv` (per-patient IDs and calls from two cBioPortal studies): OWNER DECISION, not copied; `patient_frequencies.csv` (aggregate) included. Study 3C survival and per-patient tables, Study 5 subtype and per-patient tables: excluded. Raw cohort JSON is git-ignored. Study terms not verified. |

## 8. Git history
Searches over all refs (`git log --all`) for key and token patterns, private-key blocks, presigned-URL markers, bearer strings, pod URLs and pod IDs, e-mail-like strings, balances and absolute paths; plus all paths ever added.
| Finding (type) | Commits (short hash) | State at HEAD |
|---|---|---|
| Presigned third-party storage URLs (X-Amz query parameters, access-key IDs in the URL) | introduced `49b4994`, `a0c625b`; scrubbed `57e4ff9` | removed |
| Compute-account balances in run states and write-ups | `d9698d1`, `11886ed`, `57e4ff9`, `e9d4ee8`, `4148c97` | run states redacted; 4 included files still show balances |
| E-mail-like strings (third-party author and trial-record contacts) | `d9698d1`, `49b4994` | still present in two excluded files |
| Absolute home paths | `d9698d1` | in excluded files |
| API keys, tokens, private keys, passwords, pod URLs, unredacted pod IDs | none found | none |
| Files ever added but absent at HEAD | none | all history paths exist at HEAD, so history holds every excluded file |
| Commit metadata | 4 author identities, three of them assistants or bots (about 80 of 95 commits); 138 attribution lines in messages; commit `e378163` calls Study 2 "pre-registered" | cannot be edited |
**Verdict: a fresh-history export is required.** History contains the excluded files from the first commit, the presigned URLs, account balances, third-party contact strings, assistant-named authorship and an overstated commit message. Flipping visibility or pushing this history would publish all of it. Do not rewrite this repository's history; start a new repository from the build output.
Note: another process added commits to this branch while this work was running (a note on citations and an automatic snapshot of the build script). Re-run the classification before relying on counts.

## 9. Draft README for the clean repository (EXPLORATORY; no novelty claim)
The script writes the same text to `README.md` in the output:

```markdown
# cellgemma-thyroid (clean export)

**Status: EXPLORATORY. Public data and public model outputs only. No wet-lab work was done and no wet-lab validation exists. Nothing here is medical advice.**

This repository holds the pre-registered analyses of one computational project, with the analysis rules, their SHA-256 hashes, the code that ran them, and the result tables.

## What is in here
- An outside test of a published model (`google/cellgemma-e4b`): the original thyroid drug-sensitivity benchmark (frozen files), a held-out check on MIX-Seq cell lines, a follow-up on input platform and prompt dose, and two earlier input-shift tests on a lung line.
- Six analyses of public data on anaplastic thyroid cancer (cell-line dependencies, patient expression, drug sensitivity, an RNAi cross-check, BRAF-inhibitor resistance, genotype-context dependencies).
- Start with `SUMMARY.md` (five-minute summary, outcomes including nulls) and `notes/CORRECTIONS.md` (corrections register; read it with the original files).

## What is not in here
Raw third-party datasets (DepMap, GDSC, PRISM, GEO, cBioPortal and others) and model weights are not redistributed; scripts fetch them from the providers. Earlier studies whose wording is overstated (listed in `notes/CORRECTIONS.md`) are left out of this repository. Paths named in the corrections register may therefore not exist here.

## Check the record
```bash
sha256sum -c MANIFEST.sha256          # every file in this export
sha256sum -c FROZEN_SHA256SUMS.txt    # files frozen by the first pre-registration
sha256sum -c notes/PREREG_ATC_DEPENDENCIES.sha256.txt   # one per pre-registration
```
Each `notes/PREREG_*.sha256.txt` pins one pre-registration file. Note: the companion for `PREREG_INPUT_SHIFT_LAW` carries a free-text annotation after the file name, so `sha256sum -c` cannot open it as written; compare its hash by hand.

## Self-tests (CPU, no network)
Analysis scripts offer `--selftest`; see `scripts/`. Tests: `pytest tests/` (needs the packages in `requirements.txt`; some tests need `torch` and `transformers`).

## Limits
Small samples (7 anaplastic thyroid cancer lines in CRISPR screens), cell lines are not patients, tests across tracks are not independent or corrected jointly, and a Study-1-style score is not an effect size. No claim of novelty is made; searches for prior work were limited and are described in the prior-art notes.

## Licence
Code: MIT (`LICENSE`). Text, tables and figures made by the project: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Third-party data and model weights keep their own terms; see `LICENSING.md`.

## Authorship and assistance
Author: Raidh Shaaz Waleed. Contact: [owner to add a public address of their choice].

This project was carried out by the author using Claude, an AI assistant made by Anthropic. Under the author's direction, Claude wrote the code, drafted the pre-registrations, ran the analyses and drafted the text, and separate Claude sessions were used to check numbers and wording independently. The author decided what to test, approved spending and publication, and takes responsibility for the content. No wet-lab work was done and no wet-lab validation exists.
```

## 10. Decisions the owner must make
1. **Fresh export or not at all.** Confirm that the public repository starts from `scripts/build_clean_repo.py` output with a single new commit (section 8).
2. **Authorship and assistance disclosure.** DECIDED by the owner on 2026-12-08: the work is disclosed as done by the owner using Claude (wording in section 9; contact address still to be added). The README had a placeholder. Decide the author line, contact (a public address of your choice, not one from this repo), affiliation, and wording of any disclosure of assistance used. `LICENSING.md` and `LICENSE` carry your name and are unchanged.
3. **Third-party tables and data (terms not verified).** Whether to ship: derived DepMap/GDSC/PRISM/CTRPv2 tables (about 6 MB drug-sensitivity per-entry tables plus run-input JSONs), the MIX-Seq truth parquet, the Hallmark file, raw model outputs, and the `data/processed/` and `data/panel/` derived tables (owner-decision group, needed by step 4 and one test). Alternatives: ship hashes plus fetch scripts only. Check each provider's terms yourself; the DepMap page fetched does not state a licence.
4. **Pre-registration files naming an assistant.** Follows from decision 2 unless the owner says otherwise: keep verbatim, since assistance is now disclosed openly. Original options: keep verbatim (hashes verify; honest disclosure) or drop those files (then the hash trail is lost). Editing them breaks the pinned hashes.
5. **Compute-account balances** in four included files: redact in the copy (breaks the hash of `PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md` only) or leave.
6. **Patient-level calls file:** include or not, after checking the two cBioPortal studies' terms.
7. **Held-over post-hoc follow-ups and notes** (owner-decision group): a549 S1 decomposition, mechanistic diagnostics, GPNMB audit, `LITERATURE.md`, `GDSC_SENSITIVITY_TABLE.md`. Each needs a review pass for wording before inclusion.
8. **Replace `notes/DATA_PROVENANCE.md`** (excluded as listed) with a short corrected provenance note.
9. **Keep `notes/CORRECTIONS.md` in the clean repository?** It cites paths that will not exist there; the README explains this. Alternative: a short statement of the exclusion instead.
10. **Existing hash companion quirk:** `PREREG_INPUT_SHIFT_LAW.sha256.txt` has text after the file name, so `sha256sum -c` cannot read it; the build script's check handles it. Decide whether to publish a corrected companion beside it.
11. **File size:** the 55.7 MB parquet exceeds the host warning threshold; keep, or replace with a fetch-and-verify step.
12. **Name of the public repository and its description** (neutral wording, no novelty claim).
13. **Unreviewed here:** the content of the included result tables beyond the screens, the five-minute summary's numbers (a separate number-check exists in the commit log), and the dangling references (114 references in 19 included Markdown files point to excluded files; read-only warning from the script).

## 11. Steps for the owner, by hand (instructions only)
1. Re-read sections 5 and 10; settle the decisions. If anything changes, edit `ALLOWLIST` in `scripts/build_clean_repo.py` deliberately and keep `notes/CLEAN_REPO_MANIFEST.md` in step.
2. Re-check the working tree is the commit you intend: `git status`, `git log -1`.
3. Build into a new empty directory outside the repository: `python3 scripts/build_clean_repo.py --out ~/cellgemma-thyroid-public`. Exit code 0 means the screens passed; non-zero lists file:line hits by type (no values).
4. In the output directory run `sha256sum -c MANIFEST.sha256` and `sha256sum -c FROZEN_SHA256SUMS.txt`.
5. Read the output yourself: `README.md` placeholders, `SUMMARY.md`, one analysis write-up per track, the warning categories the script printed (account balances, assistant names, overstatement words, dangling references).
6. Optionally run the self-tests listed in section 6 inside a copy.
7. Create an empty repository on the host, private at first, with no template files, under your own account. Do not reuse this repository.
8. In the output directory: `git init`, set `user.name` and `user.email` to the identity you want public, `git add -A`, one commit (message without attribution lines), `git remote add origin <new repo url>`, `git push -u origin main`.
9. On the host, check the file listing, the 55.7 MB file warning, and that the licence files display. Ask a second reader to look at it while private.
10. Only then change the new repository's visibility, when you are ready. Add the repository link to any message you send.
