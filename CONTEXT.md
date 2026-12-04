# CONTEXT.md — read this first (for AI assistants working on this repo)

Last updated: 5 Dec 2026, ~01:25 WITA (UTC+8). Status: **Study #1 (142 drugs, primary null; exploratory Test A, PRE-REGISTRATION III, 45-line Tahoe × GDSC2 linear & nonlinear ceilings, CAR-T/MHC-I bridge + AlphaGenome 2 masked-gene ablation, Gate-0 audit, Figs 1–4 + Supp Fig S1, and fully updated private manuscript draft `notes/PAPER_DRAFT.md`) DONE; Pre-Registered Study #2 on 19 real human Normal/PTC/ATC thyroid patients (`GSE193581`) × AlphaGenome 2 (`v2.1.0`) + AlphaGenome Atlas (`$0` CPU-only, strict 13-gene masking) DONE — ALL pre-registered aims (`H1a/b/c`, Primary `H2a`, `H3a`, `H3b`) PASSED.** Owner: Raidh Shaaz Waleed (GitHub: raidwaleed).

## 1. The project in one paragraph
We use Google DeepMind's **CellGemma** (`google/cellgemma-e4b`, Apache-2.0 model, Gemma 4 E4B, 7.73B params, 15.5 GB in bf16) to predict how **13 thyroid cancer cell lines** respond to drugs. The prompt is a ranked list of a line's top 1,000 expressed genes plus a drug SMILES string; the output is a ranked list of up (`+GENE`) and down (`-GENE`) genes. A **pre-registered score (S1)** turns that gene list into a "cell death/stress up, proliferation down" number. We compare S1 with **GDSC lab sensitivity** (GDSC2 AUC, release 8.5), then flag drugs where model and lab disagree. The end goal is a 10–12 page arXiv/bioRxiv-style paper plus this code.

This is an **exploratory external test**. CellGemma was not trained to predict viability. A null or opposite-sign result is a valid, reportable outcome.

## 2. The six-step plan and where we are
(Step names are summarised from the project notes; the authoritative design is `notes/PREREGISTRATION.md`.)

| Step | What | Status |
|---|---|---|
| 1 | Match GDSC and DepMap thyroid lines (13 lines), `scripts/step1_*.py` | DONE |
| 2 | Build drug panel (158 drugs), model inputs, frozen gene sets, scoring code, pre-registration (`scripts/step2*.py`, `STEP2_README.md`) | DONE |
| 3 | GDSC measured-sensitivity table (`STEP3_README.md`, `notes/GDSC_SENSITIVITY_TABLE.md`) | DONE |
| (run) | Model runs: pilot on Kaggle 2×T4 (12 conditions × R=3), then **tier A main batch** (50 drugs × 13 lines + 13 DMSO = 663 conditions, R=3 = 1,989 generations) on **Runpod, 2 Dec 2026, 2 A100-80GB pods, ~34 min, $1.82 total** | DONE — `results/tierA_runpod/cellgemma_raw_outputs.csv` |
| 4 | Score with the frozen scorer and compare S1 with GDSC2 AUC (per-line Spearman + permutation test, baseline B1, secondaries) per prereg section 4 | **DONE** (3 Dec 2026) — `results/step4_comparison/` (start with `ANALYSIS.md`), scripts `scripts/step4_compare_gdsc.py` and `scripts/step4_summary_table.py`, deviations in `notes/STEP4_DEVIATIONS.md`. **Primary test FAILED, see headline below.** |
| 4b | Remaining 96 GDSC2 drugs run (3 Dec 2026, 2x A100 Runpod, $4.37, approved cap $8; decided after the tier-A null) and step 4 repeated on all 142 | **DONE** — `results/step4_full142/ANALYSIS.md` (read first), run record `results/rest_gdsc2_runpod/`. **T = -0.013, p = 0.399, 8/13 lines negative: still null.** Only F2 flag: Epirubicin model-under in 8/13 lines (hypothesis). |
| 5 | Disagreement flags F1/F2/F3 per prereg section 5 | DRAFT only: `step5_F1/F2/F3_*.csv` and the last section of `results/step4_comparison/ANALYSIS.md`. These are hypotheses for follow-up, not findings. |
| 6 | Paper (10–12 pages) and public code release | **FULL PRIVATE DRAFT UPDATED (5 Dec 2026)** — all sections (§1 Abstract through §10 Checklist, now integrating pre-registered primary null + exploratory Test A, PRE-REGISTRATION III, mechanistic MT/Ribo/Tanimoto, 45-line Tahoe × GDSC2 linear + 5-family nonlinear ceilings, CAR-T/MHC-I surfaceome bridge + AlphaGenome 2 masked-gene ablation, Gate-0 modality cliff, Figs 1–4 & Supp Fig S1) written in `notes/PAPER_DRAFT.md`. **Open decision (Raidh's): whether to submit/publish at all, venue, authorship, licence, dataset release.** Needs his explicit approval to publish anything. |
| 7 | Follow-up tests (`notes/PREREG_FOLLOWUP.md`, `notes/PREREG_INPUT_SHIFT.md`) & `$0` EXPLORATORY mechanistic audits | **Test A DONE (EXPLORATORY, 3 Dec 2026)** — `results/EXPLORATORY_component_test/ANALYSIS.md`: neither component of S1 meets the rule (death CD: T −0.046, Holm p 0.353, 10/13; proliferation P: T +0.026, p 0.717, 6/13); CD's faint lean vanishes given B1 (partial +0.005). **Test B gate B0 DONE (3 Dec 2026)** — `results/testB_B0/B0_FEASIBILITY.md`: B2 (held-out) could not run. **PRE-REGISTRATION III (A549 input-shift test, EXPLORATORY) DONE (4 Dec 2026)** — `results/EXPLORATORY_input_shift/ANALYSIS.md`, run record `results/EXPLORATORY_input_shift/run_state.json` (1× A100-80GB Runpod, 23.5 min, est. ~$0.86 within approved $3 cap, pod deleted, 720/720 scorable). **V passes** (T vs G: Δ = +0.240, p = 0.0001; T = 0.932, M = 0.936, D = 0.916, G = 0.693); **C1 (M − D) statistically supported** (Δ₁ = +0.0195, median +0.0070, Holm p = 0.0394) **but below the pre-registered 0.02 negligible-size threshold** (and D has M3 = 0.0625 vs M 0.0529, though truncation jumps to 97.1% vs 66–70%); **C2 (T − M) null** (Δ₂ = −0.0032, Holm p = 0.8856). **Post-hoc $0 EXPLORATORY mechanistic & 45-line Tahoe-100M × GDSC2 ceiling audits DONE (4 Dec 2026):** (i) `results/EXPLORATORY_a549_s1_viability/ANALYSIS.md` (Link 1 works ρ=+0.37–0.46, Link 2 fails even on measured Tahoe A549 DE ρ=+0.093); (ii) `results/EXPLORATORY_mechanistic_diagnostics/ANALYSIS.md` (TPM length-norm floods top-100 bulk `Source:` with 21–28× ribosomal + MT genes; truncation >215 ruled out as S1 breaker; RDKit ECFP4 Tanimoto predicts thyroid repeat Jaccard ρ=+0.362 p=9.8e-6 yet Tahoe exact/near matches give wrong-sign S1 ρ=+0.137); (iii) `results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md` (45 lines × 39 drugs = 1,674 5 µM + 522 dose-matched real Tahoe DE profiles: frozen S1 null at 5 µM +0.034 and dose-matched −0.004; nested CV Ridge gives LOLO +0.543 [partial\|B1 +0.068, drug-ID memorization], LDO −0.044 [within-drug +0.340 line memorization], and **2D unseen-line+drug +0.020 p=0.444 [partial\|B1 −0.039]**; zero-shot transfer to unseen thyroid CellGemma recovers **+0.309 p=0.010** on 29 Tahoe drugs [partial\|B1 −0.007] but collapses to **−0.039** on 113 unseen drugs; unseen thyroid matches 45-line Tahoe consensus at **78.6% M1** [median 83.8%] and solves the Epirubicin F2 flag via 5 µM Pol-II/stress-gene shutdown seen in 82% of real Tahoe lines); (iv) publication-grade Figs 1–3 in `results/EXPLORATORY_figures/`. |
| 8 | Phase 2 (Study #2): AlphaGenome 2 (`alphagenome==2.1.0`) Gate-0 Feasibility Audit (`$0`, CPU-only, non-commercial API) | **EXPLORATORY GATE-0 DONE (4 Dec 2026)** — `results/EXPLORATORY_alphagenome2_gate0/ANALYSIS.md` + `fig_ag2_gate0_overview.{png,pdf}` (script `scripts/EXPLORATORY_alphagenome2_gate0.py`, 0 ML models trained on AG2 outputs). **Gate-0.1:** `0/13` Study #1 thyroid lines in AG2's 265-line catalog (9 thyroid primary/tissue conditions exist); somatic `TERT C228T`/`C250T` show massive follicular-enriched ATAC (`+0.749`/`+1.352`), while 3/5 GWAS tag SNPs (`rs965513`, `rs944289`, `rs2439302`) are near-null. **Gate-0.2:** Real Tahoe `plate3` 5 µM drugs separate cleanly above same-plate DMSO well noise (`Trametinib 2.17–2.41×, 95–99% LOO`, `p=0.001`), **BUT DepMap bulk TPM pseudocells of the same line (`A549`) suffer a `6.35–7.37×` modality cliff (`cosine=0.54`, farther than lung vs melanoma!)**, replicating Study #1's bulk-vs-scRNA input-shift failure in AlphaGenome 2. **Gate-0.3B:** Conditioning on real Tahoe single cells yields zero-shot promoter chromatin (`SC_ATAC` TSS ±500 bp — unobserved in Tahoe!) tracking real measured log2FC across 24 `line×drug×locus` pairs (`r=+0.495 p=0.014, ρ=+0.597 p=0.0021`; `SC_EXPR_DENOISED r=+0.680, ρ=+0.773 p=9.5e-6`), including `TERT` promoter closing (`-0.52` LOX-IMVI, `-0.36` A549 despite 0 UMI in A549 DMSO!) vs `+1.04` fake inflation on `A549 Bulk`. |
| 9 | Post-hoc EXPLORATORY follow-ups: CAR-T/MHC-I Surfaceome Bridge (`GPNMB`, `HLA-A`, `B2M`, `ICAM1`) & Nonlinear Viability Ceiling Stress-Test | **BOTH DONE (4 Dec 2026)** — (i) `results/EXPLORATORY_cart_immune_bridge/ANALYSIS.md` + `fig_cart_immune_bridge.{png,pdf}`: reconciles Study #1's single-agent viability null (`Link 2` fails) with DeepMind's Dec 1 thyroid CAR-T validation (`Link 1` works) — unseen-thyroid CellGemma vs 45-line Tahoe-100M reaches **`B2M ρ=+0.863`, `HLA-A ρ=+0.733`, `GPNMB ρ=+0.467 (p=0.014)`** (excl. Pol-II shutdown); **`Palbociclib`** induces `3/3` `GPNMB+HLA-A+B2M` with `0/3` `PD-L1` in `9/12` follicular-derived ATC/PTC/FTC lines while MTC line `TT` is `0/3`; AlphaGenome 2 **Masked-Gene Ablation** (zeroing all 4 genes in `adata.X`) proves **zero leakage (`r=0.9994, p=8.6e-34`)** and predicts full-plate Tahoe at `r=+0.483 (p=0.017)` (`SC_ATAC` alone `ρ=+0.26` n.s.); verified ClinicalTrials.gov/PubMed via Treg Valyu (`$0.023` total: `NCT04420754` AIC100, `NCT03975231`, `bioRxiv 10.1101/2020.06.18.157800`). (ii) `results/EXPLORATORY_nonlinear_viability_ceiling/ANALYSIS.md`: 5 model families (`Ridge`, `RBF-SVR`, `HistGBM`, `RandomForest`, `MLP`) × 3 split regimes (`LOLO`, `LDO`, `2D 5×5`) × 2 feature sets (`pca32`, `pathway11`): nonlinear trees/SVR extract a faint `+0.08–0.11` generic-potency signal on 2D unseen line+drug (`p≤0.0012`), **yet 0/5 model families recover personalized sensitivity (`partial\|B1` `-0.024..+0.023` all n.s., `within-drug` `-0.076..-0.025` all negative)**. |
| 10 | **Pre-Registered Study #2:** Primary Human Thyroid Cancer Dedifferentiation (`GSE193581`, `N = 19` patients: `5 Normal, 6 PTC, 8 ATC` + `4` Fibroblasts + `8` bulk ATC) × AlphaGenome 2 (`v2.1.0`) + Atlas (`$0` CPU-only) | **DONE (5 Dec 2026)** — Pre-registered & SHA-256 locked BEFORE downloading raw counts (`notes/PREREG_ALPHAGENOME2.md`, `notes/STUDY2_PREREG_SHA256.txt`); results in `results/STUDY2_alphagenome2_thyroid_patients/ANALYSIS.md` + `fig_study2_patient_progression.{png,pdf}`. **ALL pre-registered aims PASSED** (strict 13-gene masked-gene ablation, 0 ML models trained on AG2): **H1** (`H1a p=0.0021`; `H1b 100%` LOO on every stage pair, `p=0.0005`, LOO axis `ρ=+0.937 p=3.4e-9`; `H1c` DepMap bulk ATC `1.02–1.30×` farther from real ATC than Normal is from ATC, `p≤0.0021`); **PRIMARY H2a PASS** (masked TDS promoter `SC_ATAC` collapses `Normal +0.792 → PTC +0.155 → ATC −0.611`, `Fib −0.949`; **`ρ=−0.924, 1-sided p=8.2e-9`**, `MW ATC<Norm p=0.00078`, masked AG2 vs unseen empirical TDS RNA **`ρ=+0.895, p=2.4e-7`**; `6/7` TDS genes Holm `p=0.0054`, with honest **`SLC5A5` inversion spotlight**); **H2b** (`GPNMB +0.81` & `ICAM1 +0.55` open in ATC [RNA val `ρ=+0.52/+0.79`], flagging high Fibroblast stromal expression honestly; **`B2M` drops `ρ=−0.588, Holm p=0.032`** while `HLA-A` rises); **H3a PASS** (`TERT C228T` `19/19 > 0, p=1.9e-6`, PLUS **stage amplification in ATC `ρ=+0.708, p=0.00070`**); **H3b PASS** (Atlas `TERT` core promoter `1,503` SNVs: **`C250T #1/1,503 [100.00%ile]`**, **`C228T #3/1,503 [99.87%ile]`**). |

Tier A facts: 1,989/1,989 generations present; 4 of 663 conditions have no scorable generation (ML-1×Pyridostatin; B-CPAP×Camptothecin, Doxorubicin, LY2109761), so 659 conditions are scorable; ~95% of generations are format-scorable; ~94.6% hit the 1,024-token cap (truncated). `results/tierA_runpod/merge_report.json` has the diagnostics. 

### Step 4 headline (from `results/step4_comparison/ANALYSIS.md` and `step4_summary.json`)
- **The pre-registered primary test failed.** Mean per-line Spearman ρ between S1 and GDSC2 AUC = **+0.032** (expected sign was negative), one-sided permutation p = **0.645**, and ρ < 0 in only **7 of 13** lines. The success rule (mean ρ < 0, p < 0.05, ≥ 9/13 lines negative) was not met.
- **S1 adds nothing beyond the drug's average potency:** the baseline B1 (each drug's mean AUC over non-thyroid GDSC lines) correlates with thyroid AUC at mean ρ ≈ +0.78, and the partial correlation of S1 with AUC after removing B1 is ≈ −0.016.
- The model is not ignoring the drug (S1 varies with drug; low overlap between drugs' gene lists), its answers just do not track measured viability.
- Caveats: only tier A (50 drugs, 44–46 per line) was run, not all 142 GDSC2 drugs; 94.5% of generations hit the 1,024-token cap; the gene-activity-to-death link is an assumption. Everything beyond the primary test is exploratory or descriptive and labelled so in the files (`EXPLORATORY_*`).
- Remaining: Raidh decides whether to write a negative-result paper (step 6). Do not start publishing anything without his approval.

## 3. FROZEN FILES — do not edit
Hashes are in `FROZEN_SHA256SUMS.txt` (check with `sha256sum -c FROZEN_SHA256SUMS.txt`; run it before and after your work).

```
5c606fa6318e712a127db8418c128649d2c2b2d22284e7aa5dc69a2f8a857f04  notes/PREREGISTRATION.md
82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e  notebooks/run_cellgemma.py   (and the copy run_bundle/run_cellgemma.py)
1218abd85949863671c21a6aea44b97e4f0298ea15cd235e9e96d39fe0cf2e60  run_bundle.zip
3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02  drug_panel.csv   (and run_bundle/drug_panel.csv)
e37dffcefa224e21f93e66ef49e088b596ad2368ff51bc996e0e4c65a8b91e94  notebooks/cellgemma_kaggle_bf16.ipynb   (pilot notebook)
e71c6ff3496fdf21a3529ccae3b56f18aaf337c3bd3f01828fadb04574d9853f  notebooks/cellgemma_kaggle_main_tierA.ipynb
e7b2bed870af05d13dae381d78db6eb7b9188204f25480b236ccd996b7f01176  data/genesets/preregistered_genesets_frozen.json
3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05  scripts/score_cellgemma_outputs.py
```
Also frozen by the pre-registration (section 8): the step-2 scripts, `data/genesets/*.gmt`, and `data/processed/cellgemma_inputs_tahoe_scale/`. Treat them as read-only.

**The rule:** do not edit these files or change the pre-registered analysis (score definition, K=100, gene sets, GDSC measure, line/drug sets, tests). Deviations go in a dated "Deviations" section *appended* to the pre-registration by Raidh, not by editing it. **Any new analysis you add must be clearly labelled EXPLORATORY** (in file names, headings and any text you write).

## 4. Frozen run settings
`CONC_UM=5.0`, `TEMPERATURE=0.7`, `MAX_NEW_TOKENS=1024`, `SEED=20261202`, `R=3` repeats. Primary score: **S1 = CD + P** (death/stress share up minus down, plus proliferation share down minus up; see prereg section 3). Primary test: per-line Spearman ρ of S1 vs GDSC2 AUC, mean over 13 lines, drug-label permutation test (10,000 draws); expected direction is *negative*. Support for H1 needs mean ρ < 0, p < 0.05 and ρ < 0 in ≥ 9 of 13 lines.

## 5. Honesty rules (strict)
- **Never fabricate** numbers, citations, results, or "it probably shows…". If you did not compute it, do not state it. Label estimates as estimates and measured values as measured.
- State uncertainty plainly. Report null or opposite results as they are.
- **No wet-lab validation exists.** GDSC is a 72 h viability screen; CellGemma predicts a ~24 h transcriptional response. Linking predicted gene activity to cell death/sensitivity is an **assumption**, not something shown here.
- Known threats to validity are listed in prereg section 6 (input distribution shift, dose/time mismatch, stochastic decoding, truncation at 1,024 tokens, low per-drug power with n=13 lines). Keep them visible in any write-up.
- Check every reference you cite actually exists before using it.

## 6. Safety rules
- **Do not spend money** (no GPU rentals, no paid APIs, no purchases) without Raidh's explicit approval of that specific amount.
- **Do not publish or send anything** (arXiv/bioRxiv, X/social posts, GitHub releases, making this repo public, emails, forms) without Raidh's explicit approval.
- Never commit secrets (API keys, tokens, SSH keys). `.gitignore` blocks common patterns, but check yourself.
- No LICENSE has been chosen yet. Do not add one or claim one; ask Raidh.

## 7. About the owner
Raidh is based in Bali (WITA, UTC+8) and is **new to machine learning**. Explain things plainly and briefly, define jargon the first time, and say what you did and what it means. Give times in WITA.

## 8. How to reproduce and score
Python 3.13 was used. Run commands from the repo root (the scorer uses relative paths). Needs `pandas`, `numpy`, `scipy`.
```bash
sha256sum -c FROZEN_SHA256SUMS.txt                     # frozen files unchanged?
python scripts/score_cellgemma_outputs.py results/tierA_runpod/cellgemma_raw_outputs.csv results/my_scores
#   -> results/my_scores_per_generation.csv and results/my_scores_per_condition.csv
```
A parse-check of this exact scoring is saved in `results/tierA_runpod/score_parsecheck/`. The GDSC measured table for step 4 is `data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv` (AUC/LN_IC50 wide versions alongside). Step 4 is reproduced with `python scripts/step4_compare_gdsc.py` then `python scripts/step4_summary_table.py` from the repo root; it needs the raw GDSC2 8.5 file `data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv` (not in git, see section 10) — check the script header for exact inputs. Outputs are already committed in `results/step4_comparison/`.

Running the model itself needs a GPU (about 15.5 GB of weights in bf16; native bf16 on A100/H100 class). Tier A took ~34 min on 2 A100-80GB. Scripts: `runpod/` (what was actually used for tier A), `modal/` (an alternative, built and CPU-tested only, **never run on Modal**), `notebooks/` (Kaggle/Colab). Unit tests: `pytest tests modal/tests` (CPU only; some tests need files that are not in git, see below, and will fail or skip without them).

## 9. Where things are
| Path | What |
|---|---|
| `notes/PREREGISTRATION.md` | the frozen design (read it) |
| `notes/COMPUTE_PLAN.md`, `PAID_GPU_OPTIONS.md`, `MORE_GPU_OPTIONS.md` | compute decisions and prices (prices are from 2 Dec 2026) |
| `notes/DATA_PROVENANCE.md` | where each dataset came from and how to re-download |
| `notes/GDSC_SENSITIVITY_TABLE.md` | step-3 coverage/gaps of the GDSC table |
| `notes/FP16_DIAGNOSIS.md` | why plain fp16 fails for this model (bf16 is used) |
| `results/pilot/` | Kaggle pilot raw outputs (12 conditions, bf16 on 2×T4) |
| `results/runpod_speedtest/` | Runpod speed test (1 A100, 2 conditions B-CPAP × Docetaxel, Gemcitabine) |
| `results/tierA_runpod/` | **main batch** raw outputs, merge report, parse-check scores, per-shard CSVs |
| `results/step4_comparison/` | **step-4 output**: `ANALYSIS.md` (read first), `step4_summary.json`, per-line and per-drug CSVs, PNG plots, draft step-5 flags |
| `results/EXPLORATORY_input_shift/` | **PRE-REGISTRATION III** A549 bulk vs single-cell input-shift run (720 gens) + `ANALYSIS.md` |
| `results/EXPLORATORY_a549_s1_viability/` | Post-hoc A549 `Predicted Genes → S1 → GDSC2 AUC` decomposition + `ANALYSIS.md` |
| `results/EXPLORATORY_mechanistic_diagnostics/` | Bulk MT/ribosomal shift mechanism, truncation interleaving, and 142-drug RDKit ECFP4 Tanimoto audit + `ANALYSIS.md` |
| `results/EXPLORATORY_tahoe_gdsc2_ceiling/` | 45-line × 39-drug real Tahoe-100M × GDSC2 viability ceiling, dose-matching, LOLO/LDO/2D Ridge CV, zero-shot thyroid transfer, unseen-thyroid consensus M1, & Epirubicin F2 spotlight + `ANALYSIS.md` |
| `results/EXPLORATORY_figures/` | Publication-grade 300 DPI PNG + vector PDF figures (`fig1`–`fig3`) |
| `results/EXPLORATORY_alphagenome2_gate0/` | **Phase 2 Gate-0 Feasibility Audit** of Google DeepMind AlphaGenome 2 (`alphagenome==2.1.0`): thyroid catalog + 7 variants, `encode_cells` drug vs well-noise vs bulk-shift audit, `cell_conditioning=` drug × DNA chromatin predictions, `fig_ag2_gate0_overview.{png,pdf}`, & `ANALYSIS.md` |
| `results/EXPLORATORY_cart_immune_bridge/` | **Experiment #1**: CAR-T surfaceome (`GPNMB`, `ICAM1`) & MHC-I (`HLA-A`, `B2M`) induction across 142-drug thyroid CellGemma × 45-line Tahoe-100M × AlphaGenome 2 Masked-Gene Ablation + Treg clinical-trial audit + `fig_cart_immune_bridge.{png,pdf}` + `ANALYSIS.md` |
| `results/EXPLORATORY_nonlinear_viability_ceiling/` | **Experiment #2**: Nonlinear viability ceiling stress-test (`Ridge`, `RBF-SVR`, `HistGBM`, `RandomForest`, `MLP` × `LOLO`/`LDO`/`2D 5×5` × `pca32`/`pathway11`) on 45-line × 39-drug real Tahoe × GDSC2 + `ANALYSIS.md` |
| `notes/PREREG_ALPHAGENOME2.md`, `notes/STUDY2_PREREG_SHA256.txt` | **Study #2 locked pre-registration & SHA-256 hash** (written before downloading `GSE193581_RAW.tar`; keep unchanged!) |
| `results/STUDY2_alphagenome2_thyroid_patients/` | **Pre-Registered Study #2**: 19 real human thyroid patients (`GSE193581`: `5 Normal, 6 PTC, 8 ATC` + `4` Fibroblasts + `8` bulk ATC) × AlphaGenome 2 (`v2.1.0`) + Atlas (strict 13-gene masked ablation) + `fig_study2_patient_progression.{png,pdf}` + `ANALYSIS.md` + `STUDY2_summary.json` |
| `notes/STEP4_DEVIATIONS.md` | deviations from the preregistration at step 4 (the prereg file itself stays frozen) |
| `data/processed/` | thyroid expression subsets, per-line model inputs, GDSC step-3 tables |
| `data/panel/`, `drug_panel.csv` | the 158-drug panel and how it was chosen |
| `data/genesets/` | frozen gene sets (Hallmark, c2.cgp) |
| `diag/` | fp16/bf16 numerical diagnostics (small outputs only) |
| `fidelity/` | comparison plan vs the official HF Space (prepared, not run) |

## 10. NOT in this repo (re-fetch if you need it)
- Model weights (~15.5 GB): `huggingface.co/google/cellgemma-e4b` (not gated; file list and hashes in `runpod/files.txt`).
- `data/cellgemma_assets/` (tokenizer.json 40 MB, controls_sample.json 65 MB, tahoe/l1000/sciplex decoder files) and `run_bundle/tokenizer.json`: from the same HF repo; hashes in `runpod/files.txt` and prereg section 8.
- Raw GDSC downloads `data/gdsc/GDSC*_fitted_dose_response_*`: Cell Model Passports GDSC 8.5, e.g. `https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx` (URLs in `notes/DATA_PROVENANCE.md`). The step-3 tidy tables derived from them *are* in the repo.
- DepMap 26Q3 expression matrix `data/depmap_26q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` (395 MB; sha256 in `notes/DATA_PROVENANCE.md`; DepMap download requires accepting terms) and CCLE 2019 RSEM TPM gz. The thyroid-only subsets are in `data/processed/`.
- Third-party PDFs (the CellGemma preprint, GDSC data description): URLs in the notes.
- Large diagnostic arrays (`diag/*.npy`, `*.npz`, ~700 MB), virtualenvs, caches, Runpod staging bundles, and per-pod logs (omitted; pod ids redacted in `run_state.json`).
