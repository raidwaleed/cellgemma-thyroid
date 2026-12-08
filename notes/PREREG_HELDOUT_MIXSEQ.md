# PRE-REGISTRATION V — Held-out test of CellGemma on MIX-Seq cell lines (trametinib primary, dabrafenib secondary)

**Status:** DRAFT for the reviewer to freeze BEFORE any generation. EXPLORATORY; not part of Paper 1. Prepared by an AI
assistant (Claude Code) for Raidh at $0 (CPU only, public data). No GPU was used, no pod exists, nothing was published or
committed. No real model output exists for these inputs: the only runs were `CG_FAKE=1` dry runs (random fake gene
tokens) and synthetic analysis self-tests. This file carries no `.sha256`; the reviewer freezes it.
Repo state at preparation: HEAD `776678e967a0263bb20f80c3b9d01b0655fd0b09` plus new untracked files (listed in section 12).

## 0. What is already known (this is not a blind design)
The truth, the prep report (`results/EXPLORATORY_heldout_mixseq/PREP_REPORT.md`) and the **baseline scores of section 5 were computed before the run**
and are reported here as known values. No model output has been looked at. Everything the model produces is unknown.

## 1. Question
Does CellGemma (google/cellgemma-e4b), given a cell-line control profile from a line it was (as far as we know) never trained on, a
Tahoe-style prompt and a MEK or BRAF inhibitor, predict the measured differential-expression **direction** of that line's top
genes better than (H1) a drug-agnostic prior, (H2) a generic drug response taken from Tahoe-100M, and is its output cell-line
specific (H3)? "Held out" here means exactly: **the line is not in Tahoe-100M (by DepMap ID) and MIX-Seq is not among the ten
fine-tuning datasets listed in Google's report.** Google's split manifest is unpublished, so true absence from training is NOT established (section 10).

## 2. Data (all frozen by sha256)
| item | path | sha256 |
|---|---|---|
| MIX-Seq truth (expt 3 and 10) | `results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet` | `2eb0de0b0c0f930037f9c90a47b08910580058b3fbfdfe45336832b1dc547d00` |
| MIX-Seq controls (66 `_all` profiles used) | `data/cellgemma_assets/controls_mixseq_expt3.json` | `4cb17cbb978eb446c1c92a27f471f7fcf33f840ec8aa73b54c48238dce91a5a3` |
| controls provenance | `data/cellgemma_assets/controls_mixseq_expt3.provenance.json` | `92dc47cc8a107f49fe277411e2218bca7b345a75d403003ac4e5bbc041ad66b2` |
| drugs (name, SMILES) | `results/EXPLORATORY_input_shift/inputs/drugs_24.csv` | `8829ac8b8fae9c37033440254d0af4512e0c1823adf18790a83111f5cb01b6fc` |
| Tahoe DE index | `results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz` | `c6bd06758eca9f598e99b03cd8fd3156e854610150de8aaa12b41e463be8a86a` |
| Tahoe universe / controls | `data/cellgemma_assets/controls_sample.json` | `3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935` |
| mean_delta_global (Baseline G) | `data/cellgemma_assets/tahoe/mean_delta_global.json` | `a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407` |
| line labels and BRAF flags | `results/EXPLORATORY_heldout_mixseq/line_labels_cell_counts_and_mutation_flags.csv` | `744314d4b26f515706cb84b3027ed964742ae70ec3774d626ceb36bd09b33a7f` |
| frozen scorer | `scripts/score_cellgemma_outputs.py` | `3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05` |
| frozen run bundle | `run_bundle.zip` | `1218abd85949863671c21a6aea44b97e4f0298ea15cd235e9e96d39fe0cf2e60` |
| frozen prompt code | `notebooks/run_cellgemma.py` (in the bundle) | `82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e` |

MIX-Seq (McFarland et al. 2020, figshare 10298696): expt 3, 24 h, trametinib 0.1 uM, dabrafenib 0.1 uM, DMSO controls; 10x v2; pooled co-culture, SNP-demultiplexed;
truth = pseudobulk log2((CPM_treated+1)/(CPM_DMSO+1)) over QC-normal singlets, matched universe genes (details: PREP_REPORT sections 2-4).

## 3. Model run
* Model `google/cellgemma-e4b`, revision `6212145e0131d3744171739ea5232afc6aaa7c76`, native bf16; sampling `do_sample=True, temperature=0.7, top_k=64, top_p=0.95, max_new_tokens=1024`
  (asserted by the base runner at load). Same code path as the A549/HT-29 runs: base runner `runpod/EXPLORATORY_run_input_shift_runpod.py` (sha256 `ce335b506fe16010f6aa471c4533e086fc798a7b8116b10617a1e90251144d53`).
* Inputs: **one all-cell expt-3 DMSO profile per line** (`..._all` cell ids; NOT the 20-cell pools): sum of raw UMI over the universe, rescaled to 1,543, log1p. Prompt `Source` = top-1,000 genes by the repo rule
  (value desc, ties by upper-case symbol, > 0), asserted identical to the stored `prompt_sentence`; `Mean Global prediction` = top-1,000 of `max(0, expression + mean_delta_global)` (same `make_profile()` as the A549/HT-29 runs).
* **Prompt concentration 0.5 uM for both drugs** (MIX-Seq used 0.1 uM, a dose the model never saw in Tahoe; prep showed MIX-Seq trametinib agrees with Tahoe 0.5/5 uM better than 0.05 uM). Drug name and SMILES exactly as in `drugs_24.csv`:
  `Trametinib` / `CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1` (tahoe_drug `Trametinib (DMSO_TF solvate)`, gdsc id 1372) and
  `Dabrafenib` / `CC(C)(C)c1nc(-c2cccc(NS(=O)(=O)c3c(F)cccc3F)c2F)c(-c2ccnc(N)n2)s1` (gdsc id 1373).
* **Slots (328 generations):** arm `mx_tram` = trametinib x 66 usable lines x 3 reps (198: 186 HELD_OUT-line generations + 12 IN_TAHOE-line generations); arm `mx_dab` = dabrafenib x 65 usable lines x 2 reps (130).
  The one line usable for trametinib but not dabrafenib is MALME3M_SKIN. `profile_idx` = index of the line in the sorted list of 66 (file `run_inputs/line_table.csv`).
* **Seeds:** `slot_key = f"20261206|{arm}|{profile_idx}|{gdsc_drug_id}|{rep}"`, `slot_seed = crc32(slot_key) & 0x7FFFFFFF` (base-runner functions; full table in `run_inputs/slot_grid.csv`; first slot: `20261206|mx_tram|0|1372|0` -> 370131027).
  Per-call seed and batching exactly as the base runner (batches of <= 48 sorted by prompt length; call seed = crc32 of the joined slot keys). The sampled text of a slot therefore also depends on its batch neighbours; this is inherited and not "fixed" further.
* **Verified in a `CG_FAKE=1` dry run over the full grid** (outputs in the scratchpad, not in the repo): 328 rows, 328 unique (arm, profile_idx, drug, rep) keys, 328 unique slot seeds, `conc_uM` = 0.5 in every row, `cell_line` = MIX-Seq line name in every row (66 lines for `mx_tram`, 65 for `mx_dab`),
  and the runner preflight builds the real prompt with the frozen `build_prompt()` and asserts it contains `Concentration: 0.5 uM`, the drug name, the SMILES and the 1,000-gene Source line. Token lengths of the real prompts are NOT verified (no tokenizer in a fake run).
* Runner `runpod/EXPLORATORY_run_heldout_mixseq_runpod.py` (thin override: grid loader, slot count, per-slot concentration); inputs in `results/EXPLORATORY_heldout_mixseq/run_inputs/` (`MANIFEST.json` lists sha256 of `mixseq_profiles.json`, `drugs_mixseq2.csv`, `line_table.csv`, `slot_grid.csv`).
* Pod payload (only this): `run_bundle.zip`, `modal/cellgemma_core.py` (also copied to the work dir), `runpod/EXPLORATORY_run_heldout_mixseq_runpod.py`, `runpod/EXPLORATORY_run_input_shift_runpod.py`, and the `run_inputs/` directory as `inputs/`; weights in `/root/weights`.
  `python3 -u runpod/EXPLORATORY_run_heldout_mixseq_runpod.py --work /root/st --inputs /root/st/inputs --weights /root/weights --out-dir /root/out` (run id default `heldout_mixseq_runpod`).
  Output `/root/out/cellgemma_raw_outputs.csv` is copied unchanged to `results/EXPLORATORY_heldout_mixseq/raw/cellgemma_raw_outputs.csv`.
* **Budget:** one Runpod A100-80GB pod, hard cap **$0.70** total. Earlier runs of this runner family took about 1.7-1.8 s per generation on an A100-SXM4-80GB at 48 sequences per call (peak 50 GB), so about 10 minutes of generation for 328 slots plus model load and weight download (the README shows $2.19/h as a speedtest argument; the current price is not verified here).
  If the cap is reached before the grid is complete, the pod is stopped, the partial CSV is kept, and the analysis is run only with `--allow-incomplete` and labelled partial; no hypothesis is declared supported or unsupported from a partial set that lacks more than 10% of held-out trametinib lines.

## 4. Truth and scoring
* Truth: expt 3 only. Trametinib: 66 lines (62 HELD_OUT + 4 IN_TAHOE: J82, LoVo, MIA PaCa-2, NCI-H23). Dabrafenib: 65 lines (61 HELD_OUT + 4 IN_TAHOE). All have >= 40 QC singlets in both treated and DMSO (the minimum treated count is 48, the minimum DMSO count is 40).
  A gene is scored only if **counts_treated + counts_ctrl >= 50** (median 6,437 genes per line for trametinib, range 3,154-8,934). A549 and HT-29 are not used (expt 10 only, below 40 cells).
* Per generation (SHA-checked parser of PREREG III): signed tokens parsed with the frozen `parse()`; first 100 up and first 100 down genes after de-duplication; a generation with < 20 up or < 20 down genes is **unscorable** (excluded).
  **M1** = mean of (fraction of the listed up genes with measured log2FC > 0) and (fraction of the listed down genes with measured log2FC < 0), counting only listed genes present in the truth table (i.e. passing the >= 50 UMI filter); exact zeros count as misses.
* Line-level model M1 = mean of per-generation M1 over the scorable reps of that line (3 reps trametinib, 2 reps dabrafenib). A line with no scorable rep is dropped from the tests (and counted).
  If more than 10% of the 198 trametinib generations are unscorable, results are labelled "degraded output" and section 7 is applied descriptively only.
* Expected M1 of a gene list unrelated to the truth is 0.5 x (fraction of scored genes with log2FC > 0 + fraction with log2FC < 0), stored per line as `random_M1`; it equals 0.500 in every line (no exact zeros). Noise ceiling: cross-experiment trametinib M1 median **0.893** (IQR 0.840-0.913, 18 lines; a single-experiment truth is noisier on both sides) and across-line baseline **0.751** (PREP_REPORT 5.1).

## 5. Baselines (computed now, $0, known)
All scored per line against the same truth with the same M1 (script `scripts/EXPLORATORY_heldout_mixseq_build_inputs.py`; per-line table `baselines/EXPLORATORY_baselines_per_line.csv`; lists `baselines/EXPLORATORY_baseline_gene_lists.json`).
* **G** — drug-agnostic global prior: 100 most positive and 100 most negative genes of `mean_delta_global` (`build_baseline_g`).
* **DM** — "generic drug response": for each drug the mean Tahoe-100M DESeq2 log2FC at **0.5 uM** over Tahoe cell lines; up = 100 largest positive means, down = 100 most negative (ties by symbol).
  **DM5** (sensitivity): same at 5 uM. Rules fixed in the build script: drug families {`Trametinib`, `Trametinib (DMSO_TF solvate)`} and {`Dabrafenib`}; per (family, DepMap line, dose) one entry = the (drug name, plate) with most treated cells (ties: lowest plate, then name);
  a line enters only if that entry has >= 100 treated cells; per line a gene counts only with finite log2FC and baseMean >= 10; a gene needs >= 10 lines; mean over lines. Tahoe has 50 line names but 49 DepMap IDs (two names share one ID, one entry kept): trametinib 0.5 and 5 uM use 47 lines (NCI-H2122, NCI-H596 excluded for < 100 cells), dabrafenib 0.5 uM 46 lines (also NCI-H661), 5 uM 47.
  For the 4 IN_TAHOE lines the Tahoe line with the same DepMap ID is **left out** of the mean. Fetched by public range reads of the Tahoe parquet files; cache: `baselines/EXPLORATORY_tahoe_{trametinib,dabrafenib}_0p5_5uM_DE.parquet` (sha256 `e46510d6f8655caf83a9cb49f3983f94047b48dbd07bc46b521956497260106a` / `6eede4671232f9d79967f19120cfe68d08637f5f193ba7c6f29c64f05aa1ddff`).
  Top DM trametinib genes: down EGR1, SPRY4, EGR3, EGR2, DUSP6, ETV5 ...; up TNFAIP6, CFB, EDN2, SAA4 ... (sane MAPK-pathway response).
* NN (nearest Tahoe line) is not computed.

**Known baseline values (mean over lines; sd in brackets; min-max):**
| arm / population | n | random | G | DM | DM5 |
|---|---|---|---|---|---|
| trametinib, HELD_OUT (primary) | 62 | 0.500 | 0.509 (0.058; 0.403-0.700) | **0.771** (0.093; 0.462-0.921) | 0.765 (0.081; 0.474-0.919) |
| trametinib, IN_TAHOE (leave-line-out) | 4 | 0.500 | 0.541 | 0.809 (0.029) | 0.794 (0.069) |
| trametinib, all | 66 | 0.500 | 0.511 | 0.774 | 0.767 |
| dabrafenib, BRAF-flagged | 7 | 0.500 | 0.533 (0.049) | **0.442** (0.086; 0.310-0.553) | 0.344 (0.063) |
| dabrafenib, unflagged (not a scored population) | 58 | 0.500 | 0.549 | 0.463 | 0.390 |

Per line: IN_TAHOE trametinib (G / DM / DM5): J82 0.490/0.824/0.821, LoVo 0.601/0.843/0.854, MIA PaCa-2 0.525/0.780/0.806, NCI-H23 0.548/0.792/0.694. Thyroid trametinib: 8505C 0.512/0.743/0.711, CAL62 0.492/0.739/0.726.
Dabrafenib BRAF-flagged lines (G / DM / DM5): 22RV1 0.630/0.310/0.359, 8505C 0.481/0.474/0.239, A375 0.538/0.534/0.327, IGR1 0.531/0.379/0.351, MDA-MB-435S 0.500/0.553/0.393, SK-MEL-24 0.549/0.435/0.306, UACC-257 0.503/0.411/0.434.
Consequences already visible: (i) DM is the real bar (0.77 against a ceiling of about 0.89, so the headroom is about 0.12); G is at chance. (ii) **The Tahoe-average dabrafenib list scores below chance in BRAF-flagged lines** (0.44), possibly because it is dominated by BRAF-wild-type responses that point opposite to on-target inhibition (an unverified explanation); so H5 "model > DM" is a weak bar and is reported with descriptive comparisons against G and 0.5.

## 6. Hypotheses and tests
Primary population: the **62 HELD_OUT lines, trametinib**; per-line M1 = mean over reps; tests are over lines. Sign-flip permutation = `sign_flip_permutation_test` of PREREG III (10,000 random sign vectors, `numpy.default_rng(seed)`, one-sided mean > 0, p = (1 + #{perm mean >= observed - 1e-15}) / 10,001). "Supported" = mean difference > 0 and p < 0.05.
Bootstrap = percentile 95% interval of the mean over 20,000 resamples of lines with replacement, `default_rng(seed)`. A statistically supported difference with |mean| < 0.02 is flagged "negligible size" (as in PREREG III) and reported, but the label "supported" is unchanged.
* **H1 (validity):** model M1 > G. Per-line differences model M1 - G; sign-flip permutation, seed **20261221**.
* **H2 (the real bar):** model M1 > DM. Differences model M1 - DM; sign-flip permutation, seed **20261222**; plus the 95% bootstrap interval of the mean difference (20,000, seed **20261223**), reported as the effect-size interval (the decision is the permutation test).
* **H3 (cell-line specificity):** for each held-out line i, gap_i = M1(output for line i vs truth i) - mean over the other held-out lines j != i of M1(same output vs truth j) (per-generation M1, averaged over reps; lines without a scorable rep excluded on both sides). Supported if the 95% bootstrap interval of the mean gap (20,000, seed **20261224**) has its lower bound > 0.
  Properties fixed in advance: any line-independent list has a mean gap of exactly 0 (checked in the analysis on the DM list: `reference_fixed_DM_list_mean_gap` ~ 1e-17), so H3 has a clean null. Context only: the truth's own specificity is +0.142 (0.893 within-line vs 0.751 across-line).
* **H4 (descriptive, no test):** the 4 IN_TAHOE lines vs the 62 HELD_OUT lines on model M1 and on model minus DM (group means, per-line values, difference of group means). Purpose: to separate assay/dose shift (affects both groups) from unseen-line effects. n = 4 allows no inference.
* **H5 (dabrafenib, secondary, underpowered):** among the BRAF-flagged dabrafenib lines (flag `BRAF_MUT == 1` from the dataset's features file, as recorded by the prep; 7 lines: 22RV1, 8505C, A375, IGR1, MDA-MB-435S, SK-MEL-24, UACC-257), model M1 > DM (dabrafenib): sign-flip permutation, seed **20261225**;
  with 7 lines the smallest attainable p is 1/128 = 0.0078 and the test is underpowered. The flag does not say whether the mutation is V600E and was not verified (22RV1, a prostate line, is flagged); a sensitivity without 22RV1 (seed 20261227) is reported but is not a hypothesis. Dabrafenib truth in unflagged lines is not reliable (split-half M1 0.733 vs across-line 0.694) and is **not scored against**.
  Descriptive: mean pairwise top-100 Jaccard of the model's dabrafenib output between lines, within flag groups vs between groups (per line pair: mean over rep pairs of the average of up-list and down-list Jaccard; reported FF, UU, between FU, within-minus-between, and the same-line rep-to-rep value as context).
* **Thyroid lines** 8505C and CAL62 are reported individually and descriptively only (trametinib: model M1, G, DM, DM5, differences, H3 gap and rep values; dabrafenib only for 8505C, which is BRAF-flagged; CAL62 dabrafenib is not scored).
* Sensitivity (not a hypothesis): model M1 - DM5, sign-flip, seed 20261226.
* The analysis script implements exactly this: `scripts/EXPLORATORY_heldout_mixseq_analyse.py`; output `results/EXPLORATORY_heldout_mixseq/analysis/EXPLORATORY_heldout_summary.json`, `..._per_line.csv`, `..._per_generation.csv`, `..._H3_matrix_...csv`.

## 7. Interpretation rules (fixed now)
| H1 | H2 | H3 | Reading |
|---|---|---|---|
| no | no | any | No evidence that the model beats even the drug-agnostic prior on these lines. Because of platform shift, dose mismatch and one-replicate truth this cannot separate model failure from input/assay shift; H4 is then inspected descriptively. |
| yes | no | any | **On unseen lines the model adds nothing beyond a generic drug response.** (If H3 is also supported, a line-specific component exists but does not lift the model above the generic list.) |
| yes | yes | no | The model beats the Tahoe-average response but without detectable line dependence: drug-specific knowledge, not evidence of cross-line generalisation. |
| yes | yes | yes | The model beats a generic drug response on unseen lines and its output depends on the input line. |
| no | yes | any | Anomaly (generic response below the global prior, never expected given the known baselines); check pipeline before interpreting. |
* The ceiling is about 0.89 and DM is 0.77, so a supported H2 with a mean gain below 0.02 is flagged negligible. Passing H2 does not mean predicting the cell-line-specific response: the within-vs-across-line gap of the truth itself is only 0.14.
* H5: "supported" means only that the model beat a list that is itself below chance in these lines; it is interpreted together with the descriptive comparison against G and 0.5 and is not evidence of BRAF-specific knowledge. A Jaccard within-vs-between difference near 0 means the output does not distinguish BRAF-flagged from unflagged lines.
* **Five tests (H1, H2, H3, H5, and the sensitivity are reported; H4 is descriptive), uncorrected for multiplicity.** H1 and H2 are not independent (both use the same model values); the interpretation table is applied to the uncorrected outcomes.
* Nothing in the analysis is changed after outputs exist; any additional analysis is labelled post hoc.

## 8. Known and deliberately accepted choices by the preparer (flag for review)
1. DM pools the two Tahoe trametinib names and uses the most-treated-cells plate; threshold >= 100 treated cells, >= 10 lines per gene, baseMean >= 10 are my choices, not from the brief. No sensitivity to them is pre-computed.
2. H2 is decided by the permutation test; the bootstrap interval is descriptive of effect size. H3 is decided by the bootstrap interval, as specified.
3. M1 drops listed genes outside the truth table (< 50 UMI) for the model and all baselines alike; DM/G lists are not re-selected within the scored gene set (so their effective list length differs per line).
4. Generation-level unscorable rule (< 20 up or < 20 down) is inherited from PREREG III.
5. `drugs_mixseq2.csv` keeps only tahoe_drug, gdsc_drug_id, panel_drug_name, pubchem_cid, smiles (copied from `drugs_24.csv`); its Tahoe plate/dose columns are dropped because the concentration used is 0.5 uM, passed per slot.

## 9. Pre-registered stop rules / reporting
Report all tests whatever the outcome. If the run is incomplete (section 3) or integrity checks fail (concentration not 0.5, line name mismatch, duplicate keys, seed mismatch, nonfinite logits), the analysis script refuses to produce a verdict.

## 10. Limits fixed in advance
One truth replicate per drug/line (expt 3), pooled co-culture with paracrine effects and ambient RNA; 10x v2 vs Parse chemistry: the MIX-Seq inputs have very low top-1000 overlap with Tahoe-style profiles (median Jaccard 0.081 vs shipped Tahoe A549 controls; 0.479 within Tahoe A549); dose mismatch (truth 0.1 uM, prompt 0.5 uM, DM at 0.5 uM);
baseline (control) profiles of these lines (CCLE/DepMap, other cell-line atlases) may exist in the model's non-perturbation pretraining corpora, so "unseen" is only "not a perturbation line"; Google's split manifest is unpublished and MIX-Seq is merely not listed among the ten fine-tuning datasets in the report;
M1 is sign agreement of top lists, not effect size or gene-wise correlation (gene-wise correlation of the truth itself is modest, median Spearman 0.41); truth lists are selected on noisy data; trametinib truth ceilings come from only 18 lines with two experiments; dabrafenib truth in non-BRAF lines is unreliable; BRAF flags are unverified and not V600E-specific;
compositional CPM log fold changes; 2,028 universe genes are not in the MIX-Seq gene list and cannot be scored; prompts were checked in a fake run only (real token lengths and GPU memory not verified for these inputs).

## 11. Budget
Single Runpod A100-80GB pod, hard cap **$0.70**. $0 has been spent on this preparation.

## 12. Files (new, untracked at preparation) and hashes
| file | sha256 |
|---|---|
| `scripts/EXPLORATORY_heldout_mixseq_build_inputs.py` | `f23324fd87d8f348adb6ae943264f8c5e7f768b96fbc23d15702cc565e6beeae` |
| `runpod/EXPLORATORY_run_heldout_mixseq_runpod.py` | `663e265725fd1f9b09fe07fa33b86cca4afc47d8627bcee46a531236cf1d53a5` |
| `scripts/EXPLORATORY_heldout_mixseq_analyse.py` | `cb76f471dc14d43e284d9d66577f71bd177f86bc7740cd28a375cd3106537aea` |
| `results/EXPLORATORY_heldout_mixseq/run_inputs/mixseq_profiles.json` | `5762d82e61666b289ea73a397b4c2bec9e7516e922c7353b8069fb82676baeba` |
| `results/EXPLORATORY_heldout_mixseq/run_inputs/drugs_mixseq2.csv` | `f6586c4b275755202d9dcc9064f0010942406e29eaa9e789cfe83eeaedb202c3` |
| `results/EXPLORATORY_heldout_mixseq/run_inputs/line_table.csv` | `86fb5643ce24171a5f0c36288ea5c99528884b0f818844738761390b7ae0b995` |
| `results/EXPLORATORY_heldout_mixseq/run_inputs/slot_grid.csv` | `52d7bec4ae2ae78817392ab0c7e6aba637f99a7f77ad7d10c779869dea588c9d` |
| `results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baselines_per_line.csv` | `4edcb74fa50ae32d7a591923e5aed0b80880659c2224df781c96be4be2c8bfbd` |
| `results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baseline_gene_lists.json` | `64595c227c9dd6b5707c3fde3b5859e5e311e1b45f8b7397e914b435e55349df` |
| `results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baselines_summary.json` | `c38a71ffc0bb6287a24407db2d2cb481af66635d01ba56dacada0f71bc204424` |
Also hashed: base runner (section 3), `scripts/EXPLORATORY_input_shift_analyse.py` `caa606113d54f08f40d1b1458e933a7bf7c06cadce36375ebe62df270fbbacc8`, `modal/cellgemma_core.py` `c2ee699d59ff26b58009d76693504938bc511f7d7aaf95ce9f8d119e853d260a`, `scripts/EXPLORATORY_input_shift_law_build_inputs.py` `48d6dcdec1e8ac11a12bf27fd24baa81857236f90de7f229a65af60e6d567f7c`;
`run_inputs/MANIFEST.json` and the analysis script re-verify the run inputs, the baseline files and the sources before scoring.
Reproduce: `python3 -I scripts/EXPLORATORY_heldout_mixseq_build_inputs.py all` (rebuilds inputs, baselines and manifest; refetches nothing if the Tahoe caches exist); after the run `python3 -I scripts/EXPLORATORY_heldout_mixseq_analyse.py`.
Analysis self-test on synthetic text only: `python3 -I scripts/EXPLORATORY_heldout_mixseq_analyse.py --selftest <scratch dir outside results/>`.
