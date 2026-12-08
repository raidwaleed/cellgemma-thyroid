# PRE-REGISTRATION VI — Follow-up to the held-out MIX-Seq test: input platform, prompt dose, nearest-line baseline

**Status:** DRAFT for the reviewer to freeze BEFORE any generation. EXPLORATORY; not part of Paper 1. Prepared by an AI
assistant at $0 (CPU only, public data). No GPU was used, no pod exists, nothing was published or pushed. No model output
exists for these inputs: the only runs were `CG_FAKE=1` dry runs (random fake gene tokens) and synthetic analysis self-tests.
This file carries no `.sha256`; the reviewer freezes it. Everything here is labelled EXPLORATORY.
Note: an automatic work-in-progress snapshot commit (`681feac`, "WIP (unverified, not frozen)") already contains early copies of three scripts and four baseline files; it is not a freeze and is superseded by the files listed in section 12.

## 0. What is already known (this is not a blind design)
PREREG V (`notes/PREREG_HELDOUT_MIXSEQ.md`, results `results/EXPLORATORY_heldout_mixseq/ANALYSIS.md`) ran 328 generations. Known results: trametinib, 62 held-out lines, M1 (sign agreement, chance 0.50):
model **0.677**, G **0.509**, DM **0.771**; model below DM on 55 of 62 lines (model minus DM -0.094); on the 4 lines that are in Tahoe, model 0.787 vs DM 0.809.
Two confounds were left open: (a) **input platform**: V inputs are MIX-Seq 10x profiles, far from the model's Tahoe/Parse training style; (b) **dose**: truth is 0.1 uM, V prompted 0.5 uM.
All baselines of section 5 (including the new nearest-line baseline NN) were computed before any follow-up generation and are known. No follow-up model output has been seen.
New, computed in preparation (section 5.5): the PREREG V model mean (0.677) is within 0.006 of NN (0.682) on the same 62 lines, so "the model equals a nearest-Tahoe-line transfer" is a live reading; this was known before freezing.

## 1. Questions
* **Part 1 (crossover; H-X1, H-X2):** on lines that are in BOTH Tahoe-100M and MIX-Seq, does a Tahoe-style input (control cells from Tahoe) give a higher M1 than a MIX-Seq-style input built by the identical rule, when both are scored against the Tahoe 0.5 uM truth, and does the Tahoe-style input beat the leave-line-out generic list?
* **Part 2 (dose bracket; H-D1, H-D2):** on the 62 held-out lines, does prompting 0.05 uM score above prompting 0.5 uM (PREREG V), and above the best generic list?
* **Part 3 (baselines, no model):** nearest-Tahoe-line baseline NN and a tissue-matched variant, computed now.
* **Part 4 (extra drugs, gated at $0):** run at most two additional MIX-Seq drugs only if a reliability/size gate passes. **Result: no drug passed; this arm has 0 generations.**
* **Part 5:** the "no longer-token arm" claim is checked against PREREG V data (section 3.4); no such arm is run.

## 2. Data (all frozen by sha256)
Inherited from PREREG V (same files, same hashes; the build script verifies them before use):
| item | path | sha256 |
|---|---|---|
| MIX-Seq truth (expt 3 and 10) | `results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet` | `2eb0de0b0c0f930037f9c90a47b08910580058b3fbfdfe45336832b1dc547d00` |
| MIX-Seq controls (66 `_all` profiles) | `data/cellgemma_assets/controls_mixseq_expt3.json` | `4cb17cbb978eb446c1c92a27f471f7fcf33f840ec8aa73b54c48238dce91a5a3` |
| drugs (name, SMILES) | `results/EXPLORATORY_input_shift/inputs/drugs_24.csv` | `8829ac8b8fae9c37033440254d0af4512e0c1823adf18790a83111f5cb01b6fc` |
| Tahoe DE index | `results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz` | `c6bd06758eca9f598e99b03cd8fd3156e854610150de8aaa12b41e463be8a86a` |
| Tahoe universe / controls | `data/cellgemma_assets/controls_sample.json` | `3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935` |
| mean_delta_global (G) | `data/cellgemma_assets/tahoe/mean_delta_global.json` | `a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407` |
| PREREG V run inputs / baselines | `results/EXPLORATORY_heldout_mixseq/{run_inputs/mixseq_profiles.json, run_inputs/line_table.csv, baselines/*}` | see `MANIFEST.json` (`v_files_sha256`) |
| PREREG V raw outputs | `results/EXPLORATORY_heldout_mixseq/raw/cellgemma_raw_outputs.csv` | `cef77e6cbebf408b4195a0c1163dbc4e3d2997c5e694a8170e1ab69f588366df` |
| frozen run bundle | `run_bundle.zip` | `1218abd85949863671c21a6aea44b97e4f0298ea15cd235e9e96d39fe0cf2e60` |
| base runner | `runpod/EXPLORATORY_run_input_shift_runpod.py` | `ce335b506fe16010f6aa471c4533e086fc798a7b8116b10617a1e90251144d53` |
| DepMap model table | `data/depmap/Model.csv` | `ea4e0b2a3bc806f81df62689a5ae75f1a100135727a3d7b8a4c7ccc8815183f8` |

New downloads (public, md5 checked against figshare, sha256 recorded in `download_manifest.csv` and `MANIFEST.json`): MIX-Seq DMSO expt 3 (already sha-pinned in V), DMSO expt 10 (`c5c956cb…`), plus the gate files (DMSO expt 1, Bortezomib expt 1, Afatinib expt 10, Everolimus expt 10).
Tahoe-100M (public HTTP range reads): DMSO_TF control cells of plate12 for the crossover lines (`tahoe_ctrl_raw.pkl`, 680 cells = 17 lines x 40; cache is git-ignored, its sha256 is in `MANIFEST.json`), and trametinib 0.05 uM DE (`baselines/EXPLORATORY_tahoe_trametinib_0p05uM_DE.parquet`).

## 3. Model run
Same model, revision, dtype and decoder settings as PREREG V (see that file, section 3); the base runner asserts them at load. No change of model, sampler or max tokens.
Runner `runpod/EXPLORATORY_run_heldout_followup_runpod.py` (thin override of the base runner: grid loader, expected slot counts, seed namespace, per-slot concentration; a preflight builds the REAL prompt of every slot with the frozen builder and asserts the drug name, SMILES, Source line, Mean Global line and the `Concentration: 0.5 uM` / `0.05 uM` line of the arm).

### 3.1 Arms and generations: total **328** (no extra-drug arm)
| arm | input (20-cell pool unless noted) | prompt conc | reps x lines | n |
|---|---|---|---|---|
| `xo_tahoe` | Tahoe DMSO_TF plate12 cells, 20-cell pool A | 0.5 uM | 6 x 17 | 102 |
| `xo_mix` | MIX-Seq DMSO singlets, 20-cell pool, same rule | 0.5 uM | 6 x 17 | 102 |
| `dose005` | PREREG V all-cell MIX-Seq profile (identical to V) | **0.05 uM** | 2 x 62 | 124 |
Drug in every arm: trametinib (name `Trametinib`, SMILES and gdsc id 1372 exactly as PREREG V).
The 17 crossover lines (MIX-Seq lines with the same DepMap ID in Tahoe and >= 20 QC DMSO singlets in expt 3, else expt 10): A549, H4, HCT15, HEC-1-A, Hs 766T, HT-29, J82, LoVo, LOX-IMVI, MIA PaCa-2, NCI-H1573, NCI-H2347, NCI-H23, SK-MEL-2, SW480, SW48, SW900
(10 use expt 3, 7 use expt 10; cells are never pooled across experiments). 4 of them (J82, LoVo, MIA PaCa-2, NCI-H23) also have a PREREG V MIX-Seq trametinib truth. Count-based sizing: the budget supports about 900 generations; 328 are used (see 3.5).

### 3.2 Input construction (identical rule on both platforms)
20 QC DMSO cells per line (Tahoe: seeded random draw of 40 `full`-pass DMSO_TF plate12 cells, pool A = first 20 used, pool B = next 20 for QC only; MIX-Seq: seeded draw of 20 QC singlets of the chosen experiment); sum of raw UMI over the Tahoe universe, rescale to 1,543, log1p, top-1,000 genes by the repo rule — the frozen `make_profile()`. `Mean Global prediction` = same function as in V.
QC computed from the real inputs (means over 17 lines; per-line values in `run_inputs/crossover_line_table.csv`): top-1000 Jaccard Tahoe pool A vs Tahoe pool B 0.555 (0.497-0.642); **Tahoe pool vs MIX-Seq pool 0.122 (0.083-0.155)**; MIX pool vs the PREREG V all-cell profile 0.913 (0.899-0.931; 4 lines); A549 Tahoe pool vs the shipped A549 control 0.509; fraction of UMI outside the universe 0.170 (Tahoe) vs 0.063 (MIX). I.e. the platform difference survives the identical construction rule; that is the contrast under test.

### 3.3 Slots and seeds
`slot_key = f"20270105|{arm}|{profile_idx}|{gdsc_drug_id}|{rep}"`, `slot_seed = crc32(slot_key) & 0x7FFFFFFF` (base-runner functions with `BASE_SEED` overridden; PREREG V used 20261206). Per-call seed and batching (<= 48 sequences per call, sorted by prompt length) exactly as the base runner; the per-call seed is shared within a call, so the per-row `seed` column is not unique but `slot_seed` is. Full table `run_inputs/slot_grid.csv`.
Other seeds: crossover pool selection 20270106, extra-drug split-half gate 20270107; analysis seeds in section 6.
**Verified in a `CG_FAKE=1` dry run over the full grid** (scratch dir, not in the repo): 328 rows; 328 unique slot keys and slot seeds; `conc_uM` = 0.5 for `xo_tahoe` and `xo_mix`, 0.05 for `dose005`; 17/17/62 distinct lines; reps 0-5 for crossover arms, 0-1 for `dose005`; preflight OK for all 328 real prompts. Token lengths of real prompts were NOT verified (no tokenizer in a fake run).

### 3.4 Part 5: the longer-token claim, checked
From PREREG V `analysis/EXPLORATORY_heldout_per_generation.csv` (328 generations): 99.7% of generations hit the 1,024-token cap (only 1 of 328 ended with EOS). Mean listed genes: 237 up, 242 down. **96.6% (317/328) list >= 100 genes in both directions**, so the cap cannot change M1 (first 100 up / first 100 down) for them; **11 generations (3.4%) list < 100 in at least one direction**, 2 of them are below 20 (unscorable). The claim "the cap does not matter for M1" therefore holds for 96.6% of generations, not for all. Result: **no longer-token arm is run**; the 3.4% is stated as a limit. File `baselines/EXPLORATORY_token_cap_check.json`.

### 3.5 Pod and budget
* Pod payload: `run_bundle.zip`, `modal/cellgemma_core.py` (also copied to the work dir), `runpod/EXPLORATORY_run_heldout_followup_runpod.py`, `runpod/EXPLORATORY_run_input_shift_runpod.py`, and the `run_inputs/` directory as `inputs/`; weights in `/root/weights`.
* Command: `python3 -u runpod/EXPLORATORY_run_heldout_followup_runpod.py --work /root/st --inputs /root/st/inputs --weights /root/weights --out-dir /root/out` (default run id `heldout_followup_runpod`). Output `/root/out/cellgemma_raw_outputs.csv` is copied unchanged to `results/EXPLORATORY_heldout_mixseq_followup/raw/`.
* **Budget:** one Runpod A100-80GB pod, **hard cap $4.00 total** (earlier runs of this family took about 1.7-1.8 s per generation at 48 sequences per call, i.e. roughly 10 minutes for 328 slots plus model load; PREREG V cost about $0.44; the current price is not verified here). Pod carries its own shutdown timer and is terminated after download. If the cap is reached first, the partial CSV is kept and the analysis is run with `--allow-incomplete`, labelled partial; no hypothesis is declared from a partial set missing more than 10% of the slots of its comparison.

## 4. Truth and scoring
* Scoring is the PREREG V rule (SHA-checked parser): first 100 up and first 100 down genes after de-duplication; a generation with < 20 up or < 20 down genes is unscorable; **M1** = mean of (fraction of listed up genes with truth log2FC > 0) and (fraction of listed down genes with truth log2FC < 0) over listed genes present in the truth table; exact zeros are misses. Line-level model M1 = mean over the scorable reps. More than 10% unscorable generations in an arm: "degraded output", tests for that arm descriptive only.
* **Crossover truth (Tahoe):** the trametinib 0.5 uM entry of the same DepMap ID in Tahoe (family {Trametinib, Trametinib (DMSO_TF solvate)}, entry with the most treated cells), DESeq2 log2FC, finite and baseMean >= 10 (cache `V` parquet `...0p5_5uM_DE.parquet`, sha256 `e46510d6…`); 8,786-12,890 scored genes per line. All 17 lines have it.
* **Crossover truth (MIX-Seq):** PREREG V expt-3 trametinib pseudobulk truth (UMI filter >= 50) for the 4 lines that have it (descriptive, no inference).
* **Dose truth:** PREREG V MIX-Seq truth (0.1 uM), 62 held-out lines.
* The 0.5 uM comparison for H-D1 re-scores PREREG V generations of reps 0 and 1 only (so both doses have 2 reps per line); all 3 reps is a sensitivity.

## 5. Baselines (computed now, $0, known)
Script `scripts/EXPLORATORY_heldout_followup_build_inputs.py` (modes `baselines`), per-line tables `baselines/EXPLORATORY_baselines_heldout_per_line.csv` and `..._crossover_per_line.csv`, summary `..._baselines_summary.json`. The build asserts that the PREREG V G, DM and DM5 values are reproduced exactly.
**5.1 Held-out lines (62), trametinib, MIX-Seq truth, M1:**
| baseline | mean M1 |
|---|---|
| random (expected) | 0.500 |
| G drug-agnostic prior | 0.509 |
| **DM** (Tahoe drug mean, 0.5 uM; the "best DM" fixed here) | **0.771** |
| DM5 (5 uM) | 0.765 |
| DM005 (Tahoe drug mean built at 0.05 uM) | 0.613 |
| **NN** nearest Tahoe line (centred Spearman) | **0.682** (mean rho 0.207) |
| NN tissue-matched (48 of 62 lines have a same-lineage Tahoe line) | 0.667 (rho 0.155) |
| NNraw (plain Spearman, descriptive) | 0.629 (rho 0.280) |
PREREG V model on the same 62 lines: 0.677. 4 IN_TAHOE lines: G 0.541, DM 0.809, DM5 0.794, DM005 0.661, NN 0.778, NNtissue 0.801. All 66 lines: DM 0.774, NN 0.688.
**5.2 NN rule (fixed now):** per-gene centring of the log-expression profile within each platform (Tahoe: mean over the 47 candidate lines; MIX-Seq: mean over the 66 PREREG V all-cell profiles), Spearman over 2,785 common genes (matched to MIX-Seq and baseMean >= 10 in every candidate line), the best-matching Tahoe line's own trametinib 0.5 uM top-100/bottom-100 lists are the prediction. For crossover lines the line itself is excluded. Plain (uncentred) Spearman is dominated by shared gene abundance and is reported only as NNraw. Tissue-matched = same OncotreeLineage.
**5.3 Crossover lines (17), Tahoe 0.5 uM truth, mean M1:** random 0.500, G 0.751, **DM leave-line-out 0.937**, DM5 0.903, DM005 0.911, NN 0.828, NNtissue 0.837. Against the MIX-Seq truth (4 lines): G 0.541, DM 0.809, DM5 0.794, DM005 0.661, NN 0.778, NNtissue 0.801.
Reading: against a Tahoe truth the generic list is near the ceiling (0.937) because DM is the mean of Tahoe DE at the same dose and drug; G is also high (0.751), also built from Tahoe. H-X2 is therefore a hard bar, set deliberately.
**5.4 Gate for extra drugs (part 4), `baselines/EXPLORATORY_extra_drug_gate.csv`:** rule fixed in advance: >= 15 usable held-out lines; split-half (seeded 20270107) M1 median >= 0.85; gap = median within-line minus median across-line M1 >= 0.10 (trametinib expt 3 reference 0.134); fraction of lines with within > across >= 0.80.
| drug | usable held-out | split-half M1 median | gap | frac within > across | qualifies |
|---|---|---|---|---|---|
| Bortezomib (2.5 uM, expt 1) | 16 | 0.999 | 0.041 | 1.00 | no (gap) |
| Afatinib (0.5 uM, expt 10) | 26 | 0.584 | 0.032 | 0.885 | no (M1, gap) |
| Everolimus (10 uM, expt 10) | 20 | 0.859 | 0.091 | 1.00 | no (gap 0.091 < 0.10) |
| Dabrafenib (known from V) | 61 | n/a | n/a | 0.831 | already run in V |
| Gemcitabine (known from V) | 1 | n/a | n/a | n/a | too few lines |
Other MIX-Seq drugs (idasanutlin, navitoclax, BRD-3379, AZD5991, JQ1, prexasertib, taselisib) are not in Tahoe-100M, so no Tahoe comparison list exists. **No extra drug qualifies; the extra arm has 0 generations.**
**5.5 Reading of the baselines:** NN (0.682) and the PREREG V model (0.677) are nearly equal on the held-out lines, and the best list (DM, 0.771) is far above both. The dose-matched list at 0.05 uM (DM005, 0.613) is below DM, so a lower prompt dose is not expected to help if the model behaves like a Tahoe average.

## 6. Hypotheses and tests (four tests; everything else is descriptive)
One-sided sign-flip permutation test on per-line differences, 10,000 permutations, alpha 0.05; percentile bootstrap 95% CI (the PREREG V helper functions `perm_test` and `boot_ci`); seeds below. Uncorrected; Holm-adjusted p reported descriptively only.
| id | contrast (per line, mean over reps) | lines | seed (perm / boot) | rule |
|---|---|---|---|---|
| **H-X1** | `xo_tahoe` M1 minus `xo_mix` M1, vs Tahoe 0.5 uM truth; H: > 0 | qualifying crossover lines with a scorable rep in both arms (17 expected) | 20270121 / 20270122 | inference only if >= 6 lines, else descriptive |
| **H-X2** | `xo_tahoe` M1 minus DM leave-line-out M1 (Tahoe truth); H: > 0 | same | 20270123 / none | same |
| **H-D1** | `dose005` M1 minus PREREG V 0.5 uM M1 (reps 0-1), vs MIX-Seq truth; H: > 0 | 62 held-out lines | 20270124 / 20270125 | |
| **H-D2** | `dose005` M1 minus best DM (= DM, fixed in 5.1); H: > 0 | 62 held-out lines | 20270126 / 20270127 | |
Sensitivities (not hypotheses): H-X1 on the 10 expt-3 lines only (seed 20270128); H-D1 with all three V reps at 0.5 uM (seed 20270129).
Descriptive (no inference): model vs G, DM5, DM005, NN, NNtissue for both parts; the 4 lines with MIX-Seq truth scored on MIX truth with Tahoe-input, MIX-pool-input and the V all-cell input at 0.5 uM; thyroid lines 8505C and CAL62 at both doses; tahoe-minus-mix difference by experiment (3 vs 10).

## 7. Interpretation rules (fixed now)
Crossover (H-X1 / H-X2):
| H-X1 | H-X2 | code | reading |
|---|---|---|---|
| yes | yes | PLATFORM_SHIFT_COSTS_AND_NATIVE_INPUT_BEATS_DM | on seen lines the Tahoe-style input beats the MIX-style input and the generic list: the V gap is at least partly an input-platform effect |
| yes | no | PLATFORM_SHIFT_COSTS_BUT_NATIVE_INPUT_NOT_ABOVE_DM | platform matters but even native inputs do not beat the generic list |
| no | yes | NO_PLATFORM_EFFECT_DETECTED_MODEL_ABOVE_DM_ON_SEEN_LINES | no platform effect detectable; shortfall in V is not an input-platform effect |
| no | no | NO_PLATFORM_EFFECT_AND_NOT_ABOVE_DM | no platform effect and no gain even on seen lines |
| fewer than 6 scorable lines or degraded output | | DESCRIPTIVE_ONLY | numbers only |
Dose (H-D1 / H-D2):
| H-D1 | H-D2 | code | reading |
|---|---|---|---|
| yes | yes | LOWER_DOSE_HELPS_AND_BEATS_BEST_DM | prompt dose explains part of the V gap and the model exceeds the best list at 0.05 uM |
| yes | no | LOWER_DOSE_HELPS_BUT_BELOW_BEST_DM | dose costs something, gap to DM remains |
| no | yes | NO_DOSE_GAIN_BUT_ABOVE_BEST_DM | contradicts V at 0.5 uM; check the scoring pipeline first |
| no | no | NO_DOSE_EFFECT_BELOW_BEST_DM | dose does not explain the gap |
A result against NN (0.682) is reported descriptively; "model above NN" is not a pre-registered hypothesis. Given 5.1, a model at about NN would mean "equivalent to a nearest-Tahoe-line transfer", not "learned line-specific biology".

## 8. Choices by the preparer (flag for review)
1. **Pool size 20 on both platforms** (the size of the shipped Tahoe controls); V used all cells (median far larger). The `dose005` arm keeps the V all-cell inputs so that H-D1 differs from V only by dose.
2. **Tahoe controls from plate12 for every line** (consistent with the shipped A549/HT-29 controls; no new shard probing). Plate effects are not modelled.
3. **Crossover = lines in both datasets with >= 20 QC DMSO singlets**, expt 3 preferred, else expt 10 (10x v3). 7 of 17 lines use expt 10; the Tahoe-minus-MIX contrast could depend on chemistry (reported by experiment, sensitivity H-X1 on expt-3 lines).
4. **Truth for the crossover is Tahoe** (the same data family the model was trained on), so scores are not comparable with V; DM leave-line-out at 0.937 is a very high bar for H-X2. MIX truth only for 4 lines.
5. **"Seen line" is an assumption**: Tahoe lines are assumed to be in training; the split is unpublished.
6. **NN rule = centred Spearman** (plain Spearman reported as NNraw); chosen because plain Spearman is dominated by gene abundance. Choice made before any model output, but after seeing that plain NN is worse (0.629), so it is a forking path; both are reported.
7. **"Best DM" = DM (0.5 uM)** as the highest of DM/DM5/DM005 on the 62 held-out lines (0.771), fixed before the run.
8. **0.5 uM comparison uses V reps 0-1**; all 3 reps as sensitivity.
9. **Extra-drug gate thresholds** (n >= 15, M1 >= 0.85, gap >= 0.10, frac >= 0.8) were set from trametinib's reference gap 0.134 before computing; Bortezomib (gap 0.041) and Everolimus (gap 0.091, close) fail; a looser threshold for Everolimus would change this and is NOT adopted. Zero extra generations.
10. **Seed namespace 20270105** replaces V's, so no slot reuses a V seed.
11. Sample size 328 (< 900 allowed) because the extra arm is empty; the freed budget is not reallocated to avoid post-hoc arms.

## 9. Pre-registered stop rules / reporting
Run the analysis script unchanged: `python3 -I scripts/EXPLORATORY_heldout_followup_analyse.py` (checks integrity against the grid, sha256 of the V raw outputs and the manifest; refuses mismatches). Report all four tests, sensitivities and descriptives regardless of outcome. Any deviation (pod problems, partial output) is written down as a deviation, not hidden. The analysis is not changed after outputs exist.

## 10. Limits fixed in advance
* Four tests, uncorrected; M1 is sign agreement of top lists, not effect size; one truth replicate per line.
* Dose: the truth dose is 0.1 uM; 0.05 and 0.5 uM bracket it but neither equals it.
* Platform: 17 lines, mostly one tissue family mix; plate12 only; pools of 20 cells; Tahoe-vs-MIX differ in more than chemistry (cell state, culture, cross-sample pooling).
* "Seen" is unverified; any line in the crossover may or may not be in training.
* About 3.4% of V-style generations list fewer than 100 genes in a direction (section 3.4); output is truncated at the 1,024-token cap for ~99.7% of generations.
* Results do not support wet-lab claims. Nothing here is Paper 1 material.

## 11. Budget
One Runpod A100-80GB pod, **hard cap $4.00**. $0 has been spent on this preparation.

## 12. Files (new) and hashes
| file | sha256 |
|---|---|
| `scripts/EXPLORATORY_heldout_followup_build_inputs.py` | `9117a50fb264c239df4eb406980f69ebcfe3c8e5d2d4ecbb7b87974d107cfee4` |
| `runpod/EXPLORATORY_run_heldout_followup_runpod.py` | `65f37bac4a8374430eaef6aa7c3c7f0172e0567c6836612dedf206f1adc7c944` |
| `scripts/EXPLORATORY_heldout_followup_analyse.py` | `2ab40e74291d366e54470070ad036011202d17380e98d54c8f6a18cf952d4bdb` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/followup_profiles.json` | `59e33a1e6e158c4e7c968d7efb8da64f3cd2bc54c42d6e9ea5d6c54e1fba0cca` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/followup_drugs.csv` | `f3bd7b90ec17c3e9572ee2269e9c6b3c820140c246217ae826d1698b5379d767` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/slot_grid.csv` | `e20903564f1da5d9ce28877a4acc4e8fb9f8c49be45348e2ca69435a171ecaf1` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/crossover_line_table.csv` | `cd3bb2daebab830d7b145d356102a9f18080d796c21a0e59625faaf853753959` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/profile_table.csv` | `2043b98693ebc5e2b8a5e08dacae7dfe951f4c855a307ac98932e4bdf3c2fdf7` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/crossover_pool_expression.npz` | `9648c5ad6cc5b421f464a3f180866abfb43a47dd7987e0157952bc64d8fc3549` |
| `results/EXPLORATORY_heldout_mixseq_followup/run_inputs/MANIFEST.json` | `91d5fc4998aab926bf919ad55d6b04469b73235eb850b6873757b661d77970ed` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baselines_summary.json` | `679fc728c2f5587e5f51a485c4ebc3e8218fb5cca80f23aae3835ab7cd4e16ff` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baselines_heldout_per_line.csv` | `5d78bfd80a7dc62766d9a8eeff463b66495c072eb9a5f031d9d14228f819d961` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baselines_crossover_per_line.csv` | `69fbbb0132afb253cec28b7967936150a46137425fcad8575e1a3c364ca03db1` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baseline_gene_lists.json` | `a4dea5638bcdb0a716298a44a30605bd4b625b41fae01bc550b4e2d2346e0b6f` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_nn_similarity_spearman.csv` | `2a25737b0088d95ae8be14ad1cc6885b1ab0b150af60c440c14aa36e70844dc2` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_extra_drug_gate.csv` | `b6e48f1be1a55fdf324ca0d47ba8ec0401cea6295101d0415bea7bba4e50cdd9` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_extra_drug_gate_per_line.csv` | `110e7ea06e4b748138e25cc802baedc438efda5446a15615874a195c5d79bcd3` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_tahoe_trametinib_0p05uM_DE.parquet` | `a924289204ecc7a271d6a5c7850524b367821cea8be1f16edaa0eb6721a6d8e5` |
| `results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_token_cap_check.json` | `16324df89b9e5163ffad7c1a322c763a2a9ea1cbfa96e6596f3764ea248211e6` |
| `results/EXPLORATORY_heldout_mixseq_followup/download_manifest.csv` | `65c45cfa3f8d00ba7f3d971f8b3bd9d7bc902c1bcf5bced0527f8b52e5126d07` |
| `results/EXPLORATORY_heldout_mixseq_followup/crossover_pool_barcodes.csv` | `efde2008b62c480ed7190e00ec501cbbea1af4f37440dfc7515af2b7e509cdb8` |

`run_inputs/MANIFEST.json` re-verifies the run inputs, baseline files and sources before scoring. Reproduce: `python3 -I scripts/EXPLORATORY_heldout_followup_build_inputs.py all` (uses caches in `data/cellgemma_assets/followup/`, git-ignored; refetches if absent). After the run: `python3 -I scripts/EXPLORATORY_heldout_followup_analyse.py`. Analysis self-test on synthetic text only: `python3 -I scripts/EXPLORATORY_heldout_followup_analyse.py --selftest <scratch dir outside results/>` (platform-informed synthetic data -> H-X1 and H-X2 supported; dose-informed -> H-D1 and H-D2 supported; random -> none).
