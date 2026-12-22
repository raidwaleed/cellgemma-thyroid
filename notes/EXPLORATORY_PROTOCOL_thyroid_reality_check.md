# EXPLORATORY PROTOCOL (LOCKED, version 1): does CellGemma's predicted thyroid response single out the drug that was really applied? ("thyroid reality check")

**Written:** Tuesday 22 December 2026, about 07:50 (Asia/Makassar, UTC+8).
**Author:** Claude Code session (AI assistant) for Raidh Shaaz Waleed.
**Status:** LOCKED at the commit that adds `notes/EXPLORATORY_thyroid_reality_check_LOCK_SHA256.txt` (Tuesday 22 December 2026, about 08:19 WITA). The design was approved by Raidh on 22 December 2026 (reply "Approve design"; section 12). Draft 1 was committed as `9af0c57`; this version adds the settled `TODO(lock)` items and the amendments listed in section 12. **No measured thyroid expression value has been opened as of the lock.** Everything here is **EXPLORATORY**; Paper #1's pre-registered core (`notes/PREREGISTRATION.md`, `FROZEN_SHA256SUMS.txt`) is not touched.
**Cost:** $0 (public data, CPU only). The optional Stage 2 (section 13) would cost money and is NOT approved.

## 0. Plain-language summary (for Raidh)
- **The question.** CellGemma writes out which genes it thinks go up or down when a drug is added to a cell line. Paper #1 showed these thyroid predictions do not track how many cells die. This test asks something more basic: do the predictions look like what really happens to thyroid cells when that drug is added? To my knowledge nobody, including us, has compared them with measured, drug-treated thyroid cells (the December 2026 audit papers I could read did not; see the shortlist note).
- **How, as a line-up.** For each of three published experiments (one cell line, one drug, treated vs untreated), we compute the real list of gene changes. We then take CellGemma's predictions for all 146 drugs in that same cell line and score how well each one matches the real changes. If CellGemma knows something drug-specific, the drug that was really used should land near the top. Pure luck puts it in the top 14 (the top 10%) only 9.6% of the time.
- **What counts as a pass** (all numbers are exact chance levels, section 8): all of the usable pairs land in the top 14 (3 of 3, chance 0.09%), or at least 2 of 3 for a "suggestive" result (chance 2.6%).
- **One calibration finding made before the lock (model outputs and random numbers only).** If the real gene changes were shuffled at random, the true drug would still land in the top 14 about 9% of the time for B-CPAP dabrafenib, 8.5% for CAL-62 niraparib and 12.5% for TT dinaciclib (not exactly 9.6% each). The decision table is kept as approved, and a descriptive endpoint (S11) reports each pair's own luck rate. It matters in only one corner: if just two pairs are usable and one of them is TT dinaciclib, "2 of 2" has a chance of about 1.1 to 1.2%, slightly above the 1% line (section 8).
- **What it cannot tell us.** It says nothing about viability, patients or clinical use. With 3 pairs it is a case series: a null result cannot rule out moderate skill (with 3 pairs and a true 50% hit rate per pair, we would still miss "suggestive" half the time).
- **Expectations written down before any real data are opened (mine, not facts).** B-CPAP x dabrafenib and TT x dinaciclib are the likeliest to succeed, because CellGemma's own repeats single those drugs out perfectly (rank 1 of 146 every time). CAL-62 x niraparib is the likeliest to fail: its own repeats rank niraparib 25th to 39th, and niraparib is not in the Tahoe-100M drug list. The real dinaciclib dose (10 nM) is 500 times lower than the 5 µM we asked the model about, so that pair could fail for dose reasons alone. A failure would not prove CellGemma wrong about biology; a pass would not prove it useful.

**Changes since the shortlist note (`notes/EXPLORATORY_novelty_shortlist_2026-12-21.md`):** (i) 146 candidate drugs, not 142 (outputs exist for 146 panel drugs); (ii) 3 primary pairs, not 4: vemurafenib is not in the panel and the BRAF pairs are not independent, so the vemurafenib stand-in pairs are secondary; (iii) CAL-62 niraparib stays primary: the GEO note says reads were mapped to "mm10", but the source paper says human hg19 (so the GEO text looks like a slip) and gives 5 µM as the effective concentration (dose of the RNA-seq arm still unconfirmed, time unknown); (iv) the Tahoe-consensus baseline is dropped (no Tahoe-derived truth is used, so the "well effect" caveat of arXiv 2611.01604 does not apply to this test); (v) a prediction-side MAPK positive control is demoted to descriptive because CellGemma barely calls those genes (section 9, S10).

## 1. Blinding statement (what I have and have not seen)
- **Measured data: nothing opened.** For the four GEO series I read only public catalogue pages: sample titles and characteristics, design text, platform and processing text, supplementary file names and sizes. No expression matrix, count table or RPKM table was downloaded or opened. The earlier scan of 347 GEO series used catalogue summaries only.
- **Source papers: short passages only.** I read the dose, genome and assay text of the niraparib paper (PMID 37564214) plus a few result sentences (it reports that niraparib lowers DIMT1 transcription and global translation in thyroid cancer cells); I extracted no gene list or fold change from it. I read the MPAS paper's methods to get its 10-gene list.
- **CellGemma predictions: fixed before this protocol, seen only in aggregate.** I looked at (a) gene-symbol mapping coverage, (b) a self-retrieval ceiling (appendix), and (c) how many of 10 MAPK genes are called for dabrafenib in B-CPAP (presence only; direction not examined). I computed no match between any prediction and any measured response. Earlier repo studies did describe some predictions (e.g. palbociclib in the CAR-T bridge note), so the predictions are not "unseen"; what is blind is their relationship to the measured data.
- Because the predictions are frozen (hashed) and every analysis choice is fixed below, the match cannot be tuned afterwards. Any change after the lock commit goes in `DEVIATIONS.md`.
- **Since draft 1 (still no measured expression value):** I read the GPL23159 platform annotation table (probe-to-gene text only), re-read the GEO sample titles (labels only), built the mapping tables, wrote and tested the analysis script on synthetic data plus the frozen CellGemma outputs, and ran model-output-only calibration checks (shuffled-z luck rates, appendix). The analysis script cannot read model outputs in its `fetch` stage and never downloads in its `score` stage (both are tested).

## 2. Question, hypotheses and scope
- **H1 (primary):** for a pair with usable measured data, CellGemma's predicted response (5 µM) for the true drug ranks in the top 14 of 146 candidate drugs when matched against the measured response in the same cell line.
- **H0:** the true drug's rank is no better than chance (probability 14/146 = 0.0959 per pair).
- **Not claimed:** anything about viability or clinical value; that 5 µM is the right dose; that the model "understands" biology; anything about lines other than those tested.
- **Training overlap (flag, not a confounder to remove).** Tahoe-100M, CellGemma's main small-molecule training set, lists dabrafenib, vemurafenib, dinaciclib, olaparib and rucaparib; it does **not** list niraparib, PLX-4720, SB590885, veliparib or RO-3306 (checked by name against `drug_metadata.parquet`, 379 drugs). So P1 and P3 test transfer of a learned drug signature to measured thyroid data; P2 tests a drug the model probably did not see in Tahoe (other training sets not checked). No thyroid line is in Tahoe-100M (`results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md`, section 6).

## 3. Frozen inputs
| Item | Decision |
|---|---|
| CellGemma outputs | `results/tierA_runpod/cellgemma_raw_outputs.csv` (sha256 `ad5dfd1182092dfeca56a9a40ddde2a001918a4418bfa0b654f3a7fc869fc803`) and `results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv` (sha256 `59b23376835dd3730812578e061e408394dd610630871afc1738e5205130fbd3`). 5,733 generations = 13 lines x 147 prompts (146 panel drugs + DMSO) x 3 repeats, 5 µM only, sampled (temperature 0.7). 94.4% of generations stopped at the 1,024-token cap (`finished_eos` 5.6%), so lists are truncated. The 39 DMSO rows are not candidates (used only in S5). |
| Drug panel | `drug_panel.csv` (frozen; sha256 `3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02`): 158 drugs (142 GDSC2, 16 GDSC1). 12 have no outputs and are not candidates: BIBF-1120, CD532, CI-1040, CRT0105950, Capivasertib, GSK1059615, GW-2580, HG6-64-1, IC-87114, MPS-1-IN-1, SB505124, TW 37. **Candidate set = 146 drugs.** |
| Parser | the frozen `parse()` in `scripts/score_cellgemma_outputs.py` (upper-case; first occurrence of a gene wins; tokens not starting with + or - ignored), loaded without editing that file. |
| Gene names | HGNC complete set (file dated 18 Dec 2026 on the server, downloaded 22 Dec 2026; 17,077,322 bytes; sha256 `fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165`; 45,633 approved symbols). The reduced mapping table `data/EXPLORATORY_thyroid_reality_check/hgnc_symbol_map.tsv` (45,633 approved symbols with previous symbols, Entrez and Ensembl IDs; sha256 in `MAPS_SOURCE.txt`) is committed with the lock. |
| Measured data | the four GEO series in section 4 (file names and sizes below; hashes are recorded at run time in `run_record.json`). |
| Software | Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, openpyxl 3.1.5, requests 2.34.2 (recorded in `data/EXPLORATORY_thyroid_reality_check/ENVIRONMENT.txt` and again in `run_record.json`). R is not available; DESeq2/limma are not used. |

## 4. The pairs
| ID | Tier | Line (our name) | Drug scored | GEO series, arms | Measured dose, time | Platform and file | Model dose |
|---|---|---|---|---|---|---|---|
| P1 | primary | B-CPAP (BRAF V600E) | Dabrafenib | GSE171483: 3 DMSO vs 3 dabrafenib | 2 µM, 48 h | Clariom S array (GPL23159), authors' RMA values in `GSE171483_series_matrix.txt.gz` (1.0 MB) | 5 µM |
| P2 | primary | CAL-62 | Niraparib | GSE217620: 2 DMSO vs 2 niraparib | dose not in GEO; paper's effective concentration is 5 µM (**assumed**); time unknown | RNA-seq (GPL24676), `GSE217620_Cal62_Niraparib_counts.xlsx` (1.1 MB) | 5 µM |
| P3 | primary | TT (medullary) | Dinaciclib | GSE114069: 2 DMSO vs 2 dinaciclib, **24 h** time-matched | 10 nM, 24 h, 2% FBS | RNA-seq (GPL16791), `GSE114069_FeatureCounts.txt.gz` (658 KB) | 5 µM (500x higher) |
| S-a | secondary | 8505C (BRAF V600E) | PLX-4720 as stand-in for vemurafenib | GSE178267: 2 DMSO vs 2 vemurafenib, parental cells only | 2 µM, 24 h | RNA-seq; **RPKM only**, `GSE178267_expression.8505C.xls.gz` (1.7 MB) | 5 µM |
| S-b | secondary | B-CPAP | PLX-4720 as stand-in for vemurafenib | GSE171483: 3 DMSO vs 3 vemurafenib | 20 µM, 48 h | as P1 | 5 µM |
| S-c | secondary | TT | Dinaciclib | GSE114069 at 12 h | 10 nM, 12 h | as P3 | 5 µM |

- **Rule that made P1 to P3 primary (fixed before looking at any data):** (i) the exact drug is in the panel and has CellGemma outputs; (ii) a public untreated-vs-treated dataset exists for that drug in one of our 13 lines, with at least 2 replicates per arm; (iii) the series is not baseline-only. Of the 347 GEO series scanned (a keyword search, not a census of all of GEO), exactly these three met the rule. Vemurafenib fails (i), so its pairs are secondary stand-ins. The 24 h time point is primary for TT because the repo's pre-registration states the training transcription was about 24 h.
- **Not used:** vemurafenib-resistant clones and WRO cells in GSE178267; MZ-CRC-1 in GSE114069 (not one of our lines); other series found in the scan were baseline-only or involved other lines or drugs (GSE235468, GSE346114, GSE221329, GSE190711, GSE266999, GSE179786).
- **Same-target classes present in the outputs (for S3):** dabrafenib {Dabrafenib, SB590885, PLX-4720} (HG6-64-1 has no outputs); niraparib {Niraparib, Olaparib, Veliparib, Rucaparib}; dinaciclib {Dinaciclib, RO-3306}.

## 5. How the measured response z is built (per pair; no CellGemma output is used here)
1. **Format check first.** Read only column headers, matrix size and whether entries are integers; print no expression values. It decides whether GSE217620 is a counts table or RPKM (rule in section 12, item T2). Which column belongs to which arm is taken from the GEO sample titles (listed in section 4's series) and written to `run_record.json`; if a column cannot be assigned unambiguously, the pair is "uninformative: data not usable" (no guessing). **Matching rule (function `assign_columns`):** a label and each required item are cut into lower-case runs of letters or of digits ("TT12h_0nM_1" becomes tt, 12, h, 0, nm, 1); an arm's columns are those whose label contains every required item as a whole run (accepted spellings: dmso, control, ctrl or vehicle for controls; niraparib, nira, zejula or mk4827; 24h or 24hr; 12h or 12hr); the replicate number is the last number left after the matched items are removed; replicates 1 to m must each be found exactly once per arm and no column may serve both arms. Tested on the real GEO titles and on three other naming styles.
2. **Gene symbols.** Keep a symbol if it is an HGNC approved symbol, or maps to exactly one approved symbol through HGNC "previous symbols"; drop all others (aliases are never used: of the model's symbols only 7 map by alias, ~0% of calls). If several rows share a symbol, keep the row with the highest mean expression. Array probe-set to symbol mapping (T1, settled): the GPL23159 table has no gene-symbol column, so the symbol is read from the RefSeq entries of each transcript cluster's assignment text (the last parenthesised word of each RefSeq description, e.g. "(DUSP6)"), mapped to HGNC as above; a cluster is kept only if all its RefSeq entries give the same single approved symbol. Of 27,189 clusters, 7,665 have no RefSeq entry, 217 have only symbols HGNC does not know, 774 give several different symbols (dropped, as the rule above says), and 18,533 are kept (18,462 distinct symbols; all 10 MPAS genes present exactly once). Table: `gpl23159_probe_to_symbol.tsv`, built by `scripts/EXPLORATORY_thyroid_reality_check_build_maps.py`. After mapping, if several clusters share a symbol the one with the highest mean is kept.
3. **Expression scale.** Array: the deposited RMA log2 values, no re-normalisation. Counts: y = log2((count + 0.5) / (library size + 1) x 10^6), library size = sum of all counts in that sample. RPKM: y = log2(RPKM + 1).
4. **Gene filter.** Restrict to genes the model ever called (its vocabulary: 18,300 raw symbols called at least once in the 5,694 non-DMSO generations, which are 18,152 distinct approved symbols after HGNC mapping; this mapped set is used), then keep the 60% (rounded to the nearest whole number, half up) with the highest mean y over all samples of the pair (ties broken by symbol, in code-point order). Call this gene set **U**.
5. **Statistic.** z = empirical-Bayes moderated t of treated minus control (Smyth 2004), computed per gene from y: difference d_g, residual variance s_g^2 on f = n_T + n_C - 2 degrees of freedom, shrunk variance s~_g^2 = (d0 s0^2 + f s_g^2)/(d0 + f), z_g = d_g / (s~_g sqrt(1/n_T + 1/n_C)). The prior (d0, s0^2) comes from the method of moments of Smyth's `fitFDist` (e_g = log s_g^2 - psi(f/2) + log(f/2); trigamma(d0/2) = var(e) - trigamma(f/2); if the right side is <= 0, d0 = infinity; s0^2 = exp(mean(e) + psi(d0/2) - log(d0/2))). Implemented in numpy/scipy in the analysis script. Because R is unavailable it cannot be cross-checked against limma; acceptance tests on synthetic data (known d0 = 4, s0^2 = 0.05; 2-vs-2 and 3-vs-3; target: d0 within 20%, s0^2 within 10%, null variance of z within 10% of (d0+f)/(d0+f-2)) were a lock condition and are passed (section 12, item T3).
6. **Controls and time.** Always time-matched controls (TT 24 h treated vs TT 24 h DMSO only). Treated minus control: positive z = higher with drug.

## 6. Prediction vectors and the score
1. **Vote vector.** For each generation, apply the frozen `parse()`: +1 for a gene listed with +, -1 with -. Map symbols as in step 5.2 (if two model symbols map to one approved symbol within a generation, the first-listed one counts). Average the 3 generations of a (line, drug): p(g) in {-1, -2/3, -1/3, 0, 1/3, 2/3, 1}. All parsed genes are used (no top-100 cut-off as in the frozen S1 score).
2. **Score.** rho(line, drug) = Spearman correlation across the genes of U between p and z (rank both, average ties, then Pearson). If the drug calls no gene in U, rho = 0.
3. **Rank.** Rank the 146 candidates by rho, highest first (rank 1 = best match; ties count against the true drug: its rank is the number of candidates whose rho is greater than or equal to its own). **Success = true drug at rank <= 14** (top 10%, floor(0.1 x 146)). Chance per pair = 14/146 = 0.0959.
4. **Why a correlation.** For a fixed vector and randomly shuffled genes, a correlation has the same spread however many genes the drug calls, so drugs with long and short gene lists compete fairly; a plain mean of z over called genes would not. The pipeline's rank logic was checked on the model's own outputs: pairing each held-out repeat with a randomly chosen drug gave a top-14 rate of 0.0966 (n = 5,694) against the expected 0.0959.

## 7. Gates (decided from measured data only; applied automatically before any score is computed)
- **G0, coverage:** |U| >= 5,000 genes.
- **G1, reproducibility:** build one treated-minus-control contrast per replicate index (replicate i treated minus replicate i control; replicate numbers as in the GEO sample titles). Take the mean pairwise Spearman correlation across genes of U between these contrasts, r. Reliability of the full contrast r_SB = m r / (1 + (m - 1) r) with m = 3 (P1, S-b) or 2 (others); r_SB = 0 if r <= 0. **Gate: r_SB >= 0.50** (at least half of the variance of the measured response vector is reproducible). Threshold chosen as "signal at least as large as noise"; it was a judgment call for Raidh, accepted with his approval of the design (section 12, item T4).
- **G2, BRAF pairs only (P1, S-a, S-b):** among the 10 MPAS genes (PHLDA1, SPRY2, SPRY4, DUSP4, DUSP6, CCND1, EPHA2, EPHA4, ETV4, ETV5; Wagle 2018, Methods) that are present in U (at least 6 needed), at least 70% must have z < 0. If MAPK-output genes do not fall, the treatment did not do what a BRAF inhibitor does in a BRAF V600E line, and the data cannot serve as truth for "BRAF inhibitor".
- A pair that fails a gate is reported as **uninformative** with the gate values, is not counted in k, and nothing replaces it. All gate values are reported for all pairs.

## 8. Primary endpoint and decision rule
k = number of primary pairs (P1, P2, P3) that pass their gates; successes = how many of them have the true drug at rank <= 14. Exact chance of at least m successes by luck, per-pair chance 0.0959: k = 3: m = 1: 0.261, m = 2: 0.0258, m = 3: 0.00088; k = 2: m = 2: 0.00919.

| k | PASS (chance <= 0.01) | SUGGESTIVE (chance <= 0.05) | NOT SUPPORTED |
|---|---|---|---|
| 3 | 3 of 3 | 2 of 3 | 0 or 1 of 3 |
| 2 | 2 of 2 | none (1 of 2 has chance 0.18) | 0 or 1 of 2 |
| 0 or 1 | no verdict | no verdict | no verdict |

**Power (probability of reaching the level if the true per-pair success rate were q):**

| Level | q = 0.3 | q = 0.5 | q = 0.7 | q = 0.9 |
|---|---|---|---|---|
| k = 3, PASS (3 of 3) | 0.027 | 0.125 | 0.343 | 0.729 |
| k = 3, at least SUGGESTIVE (2 or more of 3) | 0.216 | 0.500 | 0.784 | 0.972 |
| k = 2, PASS (2 of 2) | 0.090 | 0.250 | 0.490 | 0.810 |

So "NOT SUPPORTED" means only that we did not see enough; it does not rule out moderate skill. The binomial chance level assumes the 146 drug labels are exchangeable under H0; the correlation score (6.4) makes that approximately true, and small same-target classes (2 to 4 drugs) change it negligibly. The three primary pairs involve three different drug classes (BRAF, PARP, CDK), so they are treated as independent.

**Calibration check made before the lock (model outputs and random numbers only; appendix).** The 0.0959 above is exact only if all 146 drug labels are exchangeable. Shuffling the gene order of z (20,000 shuffles, U drawn as a random 60% of the model vocabulary) gives the true drug a top-14 rate of 0.0935 for P1, 0.0880 for P2 and 0.1227 for P3 (standard error 0.002; other choices of U and 6,000 shuffles gave 0.093, 0.083 to 0.084, and 0.128 to 0.130). Consequences, using pair-specific rates 0.093, 0.083 and 0.129: for k = 3 the exact chances are 0.0010 for 3 of 3 (nominal 0.00088) and 0.028 for at least 2 of 3 (nominal 0.026), so the PASS and SUGGESTIVE lines hold. For k = 2 the chance of 2 of 2 is 0.0077 (P1 and P2), 0.0120 (P1 and P3) or 0.0107 (P2 and P3), against the nominal 0.0092: the two cases that include P3 sit just above the 0.01 line. **The decision table above is kept exactly as approved;** whenever a verdict is reported the report also states the S11 exact chance (section 9), and for a k = 2 PASS that includes P3 it says so explicitly.

## 9. Secondary endpoints (descriptive; none can change the verdict in section 8)
- **S1 percentile rank.** Rank/146 of the true drug for every pair, and for the informative primary pairs the exact one-sided chance of a mean rank this good or better (exact convolution of independent uniform ranks 1..146; no random numbers).
- **S2 score sensitivity.** Repeat the ranking with (a) Pearson correlation on z winsorised at the 0.5th and 99.5th percentiles, and (b) the vote-weighted mean of z over called genes. Report only whether the success/failure calls agree with the primary.
- **S3 target-class retrieval.** Success if any same-target drug (section 4; the class lists are written into the script, with PLX-4720 sharing the dabrafenib class) ranks <= 14. Chance per pair: dabrafenib class 0.263, niraparib class 0.335, dinaciclib class 0.183.
- **S4 inverted sign.** Whether the true drug sits in the bottom 14 (the model predicts the opposite).
- **S5 generic-prediction controls.** The percentile of (a) the DMSO prediction and (b) the all-drug mean vote vector among the 146 candidates' rho. If either is in the top 14, flag the pair as "possibly generic".
- **S6 stand-in pairs (S-a, S-b).** Rank of PLX-4720, of Dabrafenib, and of the best-ranked BRAF-class drug.
- **S7 TT at 12 h (S-c)** against the same predictions.
- **S8 confusion matrix.** For every measured response (rows) the percentile of each pair's true drug (columns), always using the predictions of the row's own line. The diagonal is the test; off-diagonal cells are wrong-drug controls (BRAF cells are expected to be high for each other).
- **S9 line retrieval.** Using the true drug's predictions in all 13 lines, rank of the true line; success if in the top 2 of 13 (chance 0.1538; for k = 3: 3 of 3 has chance 0.0036, at least 2 of 3 has 0.0637). Confounded by expression-level matching (a line's own called genes are better measured in its own data), so descriptive only.
- **S10 MAPK genes (descriptive).** For P1 and S-b: how many of the 10 MPAS genes the model calls and in which direction. Pre-lock observation: only 2 of 10 are called at all for dabrafenib in B-CPAP (SPRY4 and CCND1, one repeat each), so no test is possible.
- **S11 pair-specific luck rate (added at the lock; descriptive).** For every informative pair, shuffle the gene order of z 10,000 times (numpy `default_rng`, seed 20261222 + 17 x position of the pair in the list P1, P2, P3, S-a, S-b, S-c), recompute the true drug's rank each time, and report (a) the share of shuffles with rank <= 14 (this pair's own luck rate), (b) the shuffle p-value of the observed rank, and (c) for the informative primary pairs the exact chance (Poisson-binomial) of at least the observed number of successes using those pair-specific rates. The shuffle ignores gene-gene correlation in the real data, so it checks the rank score's calibration and does not replace section 8.

## 10. Known limitations (stated in advance)
1. **Case series.** At most 3 primary pairs; section 8 shows what that can and cannot show.
2. **Dose and time mismatch.** The model was asked at 5 µM only. Measured: 2 µM (P1), assumed 5 µM (P2), 10 nM (P3, 500x lower), 2 and 20 µM (S-a, S-b); times 48 h (P1, S-b), unknown (P2), 24 h (P3, S-a), 12 h (S-c); training transcription about 24 h.
3. **Different labs, platforms and conditions.** Array vs RNA-seq, TT in 2% FBS, authors' own pipelines; cell-line identity (STR) is not verified for the public datasets.
4. **Noisy designs.** P2, P3, S-a, S-b have n = 2 or 3 per arm; G1 flags the unreliable ones but cannot fix them.
5. **Normalisation.** Counts are scaled by library size, which cannot see a global drop in transcription (relevant for a CDK9-active drug such as dinaciclib).
6. **Truncated model output.** 94.4% of generations hit the token cap, so only the first part of each gene list exists.
7. **Prediction-side resolution differs by line.** Line-wide self-retrieval (appendix) is 0.605 for B-CPAP, 0.737 for CAL-62 and 0.989 for TT.
8. **Not independent of the BRAF class.** P1, S-a and S-b share biology; only P1 is primary.
9. **Pair selection.** The three pairs are all the public pairs that meet the rule; they are not a random sample of drugs or lines.
10. **Luck rate differs by pair.** About 0.093 (P1), 0.083 (P2), 0.129 (P3) rather than 0.0959 each (section 8); it does not change the k = 3 verdict lines and is reported through S11.
11. **File layouts unseen.** The column names and gene-ID type of the three non-array files are unknown until `fetch` runs. The script handles gene symbols, Ensembl IDs and Entrez IDs and the naming styles in 5.1; if it cannot, the pair is "data not usable" and a parser fix would be logged in `DEVIATIONS.md` before any score exists.

## 11. Interpretation, fixed in advance
- **PASS:** "In these case studies the model's thyroid prediction for the true drug is among the best-matching 10% of 146 drugs in every usable pair; drug-specific information in the prediction transfers to measured thyroid data." Not a claim about viability or usefulness. Natural next steps: Stage 2 (section 13) and more pairs.
- **SUGGESTIVE:** hypothesis only; report which pairs failed and why they might (dose, ceiling, gates).
- **NOT SUPPORTED:** "no evidence of drug-specific agreement in these case studies; the test could not rule out moderate skill." Together with the Link 2 failure in Paper #1 this would support the message that the model's thyroid outputs are of limited use for drug-response questions.
- **NO VERDICT:** report the gate values and stop; no replacement pairs.
- Reports go in `results/EXPLORATORY_thyroid_reality_check/ANALYSIS.md`, labelled EXPLORATORY, and may enter Paper #2 only, never Paper #1.

## 12. Order of operations, gates before running, and what was settled at the lock
1. Raidh reviewed draft 1 and replied "Approve design" on 22 December 2026 to the question "Approve this design so I can write and test the analysis script?". I read this as accepting R1 to R3 below as written (T4 included); R4 is unchanged.
2. Every `TODO(lock)` item is settled (list below).
3. `scripts/EXPLORATORY_thyroid_reality_check.py` and `tests/test_EXPLORATORY_thyroid_reality_check.py` were written and tested on synthetic data and the frozen CellGemma outputs only: all tests pass (62 at the lock), no measured expression value was opened.
4. **Lock commit:** this protocol, the analysis script, the mapping-table builder, the pre-lock script and its JSON, the tests, the two mapping tables, `MAPS_SOURCE.txt`, `ENVIRONMENT.txt`, the frozen CellGemma inputs and the frozen parser file, with hashes in the NEW file `notes/EXPLORATORY_thyroid_reality_check_LOCK_SHA256.txt` (`FROZEN_SHA256SUMS.txt` is not edited), committed and pushed to the dev branch **before any measured expression file is downloaded**. The analysis script refuses to run unless every hash matches and the lock file is committed in git; `--no-lock-check "reason"` overrides this and is written to `DEVIATIONS.md`.
5. Two stages, each run from the repository root as `python3 -I scripts/EXPLORATORY_thyroid_reality_check.py <stage>`:
   - `fetch`: download the four data files and four catalogue pages, hash them, check their format (prints only file names, table sizes, column names and which column was assigned to which arm; never an expression value; never reads model outputs), and parse each pair to a canonical log2 matrix in `.cache/`. It may be repeated after a parser fix; every fix is logged in `DEVIATIONS.md` and happens before any score exists.
   - `score`: gates, scoring, secondary endpoints, tables, `run_record.json` (input hashes, script hash, versions, lock commit, WITA times). It runs once (`--allow-rerun "reason"` is logged) and refuses to run without a fetch report.
   No step needs a protocol decision. I will still ask Raidh for a go before running `fetch`, because that is the point after which the data cannot be un-seen.
6. Write `ANALYSIS.md` with the verdict exactly as in section 8.

Gates before running: `sha256sum -c FROZEN_SHA256SUMS.txt` shows 10/10 OK before and after; lock commit pushed; synthetic tests pass; nothing spent.

**Changes between draft 1 and the lock (none touches the primary endpoint, the gates or the decision table):** (i) the S3 class lists are fixed in the script exactly as in section 4 (an earlier idea of deriving classes from the panel's target column was dropped); (ii) column matching uses letter/digit runs with a few accepted spellings (5.1); (iii) the tie rule is written down (6.3); (iv) S11 and its calibration finding are added (sections 8, 9, 10, appendix); (v) the array probe rule is stated in detail (5.2); (vi) the lock mechanism and two-stage run are described in step 4 and 5.

**TODO(lock) items, all settled:**
- T1 done: see 5.2 (RefSeq-based symbols; 774 multi-symbol clusters dropped).
- T2 handled by rule, not by looking: GSE217620 was not opened. `fetch` decides counts versus RPKM by one test (all entries whole numbers and the largest at least 100 means counts, otherwise RPKM-like with log2(x + 1)); it detects gene symbols, Ensembl or Entrez IDs; samples are assigned by 5.1. Dose (5 µM assumed) and time stay recorded as unconfirmed.
- T3 done: acceptance simulations (known d0 = 4, s0^2 = 0.05, 15,000 genes, 5 seeds each, all within the targets; worst relative errors over 8 seeds: 2-vs-2 d0 14.2%, s0^2 5.2%, var(z) 3.8%; 3-vs-3 d0 2.4%, s0^2 2.2%, var(z) 2.3%) are tests in the test file.
- T4 done by Raidh's approval (G1 r_SB >= 0.50 and G2 >= 70% as in section 7).
- T5 done: `hgnc_symbol_map.tsv` and `gpl23159_probe_to_symbol.tsv` with hashes in `MAPS_SOURCE.txt` and in the lock file.
- T6 done: `data/EXPLORATORY_thyroid_reality_check/ENVIRONMENT.txt`.
- T7 done at the lock commit.
- T8 done: `results/EXPLORATORY_thyroid_reality_check/DEVIATIONS.md` exists from the lock; the script appends to it.

**Decisions R1 to R4 (draft 1).** R1 keep the primary family as P1 to P3 and the PASS/SUGGESTIVE rule in section 8; R2 accept the gate thresholds in section 7; R3 keep P3 (dinaciclib) as primary despite the 500x dose gap (the rule was set before looking, and dropping it after seeing the gap would be selection). R1 to R3: accepted by Raidh's "Approve design". R4: Stage 2 stays unapproved until a quote is shown.

## 13. Optional Stage 2 (NOT approved; no money without Raidh's approval of a quoted amount)
After Stage 1 is reported, regenerate CellGemma at each pair's measured dose, with all 146 drugs at that same common dose and 3 repeats each: 4 line-dose combinations (B-CPAP at 2 µM and at 20 µM, TT at 0.01 µM, 8505C at 2 µM; CAL-62 needs none if 5 µM is confirmed), so 4 x 146 x 3 = 1,752 generations. Earlier Runpod A100 runs cost roughly $0.0012 to $0.0014 per generation, so very roughly $2 to $4 plus start-up; a real quote is needed before any approval. The same analysis would then be rerun and reported separately as Stage 2. It would not replace the Stage 1 verdict.

## 14. Sources (existence checked against Europe PMC or the GEO site on 22 Dec 2026)
- Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol 2004. doi:10.2202/1544-6115.1027.
- Wagle M-C, Kirouac D, et al. A transcriptional MAPK Pathway Activity Score (MPAS) is a clinically relevant biomarker in multiple cancer types. npj Precis Oncol 2018. doi:10.1038/s41698-018-0051-4 (PMC5871852). Note: the paper's Results text names 9 genes while its Methods name 10 (adds PHLDA1); the Methods list is used.
- PARP inhibitor shuts down the global translation of thyroid cancer through promoting Pol II binding to DIMT1 pause. Int J Biol Sci 2023 (PMID 37564214, PMC10411462): source of GSE217620; states human hg19 alignment and 5 µM as the effective niraparib concentration. Author list not recorded here.
- GEO series GSE171483, GSE217620, GSE114069, GSE178267 (catalogue pages read; associated papers for the other three not looked up).
- GEO platform GPL23159 (Clariom S): the annotation table (probe-to-gene text only) was read to build `gpl23159_probe_to_symbol.tsv`.
- HGNC complete set (see section 3). Tahoe-100M drug list: `drug_metadata.parquet` (379 drugs).

## Appendix: pre-lock feasibility (CellGemma side only; no measured data)
Produced by `scripts/EXPLORATORY_thyroid_reality_check_prelock.py` (output `results/EXPLORATORY_thyroid_reality_check/prelock_feasibility.json`, 22 Dec 2026).
- **Vocabulary and mapping.** 18,300 distinct symbols called at least once, 2,669,673 calls in total. 98.43% of distinct symbols (99.53% of calls) are current HGNC approved symbols; 143 more (0.45% of calls) map through a unique previous symbol; 7 map only by alias (not used); 1 is ambiguous; 136 do not match (0.01% of calls; e.g. a doubled sign such as "++CEMIP").
- **Self-retrieval ceiling.** Hold out one generation per drug as a pseudo-response and rank the 146 drugs' other two generations by Spearman correlation. Chance of top 14 is 0.0959. Across the 13 lines the mean top-14 rate is 0.785 (range 0.605 to 0.989). This is a loose reference: a measured response is richer than one generated list.

| Pair | Rank of the same drug when each repeat is held out | Genes called in at least one of 3 repeats | Line-wide top-14 rate |
|---|---|---|---|
| B-CPAP x Dabrafenib (P1) | 1, 1, 1 | 783 | 0.605 |
| CAL-62 x Niraparib (P2) | 39, 25, 33 | 1,199 | 0.737 |
| TT x Dinaciclib (P3, S-c) | 1, 1, 1 | 958 | 0.989 |
| 8505C x PLX-4720 (S-a) | 1, 1, 1 | 632 | 0.872 |
| B-CPAP x PLX-4720 (S-b) | 1, 1, 1 | 900 | 0.605 |

- **MPAS genes.** All 10 are in the model vocabulary and are approved symbols; in B-CPAP x Dabrafenib only SPRY4 and CCND1 are called at all (one repeat each).

- **Calibration of the rank score (shuffled-z null; added at the lock).** For each pair the gene order of z was shuffled and the true drug's rank recomputed (no measured data; CellGemma outputs and random numbers only; pessimistic ties). Share of shuffles with rank <= 14, expected 0.0959 if the drug labels were exchangeable:

| Pair | 20,000 shuffles, U = random 60% of vocabulary (10,891 genes), SE 0.002 | 6,000 shuffles, other random U | 6,000 shuffles, U = 60% most often called genes |
|---|---|---|---|
| P1 B-CPAP x Dabrafenib | 0.0935 | 0.0927 | 0.0925 |
| P2 CAL-62 x Niraparib | 0.0880 | 0.0840 | 0.0825 |
| P3 TT x Dinaciclib | 0.1227 | 0.1302 | 0.1275 |
| S-a 8505C x PLX-4720 | not run | 0.0885 | 0.0867 |
| S-b B-CPAP x PLX-4720 | not run | 0.0877 | 0.0927 |

  Mean null rank was 72.8 to 74.0 against 73.5 for a uniform rank, so the average behaviour is right; the differences are in the tail (P3's vote vector is more distinct from the other drugs' vectors, which makes a top-14 landing more likely by luck).
- **Call counts.** "Genes called" in the table above counts a gene if any of the 3 repeats lists it. The 3-repeat mean vote vector has slightly fewer non-zero entries because votes can cancel (+1, -1 and absent): 782, 1,185, 957, 632 and 900 for P1, P2, P3, S-a and S-b. A test ties both counts to the committed JSON.
