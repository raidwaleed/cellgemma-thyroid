# EXPLORATORY: thyroid reality check, ROUND 2 — analysis (Friday 25 December 2026)

**Status:** EXPLORATORY. Written about 16:15 WITA by a Claude Code session (AI assistant) for Raidh Shaaz Waleed. Protocol: `notes/EXPLORATORY_PROTOCOL_thyroid_round2.md` (LOCKED, version 1; lock commit `a6db76d`, Wednesday 23 December 2026, 04:07 WITA). May enter Paper #2 only, never Paper #1. Cost: $1.72 of GPU rental in total for the 39 new model runs (three pod attempts; the first two produced nothing, see `run_attempts/ATTEMPT_LOG.md`); nothing else was spent. Nothing published or sent. Checks before `score` and again after it (16:10 WITA): `FROZEN_SHA256SUMS.txt` 10/10 OK; Round 1 lock 14 files and Round 2 lock 43 files, no mismatches.
**Run times (WITA, Friday 25 December):** model runs 14:57 to 15:10 (pod created to deleted), model-only gate G-gen 15:11, `fetch` 15:40, one-shot `score` 16:02. No override of the lock was used, `DEVIATIONS.md` has no entries, and no locked file, rule or threshold was changed after the lock.

## 0. Plain-language summary (for Raidh)

- **The question.** In two thyroid cancer cell lines (8505C and CAL-62), public experiments treated real cells with four different drugs each. If CellGemma knows something drug-specific, then for each real result the model's prediction *for the drug that was actually used* should fit better than its predictions for the other three drugs of that line.
- **How it is scored.** For each real result I ask where each drug's prediction ranks among the 146 drugs of the model's panel (rank 1 = best fit; the "percentile" is the rank as a fraction, so lower is better). The test adds up the percentiles of the four true drug-and-result pairs in each line, then asks how often a random shuffle of "which drug goes with which result" would add up as low or lower. No random numbers are used: all 576 shuffles (24 per line, both lines together) are counted exactly.
- **The answer under the rule fixed in advance: NOT SUPPORTED.** 60 of the 576 shuffles scored as well as or better than the real pairing, so p = 60/576 = 5/48 = 0.104. The bars were 0.05 for SUGGESTIVE and 0.01 for PASS.
- **A mixed picture, not a clean zero.** The real pairing scored better than the average shuffle (total 2.64 against 3.48; lower is better). Three drugs matched their own response well: auranofin in 8505C (1st of the 146 panel drugs for its response), erianin in CAL-62 (7th) and THZ531 in CAL-62 (9th). The other five did not reach the top 14: dabrafenib 118th (the model called none of the 10 MAPK-pathway genes that the data show falling), NU7441 100th, THZ1 100th, and U0126 29th in 8505C and 23rd in CAL-62 (about the top fifth).
- **What it can and cannot tell us.** My simulation with made-up numbers (protocol Appendix C) says this test catches strong skill about 64% of the time and moderate skill about 39% of the time. So NOT SUPPORTED means "no clear drug-specific skill in these two lines", not "no skill". It says nothing about viability, patients or other cell lines.
- **Together with Round 1** (also NOT SUPPORTED) this fits the message that the model's thyroid outputs are of limited use for drug-specific questions. The three drugs that did match are a lead for a possible new locked study, not a finding.

## 1. Headline: the locked verdict (protocol section 6.6)

**NOT SUPPORTED** (exact p = 5/48 = 0.104, above the 0.05 bar).

- All eight primary responses were informative (four per line), so the test had its full design strength (smallest possible p = 1/576). None of the three NO-VERDICT conditions applied (no line with at least 3 informative primary responses; smallest possible p above 0.05; G-gen failing).
- Observed total T = 2.643 (8505C 1.697 + CAL-62 0.946; lower is better). Of the 576 joint re-pairings, 60 gave a total at most that low. The average total over all re-pairings is 3.476. Within a line, 7 of the 24 re-pairings were strictly better than the real pairing in 8505C, and 3 of 24 in CAL-62.
- Protocol wording for this verdict (section 10): *no evidence of drug-specific agreement in these case studies; the test could detect strong but not moderate skill.*
- No single pair decides it (S8, section 4.4): leaving out any one primary pair still gives NOT SUPPORTED, with p between 1/16 (0.0625, without A1) and 43/144 (0.2986, without B5).
- **What I wrote down before any Round 2 data were opened (protocol section 0; my expectations, not facts), against what happened.** NOT SUPPORTED more likely than not: it happened. A1 (dabrafenib in 8505C) expected to fail because the model never lists any of the 10 MAPK-pathway genes: it failed (rank 118; 0 of 10 called, while all 10 fall in the data). A "MEK-like" match for U0126 as the likeliest place for a positive: true at the class level (S3, section 4.2), not for U0126's own prediction (ranks 29 and 23). I also noted that the model's repeats single out dabrafenib and NU7441 in 8505C perfectly (rank 1 of 146 every time); that internal structure did not match reality for either drug (ranks 118 and 100).

## 2. What actually happened (and what did not go to plan)

1. **The model runs took three attempts.** The 39 new CellGemma generations (13 drug-and-line conditions x 3 repeats at 5 µM) were produced on the third rented GPU pod. The first pod had a faulty GPU on its host. On the second, my auto-stop erased the pod's temporary disk before I had copied the outputs out (my design mistake, after a session restart left the pod idle). The third attempt kept its outputs on an attached disk, took about 80 seconds of generation, gave all 39 rows with no errors, and was hash-checked after copying. Total GPU rental: $1.72 (above the $1.50 first approved; you approved the third try knowingly). Details: `run_attempts/ATTEMPT_LOG.md`.
2. **Model-only gate G-gen passed** (before any measured file was downloaded): the three re-run bridging drugs each ranked 1st of 146 against their earlier prediction vectors (the rule needs the top 14 for 2 of 3); mean called genes 459.3 new against 453.3 existing; share of generations stopped at the token cap 0.923 against 0.903. Caveat: the new runs came from a different GPU type than the earlier ones; G-gen checks drift but cannot prove the two sets are equivalent.
3. **Data download (`fetch`):** all 8 files matched the sizes and hashes recorded in the structure look, and all 8 primary pairs parsed with their sample labels. No primary pair was dropped for data reasons. The share of gene IDs that mapped to gene symbols was 68% to 97% across the eight primary files.
4. **Quality gates on the measured data: every primary pair passed.** G0 (at least 5,000 genes): 6,228 to 10,888. G1 (replicate reliability at least 0.50): 0.70 (B4, the lowest) to 0.99. G2 (the MAPK-pathway genes fall under a BRAF or MEK inhibitor): A1 10 of 10, B6 10 of 10, B7 8 of 8 present, so the drugs clearly worked in those cells. G3 (every sample mapped): yes. Replicates per arm: 2 to 4.
5. **Not scored:** the secondary A2 and B10 (never inspected, no reader was written; the protocol said so in advance) and the 1 µM arm of B9 (failed G1: reliability 0.19).
6. **The one-shot `score` stage ran once (16:02 WITA) and was not re-run.**
7. **Tests, re-run after `score`:** Round 1: 83 of 83 pass. Round 2: 144 of 145 pass. The one failing Round 2 test is the guard that asserts no fetch or scoring file exists before your go; it fails by design now that `fetch` and `score` have been run (`PRE_SCORE_GATES.md`). I did not edit it because it is a locked file.

## 3. Locked results

### 3.1 The eight primary responses (rank of the true drug among the 146 panel drugs; lower is better)

| Pair | Line | Drug applied | Measured dose, time | Replicates (control vs treated) | Replicate reliability (G1; needs 0.50) | Rank of the true drug (of 146 or 147) | Percentile (lower is better) |
|---|---|---|---|---|---|---|---|
| A1 | 8505C | Dabrafenib | not in GEO or the paper's Methods | 4 vs 4 | 0.94 | 118 | 0.808 |
| A3 | 8505C | NU7441 | 20 µM, 24 h | 3 vs 3 | 0.99 | 100 | 0.685 |
| B5 | 8505C | Auranofin | 3 µM, time not stated | 2 vs 2 | 0.85 | 1 | 0.007 |
| B6 | 8505C | U0126 | 10 µM, 24 h | 2 vs 2 | 0.93 | 29 | 0.197 |
| B1 | CAL-62 | THZ531 | 400 nM, 6 h | 2 vs 2 | 0.99 | 9 | 0.061 |
| B3 | CAL-62 | THZ1 | 100 nM, 6 h | 2 vs 2 | 0.83 | 100 | 0.680 |
| B4 | CAL-62 | Erianin | 50 nM, 48 h | 3 vs 3 | 0.70 | 7 | 0.048 |
| B7 | CAL-62 | U0126 | 10 µM, 24 h | 2 vs 2 | 0.95 | 23 | 0.156 |

### 3.2 The line-up (what the primary test is built from; S2)

Each cell shows where the prediction of the drug in that row places among the 146 panel drugs for the real response in that column (0.007 means better than about 99% of the panel; 0.9 means worse than about 90%). The bold diagonal is the real pairing. The test adds up the diagonal and asks how often a random re-pairing of rows and columns would add up to as little or less.

**8505C** (real total 1.697; average over the 24 re-pairings 2.051)

| drug whose prediction is used | A1 (Dabrafenib) | A3 (NU7441) | B5 (Auranofin) | B6 (U0126) |
|---|---|---|---|---|
| Dabrafenib | **0.808** | 0.610 | 0.863 | 0.500 |
| NU7441 | 0.795 | **0.685** | 0.808 | 0.705 |
| Auranofin | 0.163 | 0.769 | **0.007** | 0.939 |
| U0126 | 0.068 | 0.027 | 0.259 | **0.197** |

**CAL-62** (real total 0.946; average over the 24 re-pairings 1.425)

| drug whose prediction is used | B1 (THZ531) | B3 (THZ1) | B4 (Erianin) | B7 (U0126) |
|---|---|---|---|---|
| THZ531 | **0.061** | 0.109 | 0.272 | 0.306 |
| THZ1 | 0.612 | **0.680** | 0.279 | 0.531 |
| Erianin | 0.673 | 0.735 | **0.048** | 0.619 |
| U0126 | 0.136 | 0.129 | 0.354 | **0.156** |

### 3.3 The exact test

- Observed T = 2.643 (28360/10731). 60 of 576 joint re-pairings have T at most that: p = 60/576 = 5/48 = 0.104. No random numbers are involved.
- Decision rule (fixed before any data): p at most 0.01 PASS; at most 0.05 SUGGESTIVE; otherwise NOT SUPPORTED. Result: NOT SUPPORTED.

## 4. Descriptive secondary endpoints (pre-specified as descriptive; none can change the verdict; many comparisons, no multiplicity control; my readings of them were not pre-specified)

### 4.1 Top-14 retrieval, luck rates and generic controls (S1, S11, S5)

| Pair | Drug | Rank | In top 14? | Luck rate (how often a shuffled version of this response puts a drug in the top 14) | Shuffle p (how often a shuffled response ranks this drug as well or better) | DMSO prediction: position | All-drug mean template: position |
|---|---|---|---|---|---|---|---|
| A1 | Dabrafenib | 118 | no | 0.084 | 0.815 | 118 | 1 (flag) |
| A3 | NU7441 | 100 | no | 0.080 | 0.694 | 78 | 2 (flag) |
| B5 | Auranofin | 1 | **yes** | 0.119 | 0.013 | 138 | 79 |
| B6 | U0126 | 29 | no | 0.099 | 0.207 | 49 | 16 |
| B1 | THZ531 | 9 | **yes** | 0.090 | 0.056 | 57 | 144 |
| B3 | THZ1 | 100 | no | 0.077 | 0.689 | 79 | 138 |
| B4 | Erianin | 7 | **yes** | 0.085 | 0.037 | 5 (flag) | 15 |
| B7 | U0126 | 23 | no | 0.070 | 0.131 | 132 | 1 (flag) |

- **S1 (Round 1's rule):** the true drug is in the top 14 for **3 of the 8** primary pairs: B5 auranofin (rank 1), B4 erianin (rank 7) and B1 THZ531 (rank 9). With each pair's own luck rate (0.070 to 0.119, from 10,000 shuffles of the gene order) the exact chance of 3 or more of 8 by luck alone is 0.027. The protocol states that this endpoint is not hub-robust (a drug whose prediction fits every response can fake a success) and cannot change the verdict; the hub-robust line-up test gives 0.104.
- **S5 generic controls:** the all-drug mean template ranks in the top 14 for A1 (1st), A3 (2nd) and B7 (1st), and the DMSO prediction does for B4 (5th, above erianin's own 7th, so B4 may be partly an "easy" response). B5 (auranofin) and B1 (THZ531) have no generic control in the top 14.
- **What the line-up matrices add:** auranofin fits its own 8505C response (0.007) far better than the other three responses (0.163, 0.769, 0.939), and erianin fits B4 (0.048) far better than its other CAL-62 responses (0.673, 0.735, 0.619); both are drug-specific within their line, not generic. THZ531 fits its own response (0.061) but also THZ1's (0.109), as two similar drugs would.

### 4.2 U0126, class retrieval (S3) and the MAPK genes (S10)

- **S3:** for U0126, the best-ranked of the four MEK-inhibitor panel drugs sits at rank 1 for the 8505C response (B6) and rank 4 for CAL-62 (B7). Each is a hit (a class member in the top 14; chance 0.33 per response; the two are not independent). U0126's own prediction ranks 29th and 23rd, so what matches is MEK-like rather than U0126-specific. For dabrafenib (A1) the best BRAF-class panel drug ranks 102nd (chance 0.26, no hit).
- **U0126 in 8505C is a "hub":** its prediction fits three of the four 8505C responses better than any other drug's prediction does (A1 0.068, A3 0.027, B6 0.197); the exception is B5, where auranofin's own prediction fits best (0.007). A prediction that fits everything gives the true drug an unfair edge in a simple top-14 count. The line-up test is built so that such a hub earns no advantage, because its low values also appear in every re-pairing (protocol section 6, item 7).
- **S10:** in all three MAPK-targeted responses the data show the expected drop of the MAPK-pathway genes (A1 10 of 10, B6 10 of 10, B7 8 of 8 present). The model called none of the 10 for dabrafenib. For U0126 it called one gene in each line (CCND1 in 8505C, DUSP6 in CAL-62), each with a mean vote of −0.33, which is the right direction but weak; the other genes got no call.

### 4.3 Other secondary endpoints

- **S4 (inverted sign, true drug in the bottom 14):** B2 (THZ1 in B-CPAP, rank 139) and the 1 µM arm of B8 (rank 138).
- **S6 secondary pairs:** B2 THZ1 in B-CPAP rank 139; B8 DEL-22379 in 8505C rank 40; B9 DEL-22379 in CAL-62 rank 47. A2 and B10 were not attempted.
- **S7 sensitivity arms:** A3 at 48 h rank 93 (24 h: 100); B1 at 100 nM rank 5 (400 nM: 9); B8 at 1 µM rank 138 (10 µM: 40); B9 at 1 µM failed G1.
- **S9 line retrieval (the two panel drugs, A1 and A3):** using dabrafenib's predictions from all 13 lines, the true line (8505C) ranks 9th of 13; using NU7441's predictions 9th (8th at 48 h). Neither is in the top 2, so there is no line specificity.
- **THZ1 and THZ531 (CAL-62):** the model's THZ531 prediction fits THZ1's real response (percentile 0.109) much better than THZ1's own prediction does (0.680). Swapping the two would have scored 0.925 instead of 0.946 for CAL-62. The protocol anticipated this (section 6, item 8, and limitation 8): swapping two similar drugs changes little, which makes the test conservative for similar drugs, not invalid.

### 4.4 Leave-one-pair-out (S8)

| Pair left out | Exact p | Verdict |
|---|---|---|
| A1 (Dabrafenib in 8505C) | 1/16 = 0.0625 | NOT SUPPORTED |
| A3 (NU7441 in 8505C) | 1/8 = 0.1250 | NOT SUPPORTED |
| B5 (Auranofin in 8505C) | 43/144 = 0.2986 | NOT SUPPORTED |
| B6 (U0126 in 8505C) | 5/72 = 0.0694 | NOT SUPPORTED |
| B1 (THZ531 in CAL-62) | 3/16 = 0.1875 | NOT SUPPORTED |
| B3 (THZ1 in CAL-62) | 11/144 = 0.0764 | NOT SUPPORTED |
| B4 (Erianin in CAL-62) | 5/16 = 0.3125 | NOT SUPPORTED |
| B7 (U0126 in CAL-62) | 11/72 = 0.1528 | NOT SUPPORTED |

### 4.5 Pooled with Round 1 (S12, descriptive, no pooled p-value)

Across both rounds there are 10 informative primary pairs: Round 1's dabrafenib in B-CPAP (rank 130) and niraparib in CAL-62 (rank 3, flagged in Round 1 as probably a generic match), and the eight above. The true drug is in the top 14 in 4 of those 10 (niraparib, auranofin, erianin, THZ531). The full pooled table is in `RESULTS_TABLES.md`.

## 5. Limitations

1. **Power.** Eight responses in two lines: about 39% power at moderate skill and 64% at strong skill (made-up-number simulation that assumes independent pairs, so the real power is probably a little lower). NOT SUPPORTED cannot rule out moderate skill.
2. **Two cell lines only** (8505C and CAL-62), four responses each. Other lines (B-CPAP, TT and so on) are not in the primary test.
3. **Dose and time mismatch.** The model was asked at 5 µM. Measured: THZ531 400 nM, THZ1 100 nM, erianin 50 nM, auranofin 3 µM, U0126 10 µM, NU7441 20 µM, dabrafenib unknown. Times: 6 h (THZ531, THZ1), 48 h (erianin), 24 h (U0126, NU7441), unknown (dabrafenib, auranofin). Where a series had several arms, the protocol's rule took the one closest to 5 µM and 24 h (D3). The optional dose-matched rerun (Stage 2) was not run and is not approved.
4. **Different labs, platforms and conditions; small replicate numbers** (2 to 4 per arm; B4 has the lowest reliability, 0.70); cell-line identity was taken from the series labels, not verified.
5. **Truncated model output.** 92% of the new generations stopped at the 1,024-token cap (90% of the existing ones), so only the first part of each gene list exists.
6. **New drugs come from a different run, on a different GPU type, than the 146 panel drugs.** Six of the eight pairs use such drugs (THZ531, THZ1, erianin, auranofin, and U0126 twice). G-gen passed but cannot prove equivalence.
7. **Non-independence.** U0126 appears in both lines; THZ1 and THZ531 (CAL-62) and the MAPK drugs (8505C) have similar real responses. The exact test conditions on the observed matrices and does not model cross-line dependence.
8. **My readings of the secondary endpoints in section 4 were not pre-specified** and carry no multiplicity control; the S1 chance (0.027) in particular is not hub-robust.
9. **Pair selection.** The pairs are the public ones that met the rule; they are not a random sample of drugs or lines.
10. **Not scored:** A2 and B10 (no reader written), and the B9 1 µM arm (failed G1).

## 6. What can and cannot be said

- **Can say:** in a locked, one-shot line-up test on eight measured drug responses in two thyroid cell lines, CellGemma's predictions did not meet the pre-registered rule (exact p = 0.104; bar 0.05). The model missed the MAPK-pathway signature that the data show for dabrafenib and U0126 (S10). Three of the eight applied drugs (auranofin, erianin, THZ531) were retrieved in the top 14 of 146. Within their line, auranofin and erianin fit their own response much better than the other drugs' predictions do (for erianin the DMSO prediction also ranks 5th, so part of that match may be generic); with five misses, the total did not beat random re-pairing at the 0.05 level.
- **Cannot say:** anything about viability, patients or clinical use; that the model has or lacks skill in general or in other cell lines; that the three matches are real; or why each result came out as it did (dose and time mismatch, truncated outputs and platform differences are candidates; none was tested).
- **Link to Paper #1 and Round 1:** both locked verdicts are NOT SUPPORTED, which is consistent with Paper #1's "Link 2 fails" message (this study does not test viability). Round 2's descriptive top-14 count (3 of 8, exact chance 0.027) is more than luck usually gives, but that count is not hub-robust and was not the test, so it is a lead, not a finding. Because Round 2's test has about 39% (moderate) and 64% (strong) power, this is "limited", not "none". Keep it in Paper #2 as an exploratory case series.

## 7. Possible next steps (none started; each needs your decision)

1. **Stop here and write it up** as an exploratory case series together with Round 1. This is my pick: Round 2 did what it was for, which was to remove the "only two scorable pairs" weakness, and the verdict is clear.
2. **Stage 2, dose-matched regeneration** (protocol section 13): 3,528 generations, reported separately and unable to replace this verdict. If attempt 3's speed holds (6.17 s per drug-and-line condition, 1,176 conditions), that is about 2 hours of GPU time, roughly $4.4 on a secure pod at $2.19 an hour plus set-up, so I would budget about $5, as in the protocol. It needs a real quote and your approval of an amount. It would test whether the dose mismatch explains the misses. This round's $1.72 for 39 generations came mostly from failed attempts and idle time (the generation itself took 80 seconds), and a 2-hour run would be exposed to the same session restarts, so the plan would have to be built around them.
3. **A new locked study with more pairs** (the only route to a better-powered confirmatory test); the three matching drugs (auranofin, erianin, THZ531) are the natural starting point.
4. **A second header-only look at A2 and B10** (protocol D8): low value, both are secondary.
5. **The Round 1 email to the GSE114069 authors** (still unsent): it would only document Round 1's S12 assumption.

## 8. Files and reproduction

- **Written by the locked `score` stage:** `RESULTS_TABLES.md`, `pair_results.json` (all gates and secondary endpoints), `run_record.json` (hashes, versions and the lock commits), `SCORING_DONE.json`, `percentile_matrix_8505C.csv`, `percentile_matrix_CAL62.csv`, one `rho_*.csv` per response (the scores of all drugs), and `score_stdout.txt` (what the script printed).
- **Before scoring:** `fetch_report.json` and `fetch_stdout.txt`; `ggen_report.json` and `GGEN_REPORT.md`; `new_runs/` (the 39 new generations, byte-identical to what the pod produced); `PRE_SCORE_GATES.md`; `run_attempts/`.
- **Scripts:** `scripts/EXPLORATORY_thyroid_round2.py` (stages `verify-lock`, `ggen`, `fetch`, `score`) and the generation runner `runpod/EXPLORATORY_run_round2_runpod.py`. Tests: Round 1 83 of 83 pass; Round 2 144 of 145 pass (the guard test, section 2).
- **Reproduce (CPU only; the internet is needed for `fetch`; the model outputs are already committed, so no GPU is needed):** from the repository root run `python3 -I scripts/EXPLORATORY_thyroid_round2.py ggen`, then `fetch`, then `score`. Scoring is deliberately one-shot: a second run needs `--allow-rerun "reason"` and is logged.
