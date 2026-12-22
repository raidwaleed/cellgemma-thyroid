# EXPLORATORY: thyroid reality check — analysis (Tuesday 22 December 2026)

**Status:** EXPLORATORY. Written about 08:38 WITA by a Claude Code session (AI assistant) for Raidh Shaaz Waleed. Protocol: `notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md` (locked at commit `9d5d420`). May enter Paper #2 only, never Paper #1. Cost: $0. Nothing published. `FROZEN_SHA256SUMS.txt`: 10/10 OK before and after.
**Run times (WITA):** `fetch` 08:22, locked `score` 08:35, pre-declared sensitivity S12 08:36. No override of the lock was used, and no locked file, rule or threshold was changed after the lock.

## 1. Headline: the locked verdict (protocol section 8)

**NOT SUPPORTED.** Two of the three primary pairs could be scored (k = 2), and one of them had the true drug in the top 14 of 146 drugs. The rule for k = 2 needs both.

- Protocol wording for this verdict (section 11): *no evidence of drug-specific agreement in these case studies; the test could not rule out moderate skill.*
- Chance of at least one success out of two by luck alone: 0.183 (nominal per-pair rate 0.0959) or 0.168 with each pair's own shuffled-z rate (S11: 0.090 and 0.085). So one success of two is unremarkable.
- Plain meaning: for the dabrafenib pair the model clearly missed; for the niraparib pair the rank criterion was met, but a descriptive control (S5) says the match is probably generic rather than niraparib-specific (section 4).

## 2. What actually happened (and what did not go to plan)

| Pair | Role | Outcome |
|---|---|---|
| P1 B-CPAP x dabrafenib (GSE171483, array) | primary | scored |
| P2 CAL-62 x niraparib (GSE217620, RNA-seq table) | primary | scored |
| P3 TT x dinaciclib (GSE114069) | primary | **not scorable under the locked rule**: the count table's columns are named "Sample 1" to "Sample 16" and no public record says which is which (protocol 5.1: no guessing) |
| S-a 8505C x PLX-4720 stand-in (GSE178267) | secondary | not readable: binary .xls and `xlrd` is not in the pinned environment (pre-declared in `ENVIRONMENT.txt`) |
| S-b B-CPAP x PLX-4720 stand-in (vemurafenib 20 µM) | secondary | scored |
| S-c TT x dinaciclib 12 h | secondary | not scorable (same reason as P3) |

- Because P3 was lost, the design became k = 2 (decision table: both needed). That follows from the file layout, not from any outcome. Details and the exact sources checked are in `results/EXPLORATORY_thyroid_reality_check/DEVIATIONS.md`, Entry 1.
- One thing was added before any score existed: sensitivity analysis S12 (section 5). It cannot change the verdict.
- P2's file is named "counts" but its entries are not all whole numbers, so the locked rule used log2(x + 1) (not counts per million). Its dose (5 µM assumed) and treatment time are unconfirmed.

## 3. Locked results

Rank is the position of the true drug among 146 candidates (1 = best match to the measured response, success = rank 14 or better). rho is the Spearman correlation between the model's predicted gene votes (3-repeat mean, 5 µM) and the measured moderated t-statistics over the retained genes.

| Pair | Gates | Rank of 146 | rho | Success | Notes |
|---|---|---|---|---|---|
| P1 B-CPAP x dabrafenib | G1 r_SB 0.966; G2 7 of 7 measurable MAPK genes down; 10,172 genes | **130** | -0.050 | no | not in the bottom 14 (that needs rank 133 or worse), but close |
| P2 CAL-62 x niraparib | G1 r_SB 0.897; 7,934 genes | **3** | +0.201 | yes | tight pack at the top, see 4.2 |
| S-b B-CPAP x PLX-4720 (vemurafenib 20 µM) | G1 r_SB 0.970; G2 8 of 8; 10,172 genes | **143** | -0.076 | no | flagged inverted (bottom 14); shares its control arm with P1, so not independent evidence |

The data themselves are good: replicate contrasts agree (G1), and the BRAF-inhibitor samples show the expected loss of MAPK output genes (for example DUSP6 z = -20.6, ETV4 -13.7, CCND1 -11.5 in P1).

## 4. Descriptive secondary endpoints (none can change the verdict; many comparisons, no multiplicity control)

### 4.1 B-CPAP, BRAF inhibitors (P1, S-b)
- **S10 MAPK check.** For dabrafenib the model called 2 of the 10 MAPK-pathway genes at all, and both are weak (+0.33): CCND1, which is measured strongly **down** (z = -11.5), and SPRY4. The canonical readouts DUSP6, ETV4 and ETV5 got no vote. So the model did not reproduce the on-target pathway signature that the data clearly show.
- **Best-matching drugs** (top of P1): foretinib 0.166, palbociclib 0.153, lestaurtinib 0.150, niraparib 0.137, XAV939 0.136; the same names lead S-b. Palbociclib (CDK4/6, a cell-cycle drug) at rank 2 is at least consistent with the measured CCND1 fall; this is a post hoc observation, not tested.
- **Same-target class (S3):** best rank 71 (SB590885 71, PLX-4720 137): the BRAF class is not recovered.
- **S5 flags:** the average-over-all-drugs template ranks 6th in B-CPAP, so a generic template matches the measured response better than dabrafenib's own prediction.
- **S9:** using dabrafenib's predictions from all 13 lines against B-CPAP's measured response, B-CPAP's own prediction ranks 13th of 13.

### 4.2 CAL-62, niraparib (P2)
- **The rank-3 success is probably generic.** The S5 control (the model's average prediction over all 146 drugs for CAL-62) ranks **1st**: it matches the measured niraparib response better than any single drug, niraparib included. The protocol says to flag this as "possibly generic".
- **Tight pack.** The top eight drugs have rho 0.193 to 0.212 (A-366, VX-11e, niraparib, lapatinib, RO-3306, lestaurtinib, OSI-027, P22077), and the median drug already has rho 0.121. Niraparib sits inside that pack, not above it.
- **No PARP-class pattern.** Olaparib ranks 14, rucaparib 74, veliparib 113. S3 "success" (best class rank 3) is niraparib itself.
- **Not line-specific either:** S9 line rank 4 of 13.
- For contrast, the shuffled-z control (S11) says a rank this good would occur for unrelated z in only 1.6% of shuffles, so the correlation is real but is shared across many drugs' predictions.

### 4.3 Other
- S1 (mean-rank test across the two scored primary pairs): exact one-sided chance 0.41.
- S8 (each measured response against the four study drugs): niraparib's prediction is the best match for all three measured responses (percentile 0.02 to 0.03), including the two BRAF ones. That fits the picture of niraparib's prediction behaving like a generic template rather than a drug-specific one (descriptive; four drugs only).

## 5. Pre-declared sensitivity S12: TT x dinaciclib under an ASSUMED column order

**This is not the verdict.** It was defined and committed (`ab4e4fa`, `22835dc`) before any score existed and runs the same locked code on P3 and S-c after assuming that column "Sample k" is the k-th sample of the GEO listing (GSM3132043 to GSM3132058). That assumption is unverified.

- **Outcome-blind checks, all passed:** layout (16 columns and the 16 expected titles in order); cell-line blocks 16 of 16 samples closer to their own cell line (TT vs MZ-CRC-1); replicate pairing 14 of 16 (12 required). These checks cannot show which replicate pair is treated: that rests on the GEO listing order (0 nM listed before 10 nM within each time point).
- **Results.** Dinaciclib is rank **1 of 146** at both 24 h (P3x: rho 0.138, next best LJI308 0.097, median -0.027) and 12 h (S-cx: rho 0.141, next best 0.109). Gates passed (G1 r_SB 0.988 and 0.992). Shuffled-z luck rate 0.123 and 0.124; shuffle p of the observed rank 0.017.
- **Not generic.** The all-drug template ranks 87th (88th at 12 h) and the DMSO prediction 35th, so the match is not explained by the average prediction.
- **Drug-specific, not line-specific.** Using dinaciclib's predictions from all 13 lines against TT's measured response, TT's own prediction ranks 13th of 13 (S9). The model's dinaciclib signature transfers; its TT-specific part does not help. Other CDK drugs do not follow: RO-3306 ranks 48 and palbociclib 38.
- **Descriptive three-pair verdict "as if P3x counted as P3": SUGGESTIVE** (2 of 3 in the top 14; nominal chance 0.026, 0.027 with the shuffled-z rates). **It differs from the locked verdict (NOT SUPPORTED).** The locked verdict stays the headline.
- **Why it cannot replace the verdict.** The column order is assumed, the dose gap is 500x (10 nM measured vs 5 µM modelled), and the protocol said P3 is unscorable without a documented key. Even if the data owners later confirm the order, that confirmation arrives after the results are known and would only turn this into a post hoc exploratory point.

## 6. Limitations
1. Two scorable primary pairs. With a true per-pair success rate of 0.5, "2 of 2" is reached 25% of the time, so NOT SUPPORTED cannot rule out moderate skill.
2. Dose and time gaps: P1 2 µM vs 5 µM modelled; P2 5 µM assumed, time unknown; P3x/S-cx 10 nM; S-b 20 µM. The optional matched-dose rerun (protocol 13) was not run and is not approved.
3. One cell line and one drug per pair; the three BRAF-type comparisons share B-CPAP controls (P1 and S-b are not independent).
4. The model's lists are truncated (94.4% of generations stopped at the 1,024-token limit) and call only about 600 to 1,200 genes for the drugs and lines studied here, so most genes carry zero votes.
5. S5 and S9 depend on the model's all-drug and all-line structure and are descriptive; no multiplicity control for section 4.
6. S12 rests on an unverified column order; S-a (8505C) is unread (a post hoc rescue would be possible by installing `xlrd`).
7. Public data only; measured responses come from different labs, platforms and normalisations.

## 7. What can and cannot be said
- **Can say:** in a locked, one-shot test on measured, drug-treated thyroid transcriptomes, CellGemma's predictions did not meet the pre-registered rule. The model missed the on-target MAPK signature of two BRAF inhibitors in a BRAF-mutant line even though the data are clean; the one pair that met the rank rule is matched about as well by the model's generic template; and, only under an assumed column order, dinaciclib was retrieved at rank 1 in a drug-specific but not line-specific way.
- **Cannot say:** anything about viability, patients or clinical use; that the model has or lacks skill in general; that dinaciclib retrieval is confirmed; or why each result came out as it did (the hypothesis that the model captures global, drug-class-wide effects better than pathway-specific ones is untested).
- **Link to Paper #1:** consistent with its "Link 2 fails" message, but this study does not test viability. Keep it in Paper #2 as an exploratory case series.

## 8. Possible next steps (none started; each needs a decision)
1. **Ask the GSE114069 authors for the sample key** (one email; sending needs your approval). It would document S12's assumption but not change the locked verdict.
2. **Stage 2, matched-dose regeneration** (protocol section 13; about 1,752 generations, roughly $2 to $4 plus start-up; needs a real quote and your approval of the amount).
3. **More documented thyroid pairs** in a new locked protocol (the only way to get a confirmatory 3-pair test).
4. **Rescue S-a** by installing `xlrd` (post hoc, secondary, BRAF-redundant: low value).

## 9. Files and reproduction
- Locked outputs: `RESULTS_TABLES.md`, `pair_results.json`, `run_record.json` (hashes, versions, lock commit), `fetch_report.json`, `rho_P1.csv`, `rho_P2.csv`, `rho_Sb.csv`, `SCORING_DONE.json`.
- S12: `SENSITIVITY_S12.md`, `SENSITIVITY_S12.json`, `rho_P3x_assumed_order.csv`, `rho_Scx_assumed_order.csv`, `SENSITIVITY_S12_DONE.json`. Scripts: `scripts/EXPLORATORY_thyroid_reality_check.py` (stages `fetch`, `score`), `scripts/EXPLORATORY_thyroid_reality_check_p3_assumed_order.py`; tests: 83 passing.
- Reproduce (from the repository root, public data, CPU, about a minute): `python3 -I scripts/EXPLORATORY_thyroid_reality_check.py fetch`, then `score`, then the S12 script. Scoring is deliberately one-shot; a second run needs `--allow-rerun "reason"` and is logged.
