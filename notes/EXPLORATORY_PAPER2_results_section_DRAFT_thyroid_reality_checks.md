# EXPLORATORY DRAFT: proposed Paper #2 section on the thyroid reality checks (Rounds 1 and 2)

**Status: DRAFT WRITE-UP, NOT INTEGRATED, NOT PUBLISHED.** Written Friday 25 December 2026 by a Claude Code session (AI assistant) for Raidh Shaaz Waleed, on his instruction "Draft write-up". This file is **a proposal for text to add to `notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.md`**; it does not edit that manuscript, and nothing here has been merged into it. Everything is **EXPLORATORY** and may enter Paper #2 only, never Paper #1.

**This text was drafted by an AI assistant and must be read and verified by the author before any use.** Every number below was copied by a generator script directly out of the committed result files and re-checked against them (section 9); the *wording, framing and emphasis* are the assistant's and are the part that needs your judgement.

**Sources of every number:** `results/EXPLORATORY_thyroid_reality_check/` (Round 1: `ANALYSIS.md`, `pair_results.json`, `run_record.json`, `SENSITIVITY_S12.json`) and `results/EXPLORATORY_thyroid_round2/` (Round 2: `ANALYSIS.md`, `pair_results.json`, `run_record.json`, `ggen_report.json`, `fetch_report.json`, `RESULTS_TABLES.md`). Protocols: `notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md` (lock `9d5d420`) and `notes/EXPLORATORY_PROTOCOL_thyroid_round2.md` (lock `a6db76d`).

---

## 0. How to read this (plain language, for Raidh)

- **What the two rounds asked.** Not "does the model predict whether cells die" (that is Paper #1, and the answer there was no). This asks something more basic: when a real experiment adds a drug to thyroid cancer cells, do CellGemma's predicted gene changes *for that drug* look more like what really happened than its predictions for other drugs do?
- **Why this may be the most original piece of the project.** Paper #1 tested the model against a number (how many cells survive). These two rounds test it against the thing the model actually outputs, a list of gene changes, measured in the same kind of cells. I found no published test of CellGemma against measured drug-treated thyroid transcriptomes, but my searches were narrow: section 8 says how narrow, and why you should not write "first" anywhere.
- **Both answers were the same: NOT SUPPORTED.** Round 1 (3 planned pairs, 2 usable) and Round 2 (8 pairs, a stronger design) each failed the rule that was fixed in writing before any data were opened.
- **But it is not a clean zero.** In Round 2 the real pairing did score better than the average shuffle, and three of the eight drugs were retrieved near the top (auranofin 1st, erianin 7th, THZ531 9th). The misses are what sank it, above all the MAPK-targeted drugs: the measured data show the MAPK genes collapsing and the model barely mentions them.
- **The honest summary:** limited and uneven drug-specific signal, well short of the bar, in a test that could only have caught strong skill about 64% of the time.
- **What I suggest you do with it.** Add it to Paper #2 as its own study (section 1 proposes "Study #6"). In my view it is the most methodologically defensible study in that manuscript: locked in advance, one-shot, public data, $1.72 of compute, and a null reported as a null. Most of the rest of Paper #2 is high-multiplicity exploration; this is not.

---

## 1. Where this would go in Paper #2, and under what label

| Paper #2 location | What to add | Why |
|---|---|---|
| **§3 Methods, new §3.6** | Section 2 of this file | The rounds use a different input (bulk DepMap profiles, not the 13 primary ATC profiles of §3.4) and a different outcome (measured GEO transcriptomes, not model-vs-model), so they need their own methods paragraph. |
| **§4 Results, new §4.10** | Section 3 of this file | The manuscript currently ends its results at §4.9 (Study #5). |
| **§5 Discussion** | Section 4 of this file | Adds a fourth numbered point and one sentence to the existing point 3. |
| **§6 Limitations** | Section 5 of this file | Two new numbered items. |
| **§8 Verified References** | Section 6 of this file | 10 new references, all checked on Europe PMC. |
| **§9 Figure index** | Section 7 of this file | One new figure row (the figure exists: `results/EXPLORATORY_thyroid_round2/fig_thyroid_reality_checks.{png,pdf}`). |
| **§7 Data Availability** | One sentence (section 7 of this file) | Names the 10 new GEO series. |

**Label: "Study #6" is proposed, and the decision is yours.** Paper #2 currently uses #2, #2B, #3A-#3D, #4, #5. These rounds were run after Study #5 and are methodologically unlike the rest (locked before execution, single pre-declared endpoint), so a new top-level number fits. If you would rather keep them visually separate from the exploratory scans, the alternative is to label them **"Study #6 (locked)"** throughout, which is what I have done in the draft text below.

**One framing point worth your decision.** Paper #2's existing Studies #3B-#3D *use* CellGemma's thyroid predictions as hypothesis generators (palbociclib immune priming, `PAX8+FOXE1` CRISPRa, drug-sequencing). Study #6 reports that those same predictions do **not** reliably single out the drug that was applied. That is not a contradiction (one is a within-model comparison, the other an external test), but a reader will notice it, so the draft states it explicitly in the Discussion rather than leaving it to be found.

---

## 2. Proposed Paper #2 §3.6 (Methods)

> ### 3.6 Locked External Reality Checks Against Measured Drug-Treated Thyroid Transcriptomes (Study #6)
>
> - **Question and design.** Two independently locked, one-shot "line-up" studies asked whether CellGemma's predicted transcriptional response to a drug resembles the *measured* response of the same drug in the same human thyroid cancer cell line, more closely than its predictions for other drugs do. Both protocols (`notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md`, lock commit `9d5d420`; `notes/EXPLORATORY_PROTOCOL_thyroid_round2.md`, lock commit `a6db76d`) fixed every pair, gate, statistic, decision threshold and interpretation **before any measured expression value was opened**, and were committed to git before the analysis stage could run; the analysis scripts refuse to execute if any locked file's SHA-256 differs, and the scoring stage is single-run by construction.
> - **Model predictions (frozen).** The `5,733` existing thyroid generations of Study #1 (`google/cellgemma-e4b`, pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`, native bf16, `5 µM`, `temperature = 0.7`, `top_k = 64`, `top_p = 0.95`, `max_new_tokens = 1024`, `R = 3`, bulk DepMap-derived Source profiles) supply the 146-drug candidate panel; signed `+GENE`/`-GENE` votes are parsed with Study #1's frozen parser and averaged over the 3 replicates. Round 2 additionally required `39` new generations (`13` line x drug conditions x `3` replicates) for drugs outside that panel, produced under identical settings (`\$1.72` of A100 rental across three pod attempts; `results/EXPLORATORY_thyroid_round2/run_attempts/ATTEMPT_LOG.md`).
> - **Comparability gate on the new generations (`G-gen`, model-side only, run before any measured file was downloaded).** Three drugs already present in the panel were re-generated as bridges and had to rank in the top 14 of 146 against their earlier prediction vectors for at least 2 of 3; mean called genes and the token-cap share had to stay within `25%` of the existing runs. Observed: bridging ranks `1, 1, 1`; called genes `459.3` (new) vs `453.3` (existing, `n = 1,314`); token-cap share `0.923` vs `0.903`. The gate passed; it detects drift but cannot prove equivalence (the new runs used a different GPU instance).
> - **Measured responses.** Public GEO series only (`10` series; §7). Per response: HGNC-approved symbols (or unique previous symbols; never aliases), counts to `log2 CPM` and everything else to `log2(x+1)` by a rule fixed per file before the files were read, gene set `U` = the `60%` most highly expressed genes within the model vocabulary, and `z` = the Smyth moderated *t* of treated minus control. Samples were assigned to arms **only** by public labels (GSM, title, library name or description); a file whose columns could not be assigned unambiguously was declared unusable rather than guessed (this cost Round 1 one of its three primary pairs).
> - **Quality gates, measured side.** `G0` at least `5,000` genes in `U`; `G1` Spearman-Brown replicate reliability at least `0.50`; `G2` (BRAF- and MEK-inhibitor responses only) at least `70%` of the `10` MPAS MAPK output genes present in `U` must fall under treatment (Wagle et al. 2018); `G3` every manifest sample mapped. A response failing a gate is dropped and nothing replaces it.
> - **Score and statistic.** `rho(d, r)` = Spearman correlation between drug `d`'s vote vector and response `r`'s measured `z` over `U`; `pct(d, r)` = the rank-percentile of `rho(d, r)` among all other panel drugs (lower is better). **Round 1's endpoint** was a per-pair count: the applied drug in the top 14 of 146 (chance `0.0959` per pair), with a pre-tabulated decision table by the number of usable pairs. **Round 2's endpoint** is an exact within-line pairing test: `T` = the sum of `pct` over each line's own drug-response pairs, and the null enumerates **all** re-assignments of that line's drugs to its responses (`4! x 4! = 576` joint re-pairings), giving an exact one-sided `p` with no random numbers. The pairing test was chosen because it is robust to "hub" predictions that fit every response: a hub earns the same `pct` under every re-pairing and so cannot move `T`.
> - **Decision rules, fixed in advance.** Round 2: `p <= 0.01` PASS, `p <= 0.05` SUGGESTIVE, otherwise NOT SUPPORTED; NO VERDICT if no line had at least 3 informative responses, if the smallest attainable `p` exceeded `0.05`, or if `G-gen` failed. Round 1's table required all usable pairs to succeed. All secondary endpoints were declared descriptive in advance and cannot change either verdict.
> - **Power (simulation with assumed effect sizes; protocol Appendix C).** Simulating the same design (`2` lines of `4` responses), Round 2 rejects at `p <= 0.05` in `39.1%` of datasets under moderate skill and `63.6%` under strong skill, with a false-positive rate of `0.045` under no skill and `0.066` under strong drug-side hubness. The skill levels are assumptions, not measurements of CellGemma.
>
> *Sources: `notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md`; `notes/EXPLORATORY_PROTOCOL_thyroid_round2.md`; `scripts/EXPLORATORY_thyroid_reality_check.py`; `scripts/EXPLORATORY_thyroid_round2.py`; `results/EXPLORATORY_thyroid_round2/ggen_report.json`; `results/EXPLORATORY_thyroid_round2/power_sim_output.txt`.*

---

## 3. Proposed Paper #2 §4.10 (Results)

> ### 4.10 Two Locked External Reality Checks: CellGemma's Predicted Thyroid Responses Do Not Reliably Single Out the Applied Drug (EXPLORATORY Study #6, Figure 10)
>
> Studies #2-#5 above use CellGemma's predicted perturbation responses as hypothesis generators without an external test of those predictions against measured drug-treated thyroid data. Study #6 supplies that test twice, under protocols locked and committed before any measured value was opened. **Both rounds returned the pre-specified verdict NOT SUPPORTED**, and both are reported here in full, including the partial successes.
>
> **Round 2 (primary, better-powered design; `8` responses, `2` lines).** All `8` primary responses passed every gate and were informative (`4` per line), so the test ran at full design strength. The applied drug's own prediction placed **`1`st** for auranofin in 8505C, **`7`th** for erianin and **`9`th** for THZ531 in CAL-62, but **`118`th** for dabrafenib, **`100`th** for NU7441, **`100`th** for THZ1, and `29`th / `23`rd for U0126 in the two lines (out of `146` candidates where the applied drug is itself in the frozen panel, `147` where it had to be generated specially and added). The exact within-line pairing statistic was `T = 2.643` (8505C `1.697` + CAL-62 `0.946`; lower is better) against a re-pairing mean of `3.476`; `60` of the `576` joint re-pairings scored at least as well, giving **exact `p = 5/48 = 0.104`** against a `0.05` bar: **NOT SUPPORTED**.
> No single response drives the result: leaving out any one primary pair still returns NOT SUPPORTED, with `p` from `1/16` (`0.062`, without A1) to `5/16` (`0.312`, without B4).
>
> **Table 10.1 — Round 2 primary responses (locked).** Rank is the applied drug's own prediction among the candidate drugs (`1` = best fit): `146` for A1 and A3, whose drugs are in the frozen panel, and `147` where the applied drug was generated specially and added to it. `G1` is replicate reliability (Spearman-Brown; gate `0.50`).
>
> | ID | Line | Drug applied | GEO series | Measured dose, time | Replicates (ctrl vs trt) | Genes in `U` | `G1` | Rank | Percentile |
> |---|---|---|---|---|---|---|---|---|---|
> | A1 | 8505C | Dabrafenib | `GSE327924` | not stated in GEO or Methods | `4` vs `4` | `10,888` | `0.94` | **`118`** of `146` | `0.808` |
> | A3 | 8505C | NU7441 | `GSE319513` | `20 µM`, `24 h` | `3` vs `3` | `10,144` | `0.99` | **`100`** of `146` | `0.685` |
> | B5 | 8505C | Auranofin | `GSE266999` | `3 µM`, time not stated | `2` vs `2` | `10,675` | `0.85` | **`1`** of `147` | `0.007` |
> | B6 | 8505C | U0126 | `GSE190711` | `10 µM`, `24 h` | `2` vs `2` | `10,882` | `0.93` | **`29`** of `147` | `0.197` |
> | B1 | CAL-62 | THZ531 | `GSE137697` | `400 nM`, `6 h` | `2` vs `2` | `8,923` | `0.99` | **`9`** of `147` | `0.061` |
> | B3 | CAL-62 | THZ1 | `GSE120176` | `100 nM`, `6 h` | `2` vs `2` | `6,228` | `0.83` | **`100`** of `147` | `0.680` |
> | B4 | CAL-62 | Erianin | `GSE299493` | `50 nM`, `48 h` | `3` vs `3` | `10,723` | `0.70` | **`7`** of `147` | `0.048` |
> | B7 | CAL-62 | U0126 | `GSE190711` | `10 µM`, `24 h` | `2` vs `2` | `10,882` | `0.95` | **`23`** of `147` | `0.156` |
>

> *Two reading decisions, both recorded in the locked manifest before the data were opened.* In `GSE327924` (A1) **both** arms are the same control-shRNA cells (`8505c_shCtrl_Vehicle` vs `8505c_shCtrl+dabrafenib`), so the shRNA background is matched across the contrast and the comparison is vehicle versus drug. In `GSE190711` (B6, B7) the sample labels give the U0126 concentration as `10 mM`; the paper's Methods state a final concentration of `10 µM`, which the protocol recorded as the intended value and treated the label as a typo.

> **Table 10.2 — the line-up matrices (Figure 10A, B).** Each cell is `pct(row drug's prediction, column's measured response)`; the real pairing is the diagonal, and the exact test asks how often a re-pairing sums as low.
>
> *8505C* (real total `1.697`; mean over its `24` re-pairings `2.051`)
>
> | prediction used | A1 (Dabrafenib) | A3 (NU7441) | B5 (Auranofin) | B6 (U0126) |
> |---|---|---|---|---|
> | Dabrafenib | **`0.808`** | `0.610` | `0.863` | `0.500` |
> | NU7441 | `0.795` | **`0.685`** | `0.808` | `0.705` |
> | Auranofin | `0.163` | `0.769` | **`0.007`** | `0.939` |
> | U0126 | `0.068` | `0.027` | `0.259` | **`0.197`** |
>
> *CAL-62* (real total `0.946`; mean over its `24` re-pairings `1.425`)
>
> | prediction used | B1 (THZ531) | B3 (THZ1) | B4 (Erianin) | B7 (U0126) |
> |---|---|---|---|---|
> | THZ531 | **`0.061`** | `0.109` | `0.272` | `0.306` |
> | THZ1 | `0.612` | **`0.680`** | `0.279` | `0.531` |
> | Erianin | `0.673` | `0.735` | **`0.048`** | `0.619` |
> | U0126 | `0.136` | `0.129` | `0.354` | **`0.156`** |
>
> **Round 1 (first round; `3` planned primary pairs, `2` usable).** Dabrafenib in B-CPAP placed `130`th of `146` (`rho = -0.050`) and niraparib in CAL-62 placed `3`rd (`rho = 0.201`); the vemurafenib stand-in (PLX-4720, secondary, sharing B-CPAP's control arm) placed `143`rd and fell in the pre-declared inverted band. The decision table required both usable pairs to succeed, so the verdict was **NOT SUPPORTED** (one success of two; chance of at least one by luck `0.183`). The third planned pair (dinaciclib in TT, `GSE114069`) was declared unusable at the `fetch` stage because its count table's columns are named `Sample 1`-`Sample 16` with no public key, and the protocol forbade guessing.
> Round 1's one success is itself doubtful: the model's **all-drug mean template** ranked `1`st for that response, i.e. a generic prediction matched the measured niraparib response better than niraparib's own prediction did, and the protocol's rule flags such a pair as "possibly generic". The measured data themselves were clean: replicate reliability `G1` was `0.97` (P1), `0.90` (P2) and `0.97` (S-b), and the two BRAF-inhibitor arms passed `G2` with `7` of `7` and `8` of `8` MAPK genes down, so the misses are not a data-quality artefact.
>
> **Table 10.3 — every planned pair of both rounds (locked).** Round 1's pre-declared `S12` sensitivity result is deliberately absent from this table and reported separately below, because it rests on an assumption and cannot be promoted to evidence.
>
> | Round | ID | Line | Drug | Status | Rank |
> |---|---|---|---|---|---|
> | 1 | P1 | B-CPAP | Dabrafenib | informative | `130` of `146` |
> | 1 | P2 | CAL-62 | Niraparib | informative | `3` of `146` |
> | 1 | P3 | TT | Dinaciclib | not usable | n/a |
> | 1 | S-a | 8505C | PLX-4720 | not usable | n/a |
> | 1 | S-b | B-CPAP | PLX-4720 | informative | `143` of `146` |
> | 1 | S-c | TT | Dinaciclib | not usable | n/a |
> | 2 | A1 | 8505C | Dabrafenib | informative | `118` of `146` |
> | 2 | A3 | 8505C | NU7441 | informative | `100` of `146` |
> | 2 | B5 | 8505C | Auranofin | informative | `1` of `147` |
> | 2 | B6 | 8505C | U0126 | informative | `29` of `147` |
> | 2 | B1 | CAL-62 | THZ531 | informative | `9` of `147` |
> | 2 | B3 | CAL-62 | THZ1 | informative | `100` of `147` |
> | 2 | B4 | CAL-62 | Erianin | informative | `7` of `147` |
> | 2 | B7 | CAL-62 | U0126 | informative | `23` of `147` |
>
> Round 2's pre-declared secondary count (`S1`) put the applied drug in the top 14 in `3` of the `8` primary responses (auranofin, erianin, THZ531); the exact chance of that many or more, under each response's own shuffled-null retrieval rate, is `0.027`. That count is descriptive, is not hub-robust and cannot change the verdict. Pooling the two rounds descriptively (no pooled *p*-value was pre-specified and none is computed), the applied drug lands in the top 14 in **`4` of `10`** informative primary responses: niraparib (Round 1, flagged generic), auranofin, erianin and THZ531.
>
> **Where the model failed, and where it did not (descriptive; no multiplicity control).**
>
> 1. **The MAPK failure is the sharpest finding.** In all three MAPK-targeted Round 2 responses the measured data show the expected collapse of the MPAS pathway genes (`G2`: of the genes present in `U`, `10` of `10` fall for dabrafenib in 8505C, `10` of `10` for U0126 in 8505C and `8` of `8` for U0126 in CAL-62). CellGemma's dabrafenib prediction named **none** of the `10` genes, and its U0126 prediction named exactly one per line (`CCND1` in 8505C, `DUSP6` in CAL-62), each with a weak mean vote of `-0.33`. Round 1 showed the same pattern in a different line, laboratory and platform, and with the sign wrong: for dabrafenib in B-CPAP the model named only `2` of the `10`, both **upward** (`CCND1` and `SPRY4`, mean vote `+0.33`) although the measured `CCND1` fell hard (`z = -11.5`), while the canonical readouts `DUSP6` (`z = -20.6`), `ETV4` (`-13.7`) and `ETV5` (`-9.4`) drew no vote at all. The omission is therefore reproducible across two rounds, two laboratories and two platforms.
> 2. **Class-level MEK signal without drug-level signal.** For the two U0126 responses the best-ranked of the four MEK-inhibitor panel drugs placed `1`st (8505C) and `4`th (CAL-62) — both pre-declared hits (chance `0.33` per response, and the two are not independent) — while U0126's own prediction placed `29`th and `23`rd. For dabrafenib the best BRAF-class drug placed `102`nd (Round 2) and `71`st (Round 1), no hit. The model appears to carry some MEK-pathway-level information that it does not resolve to the specific compound.
> 3. **Two retrievals look drug-specific, one looks partly generic.** Auranofin fits its own 8505C response (`pct = 0.007`) far better than the other three 8505C responses (`0.163`, `0.769`, `0.939`), and its generic controls are far down (DMSO `138`th, all-drug template `79`th); erianin likewise fits its own response (`0.048`) against `0.673`, `0.735`, `0.619`, but there the **DMSO prediction ranks `5`th**, above erianin's own `7`th, so part of that match may be non-specific. THZ531 fits its own response (`0.061`) and THZ1's almost as well (`0.109`), exactly as two close analogues should.
> 4. **Generic templates beat real drugs more often than they should.** The model's all-drug mean template ranked in the top 14 for `3` of the `8` Round 2 responses (`1`st for dabrafenib, `2`nd for NU7441, `1`st for U0126 in CAL-62) and `6`th / `1`st in Round 1's two scored pairs. Where a generic template outranks the applied drug's own prediction, a simple top-14 count would read as success without any drug-specific information; this is precisely what Round 2's pairing test is built to discount.
> 5. **No cell-line specificity.** For the two drugs with predictions in all 13 thyroid lines, the true line ranked `9`th of `13` (dabrafenib in 8505C) and `9`th (NU7441), and `13`th of `13` in Round 1 (dabrafenib in B-CPAP). A drug's predicted signature transfers across lines; the line-specific part does not help.
> 6. **Secondary responses, for completeness.** THZ1 in B-CPAP ranked `139`th (in the pre-declared inverted band); DEL-22379 ranked `40`th (8505C) and `47`th (CAL-62) at `10 µM`, and `138`th at `1 µM` in 8505C, while its CAL-62 `1 µM` arm failed `G1` (`0.19`). Dose-sensitivity arms moved ranks only modestly (NU7441 `100` -> `93` from `24 h` to `48 h`; THZ531 `9` -> `5` from `400 nM` to `100 nM`). Two secondary pairs (`GSE286108`, `GSE55603`) were never inspected and are reported as not attempted.
>
> **The one result that must not be promoted (Round 1 `S12`).** Round 1 pre-declared, in its deviations log and *before any score existed*, a sensitivity analysis that would score the unusable dinaciclib pair under the **assumption** that column `Sample k` is the `k`-th GEO sample. Three outcome-blind structural checks passed (cell-line blocks `16/16`, replicate pairing `14/16` against a required `12`). Under that assumption dinaciclib ranked **`1`st of `146`** at `24 h` (`rho = 0.138`) and `1`st at `12 h`, with the generic controls far behind (all-drug template `87`th, DMSO `35`th) and no line specificity (`13`th of `13`) — and the descriptive three-pair verdict would have been **SUGGESTIVE**, which differs from the locked verdict. It is reported as a sensitivity result and nothing more: the column key is unverified, the measured dose (`10 nM`) is `500x` below the modelled `5 µM`, and the protocol had already declared the pair unscorable. A dated, unsent email to the data's authors asking for the key is drafted in the repository; a reply would arrive after the results are known and so could only make this a documented post-hoc observation.
>
> *Sources: `results/EXPLORATORY_thyroid_reality_check/ANALYSIS.md`, `pair_results.json`, `SENSITIVITY_S12.json`, `DEVIATIONS.md`; `results/EXPLORATORY_thyroid_round2/ANALYSIS.md`, `pair_results.json`, `RESULTS_TABLES.md`, `ggen_report.json`, `fetch_report.json`, `run_attempts/ATTEMPT_LOG.md`.*

---

## 4. Proposed Paper #2 §5 (Discussion) addition

> 4. **An External Reality Check Bounds What the Predictions Above Can Support (Study #6):** Studies #2B-#5 treat CellGemma's predicted perturbation responses as hypothesis generators. Study #6 tested those predictions directly against measured drug-treated thyroid transcriptomes under two separately locked protocols, and both returned the pre-specified **NOT SUPPORTED** (Round 2 exact `p = 0.104`; Round 1 one success of two usable pairs). The failures are informative rather than uniform: the model reproducibly omitted the MAPK output signature that the measured data show collapsing under BRAF and MEK inhibition in both rounds, recovered the MEK *class* (best class member `1`st and `4`th) without resolving the specific compound, showed no cell-line specificity (`9`th, `9`th and `13`th of `13`), and had a generic all-drug template outrank the applied drug's own prediction in `3` of `8` Round 2 responses — yet retrieved three applied drugs near the top (auranofin `1`st, erianin `7`th, THZ531 `9`th). The practical reading for this manuscript is that the perturbation predictions used in Studies #3B-#3D are better treated as **class- or program-level signals than as compound-specific ones**, and that any hypothesis resting on one compound's predicted signature rather than its class needs orthogonal support before it is acted on. Because Round 2's design rejects only about `64%` of the time under strong simulated skill, NOT SUPPORTED bounds the evidence rather than refuting the model. The result is not isolated: an independent cross-compound mismatched-control audit of CellGemma in reproductive toxicology likewise found the matched compound scoring below the mismatched ones, and benchmark work across `12` other perturbation models reports a median true-signature-first rate near `2%` and chance-level discrimination once response strength is matched. That work also offers a candidate mechanism we did not test — an "input echo", in which much of the predicted response restates the genes already highest in the prompt — which would produce both the unnamed MAPK genes and the generic template outranking the applied drug.

**Also proposed:** one clause added to the existing Discussion point 3 ("Focal Hypotheses to Lock Before Any Further Scans"), since Study #6 is a worked example of exactly what that point asks for:

> ... the immediate next step is to **freeze one or two focal claims** under an independently time-stamped confirmatory plan or test them directly at the bench (`notes/WETLAB_COLLABORATOR_PACK.md`) — the pattern Study #6 follows, where the protocol, scripts, gates and decision thresholds were hashed and committed before any measured value was opened, and the resulting null was reported as a null.

---

## 5. Proposed Paper #2 §6 (Limitations) additions

> 8. **Study #6 Is a Small, Low-Powered Case Series on Public Data:** Round 2's primary test rests on `8` measured responses in `2` cell lines (`8505C` and `CAL-62`, `4` each) and Round 1 on `2` usable pairs; simulation with assumed effect sizes gives about `39%` power at moderate and `64%` at strong skill, so **NOT SUPPORTED does not exclude moderate drug-specific skill**. The model was queried at a single fixed `5 µM` while measured doses ranged from `50 nM` to `20 µM` (two unknown) and exposure times from `6 h` to `48 h`, so dose and time mismatch is uncontrolled and could alone explain misses; the optional dose-matched regeneration (`3,528` generations, budgeted at about `\$5`) was not run. Replicates are `2`-`4` per arm, series come from different laboratories, platforms and normalisations, cell-line identity was taken from series labels rather than verified, about `90`-`92%` of generations stopped at the `1,024`-token cap, and `6` of the `8` Round 2 responses relied on drugs generated in a later run on a different GPU instance (gate `G-gen` passed but cannot prove equivalence). The pairs are the public datasets that met the rule, not a random sample of drugs or lines.
> 9. **Study #6's Secondary Endpoints Are Descriptive and Its One Striking Retrieval Rests on an Unverified Assumption:** Every endpoint in Study #6 other than the two locked primaries was pre-declared descriptive, carries no multiplicity control, and cannot change either verdict. Neither top-14 count — Round 2's own `3` of `8` (exact chance `0.027` under each response's shuffled-null rate) nor the pooled `4` of `10`, for which no test was pre-specified and none was computed — is robust to hub predictions, which is why the hub-robust pairing test (exact `p = 0.104`) is the headline rather than either count. Round 1's `S12` dinaciclib retrieval at rank `1` of `146` depends on an assumed sample-column key that no public record documents, and on a `500x` dose gap; it is a sensitivity analysis and is excluded from every verdict. Two secondary pairs were never inspected, and one sensitivity arm failed its reliability gate.

---

## 6. Proposed additions to Paper #2 §8 (Verified References)

Nine were checked against Europe PMC on 25 December 2026 by the PubMed ID that the GEO series record itself lists; the tenth (`GSE137697`) lists no PubMed ID and was located by an exact title search instead (first caveat below). Each GEO accession was read from the public GEO series record the same day. Numbering continues from the manuscript's current `21`.

| # | Reference | PMID | DOI | GEO series | Used for |
|---|---|---|---|---|---|
| 22 | **Noronha S et al. 2026**. CRISPR-Based Gene Dependency Screens Reveal Mechanism of BRAF Inhibitor Resistance in Anaplastic Thyroid Cancer. *Mol Carcinog*. | `PMID:42035477` | `10.1002/mc.70122` | `GSE327924` | Round 2 A1 (dabrafenib, 8505C) |
| 23 | **Ding L et al. 2026**. Direct coupling and protective activation of DRP1 by the DNA-PKcs inhibitor KU-57788 synergizes with ferroptosis in anaplastic thyroid cancer cells. *Cell Death Dis*. | `PMID:42049705` | `10.1038/s41419-026-08595-3` | `GSE319513` | Round 2 A3 (NU7441/KU-57788, 8505C) |
| 24 | **An SC et al. 2024**. Auranofin as a Novel Anticancer Drug for Anaplastic Thyroid Cancer. *Pharmaceuticals (Basel)*. | `PMID:39459033` | `10.3390/ph17101394` | `GSE266999` | Round 2 B5 (auranofin, 8505C) |
| 25 | **Zaballos MA et al. 2022**. Inhibiting ERK dimerization ameliorates BRAF-driven anaplastic thyroid cancer. *Cell Mol Life Sci*. | `PMID:36056964` | `10.1007/s00018-022-04530-9` | `GSE190711` | Round 2 B6, B7 (U0126) and B8, B9 (DEL-22379) |
| 26 | **Geng M et al. 2019**. Targeting CDK12-mediated transcription regulation in anaplastic thyroid carcinoma. *Biochem Biophys Res Commun*. | `PMID:31615655` | `10.1016/j.bbrc.2019.10.052` | `GSE137697` | Round 2 B1 (THZ531, CAL-62) |
| 27 | **Cao X et al. 2019**. Targeting Super-Enhancer-Driven Oncogenic Transcription by CDK7 Inhibition in Anaplastic Thyroid Carcinoma. *Thyroid*. | `PMID:30924726` | `10.1089/thy.2018.0550` | `GSE120176` | Round 2 B2, B3 (THZ1) |
| 28 | **Zhang Q et al. 2025**. Erianin induces apoptosis and pyroptosis via MAPK/ERK and PI3K/Akt pathways and synergizes with anlotinib in anaplastic thyroid carcinoma. *Front Pharmacol*. | `PMID:40978473` | `10.3389/fphar.2025.1596873` | `GSE299493` | Round 2 B4 (erianin, CAL-62) |
| 29 | **Bonaldi E et al. 2021**. BRAF Inhibitors Induce Feedback Activation of RAS Pathway in Thyroid Cancer Cells. *Int J Mol Sci*. | `PMID:34072194` | `10.3390/ijms22115744` | `GSE171483` | Round 1 P1, S-b (dabrafenib, vemurafenib; B-CPAP) |
| 30 | **Hou X et al. 2023**. PARP inhibitor shuts down the global translation of thyroid cancer through promoting Pol II binding to DIMT1 pause. *Int J Biol Sci*. | `PMID:37564214` | `10.7150/ijbs.81895` | `GSE217620` | Round 1 P2 (niraparib, CAL-62) |
| 31 | **Valenciaga A et al. 2018**. Transcriptional targeting of oncogene addiction in medullary thyroid cancer. *JCI Insight*. | `PMID:30135308` | `10.1172/jci.insight.122225` | `GSE114069` | Round 1 P3, S-c and sensitivity S12 (dinaciclib, TT) |

**Caveats on this table, yours to resolve before integration.**

- **`GSE137697` has no PubMed ID in its GEO record.** I linked it to Geng et al. 2019 by an exact title match on Europe PMC (the GEO series title and the article title are identical). That link is my inference, not GEO's; verify it or cite the series alone.
- **Author lists are abbreviated to first author et al.** I read only the first author, year, journal, PMID and DOI from Europe PMC, so full author lists need to be filled in to match the manuscript's existing style.
- The two series that were never scored (`GSE286108`, `GSE55603`) are deliberately **not** in this table; cite them only if you later analyse them.
- **Two prior-art references section 8 depends on, both bioRxiv preprints, metadata verified against Crossref on 25 December 2026, neither journal-published as of that date:** Dong Y et al., *How the ground truth is defined decides the verdict on a cell-perturbation foundation model*, bioRxiv 2026, `doi:10.64898/2026.12.04.771352` (cross-compound mismatched-control audit of CellGemma); and Li L, Duan S et al., *A mechanism-annotated benchmark reveals limited fidelity to drug-response signatures in single-cell perturbation models*, bioRxiv 2026, `doi:10.64898/2026.08.19.745729` (scDrugPerturb-Bench). Cite both as preprints, and re-check their publication status before submission.
- Already cited in the manuscript or the protocols and reused here: Smyth 2004 (`doi:10.2202/1544-6115.1027`, moderated *t*) and Wagle et al. 2018 (`doi:10.1038/s41698-018-0051-4`, the 10-gene MPAS list).

---

## 7. Proposed Paper #2 §9 (Figure index) row and §7 (Data Availability) sentence

The figure already exists and was generated from the committed result files only:

| Figure | File Path | Content |
|---|---|---|
| **Figure 10** | `results/EXPLORATORY_thyroid_round2/fig_thyroid_reality_checks.{png,pdf}` | **EXPLORATORY Study #6 (locked; `\$1.72` compute):** two locked external reality checks of CellGemma's predicted thyroid drug responses against measured GEO transcriptomes. (A, B) the `4 x 4` line-up matrices for 8505C and CAL-62, cell = percentile of a drug's prediction against a measured response, boxed = the real pairing, feeding the exact within-line pairing test (`T = 2.643`, exact `p = 5/48`, **NOT SUPPORTED**). (C) rank of every applied drug's own prediction among the `146` panel drugs across both rounds, against Round 1's top-14 success line. |

Data Availability sentence, to add to §7's first bullet:

> Study #6 additionally uses `10` public GEO series of drug-treated human thyroid cancer cell lines (`GSE171483`, `GSE217620`, `GSE114069`, `GSE178267`, `GSE327924`, `GSE319513`, `GSE137697`, `GSE120176`, `GSE299493`, `GSE266999`); supplementary files were downloaded by URL, pinned by SHA-256 and size at analysis time, and the pinning is recorded in `results/EXPLORATORY_thyroid_round2/run_record.json` and `results/EXPLORATORY_thyroid_reality_check/run_record.json`.

---

## 8. What this section may and may not claim

**May claim.** That two independently locked, one-shot tests on measured drug-treated thyroid transcriptomes returned the pre-specified NOT SUPPORTED (Round 2 exact `p = 0.104`, bar `0.05`); that the model reproducibly failed to name the MAPK output genes that the measured data show collapsing, in two rounds, two cell lines and two platforms; that MEK-class retrieval succeeded where compound-level retrieval did not; that three applied drugs were nonetheless retrieved in the top `14` of `146`; and that a generic all-drug template outranked the applied drug in `3` of `8` Round 2 responses.

**May not claim.** Anything about cell viability, patients or clinical use. That CellGemma lacks drug-specific skill in general, in other cell lines, at other doses, or outside thyroid. That the three retrievals are real effects (they are uncorrected, and erianin's has a generic control above it). That the dinaciclib `S12` retrieval is evidence. Any causal explanation of the misses: dose mismatch, exposure-time mismatch, output truncation and platform differences are all untested candidates.

**On novelty, re-checked 25 December 2026** (`notes/NOVELTY_CHECK.md`, addendum). Three things a reader will find, and that this section must concede before it claims anything:

1. **Thyroid is CellGemma's own showcase lineage.** Its paper reports virtual knockdown and 15,000-compound screens in GPNMB-low thyroid carcinoma models, then *prospective* wet-lab testing with anti-GPNMB CAR-T cells, in lines including B-CPAP — Round 1's line. That is a prospective antigen-induction experiment, not a test against measured drug-treated transcriptomes, but no sentence here may imply that nobody has applied CellGemma to thyroid.
2. **The line-up design is not ours.** Dong et al. (`doi:10.64898/2026.12.04.771352`, 5 December 2026) audited CellGemma with an explicit cross-compound mismatched control — every compound's prediction scored against every other compound's ground truth — in mouse reproductive toxicology, and found the matched compound scoring *worse* than the mismatched ones (mean AUC `0.411` vs `0.464`). The same question was put to CellGemma three weeks before Round 2 was scored, in a different domain and with a weaker design (`3` matched replicates vs `4` mismatched compounds, one context, AUC against a thresholded list, self-described as unregistered and exploratory).
3. **The generic-template failure mode already has a name.** Li, Duan et al. (`doi:10.64898/2026.08.19.745729`, 24 August 2026) built scDrugPerturb-Bench around "non-matching signature decoys" and "generic-response shortcuts" across `12` perturbation models, reporting a median true-signature-first rate of about `1.9` per cent and chance-level discrimination (`48.7` per cent) once response strength is matched. Finding 4 of §4.10 is an instance of a documented failure mode, not a new observation. CellGemma is not among their models, which predate its release.

**What is left, and is defensible:** the lineage and data type (human thyroid cancer lines, measured drug-treated bulk GEO transcriptomes), the hub-robust **exact** test with a decision rule fixed in advance rather than an AUC against a thresholded list, and the locked, hashed, one-shot execution. **Do not write "first" anywhere.** The sentence this section may carry is: *to our knowledge no published evaluation has tested CellGemma against measured drug-treated thyroid cancer cell-line transcriptomes; cross-compound mismatched-control testing of CellGemma has been reported in reproductive toxicology, and signature-specificity testing is established for other perturbation models.* Re-check immediately before any submission: four days of searching moved this materially, and the searches behind it are still narrow.

---

## 9. Before integrating this into Paper #2 (checklist for Raidh)

- [ ] **Decide the study label** ("Study #6 (locked)" as drafted, or another number/name) and apply it consistently.
- [ ] **Decide the framing** of the tension with Studies #3B-#3D (section 1); the draft states it openly in the Discussion.
- [ ] **Read section 3 against `results/*/ANALYSIS.md`.** The numbers were machine-copied and re-asserted, but the *selection* of which numbers to show is the assistant's editorial choice.
- [ ] **Resolve the `GSE137697` citation** (title-matched, not GEO-linked) and fill in full author lists for all 10 references.
- [x] **Novelty re-checked on 25 December 2026** and the dated addendum added to `notes/NOVELTY_CHECK.md`; section 8 was rewritten on what it found. Re-check once more immediately before any submission.
- [ ] **Confirm the "EXPLORATORY" and non-clinical banners** still apply to the new section, and that nothing here leaks into Paper #1.
- [ ] **Decide whether to run Stage 2** (dose-matched regeneration, about `\$5`, not approved) *before* integrating, since it would change the dose-mismatch limitation.
- [ ] **Decide on the unsent `GSE114069` email** (`notes/EXPLORATORY_thyroid_reality_check_email_draft_GSE114069_sample_key.md`); it affects only how `S12` is described.
- [ ] Nothing in this file has been published, posted, emailed or merged.

---

## 10. How this draft was produced (provenance)

- **Generator (committed, re-runnable):** `scripts/EXPLORATORY_paper2_draft_collect.py` then `scripts/EXPLORATORY_paper2_draft_build.py` read `pair_results.json`, `run_record.json`, `ggen_report.json`, `fetch_report.json`, `SENSITIVITY_S12.json` and the two percentile-matrix CSVs, assert the headline values (verdicts, `p`, `T`, the eight ranks, the gate counts, the top-14 count) and fail if any disagrees, then emit this file. No number was typed by hand except the compute cost (`\$1.72`, from `run_attempts/ATTEMPT_LOG.md`), the power-simulation values (read from `power_sim_output.txt`; its pairing-test rows simulate `2` lines of `4`, the design that ran), the dose and time strings of Table 10.1 (abbreviated from the `dose_time` column of the locked `pair_manifest.tsv`) and the reference metadata (from Europe PMC). The Table 10.1 footnote is asserted against that manifest at build time.
- **Figure:** `results/EXPLORATORY_thyroid_round2/fig_thyroid_reality_checks.{png,pdf}`, built by `scripts/EXPLORATORY_paper2_draft_figure.py` from the two committed percentile-matrix CSVs and `pair_results.json`, with the CSVs asserted equal to the JSON matrices.
- **One correction made while drafting.** `results/EXPLORATORY_thyroid_round2/ANALYSIS.md` stated the leave-one-out `p` range as `1/16` to `43/144` (`0.2986`, without B5); recomputing from `pair_results.json` gives a maximum of `5/16` (`0.3125`, without B4). The sentence was corrected; the table in the same file was already right, and no verdict, threshold or locked file changed. The phrase "pre-registered rule" was also changed to "locked rule" in both rounds' `ANALYSIS.md`, since these protocols were locked in git rather than registered externally.
- **No locked file was modified.** Checks re-run after writing: `FROZEN_SHA256SUMS.txt` `10/10 OK`; Round 1 lock `14` files, no mismatches; Round 2 lock `43` files, no mismatches; both `DEVIATIONS.md` unchanged.

