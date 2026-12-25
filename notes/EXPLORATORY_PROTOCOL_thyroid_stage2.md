# EXPLORATORY protocol: dose-matched Stage 2 thyroid reality check (DRAFT 1, NOT LOCKED, NOT RUN)

**Status:** DRAFT 1. Nothing is locked, nothing has been generated, nothing has been spent. Written Friday 25 December
2026, about 19:05 WITA, by a Claude Code session (AI assistant) for Raidh Shaaz Waleed, at his instruction "Write
protocol first". It needs his approval of the design, then a lock, then a quote, then his approval of an amount,
before any money is spent — the same order Round 2 followed.

**Label:** EXPLORATORY. Results from it go in Paper #2 only, never Paper #1.

**Predecessors:** Round 1 `notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md` (verdict NOT SUPPORTED); Round 2
`notes/EXPLORATORY_PROTOCOL_thyroid_round2.md` (LOCKED, lock commit `a6db76d`; verdict NOT SUPPORTED, exact
`p = 5/48 = 0.104`). This protocol replaces the two-sentence sketch in Round 2's section 13.

---

## 0. In plain words

Round 2 asked CellGemma what each drug would do **at 5 µM**, because that is the dose the existing 146-drug panel was
generated at. The real experiments used doses from **50 nM to 20 µM** — up to a hundredfold apart. Round 2 listed that
mismatch as limitation 3, and this study is the test of whether it explains the misses.

Stage 2 asks the model again, at each experiment's own dose, and runs the same test as Round 2 on the new answers.

**The one number to hold on to.** The same seven responses, scored at 5 µM, give an exact `p = 1/16 = 0.0625`. The bar
for SUGGESTIVE is `0.05` and for PASS is `0.01`. So dose-matching has to improve things only slightly to cross the
first bar, and slightly to move further away. That cuts both ways, and section 12 says why it is also a trap.

**What it can and cannot do.** It cannot change Round 2's verdict; Round 2's locked protocol says so and this one
repeats it. It is also a **weaker** test than Round 2, not a stronger one, because one of the eight pairs has to be
dropped. Its value is that it closes or opens one named limitation.

**My honest expectation, written here before any dose-matched prediction exists:** NOT SUPPORTED again, more likely
than not. Section 11 gives the four reasons and the one thing that would change my mind.

---

## 1. The question

> At each pair's measured dose, does CellGemma's prediction for the drug that was actually applied fit that drug's own
> measured thyroid response better than its predictions for other drugs fit it?

Identical to Round 2's question, with one word changed: *at each pair's measured dose* in place of *at 5 µM*.

## 2. What is new, and what is reused unchanged

**New (would be written and locked before any run):**
- This protocol.
- A dose-matched generation runner. Round 2's runner is a locked file and hardcodes `CONC_UM = 5.0`; Stage 2 needs a
  per-condition dose, so it gets its own runner. Adding files is allowed; editing locked ones is not.
- A Stage 2 analysis script (`verify-lock | ggen | fetch | score`), the same four stages as Round 2.
- The condition grid: 7 line-and-dose combinations plus the bridging set.
- `scripts/EXPLORATORY_thyroid_stage2_power_sim.py` and `results/.../stage2_power_sim.json` — **already written and
  run** (CPU only, no data, no model), because the power figures belong in this draft.

**Reused unchanged, and already hash-pinned by Round 2's lock:**
- The 146-drug panel and its structures; the generation core and run bundle; the frozen scoring script.
- The measured data files: the same **eight** files, pinned by size and sha256 in `measured_files.tsv`, already
  downloaded and verified once by Round 2's `fetch` (39 s, all 8 reported `ok`). Nine files were inspected at the
  structure-look stage; eight became reader inputs. They are not in the repository, so
  Stage 2 re-downloads and re-verifies them. That is free.
- `sample_column_map.tsv`, the gene-name table, and the measured-response construction.
- The existing 5 µM outputs, which supply the comparison and the bridging check.

## 3. Scope: seven combinations, and the pair that has to be dropped

Dose is carried by the prompt (`Concentration: {conc:g} uM`), so pairs that share a cell line **and** a dose share one
generation set. Doses are as recorded in `results/EXPLORATORY_thyroid_round2/pair_manifest.tsv`.

| # | Line | Dose | Serves | Candidates | Conditions | Generations |
|---|---|---|---|---|---|---|
| 1 | 8505C | 3 µM | B5 auranofin | 147 | 147 | 441 |
| 2 | 8505C | 10 µM | B6 U0126 | 147 | 147 | 441 |
| 3 | 8505C | 20 µM | A3 NU7441 | 146 (a panel drug) | 146 | 438 |
| 4 | CAL-62 | 0.05 µM (50 nM) | B4 erianin | 147 | 147 | 441 |
| 5 | CAL-62 | 0.1 µM (100 nM) | B3 THZ1, and B1's `S7` variant | 147 | 147 | 441 |
| 6 | CAL-62 | 0.4 µM (400 nM) | B1 THZ531 | 147 | 147 | 441 |
| 7 | CAL-62 | 10 µM | B7 U0126 | 147 | 147 | 441 |
| — | 8505C | **A1 dabrafenib: NOT RUNNABLE** | — | — | — | — |

**Totals: 1,028 conditions, 3,084 generations**, plus the bridging set in §4. Round 2's section 13 estimated
`8 x 147 x 3 = 3,528`; that figure was wrong on both counts, because A1 cannot be dose-matched and because NU7441 is
already in the panel.

**Why A1 is dropped.** The manifest records dabrafenib's dose and time as "NOT in GEO and not stated in" the source.
Without a dose there is nothing to match. This is forced, not chosen — but §12 explains why it still has to be
declared as a weakness rather than a technicality.

**What dose-matching still does not fix.** The measured exposures run 6 h to 48 h. The model's prompt carries a
concentration and no duration, so the time mismatch survives Stage 2 untouched.

## 4. Generation plan

- **3,084 dose-matched generations**: every candidate drug, at the combination's dose, in the combination's line,
  3 repeats, exactly as the 5 µM runs were produced.
- **9 bridging generations**: the same 3 conditions Round 2 used for its G-gen check, re-run at **5 µM** in this batch.
  They cost about 19 s of GPU time and are the only way to show that a Stage 2 batch reproduces the existing pipeline
  rather than drifting. Round 2's own bridging ranks were 1, 1 and 1 of 146.
- **Total: 3,093 generations, 1,031 conditions.** At the measured 6.17 s per condition that is **106 minutes**.
- **Checkpointed after every condition** to a persistent mount, so a host fault or a stop costs one condition rather
  than the run, and the run can resume.

## 5. Frozen model settings (unchanged from the existing outputs, and not open for revision)

`google/cellgemma-e4b` at revision `6212145e0131d3744171739ea5232afc6aaa7c76`, native bf16, temperature 0.7,
`top_k` 64, `top_p` 0.95, 1,024 new tokens, base seed 20261202, 3 repeats, `transformers==5.25.0`, the model card's
prompt template verbatim. **Only the concentration field changes.** Any other change would void comparability with
the 5 µM outputs and with Round 2.

## 6. Gates (a gate decides whether a response is usable; it is not an endpoint)

Unchanged from Round 2 except where noted.

- **G0** The scored gene universe `|U| >= 5,000`.
- **G1** Measured-response reliability, Spearman-Brown `>= 0.50`.
- **G2** MPAS MAPK genes fall for MEK inhibition. **Narrower than Round 2:** A1 was the BRAF arm, so with A1 dropped
  G2 now applies only to U0126 (combinations 2 and 7).
- **G3** Every manifest sample maps to exactly one column or file; otherwise the pair is "data not usable".
- **G-gen (new wording, same idea)** The batch is comparable with the existing outputs if **2 of the 3** bridging
  conditions rank in the top 14 of 146 against their existing versions, the mean number of called genes per
  generation and the share of generations reaching the token cap are each within 25% **relative** of the existing
  outputs of the same lines (`GGEN_TOL = 0.25`; the existing values are 453.3 called genes and a 0.903 cap share).
  A relative tolerance that wide cannot see a modest systematic shift, so the bridging ranks are the sharp part of
  this gate and the two tolerances are the loose part. If G-gen fails, the verdict is **NO VERDICT** and the
  run stops; nothing is scored.

## 7. Primary endpoint and the decision rule, fixed here

**Statistic.** For response `r` at dose `d_r`, and candidate drug `c`, `pct(c, r) = (1 + k) / (M + 1)`, where `k` is
the number of candidates whose prediction **at that same dose** fits `r` at least as well, and `M` is the number of
other candidates (145 or 146). Lower is a better fit. `T` is the sum of the applied drugs' own percentiles, within a
line.

**Test.** Exact enumeration of all `3! x 4! = 144` joint re-pairings of drugs to responses within lines.
`p = ` the share with `T <= T_obs`. No random numbers. The statistic is hub-robust: adding a constant to one drug's
scores, or to one response's scores, leaves `p` unchanged, so a drug whose prediction fits everything cannot
manufacture a result.

**Decision rule (fixed before any dose-matched prediction exists):**

| Exact `p` | Verdict |
|---|---|
| `<= 0.01` | **PASS** — at matched dose the predictions carry drug-specific information in these lines |
| `<= 0.05` | **SUGGESTIVE** |
| otherwise | **NOT SUPPORTED** |

**NO VERDICT** on exactly Round 2's conditions, so the two stay comparable: if G-gen fails, if **no** line has at
least 3 informative responses, or if the smallest reachable `p` exceeds `0.05`. With all 7 responses usable the
smallest reachable `p` is `1/144 = 0.0069`, so PASS is reachable — but only by a near-best diagonal.

**If a pair turns out unusable.** 8505C carries exactly 3 responses, so losing one drops it to 2 and takes it out of
the test, leaving CAL-62's 4 and `4! = 24` re-pairings. The smallest reachable `p` is then `1/24 = 0.0417`: still
inside the SUGGESTIVE bar, so the test would proceed under Round 2's rule, but **PASS would be unreachable**. That
outcome must be reported as a one-line test, not as a two-line one. Round 2's `fetch` already verified all eight
measured files and all 8 primary pairs parsed, so this is a contingency rather than an expectation.

**The reference this is read against, stated now.** The same seven responses at 5 µM give
`T_obs = 19687/10731 = 1.8346` (8505C `0.8890` over 3, CAL-62 `0.9456` over 4) and exact `p = 9/144 = 1/16 = 0.0625`,
i.e. **NOT SUPPORTED**. Mean re-paired `T` is `2.8905`; the best of the 144 re-pairings is `1.5082`. This is computed
from Round 2's own stored matrix by deleting A1's row and column, and it agrees with Round 2's `S8` leave-one-out
entry (`1/16` without A1), which is the cross-check that it was done right.

**One-shot.** `score` runs once and writes a marker. A rerun needs `--allow-rerun "reason"`, is logged in the
deviations file and must be reported with the result.

## 8. Secondary endpoints (descriptive; none can change the verdict)

1. **The paired change, per response.** `pct` at 5 µM against `pct` at the measured dose, for each of the 7
   responses, with the dose ratio alongside. This is the readable answer to "did dose-matching help?".
2. **The exact sign test, reported as a bound and not as a rule.** With 7 pairs the one-sided exact p is `0.0078` for
   7 of 7 improving, `0.0625` for 6 of 7 and `0.2266` for 5 of 7. At a 0.05 bar it needs unanimity, so §10 shows it
   catches even a very strong dose effect only about half the time. It is reported because it bounds the claim, not
   because it decides anything.
3. **Top-14 count** at matched dose, with its Poisson-binomial chance level, as in Round 2's `S1`. Not hub-robust;
   a lead, never a finding.
4. **The generic template.** Whether the all-drug mean template at the matched dose still outranks the applied drug,
   as it did for 3 of 8 responses at 5 µM. Li, Duan et al. call this a "generic-response shortcut".
5. **Leave-one-out**, dropping each response in turn, as Round 2's `S8` did.

## 9. What is not in scope

A1 dabrafenib (no dose); the secondary pairs A2 and B10 (never structurally inspected); any new GEO series; any
change to the frozen model settings; any email; any publication.

## 10. Power, simulated before the data (`scripts/EXPLORATORY_thyroid_stage2_power_sim.py`, 20,000 draws each)

| Simulated skill | Stage 2 (3+4) SUGGESTIVE | Round 2 (4+4) SUGGESTIVE |
|---|---|---|
| none (`g = 1`) | 0.049 | 0.045 |
| none, plus a hub drug (`hub_sd = 1`) | 0.058 | 0.066 |
| weak (`g = 1.5`) | 0.179 | — |
| moderate (`g = 2`) | **0.328** | **0.391** |
| strong (`g = 3`) | **0.562** | **0.636** |
| very strong (`g = 4`) | 0.706 | — |

The test is calibrated under no skill (0.049 against a nominal 0.05; PASS 0.007 against 0.01) and only mildly
inflated by a hub drug. **Dropping one response costs about 6 to 8 percentage points of power.** So Stage 2 would
catch moderate skill about a third of the time: a NOT SUPPORTED here means "no strong skill at matched dose", not
"no skill".

The secondary sign test is weaker still: against a dose effect strong enough to make 6.4 of 7 responses improve on
average, it reaches `p <= 0.05` only 51% of the time. That is why it is a bound and not a rule.

## 11. Expectations, written down before any dose-matched prediction exists

**NOT SUPPORTED is more likely than not.** Four reasons:

1. **This repository has already tested dose-matching once and it did not help.**
   `results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md` reports that dose-matching at 0.05 and 0.5 µM fixed the
   acute 5 µM shutdown artefact across 40 to 45 cancer lines and **still did not rescue the frozen `S1` signature**
   (dose-matched mean `rho = -0.004`, 95% CI `-0.056` to `+0.042`). Different signature and different lines, but it
   is the closest evidence we have and it points one way.
2. **The two clear misses would have to move a long way.** THZ1 sits at `0.680` and NU7441 at `0.685`. Dose-matching
   has to drag those towards 0, not nudge them.
3. **The suspected mechanism is dose-blind.** Dong et al. report that 68–87% of CellGemma's predicted
   down-regulated genes were already among the prompt's top-1,000 expressed genes. If the output largely restates its
   input, changing one concentration token changes little. Untested on our numbers, and it is their finding, not ours.
4. **Two of the seven barely move.** U0126's measured 10 µM is only twice the 5 µM asked, so combinations 2 and 7
   should hardly shift. Three of the remaining five carry the real gaps: THZ531 12.5-fold, THZ1 50-fold, erianin
   100-fold.

**What would change my mind:** a sharp improvement in CAL-62's nanomolar responses — above all THZ1 at 100 nM, the
clear miss with the 50-fold gap — while the near-matched U0126 pair stays put. That pattern would be hard to explain
as noise. The reverse, U0126 moving while the nanomolar responses do not, would be evidence of noise, not dose.

## 12. Limitations, including the one a reader will aim at first

1. **Dropping A1 moves the baseline in our favour, and that must be said out loud.** A1 was the worst response at
   5 µM (`0.808`). Removing it takes the same test from `p = 0.104` to `p = 0.0625` **before any dose-matching at
   all**. A reader is entitled to ask whether Stage 2 is Round 2 with the worst case deleted. The answer: the
   deletion is forced by a missing dose, it was declared here before any new prediction existed, Round 2's own `S8`
   already published `1/16` as its leave-one-out minimum, and §7 states the reference so the dose effect is read as
   the movement from `0.0625`, never from `0.104`. Any write-up must quote `0.0625`, not `0.104`, as the comparison.
2. **Lower power than Round 2** (§10), so a null is a bound, not a refutation.
3. **Time is still unmatched.** Concentration only; 6 h to 48 h exposures remain unaddressed.
4. **Still 7 responses in 2 lines**, all public data, all bulk, two to four replicates per arm.
5. **A different GPU from the frozen runs.** G-gen checks drift; it cannot prove the runs are identical.
6. **Truncated output.** About 92% of generations stop at the 1,024-token cap, so only the first part of each gene
   list exists. Unchanged from Round 2.
7. **U0126 is counted twice** (combinations 2 and 7), in different lines. Round 2 did the same; the re-pairing is
   within a line, so the two do not inform each other, but they are not fully independent either.
8. **It cannot change Round 2's verdict**, and it is reported separately.

## 13. Cost and how it would be run

Priced in `notes/EXPLORATORY_thyroid_stage2_QUOTE_2026-12-25.md` from live reads and the billing actually charged.
Balance `$6.0096`.

- **Pilot (recommended first): combination 5, CAL-62 at 100 nM**, 147 conditions plus 3 bridging = 150 conditions,
  about 15.4 min of generation, about 29 min of pod time. **About $0.67, ceiling $1.10.** THZ1 is the clear miss with
  the largest gap among the misses, so it can kill or support the dose explanation on its own.
- **Full run: 1,031 conditions**, about 106 min of generation, about 2.0 h of pod time. **About $2.80, ceiling
  $3.70** on the community cloud. Secure would be `$4.38`, leaving `$0.53` of the balance; not recommended.
- **Safeguards, from the three failures of 23 December:** outputs on a persistent mount; a checkpoint after every
  condition; a 5-second CUDA probe first, deleting the pod at once on failure; the automatic stop as the hard cost
  cap; the pod deleted as soon as outputs are pulled and hash-checked.

**Order, each step needing its own yes from Raidh:** (1) approve this design; (2) lock it; (3) a quote against the
locked design and approval of an amount; (4) the pilot; (5) a decision on the full run; (6) `fetch`; (7) the one-shot
`score`; (8) the write-up.

## 14. Decisions for Raidh (draft 1)

- **S1 — Scope.** Seven combinations, A1 dropped. *(Alternative: find dabrafenib's dose by writing to the authors,
  which would delay this by weeks and needs its own approval.)*
- **S2 — Primary endpoint and rule.** The same exact pairing test and the same three thresholds as Round 2, so the
  two are directly comparable, accepting the lower power.
- **S3 — The reference.** `p = 0.0625` on the same seven responses at 5 µM, stated in §7, is the comparison; the
  write-up may not quote `0.104` as the thing dose-matching improved on.
- **S4 — Secondary endpoints descriptive only**, with the sign test as a bound (§8).
- **S5 — Pilot first**, combination 5, before committing to the full run.
- **S6 — Gates** as in §6, with G2 narrowed to U0126.
- **S7 — Bridging set** of 3 conditions at 5 µM inside the batch, G-gen as in §6.

## 15. Sources

- Doses: `results/EXPLORATORY_thyroid_round2/pair_manifest.tsv` and its `.sources.json`, as fetched and verified by
  Round 2's `fetch` stage.
- Throughput and billing: `results/EXPLORATORY_thyroid_round2/run_attempts/ATTEMPT_LOG.md`; Runpod `list-pod-billing`
  and `get-capacity`, read 25 December 2026.
- The 5 µM reference: `results/EXPLORATORY_thyroid_round2/pair_results.json`, `primary.per_line.pct_matrix`.
- Prior dose-matching evidence: `results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md`.
- Input echo: Dong Y et al., bioRxiv 2026, `doi:10.64898/2026.12.04.771352`. Generic-response shortcuts: Li L,
  Duan S et al., bioRxiv 2026, `doi:10.64898/2026.08.19.745729`. Both verified against Crossref on 25 December 2026;
  both preprints, see `notes/NOVELTY_CHECK.md`.

## 16. What a lock would cover

This protocol; the Stage 2 runner, analysis script and tests; the condition grid and dose table; the power simulation
and its output; and, by reference, everything Round 2's lock already pins (the panel, the structures, the generation
core, the run bundle, the frozen scoring script, the measured-file hashes, the sample map, the gene-name table and
the existing 5 µM outputs). `ggen`, `fetch` and `score` would refuse to run on any mismatch, with an override that is
logged and must be reported.
