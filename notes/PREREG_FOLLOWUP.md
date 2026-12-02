# PRE-REGISTRATION II (follow-up tests): which part of the score failed, and is CellGemma right about genes at all?

**Written:** 3 December 2026 (Asia/Makassar, UTC+8), by an AI assistant (Claude Code) for Raidh Shaaz Waleed.
**Status:** written, **not yet approved and not yet run.** No analysis in this document has been computed.
**Relation to the first pre-registration:** `notes/PREREGISTRATION.md` is frozen and is not touched by this file. Nothing
here changes, reinterprets or replaces its primary test, which failed (`results/step4_full142/ANALYSIS.md`). This is a
*second*, separate pre-registration for two follow-up questions, written before the quantities it tests have been
computed.

## 0. Honesty statement: what blinding this does and does not have

The first pre-registration was written before any model output existed and before any drug-response value for the 13
lines had been opened. **That is not true here, and the difference matters.**

- The outcome data (GDSC2 AUC for these 13 lines) is now fully known to us, at panel level and per line.
- The predictor values for Test A already exist: the components `CD` and `P` are columns in the committed, frozen-scorer
  output `results/full142_combined/scores_per_condition.csv` (`sha256 55d2d437…e0ba`; 1,911 condition rows).
- What has **not** been computed, anywhere in this project, is any correlation of `CD` or `P` with AUC. We checked
  `results/step4_full142/step4_summary.json` and `step4_results_tests.csv` before writing this: they contain no such
  quantity. The first pre-registration listed CD and P as "reported descriptively (components, not extra tests)", and
  they were never tested.

So Test A is **specification-locked before computation, but not blind to the outcome**. Per the project rule in
`CONTEXT.md`, it is therefore labelled **EXPLORATORY** in every output file, heading and sentence, and it cannot be
reported as a confirmatory test however it turns out. Its value is that the analysis is fixed in writing, with its
success rule and its multiplicity correction, before anyone sees the number — which is weaker than the first
pre-registration and stronger than deciding afterwards.

Test B has a different status: it compares predictions with *measured gene expression*, data this project has never
loaded in any form. If the feasibility gate in B0 passes before any comparison is computed, Test B is blind to its own
outcome and can be reported as confirmatory for its own hypothesis (never as a rescue of the first one).

## 1. Why these two tests

The failed primary test joined two assumptions in one number: that CellGemma predicts the right gene changes, and that
our chosen summary S1 of those changes tracks viability. A null is consistent with either failing, or both. The two
tests below separate them, and are the cheapest pair that does so.

- **Test A** asks whether the failure is in the *composition* of S1. S1 = CD + P, a death/stress term plus a
  proliferation-suppression term. The exploratory mechanism grouping in the main analysis is consistent with S1 being
  dominated by its proliferation component, which a cytostatic drug drives hard without killing anything. If the death
  term alone tracks AUC and the proliferation term works against it, the score, not the model, is the weak link. Test A
  needs no new model output and costs nothing.
- **Test B** asks whether the model's predicted gene changes are right at all, independent of viability. This is the
  question that decides how the main null should be read, and it cannot be answered with any data in this repository
  today.

## 2. TEST A (EXPLORATORY): do the two components of S1 behave differently?

### 2.1 Scores (defined here, no new scoring code)
From the existing per-condition table, using the columns the frozen scorer already wrote:

    S_death  = CD = frac(U, DEATH_STRESS) - frac(D, DEATH_STRESS)
    S_prolif = P  = frac(D, PROLIF_HALLMARK) - frac(U, PROLIF_HALLMARK)

with U, D, K = 100 and the gene sets exactly as in `notes/PREREGISTRATION.md` §3, unchanged. No new gene set, no new K,
no re-scoring, no new generation. By construction S_death + S_prolif = S1.

### 2.2 Tests
Both components are tested, as a family of two, so that neither can be chosen after the fact:

- **A1:** per-line Spearman ρ_l(S_death, AUC) over the 142 GDSC2 panel drugs; statistic T_death = mean over 13 lines.
- **A2:** the same with S_prolif; statistic T_prolif.

Null distribution for each: the same drug-label permutation scheme as the first pre-registration — one permutation of
drug labels applied to all 13 lines at once, 10,000 draws, drug as the unit of randomisation — with **seed 20261204**
(the main analysis used 20261203; a different seed is used so the two nulls are not the same draws). One-sided in the
hypothesised direction, p = P(T_perm ≤ T_obs). The two p-values are **Holm-adjusted** across A1 and A2.

**Pre-specified success rule for a component.** Declared "supported" only if all three hold: T < 0; Holm-adjusted
p < 0.05; and ρ_l < 0 in at least 9 of 13 lines. This is the same three-part rule as the first pre-registration,
deliberately, so the follow-up is not easier to pass than the test it follows.

**Pre-specified direction.** S_death is expected negative (more predicted death/stress ⇒ lower AUC). S_prolif is also
expected negative under the original hypothesis. We are explicitly *not* predicting that S_prolif comes out positive;
if it does, that is a finding about our score, and it will be reported as one, not as a confirmed prediction.

### 2.3 Descriptive quantities reported regardless of outcome
Spearman ρ(S_death, S_prolif) per line, to show how far the two components are redundant; partial Spearman of each
component with AUC controlling for the B1 potency baseline (B1 as defined in the first pre-registration, recomputed by
the same code); the same per-line table and bootstrap intervals as the main analysis; and the decomposition identity
check that the two per-line correlations are consistent with the already-published ρ(S1, AUC) = −0.013.

### 2.4 Interpretation, fixed in advance
| Outcome | What we may say |
|---|---|
| Neither component supported | The failure is not about which half of S1 we used. Strengthens the main null. |
| S_death supported, S_prolif not | **Hypothesis generated, not a result:** a death-only score may carry signal; must then be re-tested in a new, blind pre-registration on data we have not used (other lineages, or new lines), because this test is not blind. |
| S_prolif supported, S_death not | The score tracks growth arrest rather than killing; argues the outcome measure (72 h AUC) is the mismatch. |
| Both supported | Would contradict the published S1 result and require us to look for an error in this analysis before saying anything. |

### 2.5 Cost and output
No GPU, no money, minutes of CPU. Output: `results/EXPLORATORY_component_test/` with a results CSV, a summary JSON and
an `ANALYSIS.md`, and a new script `scripts/EXPLORATORY_component_test.py`. The input table's hash is recorded above and
will be re-verified by the script before it computes anything.

## 3. TEST B: is CellGemma right about the genes, independent of viability?

This is the test that tells us how to read the main null, and it is the expensive one. It is written here in full so
that the analysis is fixed before any measured expression data is downloaded.

### 3.1 B0 — feasibility gate (must be reported before any comparison is computed)
No measured perturbation-expression data exists anywhere in this repository. Before Test B runs, we must establish, and
write down in a dated note:

1. **A measured source**, with: drug identity resolvable to our panel (InChIKey connectivity block or PubChem CID, as in
   `data/panel/DRUG_PANEL_README.md`), a named cell line, and post-treatment differential expression against a matched
   control. Candidates, in the order we will try them: LINCS L1000 level-5 signatures (GSE92742, GSE70138 — the
   repository already holds only their compound lists, `data/seen_sets/l1000_p*_pert_info.txt.gz`, not their
   signatures), and Tahoe-100M single-cell pseudobulk (HF `tahoebio/Tahoe-100M`).
2. **How many panel drugs overlap it**, and in which cell lines. The analysis set is the overlap; it is **not** chosen by
   looking at agreement.
3. **Whether it is obtainable here.** Both candidates are large (L1000 level-5 matrices and Tahoe-100M are tens of GB)
   and this container has a fixed, modest disk allowance and a restricted network. If neither can be obtained, Test B
   does not run, and that is reported as "not done", not worked around with a substitute that answers a different
   question.
4. **The CellGemma assets must be re-fetched**: `data/cellgemma_assets/` is not in git and is absent from this
   container, so the prompt machinery cannot be run until it is restored and its frozen hashes
   (`a1aede84…8407`, `3b8508d7…d935`) re-verified.

The gate is about data availability only. It is passed or failed before any predicted-versus-measured number is
computed, and the result of the gate is written down either way.

### 3.2 B1 — ceiling check, on a source CellGemma was trained on
For drugs and cell lines present in a training source (Tahoe), generate predictions with the same frozen prompt
construction, decoding settings and replicate count as the main study, but with that line's own control profile and
that source's mean shift, and compare with the measured profile.

Pre-specified metrics, computed per (drug, line):
- **M1 directional agreement:** of the predicted top-100 up genes, the fraction whose measured log fold change is
  positive; and the same for the predicted top-100 down genes with negative measured change. Chance is 0.5 if the
  measured changes are symmetric; the realised base rate in the measured profile is reported alongside and is the
  comparison used, not 0.5.
- **M2 rank agreement:** Spearman correlation between the model's output order (which is magnitude-ordered) and the
  measured |log fold change| rank, over the predicted genes only.
- **M3 overlap:** Jaccard of the predicted top-100 up set with the measured top-100 up set, and likewise down.

Two baselines, both mandatory, because beating a weak one proves nothing:
- **Baseline N (gene shuffling):** gene labels permuted within the measured profile, 1,000 draws. Beating this shows
  only that the output is not random.
- **Baseline G (drug-independent prediction):** the mean-shift profile supplied in the prompt, i.e. what the model is
  told before it is told anything drug-specific, scored by the same three metrics. **This is the comparison that
  matters.** A model that beats N but not G has not demonstrated drug-specific gene accuracy, and we will say exactly
  that.

**Test:** for each metric, the paired difference (model − Baseline G) across drugs, tested by a one-sided permutation
test over drugs (10,000 draws, sign-flip within drug, seed 20261205). Three metrics ⇒ three p-values, Holm-adjusted.
Declared "supported" if the Holm-adjusted p < 0.05 and the median paired difference is positive.

B1 is a **ceiling**, not evidence of generalisation: the drug and line are in training data. Its purpose is to show
whether our comparison pipeline can detect gene-level accuracy at all when it is most likely to be there. A failure in
B1 means the pipeline or the prompting is wrong and B2 must not be interpreted.

### 3.3 B2 — generalisation, on held-out drugs and lines
The same metrics, the same two baselines and the same test, restricted to (drug, line) pairs that are **not** in any
checked training source: drugs with `seen_tier == unseen_in_checked_sources` (45 in the panel, of which the GDSC2
subset applies) and/or cell lines absent from the training sources. The seen/unseen flag is an imperfect covariate — the
EmeraldBay training source has no public compound list, stated in `DRUG_PANEL_README.md` — and that limit is restated
wherever B2 is reported.

Declared "supported" on the same rule as B1. Pre-specified strata, reported descriptively and not tested: unseen drug in
a seen line; seen drug in an unseen line; both unseen.

### 3.4 Interpretation, fixed in advance
| B1 | B2 | What we may say |
|---|---|---|
| fails | — | Our comparison pipeline cannot detect gene accuracy where it should be. Nothing is concluded about the model; we debug and report the pipeline. |
| passes | fails | The model's gene-level predictions do not generalise beyond its training sources in this setting. The main null is then consistent with the predictions themselves being uninformative for new lines. |
| passes | passes | The model's gene predictions do carry drug-specific signal on held-out data, and the main null is about the step from genes to viability (our S1, the 24 h vs 72 h gap, or the AUC outcome) rather than about the gene predictions. **This is the outcome that would most change what the paper says**, and it still would not make CellGemma a predictor of drug sensitivity. |

None of these outcomes licenses any claim about treating any disease in any person. Test B is a check on a model's gene
predictions in laboratory cell lines.

### 3.5 Cost, and the approval it needs
Measured throughput from this project: the 1,248-condition extension run cost **$4.37** on two A100-80GB GPUs, i.e.
about **$0.0035 per condition** at R = 3 (`results/rest_gdsc2_runpod/run_state.json`). B1 and B2 together need new
generations for the drug × line pairs the B0 gate identifies, at a count that the gate will state before anything is
spent. Nothing is rented and no money is spent until Raidh approves a specific figure for a specific condition count,
per `CONTEXT.md`. The download and disk cost of the measured data is part of the B0 gate and may be the binding
constraint rather than GPU cost.

## 4. Order of operations
1. Raidh approves or rejects this document. If he rejects Test A, it is not run; if he rejects Test B, B0 is not even
   attempted.
2. Test A runs (no cost), writes `results/EXPLORATORY_component_test/`, and its result is appended to this file in a
   dated section — never by editing the text above.
3. B0 feasibility gate runs and is written down, pass or fail, with the drug and line counts it found.
4. Only then, and only with an approved budget, do B1 and B2 generations run; then the comparison, then the write-up.

## 5. Commitments
- A null, or an opposite-sign result, in any test here will be reported as such.
- No score, K, gene set, outcome measure, line set, drug set, baseline or success rule above will be changed after a test
  begins. Any deviation is appended to this file with its date and reason, as was done for the first pre-registration in
  `notes/STEP4_DEVIATIONS.md`.
- Test A is exploratory for the reason given in §0 and will be labelled so in every file and sentence.
- Nothing from these tests is published, posted or submitted anywhere without Raidh's explicit approval.

---
## Result appended 3 Dec 2026 (WITA): Test A (EXPLORATORY) — approved by Raidh and run; text above unchanged
- A1 S_death (CD): T = −0.046, one-sided p = 0.176, Holm p = 0.353, 10/13 lines ρ < 0 → **not supported** (p).
- A2 S_prolif (P): T = +0.026, p = 0.717, Holm p = 0.717, 6/13 lines → **not supported**.
- §2.4 row 1 applies: neither component supported; strengthens the main null. Mean partial ρ(CD, AUC | B1) = +0.005,
  so the faint lean of the death term is accounted for by drug potency.
- Checks: CD + P = S1 (max error 1.9e-16); published T(S1) = −0.0134 reproduced. No deviation from §2.
- Details: `results/EXPLORATORY_component_test/ANALYSIS.md`. Test B: not started (B0 gate not attempted).

## Result appended 3 Dec 2026 (WITA): Test B, gate B0 — run; text above unchanged
- B1 data gate **passes**: 24 GDSC2 panel drugs in Tahoe-100M with a 5 µM condition (exact PubChem CID), measured
  pseudobulk DE fetchable selectively by row group. Training data, so a ceiling check only.
- B2 **fails as written**: both measured sources are CellGemma training sources, the held-out split lists are not
  public in our material, the panel's unseen drugs have no measured profile by construction, and neither source has a
  thyroid line. Reported as not done, per §3.1(3).
- Frozen assets re-fetched and verified. No comparison computed, nothing spent. Details:
  `results/testB_B0/B0_FEASIBILITY.md`, which also records a possible new design (DepMap-bulk vs Tahoe-control inputs),
  not started and needing its own pre-registration.
