# PRE-REGISTRATION IV — Addendum A: unsubsampled aggregation ladder (CellGemma, A549)

**Status:** FROZEN before any new generation (7 Dec 2026). EXPLORATORY line of work; not part of Paper 1.
Written by an AI assistant (Claude Code) for Raidh after Raidh approved follow-ups "all" (A-D).
Does not alter `notes/PREREG_INPUT_SHIFT_LAW.md` (v2), which stays frozen.

## Why
Post-review of PREREG IV v2 (see `results/EXPLORATORY_input_shift_law/ANALYSIS.md`, corrections 1 and 4):
after resampling every pooled point to 1,543 counts, the k3/k10/k30/k100 inputs were no more different from
each other than two resamples of one point, so the ladder varied aggregation only weakly; and M2 fell
slightly from k1 to the resampled pools but not to the unsubsampled log-mean pool (Arm M). This addendum
varies aggregation properly, with no resampling, and adds the equivalence margin v2 lacked.

## Inputs (frozen)
Same 100 A549 control cells, same 24 drugs, same model revision and decoding settings, same slot-seed
derivation as v2. New points pool raw counts (`expm1(expression)`, elementwise sum) and apply **no
subsampling**; the source cell sentence is the top-1000 of the pooled profile via the same `topk`.
- `u3`, `u10`, `u30`: 5 reps each, using the **same cell subsets** as v2's k3/k10/k30
  (`subset_seed = crc32("20261206|ladder|{k}|{rep}") & 0x7FFFFFFF`), so each is paired with its resampled twin.
- `u100`: the all-100 pool, one profile, 5 generation reps.
20 profiles x 24 drugs = 480 generations. k1 (Arm T), M and D are reused from PREREG III; k3..k100 from v2.

## Metrics
M1, M2, M3 exactly as PREREG III, scored per generation then averaged per (point, drug), as PREREG III's
script does. Intervals: 95% percentile bootstrap over the 24 drugs, 20,000 resamples, seed 20261212.

## Hypotheses and decision rules (fixed now)
- **A1 (M1 degradation):** supported if Spearman(M1, log k) < 0 over k1,u3,u10,u30,u100 AND
  M1(k1) - M1(u100) > 0.02.
- **A1-eq (M1 equivalence):** declared if the 95% interval of M1(k1) - M1(u100) lies wholly inside
  [-0.02, +0.02]. If neither A1 nor A1-eq holds the result is "inconclusive".
- **A2 (M2, aggregation vs resampling):** compute d_u = M2(k1) - mean M2(u3,u10,u30,u100) and
  d_k = M2(k1) - mean M2(k3,k10,k30,k100) (v2 data), and the paired difference d_k - d_u.
  "Aggregation lowers M2" if the interval of d_u excludes 0 (positive). "Resampling, not aggregation"
  if the interval of d_u includes 0 AND the interval of d_k - d_u excludes 0 (positive). Otherwise
  "unresolved". M3 is reported descriptively.
- No correction phase follows from this addendum.

## Budget
GPU on Runpod only, one pod shared with any second-cell-line run, hard cap **$2.00** for the pod in total
(Raidh approved A at about $1 and D at about $1-2; prepaid balance $2.33 is the ceiling). 480 generations
at the measured 1.77 s each is about 14 minutes, about $0.5 plus setup.

## Caveat found while building inputs (recorded before any generation; no model output seen)
The 100 shipped A549 "control cells" are not raw single-cell count vectors: cell 0 has 7,723 non-zero
genes with non-integer values summing to 1,543 (a raw cell of that depth would have roughly a thousand
integer-count genes). They are therefore already dense, processed profiles (derivation undocumented; being
investigated in the second-cell-line data preparation). Consequences, fixed now: (i) "k1" means "one shipped
control profile", not necessarily one raw cell; (ii) v2's multinomial resampling turned dense profiles into
sparse ones, which is a second difference between k1 and the resampled pools besides pooling; (iii) the
unsubsampled points here (u3 10.3k, u10 12.4k, u30 14.1k, u100 15.6k expressed genes) stay dense like k1,
so this addendum is the cleaner test of pooling. Hypotheses and rules above are unchanged.
