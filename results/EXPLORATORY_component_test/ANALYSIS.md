# EXPLORATORY Test A: the two components of S1, tested separately
Written 3 Dec 2026 (WITA, UTC+8). Specified in `notes/PREREG_FOLLOWUP.md` §2 before this was computed; approved by Raidh
and run the same day. Numbers from `EXPLORATORY_component_summary.json` and `EXPLORATORY_component_per_line.csv` in this
folder; script `scripts/EXPLORATORY_component_test.py`.

**EXPLORATORY.** The GDSC2 outcome for these lines was already known when this test was written (PREREG_FOLLOWUP §0).
This cannot be reported as a confirmatory test whatever it shows.

## Checks before reading anything
- Input hashes verified by the script before computing (scores `55d2d437…e0ba`, GDSC2 `73d96883…b4`, panel `3cc42e84…0e02`).
- CD + P = S1 for every scored condition (max error 1.9e-16).
- The published primary result is reproduced by the same code: T(S1) = −0.0134.

## Result: neither component meets the rule
| | T (mean per-line ρ) | one-sided p | Holm p | lines ρ < 0 | Rule met? |
|---|---|---|---|---|---|
| **A1** S_death = CD | **−0.046** | 0.176 | **0.353** | **10/13** | **no** (p) |
| **A2** S_prolif = P | **+0.026** | 0.717 | 0.717 | 6/13 | **no** (sign, p, lines) |
| (reference) S1 = CD + P, main analysis | −0.013 | 0.399 | — | 8/13 | no |

1,798 line × drug pairs, same as the main analysis. 10,000 drug-label permutations, seed 20261204.

Per the interpretation table fixed in advance (PREREG_FOLLOWUP §2.4), this is row 1: **neither component supported.
The failure is not about which half of S1 we used, and this strengthens the main null.**

## What the numbers do and do not say
- The two components lean in opposite directions: the death/stress term slightly toward the hypothesis (T −0.046,
  10/13 lines negative), the proliferation term slightly against it (+0.026). Their sum is the −0.013 we already
  reported. This is the direction the main analysis's mechanism grouping suggested, but **neither is distinguishable
  from zero** — the permutation null of T has SD ≈ 0.047, so −0.046 is about one null SD from zero.
- **The small lean of the death term is accounted for by drug potency.** Controlling for the B1 baseline (each drug's
  non-thyroid mean AUC), the mean partial correlation of CD with AUC is **+0.005**, essentially zero. For P it is
  **+0.024**. So even the hint in A1 does not survive the baseline that already predicts thyroid response at ρ ≈ 0.79.
  Of everything in this file, this is the point that most limits any "death-only score" idea.
- The components are only partly redundant: mean per-line Spearman ρ(CD, P) = +0.27, ranging from −0.16 (TT) to +0.64
  (8305C). The proliferation term varies more across drugs (mean within-line SD 0.100 vs 0.047 for CD), consistent with
  S1's spread being driven mostly by P, as the main analysis suspected. This is descriptive.
- Per line (descriptive, 95% bootstrap CI): one CD interval excludes zero (IHH-4 −0.22, CI −0.38 to −0.05); two P
  intervals exclude zero, both on the wrong side (8305C +0.21, ML-1 +0.21). With 26 intervals and no correction, a
  few excluding zero is expected.

## Consequence for next steps
A death-only score is **not** a promising rescue of S1 on this evidence: it fails the rule, and the faint lean it shows
disappears once potency is controlled for. Per PREREG_FOLLOWUP §2.4 there is no hypothesis here worth a new blind
pre-registration. The open question is now Test B — whether the predicted genes are right at all — which is gated on
data availability and a budget Raidh has not yet set.

## Reproduce
```bash
python scripts/EXPLORATORY_component_test.py
```
Needs `results/full142_combined/scores_per_condition.csv` (committed) and `data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv`
(not in git; see `results/step4_full142/ANALYSIS.md`). Run time: a few minutes on CPU.
