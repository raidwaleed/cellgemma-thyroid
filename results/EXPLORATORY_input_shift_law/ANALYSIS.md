# EXPLORATORY — Input-aggregation / depth degradation law for CellGemma (A549), PREREG IV v2

**Status:** EXPLORATORY, confirmatory. Pre-registered in `notes/PREREG_INPUT_SHIFT_LAW.md` (frozen,
SHA-256 recorded) **before** this GPU run. Grid, metrics (M1/M2/M3), hypotheses H1/H2 and Gate 1 were
all fixed in advance; no truth was peeked. Not part of Paper 1's pre-registered analysis. One cell
line (A549, DepMap ACH-000681) with complete measured truth.

## What was run
840 new CellGemma generations (google/cellgemma-e4b @ rev `6212145e…`, native bf16, T=0.7, top_k=64,
top_p=0.95) on an A100-80GB: 7 input points × 5 reps × 24 Tahoe-matched GDSC2 drugs. Points: an
**aggregation ladder** k3/k10/k30/k100 (each pooled from distinct A549 control cells and multinomially
subsampled to a **common depth 1,543**) and a **depth sweep** d500/d1543/d5000/d20000 (all-100 pool
subsampled down). k1 (single cell = PREREG III Arm T) and D (DepMap bulk = PREREG III Arm D) are
**reused** from the prior 720-generation run; the log-mean k100 (Arm M) is carried as a cross-check.
Scoring reuses the frozen PREREG III scorer verbatim (SHA-checked `score_cellgemma_outputs.py`);
the law analysis reproduces PREREG III exactly for every reused arm (k1 M1=0.9324, D M1=0.9161).

Raw outputs `results/EXPLORATORY_input_shift_law/raw/cellgemma_raw_outputs.csv`
(sha256 `a8e0626b…`, 840/840 rows, 0 missing, finite on every batch). Analysis:
`scripts/EXPLORATORY_input_shift_law_analyse.py` → `analysis/EXPLORATORY_law_summary.json`.

## Scale of the metric (so the result is readable)
M1 = directional agreement vs measured Tahoe-100M 5 µM DE. Random base rate **0.50**; drug-agnostic
Baseline-G floor **0.69**; CellGemma sits at **~0.93**. So M1 is **well off its ceiling and its floor** —
the flatness reported below is a genuine invariance, not a saturation artifact.

## Result 1 — H1 (aggregation degradation law): **NOT SUPPORTED**
M1 across the ladder at common depth 1,543:

| point | k | M1 | M2 | M3 |
|------|----|------|-------|------|
| k1   | 1   | 0.9324 | −0.016 | 0.055 |
| k3   | 3   | 0.9336 | −0.074 | 0.059 |
| k10  | 10  | 0.9309 | −0.061 | 0.055 |
| k30  | 30  | 0.9302 | −0.071 | 0.054 |
| k100 | 100 | 0.9339 | −0.064 | 0.056 |

- Spearman(M1, log k) = **+0.10** (rule required < 0) and M1(k100) is **+0.0015 higher** than M1(k1),
  not lower by 0.02. **Both halves of the H1 rule fail.** Paired k1→k100 degradation = −0.0015
  (sign-flip perm p = 0.59, 9 drugs up / 9 down). 
- M2 (rank agreement) and M3 (DE-overlap) are near-floor **and** flat across the ladder.

**CellGemma's agreement with measured truth is essentially invariant to input aggregation from 1 to
100 cells at matched sequencing depth.** There is no aggregation degradation law on this line.

## Result 2 — H2 (depth) and the single-cell → bulk decomposition
Depth sweep on the all-100 pool: d500 **0.9128**, d1543 **0.9339**, d5000 **0.9339**, d20000 **0.9336**.
Only the lowest depth (500) dips (−0.021 vs 1,543); accuracy **saturates by ~1,543** and is flat above.

Decomposition of the single-cell → DepMap-bulk M1 gap (frozen form):

```
gap(k1 → D)      = +0.0163      (M1 0.9324 → 0.9161; perm p = 0.029, 16/24 drugs positive)
  aggregation    = −0.0015      (k1 → k100 @ depth 1,543)   ← essentially none
  platform       = +0.0178      (k100 @ 1,543 → DepMap bulk) ← the entire gap
  residual       =  0.0000
```

The small, statistically detectable single-cell→bulk penalty is **a platform/representation effect**
(DepMap TPM bulk rank-profile vs Tahoe pseudobulk), **not** input aggregation and **not** depth (both
are null once depth ≥ ~1,543).

## Result 3 — Gate 1: **FAILS → stop at Phase 1, no correction run**
Gate 1 required H1 supported **and** M1(k1) − M1(D) > 0.05. H1 is unsupported and the gap is only
**0.0163**. Per the pre-registered decision rule we **do not proceed to the Phase-2 input-side
correction C**. Moreover, because the residual gap that exists is a platform effect rather than an
aggregation/depth one, C (which re-depths and rank-renormalises an aggregated input toward the
single-cell manifold) is **not the right lever** for it — reported here as the frozen "penalty is not
input-reparameterisable (in the way C targets)" outcome, not a null we hunted for post hoc.

## Honest interpretation
This is a **clean pre-registered negative** for the headline hypothesis, and that is the finding:
on A549 with full measured truth, CellGemma is robust to input aggregation (1→100 cells) and to
sequencing depth above ~1,543, so the modest bulk-vs-single-cell accuracy drop seen earlier is best
read as a **platform/representation** difference, not an aggregation or depth penalty. This directly
tempers the premise of a multi-line "degradation law + fix": before spending on more lines, the law
itself does not hold on the one line we can fully check.

## Hard limits
- One cell line; one model; cancer lines, not thyroid; **mRNA pseudobulk, not viability or protein**;
  no wet-lab. M2/M3 are near-floor for all points (CellGemma barely beats the global prior on
  rank/overlap, as in PREREG III), so the invariance claim is strongest for M1 (directional sign).
- The DepMap-bulk anchor D has no native count depth, so a bulk depth sweep was deliberately not run.
- Nothing here is published; no Paper 1 file, frozen pre-reg, or Baseline G was touched.

## Files
- `raw/cellgemma_raw_outputs.csv` (+ `runner.log`, `runner_state.json`) — the 840 generations.
- `analysis/EXPLORATORY_law_summary.json` — machine-readable verdict + all numbers + input/output SHAs.
- `analysis/EXPLORATORY_law_per_drug_metrics.csv` — per-point × per-drug M1/M2/M3.
- Script `scripts/EXPLORATORY_input_shift_law_analyse.py`; inputs builder
  `scripts/EXPLORATORY_input_shift_law_build_inputs.py`; pre-reg `notes/PREREG_INPUT_SHIFT_LAW.md`.
