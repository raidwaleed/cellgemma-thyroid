# PRE-REGISTRATION IV — Addendum B: second cell line (HT-29) replication

**Status:** FROZEN before any HT-29 generation (7 Dec 2026). EXPLORATORY; not part of Paper 1. Written by
an AI assistant (Claude Code) for Raidh after Raidh approved follow-ups "all" (A-D). Leaves
`notes/PREREG_INPUT_SHIFT_LAW.md` (v2) and Addendum A untouched.

## What is now known about the inputs (from $0 Phase 0, `results/EXPLORATORY_input_shift_law/line2/PHASE0_REPORT.md`)
The shipped A549 "control cells" are micro-pseudobulks of about 20 raw Tahoe-100M DMSO cells (plate 12),
restricted to the 19,720-gene universe and rescaled to total 1,543; 94/100 were reproduced exactly from
raw data. So "k1" throughout this project means **one ~20-cell control profile**, not one raw cell.
HT-29 controls (`data/cellgemma_assets/controls_HT-29.json`, sha256 `ef0207da…f830`, 100 profiles) were
built with the same transformation; the neighbour-selection rule of the original is only approximated
(validated at distribution level), which is a limit of this replication. No DepMap bulk row for HT-29
could be obtained, so there is no bulk arm.

## Inputs (frozen)
HT-29 (DepMap ACH-000552, CVCL_0320); the same 24 drugs at 5 uM; same model revision, decoding settings and
slot-seed derivation as v2. Measured truth: `line2/truth/EXPLORATORY_tahoe_HT29_5uM_24drugs.parquet`
(sha256 `52ec624c…97f8`). Points (arm labels prefixed `h_`):
- `h_k1`: the first 10 control profiles (indices 0-9, as PREREG III took the first 10 for A549), 1 rep each.
- `h_u100`: all-100 pool, raw-count sum, no subsampling; one profile, 5 generation reps.
- `h_d500`: all-100 pool multinomially subsampled to 500 counts; 5 reps,
  `sub_seed = crc32("20261206|sub|h_d500|{rep}") & 0x7FFFFFFF`.
20 profiles x 24 drugs = 480 generations.

## Metrics
M1/M2/M3 exactly as PREREG III against HT-29 truth; per-generation scoring then per-(point, drug) means;
95% percentile bootstrap over the 24 drugs, 20,000 resamples, seed 20261213. Drug identification:
24x24 matrix of M1 (generations for drug i scored against truth for drug j, raw scoring), top-1 accuracy =
fraction of drugs whose own truth scores highest (chance 1/24).

## Hypotheses and rules (fixed now; the A549 values they replicate were seen post hoc)
- **B1 (validity):** M1(h_k1) exceeds Baseline G on HT-29 truth, sign-flip permutation over drugs,
  one-sided p < 0.05 (seed 20261214).
- **B2 (drug identification replicates):** top-1 accuracy of h_k1 has a 95% bootstrap lower bound above
  0.25 (six times chance). A549 post hoc value was 0.75.
- **B3 (pooling):** equivalence if the 95% interval of M1(h_k1) - M1(h_u100) lies inside [-0.02, +0.02];
  degradation if its lower bound exceeds 0; otherwise inconclusive.
- **B4 (low depth):** M1(h_u100) - M1(h_d500) has a 95% interval excluding 0 (positive). This contrast
  mixes depth with resampling; it tests only whether the A549 "500-count input is worse" result repeats.
- Each of B1-B4 is reported as replicated / not replicated / inconclusive. Four tests, no multiplicity
  correction; stated as such.

## Limits fixed in advance
Controls from one plate (12) while truth pools five plates; approximate pooling rule; no bulk anchor;
one further cell line only; mRNA, not viability; no wet-lab.

## Budget
Shares one Runpod pod with Addendum A; hard cap $2.00 for the pod in total.
