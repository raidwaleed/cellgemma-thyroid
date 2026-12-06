# PRE-REGISTRATION IV — Input-aggregation/depth degradation law + correction (CellGemma, A549)

**Status:** FROZEN pre-registration. Written 6 Dec 2026 by an AI assistant (Claude Code) for Raidh, after
Raidh chose direction "A" and said "yes" to the Lean (A549-only) scope. EXPLORATORY line of work; NOT part
of Paper 1's pre-registered analysis. This file is frozen BEFORE any new GPU generation; its SHA-256 is to
be recorded at freeze time. Design rationale: `notes/DESIGN_INPUT_SHIFT_LAW.md`.

## Scope (Lean, approved in principle)
One cell line: **A549** (DepMap ACH-000681, Cellosaurus CVCL_0023) — the only line with complete assets in
hand (100 single-cell controls, DepMap 26Q3 bulk, 24/24 measured Tahoe truth). Multi-line generalization is
a separate later phase and is NOT covered here.

## Frozen inputs (reused, hash-pinned)
- `data/cellgemma_assets/controls_sample.json` sha256 `3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935` (100 A549 controls, log1p depth 1,543).
- `decoders/tahoe/mean_delta_global.json` (Baseline G global prior) — unchanged from PREREG III.
- `results/EXPLORATORY_input_shift/inputs/drugs_24.csv` — the 24 Tahoe-matched GDSC2 drugs (frozen panel).
- DepMap 26Q3 A549 bulk row `data/depmap_26q3/A549_26Q3.csv` (full-file sha256 `252d1fed…`, as in PREREG III).
- Measured truth: `results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet`.

## Frozen model / decoding settings (identical to PREREG III — comparability requires no change)
google/cellgemma-e4b @ rev `6212145e0131d3744171739ea5232afc6aaa7c76`; native bf16; conc 5.0 µM;
do_sample=True, temperature=0.7, top_k=64, top_p=0.95, max_new_tokens=1024; BASE_SEED=20261206; prompt via
the frozen `build_prompt()`/`wrap_turn()` in run_bundle. Per-slot seed derivation identical to PREREG III
(`slot_key = "20261206|{arm}|{profile_idx}|{gdsc_drug_id}|{rep}"`, crc32 & 0x7FFFFFFF).

## Frozen grid (input types)
Each control input is built from the 100 shipped A549 control cells and rendered as the model's source
cell-sentence (top-1000), exactly as PREREG III rendered Arms T/M.

**Aggregation ladder** (all renormalised to depth 1,543 to isolate aggregation from depth; built in count
space: expm1 → sum k cells → renormalise to 1,543 → log1p):
- `k1`  = single cell (REUSE PREREG III Arm T): 10 distinct cells (profile_idx 0..9), 1 rep each.
- `k3`  : 5 reps, each the mean of a distinct deterministic 3-cell subset.
- `k10` : 5 reps, distinct deterministic 10-cell subsets.
- `k30` : 5 reps, distinct deterministic 30-cell subsets.
- `k100`= all-100 pseudobulk at depth 1,543: 5 reps (reps differ only by decode seed).
  (Note: PREREG III Arm M averaged on the log1p scale, NOT renormalised; `k100` here is the count-space,
  depth-1,543 version. Arm M is retained only as a cross-check, not a ladder point.)

**Depth sweep** (isolate depth at fixed aggregation):
- `k100@500`, `k100@1543`(=k100), `k100@5000` : all-100 pseudobulk renormalised to 500 / 1,543 / 5,000.
- `D@500`, `D@1543`(=REUSE PREREG III Arm D), `D@5000` : DepMap bulk renormalised to 500 / 1,543 / 5,000.

Subset membership for k3/k10/k30 reps is fixed by `subset_seed = crc32("20261206|ladder|{k}|{rep}") & 0x7FFFFFFF`
→ numpy default_rng(subset_seed).choice(100, k, replace=False), recorded in the input manifest.

## Frozen metrics (reuse PREREG III exactly; computed per input type)
For each (input type, drug): decode → ExpressionDecoder → predicted Δ (pred_expr − source_expr on the tahoe
universe). Score each against measured Tahoe truth log2FoldChange with the three PREREG III agreement
metrics **M1, M2, M3** (as defined in `notes/PREREG_INPUT_SHIFT.md`; reps averaged within input type before
scoring, as PREREG III did). Baseline **G** (global prior, drug-agnostic top ±100) is the floor, unchanged.
**Degradation(input) = M1(k1) − M1(input)** (and likewise M2, M3). No new metric is introduced.

## Frozen hypotheses & decision rules (set before seeing any new output)
- **H1 (law):** M1 is non-increasing across k1→k3→k10→k30→k100 at depth 1,543. Declared supported if
  Spearman(M1, log k) < 0 and M1(k100) < M1(k1) − 0.02 (the PREREG III negligible threshold).
- **H2 (depth):** at k100 and at D, M1 changes monotonically with input depth; the bulk gap decomposes as
  [k1→k100@1543] (aggregation) + [k100@1543→D@1543] (platform) + depth terms from the sweep. Reported as a
  decomposition table; no single pass/fail.
- **Gate 1 (go/no-go to the correction):** proceed to Phase 2 only if H1 is supported AND
  M1(k1) − M1(D@1543) > 0.05 (a gap worth correcting). Otherwise stop and report the law alone.

## Frozen correction C (Phase 2; input-side only, no weight change)
Given an aggregated/bulk source profile x (log1p), C(x) = log1p( renorm( expm1(x), 1543 ) ) followed by
rank-dequantised reordering of the cell-sentence toward the median single-cell rank profile R* (R* =
elementwise median gene rank across the 10 k1 cells; ties broken by a fixed crc32 seed on the gene symbol).
C is defined fully here; no tuning on truth. **Success (frozen):** C recovers ≥ 50% of the mean
M1(k1) − M1(D@1543) gap, with sign preserved (recovery > 0) on the held-out half of the 24 drugs
(drugs sorted by gdsc_drug_id; even-indexed = fit-free reference, odd-indexed = held-out). A null/negative
result is reported as "the penalty is not input-reparameterisable" — still a valid finding.

## Budget & governance
- GPU only on Runpod with Raidh's explicit approval of a specific capped amount; the prepaid balance
  ($5.68 at freeze) is the hard ceiling. Phase 1 and Phase 2 each have their own cap and gate.
- Reuse of PREREG III generations (k1, Arm D@1543) means Phase 1 generates only the new ladder/depth points.
- No weights redistributed; no secrets; no Paper 1 file or Baseline G touched; no wet-lab; nothing published
  without Raidh's approval.
