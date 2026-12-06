# DESIGN — Input-shift *law + correction* for a single-cell-trained virtual-cell model (CellGemma)

**Status:** DESIGN (not yet a frozen pre-registration; the confirmatory grid + metrics + correction are
frozen in a PREREG file *before* any GPU generation). EXPLORATORY line of work. Written 6 Dec 2026 by an
AI assistant (Claude Code) for Raidh, after Raidh chose direction "A: input-shift law + fix".

## The gap this targets (why it can be *very* novel)
Google's CellGemma report has an "unseen cell line" regime and a global prior, and the earlier A549
input-shift result showed a single bulk-vs-single-cell embedding/accuracy drop. **No published work** maps
how a single-cell-trained virtual-cell model degrades as its input is *aggregated* (single cell → k-cell
pseudobulk → full bulk) and *re-depthed*, separates aggregation from sequencing depth, or offers a **cheap
input-side correction** that recovers single-cell-level accuracy from a bulk input. A degradation **law**
plus a working **fix**, verified against measured truth, would be a genuine methods contribution (useful to
anyone conditioning these models on bulk tumor RNA-seq).

## Hypotheses (directional, fixed before looking)
- **H1 (law):** truth-correlation falls monotonically as input aggregation increases (k ↑) at fixed depth.
- **H2 (depth vs aggregation):** at fixed aggregation, re-depthing the input (down/up) shifts accuracy
  *independently* of aggregation; the bulk penalty decomposes into an aggregation term + a depth term.
- **H3 (fix):** a pre-specified input transform (below) recovers a stated fraction of the single-cell→bulk
  accuracy gap, on held-out drugs, without touching the model weights.

## Truth and metrics (reuse the frozen input-shift machinery)
- **Truth:** measured Tahoe-100M pseudobulk DE (`log2FoldChange` over the 19,720-gene decoder universe),
  per line × drug at 5 µM, fetched by HTTP byte-range reads ($0). A549 truth already on disk; other lines
  are $0 to fetch (index already lists 24/24-panel lines: COLO 205, HT-29, SW480, HS-578T, MIA PaCa-2, …).
- **Metrics:** the pre-registered M1/M2/M3 truth-agreement scores from `notes/PREREG_INPUT_SHIFT.md`
  (Δ-correlation / DE-overlap), computed per input type. **Degradation** = score(single-cell) −
  score(input). Baseline G (drug-agnostic global prior) unchanged as the floor. No new metric invented.

## Design grid
- **Input-granularity ladder** (built from control cells, each renormalised to the same depth to isolate
  aggregation): k ∈ {1, 3, 10, 30, 100} cells per micro-pseudobulk; k=1 = single-cell arm (prior Arm T),
  k=100-mean = prior Arm M. **D** = DepMap bulk (prior Arm D).
- **Depth axis** (isolates depth from aggregation): on the k=100 pseudobulk and on D, re-depth the input to
  {500, 1543, 5000} counts; single-cell arms stay native.
- **Drugs:** the 24 Tahoe-matched GDSC2 drugs (frozen `inputs/drugs_24.csv`).
- **Seeds:** k=1 uses 10 distinct cells (1 rep each); k≥3 and D use 5 seeds each (sampling variance).
- **Decoding:** identical frozen CellGemma settings (bf16, do_sample, T=0.7, top_k=64, top_p=0.95,
  max_new_tokens=1024, pinned revision) as the prior run — comparability requires no change.
- **Reuse:** the prior 720-generation run already provides k=1, k=100-mean, and D@1543 for A549; only the
  new ladder/depth points are generated.

## The correction (H3) — pre-specified, input-side only
Candidate transform **C**: map an aggregated/bulk input cell-sentence back toward the single-cell manifold
by (a) re-depthing to the single-cell micro-pseudobulk depth (1,543) and (b) rank-renormalising gene order
to the median single-cell rank profile (dequantise ties with a fixed seed). Exact definition is frozen in
the PREREG before the Phase-2 run. **Success (fixed):** C recovers ≥ 50% of the mean k=1→D M1 gap on
held-out drugs, with the sign preserved on ≥ 4/5 lines. A null result (no recovery) is reported as-is and
is still publishable as "the penalty is not input-reparameterisable."

## Phases, gates, and cost (A100-80GB @ $2.19/h; measured rate 1.77 s/generation ≈ $0.00107/gen + ~$0.10 setup)
- **Phase 0 — data prep, $0 (no GPU).** Build a control-cell index from `obs_metadata.parquet` (2.3 GB,
  range-read columns only) and extract single-cell controls for ~4 additional 24/24-panel lines at depth
  1,543, matching the A549 control format + hash discipline; fetch their DepMap bulk and measured truth.
  *Gate 0:* proceed only for lines where ≥ 50 clean control cells are recovered.
- **Phase 1 — the law (GPU).** Ladder + depth grid on A549 (reusing ~720 prior gens → ~720 new) and each
  Phase-0 line (~1,200 new gen/line). A549-only ≈ 720 gen ≈ **$0.9**; A549 + 4 lines ≈ 5,500 gen ≈
  **$6.0**. *Gate 1:* proceed to the fix only if H1 (monotone degradation) holds with a gap worth
  correcting.
- **Phase 2 — the fix (GPU).** Re-infer aggregated/bulk arms with correction C on all Phase-1 lines
  (~700–1,200 new gen/line). A549-only ≈ **$0.9**; 5 lines ≈ **$5–6**.

**Spend rule:** no GPU without Raidh's explicit approval of a specific capped amount. Runpod prepaid
balance is the hard ceiling ($5.68 at design time). Each phase has its own cap and go/no-go gate.

## Two scope options for Raidh
- **Lean (fast, tiny spend):** A549 only — full ladder + depth + fix on the one line with complete assets.
  ~$2 total GPU (cap $4). Novel as "a degradation law + a fix on A549 with full measured truth," but
  generality rests on one line.
- **General (the *very*-novel version):** add ~4 lines via Phase-0 ($0 but real engineering), then
  Phase 1+2 across 5 lines. ~$10–12 total GPU — exceeds current balance, so needs a top-up or fewer lines.

## What is explicitly out of scope / honest limits
- Second *model* (to show it is not CellGemma-specific) is a later extension, not in this plan.
- Tahoe lines are cancer cell lines, not the thyroid tumors of Papers 1–2; this is a model-behaviour law,
  not a clinical claim. No wet-lab. Nothing published without Raidh's approval.
