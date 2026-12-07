# EXPLORATORY note — CellGemma is input-aggregation-invariant on A549; the bulk penalty is a platform effect

**Status:** EXPLORATORY. Draft research note for internal use. Pre-registered design
(`notes/PREREG_INPUT_SHIFT_LAW.md`, frozen before the run) and full results
(`results/EXPLORATORY_input_shift_law/ANALYSIS.md`). Not peer-reviewed, not published, not a clinical
claim. One cell line, one model, mRNA pseudobulk truth, no wet-lab.

## One-sentence finding
On A549 with complete measured truth, a single-cell-trained virtual-cell model (CellGemma) predicts
drug-response direction **just as well from a 100-cell pseudobulk as from a single cell** at matched
sequencing depth, and the small accuracy drop at true bulk is a **platform/representation** effect, not
a consequence of aggregation or depth.

## Why this was worth testing
A natural worry when conditioning a single-cell-trained model on bulk tumor RNA-seq is that pooling
many cells into one profile (and re-depthing it) moves the input off the manifold the model was trained
on and degrades predictions — i.e. that accuracy should fall monotonically as the input is aggregated
(1 → k → bulk). We pre-registered that hypothesis (H1), a depth decomposition (H2), and a go/no-go gate
to a proposed input-side correction, then ran it.

## Design (pre-registered, frozen)
- **Model/decoding:** google/cellgemma-e4b @ rev `6212145e…`, native bf16, T=0.7, top_k=64, top_p=0.95.
- **Inputs (A549, DepMap ACH-000681):** an aggregation ladder k∈{1,3,10,30,100} cells, every point
  multinomially subsampled to a **common depth 1,543** so aggregation is isolated from depth; a depth
  sweep {500, 1543, 5000, 20000} on the all-100 pool; and DepMap bulk (D) as the true-bulk anchor.
  (Subsampling, not renormalising — the rank-ordered cell sentence is scale-invariant, so depth must be
  changed by reintroducing dropout.)
- **Truth & metric:** measured Tahoe-100M 5 µM pseudobulk DE; primary metric **M1** = directional
  agreement (frozen PREREG III scorer, SHA-pinned). k1 and D reuse the prior run; the analysis
  reproduces those arms exactly.
- **840 generations** (7 points × 5 reps × 24 drugs) on one A100-80GB, ~$1 of GPU.

## Results
**M1 scale (so the numbers read correctly):** random 0.50 · drug-agnostic Baseline-G floor 0.69 ·
CellGemma **~0.93**. The metric is far from its ceiling, so flatness means invariance, not saturation.

**Aggregation ladder at depth 1,543 (H1 — not supported):**

| k | 1 | 3 | 10 | 30 | 100 |
|---|-----|-----|-----|-----|-----|
| M1 | 0.932 | 0.934 | 0.931 | 0.930 | 0.934 |

Spearman(M1, log k) = **+0.10** (rule needed < 0); k100 is **+0.0015 above** k1, not 0.02 below.
Paired k1→k100 change −0.0015 (sign-flip perm p = 0.59). Rank (M2) and overlap (M3) metrics are
near-floor and equally flat. **No aggregation degradation law.**

**Depth (H2):** M1 = {d500 0.913, d1543 0.934, d5000 0.934, d20000 0.934} — accuracy **saturates by
~1,543**; only very low depth (500) costs ~0.021.

**Single-cell → bulk decomposition:**

```
gap(k1 → DepMap bulk) = +0.016   (perm p = 0.029, 16/24 drugs positive)
   aggregation (k1→k100@1543)  = -0.0015   ← none
   platform   (k100@1543→bulk) = +0.018    ← the whole gap
```

The modest, statistically detectable bulk penalty is entirely the **platform/representation** term
(DepMap TPM bulk rank-profile vs Tahoe pseudobulk), with no aggregation or depth component.

**Gate decision:** the pre-registered gate (law holds AND gap > 0.05) **fails** on both counts, so per
the frozen rule we stopped before the input-side correction; the residual gap is also the wrong *kind*
for that correction to target.

## What this means
1. **For using these models on bulk RNA-seq:** aggregation per se is not the enemy — a many-cell
   pseudobulk at adequate depth is read about as well as a single cell. Keep input depth ≥ ~1,500.
2. **For the earlier bulk-vs-single-cell drop:** it is better attributed to representation/platform
   differences than to loss of single-cell structure.
3. **For scope:** the headline "degradation law + fix" does not survive the one line we can fully
   check, which argues against a multi-line extension chasing a law that isn't there, and for probing
   the platform term and the floor-level rank/overlap behaviour instead.

## Limits (binding)
One cell line; one model; cancer lines, not thyroid; **mRNA pseudobulk, not viability or protein**; no
wet-lab. M2/M3 are near-floor for *all* inputs (the model barely beats the global prior on magnitude
ordering), so the invariance statement is strongest for directional sign (M1). The DepMap anchor has no
native count depth, so a bulk depth sweep was deliberately not attempted. Nothing here is published.
