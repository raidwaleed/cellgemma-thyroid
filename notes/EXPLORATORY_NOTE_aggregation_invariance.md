# EXPLORATORY note — CellGemma is input-aggregation-invariant on A549; the bulk penalty is a platform effect

> **Read the 'Post-review corrections' section at the end first: several statements below are overstated and are corrected there.**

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

## Post-review corrections (7 Dec 2026, independent re-check; supersede the text above where they conflict)
An independent reviewer re-ran the analysis (outputs byte-identical; hashes, 840-row grid, input rebuild and
H1/H2/Gate-1 implementation all confirmed) and found the conclusions above overstated in these ways.
Intervals are 95% bootstrap over the 24 drugs (per-drug means; rep-level noise not included).

1. **M2 is not flat.** k1 M2 = -0.016 vs -0.06 to -0.07 for k3..k100: k1-k3 = +0.058 [0.024, 0.094],
   k1-k100 = +0.048 [0.012, 0.083]. The unsubsampled log-mean pool (Arm M) shows no such drop
   (k1-M = -0.016 [-0.037, 0.004]), so this small rank-agreement loss tracks the pooled-and-resampled
   inputs, not pooling alone. "No aggregation law" holds for **M1 and M3 only**.
2. **H1 is a failure to reject, not demonstrated equivalence.** No equivalence margin was pre-registered.
   k1-k100 in M1 = -0.0015 [-0.011, +0.005]: degradations larger than about 0.01 are excluded, smaller
   ones are not.
3. **"Platform is the whole gap" is overclaimed.** D is one DepMap profile that differs from the pooled
   inputs in several ways at once (TPM not counts, no subsampling, top-1000 gene-set Jaccard only ~0.10
   with pooled inputs, 97% of its generations hit the 1024-token cap vs 66-85% elsewhere). Correct
   statement: the k1-D gap (+0.016 [0.001, 0.032]) is not attributable to aggregation or depth within
   this design's resolution; the remainder is a confounded bulk-anchor difference. The p = 0.029 is a
   single uncorrected post-hoc test: suggestive only.
4. **The ladder is a weak aggregation manipulation.** After resampling to 1,543 counts, k3/k10/k30/k100
   inputs are no more different from each other (top-1000 Jaccard ~0.16) than two resamples of the same
   point (~0.16-0.17). The claim is invariance "within a 1,543-count resampled input"; Arm M
   (k1-M in M1 = -0.003 [-0.008, +0.001]) is the only unsubsampled pooled evidence.
5. **Depth:** four points cannot locate a knee. Correct statement: no change detected from 1,543 to
   20,000; a drop of 0.021 [0.013, 0.029] at 500. Above 1,543 the profile already has more expressed
   genes than the 1000-gene input cap, so saturation is partly built into the rendering.
6. **Truncation (undisclosed above):** 66-97% of generations hit the 1024-token cap (new arms 72-85%,
   T 66%, D 97%). All 840 generations were still scorable.
7. **Wording:** the frozen pre-reg says reps are "averaged within input type before scoring"; PREREG III's
   script, and this one, score each generation and then average the metric. Same procedure as PREREG III,
   so not a deviation, but the pre-reg sentence is inaccurate. The header's "confirmatory" should read
   "pre-registered exploratory".

**New supporting result (post hoc, $0):** scoring each generation against the *wrong* drug's measured truth
gives M1 about 0.60 (0.58-0.61 across arms) vs about 0.93 for the right drug (Baseline G 0.69). Output
gene lists overlap 0.27-0.65 (Jaccard) for the same drug within an arm vs 0.04-0.07 across drugs. So the
directional accuracy is drug-specific signal, for every input type including bulk.
