# EXPLORATORY: Independent audit of CellGemma's GPNMB CAR-T thyroid nomination

**Status:** EXPLORATORY. Post-hoc. NOT part of the Paper 1 pre-registered analysis and NOT pre-registered itself.
Written 6 Dec 2026 by an AI assistant (Claude Code) for Raidh, after Raidh chose this direction.

## Background (primary source)
Google DeepMind's own CellGemma technical report (`cellgemma-report.pdf`, downloaded 6 Dec 2026; 18 MB)
Section 3 / Figure 5 reports a **thyroid carcinoma GPNMB CAR-T antigen-induction study**: virtual
19,880-gene-knockdown + 15,000-compound screens in GPNMB-low thyroid lines (B-CPAP, IHH-4, TPC-1;
FTC-133 GPNMB-positive control) to nominate drugs that raise **surface GPNMB** so GPNMB CAR-T cells kill
otherwise-resistant cells. Lead nominations: **EPHA2 <-> NVP-BHG712 (#1)**, PPARA<->Tesaglitazar,
PIK3CB<->TGX-221, MMP2<->Marimastat, BMPR1B<->DMH-1. Wet-lab: NVP-BHG712 raised surface GPNMB in all 3
lines and enhanced CAR-T killing in B-CPAP and IHH-4. Google used DepMap PRISM/GDSC viability only to
*filter out* cytotoxic compounds (the model predicts transcription, not viability).

## Question
Does Google's #1 nominated GPNMB inducer, **NVP-BHG712**, actually raise **GPNMB mRNA** in the independent,
pre-existing, *measured* Tahoe-100M pseudobulk differential-expression screen — and is that induction
unusual relative to other drugs, or is GPNMB broadly perturbation-responsive (a baseline a model need not
beat)?

## What this is NOT (hard caveats, fixed before looking at NVP numbers)
1. **Not a replication.** Tahoe-100M contains **no thyroid lines**. NVP-BHG712 is measured only in
   non-thyroid cancer lines. This is a cross-context transcriptional check, not a test of Google's
   thyroid result.
2. **mRNA, not surface protein.** Tahoe gives pseudobulk `log2FoldChange` of GPNMB transcript. Google's
   readout was **cell-surface GPNMB protein** by flow cytometry. mRNA up does not prove surface protein up,
   and mRNA flat/down does not disprove Google's protein result.
3. **Significance is weak here.** Tahoe per-result `padj` is largely NaN at these depths; we report
   log2FC magnitude, sign, and cross-context consistency, and treat p-values as unavailable.
4. This cannot confirm or refute Google's wet-lab finding. It can only say whether the transcriptional
   effect generalizes to measured non-thyroid data, and how specific it is.

## Pre-committed design
- **Target gene:** GPNMB (confirmed in the 19,720-gene Tahoe decoder universe; controls_sample.json
  sha256 pinned as in fetch_truth).
- **NVP-BHG712 fetch:** via HTTP byte-range reads of ONLY the indexed row groups (free; no GPU, no paid
  API), for A549 at all 3 doses (0.05/0.5/5 uM) and all 50 Tahoe lines at the top dose 5 uM. Keep GPNMB
  log2FC/padj/baseMean, and GPNMB's **within-drug rank** among all genes (is GPNMB a standout up-gene?).
- **Across-drug baseline (already on disk, free):** the 24-drug A549 5 uM truth table
  (`results/EXPLORATORY_input_shift/truth/`) gives GPNMB log2FC for 24 other drugs on the same line/dose
  as the null distribution. NVP-BHG712 is not among those 24, so it is an out-of-sample comparison.
- **Read-outs (decided before looking):**
  (a) NVP-BHG712 GPNMB log2FC on A549 5 uM, and its percentile within the 24-drug A549 null;
  (b) fraction of the 50 lines (5 uM) where NVP-BHG712 raises GPNMB (log2FC > 0), and the distribution;
  (c) NVP-BHG712 GPNMB within-drug gene rank (top-k%) on A549 5 uM.
- **No model inference, no Baseline G, no Paper 1 file touched.**

## Interpretation rule (fixed in advance)
- If NVP-BHG712 raises GPNMB strongly and consistently across lines AND sits high in the across-drug null:
  independent measured mRNA data is *consistent with* (not proof of) Google's nomination.
- If GPNMB moves little for NVP-BHG712, or NVP sits mid-pack while many drugs move GPNMB as much:
  the transcriptional signal is weak/non-specific in measured non-thyroid data; Google's effect may be
  thyroid-specific, protein-level, or model-context-specific. Either outcome is reported as-is.
