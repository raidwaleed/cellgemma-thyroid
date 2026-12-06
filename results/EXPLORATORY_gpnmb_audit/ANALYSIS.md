# EXPLORATORY — Independent audit of CellGemma's #1 GPNMB nomination (NVP-BHG712) in measured Tahoe-100M

**Status:** EXPLORATORY, post-hoc. Not pre-registered in Paper 1; design fixed in
`notes/EXPLORATORY_GPNMB_AUDIT.md` before any NVP-BHG712 number was read. $0: HTTP byte-range reads of
the public `tahoebio/Tahoe-100M` DE parquet only — no GPU, no model inference, no paid API. No Paper 1
file or Baseline G touched.

## Question
Google DeepMind's CellGemma report (Section 3 / Fig 5) nominates **EPHA2 ↔ NVP-BHG712 (#1)** as a drug
that raises **surface GPNMB** in GPNMB-low thyroid carcinoma lines (B-CPAP, IHH-4, TPC-1) to enable GPNMB
CAR-T killing, and validates it in the wet lab. Does NVP-BHG712 raise **GPNMB mRNA** in the independent,
pre-existing *measured* Tahoe-100M screen, and how specific/consistent is that effect?

## Hard caveats (these bound every claim below)
- **Not a replication.** Tahoe-100M has **no thyroid lines**; NVP-BHG712 is measured only in non-thyroid
  cancer lines. This is a cross-context transcriptional check.
- **mRNA, not surface protein.** We measure pseudobulk GPNMB `log2FoldChange`; Google measured surface
  GPNMB protein by flow. The two need not agree. This can neither confirm nor refute Google's bench result.
- **Significance unavailable.** Tahoe `padj` for GPNMB was NaN in every result at these depths; we report
  effect size, sign, and consistency only.
- A handful of lines have very low treated-cell counts (e.g. NCI-H596 n=6) or GPNMB baseMean = 0
  (log2FC undefined); these are noted, not relied on.

## Result (measured Tahoe-100M)

**NVP-BHG712 does NOT reproduce as a general GPNMB mRNA inducer across measured non-thyroid lines.**

- Across **50 lines at 5 µM**: GPNMB log2FC **median −0.24**, mean −0.19; **only 21/50 lines (42%) show
  GPNMB up at all**. Strong up (>+0.5): 5 lines. Strong down (<−0.5): 20 lines. The net tendency is
  *flat-to-down*, not induction.
- The few large inductions (CHP-212 +4.2, MIA PaCa-2 +4.1, NCI-H596 +2.9) sit on low-expression / low
  cell-count results and are the least reliable; the Spearman between induction and baseline GPNMB level
  is **+0.34**, i.e. GPNMB tends to rise where it is *already higher* — the opposite of the "induce it
  where it is low" rationale.
- Genome-wide, GPNMB is a **below-median** up-gene for NVP-BHG712 (within-drug up-regulation percentile
  median ≈ 0.38 across lines) — not a standout response.

**The one point of directional consistency is A549** (a GPNMB-low line, like Google's targets):
- Dose response 0.05 / 0.5 / 5 µM = **−0.04 / +0.97 / +0.45** log2FC — modest positive at the higher doses.
- Among 24 other drugs on A549 5 µM (independent baseline, already on disk), NVP-BHG712 sits at the
  **83rd percentile** (the null median is −0.49, i.e. most drugs *lower* GPNMB on A549; venetoclax +1.71
  is the null max, so NVP's +0.45 is upper-tail but far from extreme).

## Interpretation
Per the interpretation rule fixed in advance: this is the **weak / context-specific** outcome. In
independent measured data, the transcriptional signal behind Google's #1 nomination is **modest and
strongly line-dependent** — present and upper-tail on a GPNMB-low line (A549) at higher doses, but absent
or reversed in most other lines, and never a genome-wide standout. This is **consistent with**, not
contradicted by, Google's own report, which states the CAR-T effects were validated at the protein level
in thyroid lines and "with effects varying across cell lines." It does **not** challenge their bench
result; it shows the effect should not be read as a robust, universal NVP-BHG712 → GPNMB-mRNA induction.

## Why this is a useful (and novel) contribution
No published work was found that independently checks a CellGemma antigen-modulator nomination against
external measured perturbation data. The finding — that a model-nominated, bench-validated antigen inducer
has only a modest, context-specific mRNA signature in an independent screen — is a concrete, honest data
point on how to read in-silico antigen-induction nominations, and reinforces Paper 1's theme that
model-prioritized hits need external/measured checks and simple baselines.

## Files
- `nvp_bhg712_gpnmb_measured.csv` — GPNMB log2FC/padj/baseMean + within-drug rank, A549 × 3 doses and all
  50 lines at 5 µM.
- `a549_5uM_gpnmb_baseline_24drugs.csv` — GPNMB log2FC for 24 other drugs on A549 5 µM (the null).
- `EXPLORATORY_gpnmb_audit_summary.json` — machine-readable summary.
- Script: `scripts/EXPLORATORY_gpnmb_audit.py`. Design: `notes/EXPLORATORY_GPNMB_AUDIT.md`.
