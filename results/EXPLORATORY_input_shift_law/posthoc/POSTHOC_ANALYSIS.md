# EXPLORATORY, POST HOC: truncation control (B) and drug specificity (C)

**Status.** EXPLORATORY and post hoc. Not pre-registered. Run after the PREREG III/IV results were known, on data
already on disk ($0: no GPU, no network, nothing published). Many unplanned comparisons; every interval is
uncorrected. Nothing in an existing tracked file was changed.

**Reproduce.** `python -I scripts/EXPLORATORY_law_truncation_and_specificity.py` (about 2 min, fixed seeds, base seed
20261215; 10,000 bootstrap draws). All tables are CSV/JSON in this folder. Scoring uses the frozen primitives from
`scripts/EXPLORATORY_input_shift_analyse.py` (`parse_with_positions`, `score_gene_lists`, `build_drug_truth_map`,
`build_baseline_g`, `load_frozen_parse`); nothing is reimplemented. The reused full-text arm means reproduce the
earlier numbers (T M1 0.932, D 0.916, d500 0.913, d1543 0.934).

**Data.** 3 x 240 generations (T = 10 single cells, M = log-mean pool, D = DepMap bulk) + 7 x 120 generations
(k3, k10, k30, d500, d1543, d5000, d20000); A549, 24 drugs; truth = measured Tahoe-100M 5 uM DE. "Truncated" =
`finished_eos == 0`. Intervals: 95% percentile bootstrap over the 24 drugs of per-drug means (paired for contrasts;
generation/rep noise not included).

---

## B. Truncation control

### B0. Can truncation touch M1/M2/M3 at all? (`B0_truncation_reach_summary.csv`, `B0_per_generation_positions.csv`)

Positions are 0-based indices among deduplicated signed tokens (the frozen scorer's output-position convention).

* Truncation is common (T 66%, M 70%, D 97%, new arms 72-85%). A generation holding **at least 100 up and 100 down genes**
  reaches the 100th of both by dedup position **about 199-200 (median) in every arm** (p90 200-203; maximum 202-205, D 218).
  Median generation length is about 500 dedup tokens (1024 model tokens), so after both 100th genes there remain a
  **median 274-306 further tokens in truncated generations** (minimum over all generations 40 in D, 48-123 elsewhere).
* Generations with **fewer than 100 down genes** (the only way the K = 100 cap can bind; up lists always reach 100 except
  2% of D): 5-8% of all generations per arm (T 5.0%, M 5.8%, D 8.3%, k3 5.8%, d500 7.5%). They are almost all naturally-ended
  outputs (14-44% of natural-EOS generations per arm; truncated generations: 0% in every arm except **D 6.0% (14/233)** and
  d500 1.0% (1/102)). So the D arm is the one place where a truncated generation sometimes has fewer than 100 down
  genes. **No generation in any arm has fewer than 20 up or 20 down genes**, so all 1,560 are scorable under the frozen rule.
* Consequence: M1, M2 and M3 as defined (first 100 up / first 100 down, dedup) are computed from the first ~200 signed
  tokens only. **Cutting a generation at any N >= 300 changes nothing** (identical to the full text, verified below),
  and the cap on K matters only for the 5-8% of generations with fewer than 100 down genes (mostly naturally-ended short
  outputs; in D also 6% of truncated ones). Truncation can still be a *marker* of a different generation style (see B-ii) but cannot mechanically
  shorten the lists M1 uses.

### B(i). Per-arm metrics using only the first N signed tokens (`B_arm_metrics_by_variant_and_truncation.csv`)

What was done: for each generation take the first N deduplicated signed tokens, split into up/down lists within that
prefix, call the frozen `score_gene_lists` (K = 100 is a cap, so K = min(100, genes in prefix)). A prefix of 50 tokens
rarely holds 20 genes in both directions, so for all prefix variants (and `full_min10`) the minimum-genes-per-direction
rule is relaxed from 20 to 10; `full_frozen` is the original rule. M2 uses the within-generation output positions
unchanged. Scorable fraction falls at small N (see `n_scorable` in the CSV).

Arm means over drugs (all generations):

| arm | M1 full | N=50 | 100 | 150 | 200 | 300/400 | M2 full | N=50 | 100 | 150 | M3 full | N=50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 0.932 | 0.936 | 0.937 | 0.935 | 0.932 | 0.932 | -0.016 | 0.097 | 0.054 | 0.001 | 0.055 | 0.025 |
| D | 0.916 | 0.911 | 0.919 | 0.919 | 0.916 | 0.916 | -0.080 | -0.044 | -0.058 | -0.072 | 0.062 | 0.023 |
| k3 | 0.934 | 0.945 | 0.939 | 0.937 | 0.933 | 0.934 | -0.074 | 0.008 | -0.037 | -0.068 | 0.059 | 0.023 |
| d1543 | 0.934 | 0.939 | 0.937 | 0.937 | 0.934 | 0.934 | -0.064 | -0.009 | -0.035 | -0.072 | 0.056 | 0.022 |
| d500 | 0.913 | 0.923 | 0.920 | 0.915 | 0.913 | 0.913 | -0.038 | -0.018 | -0.061 | -0.051 | 0.051 | 0.019 |

(All ten arms are in the CSV.) M1 is flat in N (range about 0.01), as the B0 reach analysis implies; N >= 300 equals
the full text exactly. M2 and M3 depend on N by construction (short prefixes contain only the earliest, most-ranked
genes, so M2 is higher and M3 lower), which is why the between-arm contrasts, not the levels, are the relevant output.

### B(ii). Truncated vs naturally-ended generations (same CSV, `subset` column)

M1 (full text): T truncated 0.924 (22 drugs with data, 159 gens) vs natural-EOS 0.915 (11 drugs, 81); d1543 0.928
vs 0.910; k3 0.934 vs 0.965; D 0.916 vs 0.876 but D has only 7 natural-EOS generations over 2 drugs (the D arm
therefore cannot be split: 97% truncated). Natural-EOS subsets cover only 2-12 drugs per arm, so subset arm means are not
comparable across arms on the same drugs; a contrast is reported only where >= 5 drugs are shared. No consistent
direction (natural-EOS is higher in k3, lower in T/d1543/d500/D), with intervals of +-0.02 or more.

### B(iii). Contrasts with 95% bootstrap intervals over 24 drugs (`B_contrasts_bootstrap.csv`)

Per-drug paired difference of per-drug means; full table covers variants full_frozen, full_min10, N = 50...400 and
subsets all / truncated / natural_eos. Selected rows (mean [95% CI]):

**M1**

| contrast | full | N=50 | N=100 | N=150 | N=200 | N=400 | truncated only (n=22 drugs), full |
|---|---|---|---|---|---|---|---|
| T - D | +0.016 [+0.001, +0.032] | +0.024 [+0.004, +0.048] | +0.019 [+0.003, +0.036] | +0.015 [0.000, +0.032] | +0.016 [+0.001, +0.032] | +0.016 [+0.001, +0.032] | +0.014 [-0.003, +0.031] |
| T - d1543 (k1-k100) | -0.002 [-0.010, +0.005] | -0.003 [-0.017, +0.012] | 0.000 [-0.009, +0.007] | -0.002 [-0.011, +0.004] | -0.002 [-0.010, +0.005] | -0.002 [-0.010, +0.005] | -0.005 [-0.015, +0.003] |
| T - k3 | -0.001 [-0.009, +0.006] | -0.009 [-0.020, +0.003] | -0.002 [-0.010, +0.006] | -0.003 [-0.010, +0.005] | -0.001 [-0.009, +0.007] | -0.001 [-0.009, +0.006] | -0.005 [-0.014, +0.004] |
| d1543 - d500 | +0.021 [+0.013, +0.029] | +0.016 [+0.002, +0.032] | +0.017 [+0.009, +0.026] | +0.022 [+0.013, +0.030] | +0.021 [+0.013, +0.029] | +0.021 [+0.013, +0.029] | +0.020 [+0.012, +0.029] |

**M2**

| contrast | full | N=50 | N=100 | N=150 | N=200 | N=400 | truncated only, full |
|---|---|---|---|---|---|---|---|
| T - D | +0.064 [-0.003, +0.131] | +0.141 [+0.083, +0.207] | +0.111 [+0.049, +0.176] | +0.074 [+0.009, +0.139] | +0.063 [-0.002, +0.131] | +0.064 [-0.001, +0.130] | +0.069 [-0.004, +0.141] |
| T - d1543 | +0.048 [+0.012, +0.083] | +0.106 [+0.060, +0.154] | +0.089 [+0.048, +0.131] | +0.074 [+0.045, +0.105] | +0.048 [+0.012, +0.083] | +0.048 [+0.013, +0.083] | +0.045 [+0.007, +0.084] |
| T - k3 | +0.058 [+0.025, +0.094] | +0.089 [+0.045, +0.130] | +0.090 [+0.050, +0.128] | +0.069 [+0.038, +0.102] | +0.058 [+0.024, +0.094] | +0.058 [+0.023, +0.094] | +0.056 [+0.017, +0.096] |
| d1543 - d500 | -0.026 [-0.061, +0.009] | +0.009 [-0.036, +0.053] | +0.026 [-0.012, +0.064] | -0.021 [-0.051, +0.011] | -0.026 [-0.059, +0.008] | -0.026 [-0.060, +0.008] | -0.024 [-0.061, +0.013] |

**M3** (all intervals within about +-0.02): T-D -0.007 [-0.018, +0.003]; T-d1543 -0.001 [-0.004, +0.002]; T-k3 -0.003
[-0.008, +0.001]; d1543-d500 +0.005 [0.000, +0.009] at full text; the same size at every N (signs of a few small
intervals flip at N=50, e.g. T-d1543 +0.003 [+0.001, +0.005]; do not interpret).

Natural-EOS-only contrasts exist only for T-d1543, T-k3 and d1543-d500 (5-9 drugs; T-D has 2) and are too wide to be
informative; in T-k3, M1 -0.008 [-0.022, 0.000] full text.

### B verdict (plain)

* **The T - D M1 gap (+0.016) is not a truncation artefact in the sense tested.** Both arms reach the 100th up and 100th
  down gene at the same place (about position 199-200), so the first-100/first-100 lists are not shortened differently;
  the contrast is unchanged at N = 200 to 400 (identical by construction), +0.015 to +0.024 at N = 50-150, and has a
  similar point estimate (+0.014) among truncated generations only. The interval excludes zero by a hair at the full text
  (lower bound +0.001), at N=100 and N=50, touches zero at N=150, and in the truncated-only subset (22 drugs) the interval
  includes zero. So it **survives as a small point estimate, with weak evidence that it differs from 0; this is the same
  uncorrected, borderline evidence as before, not stronger or weaker** because of truncation. The D arm cannot be split
  by truncation status (97% truncated), so a truncated-vs-natural check of D is not possible; the confound with the
  DepMap-bulk input representation remains as stated in the PREREG IV corrections.
* **The M2 drop from T to the pooled arms survives** at every N and in truncated-only generations: T-d1543 +0.048
  [+0.012, +0.083] (full), +0.045 [+0.007, +0.084] (truncated only), larger at short prefixes (+0.106 at N=50); T-k3 +0.058
  [+0.025, +0.094]. T - D in M2 (+0.064 [-0.003, +0.131]) has an interval that includes 0 at the full text and N = 200-400
  but excludes it at N <= 150, so that one is borderline, not established. This M2 difference is therefore not caused by
  differing generation lengths; it is a difference in how the earliest-output genes are ordered relative to
  measured |log2FC|, and I did not investigate its cause.
* The d1543 - d500 M1 difference (+0.021) also survives at every N (+0.016 to +0.022; lower bound > 0 in every row).
* T - d1543 and T - k3 in M1 stay near zero at every N, intervals of about +-0.01 to +-0.02 (width grows at N=50).

---

## C. Drug specificity

### C1. The 24 x 24 matrices (`C_M1_matrix_<arm>.csv`; rows = drug the generation was made for, columns = truth)

Cell = mean M1 over that arm's generations for the row drug (full text, frozen scorability rule). Baseline G (drug-agnostic
list) per truth column is in `C_per_drug_strength_and_rightM1.csv` (column `baselineG_M1`): mean 0.692, range 0.415 (Erlotinib) to 0.900 (LJI308).

| arm | diagonal (right drug) | off-diagonal (wrong drug) | Baseline G |
|---|---|---|---|
| T | 0.932 | 0.598 | 0.692 |
| M | 0.936 | 0.582 | 0.692 |
| D | 0.916 | 0.581 | 0.692 |
| k3 / k10 / k30 | 0.934 / 0.931 / 0.930 | 0.605 / 0.605 / 0.603 | 0.692 |
| d500 / d1543 / d5000 / d20000 | 0.913 / 0.934 / 0.934 / 0.934 | 0.593 / 0.606 / 0.608 / 0.601 | 0.692 |

Wrong-drug M1 (about 0.58-0.61) is below Baseline G (0.69), i.e. the generations carry drug-specific direction that
a generic prior does not, and which is lost when the wrong truth is used.

### C2. Identification: rank of each drug's own truth among the 24 (`C_identification_*.csv`)

Per generation set, for row i the own truth's rank = 1 + number of other truths with strictly higher mean M1 (ties
favour the model). Chance: top-1 = 1/24 = 0.042, MRR = 0.157. Raw M1 is biased by truth-column "easiness" (e.g. a
truth with many same-sign genes in a generic list). I therefore report three scorings: **raw**, **colcentred** (subtract
each column's mean over the 24 row drugs) and **minusG** (subtract Baseline G's M1 for that truth). Intervals are 95%
bootstrap over the 24 drugs.

Top-1 accuracy [95% CI]:

| arm | raw | colcentred | minusG |
|---|---|---|---|
| T (single cells) | 0.750 [0.583, 0.917] | 0.792 [0.625, 0.958] | 0.500 [0.292, 0.708] |
| M (log-mean pool) | 0.792 [0.625, 0.917] | 0.792 [0.625, 0.958] | 0.500 [0.292, 0.708] |
| D (bulk) | 0.792 [0.625, 0.958] | 0.833 [0.667, 0.958] | 0.542 [0.333, 0.750] |
| d1543 (k100 pool) | 0.750 [0.583, 0.917] | 0.792 [0.625, 0.958] | 0.583 [0.375, 0.792] |
| d500 | 0.750 [0.583, 0.917] | 0.792 [0.625, 0.958] | 0.542 [0.333, 0.750] |

MRR (raw): T 0.819 [0.685, 0.942], M 0.845, D 0.864 [0.745, 0.963], d1543 0.827 [0.696, 0.943], d500 0.835 [0.705, 0.943];
colcentred: T 0.846, D 0.882 [0.764, 0.979], d1543 0.847, d500 0.845. All other arms are in the CSV and look alike.

Arm contrasts (bootstrap over drugs, per-drug 0/1 or reciprocal rank): T - D top-1 raw -0.042 [-0.125, 0.000], MRR raw
-0.045 [-0.123, 0.000]; T - d1543 top-1 0.000 [0, 0] (the same drugs are identified), MRR -0.008 [-0.022, 0.000];
T - d500 top-1 0.000; d1543 - D top-1 -0.042 [-0.125, 0.000]. **No identification contrast excludes zero materially;
if anything the bulk arm D identifies slightly better, not worse (0.79-0.83 top-1), even though its right-drug M1 is
lower.** The "minusG" scoring is stricter (top-1 0.50-0.58) and also shows no reliable arm differences (intervals
+-0.1 to +-0.25). **All arms identify the right drug far above chance (0.04) with similar accuracy: single cell, pooled,
bulk and d500 are not distinguishable at n = 24 drugs.**

### C3. Which drug pairs are confused; mechanism classes

`drug_panel.csv` / `drugs_24.csv` do contain mechanism columns, used as-is, nothing invented: `pathway_group`
(panel-level grouping), `gdsc_pathway`, and `gdsc_putative_target` (`C_drug_classes.csv`). Mechanism classes are coarse
(several drugs sit in "Other"), so a "same class" test is weak.

* Most confused pairs (all-arm average, column-centred, symmetrised; `C_pair_confusion_all_arms_avg.csv`): 5-Fluorouracil /
  Fulvestrant (+0.348), Dabrafenib / Erlotinib (+0.345), Alpelisib / palbociclib (+0.324), Erlotinib / crizotinib (+0.305),
  Methotrexate / Vismodegib (+0.289), Rucaparib / crizotinib (+0.285), Dabrafenib / Rucaparib (+0.283).
* Same class? In the 30 most confused pairs, 10% share a `pathway_group` (3/30) vs 8.7% of all 276 pairs, and 6.7% share a
  `gdsc_pathway` vs 5.8%. For the single most-confused truth per drug, 8-25% (T: 4/24 = 0.167) share a pathway_group
  vs 8.7% by chance. **Mechanism class explains little of the confusion in this panel**; the shared-class cases are
  AZD-8055 -> Alpelisib (both PI3K/mTOR), Gemcitabine -> Irinotecan (DNA replication), Erlotinib/crizotinib (RTK), and
  Paclitaxel -> Docetaxel (both microtubule stabilisers). Counts are small (n = 24 rows) and uncorrected.
* Is the confusion explained by real similarity of the measured responses? Truth similarity was computed as correlation of
  `log2FoldChange` over the genes common to all 24 truth tables (n genes in `posthoc_summary.json`); the mean pairwise Pearson is
  0.094 (the responses are fairly dissimilar). Across the 552 ordered pairs, column-centred confusion correlates with
  truth similarity at Spearman +0.54 to +0.60 (Pearson-of-log2FC), +0.60 to +0.65 (Spearman-of-log2FC) and +0.63 to +0.68
  (sign agreement) depending on the arm (T +0.555 / +0.607 / +0.638); at the unordered-pair level (arm-average) +0.65 (Pearson) and +0.74 (sign
  agreement). The top-confused truth has mean Pearson 0.19-0.21 vs 0.094 for all pairs, and is the single most similar
  truth in 17-29% of drugs (T 21%; chance 4%). **So a large share of the confusion tracks real similarity of the
  measured responses** (as expected: M1 is a sign-agreement score, and two truths that share many same-sign genes give
  similar M1 for any list). Caveat: this is an association, and M1 depends mechanically on truth sign overlap, so it
  cannot be called a model property; unexplained cases are visible (Dabrafenib -> Erlotinib, truth Pearson 0.12, 15th most
  similar; Paclitaxel -> Docetaxel, Pearson 0.09, 17th most similar).

### C4. Right-drug M1 vs strength of the measured response (`C_right_drug_M1_vs_response_strength.csv`, `C_per_drug_strength_and_rightM1.csv`)

Spearman across 24 drugs, bootstrap CI over drugs (2,000 draws). Right-drug M1 vs number of significant genes (padj < 0.05):
T +0.37 [-0.03, +0.71], D +0.39 [0.00, +0.71], d1543 +0.46 [+0.04, +0.77], d500 +0.55 [+0.16, +0.85]. vs mean |log2FC| over
significant genes: T +0.43 [+0.05, +0.69], d1543 +0.53 [+0.17, +0.75], d500 +0.57 [+0.21, +0.79]; over all genes: T +0.32
[-0.05, +0.61], d1543 +0.44 [+0.09, +0.69]. So **stronger measured responses are associated with higher right-drug M1, moderately
(rho about 0.3-0.55, intervals often touch 0)**; the "right minus mean wrong-drug M1" difference shows the same sign
(+0.2 to +0.5) with wider intervals. No relation with Baseline-G M1 or the fraction of up-genes in truth (|rho| <= 0.3).
The weakest right-drug scores are Irinotecan (T 0.619; best other truth is 5-Fluorouracil, 0.878) and Paclitaxel (T 0.672;
Docetaxel's truth scores 0.897 on the Paclitaxel generations), Capivasertib, LJI308 and Ribociclib (all low n_sig, 288-344
significant genes, M1 0.84-0.89); six drugs reach right-drug M1 = 1.000 in T. Irinotecan (551 sig genes) and Paclitaxel (2,529)
show that strength is not the whole story.

---

## What this does and does not show

* Truncation: the first ~200 signed tokens determine M1/M2/M3, truncation never shortens them below 100 genes per
  direction, and prefix-length variants do not change the arm contrasts' conclusions. It does not show the T-D M1 gap is
  real (evidence stays borderline) and does not explain *why* T and pooled/bulk differ in M2.
* Specificity: generations identify their own drug's measured truth at 0.75-0.83 top-1 (chance 0.04) in every arm, with no
  reliable difference among single cell, pooled, bulk and d500; the wrong-drug confusion is largely aligned with
  real similarity of measured responses and weakly with annotated mechanism class. It does not show which genes or
  biology the model uses, and it does not show correctness beyond the sign of measured log2FC at 5 uM in A549.

## Limits

One cell line (A549), one model (cellgemma-e4b, one sampling configuration), mRNA differential expression only (not viability,
protein or clinical effect), 24 drugs (bootstrap over 24 drugs is coarse; identification top-1 resolution is 1/24 = 0.042),
reps not resampled, many unplanned and uncorrected comparisons (any single interval just excluding 0 should be treated as
suggestive). The natural-EOS subsets are small and unevenly spread across drugs and arms. Column-centring and "minusG"
are post hoc corrections for truth-column difficulty; they change top-1 by up to 0.25, so identification accuracy is
somewhat scoring-dependent (raw 0.75-0.79, colcentred 0.79-0.83, minusG 0.50-0.58). The 'mechanism class' labels are
the panel's coarse annotations. Truth similarity uses the genes common to all 24 truth tables.
