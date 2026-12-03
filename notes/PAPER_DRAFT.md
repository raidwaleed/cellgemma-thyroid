# PAPER DRAFT (private; not for release, posting or submission without Raidh's explicit approval)

Drafted 3 Dec 2026 (WITA, UTC+8) by an AI assistant (Claude Code) for Raidh Shaaz Waleed.
Structure follows `notes/PAPER_OUTLINE.md`. **Sections 3 (Methods) and 4 (Results) are drafted here as prose; sections 1, 2,
5 and 6 are still outline-only in that file.** Every number below is copied from a committed file, named in the margin
comments at the end of each subsection. No value in this draft was written from memory, and nothing has been rounded in a
direction that favours any conclusion.

Two things must survive every edit of this draft:
1. The 142-drug run was decided **after** the 46-drug (tier A) null was known. Said plainly in 3.6 and 4.1.
2. The paper makes **no** treatment, clinical or patient claim. Said plainly in section 8 of the outline, and in 3.1 and 5.

---

## 3. Methods

### 3.1 Scope and what is being tested

We ask one question: does a summary of CellGemma's *predicted* transcriptional response to a drug carry information about
how sensitive a thyroid cancer cell line is to that drug, as measured in GDSC? CellGemma was not trained or validated to
predict viability; in its own technical report, GDSC and PRISM are used only as a toxicity filter in a target screen. This
is therefore an external test of a model outside the task it was built for, pre-registered before any drug-response value
for these lines was opened.

The study is a computational comparison of model predictions with an existing public drug-sensitivity database, performed
on established laboratory cell lines. No patients, patient samples, or clinical data are involved, and no wet-lab
experiment was performed. Nothing here is a statement about treating any disease in any person.

### 3.2 Cell lines

Thirteen thyroid cancer cell lines were used: 8305C, 8505C, ASH-3, B-CPAP, BHT-101, CAL-62, FTC-133, HTC-C3, IHH-4, ML-1,
RO82-W-1, TT and TT2609-C02. They are the lines present in both GDSC release 8.5 (with fitted dose-response curves) and
DepMap 26Q3 (with default expression), matched by `SANGER_MODEL_ID`. Fifteen thyroid lines met the GDSC criterion; K5 and
KMH-2 were dropped because they have no DepMap 26Q3 expression profile, which the model prompt requires. By DepMap
OncotreeSubtype the final panel is six anaplastic (8305C, 8505C, ASH-3, BHT-101, CAL-62, HTC-C3), four follicular
(FTC-133, ML-1, RO82-W-1, TT2609-C02), one medullary (TT), one papillary (IHH-4) and one poorly differentiated (B-CPAP).

Thirteen is close to the ceiling the field offers rather than a sampling choice: authentication work on thyroid lines found
that of 40 lines then in circulation only 23 were unique and several were not of thyroid origin, so the pool of
authenticated lines carried in large pharmacogenomic screens is small. This is a hard limit on the per-drug power of the
secondary analysis (section 3.5) and is stated again in the limitations.

*Sources: `notes/PREREGISTRATION.md` §2; `data/processed/depmap_26q3_thyroid_gdsc_overlap.csv`; Schweppe et al. 2008 (line
authentication), via `notes/LITERATURE.md` B4 — abstract read, full text to be checked before this is submitted anywhere.*

### 3.3 Model, prompts and generation

We used `google/cellgemma-e4b` (a Gemma 4 E4B fine-tune, 7.73 B parameters) at pinned revision
`6212145e0131d3744171739ea5232afc6aaa7c76`, in native bf16. Prompts follow the published model-card template exactly,
including the turn wrapper and `add_special_tokens=False`, and were built by the same string construction as the official
demo Space: a preamble, then drug name, SMILES and concentration, then the Source expression list, then the Mean Global
prediction. No cell-line name, drug description or mechanism field is included, matching the Space and the model's
field-dropout training.

The Source list is the top 1,000 expressed genes of the line (DepMap log2(TPM+1) converted to TPM, renormalised over the
19,720-gene tahoe decoder universe to Tahoe's target depth of 1,543, then log1p), and the Mean Global prediction is
`max(0, control + tahoe mean_delta_global)` truncated to its top 1,000 genes. The tahoe global shift was chosen because
Tahoe contains no thyroid line, which puts every line here in the model's documented "unseen cell line" regime, and because
its gene universe covers 18,937 DepMap protein-coding genes; the alternatives are on incompatible scales. This is a known
input distribution shift — bulk RNA-seq rescaled to a single-cell depth, not pseudobulked single-cell data — and is
declared as threat 1.

Concentration was fixed at 5 µM for every drug, the top dose in Tahoe, chosen deliberately *not* to track each drug's GDSC
concentration window so that potency could not leak into the prompt. Decoding used the model's own generation defaults
(`do_sample=True`, temperature 0.7, top-k 64, top-p 0.95) with `max_new_tokens=1024`, three independent generations per
condition (R = 3) with seeds derived from (20261202, line, drug, dose, replicate). The 1,024-token cap was a compute
decision; because the model emits its gene list in descending order of absolute predicted shift, truncation removes the
weakest genes, and the truncated fraction is reported in the results. One DMSO prompt per line was generated as a negative
control and used only in diagnostics.

*Sources: `notes/PREREGISTRATION.md` §2, §2.1; `results/tierA_runpod/run_state.json`, `results/rest_gdsc2_runpod/run_state.json`.*

### 3.4 The frozen score

The generated text is parsed into signed gene tokens; duplicates are dropped keeping first occurrence, order is preserved,
and `U` and `D` are the first K = 100 up and down genes. A generation is scored only if it yields at least 20 up and 20
down genes. Gene sets were frozen before any generation, intersected with the tahoe universe and made disjoint:
DEATH_STRESS = Hallmark P53_PATHWAY ∪ APOPTOSIS (305 genes); PROLIF_HALLMARK = Hallmark E2F_TARGETS ∪ G2M_CHECKPOINT (310
genes); PROLIF_WHITFIELD = four Whitfield cell-cycle sets from MSigDB c2.cgp (573 genes), of which 110 overlap the Hallmark
proliferation set.

With frac(L, S) = |L ∩ S| / |L|, the primary score is

    CD = frac(U, DEATH_STRESS) − frac(D, DEATH_STRESS)
    P  = frac(D, PROLIF_HALLMARK) − frac(U, PROLIF_HALLMARK)
    S1 = CD + P        (range −2 to +2; higher = more predicted death/stress up and proliferation down)

Taking a difference within each gene set cancels its base rate. Two secondary scores were pre-registered: S1_alt, which
replaces the Hallmark proliferation set with the Whitfield set, and S_len, the number of signed genes generated, as a
response-strength proxy (censored by the token cap). Per condition the score is the mean over available replicates, and the
replicate standard deviation is retained. The expected direction under the hypothesis is **negative**: higher S1 should
accompany lower AUC.

The scoring script was hashed and frozen before any model output existed
(`sha256 3a7e336b…9c05` for `scripts/score_cellgemma_outputs.py`), and S1 is a *chosen* summary of the prediction, not a
property of the model — a point the discussion returns to.

*Source: `notes/PREREGISTRATION.md` §3, §8; `data/genesets/preregistered_genesets_frozen.json`.*

### 3.5 Outcome, primary test and mandatory baseline

Drug response comes from `GDSC2_fitted_dose_response_27Oct23.csv` (release 8.5; the file we used hashes to
`sha256 73d96883…96ab1b4`). The primary outcome is **AUC**, which is bounded on [0, 1] and involves no extrapolation beyond
the tested concentrations; LN_IC50 is secondary with the same sign convention, and Z_SCORE is unused. Lower means more
sensitive. The pre-registered drug panel contains 158 drugs, of which **142 are GDSC2**; the 16 GDSC1-only drugs are
reported descriptively and never pooled, because GDSC1 and GDSC2 are different screens.

*Primary endpoint.* For each line *l*, the Spearman correlation ρ_l between S1 and AUC across the 142 GDSC2 panel drugs
with both values available. The statistic is T = mean of ρ_l over the 13 lines. The null distribution is generated by
permuting drug labels — one permutation applied to all 13 lines simultaneously, since lines are not independent and the
drug is the unit of randomisation — with 10,000 draws (seed 20261203), and p is one-sided, P(T_perm ≤ T_obs). The
pre-registered success rule requires **all three** of: T_obs < 0, p < 0.05, and ρ_l < 0 in at least 9 of 13 lines. A mean ρ
of −0.30 or stronger was declared "practically notable" in advance; that threshold is a convention, not a derivation.

*Mandatory baseline.* Because across-drug ranking is dominated by how potent a drug is in general, the pre-registration
required a baseline, B1: each drug's mean AUC across all non-thyroid GDSC2 lines. We report ρ(B1, AUC) per line and the
partial Spearman correlation of S1 with AUC controlling for B1. B1 uses no thyroid data and no model output.

*Secondaries.* Secondary 1 tests the line × drug interaction: within each drug, both S1 and AUC are centred by each line's
mean across drugs, ρ_d is computed across the 13 lines (requiring at least 8 usable lines), and the statistic is the median
ρ_d with a within-drug line-label permutation null. B1 is constant within a drug, so this test is immune to the potency
baseline — but with n = 13 it needs |ρ| above roughly 0.55 to reach significance, so individual ρ_d values are descriptive
only. Secondary 2 repeats the primary test with S1_alt and with S_len. The three secondary p-values are Holm-adjusted and
labelled exploratory. There is exactly one confirmatory test: the primary endpoint. Robustness variants and all
diagnostics are descriptive, with no p-values attached.

*Source: `notes/PREREGISTRATION.md` §4; `scripts/step4_compare_gdsc.py`.*

### 3.6 Pre-registration, blinding and deviations

The pre-registration (`notes/PREREGISTRATION.md`, frozen at `sha256 5c606fa6…f04`) was written before CellGemma had been
run on any thyroid prompt, and records what had been seen: for the 13 lines, only dataset, model ID, drug ID, drug name,
putative target, pathway name and the concentration bounds were ever loaded — no LN_IC50, AUC, Z_SCORE or RMSE. Drug
response for these lines was opened for the first time at step 4, after the scores were computed and hashed. Deviations
were recorded by appending to a separate file, `notes/STEP4_DEVIATIONS.md`, never by editing the frozen text.

One deviation matters enough to state in the main text rather than a supplement. The pre-registration names all 142 GDSC2
drugs for the primary test, but only tier A — the 46 GDSC2 drugs with run order ≤ 50 — had been generated when step 4 was
first run, and that analysis returned a null (section 4.1). The remaining 96 GDSC2 drugs were then generated, and the
pre-registered analysis was repeated on the full 142. **That decision was made after the tier-A null was known.** Nothing
else changed: the same prompts, concentration, decoding settings, seed scheme and replicate count; the same frozen scorer
and gene sets; the same GDSC2 file, by hash; the same tests and the same success rule. Because the drug set, the score and
the test were all fixed in advance, the extension could not be tuned toward an outcome — but a reader is entitled to know
the order of events, and both analyses are reported side by side rather than one replacing the other. The 12 remaining
GDSC1-only drugs were never generated; they are descriptive-only in the pre-registration.

*Source: `notes/STEP4_DEVIATIONS.md` items 1, 7–9; `results/step4_full142/ANALYSIS.md`.*

### 3.7 Reproducibility

All pre-registered artefacts carry SHA-256 hashes recorded at signing (`notes/PREREGISTRATION.md` §8). The operative
manifest, covering the pre-registration, the scorer, the gene sets, the drug panel, the run script and the run bundle,
verifies unchanged at every step. One entry in the broader section-8 list does not: a prose file describing how the drug
panel was selected (`data/panel/DRUG_PANEL_README.md`) differs from its recorded hash, having done so already in the
repository's first commit; the panel file itself and every input, score and test artefact match. This is documented in
`notes/STEP4_DEVIATIONS.md` item 10 and affects no result. Re-running the frozen scorer reproduces the committed
per-condition score table exactly.
The public GDSC2 file we converted from the published spreadsheet hashes identically in the original and extension
analyses. The generation runs are recorded in `results/tierA_runpod/run_state.json` and
`results/rest_gdsc2_runpod/run_state.json`, including hardware, library versions, per-shard output hashes, completeness
checks and measured cost; the extension ran on two A100-SXM4-80GB GPUs for $4.37. The combined raw output CSV is not
committed because it is rebuildable from the shards (`sha256 12b992d7…916c`), and the exact commands to rebuild every
number are in `results/step4_full142/ANALYSIS.md`.

---

## 4. Results

### 4.1 The primary test is null

Across the full pre-registered set of 142 GDSC2 drugs and 13 lines, the mean per-line Spearman correlation between S1 and
AUC is **T = −0.013**, with a one-sided permutation p of **0.399** and ρ_l < 0 in **8 of 13** lines. The pre-registered
success rule required T < 0, p < 0.05 and at least 9 of 13 lines negative: the sign is as hypothesised, the other two
conditions are not met, and H1 is not supported.

The earlier tier-A analysis, on 46 GDSC2 drugs, gave T = +0.032, p = 0.645, 7 of 13 lines negative. Tripling the drug set
moved the point estimate from +0.03 to −0.01 — that is, it stayed at zero — while tightening the test: the permutation
null standard deviation of T fell from 0.085 to 0.047. At that width, T would have had to reach roughly −0.08 to clear
p < 0.05; the observed −0.013 is nowhere near it. This is a null result with reasonable precision at the panel level, not
an underpowered shrug, and the tier-A estimate being on the wrong side of zero is what noise at a null looks like when the
drug set is a third the size.

Per line, the correlations are 8305C +0.18, ML-1 +0.16, RO82-W-1 +0.07, FTC-133 +0.06, HTC-C3 +0.02, CAL-62 −0.01, ASH-3
−0.02, TT2609-C02 −0.06, BHT-101 −0.08, B-CPAP −0.10, TT −0.10, 8505C −0.12, IHH-4 −0.17. Two of the thirteen 95%
bootstrap intervals exclude zero, one in each direction: 8305C at +0.18 (0.02, 0.32), the opposite of the hypothesised
direction, and IHH-4 at −0.17 (−0.33, −0.01), in the hypothesised direction. With thirteen lines and no multiplicity
correction, one interval each way is what scatter around zero produces; neither is treated as a finding.

Of the 1,846 line × drug pairs, 1,798 had both a scorable S1 and a GDSC2 curve; drops were handled pairwise within each
line, and the lines with the fewest usable drugs were TT (115) and ML-1 (128).

*Source: `results/step4_full142/step4_summary.json`, `step4_results_tests.csv`, `step4_results_per_line.csv`;
`results/step4_comparison/step4_summary.json` for tier A.*

### 4.2 A potency baseline explains the variance that S1 does not

The mandatory baseline is strong. Each drug's mean AUC across non-thyroid GDSC2 lines correlates with its AUC in these
thyroid lines at a mean per-line Spearman of **+0.79** (range +0.63 for TT to +0.86 for CAL-62) — knowing how potent a drug
is in other cancers predicts thyroid response well, using no thyroid data and no model at all. Against that, the partial
Spearman correlation of S1 with AUC controlling for B1 is **+0.018**: S1 adds nothing to the baseline, and what little it
has is on the wrong side of zero. Per line the partials run from −0.11 (TT) to +0.14 (ML-1), again scattered around zero.

This is the result in one sentence: in this setting the model's predicted response summary carries no information about
drug sensitivity beyond general drug potency, which a one-line baseline already supplies.

*Source: `results/step4_full142/step4_results_per_line.csv`, `step4_summary.json`.*

### 4.3 The model is not ignoring the drug

A null could mean the model emitted the same answer regardless of the drug, which would make the test about our prompting
rather than about the model. The pre-registered diagnostics rule that out. Partitioning the variance of per-condition S1
gives R² = 0.383 for cell line alone, R² = 0.269 for drug alone and R² = 0.654 for both, leaving 0.346 residual across
1,891 conditions: drug identity accounts for a substantial share of the score. The mean pairwise Jaccard overlap of the
top-100 up-regulated gene lists across drugs within a line is 0.027, so different drugs produce largely different gene
lists, against a within-condition replicate overlap of 0.23 in the extension run. Output quality is comparable across the
two runs: 96.0% of generations were scorable overall (96.4% in the extension, 95.1% in tier A), and 94.4% hit the
1,024-token cap (94.3% and 94.6%), with a mean of 249 up and 221 down genes per generation in the extension. Median
replicate SD of S1 is 0.053 against a mean S1 of 0.109 (SD 0.171), and generation-level variance within a condition
accounts for 0.355 of total S1 variance — the score is noisy at R = 3, but not degenerate.

So the model responds to the drug, produces drug-specific gene lists, and yields a score with real between-drug spread.
The failure is in the mapping from that score to viability, not in the model producing nothing.

*Source: `results/step4_full142/step4_summary.json` (`diagnostics`); `results/rest_gdsc2_runpod/merge_report.json`;
`results/tierA_runpod/merge_report.json`.*

### 4.4 Secondary tests and robustness variants are all near zero

Secondary 1, the within-drug line-centred test that removes drug main effects and is therefore immune to the potency
baseline, gives a median ρ_d of **+0.014** across 142 drugs (p = 0.66). Secondary 2 with S1_alt, the Whitfield-based
proliferation variant, gives **+0.008** (p = 0.57); with S_len, the list-length proxy, **+0.137** (p = 0.9998, i.e. firmly
on the wrong side). After Holm adjustment all three secondary p-values are 1.0.

The pre-registered robustness variants, all descriptive with no tests attached, are: LN_IC50 instead of AUC, −0.022; only
the 105 drugs whose GDSC top dose is at least 5 µM on every line, −0.054; a single replicate instead of three, −0.019;
dropping the 320 early-EOS generations (exploratory), −0.010; Pearson instead of Spearman (exploratory), −0.025; and by
training-exposure stratum, +0.038 for the 50 single-cell-seen drugs, −0.057 for the 52 L1000-only drugs and +0.007 for the
39 unseen drugs. An exploratory drug-level analysis (mean S1 against mean AUC over 142 drugs) gives +0.010. None of these
changes the conclusion. The most negative variant is the dose-window subset at −0.054, which is the direction the declared
dose-mismatch threat predicts, but it is small, untested and chosen from a list, so it is a hypothesis for a future
pre-registration rather than a result here.

*Source: `results/step4_full142/step4_results_tests.csv`, `step4_summary.json`.*

### 4.5 Disagreement flags are at chance, with one recurrent drug

The pre-registered step-5 flags mark drug–line pairs where the model's percentile rank and GDSC's disagree sharply
(model-over: model ≥ 0.80, GDSC ≤ 0.20; model-under: the inverse). Before the replicate-stability filter there are 64
model-over and 75 model-under pairs out of 1,798. Chance alone predicts about 72 per direction (0.04 × 1,798), so the
overall number of mismatches is exactly what two unrelated scores would produce — consistent with section 4.1 and worth
stating, since a raw count of 139 "disagreements" would otherwise look like a finding. After the stability filter 23 over
and 49 under remain, against a median replicate-SD threshold of 0.054.

At drug level, **one drug of 142 meets the pre-registered F2 rule** (same direction in at least 8 of 13 lines): Epirubicin,
model-under, in 8 lines (it was 7 of 13 in tier A, below the threshold). Two mechanisms are plausible and neither is
tested here: the model places death and stress genes in the *down* list for anthracyclines, so a cytotoxic drug scores
low; and the 5 µM prompt is far above Epirubicin's GDSC concentration window, so the model is asked about a dose the assay
never used. One flagged drug under a rule with no multiplicity control is a lead, not a result. The next most recurrent are
Staurosporine (model-under, 6 lines), A-366 (model-over, 4), AZD7762 (model-under, 4), and Dinaciclib and SCH772984
(model-under, 3 each). 188 pairs met the within-drug rank-gap flag F3.

An exploratory grouping by mechanism repeats the tier-A pattern: the 13 chemotherapy / DNA-replication drugs are rated far
less lethal by the model than GDSC shows (mean percentile gap −0.23), with MAPK (−0.13) and PI3K/AKT/mTOR (−0.10) also
under-rated, while "other mechanisms" (+0.18), other kinase inhibitors (+0.14) and epigenetic drugs (+0.10) are
over-rated. This is consistent with S1 being dominated by its proliferation component, which a cytostatic drug can drive
hard without killing anything, while a classical cytotoxic kills without necessarily producing a tidy
"proliferation-down" transcriptional signature at 24 h. That reading is literature-motivated, not tested by our data.

*Source: `results/step4_full142/step4_summary.json` (`step5`), `step5_F2_drug_counts.csv`,
`EXPLORATORY_drug_class_gap.csv`.*

---

## Still to write
- §1 Abstract (write last), §2 Introduction, §5 Discussion, §6 Limitations, §7 Data and code availability, §8 the
  "does NOT claim" box — all outlined in `notes/PAPER_OUTLINE.md`.
- Paper-quality figures. The analysis plots exist (`bar_rho_per_line_CI.png`, `scatter_S1_vs_AUC_per_line.png`) but have
  not been redrawn for a manuscript.
- **Before any of this is submitted anywhere:** read the full text of every cited paper. `notes/LITERATURE.md` records
  abstract-level checks only, and says so.
- Open decisions that are Raidh's alone: whether to write this up at all, venue and timing, authorship and affiliation,
  licence, and whether to release the full prediction dataset.
