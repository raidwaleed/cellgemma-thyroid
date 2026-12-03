# PAPER OUTLINE (private draft, not for release without Raidh's approval)
Drafted 3 Dec 2026 (WITA). Status: outline only. Numbers are copied from `results/step4_full142/step4_summary.json` and
`results/step4_comparison/step4_summary.json`; references are the ones verified in `notes/LITERATURE.md`
(abstract-level only: read full texts before citing).

## Working title
A preregistered external test finds no link between CellGemma-predicted transcriptional responses and drug
sensitivity in 13 thyroid cancer cell lines

## Format
Short negative-result paper / research note, ~6–8 pages + supplement. Target: bioRxiv preprint first (decision Raidh's).

## 1. Abstract (~200 words, fill last)
Question; design (13 lines x 142 GDSC2 drugs, 5 uM, R=3, frozen score S1); primary result (T = -0.013, p = 0.399,
8/13 lines; success rule not met); baseline B1 rho 0.79, partial S1|B1 +0.018; conclusion (S1 carries no information
beyond drug potency in this setting); limitations in one sentence.

## 2. Introduction (~0.75 page)
- Virtual-cell / perturbation-response models are proposed for in-silico drug screening.
- Evaluations of these models report that simple baselines often match them (Ahlmann-Eltze 2025; counterpoint
  Miller 2026; principles: Vollenweider & Bühlmann 2026). Drug-response benchmarks show the same for a drug-mean
  baseline (Bernett 2026, DrEval).
- Measured transcriptional signatures do carry viability information (Szalai 2019; Jones 2020 preprint), so it is a fair
  question whether a model's *predicted* signatures do too.
- Thyroid lines: small, authenticated panel available (Schweppe 2008; Landa 2019); not in CellGemma's Tahoe training lines.
- Contribution: a preregistered, fully reproducible external test with a mandatory potency baseline; a clean null.
- State plainly: this is not a treatment or a clinical tool; it is a methods test on lab cell lines.

## 3. Methods (~2 pages)
3.1 Cell lines and data: 13 lines matched GDSC 8.5 <-> DepMap 26Q3 by Sanger model ID; expression handling (prereg 2).
3.2 Model and prompting: google/cellgemma-e4b (pinned revision), model-card template, tahoe Mean Global shift, 5 uM,
    T 0.7, top-k 64, top-p 0.95, 1,024 new tokens, R=3, seed scheme; native bf16 on A100.
3.3 Score: S1 = CD + P (Hallmark sets: Liberzon 2015; Subramanian 2005), K=100, scorability rule; S1_alt (Whitfield 2002); S_len.
3.4 Outcome: GDSC2 AUC (release 8.5) primary, LN_IC50 secondary; lower = more sensitive. GDSC1 drugs descriptive only.
3.5 Primary test: per-line Spearman(S1, AUC), mean T over 13 lines, drug-label permutation (10,000), one-sided;
    success rule T<0 & p<0.05 & >=9/13 lines negative. Mandatory baseline B1 = drug's mean AUC in non-thyroid GDSC2
    lines; partial Spearman S1|B1. Secondaries (S1_alt, S_len, per-drug line-centred) Holm-adjusted.
3.6 Preregistration and deviations: link the frozen prereg and `STEP4_DEVIATIONS.md`; state the 142-drug run was
    completed after the tier-A null (same frozen inputs/score/tests) — be explicit, do not bury it.
3.7 Reproducibility: frozen hashes, public GDSC file hash, scorer, code.

## 4. Results (~2 pages, figures)
4.1 Primary null: T = -0.013, p = 0.399, 8/13 lines negative; tier A was +0.032. Figure: per-line rho with 95% CI.
4.2 Potency baseline dominates: B1 rho 0.79; S1 adds nothing (partial +0.018). Figure: S1 vs AUC per line scatter.
4.3 Model is not ignoring the drug: variance partition, between-drug Jaccard, DMSO vs drug S1 (diagnostics).
4.4 Secondaries and robustness all near zero (table); dose-window subset most negative (-0.054) but untested.
4.5 Disagreement flags (exploratory): only Epirubicin meets F2 (model-under, 8/13); mismatch counts ~ chance.
    Drug-class pattern: chemo/MAPK/PI3K under-rated, other-mechanism/kinase/epigenetic over-rated.

## 5. Discussion (~1 page)
- The null fits the broader pattern (Section 2), with the twist that we test predicted, not measured, signatures.
- Why it may fail here: S1 is proliferation-dominated; growth arrest vs death (Niepel 2017); AUC confounded by division
  rate (Hafner 2016); bulk-vs-single-cell input shift; 24 h transcription vs 72 h viability; fixed 5 uM dose.
- What would be needed to test CellGemma fairly: matched measured signatures for these drugs/lines (we have none).
- Not a claim that CellGemma is wrong about gene expression — only that this summary does not predict viability.

## 6. Limitations (explicit list)
One model, one dose, R=3, 13 lines (low per-drug power); 94% truncation at 1,024 tokens; S1 is one chosen summary;
no wet-lab validation; thyroid line identity by Sanger ID only; GDSC2 only (GDSC1 descriptive).

## 7. Data and code availability
Repo (branch/tag TBD), frozen prereg, raw outputs, scorer. License: UNDECIDED — Raidh must choose before release.

## 8. What this paper does NOT claim (reviewer-facing box)
No treatment, no clinical or patient implication, no claim about any individual drug for thyroid cancer; a methods
result on cell lines only.

## Figures/tables to generate (from committed outputs; not yet made as paper figures)
F1 per-line rho + CI (have `bar_rho_per_line_CI.png`); F2 S1 vs AUC scatter (have `scatter_S1_vs_AUC_per_line.png`);
T1 all tests (have `step4_results_tests.csv`); T2 drug-class gap (have `EXPLORATORY_drug_class_gap.csv`).

## Open decisions for Raidh (do not resolve without him)
1. Whether to write/submit at all. 2. Preprint venue (bioRxiv) and timing. 3. Authorship/affiliation. 4. License.
5. Whether to release the full prediction dataset. Nothing is submitted, posted, or made public without explicit approval.

## Honesty reminders (from CONTEXT.md)
Every number traceable to a committed file; no fabricated results; references checked against full text before citing;
all declared threats kept visible; the "decided after the null" point stated openly.
