# Literature notes and citation check (EXPLORATORY background, not part of the preregistered analysis)

Written 3 Dec 2026 (WITA, UTC+8) by an AI assistant (Claude Code) for Raidh. Searches: Consensus, SciSpace; every
reference below was checked against OpenAlex (research-desk reference lookup) and its DOI recorded.
**Important limit:** I read only titles and abstracts, not full texts. Each "what it says" line is a summary of the abstract.
Before citing any of these in a paper, read the full paper and confirm the claim.

## Part A. Citations already in `notes/PREREGISTRATION.md` (file not edited; it is frozen)
| Reference as written in the prereg | Status | DOI | Note |
|---|---|---|---|
| Liberzon et al. 2015, *Cell Systems* 1:417-425 (Hallmark) | verified | 10.1016/j.cels.2015.12.004 | DOI in prereg matches |
| Subramanian et al. 2005, *PNAS* 102:15545-15550 (GSEA/MSigDB) | verified | 10.1073/pnas.0506580102 | |
| Whitfield et al. 2002, *Mol Biol Cell* 13:1977-2000 (cell-cycle genes) | verified | 10.1091/mbc.02-02-0030 | |
| Srivatsan et al. 2020, *Science* (sci-Plex) | verified | 10.1126/science.aax6234 | OpenAlex lists 2019 (online date, Dec 2019); the print issue is 2020. Either year is defensible; use the journal's citation. |
| Subramanian et al. 2017, *Cell* (L1000) | verified | 10.1016/j.cell.2017.10.049 | |
| CellGemma preprint and model card (URLs) | not checkable in OpenAlex | — | Technical report hosted by Google DeepMind; a copy is in `notes/cellgemma/`. Cite by URL and access date. |

No wrong or invented citations were found.

## Part B. Related work relevant to the step-4 result
### B1. Simple baselines match or beat "virtual cell" / foundation models
1. Ahlmann-Eltze, Huber, Anders 2025, *Nature Methods*, "Deep-learning-based gene perturbation effect prediction does not yet
   outperform simple linear baselines". doi:10.1038/s41592-025-02772-6. Abstract: five foundation models and two other deep
   models did not beat deliberately simple baselines at predicting transcriptome changes after genetic perturbations.
2. Miller et al. 2026, *Nature Biotechnology*, "Deep learning perturbation models can outperform baselines on calibrated metrics".
   doi:10.1038/s41587-026-03307-w. **Counterpoint:** abstract argues many of those negative results come from poorly calibrated
   metrics. Worth citing for balance.
3. Vollenweider & Bühlmann 2026, "Signal, Bounds, and Baselines: Principles for Evaluating Virtual Cell Perturbation Models"
   (preprint). doi:10.64898/2026.04.20.719650. Evaluation principles, including interpretable linear baselines.

*Relevance:* our result fits this pattern, with a twist. Those papers test whether the predicted **expression** is right; we test
whether a summary of it tracks **viability**. Our B1 baseline (drug's pan-cancer mean AUC) is the drug-response analogue.

### B2. Drug-response prediction: a "mean drug effect" baseline is hard to beat
4. Bernett et al. 2026, *Nature Communications*, "Critical evaluation of drug response prediction models with DrEval".
   doi:10.1038/s41467-026-72903-w. Abstract: deep learning models barely beat a naive model predicting only the mean drug and
   cell-line effects.
   *Relevance:* directly supports why the prereg made B1 mandatory and why ρ(B1, AUC) ≈ 0.78 is the expected ceiling-setter.
   Also supports reporting Secondary 1 (within-drug, line-centred), which removes the drug-mean effect.

### B3. Linking transcriptional responses to viability (closest prior work to our question)
5. Szalai et al. 2019, *Nucleic Acids Research*, "Signatures of cell death and proliferation in perturbation transcriptomics
   data—from confounding factor to effective prediction". doi:10.1093/nar/gkz805. Abstract: linked L1000 signatures to CTRP/Achilles
   viability (>90,000 pairs); a viability signature is a major factor in perturbation signatures and can predict viability.
   *Relevance:* shows **measured** signatures do carry viability information. So our null is about CellGemma's *predicted*
   signatures (and/or our S1 summary), not proof that transcription and viability are unrelated. Key paper for the discussion.
6. Jones, Tsherniak, McFarland et al. 2020, bioRxiv preprint, "Post-perturbational transcriptional signatures of cancer cell line
   vulnerabilities". doi:10.1101/2020.03.04.976217. Abstract: post-perturbation expression signatures can infer long-term
   viability. (Check whether a peer-reviewed version exists before citing.)
7. Niepel et al. 2017, *Nature Communications*, "Common and cell-type specific responses to anti-cancer drugs revealed by high
   throughput transcript profiling". doi:10.1038/s41467-017-01383-w. L1000 profiles across dose and time alongside cytostasis vs
   death phenotypes.
   *Relevance:* supports our Palbociclib/CDK4/6 observation: a drug can cause strong "proliferation down" transcription (growth
   arrest) without much killing.
8. Hafner et al. 2016, *Nature Methods*, "Growth rate inhibition metrics correct for confounders in measuring sensitivity to cancer
   drugs". doi:10.1038/nmeth.3853 (found by title in OpenAlex). AUC/IC50 are confounded by how fast a line divides.
   *Relevance:* a declared-threat candidate for the write-up: GDSC AUC mixes cytostatic and cytotoxic effects and division rate,
   which is part of why a proliferation-heavy S1 may not map onto AUC. Not testable with our data without growth rates.

### B4. Thyroid cell lines
9. Schweppe et al. 2008, *J Clin Endocrinol Metab*. doi:10.1210/jc.2008-1102. STR/SNP profiling of 40 "thyroid" lines: only 23
   unique; several were non-thyroid. Abstract lists as **unique**: BCPAP, TT2609-C02, FTC133, ML1, 8505C, Cal-62, BHT101 (among
   others). WRO82-1 is listed; our RO82-W-1 is likely the same line, but **check this** (names differ).
10. Landa et al. 2019, *Clinical Cancer Research*, "Comprehensive Genetic Characterization of Human Thyroid Cancer Cell Lines: A
    Validated Panel for Preclinical Studies". doi:10.1158/1078-0432.ccr-18-2953. 60 authenticated lines; TP53 mutated in 71%,
    TERT promoter 83%; BRAF-V600E vs RAS status shapes MAPK output and **correlated with MEK-inhibitor sensitivity**.
    *Relevance:* (a) the standard source for line authentication/mutation status in the methods; (b) supports annotating our lines
    with BRAF/RAS/TP53 status for the Refametinib and Nutlin-3a step-5 hypotheses (EXPLORATORY).

### B5. GDSC data papers (for the methods section)
11. Yang et al., *Nucleic Acids Research* (database issue), "Genomics of Drug Sensitivity in Cancer (GDSC)". doi:10.1093/nar/gks1111.
    OpenAlex says 2012 (online); usually cited as 2013, 41(D1). Use the journal's citation.
12. Iorio et al. 2016, *Cell*, "A Landscape of Pharmacogenomic Interactions in Cancer". doi:10.1016/j.cell.2016.06.017.

## What this suggests (opinions, not findings)
- The null result is **consistent with the field**: simple baselines often match complex models (B1, B2). That makes a short
  negative-result paper easier to position, citing Miller et al. 2026 for balance.
- The most useful framing for the discussion: measured signatures do predict viability (Szalai 2019), so the gap is between
  CellGemma's predicted response (or our S1 summary) and viability. Growth arrest vs death (Niepel 2017; Hafner 2016) is a concrete,
  literature-backed reason why a proliferation-dominated S1 could fail against a 72 h AUC.
- Possible next EXPLORATORY step: annotate the 13 lines with BRAF/RAS/TP53 status (Landa 2019 or DepMap), clearly labelled.

---

## Addendum — Full-Text Verifications Completed (4 Dec 2026, ~21:29 WITA)
The following open-access full texts were read directly (methods + results) to confirm exact citations and claims for manuscript drafting:

1. **Bernett, Iversen, Picciani, Wilhelm, Baum & List 2026**, *Nature Communications* 17:4238 (`doi:10.1038/s41467-026-72903-w`, `PMC13168506`) — **FULL TEXT READ.**
   - Confirms DrEval's four splits: LPO (random pairs), LCO (leave-cell-line-out), LTO (leave-tissue-out — our thyroid setting), and LDO (leave-drug-out).
   - Table 1 (CTRPv2 LPO): `Drug Mean` alone explains **R² = 0.675 ± 0.002**, and `Drug + Cell Line Effects` explains **R² = 0.736 ± 0.002**. Highlights Simpson's paradox in global/per-line metrics and recommends subtracting mean drug effects (matching our mandatory `B1` baseline, partial Spearman `| B1`, and within-drug Secondary 1).
   - In LDO, no tested model significantly outperformed the naive mean-effects predictor (Friedman p = 0.742).
2. **Szalai, Subramanian, Holland, Alföldi, Puskás & Saez-Rodriguez 2019**, *Nucleic Acids Research* 47(19):10010–10026 (`doi:10.1093/nar/gkz805`) — **FULL TEXT READ.**
   - Crucial methods detail not in abstract: linked L1000 978 landmark genes to CTRP **point-in-time percent viability matched strictly by concentration (`|Δlog10(conc)| < 0.2`, ~1.5-fold)** (18,748 pairs; 332 drugs × 48 lines) and Achilles shRNA (77,230 pairs), using L2-regularized linear regression (Ridge, `α = 1.0`).
   - Within CTRP-L1000-24h random 50/50 split: Pearson r = **0.62** (vs standard cell+drug+conc ID model r = **0.66**); cross-dataset Achilles → CTRP r = **0.33**, CTRP → Achilles r = **0.19**.
   - TF/pathway enrichment of the viability signature identified activated **TP53/FOXO3** and inactivated **E2F1/FOXM1/MYC** — directly justifying why our pre-registered `S1` (Hallmark p53+Apoptosis − E2F/G2M) was biologically motivated ex ante.
3. **Hafner, Niepel, Chung & Sorger 2016**, *Nature Methods* 13(6):521–527 (`doi:10.1038/nmeth.3853`, `PMC4887336`) — **FULL TEXT READ.**
   - Demonstrates theoretically and experimentally (hTERT RPE-1 + BRAF^V600E, MCF 10A + EGF, Heiser breast-cancer panel) that conventional endpoint IC50, Emax, and AUC are strongly confounded by cell division number over a 72 h assay (e.g., cell-cycle inhibitor IC50 vs division rate r = −0.54, p < 10⁻⁶⁶), whereas normalized growth-rate inhibition (`GR50`, `GRmax`, `GRAOC`) separates cytostasis (`GR = 0`) from cell killing (`GR < 0`).
4. **Huang 2026**, arXiv:2611.01604v1 (`doi:10.48550/arXiv.2611.01604`, submitted 1 Nov 2026) — **ABSTRACT & KEY SECTIONS READ.**
   - Shows pooled cell lines sharing a well in Tahoe-100M share a non-reproducible well component (~35%, 95% CI 22–58%, across 9 replicated compounds), inflating cell-line-holdout evaluations (22–43% score drop when predicting from a replicate well). Recommends treating the well as the experimental unit — directly motivating Leave-Drug-Out (LDO) and 2D block CV (holding out entire wells) in our exploratory Tahoe-100M × GDSC2 ceiling analysis.
5. **Additional peer-reviewed reference verified (full-text search):** **McFarland et al. 2020**, *Nature Communications* (`PMC7453022`, MIX-Seq: multiplexed scRNA-seq drug response profiling predicting long-term viability). Note: **Jones, Tsherniak & McFarland 2020** (`doi:10.1101/2020.03.04.976217`) remains a bioRxiv preprint (still verify before citing in peer-reviewed submission).
6. **Ahlmann-Eltze, Huber & Anders 2025**, *Nature Methods* 22(8):1657–1661 (`doi:10.1038/s41592-025-02772-6`, `PMC12328236`) — **FULL TEXT READ.**
   - Benchmarked five single-cell foundation models (scGPT, scFoundation, scBERT, Geneformer, UCE) plus GEARS and CPA on Norman double-perturbation and Replogle/Adamson single-perturbation screens; none consistently outperformed simple additive or PCA-linear baselines. Notes that several models predict near-constant perturbations across inputs (something we explicitly tested and ruled out for CellGemma via variance partitioning and between-drug Jaccard = 0.027).
7. **Thyroid line identity check (`RO82-W-1` vs `WRO82-1`) and Landa et al. 2019**:
   - Cellosaurus (`CVCL_0582`, WRO) lists `RO82-W-1` (ECACC 92030502) and `WRO82-1` as synonyms, though later STR work (`PMC7475022`) noted STR differences between Sigma/ECACC `RO82-W-1` (wild-type BRAF V600) and `WRO82-1`. Keep the exact Sanger/DepMap identifiers (`RO82-W-1`, `ACH-001384`, `SIDM00218`, `CVCL_0582`) in the Methods rather than conflating the two names.
   - **Landa et al. 2019**, *Clin Cancer Res* 25(10):3141–3151 (`doi:10.1158/1078-0432.CCR-18-2953`, `PMC6522280`): full citation confirmed; 60 authenticated thyroid lines, 94% cluster distinctly, TERT promoter 83%, TP53 71%.



