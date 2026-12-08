# Prior-art check for the held-out MIX-Seq / platform-sensitivity observations on google/cellgemma-e4b

Date of check: 2026-12-08. Method: web search, page fetches, a paper-search index, and a local text extraction of the model's technical report PDF. Only pages that were actually opened are cited. Quotes are short and copied from the opened page or from the extraction returned for it; where a fetch tool returned an extraction rather than raw text this is marked "(extract)". Self-published community items are unreviewed and are marked as such.

## 0. What the repo files say (numbers copied from the files)

Source: `results/EXPLORATORY_heldout_mixseq/ANALYSIS.md` (PREREG V) and `results/EXPLORATORY_heldout_mixseq_followup/ANALYSIS.md` (PREREG VI). Both are labelled EXPLORATORY, pre-registered, not published, no wet-lab validation. Model: google/cellgemma-e4b rev 6212145e, bf16, T=0.7, top_k=64, top_p=0.95, max 1024 new tokens.

- (a) Held-out lines, trametinib, 62 lines, M1 = sign agreement of top-100 up and down lists (chance 0.50): model 0.677; drug-agnostic prior G 0.509; Tahoe drug mean DM 0.771; model minus DM -0.094 (95% bootstrap -0.116 to -0.073), 55/62 lines negative. In PREREG VI, model at 0.5 uM 0.680 vs nearest-Tahoe-line baseline NN 0.682 (post hoc difference -0.002, bootstrap -0.029 to 0.025). Lowering the prompt dose to 0.05 uM lowers M1 (0.602).
- (b) 17 crossover lines (in both Tahoe and MIX-Seq), Tahoe 0.5 uM truth: Tahoe-style control-pool input 0.986 vs MIX-style input 0.890, difference +0.096 (0.071 to 0.120), 17/17 lines. Against MIX-Seq truth on 4 lines (n = 4): Tahoe-style 0.766 vs MIX-style 0.765.
- (c) Top-100 Jaccard, 17 lines: same line, Tahoe-style vs MIX-style input 0.104; different lines, same input 0.073 (Tahoe-style) and 0.083 (MIX-style); rep-to-rep within one input 0.506 and 0.413.
- Own caveats in the files: training split unpublished; 99.7% (PREREG V) and 95.4% (PREREG VI) of generations hit the 1024-token cap; M1 is sign agreement of lists, not effect size; one drug; unseen-vs-platform effects not separable.

## A. Queries run and URLs opened

### A1. Queries run (search engine or paper index; result lists only, unless a URL below says opened)

1. web: "CellGemma technical report Google perturbation prediction Gemma 4 single-cell arXiv"
2. web: "CellGemma held-out cell lines mean shift baseline independent evaluation"
3. web (extended): "CellGemma OR cellgemma-e4b MIX-Seq OR sci-Plex OR LINCS independent test preprint github"
4. web: Ahlmann-Eltze / Huber / Anders linear baselines Nature Methods
5. web: Csendes foundation cell models post-perturbation RNA-seq BMC Genomics
6. web: Wenteler PertEval-scFM
7. web: Systema perturbation evaluation (Vinas Torne)
8. web: Kedzierska zero-shot evaluation single-cell foundation models
9. web: Kernfeld systematic comparison expression forecasting unseen cell lines
10. web: State (Arc Institute) predicting cellular responses across contexts
11. web: Virtual Cell Challenge 2025 results commentary mean baseline
12. web: Cell2Sentence C2S-Scale perturbation prediction
13. paper index: perturbation prediction, linear baseline, foundation models, mean baseline
14. paper index: unseen cell lines, cross-cell-line perturbation generalisation, benchmark
15. paper index: C2S-Scale, State, Tahoe-x1, zero-shot, batch effects
16. paper index: "CellGemma" (papers after 2026-12-01)
17. paper index (second): LLM cell-sentence perturbation prediction, unseen cell lines, platform shift
Not run: dedicated searches for "MIX-Seq" plus CellGemma on social media / Twitter-X (no tool for it); a search for "Tahoe-x1 unseen cell line" was not run separately.

### A2. URLs opened

Status key: FULL = read in full or the relevant parts in full; EXTRACT = fetched, tool returned a summary/extract of the page; ABSTRACT = abstract-level only; BLOCKED = could not be read; SNIPPET = seen only as a search-result line, not opened.

Model's own sources
| URL | Status |
|---|---|
| https://huggingface.co/google/cellgemma-e4b (model card, including full 32-row benchmark table) | EXTRACT (two fetches, consistent) |
| https://huggingface.co/google/cellgemma-e4b/discussions (index, 29 open + 1 closed) | EXTRACT |
| Discussion threads #1, #5, #9, #10, #17, #19, #23, #24, #25, #26, #27, #28, #29, #30 (all under /discussions/N) | EXTRACT each; the fetch tool summarised and said it could not reproduce threads verbatim. #1 and #17 gave the opening post(s) only. |
| Discussion threads #2, #3, #4 (closed, not listed), #6, #7, #8, #11-#16, #18, #20-#22 | NOT OPENED (titles only; titles concern feature requests, bugs, doc fixes, a showcase) |
| https://gemma.ai/models/cellgemma/model-card/ | EXTRACT |
| https://blog.google/innovation-and-ai/models-and-research/google-deepmind/cellgemma/ | EXTRACT |
| https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf ("Predicting Transcriptional Responses to Diverse Perturbations with CellGemma", dated 2026-12-01) | FULL TEXT. The page fetch tool failed (size limit); the PDF was downloaded and converted locally to text and searched by section. Quotes from it are exact. |
| https://github.com/google-gemma (listed on the model card) | NOT OPENED |
| arXiv / bioRxiv entry for the report | NOT FOUND (search returned none; the report is a hosted PDF, described as a preprint by the blog and as not peer reviewed by one news article) |

Community evaluations of CellGemma (self-published, unreviewed)
| URL | Status |
|---|---|
| https://github.com/cwlachap/cellgemma-ranking-ood (README) | EXTRACT; manuscript (`paper/MANUSCRIPT.md`) NOT OPENED |
| https://github.com/cwlachap/cellgemma-ranking-ood/releases/tag/v0.17 | EXTRACT (no abstract or numbers on the page) |
| https://raw.githubusercontent.com/cwlachap/cellgemma-ranking-ood/main/README.md | EXTRACT |
| https://github.com/ZhaojieC/cellgemma-bench | EXTRACT |
| https://github.com/pranay7863/cellgemma-audit | EXTRACT |
| https://github.com/longswordinhand/cellgemma-audit | EXTRACT |
| https://github.com/raphaelhauser/cellgemma-microglia-eval | EXTRACT |
| https://github.com/LiangClub/cellgemma-repro | EXTRACT |
| https://hackernoon.com/deepminds-cellgemma-runs-on-one-gpu-beats-every-baseline-and-cures-nothing-yet | EXTRACT |
| Zenodo preprint doi 10.5281/zenodo.24943842 (named in HF thread #30) | NOT OPENED |
| marktechpost, pebblous, kingy.ai, tilnote, agentspulse, towardsai coverage | SNIPPET only |
| GitHub API for repo contents | BLOCKED (proxy: "Request path could not be canonicalized") |

Independent literature
| URL | Status |
|---|---|
| https://pmc.ncbi.nlm.nih.gov/articles/PMC12328236/ (Ahlmann-Eltze, Huber, Anders, Nat Methods 2025) | EXTRACT of full text |
| https://pmc.ncbi.nlm.nih.gov/articles/PMC12016270/ (Csendes et al., BMC Genomics 2025) | EXTRACT of full text |
| https://proceedings.mlr.press/v267/wenteler25a.html (PertEval-scFM, ICML 2025) | ABSTRACT page only |
| https://pmc.ncbi.nlm.nih.gov/articles/PMC12007350/ (Kedzierska et al., Genome Biol 2025) | EXTRACT of full text |
| https://cris.huji.ac.il/en/publications/systema-a-framework-for-evaluating-genetic-perturbation-response-/ (Systema, Nat Biotechnol 2026) | ABSTRACT record only |
| https://pubmed.ncbi.nlm.nih.gov/37577640/ (Kernfeld et al.) | BLOCKED (browser-verification page). Only a search-result description was seen: SNIPPET. |
| https://arxiv.org/abs/2604.27646 (VCBench) | FULL (index-generated report, not the PDF itself) |
| https://neurips.cc/virtual/2026/poster/139089 (zero-shot cross-cell-line CRISPRi stress test) | ABSTRACT page |
| paper-index entry "Reference Transfer Sets the Ceiling..." (alphaxiv 2611.vcc-cross-context-transfer-ceiling) | FULL; judged marginal (not cited in B) |
| paper-index entry "Prediction transfer does not imply reliability transfer in single-cell foundation models" (10.64898/2026.10.21.760716) | Only the abstract was read; judged marginal |
| State (Adduri et al.), C2S-Scale (Rizvi et al.), X-Cell, Science Advances benchmark (Li et al.), LLM-guided retrieval (Xiong et al.) | ABSTRACT only via a paper-search result; full texts NOT opened |
| Virtual Cell Challenge wrap-up (arcinstitute.org), GenomeWeb | SNIPPET only |
| Tahoe-x1 preprint (10.1101/2025.10.23.683759) | SNIPPET only |
| MIX-Seq primary paper (McFarland et al.) | NOT searched or opened |

## B. Table of prior work

Grades: **S** = same finding on this model; **C** = same finding class on other models; **R** = related only. One extra label is used because the three grades do not fit some community items: **S-class/other data** = same class of finding on this model but on different data/metric (all self-published, unreviewed).

(a) = below drug-mean / nearest-seen copy on unseen lines; (b) = strong platform/format sensitivity of the same lines; (c) = low overlap of outputs across the two input styles.

### B1. About this model

| Work | What it covers | Key sentence | Anticipates | Grade |
|---|---|---|---|---|
| CellGemma technical report (hosted PDF, 2026-12-01) | The model's own benchmark: 32 held-out settings incl. Tahoe/EmeraldBay/L1000 "unseen cell line" | Abstract: "making CellGemma the only broad-coverage method to surpass the population-mean baseline." Table A.9, Tahoe unseen cell line: CellGemma .734, mean shift (MS) .594, C2S-Scale 27B .213; L1000 unseen cell line .146 vs MS .128. Limitations: "predictions for unseen perturbations and contexts may rely on less informative priors". | (a): **contradicts-in-scope, does not anticipate.** It reports the model beating mean shift on unseen cell lines inside its own datasets. It contains no MIX-Seq or other external dataset (text search for MIX-Seq / McFarland returned nothing). | R |
| Model card and documentation page | Same table; decoders | "Decoders don't transfer across assays with different normalization or sequencing technology" (extract); card says "Continuous expression reconstruction depends on a baseline control profile and a dataset-appropriate ExpressionDecoder." | (b): the developers state a platform/normalization limitation for the continuous decoder. Not tested, not quantified, and concerns the decoder, not the ranked-gene output we score. | R (limitation stated, not measured) |
| Report Section M.2.3 | Split construction | "entire cell lines or primary tissues are withheld to evaluate zero-shot transfer to unobserved cellular backgrounds"; held-out entities are synchronised across the four chemical screens ("Cross-Dataset Holdout Harmonization"). | Bears on our caveat that "seen/held-out" is an assumption: the report describes the method but the card says no manifest is given; HF #1 asks for the manifests and has no answer (see B1 below). | R |
| HF discussion #1 "Can you please share the exact train/test split manifests?" | Split transparency | Opening post (extract): held-out IDs "are not listed in the report or repo" apart from a few anchors; second poster asks the same. No team reply visible. | Supports our statement that the split manifest is unpublished. | R |
| HF #17 "Did you check for test-data leakage during CellGemma's continued pretraining?" | Leakage | One post, no replies visible. | Context for training-overlap uncertainty only. | R |
| HF #10 and #29 (baseline and metric definitions) | Reproducibility of baselines | #10 (extract): the Mean Shift column in the card differs from the report in "19 of 32 rows". #29: asks which Overlap@N and R2 definitions were used. | Our baseline choice (drug mean) is not the report's "Mean Shift", and even the report's own baseline numbers are disputed. Not about unseen lines on external data. | R |
| HF #30 (alex000100, later a Zenodo preprint, not opened) | Evaluation set-up | Extract: removing the turn wrapper, "61 of 112 runs list only '+'"; replicate Jaccard "0.05 without the wrapper vs 0.34 with it"; shipped `mean_delta_global` leads the model by 2.2 points in compound runs (K562). | (b),(c): prompt-format sensitivity of this model (wrapper), and a strong simple baseline matching it, are reported. Different input factor (wrapper) and different data. | S-class/other data (self-published) |
| HF #9 (Apparro, 772+ runs; dsugurtuna/cellgemma-chemistry-bench named, not opened) | Input sensitivity | Extract: Kekule vs aromatic SMILES "shifted Stage-1 predictions for the same molecule" (within-format cosine +0.726 vs cross-format +0.276); reversing drug order in two-drug prompts lowered residual cosine 0.594 to 0.408. | (b),(c): same model is strongly sensitive to input representation. Different factor (drug string, order), not control-cell platform. | S-class/other data (self-published) |
| cwlachap/cellgemma-ranking-ood (README; manuscript not read) | Off-distribution inputs, Tahoe nearest-line screen | Title as given by the README: "CellGemma fails silently: preprocessing convention alone, not cell identity, induces non-termination." Also "nearest-Tahoe-line Kendall tau" screen and L1000 ranking. | (b): the closest item found. A different claim (non-termination driven by how the Source cell is preprocessed) but the same theme (the model reacts to input convention, not to which cell line it is). Our analysis did not use their metric. Numbers and methods unchecked because the manuscript was not opened. | S-class/other data, **needs manuscript check** |
| HF #19 (rhsr) | Fine-tuning on brain Perturb-seq | Extract: "no variant beat a baseline that predicts the average response of other perturbations, and the zero-shot model didn't either." | (a) class on this model: zero-shot below an average-response baseline on non-Tahoe data (genetic perturbations, not drugs). | S-class/other data (self-published) |
| HF #24 (re-cep) | Vitiligo/primary skin and PBMC cohorts | Extract: all four small-molecule decoders "failed to transfer"; JAK-inhibitor AUROC 0.354 to 0.562; CRISPRi decoder AUROC 0.479 on primary CD8+ T cells. | (a) class on this model: poor transfer to a context outside training. Different data, different metric. | S-class/other data (self-published) |
| HF #25, #26, #27, #5, #23, #28 | Mixed audits | #27: adapter below per-cell-type frequency baseline on PBMC (30.0% vs 35.7% top-100 overlap, 7 drugs). #26: model "below the prior itself" on Norman pairs (0.884 DEG score vs additive prior). #28/#9/#23: runs reaching 8192-token limit, greedy collapse to "+" genes, fallback values. | (a) class (model near or below a simple prior on several non-Tahoe tasks) and an important confound for us: non-terminating generations are widely reported. | S-class/other data (self-published) |
| Guo audit (longswordinhand/cellgemma-audit, README) | Pathway discrimination | "Pooled arms fail; tier T1 (pair in fine-tuning corpora) AUROC 0.701 vs T2 0.416." | Related to (a): performance tracks whether the drug-line pair was in fine-tuning data. A seen-vs-unseen pair effect on this model, pre-registered, not peer reviewed. | S-class/other data |
| raphaelhauser microglia eval | Primary microglia | Extract: "Stage 2 reconstructions track each dataset's global mean shift closely"; replicate "mean signed Jaccard 0.124". | (a),(c): mean-shift dominance and low replicate overlap on this model. | S-class/other data |
| LiangClub/cellgemma-repro | Norman, K562 under paper protocol | README (Chinese, as extracted): "r 0.19 vs baseline 0.38 on Norman"; paper magnitude advantage not reproduced. | Independent partial non-replication of the report's benchmark. Not about unseen cell lines or drugs. | R |
| ZhaojieC/cellgemma-bench | Direction benchmark | "Twenty pairs ... cannot rank models yet; a model should beat both the constant and the data-set average." | (a): the same "beat the average" framing. Too small to anticipate our result. | R |
| Hackernoon commentary | Press | "Nobody outside the paper has replicated the 49% number." (extract) | Confirms that no independent replication of the report's unseen-line numbers was in public coverage at the time. | R |
| pranay5353 OncoBench-V2R (HF #25) | LUAD drugs vs wet-lab Tahoe profiles | Extract: no held-out cell-line split, no formal comparison against other models. | None of (a)-(c). | R |

### B2. Other models / general phenomenon

| Work | Key sentence | Covers | Anticipates | Grade |
|---|---|---|---|---|
| Ahlmann-Eltze, Huber, Anders, Nat Methods 2025 (PMC12328236) | "None of the deep learning models was able to consistently outperform the mean prediction or the linear model." (extract) | Genetic perturbations (cancer cell lines), scGPT, scFoundation, scBERT, Geneformer, UCE, GEARS, CPA. Not LLM-style cell-sentence models; not drugs. | (a) general | C (other models) |
| Csendes et al., BMC Genomics 2025 (PMC12016270) | "even the simplest baseline model, taking the mean of training examples, outperformed scGPT and scFoundation." (extract) Authors name MIX-Seq and L1000 as resources for cell-type generalisation benchmarks. | Perturb-seq, scGPT, scFoundation; "No cross-dataset or cross-cell-type transfer is tested." | (a) general; note the mention of MIX-Seq as a future resource | C (other models) |
| Wenteler et al., PertEval-scFM, ICML 2025 | "scFM embeddings offer limited improvement over simple baseline models in the zero-shot setting" (extract), gap larger under distribution shift | Frozen scFM embeddings; not LLM-style generators | (a),(b) general | C (other models) |
| Systema, Nat Biotechnol 2026 | "current methods struggle to generalize beyond systematic variation" (extract) | Genetic perturbations, 10 datasets, three technologies, five cell lines | (a) general: shared generic response inflates scores; supports using a drug-mean baseline | C (other models) |
| Kedzierska et al., Genome Biol 2025 (PMC12007350) | Models "generally fail to correct for batch effects between techniques" (extract) | Geneformer, scGPT embeddings, cell-type tasks, not perturbation | (b) general: batch/technology sensitivity of single-cell foundation models | C (other models, other task) |
| VCBench (arXiv 2604.27646) | "random splitting can overestimate model robustness to shifts across cellular contexts" (index-generated report; wording is the report's, not a verified quote) | 11 models incl. STATE, CPA, GEARS; McFarland2020 unseen cell lines; cross-dataset merging | (a),(b) general: performance falls on unseen cell lines; cross-study merging degrades. No CellGemma or LLM-style models | C (other models) |
| Kernfeld et al. (search snippet only) | "cast doubt on the ability of current expression forecasting methods..." (snippet, not opened) | Expression-forecasting methods | (a) general | R (unverified) |
| State (Adduri et al., Cell 2026), abstract via paper search | "they currently struggle to generalize across cellular contexts" | Authors' own motivation | (a),(b) general statement | R |
| Li et al., Sci Adv 2026, abstract via paper search | "no method consistently generalized across cell types in Task 3" | 13 methods, 25 datasets | (a) general | C (abstract only) |
| Xiong et al. 2026 (LLM-guided retrieval, abstract via paper search) | Evaluated on Tahoe under "unseen-drug, unseen-cell-line" with a "drug mean" baseline; "strongest gains for unseen cell-line generalization" | A retrieval method, not CellGemma | Shows drug mean is already a standard baseline on Tahoe unseen lines | R (abstract only) |
| Virtual Cell Challenge wrap-up (snippet only) | "perturbation prediction models are not yet consistently outperforming naive baselines across all metrics" | Genetic perturbations | (a) general | R (snippet) |
| NeurIPS 2026 poster on zero-shot cross-cell-line CRISPRi | Proposes "target-control-copy" and shifted-control baselines | CRISPRi, no CellGemma or LLM-style models | Nearest-seen-line copy as a necessary control is an established idea | C (other models) |

Not found: any independent test of CellGemma on MIX-Seq, sci-Plex, or LINCS with held-out cell lines; any paper comparing CellGemma outputs for the same cell line under two different source-cell platforms; any paper of LLM-style cell-sentence models (C2S-Scale etc.) with a platform-swap test of this kind.

## C. Verdict per observation

**(a) Held-out MIX-Seq lines: model below a drug-mean baseline and about equal to a nearest-seen-line copy.**
General phenomenon known, not shown for this model on this kind of data. The finding class (deep and foundation models failing to beat mean or simple baselines, especially under context shift) is well documented for other model classes (B2). Community reports on this model show a similar class of failure on other data (brain Perturb-seq, primary skin, PBMC; B1, all self-published). The model's own report claims the opposite on its internal unseen-cell-line splits (Tahoe .734 vs MS .594; L1000 .146 vs .128), and the two are not directly comparable: different data, different baseline (the report's MS is a split-dependent shift, and the report text is ambiguous on whether unseen lines use the drug-specific or the global shift), different metric. Not found: an independent test with MIX-Seq lines, a drug-mean baseline or a nearest-seen-line baseline.

**(b) Strong sensitivity to input platform/format, advantage only against Tahoe-derived truth.**
General phenomenon known (batch and technology sensitivity of single-cell foundation models; model card says decoders do not transfer across normalisation or technology). For this model, input-format sensitivity has been reported for other input factors (turn wrapper, SMILES form, drug order, Source preprocessing convention). Not found: a same-line swap of Tahoe-style vs MIX-Seq-style control input scored against both truths. One item could overlap more than its README shows: cwlachap/cellgemma-ranking-ood, whose manuscript was not read. Until that manuscript is read, "not found" for the specific contrast is provisional.

**(c) Low overlap of outputs for the same line under the two input styles.**
Not found as a specific measurement. Related: low replicate overlap and sampling instability on this model (microglia eval Jaccard 0.124; HF #30 wrapper vs no-wrapper 0.05 vs 0.34), and input-representation effects (HF #9). These support the general idea that outputs are fragile, but none measures cross-platform overlap for the same line.

## D. What could honestly be claimed, and wording to avoid

A modest, correctly scoped claim: in a pre-registered exploratory test on one drug (trametinib), google/cellgemma-e4b scored below a Tahoe-derived drug-mean list on 62 MIX-Seq lines not listed among the fine-tuning datasets and about equal to a nearest-Tahoe-line copy; on 17 lines present in both resources, the same model scored 0.096 higher with a Tahoe-style than a MIX-Seq-style control input against Tahoe truth (but not against MIX-Seq truth, n = 4), and the two inputs gave top-100 gene lists that overlap little (Jaccard 0.10). These are consistent with, and should be framed as a model-specific instance of, a well-documented general pattern (simple baselines are hard to beat; foundation models are sensitive to technology and context); community posts on the model's discussion page report related fragility on other data and inputs. They do not show where the failure comes from, since platform shift and unseen-line status are confounded, the split manifest is unpublished, and generations hit the 1024-token cap almost always.

Wording to avoid:
- "First", "novel", "previously unreported", "we show CellGemma fails to generalise to unseen cell lines" (the model's report claims the opposite on its internal splits; our data are a different, shifted test).
- "Contradicts the technical report" or "refutes the benchmark" (different data, baseline and metric).
- "CellGemma does not beat the mean-shift baseline" without saying that our baseline is a drug mean from Tahoe, not the report's MS.
- "Platform sensitivity is a new finding for single-cell models"; and any statement that the Tahoe-style advantage reflects biology (it appears only against Tahoe truth; memorisation is not excluded).
- Citing the community posts as evidence without labelling them self-published and unreviewed.

## E. What could not be checked

- The manuscript of cwlachap/cellgemma-ranking-ood (closest to (b)); the Zenodo preprint cited in HF #30; the chemistry-bench repo cited in HF #9.
- HF threads were fetched through a summarising tool, so they were readable in substance but not word for word; #1 and #17 showed only opening posts (no team reply visible); the 15 threads not opened are feature requests, bugs, doc fixes and showcases by title. HF threads #2-#4, #6-#8, #11-#16, #18, #20-#22 were not read.
- Whether Google replied anywhere (GitHub issues of google-gemma, other places) was not checked; the GitHub organisation page was not opened.
- Full texts of State, C2S-Scale, Tahoe-x1, Kernfeld et al., Li et al. (Sci Adv), the Virtual Cell Challenge wrap-up, and the MIX-Seq paper were not read; their entries rest on abstracts or search snippets.
- No search was possible of social media (tweet threads) or of unindexed preprints posted after about 2026-12-06; items posted in the last days could be missing.
- The local text extraction of the technical report is from a PDF layout converter; Table A.9 values were read from it, and a few columns are visually dense. Which shift the report's MS baseline uses for unseen cell lines (drug-specific or global) is ambiguous in the text and was not resolved.
- Whether the repo's prompt supplied the same "Mean Global prediction" / prior field that the report's evaluation used was not part of this task and was not checked here; it could change how comparable our model-vs-baseline gap is to the report's.
