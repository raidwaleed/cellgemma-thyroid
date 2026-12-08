# EXPLORATORY follow-up: an RNAi check of the adhesion hint and a BRAF-inhibitor-resistance expression analysis (ATC cell lines)

Status: EXPLORATORY, hypothesis-generating only. Two further pre-registered, already-run, committed analyses are summarised here as a follow-up to `results/EXPLORATORY_atc_public_data/ANALYSIS.md` (the "first write-up"). Nothing was re-run or re-analysed for this write-up; every number below is copied from the result files and frozen pre-registrations listed in section 6. No therapeutic, clinical, mechanistic or novelty claim is made.

## 1. Bottom line

Track 4 (adhesion hint, RNAi) could not be evaluated under the frozen rule (a later post hoc sensitivity run is in section 7). The frozen outcome is UNINFORMATIVE, which means the test did not run to a verdict; it does not mean the hint failed or was refuted. All quality gates passed, but none of the four hypothesis genes (FERMT2, TLN1, ITGB5, PTK2) has a complete score column in the RNAi matrix, and the pre-registered rule requires all four. A secondary, descriptive look at 24 other focal-adhesion genes shows a small negative shift (about -0.04) that is not beyond the line-set nulls. The only data used are the same three BRAF-V600E ATC lines as in the first write-up, so even a positive result would not have been independent biology.

Track 5 (BRAF-inhibitor resistance, GSE178267) gave the frozen status NOT_SUPPORTED with no nominees. All gates pass. Fifty genes are up in the resistant clone of both lines, more than the 22 expected by chance (p about 1e-4), so the two clones share more up-regulated genes than expression-matched random lists. That shift does not enrich for genes that BRAF-mutant thyroid lines depend on (0 observed, 0.4 expected) or for drug-target genes (1 observed, 1.1 expected). With one clone per line and two replicates per arm, the shared shift cannot be separated from clonal selection or drift.

Neither result changes the first write-up's conclusion: the positive controls work, the ATC-specific searches are null, and nothing here is a basis for a target or treatment claim.

## 2. What was tested and why

Both pre-registrations are in `notes/`, each with a `.sha256.txt` companion. I re-hashed each `.md` file and each matches its companion. Both documents still describe themselves as "DRAFT for the reviewer to freeze" in their header text, although the companion files and the freeze commits exist (the same pattern as the first write-up).

### Track 4: adhesion hint, cross-modality check (RNAi)
- Question: the first write-up grouped FERMT2, TLN1, ITGB5 and PTK2 into a post hoc "adhesion" theme (not pre-specified; the CRISPR discovery itself was not above chance). Is the same pattern seen in a different measurement of dependency?
- Independence audit (from the pre-registration, section 2; metadata only): all 11 discovery thyroid models have one contributing screen each, all Broad Avana, none Sanger. Cell Model Passports lists 0 of 22 thyroid-tissue models with CRISPR KO data, and the Project Score data re-processed at Broad contain 0 of the 25 DepMap thyroid-lineage models, so Project Score has no ATC lines and cannot serve as a replication set. The pre-registration records that no other public multi-line genome-wide CRISPR matrix with ATC lines was found, and that this claim rests on web search plus DepMap/Sanger metadata, not a complete index (its open decision 6).
- Data actually used: DEMETER2 RNAi scores from the Novartis DRIVE screen (matrix of 7,975 gene rows by 397 lines; 392 non-thyroid reference lines after excluding the 3 ATC lines and the two other thyroid lines B-CPAP and SW579). Frozen local copy of KEGG hsa04510 for the secondary set.
- Lines: ATC set n = 3 (8305C, 8505C, BHT-101; all BRAF V600E; the same cell lines as three of the seven discovery lines). Same biology, different technology and laboratory.
- Rule: primary statistic = mean ATC-minus-reference shift over the four genes; needs all four genes with complete columns, all gates passing, shift <= -0.10, at least 2 of 3 lines whose four-gene mean is at least 0.05 below the reference mean, and p <= 0.05 against both a matched-gene null and a lineage-coherent line null (seed 20261401). Outcomes: REPLICATED, NOT REPLICATED (only if power at a true shift of -0.20 is >= 0.50), UNINFORMATIVE (any gate fails, any hypothesis gene missing, or low power).
- Pre-registration SHA-256: `a879e76c89ff1af59fc4fd52ff07166541dbb5a662866a65d9ad99fbca309052` (`notes/PREREG_ATC_ADHESION_REPLICATION.md`; re-hashed, matches the companion).

### Track 5: transcriptional state of BRAF-inhibitor-resistant clones
- Question: what changes accompany acquired vemurafenib resistance in BRAF-V600E thyroid-cancer cells, and do the shared changes coincide with (a) genes that BRAF-V600E thyroid lines depend on (DepMap 24Q4 CRISPR) or (b) targets of drugs with sensitivity data in two or more screening families?
- Data: GEO GSE178267 (Cufflinks FPKM tables only), 8505C (ATC) and WRO, each parental versus one vemurafenib-resistant clone (Vem-R1, Vem-R6), with and without vemurafenib 2 uM for 24 h; 16 samples, n = 2 per arm, one clone per line. GSE327924 (external MAPK control arm) and GSE286108 (descriptive comparator) are secondary. Join resources: DepMap 24Q4 Chronos, 5 BRAF-V600E thyroid lines (8305C, 8505C, BHT-101, B-CPAP, IHH-4), and the first write-up's drug-target table.
- Rule: no p-values for the resistance contrast (n = 2 cannot support them). A gene is "up in a line" if the smallest of the four replicate-pair differences in log2(FPKM+1) is >= 0.585 with a common sign, and the resistant arm mean FPKM is >= 1. Primary list = genes up in both lines (untreated contrast), cap 100. Overlap (H1) and the two join tests (H2a dependency, H2b drug link) are compared with 10,000 expression-matched random gene lists (seed 20261208). SUPPORTED_EXPLORATORY would need H1 p <= 0.05 and one join test with observed >= 3 and p <= 0.025.
- Pre-registration SHA-256: `894b9af77efd5114ccd0d7c7b440d0005fb48de9eb2636732d0ed62995ac562d` (`notes/PREREG_ATC_BRAFI_RESISTANCE.md`; re-hashed, matches the companion). Input file hashes are in `EXPLORATORY_input_sha256.txt` (unlike the first write-up's drug track, this summary does record them).

## 3. Results

### 3.1 Track 4: adhesion hint (RNAi)

Gates (all pass; a failure would have made the outcome UNINFORMATIVE):

| gate | subject | value | second value | passed |
|---|---|---|---|---|
| G1 line quality | 8305C | median positive-control score -1.219 | median negative-control 0.081 | yes |
| G1 | 8505C | -1.140 | -0.002 | yes |
| G1 | BHT-101 | -1.390 | 0.110 | yes |
| G2 BRAF, pan-cancer | 40 BRAF V600E lines | delta -1.116 | p 4.0e-20 | yes |
| G3 KRAS hotspot, pan-cancer | 74 lines | delta -0.857 | p 7.9e-31 | yes |
| G4 BRAF in the 3 ATC lines | mean difference | -0.855 | n/a | yes |

Primary outcome: `hypothesis_genes_testable` is empty, so the frozen verdict is "UNINFORMATIVE (a hypothesis gene is not testable)". No primary shift, no null p-values and no per-gene file (`primary_per_gene_descriptive.csv`) were produced; the script writes that file only when all four genes are testable. Measured power of the full rule at a true shift of -0.20 was 0.907 (critical value -0.121), so the test would have been informative had the genes been present.

Why the four genes are not testable. The summary does not state a reason, so I checked the matrix file `D2_DRIVE_gene_dep_scores.csv` for missing-value counts only (a read-only check outside the committed outputs). All four genes are present as rows. Each has missing values in some DRIVE lines: FERMT2 in 3 of 397 lines, and ITGB5, PTK2 and TLN1 in 14 of 397 each. None of the missing entries are in the three ATC lines. The script analyses only genes with a complete column (no missing value in any of the 397 lines), a rule fixed in the pre-registration (section 3), so all four are excluded. The reason is therefore "incomplete column across the 397 lines under the pre-registered complete-gene rule", not absence from the DRIVE gene set and not missing values in the ATC lines. I have not looked at which non-ATC lines are missing.

Secondary set (KEGG focal adhesion, 24 usable genes after removing the four hypothesis genes, Hart positive controls and genes with incomplete columns). Descriptive only, as the pre-registration says the secondary set is read as supporting or not only if the primary is REPLICATED. Post hoc, descriptive reading of the stored numbers:

| quantity | value |
|---|---|
| shift (ATC minus reference), mean over 24 genes | -0.038 |
| per-line shifts (8305C, 8505C, BHT-101) | -0.033, +0.014, -0.095 |
| lines individually below -0.05 | 1 of 3 |
| matched-gene null p (null median +0.041) | 0.0004 |
| mixed line-set null p (null median +0.003) | 0.158 |
| lineage-coherent line-set null p (null median +0.014) | 0.103 |
| BRAF-V600E-coherent line-set null p (null median -0.052) | 0.617 |
| secondary rule met | no |

The shift is small. It is beyond the matched-gene null (random genes in the same three lines), but it is not beyond either of the line-set nulls, and it is less negative than the median of random BRAF-V600E line sets (-0.052). Under the pre-registered rule, which requires both nulls and a floor of 0 for the secondary set plus at least 2 of 3 lines below, it is not met.

### 3.2 Track 5: BRAF-inhibitor resistance (GSE178267)

Gates (all pass):

| gate | 8505C | WRO | passed |
|---|---|---|---|
| G1 integrity (4 arms x 2 replicates; replicate is nearest neighbour for every sample) | yes | yes | yes |
| G2 MAPK-output genes fall on vemurafenib (parental): median log2FC; genes down of 8 | -2.04; 7 | -2.41; 8 | yes |
| G3 external arm GSE327924 (8505C, dabrafenib vs vehicle): median log2FC; down of 8 | -1.71; 7 (4 vs 4 samples) | n/a | yes |
| G4 reproduces authors' acute IFN/MHC genes: genes up on vemurafenib of 7 | 7 | 6 | yes |

Counts passing the descriptive rule (universe expressed in both lines: 11,051 genes): up in 8505C 926; up in WRO 255; up in both 50; down in both 74.

H1 (cross-line overlap): observed 50, expected 22.16 from expression-matched random lists, one-sided p = 1.0e-4 (the smallest value 10,000 draws can give). The two clones share more up-regulated genes than chance. Because of the single clone per line this does not show that the overlap relates to resistance.

Top 12 of the 50 shared-up genes (ranked by the smaller of the two lines' conservative log2FC; values are log2(FPKM+1) units, "cons" = smallest of the four replicate-pair differences, "mean" = difference of arm means; all untreated resistant vs parental):

| gene | cons 8505C | cons WRO | mean 8505C | mean WRO | note |
|---|---|---|---|---|---|
| GALC | 1.69 | 1.73 | 1.75 | 1.86 | |
| MCTP2 | 1.75 | 1.41 | 1.84 | 1.57 | |
| FAM133A | 1.57 | 1.38 | 1.60 | 1.53 | |
| PDGFA | 1.63 | 1.34 | 1.72 | 1.42 | |
| EPAS1 | 1.96 | 1.25 | 1.98 | 1.41 | |
| SPECC1 | 1.95 | 1.18 | 2.01 | 1.24 | |
| CYP24A1 | 1.32 | 1.17 | 1.35 | 1.39 | |
| TIMP3 | 2.58 | 1.10 | 2.62 | 1.28 | |
| KAZN | 1.09 | 1.22 | 1.17 | 1.29 | |
| OXTR | 1.08 | 1.29 | 1.14 | 1.33 | |
| ADM | 1.02 | 1.22 | 1.03 | 1.32 | |
| SPHK1 | 1.74 | 1.00 | 1.87 | 1.08 | the one drug-linked gene (2 screening families) |

The 50th gene (KLHDC8B) has cons 1.13 / 0.59. The full list is in `EXPLORATORY_candidates_up_shared_annotated.csv`.

Join tests (primary list; 49 of the 50 genes are in the join universe; 9,952 genes in the universe):

| test | observed | expected (null mean) | null 95th pct | one-sided p |
|---|---|---|---|---|
| H2a: dependent in BRAF-V600E thyroid lines | 0 | 0.40 | 2 | 1.0 |
| H2b: target of drugs in >= 2 screening families | 1 | 1.10 | 3 | 0.67 |

Neither join test enriches, so the status is NOT_SUPPORTED (gates pass, at least 10 candidates in the join universe, SUPPORTED_EXPLORATORY criteria not met). Nominees are empty, in the main list and in the transparency fields.

Prior art. Of the 50 shared-up genes, 0 carry a prior-art tag. The tag list in the script has only 21 genes (STAT1, STAT3, IRF1, ICAM1, HLA-A, B2M, TAP1, IL6, SOCS1, IFNGR1, JAK2, AHR, ARNT, WWTR1, PHGDH, EGFR, LRIG1, EPHA2, MAST1, ERBB3, PTPN11), so this means none of those 21 is in the shared list, not that the authors' pathway findings are absent. The authors of the source dataset (Limberg et al., 2023, as recorded in the pre-registration) reported interferon-gamma / JAK/STAT activation in resistant 8505C and the opposite (IFN-gamma downstream genes suppressed) in the WRO clone. Post hoc, descriptive: the two tagged genes that do pass in one line are ICAM1 and IL6, in the 8505C-only list (100 genes listed; 91 in the join universe), not in the shared list. This is consistent with the authors' report that the two clones differ.

Secondary, 8505C-only list (single line, descriptive, no nominee outcome): dependent 1 observed (SLC3A2) versus 0.63 expected (p 0.47); drug-linked 4 observed versus 1.75 expected (p 0.10; genes RARB, CPT1A, SLC7A11, SPHK1). Neither is a pre-registered decision test.

Comparator GSE286108 (AHR knockout versus control, day 0; a different resistance mechanism; descriptive): 29 of 49 shared-up genes present are higher in the knockout, against about half expected. No replication label is attached.

## 4. What these results do and do not change

- The adhesion thread stays where the first write-up left it: post hoc, non-replicated, not above chance. The RNAi check did not refute it and did not support it; for the four named genes it did not run. The pre-registration itself says a failed replication would not refute the hint and a successful one would not confirm it (same lines, shared line-specific biology).
- The secondary KEGG look adds no support: the shift is small, one of three lines is below the per-line threshold, and it is not beyond the line-set nulls.
- Track 5 adds no candidate. The first write-up's only strong signal, MEK/BRAF inhibitor sensitivity, was read there as a genotype positive control; this track's G2 and G3 gates show the same expected MAPK-output suppression and nothing more.
- Track 5 does not connect to the first write-up's adhesion genes: none of FERMT2, TLN1, ITGB5 or PTK2 is in the 50-gene shared list (I checked the candidate file for these four symbols only to answer this question; the pre-registered tests did not use them).
- The tracks remain non-independent: Track 4 reuses 3 of the first write-up's ATC lines, and Track 5 joins to the first write-up's dependency and drug-target outputs.

## 5. Limitations

- Track 4: three ATC lines, all BRAF V600E and the same lines as in the discovery; independent data but not independent biology. DEMETER2 coverage is 7,975 genes, and the complete-column rule removed all four hypothesis genes. Gate thresholds were the preparer's and untested on this scale, but all passed. No true independent CRISPR data exist for ATC in the public resources the preparer could reach.
- Track 4 deviation check, stated plainly: the pre-registration (section 10) says the secondary set is read as "supports" or "does not support" only if the primary is REPLICATED, and otherwise is descriptive. The script and summary print the secondary result with status "descriptive only (primary not replicated)". That is consistent with the pre-registration. The only imperfection is wording: the primary verdict was UNINFORMATIVE, not "not replicated", so the status string is slightly loose. No rule or number was changed.
- Track 4 file note: the pre-registration lists `primary_per_gene_descriptive.csv` among the outputs; it was not written because the primary could not be evaluated. This follows from the script logic and is not a deviation from the frozen rule.
- Track 5: one resistant clone per line, so clone, resistance, clonal selection and drift are confounded; n = 2 per arm, so no p-values for the resistance contrast; the descriptive rule's false-positive rate is not estimable. Only the overlap and join nulls say whether the lists carry signal beyond chance.
- Track 5: vemurafenib as a single agent for 24 h, not dabrafenib plus trametinib; clones are maintained on 1 uM vemurafenib. Data are Cufflinks FPKM only (no raw counts on GEO, SRA reads not re-processed). About 12% of symbols have no Chronos column and cannot be joined; 426 duplicated-symbol rows per table were dropped.
- Track 5: WRO is not in DepMap, so dependency evidence comes from other lines than half of the expression data; WRO identity is ambiguous per the pre-registration, so the shared list mixes lines of possibly different type. DepMap dependencies and drug screens are drug-naive and say nothing about resistant cells.
- Track 5: prior-art tagging covers a short, hand-built gene list, and the annotation and expression biases of drug-target and dependency data are reduced by expression matching but not removed.
- No wet-lab validation exists for any item in this document, and cell-line identity was not independently assessed.

## 6. File index (repo-relative)

Track 4, adhesion replication
- `notes/PREREG_ATC_ADHESION_REPLICATION.md`, `notes/PREREG_ATC_ADHESION_REPLICATION.sha256.txt`
- `scripts/EXPLORATORY_atc_adhesion_replication_analyse.py` (the pre-registration says its sha256 is recorded at freeze; I could not find that value in the pre-registration to compare against, so its hash is not verified here)
- `results/EXPLORATORY_atc_adhesion_replication/summary.json`, `gates.csv`

Track 5, BRAF-inhibitor resistance
- `notes/PREREG_ATC_BRAFI_RESISTANCE.md`, `notes/PREREG_ATC_BRAFI_RESISTANCE.sha256.txt`
- `scripts/EXPLORATORY_atc_brafi_resistance_analyse.py` (current sha256 `206133ddfbef25cde86d4142dd3395cdc6550035a1b782f44d6cb71d36566d64` equals the value recorded in the pre-registration, section 16)
- `results/EXPLORATORY_atc_brafi_resistance/`: `EXPLORATORY_summary.json`, `EXPLORATORY_input_sha256.txt`, `EXPLORATORY_candidates_up_shared_annotated.csv`, `EXPLORATORY_candidates_up_8505C_annotated.csv`, `EXPLORATORY_candidates_up_WRO.csv`, `EXPLORATORY_candidates_down_shared_descriptive.csv`, and the four per-line contrast tables `EXPLORATORY_C1_*` and `EXPLORATORY_C2_*` (gzip)

Context
- `results/EXPLORATORY_atc_public_data/ANALYSIS.md` (first write-up)

## 7. Addendum (added after the independent check): post hoc adhesion sensitivity run, genotype track, prior art

Everything in this section was added after sections 1 to 6 were drafted. Numbers were re-derived by an independent checker from the raw matrices with separate code and match the committed outputs.

### 7.1 Adhesion hint: POST HOC DEVIATION (not the pre-registered test; the frozen verdict stays UNINFORMATIVE)
The four genes are measured in all 3 ATC lines; they were excluded only because the frozen rule required a complete column in all 397 lines (only 493 of 7,975 DRIVE genes have complete columns, a limitation of that rule). One relaxed criterion was fixed by the reviewer before the reviewer saw any value (testable = non-missing in all 3 ATC lines and in at least 90% of the 392 reference lines); everything else is the frozen rule. Files: `scripts/EXPLORATORY_atc_adhesion_replication_posthoc.py`, `results/EXPLORATORY_atc_adhesion_replication_posthoc/`.

| quantity | value |
|---|---|
| four-gene shift (ATC minus reference) | -0.241 (floor -0.10) |
| per gene | FERMT2 -0.246, TLN1 -0.414, ITGB5 -0.140, PTK2 -0.164 |
| per line | 8305C -0.321, 8505C -0.115, BHT-101 -0.287 (3 of 3 below) |
| gene-matched null | p 0.0005 |
| mixed line-set null (not part of the rule) | p 0.047 |
| lineage-coherent line-set null (required) | p 0.073 |
| BRAF-V600E-coherent line-set null | p 0.245 (null median -0.136) |

The frozen decision rule is not met (the lineage-coherent null is not cleared), so under the relaxed criterion the result is NOT REPLICATED. Other BRAF-V600E lines show a similar lean, so the shift is not specific to ATC. The secondary focal-adhesion set under the relaxed criterion has 154 genes, shift +0.004, 0 of 3 lines below, lineage p 0.59; the 24-gene complete-column subset reported in section 3.1 (-0.038) was therefore not representative. The three lines are the discovery lines; this is at most a cross-modality technical observation.

### 7.2 Genotype-context dependencies (pre-registration `notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md`, SHA-256 `aae99ce8d05ed656a3ff5afbd11c7dee8f328cf4ab845cccc298aa16909950fa`)
Question: in non-thyroid DepMap 24Q4 lines, which genes are more essential in lines carrying genotype classes that occur in ATC patients, after stratifying by lineage? Five classes were admitted by a fixed rule; BRAF V600E + TP53 (27 lines) and TP53 + TERT promoter were not admitted and the floors were not relaxed. Results in `results/EXPLORATORY_atc_genotype_dependencies/`.

- Method gate passes: BRAF -0.890, KRAS -1.087, NRAS -1.271 in their hotspot-mutant lines.
- CDKN2A + MTAP co-deleted (199 vs 701 lines): UNINFORMATIVE (class gate failed: MAT2A -0.118, q 0.118); 0 hits.
- PI3K axis (214 vs 833) and SWI/SNF loss (239 vs 425): NOT SUPPORTED, 0 hits.
- RAS hotspot + TP53 (157 vs 972): one hit, KRAS, labelled KNOWN; NOT SUPPORTED.
- NF2 loss (34 vs 1,019 lines; 617 reference lines in informative strata): one hit, FOSL1, labelled CANDIDATE; outcome "SUPPORTED (discovery level; hypothesis only)". Adjusted delta -0.261, q 0.016, in-class mean -0.640 vs reference -0.395; 0 hits in 2,000 within-lineage permutations (p 0.0005). FOSL1 is the only non-pan-essential gene with q <= 0.05 in the class.

How fragile the FOSL1 hit is (independent recomputation; items marked post hoc are not pre-registered):
- It clears the effect floor (-0.25) by 0.011 and the leave-one-lineage-out guard (-0.15) by 0.013.
- Lung lines carry about half of it (7 in-class lines, lung delta -0.622). Without lung the delta is -0.163. Ten of 14 strata are negative. Leave-one-line-out range -0.285 to -0.229.
- Post hoc: MAPK-pathway mutation status does not explain it (NF2 coefficient -0.257 after adjustment; -0.277 within MAPK-wild-type lines). FOSL1 expression could not be tested as a confounder (no expression file for non-thyroid lines in the repo).
- Post hoc: related Hippo-pathway genes lean the same way but none is near threshold (YAP1 -0.146, TEAD1 -0.147, JUN -0.136, WWTR1 -0.105; q 0.49 to 0.73).
- 30 of the 34 NF2-loss calls are mutation-only (truncating); whether they are biallelic, and whether frameshifts in possibly hypermutated bowel and uterine lines are passengers, was not verified.
- Thyroid consistency check: UNINFORMATIVE (2 carriers; CAL-62 -0.495, 8505C -0.301; rule needs 3).
- Drug join: no screened drug has FOSL1 as its annotated target.
- Patient-expression batch 2 (`results/EXPLORATORY_atc_patient_expression_batch2/`; candidate list written by the genotype run before scoring): FOSL1 passes the FULL rule. ATC vs normal log2FC 2.338, 2.414, 1.687 in the three cohorts; ATC vs PTC 1.835 and 2.171; detected in malignant cells in 5 of 7 eligible single-cell samples. Random expressed genes pass FULL at a rate of 1.7%. High FOSL1 in ATC tumours is not evidence about NF2: it may reflect MAPK activity in ATC generally.

### 7.3 Prior art (literature search by a separate worker; abstracts only for several sources, some sites blocked; not exhaustive, no preprint or supplementary-table search)
This is NOT a novel biological finding. The search reported as already published: AP-1 factors co-occupy chromatin with YAP/TAZ-TEAD and their loss blunts YAP/TAZ-driven growth (Zanconato 2015, PMID 26258633); AP-1 inhibition suppresses growth of YAP-driven, Lats1/2-deficient cancer cells (Koo 2019, Genes Dev); FOSL1 is required for chromatin binding of YAP and TEAD and drives resistance to a TEAD inhibitor (Paul 2025, Nat Commun, doi 10.1038/s41467-025-56634-y); FOSL1 silencing suppresses ATC growth in vivo (Huo 2026, Cancer Research; abstract only); NF2 alterations in 14.4% of 90 ATCs (Head and Neck 2019, PMC6542589), higher than the pooled patient frequency used in the design; TEAD inhibitors are in early trials for NF2-altered tumours (VT3989), with no thyroid cohort found. Not found in that search: a published analysis naming FOSL1 as a selective dependency of NF2-loss lines, or functional NF2/YAP work in ATC. "Not found" is a statement about a limited search, not a claim of novelty.

### 7.4 What can be said
A modest, fragile, lineage-adjusted observation in cell lines (FOSL1 somewhat more essential in NF2-loss lines), consistent with published YAP/TEAD-AP-1 biology, in a gene already reported as an ATC driver. It suggests only a question for a laboratory: whether NF2-altered ATC depends on the YAP/TEAD-AP-1 axis. No therapeutic, clinical or mechanistic claim is made, and no wet-lab validation exists.

### 7.5 Citation check (2026-12-08; details in `notes/EXPLORATORY_CITATION_CHECK.md`) - corrections to section 7.3
* "Koo 2019" is Koo et al. 2020, Genes Dev 34:72-86 (PMID 31831627; abstract only).
* Huo et al. 2026 (Cancer Res 86:2184-2201, PMID 41591365; abstract only) exists, but section 7.3 overstated its relevance: it reports FOSL1 in epigenetic remodelling and NK-cell immune escape in ATC (silencing FOSL1 sensitised cells to NK-cell killing and suppressed growth in vivo). It is not a report of a cell-intrinsic FOSL1 dependency and does not mention YAP, TEAD or NF2.
* The "14.4% of 90 ATCs" figure (Khan et al. 2019, Head Neck 41:1928-34, PMID 30758123; full text) counts any NF2 genomic alteration in a targeted sequencing panel, not mutations only.
* The statement in section 7.3 that no functional NF2/YAP work in ATC was found is wrong as written. Garcia-Rendueles et al. 2015 (Cancer Discov, PMID 26359368; abstract only) reported that NF2 loss promotes YAP-TEAD and RAS signalling in RAS-driven thyroid cancer; further thyroid YAP-dependence work was also found. What was not found in a limited search: FOSL1 or AP-1 reported as an NF2-loss dependency, TEAD-inhibitor data in NF2-altered ATC, or a thyroid trial cohort.
* VT3989 (Yap et al. 2025, Nat Med 31:4281-90, PMID 41111090; abstract only): the 26% response rate refers to 47 mesothelioma patients at optimised doses. Trial NCT04665206 had an expansion cohort for solid tumours with inactivating NF2 alterations; the record does not mention thyroid.
* Consequence: the link between NF2 loss and YAP-TEAD in thyroid cancer is established prior art. The only unreported element, as far as this search went, is FOSL1 specifically, which remains a fragile cell-line observation.
