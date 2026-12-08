# EXPLORATORY follow-up: an RNAi check of the adhesion hint and a BRAF-inhibitor-resistance expression analysis (ATC cell lines)

Status: EXPLORATORY, hypothesis-generating only. Two further pre-registered, already-run, committed analyses are summarised here as a follow-up to `results/EXPLORATORY_atc_public_data/ANALYSIS.md` (the "first write-up"). Nothing was re-run or re-analysed for this write-up; every number below is copied from the result files and frozen pre-registrations listed in section 6. No therapeutic, clinical, mechanistic or novelty claim is made.

## 1. Bottom line

Track 4 (adhesion hint, RNAi) could not be evaluated. The frozen outcome is UNINFORMATIVE, which means the test did not run to a verdict; it does not mean the hint failed or was refuted. All quality gates passed, but none of the four hypothesis genes (FERMT2, TLN1, ITGB5, PTK2) has a complete score column in the RNAi matrix, and the pre-registered rule requires all four. A secondary, descriptive look at 24 other focal-adhesion genes shows a small negative shift (about -0.04) that is not beyond the line-set nulls. The only data used are the same three BRAF-V600E ATC lines as in the first write-up, so even a positive result would not have been independent biology.

Track 5 (BRAF-inhibitor resistance, GSE178267) gave the frozen status NOT_SUPPORTED with no nominees. All gates pass. Fifty genes are up in the resistant clone of both lines, more than the 22 expected by chance (p about 1e-4), so the two clones share a transcriptional shift. That shift does not enrich for genes that BRAF-mutant thyroid lines depend on (0 observed, 0.4 expected) or for drug-target genes (1 observed, 1.1 expected). With one clone per line and two replicates per arm, the shared shift cannot be separated from clonal selection or drift.

Neither result changes the first write-up's conclusion: the positive controls work, the ATC-specific searches are null, and nothing here is a basis for a target or treatment claim.

## 2. What was tested and why

Both pre-registrations are in `notes/`, each with a `.sha256.txt` companion. I re-hashed each `.md` file and each matches its companion. Both documents still describe themselves as "DRAFT for the reviewer to freeze" in their header text, although the companion files and the freeze commits exist (the same pattern as the first write-up).

### Track 4: adhesion hint, cross-modality check (RNAi)
- Question: the first write-up grouped FERMT2, TLN1, ITGB5 and PTK2 into a post hoc "adhesion" theme (not pre-specified; the CRISPR discovery itself was not above chance). Is the same pattern seen in a different measurement of dependency?
- Independence audit (from the pre-registration, section 2; metadata only): all 11 discovery thyroid models have one contributing screen each, all Broad Avana, none Sanger. Cell Model Passports lists 0 of 22 thyroid-tissue models with CRISPR KO data, and the Project Score data re-processed at Broad contain 0 of the 25 DepMap thyroid-lineage models, so Project Score has no ATC lines and cannot serve as a replication set. The pre-registration records that no other public multi-line genome-wide CRISPR matrix with ATC lines was found, and that this claim rests on web search plus DepMap/Sanger metadata, not a complete index (its open decision 6).
- Data actually used: DEMETER2 RNAi scores from the Novartis DRIVE screen (matrix of 7,975 gene rows by 397 lines; 392 non-thyroid reference lines after excluding the 3 ATC lines and the two other thyroid lines B-CPAP and SW579). Frozen local copy of KEGG hsa04510 for the secondary set.
- Lines: ATC set n = 3 (8305C, 8505C, BHT-101; all BRAF V600E; the same cell lines as three of the seven discovery lines). Same biology, different technology and laboratory.
- Rule: primary statistic = mean ATC-minus-reference shift over the four genes; needs all four genes with complete columns, all gates passing, shift <= -0.10, at least 2 of 3 lines individually below, and p <= 0.05 against both a matched-gene null and a lineage-coherent line null (seed 20261401). Outcomes: REPLICATED, NOT REPLICATED (only if power at a true shift of -0.20 is >= 0.50), UNINFORMATIVE (any gate fails, any hypothesis gene missing, or low power).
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

Why the four genes are not testable. The summary does not state a reason, so I checked the matrix file `D2_DRIVE_gene_dep_scores.csv` for missing-value counts only (a read-only check outside the committed outputs). All four genes are present as rows. Each has missing values in some DRIVE lines: FERMT2 in 3 of 397 lines, and ITGB5, PTK2 and TLN1 in 14 of 397 each. None of the missing entries are in the three ATC lines. The script analyses only genes with a complete column (no missing value in any of the 397 lines), a rule fixed in the pre-registration (section 3), so all four are excluded. The reason is therefore "incomplete column across the 397 lines under the pre-registered complete-gene rule", not absence from the DRIVE gene set and not missing values in the ATC lines (this differs from the working assumption in the brief). I have not looked at which non-ATC lines are missing.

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
