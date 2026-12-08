# PRE-REGISTRATION — EXPLORATORY cross-modality replication test of a post hoc "adhesion" hint in anaplastic thyroid cancer (ATC) cell lines (RNAi, DEMETER2 / Novartis DRIVE)

**Status:** DRAFT for the reviewer to freeze BEFORE `--run`. EXPLORATORY and hypothesis-generating only; no clinical, therapeutic or novelty claim. This file carries no `.sha256.txt`; the reviewer creates `notes/PREREG_ATC_ADHESION_REPLICATION.sha256.txt` at freeze.
Repo branch at preparation: `claude/great-faraday-m5cxni`. Nothing was committed or pushed.

## 0. What was seen before this draft (complete list)
* The full text of `results/EXPLORATORY_atc_public_data/ANALYSIS.md`, `notes/PREREG_ATC_DEPENDENCIES.md` and `scripts/EXPLORATORY_atc_dependencies_analyse.py`, including the discovery numbers quoted there (Chronos 24Q4 ATC-vs-reference shifts: FERMT2 -0.49, TLN1 -0.33, PTK2 -0.30; ITGB5 -0.39 in the 5-line BRAF thyroid stratum only).
* Metadata only, from the files in section 3 and the audit files in section 2: the 24Q4 `CRISPRScreenMap` rows of the 11 discovery thyroid models; the 24Q4 `Model.csv` thyroid rows; the Cell Model Passports model list thyroid rows and CRISPR flags; the Project Score replicate map (line list); the DEMETER2 `sample_info.csv` thyroid rows; the row names of `D2_*_CL_data.csv` and (by accident, the first ~15 rows) their per-line screen-quality parameters (gene_slope, CL_slope, noise_vars, offsets), which are not gene effects; the column header (line names) of `D2_DRIVE_gene_dep_scores.csv`; the BRAF/KRAS/NRAS/HRAS mutation rows of thyroid lines and genotype counts from `CCLE_mutation_data.csv`; the KEGG hsa04510 gene list (which contains TLN1, ITGB5, PTK2 and not FERMT2).
* The GEO series header of GSE286108 (an 8505C RNA-seq experiment) and the first metadata row of each BioGRID ORCS screen file in a truncated download (1,397 files; only screen id, library, enzyme, cell line fields were retained; score columns were not used or printed). Web-search snippets about Meyers 2017, GSE284824 and GSE286108.
* **Not seen:** any value of the DEMETER2 score matrix for any gene or line (the matrix file was downloaded and hashed, not opened beyond its header); any Chronos or RNAi value for FERMT2, TLN1, ITGB5, PTK2, any other focal-adhesion/integrin gene, or any gene in the secondary set; any positive-control outcome in the RNAi data.
* Commands run on the real data: `--check` (labels, metadata, counts, hashes) and `--selftest` (synthetic). `--run` and `--power` were not run.

## 1. Hypothesis (fixed now)
Gene set **H = {FERMT2, TLN1, ITGB5, PTK2}**. **H was chosen post hoc from the discovery analysis** (DepMap 24Q4 Chronos: three screening-tier or stratum genes plus one near miss grouped by a shared adhesion theme); the discovery result itself was not above chance (count of screening genes inside the lineage-coherent null). This test is not a validation of a discovery; it asks whether the same post hoc pattern appears in a different measurement of dependency.

**H1 (primary, one-sided, directional):** in Novartis DRIVE shRNA screens processed with DEMETER2, the three ATC lines (8305C, 8505C, BHT-101) are, on average over the four genes, MORE dependent on H than the non-thyroid DRIVE lines (set-level shift negative and at least 0.10 DEMETER2 units, by the rule in section 6).
Null: the shift is what random expression-matched gene sets and random line sets give.

**Secondary (supportive, pre-specified by rule):** the same statistic for the pathway set `KEGG hsa04510 "Focal adhesion" (human)`, with the four H genes and every Hart positive-control gene removed, further restricted to genes with a complete score column. The set is fixed by this rule, by the source name and by the frozen local copy (sha256 in section 3); no gene is added or removed after looking at any data. Rationale: tests whether the theme (not only the four hand-picked genes) shows the pattern.

## 2. Independence audit (what is and is not independent of the discovery data)
Discovery data: DepMap 24Q4 `CRISPRGeneEffect` (Chronos, model level, integrated across screens). Audit result from metadata only (`--check` re-derives each line):
* **Every one of the 11 discovery thyroid models has exactly one contributing screen in the 24Q4 `CRISPRScreenMap`, and all 11 are Broad Avana (`AV01`).** None has a Sanger KY screen (0 of 11). 315 other 24Q4 models do carry a KY screen.
* **Sanger Project Score screened no thyroid model.** Cell Model Passports model list (`model_list_latest.csv.gz`): 323 models with `crispr_ko_data = True`; of 22 thyroid-tissue models 0 have CRISPR KO data. The Project Score data re-processed at Broad (figshare 9116732, 324 lines, README: KY1.0/1.1 library) contains 0 of the 25 DepMap thyroid-lineage models. So **Project Score cannot serve as a replication set**: it has no ATC lines.
* The only other CRISPR screen of an ATC line I could identify (BioGRID ORCS record for Meyers 2017, "8305C" cell line) is the same Broad Avana screening effort, therefore not independent. GEO GSE286108 (8505C, genome-wide CRISPR screen under BRAF/MEK inhibitors) is deposited as RNA-seq of one knock-out line, not as a per-gene dependency table, and has a single line. GSE284824 is a single-gene (MADD) knock-out in 8505C, C643, HTH7. I found no public multi-line genome-wide CRISPR dependency matrix containing ATC lines other than DepMap. The seven DepMap ATC lines with CRISPR data are all in the discovery set; the other ATC models in DepMap (HTC-C3, KMH-2, CCLF_THYR_0001/3/4/5) have no CRISPR matrix entry in 24Q4.
* **Conclusion, stated plainly: true independence of both data and cell lines is impossible for CRISPR dependency data with the public resources I could reach.** What remains is a *different modality in a different laboratory*: DEMETER2 (Novartis DRIVE shRNA, Cancer Dependency Map RNAi, published 2018-2020) contains five thyroid lines: 8305C, 8505C, BHT-101 (ATC), B-CPAP (papillary / poorly differentiated), SW579 (squamous). The Achilles-RNAi and Marcotte arms contain no thyroid line. This is **independent data, but NOT independent biology**: the three ATC lines are the same cell lines (via CCLE names) as three of the seven discovery lines, all three are BRAF-V600E, and shRNA knock-down differs from CRISPR knock-out in efficacy, off-target behaviour and gene coverage (the DRIVE matrix has 7,975 gene rows). A positive result therefore means "pattern seen with a second technology in three of the same lines", which is weak; a negative result is also weak because n = 3 (section 9).

## 3. Data (frozen by sha256; downloaded 2026-12-08 into git-excluded `data/` subdirectories)
| role | path | URL | sha256 |
|---|---|---|---|
| RNAi dependency (DEMETER2, DRIVE only; genes x lines) | `data/depmap_demeter2_fs6025238_drive/D2_DRIVE_gene_dep_scores.csv` | https://ndownloader.figshare.com/files/11489693 (figshare 6025238, md5 69b13ed329a027cad2d28166e1af20b0) | `3f863c296188be1aa8a491ef5489b135a9bfd65266f05d0690225d20fc38254b` |
| per-line model parameters (metadata) | `.../D2_DRIVE_CL_data.csv` | https://ndownloader.figshare.com/files/11489684 | `c41be38026e570317978f89cebc28c14f803ffbf4b034e0865fa217cc71b5479` |
| line annotation (disease) | `.../sample_info.csv` | https://ndownloader.figshare.com/files/11489717 | `8dcbd6da1e4858e7fa5b3910e8cf3feb1045a0c31a2e5d252eb3f2afe86dd036` |
| mutations (BRAF V600E, KRAS hotspots) | `.../CCLE_mutation_data.csv` | https://ndownloader.figshare.com/files/13110674 | `386af8dc560d61a136554124504e8546eae4649962147bf8112ad339c9da7eaa` |
| Hart positive controls (217) | `.../Hart-pos-controls.csv` | https://ndownloader.figshare.com/files/11489711 | `d8ba38bab0200eee0fdeb287f3196ac362547b0492c9da80bc950b761ce016de` |
| Hart negative controls (926) | `.../Hart-neg-controls.csv` | https://ndownloader.figshare.com/files/11489708 | `0ec9832fe6068e6fcf3d18410faa5034debdbc057d5e11449b6e745eedfcf316` |
| secondary gene set (KEGG REST, fetched 2026-12-08; the local copy, not the live page, is frozen) | `data/kegg_hsa04510_20261208/hsa04510.txt` | https://rest.kegg.jp/get/hsa04510 | `70ce4a735bc1ee223d69b0f16fce93962e298afc0360f8d86f58ae5feed5440b` |

Audit-only inputs (used in `--check`, never in `--run`): 24Q4 `CRISPRScreenMap.csv` (`668347965c7d5283da79ef7b6d315951d0cf6c5313551305971e8eec9503b3be`) and `Model.csv` (`b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa`) as in `notes/PREREG_ATC_DEPENDENCIES.md`; Cell Model Passports `https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz` (copy fetched 2026-12-08, sha256 `333affaa690c9f7e517467a6f78b00ffb418cb8449e2eb1cc5d93d85f7b0862e`; the "latest" URL changes over time, the local copy is the one hashed); Project Score re-processing `replicate_map.csv` (https://ndownloader.figshare.com/files/28340766, sha256 `839275320b757c8b4f4fbea409a01902ad8c79cf5e089ef1be5dbf4deb65cefd`).
Score orientation: rows = genes labelled `SYMBOL (Entrez)`, columns = CCLE line names; the script transposes. DEMETER2 scale: 0 = non-essential, -1 = median pan-essential; negative = more dependent. Only genes with a complete column (no missing value in any of the 397 lines) are analysed.

## 4. Line sets (fixed by name)
* **ATC set (n = 3):** `8305C_THYROID`, `8505C_THYROID`, `BHT101_THYROID` (all three BRAF V600E in the mutation table).
* **Excluded from the reference and from every test:** `BCPAP_THYROID` (used nowhere except as an excluded line), `SW579_THYROID` (DepMap/Cell Model Passports label: squamous; not treated as ATC).
* **Reference set R (n = 392):** all other DRIVE lines (non-thyroid). Lineage = `disease` in `sample_info.csv` (23 lineages have >= 3 reference lines).
* **Genotype-coherent pool:** the 40 non-thyroid BRAF V600E lines (descriptive confound check, section 7).

## 5. Statistic (one primary)
For each gene g: `shift_g` = mean score over the 3 ATC lines minus mean score over R. For a gene set S: **`shift_S` = mean of `shift_g` over g in S** (equivalently: mean over lines and genes of the set score, ATC minus reference). Negative = more dependent in ATC.
**Primary statistic: `shift_H`.**

## 6. Decision rule (primary; all must hold)
1. All four H genes are present with complete columns (else UNINFORMATIVE).
2. All gates in section 8 pass (else UNINFORMATIVE).
3. `shift_H <= -0.10` (DEMETER2 units; a preparer's choice, about half the smallest discovery per-gene Chronos shift).
4. At least 2 of the 3 ATC lines individually have a four-gene mean score at least 0.05 below the reference mean for H (guards against one line driving the mean).
5. **Gene null:** `p_gene <= 0.05`, one-sided, from B = 10,000 random 4-gene sets in which each H gene is replaced by a random pool gene with similar reference-line mean (20 quantile bins) and reference-line SD (3 bins; falls back to mean-only if a bin has < 30 genes). Pool = complete genes excluding H, the whole KEGG hsa04510 list, and the Hart positive controls. `p = (1 + #{null <= observed}) / (B + 1)`.
6. **Line null (lineage-coherent):** `p_line <= 0.05`, one-sided, from B = 10,000 random sets of 3 non-thyroid lines, each set drawn within one lineage (lineage chosen uniformly among those with >= 3 lines), statistic computed for the same H genes against the remaining non-thyroid lines. (A uniform "mixed" null is also reported.)
alpha = 0.05 applies to each null; requiring both makes this an intersection test (size <= 0.05). Seed 20261401. Secondary set: same rule with the floor 0 instead of -0.10 and the same two nulls (size-matched random gene sets).

## 7. Reported-not-decisive
Per-gene shifts of H (descriptive); the mixed-line null p; the **BRAF-V600E-coherent null p** (random 3-line sets from the 40 non-thyroid BRAF V600E lines) with a flag `also_significant_vs_BRAF_V600E_coherent_null`: because all three ATC lines are BRAF V600E, a result that is also at chance against this null should be read as "BRAF-mutant-line pattern, not specific to ATC"; the secondary-set result; the gates table.

## 8. Gating positive controls (all must pass for the test to count; computed in `--run` with the same data)
* **G1 line quality (each of the 3 ATC lines):** median score of the Hart positive controls present in the matrix (95 of 217 are present as rows) `<= -0.50` AND absolute median of the Hart negative controls present (281 of 926) `<= 0.15`.
* **G2 BRAF (pan-cancer):** BRAF score in non-thyroid BRAF V600E lines (n = 40) vs non-carrier non-thyroid lines: delta `<= -0.25` and one-sided Mann-Whitney `p <= 0.001`.
* **G3 KRAS (pan-cancer):** KRAS in non-thyroid KRAS hotspot lines (G12/G13/Q61; n = 74) vs the other non-thyroid lines: delta `<= -0.25`, `p <= 0.001`. (Carriers also carrying BRAF V600E are not removed; it is a coarse gate.)
* **G4 BRAF in the ATC lines:** mean BRAF score of the 3 ATC lines minus the mean of non-carrier non-thyroid lines `<= -0.20` (BRAF dependency is the expected BRAF-V600E phenotype in these lines).
Thresholds are the preparer's, set from general knowledge of the scale and not from the matrix; I have not seen whether they are attainable in DEMETER2 (open decision for the reviewer, section 12). A gate failure gives UNINFORMATIVE; tables are still written.

## 9. Power (honest)
* **Design limit:** n = 3 ATC lines. The set-level shift is a mean over 12 gene-by-line values; its noise comes mostly from line-to-line differences.
* **Synthetic power of the full rule** (selftest, 3 ATC lines vs 400 reference lines in 20 lineages, 4 genes shifted equally in all 3 lines, 100 trials per cell, B_GENE 1,500, B_LINE 600; sigma = assumed per-gene per-line SD of the score in DEMETER2-like units, NOT measured):

| sigma \ true shift | 0.00 | -0.10 | -0.20 | -0.30 | -0.40 |
|---|---|---|---|---|---|
| 0.15 | 0.02 | 0.46 | 0.97 | 0.99 | 1.00 |
| 0.25 | 0.03 | 0.21 | 0.69 | 0.95 | 0.99 |
| 0.35 | 0.01 | 0.10 | 0.33 | 0.63 | 0.94 |

The type-I rate under no effect is 0.01-0.03 (the intersection rule is conservative). The real sigma of the DRIVE scores is unknown to me; `--power` (not run) estimates the noise of random non-hypothesis genes (never H, never the secondary set) on the real matrix and reports power at shifts -0.10 to -0.40, and `--run` repeats it for the verdict. **Reference true shift for the verdict: -0.20** (about half of the discovery Chronos shifts of -0.30 to -0.49, allowing for winner's curse and attenuation of RNAi effects; an assumption). Expect power well below 0.9 unless sigma is near 0.15.
* **What a negative result means:** at moderate noise the test cannot exclude a true shift of -0.10 to -0.20; it is a weak test in both directions.

## 10. Outcomes
* **REPLICATED:** gates pass and the section 6 rule is met. Meaning only: the post hoc pattern is also seen with a second technology in three of the same lines; if the BRAF-coherent flag is false the result may reflect BRAF-V600E-mutant line biology rather than ATC.
* **NOT REPLICATED:** gates pass, rule not met, and the estimated power at a true shift of -0.20 is >= 0.50.
* **UNINFORMATIVE:** any gate fails, any H gene is missing or has a missing value, or the rule is not met and the estimated power at -0.20 is < 0.50.
The secondary set is read only if the primary is REPLICATED ("supports" or "does not support"); otherwise it is descriptive. No outcome supports a target, drug or therapeutic claim.

## 11. What will NOT be claimed
No claim of novelty, of a therapeutic target, of ATC specificity beyond the stated contrasts, or of independent biological validation (same lines). No claim from an UNINFORMATIVE result. No change to H, thresholds or sets after `--run`; further analyses are labelled post hoc. A failed replication does not refute the discovery hint (modality difference, n = 3, 7,975-gene coverage); a successful one does not confirm it (same lines, shared line-specific biology).

## 12. Open decisions for the reviewer (flagged, not resolved)
1. Whether to run `--power` before freezing (reads only non-hypothesis genes) and to change thresholds in light of the measured noise.
2. Gate thresholds (G2-G4) and the floor -0.10 are untested on this scale; a gate could void the run on a technicality. Alternative: require 3 of 4 gates.
3. Whether to require both nulls (current) or only the lineage-coherent null; whether the BRAF-coherent null should be decisive instead of descriptive (it would make the test even weaker).
4. Secondary set source (KEGG, fetched live from the KEGG REST service, local copy frozen). An alternative is a GMT already in `data/genesets/`; none contains an obviously equivalent focal-adhesion set at the 2026.1 MSigDB release (the C2 CGP and Hallmark files there were not searched for this).
5. Whether Cell Model Passports/Project Score being thyroid-free should be stated in the report as a negative finding, and whether the audit files should be hashed in the freeze.
6. The BioGRID ORCS audit was incomplete (truncated download, no cell-line field in the screen files); the claim "no other multi-line ATC CRISPR matrix" rests on web search and the DepMap/Sanger metadata, not on a complete ORCS cell-line index.
7. "SW579 as non-ATC" and BCPAP exclusion are my labels from DepMap/Cell Model Passports metadata.

## 13. Run and reproduce
`python3 -I scripts/EXPLORATORY_atc_adhesion_replication_analyse.py --selftest` (synthetic only; ~1 min);
`python3 -I scripts/EXPLORATORY_atc_adhesion_replication_analyse.py --check` (hashes, line matching, counts, control availability, independence audit; no statistic for H or the secondary set; score values not read);
`python3 -I scripts/EXPLORATORY_atc_adhesion_replication_analyse.py --power` (non-hypothesis genes only);
after freezing: `python3 -I scripts/EXPLORATORY_atc_adhesion_replication_analyse.py --run --prereg-sha256 <sha256 of this file>`; refuses unless the argument equals both the value in `notes/PREREG_ATC_ADHESION_REPLICATION.sha256.txt` and the file's actual sha256, and all section 3 hashes match. Outputs: `results/EXPLORATORY_atc_adhesion_replication/{summary.json,gates.csv,primary_per_gene_descriptive.csv}`.

## 14. Files
`scripts/EXPLORATORY_atc_adhesion_replication_analyse.py` (sha256 recorded at freeze); this file. Data directories (git-excluded): `data/depmap_demeter2_fs6025238_drive/`, `data/depmap_demeter2_fs6025238_meta/`, `data/kegg_hsa04510_20261208/`, `data/depmap_projectscore_ceres_fs9116732/`, `data/sanger_cmp_model_list_2026/`, `data/biogrid_orcs_screens_index/` (truncated, unused; may be deleted).

## 15. Reviewer decisions at freeze (made before any hypothesis-gene value was read)
* Open decisions of section 12 are resolved by keeping the draft as written: both nulls are required, the gate thresholds and the -0.10 floor stand, and the frozen local KEGG copy is the secondary set. If a gate fails the outcome is "uninformative", not "not replicated".
* `--power` was run once before freeze (it reads only non-hypothesis genes): measured noise SD of the 4-gene, 3-line shift = 0.0699; critical value -0.121; power 0.363 / 0.699 / 0.909 / 0.996 at true shifts of -0.10 / -0.15 / -0.20 / -0.30. This replaces the assumed-noise figures of section 9 as the power statement.
* Scope reminder: the three RNAi lines are the same lines as in the discovery screen and are all BRAF-V600E. A "replicated" outcome would be a cross-modality technical replication in those lines, not independent biological replication and not evidence about ATC as a whole.
