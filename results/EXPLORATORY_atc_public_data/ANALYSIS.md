# EXPLORATORY: public-data analyses of anaplastic thyroid cancer (ATC) cell lines and tumours

Status: EXPLORATORY, hypothesis-generating only. Three pre-registered, already-run, committed analyses are summarised here. Nothing was re-run or re-analysed for this write-up; every number below is copied from the result files listed in section 7 and the frozen pre-registrations. No therapeutic, clinical or novelty claim is made.

## 1. Bottom line

None of the three analyses produced a finding that survives its own calibration. The CRISPR screen found three weakly ATC-selective genes (FERMT2, BRAT1, TLN1), none at the strict tier, and that count is not above what random cell-line sets give. Of 11 candidates carried into patient-tumour expression data, one (ITGB5) met the primary rule, which is about what random genes give, and none met the full rule. Across five drug screens, no drug was selective for ATC in two independent screening families. The only signal that looks strong, sensitivity of ATC lines to MEK and BRAF/RAF inhibitors in one screen (GDSC1), is consistent with the BRAF/RAS genotype of the lines in the panel (not tested within ATC), it behaves as the positive control for the method rather than a discovery, and it did not reach the selectivity threshold in the other screens. A weak adhesion/integrin thread (a post hoc grouping, not pre-specified; FERMT2, TLN1, ITGB5, a FAK inhibitor hit in one screen) is recorded as a non-replicated, not-above-chance observation. The honest summary is: positive controls work, the ATC-specific searches are null, and nothing here is a basis for a target or a treatment claim.

## 2. What was tested and why

All three tracks have a pre-registration in `notes/` with a frozen SHA-256 companion. I re-hashed each .md file and all three match the companion value. All three documents describe themselves as "DRAFT ... for the reviewer to freeze" in their own header text, although the companion hash files and the freeze commits exist. The titles of the dependency and patient-expression pre-registrations both read "PRE-REGISTRATION VI", which is a mislabel (another pre-registration, `PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md`, also carries "VI"); it is noted here and not fixed.

### Track 1: CRISPR dependencies (DepMap)
- Question: which genes are more essential in ATC lines than in 1,167 non-thyroid lines, excluding pan-essential genes?
- Data: DepMap Public 24Q4 (Chronos gene effect), 1,178 models, 17,087 complete-case genes of 17,916 (829 dropped for missing values). DGIdb dump dated 2024-06-10 for druggability annotation only.
- Lines: 11 thyroid models have CRISPR data. Primary set = 7 ATC lines (CAL-62, BHT-101, 8305C, 8505C, MB-1, ASH-3, HOTHC). Secondary = all 11 thyroid. Exploratory strata = 5 BRAF-V600E thyroid lines, 4 RAS-mutant thyroid lines.
- Rule: not pan-essential, delta <= -0.30, mean <= -0.50, at least half of lines dependent; screening tier adds Mann-Whitney p <= 0.01, strict tier adds BH q <= 0.05. Calibrated against 2,000 random line sets, "mixed" and "lineage-coherent". Seed 20261301.
- Pre-registration SHA-256: `40a5edba94b5e5cac509abaffa915ec5820c708b9e236b084a36f9b3234dbc0e` (`notes/PREREG_ATC_DEPENDENCIES.md`).

### Track 2: patient-tumour expression of the Track 1 candidates
- Question: are the 11 dependency-derived candidates (every gene in any Track 1 screening list, nothing added or removed; this selection rule is not in the pre-registration, which says candidates are "supplied later", but in the header of `EXPLORATORY_candidates_batch1_dependency_track.tsv`, committed before scoring) higher in ATC than normal thyroid in bulk cohorts and detected in malignant cells of ATC single-cell data?
- Data (GEO and Human Protein Atlas v25): bulk GSE33630 (ATC 11, PTC 49, matched non-tumour 45; discovery), GSE126698 (RNA-seq; ATC 10, PTC 6, FTC 6, non-transformed 6), GSE65144 (ATC 12, normal 13), GSE76039 (ATC 20, PDTC 17; context only); single cell GSE193581 (author labels; 7 of 10 ATC samples eligible with >= 50 malignant cells) and GSE232237 (descriptive only). Gene universe 15,911.
- Rule: B1 = up vs normal (log2FC >= 1, discovery q < 0.05 plus one replication p < 0.05; expressed in ATC with median at or above the 40th percentile; no cohort significantly down, i.e. log2FC <= -1 with p < 0.05); SC = detected in >= 5% of malignant cells in >= 4 eligible samples and not non-malignant-dominant; PRIMARY = B1 and SC; FULL = PRIMARY and B2 (up vs PTC: log2FC >= 0.585, GSE33630 q < 0.05 and GSE126698 p < 0.05). List-level result compared with an expression-decile-matched random-gene null (10,000 draws, seed 20261231 + 7).
- Pre-registration SHA-256: `2acfe49974414915c57f20a5434345c191e0ece256cec6106598cca603d03035` (`notes/PREREG_ATC_PATIENT_EXPRESSION.md`).

### Track 3: drug sensitivity (public screens)
- Question: which drugs and target classes are more active in ATC (primary) or all thyroid (secondary) lines than in non-thyroid lines, replicated across independent screening families?
- Data: GDSC1 and GDSC2 (release 8.5, 27 Oct 2023), PRISM Repurposing 20Q2 primary (single dose) and secondary (multi-dose), CTRPv2 (third-party PharmacoSet processing, Zenodo 3747829), Cell Model Passports mutations (file dated 2025-03-18), DepMap 26Q3 `Model.csv` for line identity only.
- Lines (thyroid / ATC): GDSC1 15 / 7, GDSC2 15 / 7, PRISM primary 9 / 4, PRISM secondary 9 / 4, CTRPv2 10 / 4. Entries per screen: 402, 295, 5,274, 1,663, 544. Only 410 drug keys are testable in two or more families.
- Rule: per entry, probability of superiority theta >= 0.80, robust delta >= 0.5, exact permutation BH q < 0.10, plus a solid-tumour-only background check. Families: GDSC (GDSC2 preferred over GDSC1), PRISM (secondary preferred), CTRPv2. A lead needs selectivity in >= 2 families, and only families whose screen passes BRAF/MEK positive-control gates may vote. Seed 20261230.
- Pre-registration SHA-256: `d60ab57b1f539f2975c8c00969147c9c09e76c43cc202517199d03035b713c35` (`notes/PREREG_ATC_DRUG_SENSITIVITY.md`).

## 3. Results

### 3.1 Track 1: CRISPR dependencies

Positive controls (all pass; any failure would have voided the analysis):

| level | gene | test lines | delta | BH q |
|---|---|---|---|---|
| G1 pan-cancer | BRAF | 75 BRAF V600E lines | -1.008 | 1.5e-37 |
| G1 | KRAS | 176 KRAS-hotspot lines | -1.225 | 3.7e-84 |
| G1 | NRAS | 56 NRAS-hotspot lines | -1.246 | 9.3e-30 |
| G1 | SOX10 | 66 melanoma lines | -1.158 | 7.9e-26 |
| G1 | MITF | 66 melanoma lines | -0.371 | 2.3e-15 |
| G2 thyroid | BRAF | 5 BRAF thyroid lines | -0.998 | n/a |
| G2 | NRAS / KRAS | 3 NRAS lines / CAL-62 | -0.972 / -1.532 | n/a |

Screening-tier genes and calibration (strict tier: 0 genes in every contrast):

| contrast | n lines | screening genes | mixed null median / p (null >= obs) | lineage-coherent null median / p |
|---|---|---|---|---|
| primary ATC | 7 | 3 (FERMT2, BRAT1, TLN1) | 1 / 0.164 | 6 / 0.767 |
| all thyroid | 11 | 2 (GPI, FERMT2) | 0 / 0.072 | 5 / 0.814 |
| BRAF thyroid | 5 | 7 | 2 / 0.074 | 6 / 0.441 |
| RAS thyroid | 4 | 2 (NRAS, BRAT1) | 3 / 0.741 | 7 / 0.929 |

The pre-registered criterion for "more selective dependencies than chance" was an observed count above the lineage-coherent null at p <= 0.05. It is not met for any contrast. The lineage-coherent 95th percentile for the primary contrast is 32 genes against 3 observed.

The three primary screening genes (all BH q = 0.972, i.e. nowhere near FDR significance; all pass leave-one-out and TP53-mutant-reference flags). Under section 6 of the pre-registration these three genes formally qualify as per-gene "leads" (screening tier with both flags true), but the global criterion fails (lineage-coherent null p 0.767), so the list as a whole is not above chance:

| gene | mean Chronos ATC / reference | delta | lines dependent | Mann-Whitney p | DGIdb |
|---|---|---|---|---|---|
| FERMT2 | -1.10 / -0.61 | -0.49 | 7 of 7 | 0.0033 | not druggable genome, 0 drugs |
| BRAT1 | -0.79 / -0.40 | -0.38 | 5 of 7 | 0.0059 | kinase flag, 0 drugs |
| TLN1 | -0.68 / -0.35 | -0.33 | 4 of 7 | 0.0054 | druggable-genome flag, 0 drugs |

BRAF stratum (n = 5), the 7 screening genes: BRAF (delta -0.94), MAP2K1 (-0.61), GPI, MIOS, ITGB5 (-0.39, 4 of 5 lines dependent, p 0.0093, q 0.964), DDX19A, UBIAD1. The RAS stratum recovers NRAS (delta -0.69). So the BRAF stratum recovers BRAF and MAP2K1, the expected pathway genes; the others in that list are not distinguished from noise by the null. In the primary ATC contrast BRAF and MAP2K1 do not pass (BRAF delta -0.37, mean -0.48, 3 of 7 lines dependent; MAP2K1 delta -0.29, 2 of 7), consistent with only 3 of 7 ATC lines being BRAF-mutant. PTK2 (FAK) ranks 27th by delta in the primary contrast (delta -0.30, p 0.0099) and just misses the screening tier; TLN1 ranks 18th and FERMT2 1st.

### 3.2 Track 2: patient-tumour expression

Pipeline controls pass (thyroid-differentiation genes 8/8 down in all three bulk cohorts; proliferation genes 10/10 up, 9/10 pass B1; immune/endothelial negatives 5/5 fail SC; housekeeping genes 4/4 detected; non-expressed negatives 0/6 pass B1). Random-gene calibration among 9,575 expressed genes: B1 8.86%, B2 4.00%, SC 78.66%, PRIMARY 4.87%, FULL 1.71%. Cell-cycle and EMT gene sets pass PRIMARY at 23-42%, so a list enriched for those classes would pass at 5-9 times the random rate.

Candidate results (11 of 11 testable; log2FC = ATC minus normal in each cohort):

| gene | B1 | B2 | SC | PRIMARY | log2FC GSE33630 / GSE126698 / GSE65144 | pooled malignant-cell detection |
|---|---|---|---|---|---|---|
| ITGB5 | yes | no | yes | yes | 1.69 / 1.22 / 1.82 | 0.30 |
| GPI | no | yes | yes | no | 0.52 / 0.92 / 0.84 | 0.62 |
| FERMT2 | no | no | yes | no | 0.63 / -1.21 / 0.74 | 0.51 |
| TLN1 | no | no | yes | no | 0.47 / 0.96 / 0.105 | 0.63 |
| NRAS | no | no | yes | no | 0.61 / -0.07 / 0.85 | 0.30 |
| MAP2K1 | no | no | yes | no | 0.77 / 0.12 / 0.83 | 0.22 |
| BRAF | no | no | yes | no | -0.94 / -1.63 / -0.56 | 0.37 |
| BRAT1, DDX19A, MIOS, UBIAD1 | no | no | yes | no | mixed signs, none >= 1 in discovery | 0.16 to 0.26 |

List-level result: PRIMARY passes observed 1, expected under matched random genes 0.60 (null 95th percentile 2), Monte Carlo p = 0.46. FULL passes observed 0, expected 0.20, p = 1.0. So the one PRIMARY pass is what chance gives. Points a sceptical reader should see: (i) SC is almost non-discriminating here (11 of 11 pass against a 78.7% random pass rate); (ii) for ITGB5 the fibroblast detection fraction (0.36) is higher than the malignant-cell fraction (0.30), it passes SC only because the specificity ratio is 0.83 (threshold 0.5), and it is expressed in 46 of 50 non-thyroid HPA tissues at >= 10 nTPM; (iii) FERMT2 is modestly higher (log2FC 0.6-0.7, below the 1.0 bar) in two cohorts and down 2.3-fold in the RNA-seq cohort; (iv) three of the 11 candidates (BRAF, MAP2K1, NRAS) are known pathway genes and fail on magnitude or direction.

### 3.3 Track 3: drug sensitivity

Gates (all five screens informative; sign gate = Spearman rho of score vs -log IC50 on 20,000 cells, not applicable to PRISM primary):

| screen | ATC tests | ATC selective entries | rho | BRAF-inhibitor median theta (entries) | MEK-inhibitor median theta (entries) |
|---|---|---|---|---|---|
| GDSC1 | 354 | 14 | 0.748 | 0.915 (4) | 0.785 (7) |
| GDSC2 | 278 | 0 | 0.749 | 0.933 (3) | 0.787 (5) |
| PRISM primary | 5,244 | 0 | n/a | 0.824 (7) | 0.747 (9) |
| PRISM secondary | 1,130 | 0 | 0.913 | 0.866 (8) | 0.772 (12) |
| CTRPv2 | 298 | 0 | 0.845 | 0.904 (4) | 0.795 (2) |

Leads: 0 for ATC and 0 for all-thyroid. For all-thyroid, 2 GDSC1 entries are selective (selumetinib theta 0.84, q 7.0e-4; dabrafenib theta 0.81, q 1.2e-3) and no other screen has any.

The 14 selective ATC entries are all in GDSC1 (12 distinct drugs): 7 MEK-inhibitor entries (refametinib x2, CI-1040, PD0325901, selumetinib x2, trametinib; these are all 7 of the GDSC1 MEK entries), dabrafenib, RAF_9304, (5Z)-7-oxozeaenol, the FAK inhibitor PF-562271, obatoclax, epothilone B, GSK1059615. theta ranges 0.805 to 0.925, q 0.0023 to 0.046. Lead status is assigned per drug using the family-preferred entry (GDSC2 over GDSC1), which is why only 6 drugs carry a status other than not_selective: 4 "selective in one family, not replicated" (CI-1040, PF-562271, GSK1059615, epothilone B) and 2 "single-screen, unreplicable" (oxozeaenol, RAF_9304; tested in no second family). Several other GDSC1 hits have GDSC2 entries that miss the bar; others are not in GDSC2:

| drug | GDSC1 theta (q) | GDSC2 theta (q) | PRISM / CTRPv2 |
|---|---|---|---|
| trametinib | 0.905 (0.0023) | 0.781 (0.213) | PRISM sec. 0.648 (0.85) |
| selumetinib | 0.839 / 0.896 | 0.760 / 0.789 (0.213) | PRISM sec. 0.78 and 0.56 (>= 0.83) |
| PD0325901 | 0.866 (0.0059) | 0.786 (0.213) | PRISM sec. 0.713 (0.85) |
| refametinib | 0.876 / 0.925 | 0.753 (0.213) | PRISM prim. 0.800 (0.59) |
| dabrafenib | 0.889 (0.0034) | 0.692 (0.480) | PRISM sec. 0.84 and 0.70 (>= 0.83) |
| PF-562271 (FAK) | 0.872 (0.0051) | not in GDSC2 | PRISM sec. 0.366, prim. 0.479 (q 1.0) |
| CI-1040 / PD-184352 | 0.884 (0.0036) | not in GDSC2 | PRISM sec. 0.800 (0.83) |

So the MEK and BRAF GDSC2 values point the same direction (theta 0.69 to 0.79) but fall below the pre-registered theta 0.80 and q 0.10 thresholds; this is a sub-threshold concordance (post hoc, descriptive), not a replication under the rule. Random-set calibration (20 random non-thyroid sets of 7 lines per screen) gave mean selective calls of 0.30 (GDSC1, maximum 4), 0 (GDSC2), 0.20 (PRISM primary), 0.05 (PRISM secondary), 0 (CTRPv2). The 14 GDSC1 calls exceed that, but they are not independent: 7 are one drug class.

Class-level enrichment, ATC set (BH q < 0.10 within family, axis; class = a token carried by >= 5 drugs; descriptive, tests are not independent):
- Targets axis: GDSC MEK1/MEK2 (5 drugs, mean theta 0.79 vs 0.49, q 0.0015), ERK1 (q 0.028), ERK2 (q 0.0093), BRAF (q 0.068), MTOR (q 0.074), BRD2 (q 0.0031), BRD4 (8 drugs, 0.72 vs 0.49, q 6.7e-4). CTRPv2 MAP2K1/MAP2K2 (7 drugs, 0.73 vs 0.46, q 1.2e-4). PRISM: none on the targets axis.
- Mechanism axis: GDSC "ERK MAPK signaling" (19 drugs, 0.69 vs 0.49, q 7e-6), "chromatin other" (12, q 1.4e-4), chromatin histone acetylation (q 0.086), protein stability and degradation (q 0.086); CTRPv2 MEK1/2 inhibitors (q 1.3e-4) and BET inhibitors (q 0.012); PRISM tubulin polymerization inhibitors (32 drugs, q 0.014) and adrenergic receptor agonists (81, q 0.057).
- The same target token does not appear in two families (GDSC uses MEK1, CTRPv2 uses MAP2K1), so the pre-registered "replicated enriched class" criterion is not literally met; the tokens are synonyms, but reading that as agreement is post hoc and the criterion is not met. The BRD4/chromatin enrichment is GDSC-only on the targets axis.

Join to the dependency track (frozen rule): D1 = the 3 screening genes (FERMT2, BRAT1, TLN1); no tested drug carries any of them as an annotated target, so the dependency-first table is empty. D2 = the 50 top non-pan-essential genes by delta without filter; 14 of those 50 have a tested drug with an annotated target (ASNS, BRAF, CDH2, CREBBP, JUN, MAP2K1, MAPK1, MARK3, NPEPPS, PKN2, PTK2, PTPN1, RELA, TP53). Of 331 drugs tested in >= 2 families with an annotated target, 24 are "concordant" with D2; of the 4 single-family-selective drugs, 2 are (CI-1040 with MAP2K1, PF-562271 with PTK2). The Fisher test is not computable because there are 0 replicated leads, so D2 is descriptive only. Target annotations are the screens' own and may be incomplete.

Other FAK (PTK2) inhibitors tested did not behave like PF-562271: defactinib theta 0.44, PF-431396 0.44, NVP-TAE226 0.48, ENMD-2076 0.43, Y-11 0.31 (PRISM, 4 ATC lines), PF-573228 0.60 (CTRPv2). This comparison is post hoc and descriptive.

## 4. Cross-track reading

- MAPK/MEK sensitivity is consistent with the BRAF/RAS genotype of the lines, not a discovery; whether it is genotype-driven was not tested within ATC (the panels contain no MAPK-wild-type ATC contrast). Three of seven ATC lines are BRAF V600E and three carry RAS hotspots in the CRISPR panel; the BRAF stratum recovers BRAF and MAP2K1, the pan-cancer controls pass in every screen, and the MEK/ERK class enrichment points the same way. These results mainly show that the pipelines can detect a strong effect.
- The adhesion/integrin thread is a post hoc grouping, weak and unreplicated. Pieces: FERMT2 and TLN1 are ATC screening genes in CRISPR (q 0.97, count not above null); ITGB5 is a BRAF-stratum screening gene (n = 5) and the single PRIMARY pass in patient expression (at chance rate, with higher fibroblast than malignant-cell detection); PTK2 sits in D2 but misses the screening tier; a FAK inhibitor is selective in GDSC1 only, with no support in PRISM (theta 0.37) and with other FAK inhibitors not selective. FERMT2 expression disagrees between cohorts. These observations came from different line sets and different data layers, they do not converge on a pre-specified claim, and the statistics provide no basis to say the thread is above chance. It is recorded because it was the visible overlap, not because it was confirmed.
- The tracks are not independent evidence: Track 1 and Track 3 share most ATC lines (8305C, 8505C, BHT-101, CAL-62, ASH-3 are in both), Track 2 consumes Track 1's lists, and GDSC, PRISM and CTRPv2 overlap heavily in cell lines.

## 5. Limitations

- Very small ATC sample: 7 lines in CRISPR and GDSC, 4 in PRISM and CTRPv2. The Track 1 strict tier is attainable only for near-perfect separation; strata with 4 to 5 lines cannot reach it. Track 3 power simulations (synthetic) put power at 5-45% when only a genetic subset of ATC lines responds, so the nulls are weak evidence of absence.
- Genotype heterogeneity within the ATC panel (BRAF-mutant, RAS-mutant, neither) means subset-restricted dependencies are largely out of reach by design.
- Line identity and provenance: the pre-registrations take DepMap labels as given. Track 1 states that identity and provenance literature of individual thyroid lines was not reviewed; Track 3 notes that DepMap records K5 as a GLAG-66 derivative. Cross-contamination or misidentification of thyroid lines was not assessed in any track, so "ATC line" means "labelled ATC in DepMap".
- Cell lines are not patients: culture selection is a stated limitation of the pre-registrations. Track 2 uses patient tissue but the bulk comparator in GSE33630 is matched non-tumour tissue from PTC patients, confounded with collection site (ATC from France and Belgium, controls from Ukraine); two of the three B1 cohorts (GSE33630, GSE65144) share the GPL570 platform; cohort independence is assumed, not verified; GSE148673 and GSE193581 share contributors; bulk "up in ATC" can reflect immune infiltration (LYZ passes B1 as a control).
- Multiplicity: BH is applied within each contrast or screen only. Four dependency contrasts, ten drug (screen, set) analyses, and the three tracks are not corrected against each other. The screening tier is nominal by design and relies on the empirical nulls.
- Choices made by the preparers and disclosed in the pre-registrations: thresholds were set without tuning to the data except that the Track 2 single-cell detection bar was lowered from 10% to 5% and several control genes and mappings were changed after seeing control output (before any candidate list existed); 829 genes were dropped from Track 1; CTRPv2 is a third-party processing; PRISM 20Q2 is not the newest release; DepMap 24Q4 (CRISPR) and 26Q3 (drug-line identity) differ; DGIdb and drug-target annotations are coarse and a target match is not mechanism.
- The Track 3 `EXPLORATORY_summary.json` records `input_sha256` as null, so the drug-screen input hashes are available only in the pre-registration text and not in the result summary.
- No wet-lab validation exists for any item in this document.

## 6. What would be worth doing next

1. Nothing above justifies target or drug development. The most defensible action is to keep the null results on record as they are.
2. If the adhesion thread is of interest for independent reasons, test it once, with a decision rule written beforehand: knockdown or knockout of FERMT2, TLN1 and ITGB5 in several ATC lines against non-ATC thyroid and non-thyroid controls, and a panel of several FAK inhibitors rather than one compound. A single-compound GDSC1 hit with non-selective siblings is the weakest possible starting point.
3. Obtain more ATC models and a newer CRISPR release (the 26Q3 model table lists 13 ATC models, but no matching CRISPR matrix was available here) and add a lineage- or TP53-matched reference; re-register before re-running.
4. For patient expression, use a cohort with healthy-thyroid comparators from one site and single-cell data with more malignant cells per tumour, and replace the near-uninformative SC rule with a stricter specificity requirement.
5. Genotype-aware analysis (BRAF- vs RAS-mutant ATC) needs more lines than are public; it should not be attempted on 3 to 4 lines per arm.

## 7. File index

Pre-registrations and hashes (`notes/`): `PREREG_ATC_DEPENDENCIES.md` / `.sha256.txt`; `PREREG_ATC_PATIENT_EXPRESSION.md` / `.sha256.txt`; `PREREG_ATC_DRUG_SENSITIVITY.md` / `.sha256.txt`.

Track 1, `results/EXPLORATORY_atc_dependencies/`: `summary.json` (config, controls, nulls); `positive_controls.csv`; per contrast (`primary_ATC`, `secondary_all_thyroid`, `exploratory_BRAF_thyroid`, `exploratory_RAS_thyroid`): `*_all_genes.csv.gz`, `*_all_passing.csv`, `*_top50_passing.csv`, `*_top50_by_delta_no_filter.csv`, `*_watchlist.csv`; `design_inputs/` (`data_manifest.csv`, `thyroid_lines_with_crispr_and_drivers.csv`, `check_info.json`). Script: `scripts/EXPLORATORY_atc_dependencies_analyse.py`.

Track 2, `results/EXPLORATORY_atc_patient_expression/`: `EXPLORATORY_summary.json`; `EXPLORATORY_candidate_scores.tsv`; `EXPLORATORY_candidates_batch1_dependency_track.tsv`; `EXPLORATORY_control_genes.tsv`; `EXPLORATORY_input_sha256.txt`. Scripts: `scripts/EXPLORATORY_atc_patient_expression_{fetch,prepare,analyse}.py`.

Track 3, `results/EXPLORATORY_atc_drug_sensitivity/`: `EXPLORATORY_summary.json`; `EXPLORATORY_leads_{ATC,THY}.csv`; `EXPLORATORY_family_calls_{ATC,THY}.csv`; `EXPLORATORY_per_entry_{ATC,THY}_{GDSC1,GDSC2,PRISM_primary,PRISM_secondary,CTRPv2}.csv`; `EXPLORATORY_class_enrichment_{ATC,THY}.csv`; `EXPLORATORY_positive_controls_{pancancer,thyroid_descriptive}.csv`; `EXPLORATORY_calibration_random_sets.csv`; `EXPLORATORY_strata_*_descriptive.csv`; `EXPLORATORY_watchlist_drugs_{ATC,THY}.csv`; `EXPLORATORY_drug_target_table.csv`; `EXPLORATORY_join_{ATC,THY}_{D1,D2}[_dependency_first].csv`; `coverage/` (screen coverage, thyroid line tables, genotype flags); `power/EXPLORATORY_power_simulation_synthetic.csv`. Script: `scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py`.

Git references for the frozen states: pre-registration freezes `b2bba65` (dependencies), `01120ad` (patient expression), `11b1199` (drug sensitivity); result commits `13c8fdf` (dependencies), `c1ad851` (patient expression), `69b5689` (drug sensitivity).
