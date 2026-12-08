# PRE-REGISTRATION VI — Selective CRISPR dependencies of anaplastic (and other) thyroid cancer cell lines in DepMap

**Status:** DRAFT for the reviewer to freeze BEFORE the analysis is run on the real matrix. EXPLORATORY and hypothesis-generating only; no clinical claim.
Prepared by an AI assistant (Claude Code) for Raidh at $0 (CPU, public data). Nothing was published, committed or pushed. This file carries no `.sha256`; the reviewer freezes it.
Repo state at preparation: HEAD `4148c97eaeecd62acc34f314063d3691d9305b6c` plus new untracked files (section 14).

## 0. What is already known, and what is not
Known at preparation (design inputs only): the release and file hashes (section 2), the matrix shape, which thyroid lines have CRISPR data and their DepMap labels, their somatic driver calls (read from the mutation table), the sizes of the genotype sets used for controls, the number of genes with missing values, and the power properties of the tests (section 9).
**Not computed and not viewed:** any per-gene statistic comparing thyroid lines with other lines, any Chronos value of any gene in any thyroid line, any positive-control outcome. The only commands run on the real matrix were: read the header and the row index, count missing values (per matrix, per gene and per line), and the script's `--check` mode (which asserts line membership and writes the two design tables below). The selftest runs on synthetic data only.

## 1. Question
Which genes do anaplastic thyroid cancer (ATC) cell lines depend on more than other cancer cell lines do, according to genome-wide CRISPR knockout screens in DepMap, and are any of them non-pan-essential and annotated as druggable? Outputs are ranked leads for wet-lab follow-up (for example in 8505C and CAL-62, the ATC lines already used in this project). The same question is asked for all thyroid carcinoma lines (secondary) and for BRAF-mutant and RAS-mutant thyroid lines (exploratory).

## 2. Data (frozen by sha256)
Release: **DepMap Public 24Q4** (figshare article 27993248, "DepMap 24Q4 Public", posted 2024-12-10, CC BY 4.0, from `api.figshare.com`/`ndownloader.figshare.com`; md5 of every file matched the figshare record). This is the newest release I could actually download (see section 12); the repo's own official 26Q3 `Model.csv` has no CRISPR matrix next to it.
Local copies are under `data/depmap_24q4_*/` and `data/dgidb_*/`; both are excluded through `.git/info/exclude` (not a tracked file); the two large matrices must never be committed.

| item | path | bytes | sha256 |
|---|---|---|---|
| CRISPR gene effect (Chronos), 1,178 models x 17,916 genes | `data/depmap_24q4_CRISPRGeneEffect/CRISPRGeneEffect.csv` | 428,678,699 | `3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b` |
| CRISPR gene dependency probabilities (downloaded, NOT used in the analysis; same rows and columns as the effect file) | `data/depmap_24q4_CRISPRGeneDependency/CRISPRGeneDependency.csv` | 421,115,594 | `76f2df90bc2a0d70bac667dda83a052d04a1220cdc70e01ce0f6508d59ebea40` |
| Model annotation | `data/depmap_24q4_Model/Model.csv` | 645,696 | `b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa` |
| common essentials (inferred), 1,523 genes | `data/depmap_24q4_CRISPRInferredCommonEssentials/CRISPRInferredCommonEssentials.csv` | 20,795 | `0352de5335ae3bf72250dd136d1b0df87a6b72f653df34c2560cce17c0e7d928` |
| Achilles common-essential controls, 1,247 genes | `data/depmap_24q4_AchillesCommonEssentialControls/AchillesCommonEssentialControls.csv` | 17,015 | `a1a48ad516011c521b1981769e2f78de84d1410371f8517a7428349be6e6b98a` |
| somatic mutations (driver annotation, TERT promoter calls) | `data/depmap_24q4_OmicsSomaticMutations/OmicsSomaticMutations.csv` | 338,945,382 | `92e86ab6a8457ef99908daf2a2c82d9529320e23cd6c6b7adc128adc1e0f41c8` |
| DGIdb interactions (druggability annotation) | `data/dgidb_interactions/interactions.tsv` | 12,178,745 | `08af778126a4f22a10fddb7fe06745df07f068ce76c016fe22c59c524ef3de9c` |
| DGIdb gene categories | `data/dgidb_categories/categories.tsv` | 1,557,934 | `946c513cd3ed9c94e36b24681d42e1e598aa7edfac8d3461ffa283504657f3db` |

Also downloaded and hashed but unused (all under `data/depmap_24q4_*/`): `OmicsSomaticMutationsMatrixHotspot.csv` (`6444ce819a28d4228ff7b748e309611c5830c551620d8d2c7f86052e2675e3d8`), `OmicsSomaticMutationsMatrixDamaging.csv` (`1b33be5c3bebf30f52421384e268016afbd5e2257b75d65cfe2c09e21daba0f9`), `CRISPRScreenMap.csv` (`668347965c7d5283da79ef7b6d315951d0cf6c5313551305971e8eec9503b3be`), `OmicsProfiles.csv` (`0bb19ee57935d4b213d378a4db9caacaa1db7318a63ae81485d84f91c20a3bf2`), `OmicsDefaultModelProfiles.csv` (`096a96c39d88374cb7c37058816e6cde29d6617b820b8a14d33ae9dd821c6dc5`), `Gene.csv` (`dfb5f74496ca17baf67f215a44f06197ddd835685813aede75754876b62b19db`), `AchillesNonessentialControls.csv` (`c7add12af5a37912997fdab0a7aabeef8d811b1ac7ee23dfcffa3a06471ce097`), `README.txt` (`f744a5cf5c112e01276e772679157aac8e85cdc4a8f6d3b86d808e3bfd332891`). Also DGIdb `genes.tsv` (`f090a58280b7f410e9e68b75bb6ea0c00c439c2ed10182eb58a46b6e2583825d`) and `drugs.tsv` (`f939ee92621125dbfca8bdae23d2086605405b8274190fc69e39104c614142d2`), unused. Expression was not downloaded (not needed).
DGIdb source: `https://dgidb.org/data/latest/*.tsv`, HTTP `Last-Modified: Mon, 10 Jun 2024`. Script-verified table of the used files: `results/EXPLORATORY_atc_dependencies/design_inputs/data_manifest.csv`.
Matrix handling: **only the 17,087 genes with no missing value in any of the 1,178 models are analysed** (829 genes with missing values are dropped and cannot be reported). 1,178 models, row index unique; 30 lineages (largest: Lung 126, Lymphoid 93, CNS/Brain 90, Head and Neck 77, Skin 74).

## 3. Line sets, fixed by name (DepMap 24Q4 `ModelID`; labels = DepMap `OncotreeSubtype`; table: `results/EXPLORATORY_atc_dependencies/design_inputs/thyroid_lines_with_crispr_and_drivers.csv`)
11 thyroid models have CRISPR data (lineage "Thyroid" in `Model.csv` = exactly these 11; the script asserts this). 14 more thyroid-lineage models in `Model.csv` (for example ML-1, FTC-238, HTC-C3, KMH-2, RO82-W-1, K5, TT and several CCLF_THYR lines) have **no** CRISPR data and are not used.

| name | ModelID | DepMap subtype | primary/met | BRAF | RAS | TP53 | TERT-promoter calls (hg38) | other coding calls (impact HIGH/MODERATE, selected genes) |
|---|---|---|---|---|---|---|---|---|
| CAL-62 | ACH-000174 | anaplastic | primary | wt | KRAS p.G12R | p.A161D | none | NF2 p.E215Ter |
| BHT-101 | ACH-000191 | anaplastic | metastatic | V600E | - | p.I251T | chr5:1295113 | APC p.G857R, ATM p.D2721N |
| 8305C | ACH-001306 | anaplastic | primary | V600E | - | p.R273C | chr5:1295135 | ATM p.Q2800Ter, NF1 splice acceptor |
| 8505C | ACH-001307 | anaplastic | primary | V600E | - | p.R248G | chr5:1295135, 1295138 | NF2 p.E129Ter |
| MB-1 | ACH-001356 | anaplastic | primary | wt | none | splice donor | chr5:1295113 | RET p.E902Q, NF1 splice acceptor |
| ASH-3 | ACH-001443 | anaplastic | primary | wt | NRAS p.Q61R | p.H179R | chr5:1295135 | PTEN p.E242GfsTer11 |
| HOTHC | ACH-002041 | anaplastic | primary | wt | NRAS p.Q61R | p.G244D | chr5:1295113 | EIF1AX splice acceptor |
| B-CPAP | ACH-000456 | poorly differentiated | primary | V600E | - | p.D259Y | chr5:1295113 | none of the listed |
| TT2609-C02 | ACH-000716 | follicular | primary | wt | NRAS p.Q61R | p.R273C | chr5:1295113 | none of the listed |
| FTC-133 | ACH-000903 | follicular | metastatic | wt | none | p.R273H | chr5:1295113 | PTEN p.R130Ter, NF1 p.C167Ter |
| IHH-4 | ACH-001528 | papillary | metastatic | V600E | none | wt | chr5:1295113 | AKT1 p.E17K |

Notes: no medullary line has CRISPR data (TT does not). No thyroid line carries a RET driver call in this table (MB-1 RET p.E902Q is a missense of unasserted function). No PIK3CA/PIK3CB call. 10 of 11 lines have an upstream TERT call at chr5:1295113 or 1295135 (to my knowledge the two canonical TERT promoter hotspot positions, C228T and C250T; the coordinates were not checked against an external source here), so TERT status cannot serve as a stratifier. `CAL62` in this project = CAL-62 (ACH-000174); `8505C` = ACH-001307. DepMap labels are taken as given; I did not review the identity or provenance literature of individual thyroid lines.
* **Primary set A (n = 7):** the 7 anaplastic lines (DepMap `OncotreeCode` THAP): CAL-62, BHT-101, 8305C, 8505C, MB-1, ASH-3, HOTHC. Genotype mix: BRAF V600E 3 (BHT-101, 8305C, 8505C), RAS-mutant 3 (CAL-62 KRAS; ASH-3, HOTHC NRAS), neither 1 (MB-1).
* **Secondary set T (n = 11):** all 11 thyroid lines above (adds B-CPAP, TT2609-C02, FTC-133, IHH-4).
* **Exploratory strata:** BRAF-V600E thyroid (n = 5: BHT-101, B-CPAP, 8305C, 8505C, IHH-4); RAS-mutant thyroid (n = 4: CAL-62, TT2609-C02, ASH-3, HOTHC). Disjoint. The script asserts that these equal the sets derived from the mutation table (BRAF `p.V600E`; KRAS/NRAS/HRAS `Hotspot` missense).
* **Reference set R (all contrasts):** all 1,167 non-thyroid models with CRISPR data. Thyroid lines outside the test set are not used as reference.

## 4. Statistic (identical code path for every contrast; `scripts/EXPLORATORY_atc_dependencies_analyse.py`)
For each gene g among the 17,087 complete genes, test lines S (n lines) against R (m lines):
1. `delta_g` = mean Chronos over S minus mean Chronos over R (negative = S more dependent).
2. `mean_S`, `n_dep` = number of S lines with Chronos <= -0.50.
3. One-sided Mann-Whitney U test, S lower than R (normal approximation with continuity correction, no tie correction since scores are continuous; checked against scipy in the selftest) -> `p`; Benjamini-Hochberg `q` over all 17,087 genes of that contrast. `auc_lower` = P(S line lower than R line).
4. **Pan-essential exclusion:** gene is pan-essential if it is in `CRISPRInferredCommonEssentials` or `AchillesCommonEssentialControls` (1,723 of the 17,087 genes), or if the median Chronos over R is <= -0.50. (Caveat: the DepMap lists were derived on all lines including the test lines.)
5. **Selection rule** (all must hold): not pan-essential; `delta <= -0.30`; `mean_S <= -0.50`; `n_dep >= ceil(0.5 n)` (4 of 7, 6 of 11, 3 of 5, 2 of 4).
   * **Screening tier (headline list):** rule and `p <= 0.01`.
   * **Strict tier:** rule and BH `q <= 0.05`.
6. **Flags (not filters):** `robust_loo` = the least negative leave-one-line-out `delta` is still <= -0.20; `passes_screen_TP53mut_reference` = the screening rule is also met when R is restricted to non-thyroid lines with a TP53 `LikelyLoF` or `Hotspot` call (765 lines in the full matrix; the restriction is applied to the non-thyroid ones, size reported). Six of the 7 ATC lines carry a TP53 missense/hotspot call and MB-1 a splice-donor call, so a TP53-matched reference is a sensible sensitivity.
7. **Empirical null (small-n calibration), run for every contrast with n >= 3.** B = 2,000 random line sets of the same n drawn from the non-thyroid pool, reference = rest of the pool, same rule applied end to end; two null families: **mixed** (n lines uniformly from the pool) and **lineage-coherent** (a lineage with >= n pool lines chosen uniformly, then n of its lines; this mimics lineage-driven selectivity). Reported per tier: observed count of passing genes, null median / mean / 95th percentile / maximum, `p = (1 + #{null >= observed}) / (B + 1)`, and empirical FDR = min(1, null median / observed). Seed `20261301 + sum of character codes of the contrast label`. (Approximation: the pan-essential median criterion uses the pool median in the null; ranks are computed once in the pool, which equals the two-sample rank sum.)
8. **Fixed reporting lists** (per contrast, written whatever the outcome): (a) all screening-tier genes ranked by `delta` ascending, ties by symbol, top 50 shown in the report and the complete list in CSV; (b) the strict-tier subset marked; (c) top 50 non-pan-essential genes by `delta` irrespective of the rule (to show what lies just below the thresholds); (d) a fixed watch list reported regardless of outcome: BRAF, KRAS, NRAS, HRAS, RAF1, MAP2K1, MAPK1, PAX8, NKX2-1, FOXE1, HHEX, TSHR, MYC, MCL1, PIK3CA, CTNNB1, TERT, MDM2, SOX10, MITF. No gene is added to or removed from a list after looking.
9. **Druggability annotation (annotation only, never used to select or rank):** DGIdb `categories.tsv` flags (DRUGGABLE GENOME, CLINICALLY ACTIONABLE, KINASE) and `interactions.tsv` (number of interacting drugs; first five drugs flagged `approved`). The approved-flag is a property of the drug, not evidence that the drug inhibits that target in thyroid cells.
10. Head-to-head BRAF-thyroid (5) versus RAS-thyroid (4) is **descriptive only** (delta per gene, no test: the smallest possible exact p is 1/126).

## 5. Positive controls (must come out if the method works)
Computed with the same `contrast()` code; for G1 the reference is every model not in the test set. Pre-stated expectations come from general DepMap knowledge; none was inspected here.
* **G1 (method level, any failure -> the whole analysis is declared UNINFORMATIVE):** `delta <= -0.30` and BH `q <= 0.05` for
  BRAF in all BRAF `p.V600E` models (75); KRAS in all KRAS-hotspot missense models (176); NRAS in all NRAS-hotspot missense models (56); SOX10 and MITF in the 66 melanoma models (`OncotreePrimaryDisease` = Melanoma). (HRAS in its 13 hotspot models is computed and reported but not gating.)
* **G2 (thyroid level; each gates only the stratum it concerns):** the mutated gene must show `delta <= -0.20` between the carrying thyroid lines and non-thyroid non-carrier models: BRAF in the 5 BRAF-V600E thyroid lines (gates the BRAF stratum and is reported for A and T); NRAS in the 3 NRAS-mutant thyroid lines and KRAS in CAL-62 (together gate the RAS stratum).
* **Uninformative rule:** if G1 fails the results are labelled `UNINFORMATIVE`, tables are still written for transparency, and no lead may be listed or discussed. If a G2 control fails, the corresponding stratum is labelled uninformative and the thyroid-level conclusions carry a warning that the thyroid screens did not reproduce an expected oncogene dependency (possible reasons: bypass, partial penetrance, screen quality; not diagnosed here).
* **Descriptive lineage lookups, not gating:** PAX8, NKX2-1, FOXE1, HHEX, TSHR. ATC is dedifferentiated, so retention of thyroid lineage factors is not expected a priori; their absence is not a failure.

## 6. Hypotheses, decisions
* **H-A (primary, one contrast):** set A vs R. The result is the screening list (and the strict subset), plus the global enrichment statement: ATC "shows more selective dependencies than chance" only if the observed screening count exceeds the **lineage-coherent** null with `p <= 0.05`; if only the mixed null is exceeded this is reported as lineage-type selectivity not specific to thyroid.
* **H-T (secondary):** set T vs R, same rules. Genes in both the A and T screening lists are the "shared" list; genes only in A are "ATC-specific within thyroid" (descriptive).
* **H-S (exploratory):** the two strata; each reported with its own list, nulls and G2 gate. No contrast between strata beyond item 10 of section 4.
* A "lead" = screening-tier gene with `robust_loo` true and `passes_screen_TP53mut_reference` true, in an informative analysis. Strict-tier genes are marked. Leads are hypotheses for knockout/knockdown or inhibitor experiments, not findings.

## 7. Multiplicity
BH over 17,087 genes inside each contrast (strict tier); the screening tier is nominal and is controlled instead by the empirical null counts (the rule, not the p value, does most of the filtering). Four contrasts (A, T, two strata) are not corrected against each other; A is the primary, T and the strata are secondary/exploratory and labelled so. Five gating controls are all-or-nothing, so they do not need correction.

## 8. Transparency about the controls' reach
The controls test BRAF/RAS/lineage-factor recovery with large n; they do not validate the ATC-specific lists. A passing control means only that the pipeline recovers well-established large-effect dependencies on this release.

## 9. Power (honest, from formulas; no data used)
With n = 7 vs m = 1,167 the standard error of `delta` is 0.38 sigma (sigma = between-line SD of the gene in R; the real sigma distribution is not looked at here and is reported by the run). Approximate power of a z-test on `delta` (one-sided):

| true shift in sigma | 1.0 | 1.5 | 2.0 | 3.0 |
|---|---|---|---|---|
| n=7, alpha 0.01 | 0.62 | 0.95 | 1.00 | 1.00 |
| n=7, alpha 0.05/17087 | 0.03 | 0.28 | 0.77 | 1.00 |
| n=11, alpha 0.01 | 0.84 | 1.00 | 1.00 | 1.00 |
| n=11, alpha 0.05/17087 | 0.11 | 0.66 | 0.98 | 1.00 |
| n=5, alpha 0.01 | 0.46 | 0.85 | 0.98 | 1.00 |
| n=5, alpha 0.05/17087 | 0.01 | 0.12 | 0.47 | 0.98 |
| n=4, alpha 0.01 | 0.37 | 0.75 | 0.95 | 1.00 |
| n=4, alpha 0.05/17087 | 0.01 | 0.06 | 0.30 | 0.93 |

Consequences: (i) The **smallest attainable Mann-Whitney p** (normal approximation) is 2.5e-6 for n = 7, 5.5e-9 for n = 11, 5.6e-5 for n = 5 and 2.7e-4 for n = 4, against a BH rank-1 threshold of 0.05/17087 = 2.9e-6: the **strict tier is attainable for A only for near-perfect separation (essentially all 7 lines below nearly all of R), is comfortable only for T, and is impossible for the strata (n = 4, 5)**. This is why the screening tier and the empirical null exist. (ii) A gene dependent in only the BRAF (3/7) or RAS (3/7) subset of ATC has a mean shift of about 3/7 of its subset effect and fails the consistency rule (4 of 7) by design; such subset-restricted dependencies are only reachable through the strata, which have power only for large effects (>= 2-3 sigma). (iii) The rule thresholds (delta <= -0.30, mean <= -0.50) make the screening tier a large-effect screen; moderate effects will be missed. (iv) With 7 lines (one genotype group of 3) there is no statistical resolution to separate ATC-specific from thyroid-general or BRAF/RAS-driven dependencies other than descriptively. (v) A single post-hoc screen cannot establish that a dependency is thyroid-specific rather than shared with lineages not well sampled in DepMap.

## 10. What will NOT be claimed
* No clinical, therapeutic or prognostic claim; no statement that a gene is a "target" or that a drug would work in patients.
* No claim of ATC specificity beyond "more dependent than the 1,167 non-thyroid DepMap lines under the stated rule"; no claim about tumours (in vitro lines, culture selection, two ATC lines are widely used so lines may not represent patient ATC).
* No claim that a non-hit is not a dependency (low power, 829 genes dropped, large-effect rule).
* No pathway/biology story told from a single line; no use of the DepMap dependency probabilities or of expression in this analysis.
* No claim from an uninformative analysis (control failure), and no change of thresholds after the run; further analyses are labelled post hoc.
* DGIdb annotation is not evidence of inhibitor activity in thyroid cells.

## 11. Choices by the preparer (flag for review)
1. **Release 24Q4** (newest downloadable), not 26Q3; the 26Q3 `Model.csv` in the repo lists 26 thyroid models vs 25 in 24Q4 (one extra, ACH-001501), but it has no CRISPR matrix here. If you supply a newer `CRISPRGeneEffect.csv` by browser download, run the script on it as a replication labelled post hoc, with line sets re-derived and re-registered by addendum.
2. Only **complete-case genes** (17,087 of 17,916) are analysed; 829 genes with any missing value are dropped (a gene absent from some library/screens cannot be reported).
3. Thresholds: `delta <= -0.30`, `mean <= -0.50`, consistency >= half the lines, screening p <= 0.01, strict BH q <= 0.05, LOO delta <= -0.20, control thresholds -0.30 / -0.20, pan-essential median -0.50. All are mine; none was tuned on the data.
4. The **screening tier** (nominal p <= 0.01 + rule + empirical-null calibration) is the headline because the BH strict tier is nearly unattainable at n = 7 and unattainable at n = 4-5 (section 9); the strict tier is still reported.
5. Mann-Whitney normal approximation (not exact) and no tie correction; chosen for speed in 2,000 x 4 null runs; verified against scipy only for tie-free data.
6. Reference = all non-thyroid models (including blood cancers and lineages with strong unique dependencies, which makes the reference wide); the lineage-coherent null and the TP53-mutant reference are the two checks for that choice. I did not build a lineage-matched reference.
7. ATC defined by DepMap `OncotreeCode` THAP; subtype labels (for example B-CPAP "poorly differentiated", IHH-4 "papillary") taken as DepMap gives them.
8. Genotype strata use DepMap calls only (BRAF `p.V600E`; RAS `Hotspot` missense). MB-1 is a genotype "none" line by these calls; TERT promoter status is recorded but not used (10/11 positive). TERT coordinates were labelled C228T/C250T from my recollection of the hg38 positions and not externally checked.
9. G1 includes SOX10/MITF in melanoma as a lineage-selectivity control and requires all five G1 genes; a failure of any one voids everything. This is deliberately strict and could void an otherwise reasonable run on a technicality; the reviewer may prefer "at least 4 of 5".
10. The controls' G1 q-values use the same normal approximation.
11. Expression and the dependency-probability matrix are not used; they could support the selection of leads in a later registered step.
12. The empirical-null FDR uses the null median (not mean); the null for the TP53-restricted reference is not computed.
13. DGIdb "latest" (dump dated 2024-06-10) is the only druggability source fixed; Open Targets tractability was not downloadable from this machine (`ftp.ebi.ac.uk` connection reset), so it is not used.

## 12. Data access report
* `https://depmap.org/portal/api/download/files` returned HTTP 200 but only a Cloudflare "Verification" (Turnstile) page; I did not attempt to get past it. The portal's current files (releases after the figshare listing) therefore were not reachable by script.
* `api.figshare.com` works. The DepMap account "Broad DepMap" lists releases from 18Q3 up to **24Q4 (2024-12-10)** as the latest "DepMap ... Public" article that I could see (figshare's keyword search is unreliable, so I used the author search); I cannot rule out that a newer one exists elsewhere. `ndownloader.figshare.com` downloads were allowed and matched md5.
* `dgidb.org` allowed. Not reachable/usable: `ftp.ebi.ac.uk` (connection reset; Open Targets bulk), `pharos.nih.gov` (403). None of these was worked around.

## 13. Run and reproduce
`python3 -I scripts/EXPLORATORY_atc_dependencies_analyse.py --check` (design tables; computes no per-gene statistic; takes ~15 s).
`python3 -I scripts/EXPLORATORY_atc_dependencies_analyse.py --selftest` (synthetic only).
After freezing: `python3 -I scripts/EXPLORATORY_atc_dependencies_analyse.py --run --prereg-sha256 <sha256 of this file>`; the script refuses to run with a hash that does not match this file or with data whose sha256 differs from section 2. Outputs go to `results/EXPLORATORY_atc_dependencies/` (positive_controls.csv, `<contrast>_all_genes.csv.gz`, `_all_passing.csv`, `_top50_passing.csv`, `_top50_by_delta_no_filter.csv`, `_watchlist.csv`, `summary.json`); expected size well under 40 MB.
Contrast labels: `primary_ATC`, `secondary_all_thyroid`, `exploratory_BRAF_thyroid`, `exploratory_RAS_thyroid`.

## 14. Files (new, untracked) and hashes
| file | sha256 |
|---|---|
| `scripts/EXPLORATORY_atc_dependencies_analyse.py` | `1e48575e482a1d731382e61ecb53c436608ff7e143d98eaa85719c2ffa4b392b` (at preparation; recompute at freeze) |
| `results/EXPLORATORY_atc_dependencies/design_inputs/thyroid_lines_with_crispr_and_drivers.csv` | `087f5b13bd70796fb0ffd1f0ae10706fe1d3038c973aaa1ab98499eb5ed67588` |
| `results/EXPLORATORY_atc_dependencies/design_inputs/data_manifest.csv` | `e82838f90771aa14c190cc88f264ff1a962eccff7417279b69fe89da479144a2` |
| `results/EXPLORATORY_atc_dependencies/design_inputs/check_info.json` | `7ac84a4d327542d863124e83561a4a399fdb1a124785a508c7033bbe1de06db2` |
