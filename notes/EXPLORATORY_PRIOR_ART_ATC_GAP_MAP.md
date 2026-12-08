# Prior-art check: ATC "gap map" (patient frequency x trial eligibility x authenticated models)

Date of check: 2026-12-08. Method: web search, page fetches (full text where the fetch returned it), Europe PMC REST (flaky; several 503s), ClinicalTrials.gov API v2, Cellosaurus API. Access level is stated per source. "Snippet only" means I saw a search-result summary but did not open the page, so it must not be cited as read.

## 1. Queries run and pages opened

### Search queries (web search, standard mode)
1. ATC actionable genomic alterations clinical trial matching precision oncology
2. Landa 2019 comprehensive genomic characterization thyroid cancer cell lines authentication
3. ATC C-CAT Japan genomic profiling actionable alterations cohort 2025
4. Pozdeyev 2018 779 advanced differentiated and anaplastic thyroid cancers
5. thyroid PDX biobank anaplastic Schweppe 2019 PDX STR
6. ATC ongoing clinical trials review 2024-2025 ClinicalTrials.gov
7. NCI-MATCH / TAPUR / DRUP thyroid cohort results
8. Landa 2016 JCI poorly differentiated and anaplastic hallmarks
9. cell line model coverage vs patient mutation frequency gap analysis, rare cancers
10. Bible 2021 ATA ATC guideline BRAF testing
11. OncoKB / CIViC anaplastic thyroid
12. thyroid trial finder ThyCa / ITOG
13. rare cancers in basket trials, thyroid eligibility/enrolment
14. CancerModels.Org / Cellosaurus / DepMap thyroid ATC lines, NF2/SMARCB1/ARID1A/CDKN2A
15. preclinical model availability vs actionable alterations vs trial eligibility, rare cancer
16. Kiyota 2025 ETJ ATC drug therapy
17. CCLE thyroid line counts

### Europe PMC REST
- Title-restricted queries for "anaplastic thyroid" with actionable/genomic/precision: FAIL (503/empty) on 3 of 4 attempts.
- Title query for thyroid + cell lines/PDX/organoid: returned 200 hits (works). Notable hit: Shimoda et al. 2026, OK-ATC1 and OK-ATC1-PDX, BRAF V600E ATC (title/abstract metadata only, not opened).
- Title query for ATC + clinical trials/landscape: FAIL (no result).
- EXT_ID lookups for PMIDs 38630010, 38407696, 38853441: succeeded (abstracts read).

### Live data pulled by me (not a literature source)
- ClinicalTrials.gov API v2, condition "anaplastic thyroid", status recruiting / not yet recruiting / active not recruiting / enrolling by invitation: totalCount 36 (16 recruiting only). Listed 36 by NCT ID, title, conditions, interventions. Condition-field search only catches trials that name ATC; basket trials that enrol "solid tumours" without naming thyroid are NOT captured (this is exactly the eligibility problem the gap map claims to address).
- Cellosaurus API, `di:"anaplastic thyroid" AND ox:9606`: 73 entries returned (includes sub-clones/derivatives such as HTh74 clone 7, OCUT-1C/1F, an eGFP derivative, so 73 is NOT a count of independent models). I did not check misidentification annotations (comment-list parsing showed none in the categories I tried; not verified further).

### Pages opened
| Source | URL | Access |
|---|---|---|
| Wang JR et al. 2022 JCO Precis Oncol (MDACC, ATC somatic mutations vs survival) | https://pmc.ncbi.nlm.nih.gov/articles/PMC10530586 | Full text |
| Landa I et al. 2019 Clin Cancer Res (60 thyroid lines) | https://pmc.ncbi.nlm.nih.gov/articles/PMC6522280 | Full text, first 100,000 of 100,254 chars |
| Schweppe RE et al. 2008 JCEM (40 lines, misidentification) | https://pmc.ncbi.nlm.nih.gov/articles/PMC2582569 | Full text, first 100,000 of ~130,000 chars |
| Khan SA et al. 2019 Head Neck (FoundationOne, 90 ATC) | https://pmc.ncbi.nlm.nih.gov/articles/PMC6542589 | Full text |
| Pozdeyev N et al. 2018 Clin Cancer Res (779 tumours, 196 ATC) | https://pmc.ncbi.nlm.nih.gov/articles/PMC6030480 | Full text |
| Maniakas A et al. 2021 JCEM (6 ATC PDX, 4 lines) | https://pmc.ncbi.nlm.nih.gov/articles/PMC8530744 | Full text |
| Dias-Santagata D et al. 2020 Thyroid (RET fusion ATC case) | https://pmc.ncbi.nlm.nih.gov/articles/PMC7482117 | Full text |
| Karimi AH et al. 2025 Eur Thyroid J (molecular insights ATC) | https://pmc.ncbi.nlm.nih.gov/articles/PMC12139604 | Full text, first 100,000 of ~147,700 chars |
| Leandro-Garcia LJ, Landa I 2023 Endocrinology (progression mechanisms) | https://pmc.ncbi.nlm.nih.gov/articles/10403681 | Full text, first 100,000 of ~152,500 chars |
| Frontiers editorial on preclinical models for rare cancers (2025) | https://pmc.ncbi.nlm.nih.gov/articles/PMC12406014 | Full text (editorial; no thyroid mention) |
| Toda S et al. 2024 (C-CAT, 552 thyroid carcinomas), PMID 38630010 | via Europe PMC EXT_ID | Abstract only (PMC page blocked by browser check) |
| Yamazaki H et al. 2024 (C-CAT, 482 thyroid carcinomas), PMID 38407696 | via Europe PMC EXT_ID | Abstract only |
| Saito Y et al. 2024 (C-CAT 102 ATC + AACR GENIE 267), PMID 38853441 | via Europe PMC EXT_ID | Abstract only |

### Blocked / not opened
- PubMed pages (pubmed.ncbi.nlm.nih.gov) returned a cookie/browser-check interstitial: blocked (tried PMIDs 30737244, 35067961).
- DOAJ page for the 2025 npj Precision Oncology (Taiwan) item: HTTP 403.
- PMC page for PMID 38630010: browser-check interstitial.
- cancermodels.org search: 301 to a BioStudies page; the CancerModels.Org API URL returned an HTML shell, not data. No count obtained.

### Snippet only (seen in search results, NOT opened; do not cite as read)
Landa 2016 JCI (PMC4767360, PMID 26878173); ATA 2021 ATC guideline (Bible et al., Thyroid 31:337); Kiyota et al. 2025 ETJ 14:e240287; Schweppe et al. 2019 Mol Cancer Res (PMC6711777, four new lines/PDX); ROAR dabrafenib+trametinib; NTRK larotrectinib pooled thyroid data; CIViC evidence item for BRAF V600E ATC; TAPUR/DRUP/NCI-MATCH pages; tissue-agnostic approvals review (thoracic/head-and-neck); a biliary-tract PDX paper; CCLE thyroid counts (18 vs 11, inconsistent across sources); Taiwan npj Precision Oncology 2025.

## 2. Prior work and what each covers

Legend: F = frequency in patients; T = trials and eligibility; M = models. Y full, P partial, N none.

| Work | F | T | M | Key sentence (verbatim from what I opened, or from the abstract where stated) |
|---|---|---|---|---|
| Landa 2016 JCI (snippet only) | Y (117 PDTC/ATC) | N | N | Not opened. |
| Pozdeyev 2018, PMC6030480 | Y (196 ATC; BRAF 41%, RAS 27%) | N | P (30 lines, lenvatinib in vitro) | "We may have missed important genetical events occurring in advanced thyroid cancer." (limitations) |
| Khan 2019, PMC6542589 | Y (90 ATC, per-gene counts: BRAF V600E 29/90, PTEN 12, PIK3CA 11, JAK2 amp 5, RET 4) | N | N | "ATC shows many GA with potential therapeutic significance and suggesting different molecular pathways can lead to ATC." |
| Wang 2022, PMC10530586 | Y (BRAF V600E 41%, RAS ~22%; TP53, TERT, PIK3CA, PTEN, NF1 named) | N (no matching; mentions ongoing TKI+checkpoint trials) | N | "Mutation analysis provides prognostic information in ATC and should be incorporated into routine clinical care." |
| Toda 2024 C-CAT (abstract) | Y (552 thyroid, 23.6% ATC) | N | N | "Genetic abnormalities with treatment options were found in 62.7% of advanced thyroid carcinomas." |
| Yamazaki 2024 C-CAT (abstract) | Y (110 ATC of 482) | N | N | "Since the most common targetable mutation is the BRAF mutation, practical application of BRAF-targeted therapy can be an important tr..." (abstract truncated in my retrieval) |
| Saito 2024 C-CAT + GENIE (abstract) | Y (102 ATC; 81.2% with a BRAF/RAS/other driver; BRAF V600E 60%) | N | N | "In the BRAF/RAS wild-type group, FGFR1 and NF1 were identified as driver mutations." |
| Dias-Santagata 2020, PMC7482117 | P (case; says RET fusions absent from recent ATC genomic analyses) | P (LIBRETTO-001 enrolled an ATC patient) | N | Single case: CCDC6-RET ATC, deep durable partial response to LOXO-292 in LIBRETTO-001. |
| Schweppe 2008, PMC2582569 | N | N | Y (authentication) | "Only 23 of 40 cell lines tested have unique genetic profiles." |
| Landa 2019, PMC6522280 | N | N | Y (58 lines analysed; 31 classed anaplastic; Table 1 genotypes) | ATC lines per Table 1 as summarised by the fetch: BRAF V600E 17, NRAS 4, HRAS 3, KRAS 1, BRAF fusion 1, FGFR2 fusion 1, PTEN 1, NF1 1, unknown driver 2. Quote: "This cell line resource will help inform future pre-clinical studies exploring tumor-specific dependencies." |
| Maniakas 2021, PMC8530744 | N | N | Y (6 PDX, 4 lines; genotypes incl. TERT/HRAS, KRAS+NF2) | "Robust preclinical thyroid cancer models are needed to adequately develop and study novel therapeutic agents." Motivation: only a few ATC PDX existed. |
| Leandro-Garcia & Landa 2023, PMC10403681 | N | N | P (which alterations have functional thyroid-model data) | "However, no functional data in thyroid tumor models exist." (for epigenetic regulators such as KMT2A, CREBBP, EP300) |
| Karimi 2025 ETJ, PMC12139604 | P (molecular review) | N (no trial list by genotype, no eligibility discussion) | N | "preclinical and clinical efforts exploring other types of RAF inhibitors are underway" |
| Frontiers editorial 2025, PMC12406014 | N | N | P (generic rare-cancer model scarcity; no thyroid) | "limited availability of human tissues and scarce preclinical models" |
| CT.gov v2 query (my own) | N | Raw list: 36 active/recruiting trials naming ATC | N | n/a (data, not literature) |
| Cellosaurus API query (my own) | N | N | Raw list: 73 entries incl. derivatives | n/a (data, not literature) |

### Layer D: live resources
- NCI thyroid cancer trial directory (https://www.cancer.gov/research/participate/clinical-trials/disease/thyroid-cancer): returned by search only, not opened. Condition-level lists, no genotype x model alignment.
- CIViC (item for BRAF V600E in ATC, vemurafenib basket, level B), OncoKB, My Cancer Genome, cBioPortal-linked matching: I did NOT open OncoKB, My Cancer Genome, or cBioPortal pages; the CIViC claim is from a search snippet. These are gene/variant-to-drug evidence knowledge bases, not ATC-specific gap maps. Not verified in detail.
- ThyCa and ITOG trial finders: search did not return their pages; not checked.

### Layer E: template that combines frequency + trials + models
- Nothing found for ATC or any other rare cancer. Closest conceptual hits (snippets only, not opened): a biliary-tract PDX collection characterised for actionable genes; the Human Cancer Models Initiative (stated purpose: subtypes poorly represented in existing lines). Neither benchmarks models against trial eligibility. Do not cite these until opened.

## 3. Verdicts

| Layer | Verdict | Basis |
|---|---|---|
| A. Frequency / actionability in ATC | Already done (well covered). | Pozdeyev 2018, Khan 2019, Wang 2022, three Japanese C-CAT papers, all opened. They give per-gene frequencies and some "treatment-option" fractions (62.7% of advanced thyroid carcinoma, ATC not separated in the abstract). None map to trials. No single paper gives frequencies for every proposed subtype in one ATC-only table (CDKN2A/MTAP co-deletion, SWI/SNF, MMR/TMB are scattered across Pozdeyev/Landa 2016). |
| B. Models and authentication | Partly done. | Schweppe 2008 and Landa 2019 authenticate and genotype thyroid lines; Maniakas 2021 adds ATC PDX; organoid work exists (Europe PMC titles, 2025-2026, not opened). No paper I opened tabulates ATC models against patient subtype frequencies or states which subtypes lack models; Landa 2019 does not explicitly state gaps (per the fetch). The Landa 2019 table was only seen via a summary, so a recount of NF2, SWI/SNF, CDKN2A/MTAP, PIK3CA, EIF1AX models from the primary table is still needed. |
| C. Trial landscape and ATC eligibility | Partly done (reviews exist; eligibility not done). | Reviews list ATC trials by narrative (Karimi 2025 does not). ROAR and NCI-MATCH BRAF data exist (snippet only). No study that I found audits eligibility text of basket/tumour-agnostic trials for thyroid/ATC. One search summary says exactly this audit "would likely still be needed" (a search-tool statement, not a paper). |
| D. Existing live resources | Not found as a combined tool; parts exist. | Evidence knowledge bases and trial registries exist; no ATC gap view found. Several resources unchecked. |
| E. Template (other rare cancer) | Not found. | Searches 9 and 15 did not surface one. |
| Combination (all three, ATC-specific) | NOT FOUND, within the limits in section 6. | I could not prove absence; PubMed was blocked and Europe PMC was unreliable. |

## 4. What a new resource must add, and what it must cite

To be worth making:
- Build layer (2) from the registry as structured data, with a reproducible query and a per-trial eligibility adjudication (thyroid named in conditions / named in eligibility text / "solid tumours" with no thyroid exclusion / thyroid excluded). Date-stamp it. Nobody has published this for ATC.
- Build layer (3) at the allele/gene level from primary tables (Landa 2019 Table 1, Maniakas 2021 Table 3, Schweppe 2019, new lines such as OK-ATC1), de-duplicated and tied to authentication evidence; report counts of independent models, not Cellosaurus entries.
- Report subtypes with overlap (co-occurrence) rather than mutually exclusive categories. BRAF and RAS dominate; TP53/TERT co-occur with nearly everything.
- Report uncertainty on frequencies (confidence intervals, n per source, per-source differences) and flag subtypes where cohort size is too small to claim a gap.
- State explicitly that "gap" means "documented absence in the sources searched", with the search date.

Must cite: Pozdeyev 2018; Khan 2019; Wang 2022; Landa 2016 (after opening it); Toda 2024, Yamazaki 2024, Saito 2024; Schweppe 2008; Landa 2019; Maniakas 2021; Schweppe 2019 (after opening); ATA 2021 guideline (after opening); ROAR/NCI-MATCH primary reports (after opening); CT.gov, Cellosaurus, CancerModels.Org, CIViC, OncoKB with access dates.

## 5. Pitfalls reported in that literature (a naive gap map would hit these)

From pages I opened:
- Referral and selection bias: Pozdeyev notes enrichment for advanced cases (25% from distant metastatic sites) and no detailed clinical course; C-CAT cohorts are patients who reached genomic testing after standard treatment (Toda abstract: "advanced thyroid carcinoma requiring drug therapy").
- Panel differences: Pozdeyev mixed MSK-IMPACT and FoundationOne with "different gene coverage and versions", and states targeted panels may miss events. Copy-number, fusions, MTAP co-deletion, SWI/SNF structural events and MMR/TMB depend on panel and calling.
- Germline vs somatic: Pozdeyev notes FoundationOne has no matched normal, so germline filtering was imperfect.
- ATC vs PDTC/DTC mixing: Pozdeyev, Toda and Yamazaki all pool histologies; ATC is 23-24% of the two C-CAT thyroid cohorts, so thyroid-wide fractions ("62.7% with treatment options") cannot be read as ATC fractions.
- Definitions of "actionable" differ: Khan, Wang and Pozdeyev do not report a single actionable fraction; per-gene counts overlap and should not be summed (Khan).
- Model misidentification and redundancy: Schweppe 2008 found only 23 of 40 lines unique, with some lines matching non-thyroid cell lines. Any model count needs authentication provenance.
- Model drift: Landa 2019 reports culture-adaptation effects (TP53 loss selected in culture), and that primary tumour and line genomes can differ; Maniakas notes cell lines lose heterogeneity and one reported TP53 variant was not detected in the matching PDX.
- Models skewed to a few genotypes: per the Landa 2019 Table 1 summary, 17 of ~31 ATC lines are BRAF V600E.
- Trial registry limits: "solid tumours" trials may not mention thyroid; pooled basket results hide histology-specific effects (snippet only: tissue-agnostic review; treat as unverified). Registry condition-field searches miss these trials (seen in my own CT.gov query design).
- Small thyroid contributions to registrational basket data (snippet only: 36 BRAF and 45 RET thyroid patients among 140 head-and-neck patients; unverified).
- Rapidly moving targets: trial status and Cellosaurus content change; a static map goes stale.

## 6. What I could not check

- PubMed was blocked; Europe PMC was intermittently 503. A systematic PubMed search (e.g. "anaplastic thyroid" AND "gap" / "model availability" / "trial eligibility") is not done. Absence claims above are limited to the queries listed.
- Not opened: Landa 2016 JCI, Schweppe 2019 MCR, ATA 2021 guideline, Kiyota 2025, ROAR, NCI-MATCH/TAPUR/DRUP thyroid arms, the Cancer Treatment Reviews ATC trials review, OncoKB, My Cancer Genome, cBioPortal, CIViC pages, ThyCa, ITOG.
- Not checked: ESMO thyroid guideline statements; AACR GENIE ATC counts directly; DepMap/CCLE current thyroid line counts (sources disagree: 18 vs 11 in snippets); CancerModels.Org counts; ATC organoid papers (Europe PMC titles only); the biliary PDX paper and the Human Cancer Models Initiative as templates.
- Landa 2019 and several other pages were read only through a summarising fetch tool; quoted genotype counts need verification against the primary table.
- I did not parse ClinicalTrials.gov eligibility criteria; the 36-trial list is condition-field only and was not adjudicated for genotype or thyroid eligibility.
- Cellosaurus 73 entries not de-duplicated or screened for problematic-line annotations.
- Non-English literature and conference abstracts (ASCO, ATA, ESMO) not searched.
