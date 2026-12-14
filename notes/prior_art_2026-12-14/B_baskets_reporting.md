> Compiled by an AI search agent on 14 Dec 2026. Not checked by a clinician or librarian, and the reviewer did not re-verify the citations. "Not found" means not found by this search. Paywalled papers were screened at abstract level only.

# Prior-art search: ATC genotype-matched trial coverage (O3) and basket-trial reporting (O4)

Search date: 14 Dec 2026. AI search agent, not checked by a librarian or clinician. Access levels: FT = full text read (all or part), ABS = abstract only, SN = search snippet or title only, REG = ClinicalTrials.gov record read via API v2.
"Not found" means not found by this search. It does not mean the thing is absent from the literature. Whether a point is "common knowledge in clinic" cannot be settled by a literature search, and this report does not try to.

## Verdicts

**O3 (thin per-genotype coverage outside BRAF V600E; TP53 ~37% and NF2 ~7% each with one partial-match open trial; outside BRAF/RAS no open matched trial names thyroid, so access depends on solid-tumour baskets): PARTLY PUBLISHED.**
- Published already, with numbers:
  - ATC enrolment in basket trials is concentrated in BRAF/ICI trials. Colombo 2026 JCO abstract: 57 ATC patients across 26 basket trials; 97.2% of them in 2 trials with BRAF inhibitors or immune checkpoint inhibitors.
  - Pan-cancer, TP53 is under-represented among biomarker-driven trials: 2.0% of trials against 37% TCGA prevalence (Zhang, AACR 2026 abstract 5358). Note that the 37% figure is pan-cancer TCGA prevalence. It is not an ATC figure. Two ATC cohorts I read give different TP53 frequencies: 73.7% (28/38) in Changoer 2026, and 20.x% in OrienTHYring (truncated in my extraction; that cohort is mixed TC).
  - Non-BRAF thyroid alterations mapped to trial access. In OrienTHYring (Colombo, ESMO Open 2025), Table 2 lists TP53 Y220C → rezatapopt PYNNACLE (NCT04585750) "active, recruiting", and MTAP loss → MAT2A inhibitor phase I/II trials. It also records that 53/94 actionable alterations went unactioned, and gives the reasons.
- Stated without numbers: "TC patients are underrepresented in basket trials" and "participation of TC patients in basket trials remains low" (OrienTHYring). Qazi 2026 also argues for biomarker-driven basket trials for non-BRAF ATC.
- Not found:
  - any genotype-by-genotype audit of registry eligibility text (ClinicalTrials.gov) for ATC;
  - any statement about NF2-loss ATC and trial access (PubMed ATC × NF2/TEAD/Hippo × therapy/trial: 5 hits, none relevant);
  - the specific finding that, outside BRAF and RAS, no open matched trial names thyroid cancer.
- Precedent: the TP53 Y220C partial-match point is foreshadowed. OrienTHYring names PYNNACLE as the matching trial for TP53 Y220C in thyroid patients. Y220C is only a small subset of TP53-altered ATC. The project's "partial match" wording is consistent with this.

**O4 (of 51 closed genotype-matched basket trials with posted results, 32 (63%) give no breakdown by tumour type; 3 report thyroid patients, 1 each; one PTC-excluding trial posted 12 ATC, showing AI-coded eligibility can be checked against posted enrolment): PARTLY PUBLISHED.**
- Published already, with numbers, for basket trials in general (not thyroid):
  - Kasim 2023 (FT): of 32 completed basket trials, 8 reported only the pooled response rate, 1 reported only some tumour types, and 3 had no public results. The authors recommend posting results for every tumour type on ClinicalTrials.gov.
  - Haslam 2023 BMC Cancer (FT): 29 trials were excluded because they "did not report tumor-specific responses".
  - Haslam 2023 EJC (ABS): 45.0% of 180 basket trials had no published results.
- Both are smaller in scope than O4 and are based on publications and response rates. Neither is a census of the tumour-type breakdown in ClinicalTrials.gov posted baseline/participant-flow tables. The 63% figure and the thyroid counts were not found.
- Thyroid patient counts in individual baskets are published piecemeal: RAGNAR 1 thyroid; TRESR 0; NCI-MATCH Z1F 0; KEYNOTE-158 MSI-H 5 and TMB-H 2 thyroid; the NTRK trials. Sources: OrienTHYring, Jones 2026.
- The 12-ATC example is not new as a count. VE-BASKET NCT01524978 excludes "melanoma and papillary thyroid cancer" in its registry text, and its posted baseline lists 12 ATC (REG, checked this session). The 12 ATC are also in the published pan-cancer VE-BASKET report as tabulated by Lefkovits 2026 (FT). What I did not find is anyone using posted enrolment to audit LLM- or NLP-coded eligibility.
- Methods precedents, all one step removed:
  - LLM extraction of genetic eligibility from ClinicalTrials.gov, validated by expert review (Mathes 2026, 88.1% of 42 trials correct);
  - LLM-generated SQL validated against physician consensus (Goel 2026);
  - registry eligibility text linked to enrolled composition (Tolas 2026 medRxiv, SN; language criteria versus race/ethnicity enrolment);
  - LLM survey of biomarker trials (Guo 2026, ABS).
- None of these validates coded eligibility against posted enrolment by tumour type.

## Evidence (each item retrieved this session)

1. Colombo EV, Nunes da Silva T, Colombo C, La Salvia A, et al. Subtype-specific representation of thyroid cancers in contemporary basket clinical trials (2018–2024): a pooled analysis. J Clin Oncol 2026;44(16 suppl):e18021. doi:10.1200/JCO.2026.44.16_suppl.e18021 (OpenAlex W7162666822). ABS (closed; the full abstract text came via OpenAlex).
   - "26 BCTs enrolling 2,448 patients ... 83 patients with TC (3.4%) were included: 57 ATC, 12 DTC, 3 MTC, 11 unspecified. TC inclusion was concentrated in 7 BCTs (26.9%): 97.2% of ATC patients were enrolled in 2 BCTs with BRAF inhibitors or immune checkpoint inhibitors."
   - "over-representation of ATC (ER 133.7)".
   - The source is publications, not registry text. The prior note's claim is confirmed. Caveat: the authors' own conclusion is that ATC is over-represented relative to incidence. A reader could use that against the project's framing that ATC is under-served.
   - OpenAlex lists 0 citing works.
2. Colombo E, Cavalieri S, ... Licitra L. Impact of molecular tests and precision oncology on patients with advanced thyroid carcinomas in a referral center: the OrienTHYring real-world study. ESMO Open 2025. doi:10.1016/j.esmoop.2025.105856; PMID 41167086; PMC12607031. FT. **This is the "Colombo ESMO Open 2025" the prior note left without a DOI. It is the closest prior art for O3.**
   - The cohort is 133 RAIR/ATC patients, of whom 27 have ATC.
   - "ESCAT level II-IIIA alterations (... RAS Q61X, TP53 Y220C, PIK3CA, ATM, FGFR3, PTEN, and MTAP loss) were identified in 45.9% (61/133)."
   - Table 2B (unactioned targets), with the trial and thyroid count given for each:

     | Alteration | Trial | Status or thyroid count |
     |---|---|---|
     | TP53 Y220C | rezatapopt, PYNNACLE NCT04585750 | "Active, recruiting" |
     | FGFR3 | RAGNAR NCT04083976 | "N = 217 ... 16 tumor types (n = 1 thyroid cancer)" |
     | ATM | TRESR NCT04497116 | "(0 thyroid cancers)" |
     | PIK3CA | NCI-MATCH Z1F | "N = 35 ... (0 thyroid cancers)" |
     | MTAP loss | MAT2A inhibitors, phase I/II | "Active, recruiting" |

   - Reasons the 53/94 actionable alterations went unactioned: "Clinical trial not feasible due to ECOG PS ≥2 12/53 (22.6%)"; "Clinical trial activation after OS event 11/53"; and others.
   - "Compared with patients affected by other rare cancers, TC patients are underrepresented in basket trials." "Despite the high prevalence of AMTs, participation of TC patients in basket trials remains low."
   - The paper does not mention NF2.
3. Zhang J, Santiago R, Bakirhan K, Tamdin T. Disparities between genomic alterations and clinical trial representation in precision oncology. Cancer Res 2026;86(7 Suppl):Abstract 5358. doi:10.1158/1538-7445.AM2026-5358. ABS.
   - Method: AACT text-mining of 30 biomarkers across 7,259 biomarker-driven solid-tumour trials.
   - "under-represented biomarkers included TP53 (2.0% vs 37%) ... CDKN2A (7.3% vs 17%)".
   - Pan-cancer; does not mention thyroid. The prior note's claim is confirmed.
4. Kasim A, Bean N, Hendriksen SJ, Chen TT, Zhou H, Psioda MA. Basket trials in oncology: a systematic review of practices and methods... Front Oncol 2023;13:1266286. doi:10.3389/fonc.2023.1266286; PMID 38033501; PMC10684308. FT.
   - "Of the completed basket trials, approximately 38% (12/32) are subject to reporting bias with reasons including the reporting of only the pooled response rate (8/32), reporting results for only some tumor types (1/32), or not providing any publicly available results (3/32)."
   - "we recommend that the results for each and all tumor types be published directly in ClinicalTrial.gov regardless of the strength of evidence".
   - No thyroid content. Confirmed.
5. Haslam A, Olivier T, Tuia J, Prasad V. Umbrella review of basket trials testing a drug in tumors with actionable genetic biomarkers. BMC Cancer 2023;23:46. doi:10.1186/s12885-022-10421-w; PMC9840247. FT.
   - Studies were excluded because "there were no published responses for the trial (n = 44), or did not report tumor-specific responses (n = 29)."
   - "thyroid (47%)" was among the highest response rates in baskets with more than 10 patients.
6. Haslam A et al. A systematic review of basket and umbrella trials in oncology. Eur J Cancer 2023;178:227-233. doi:10.1016/j.ejca.2022.10.027; PMID 36493558. ABS. "Of the 180 basket trials, 99 (55.0%) had published results and 81 (45.0%) did not." Confirmed.
7. Hazim A, Prasad V. A pooled analysis of published, basket trials in cancer medicine. Eur J Cancer 2018;101:244-250. doi:10.1016/j.ejca.2018.06.035; PMID 30096705. ABS.
   - 8 trials, 1,176 patients.
   - Inclusion required that responses were "reported by each tumour type".
   - The abstract does not mention thyroid. Colombo 2026 says Hazim reported thyroid under-representation, but I could not verify this (full text closed).
8. Jones DT, Nanda RK, Hussain AA, Hattin R, et al. Evaluating Tissue-Agnostic Approvals in Thoracic and Head and Neck Malignancies. Cancers 2026;18:856. doi:10.3390/cancers18050856; PMC12985277. FT.
   - "thoracic and H&N cancers accounted for fewer than 8% (n = 290)" of 3,800 pivotal-trial patients, with "thyroid carcinoma in BRAF (n = 36) and RET (n = 45) programs".
   - KEYNOTE-158 MSI-H included "thyroid (n = 5)"; TMB-H included "2 thyroid".
   - In the NTRK pooled analysis, "thyroid carcinoma included 5 patients (9%)".
   - "The Supplementary Appendix of this trial lists thyroid (n = 11) ... but these were not linked to the NTRK efficacy cohorts, so efficacy cannot be attributed to thyroid carcinoma". This is a direct published example of the O4 phenomenon, from publications rather than registry posts.
9. Qazi M, Ahsan MD, Telvizian T, Laiacona S, et al. Therapeutically Targetable Mutational Landscape of Anaplastic Thyroid Cancer. JCO Precis Oncol 2026. doi:10.1200/PO-25-00655; PMID 41849729. ABS.
   - GENIE v18, 350 ATC samples; "72.0% (252/350) ... at least one PGV" in MAPK/PI3K/HRD/MMR.
   - "support the rationale for biomarker-driven basket trials".
   - Pathway level only. It does not analyse TP53, NF2 or trial availability. Confirmed.
   - OpenAlex lists 2 citing works, neither relevant.
10. Lefkovits YR et al. BRAF-targeted therapy in non-melanomatous BRAF-mutant tumours: a systematic review of broad but histology-modulated efficacy. Int J Clin Oncol 2026. doi:10.1007/s10147-026-03079-y; PMID 42277540; PMC13401532. FT.
    - Table 3: "Thyroid 114 (4%): Anaplastic 40, Differentiated 17, Papillary 51, not specified 6".
    - Table 5: the vemurafenib basket (Subbiah, n=172) includes "Anaplastic thyroid 12 (7%)"; Blay vemurafenib (AcSé) includes "Thyroid 6 (6%)".
11. ClinicalTrials.gov NCT01524978 (VE-BASKET). REG, API v2 read this session.
    - Eligibility text: "excluding melanoma and papillary thyroid cancer".
    - Posted baseline group BG007 "Cohort 7b: Anaplastic Thyroid Cancer - Vemurafenib" with N = 12.
    - This matches the 12 ATC in the published pan-cancer report (item 10; Subbiah V et al. Cancer Discov 2020;10:657, doi:10.1158/2159-8290.CD-19-1265, PMID 32029534, ABS; the abstract itself does not give the ATC count). Hyman 2015 NEJM (doi:10.1056/NEJMoa1502309, ABS) mentions only "anecdotal responses" in ATC. Khalid 2026 (FT, below) says 7 ATC were enrolled in that phase.
12. Changoer P, ... Netea-Maier RT. Clinical actionability of molecular testing in advanced thyroid cancer: a real-world cohort study. Eur Thyroid J 2026. doi:10.1530/ETJ-26-0074; PMC13292826. FT.
    - 103 advanced TC patients, including 38 ATC.
    - "Mutations that were predominantly detected were in TP53 (n = 28, 73.[7]%)" in ATC.
    - "all matched treatments were administered within clinical trial frameworks, such as ... DAP and DRUP".
    - Matched therapy was given to 16 patients.
    - There is no trial-coverage analysis by genotype.
13. Khalid N et al. Anaplastic thyroid cancer: review of precision therapy options and advances. 2026. PMC13714264. FT (DOI not recorded).
    - "single agent BRAF inhibitor, vemurafenib lead to one patient having a complete response and one partial response in seven ATC patients enrolled in a phase II basket study".
    - Lists atezolizumab + cobimetinib for "RAS, NF1 OR NF2 variant" ATC. This appears to refer to the MDACC ATC umbrella trial NCT03181100, but the NCT number is my inference. The only NCT number printed nearby was NCT02478931. This is a published NF2 genotype-directed arm for ATC, which O3 should acknowledge.
14. Liu Y et al. The Current Landscape of Clinical Studies Focusing on Thyroid Cancer. Front Endocrinol 2020;11:575799. doi:10.3389/fendo.2020.575799; PMC7714929. FT.
    - 450 ClinicalTrials.gov thyroid studies, registered up to Dec 2018.
    - Classified by subtype; ATC 12 (4.x%) of interventional studies.
    - No genotype analysis. This is the only ClinicalTrials.gov landscape paper for thyroid that I found.
15. Krasner H et al. Analysis of Prospective Endocrine Surgery Trials in 2025 From the ClinicalTrials.gov National Registry. J Surg Res 2026. doi:10.1016/j.jss.2026.08.028. ABS. Surgical scope; not relevant beyond being a ClinicalTrials.gov thyroid landscape.
16. Subbiah V et al. ROAR ATC: J Clin Oncol 2018, doi:10.1200/JCO.2017.73.6785 (16 evaluable ATC); Ann Oncol 2022, doi:10.1016/j.annonc.2021.12.014 (36 ATC); Nat Med 2023, doi:10.1038/s41591-023-02321-8 (ATC n=36). ABS.
17. Salama AKS et al. NCI-MATCH Subprotocol H. J Clin Oncol 2020. doi:10.1200/JCO.20.00762. ABS. "Patients with melanoma, thyroid, or colorectal cancer were excluded". This is another example of registry or protocol text excluding thyroid.
18. Oh DY et al. KEYNOTE-158 thyroid cohort. Cancer 2023. doi:10.1002/cncr.34657. ABS. Eligibility was "papillary or follicular thyroid carcinoma"; ATC was not eligible.
19. Capdevila J et al. CABATEN/GETNE-T1914, cabozantinib + atezolizumab, multicohort basket. Clin Cancer Res 2025. doi:10.1158/1078-0432.CCR-25-2143. ABS. "ORR was 14.3% ... in ATC (N = 14)". Not genotype-matched.
20. Diamond-Rossi SA et al. Cobimetinib + vemurafenib in BRAF V600E papillary thyroid and biliary cancers (TAPUR). JCO Precis Oncol 2026. doi:10.1200/PO-26-00703. ABS. The thyroid cohort is papillary. The ATC count was not reported in the abstract.
21. Dumbrava EE et al. Phase 1 study of rezatapopt in TP53 Y220C tumors (PYNNACLE). N Engl J Med 2026;394:872. doi:10.1056/NEJMoa2508820. ABS. 77 patients; responses in "ovarian and breast cancers". The abstract gives no thyroid count; full text not accessed.
22. Rodon J et al. AMG 193 first-in-human study in MTAP-deleted solid tumors. Ann Oncol 2024. doi:10.1016/j.annonc.2024.08.2339. ABS (no thyroid mention found in the abstract). Gounder M et al. AG-270 (MAT2A). Nat Commun 2025. doi:10.1038/s41467-024-55316-5; PMC11704051. ABS (no thyroid mention in the abstract).
23. Mathes G, Berger S, Sigle S. Automated Extraction of Genetic Eligibility Criteria from Clinical Trial Records Using LLMs. Stud Health Technol Inform 2026;340:163. doi:10.3233/SHTI260998. ABS.
    - Applied to 4,918 trials; structured output for 1,010.
    - "Expert review of 42 trials showed that 88.1% of studies were correctly annotated".
    - Validated by expert review, not against enrolment.
24. Goel K et al. Quantifying cancer clinical trial eligibility using AI-based matching. JNCI Cancer Spectr 2026. doi:10.1093/jncics/pkag120; PMC13817110. ABS. LLM→SQL; "agreed on 230/240 patient-trial pairs (95.8%)" against physician consensus, using synthetic patients.
25. Guo M et al. Exploring the Past and Current Landscape of Biomarker-Driven Clinical Trials Through Large Language Models. JCO Clin Cancer Inform 2026. doi:10.1200/CCI-25-00028. ABS. NCI CTRP data: 5,044/20,894 trials have biomarker eligibility; 630 biomarkers. No validation against enrolment.
26. Tolas A, Du LY, Schütz N, et al. Language eligibility criteria and enrolled racial and ethnic composition in US clinical trials. medRxiv 2026. SN (SciSpace record only; DOI not retrieved). Links registry eligibility text to enrolled composition across 44,487 trials. This is the closest methodological analogue to "check coded eligibility against posted enrolment", in a different domain.
27. Xu J et al. Extracting genetic alteration information for personalized cancer therapy from ClinicalTrials.gov. 2016. PMID 27013523. SN (title only).
28. Klaś K et al. Seamless trials in oncology: a cross-sectional analysis of characteristics and reporting. PLoS ONE 2024. SN via Consensus (DOI not retrieved). "only 34.7% trials reported results on ClinicalTrials.gov".
29. Williams RJ et al. Approach for reporting master protocol study designs on ClinicalTrials.gov. BMJ 2022 (as listed by Consensus). SN. Proposes a separate registration record for each substudy. This is relevant to why the tumour-type breakdown is missing from posted results.
30. Myat YM et al. Early-Phase Drug Development in Rare Cancers: A Decade of Progress. Cancers 2026. doi:10.3390/cancers18203290; PMC13702267. FT (grep only). KEYNOTE-158 MSI-H histologies are listed as "other (pooled)", another example of pooled reporting. No ATC counts.

## Basket or matched trials with thyroid or ATC patient counts found

| Trial (NCT) | Genotype or drug | Thyroid/ATC reported | Source |
|---|---|---|---|
| ROAR (NCT02034110) | BRAF V600E; dabrafenib+trametinib | ATC 36 (16 evaluable in 2018 interim) | Subbiah 2018 JCO, 2022 Ann Oncol, 2023 Nat Med (ABS) |
| VE-BASKET (NCT01524978) | BRAF V600; vemurafenib | ATC 12 (posted baseline; also published); 7 in the 2015 report | REG; Lefkovits 2026 (FT); Khalid 2026 (FT) |
| AcSé vemurafenib (Blay) | BRAF; vemurafenib | Thyroid 6 | Lefkovits 2026 (FT) |
| All BRAF-inhibitor studies pooled | BRAF | Thyroid 114, of which ATC 40 | Lefkovits 2026 (FT) |
| NCI-MATCH H (EAY131) | BRAF V600E | Thyroid excluded | Salama 2020 (ABS) |
| NCI-MATCH Z1F | PIK3CA; copanlisib | 0 thyroid of 35 | OrienTHYring (FT) |
| RAGNAR (NCT04083976) | FGFR; erdafitinib | 1 thyroid of 217 | OrienTHYring (FT) |
| TRESR (NCT04497116) | ATM/DDR; camonsertib | 0 thyroid of 120 | OrienTHYring (FT) |
| KEYNOTE-158 MSI-H / TMB-H (NCT02628067) | pembrolizumab | Thyroid 5 (MSI-H), 2 (TMB-H); ATC not eligible for the thyroid cohort | Jones 2026 (FT); Oh 2023 (ABS) |
| NTRK pooled (larotrectinib/entrectinib) | NTRK | Thyroid 5 in efficacy set; 11 in the safety appendix, not linked to efficacy | Jones 2026 (FT) |
| LIBRETTO-001 / RET programs | RET | Thyroid 45 (RET programs, separate anchor cohorts) | Jones 2026 (FT) |
| CABATEN (basket, not genotype) | cabozantinib+atezolizumab | ATC 14 | Capdevila 2025 (ABS) |
| Colombo 2026 pooled, 26 baskets | various | ATC 57 (97.2% in 2 trials) | Colombo 2026 (ABS) |
| PYNNACLE (NCT04585750) | TP53 Y220C; rezatapopt | Thyroid count not found (abstract: 77 patients, ovarian/breast responses) | Dumbrava 2026 (ABS) |
| AMG 193; AG-270 | MTAP-del | No thyroid mention in abstracts | Rodon 2024; Gounder 2025 (ABS) |
| DRUP; TAPUR; MyPathway | various | No ATC count found in what I read (DRUP use in Dutch TC is noted by Changoer) | — |
| NF2/TEAD (VT3989, IK-930, IAG933); SMARCA2 degraders; EZH2; KRAS G12C (CodeBreaK, KRYSTAL) | — | Nothing linking these to thyroid or ATC patients found | PMC full-text searches below |

## Queries and hit counts

PubMed (E-utilities; [tiab] unless noted). Each line gives the query, then the hit count.
1. ATC × (actionable OR targetable OR "matched therapy" OR "precision oncology" OR "molecular tumor/tumour board" OR basket OR tumor/tissue/tumour-agnostic OR umbrella): 83
2. ATC × (TP53 OR p53) × (therapy OR trial(s) OR inhibitor OR reactivat*): 136
3. ATC × (NF2 OR merlin OR TEAD OR YAP OR Hippo) × (therapy OR trial OR inhibitor): 5
4. ATC × (SWI/SNF OR ARID1A OR SMARCB1 OR SMARCA4 OR PBRM1 OR ARID2) × (therapy OR trial OR inhibitor OR target*): 12
5. ATC × (CDKN2A OR MTAP OR PRMT5 OR MAT2A OR CDK4) × (therapy OR trial OR inhibitor OR target*): 25
6. ATC × ("clinical trials as topic"[MeSH] OR "ClinicalTrials.gov" OR "trial landscape" OR "clinical trial landscape"): 48
7. thyroid × (basket OR tumor/tissue-agnostic) × trial(s) × (representation OR enrol*/enroll* OR underrepresent*): 10
8. "basket trial(s)": 540
9. "basket trial(s)" × (reporting OR "tumor/tumour type" OR histolog* OR "ClinicalTrials.gov"): 174
10. (basket OR tumor/tissue-agnostic) × ("ClinicalTrials.gov" OR "systematic review" OR "meta-research" OR "cross-sectional"): 106
11. "eligibility criteria" × (NLP OR LLM(s) OR GPT OR automated) × validat*: 128
12. "eligibility criteria" × (NLP OR LLM OR GPT) × (enrol*/enroll* OR results AND ClinicalTrials.gov): 36
13. ("thyroid cancer" OR "thyroid carcinoma") × "ClinicalTrials.gov": 184
14. rare cancer(s)/tumor(s) × "ClinicalTrials.gov" × (biomarker OR genomic OR mutation* OR actionable): 15
15. TP53 × ("biomarker-driven" OR "biomarker trials" OR "clinical trials") × (underrepresent* OR landscape OR ClinicalTrials.gov) × (prevalence OR frequency): 36
16. (LLM OR NLP OR GPT*) × "ClinicalTrials.gov" × (biomarker* OR genomic OR mutation* OR "precision oncology"): 9
17. "ClinicalTrials.gov" × ("results database" OR "posted results" OR "results reporting") × (oncology OR cancer) × (subgroup* OR tumor type OR histolog* OR baseline characteristics): 3 (none relevant)
18. "ClinicalTrials.gov" × eligibility × ("actual enrollment" OR "enrolled participants" OR "baseline characteristics") × cancer: 16 (none relevant)
19. rare cancer × ("clinical trial availability" OR "trial availability" OR "access to clinical trials" OR "trial access") × (genomic OR molecular OR actionable): 4
20. (actionable OR "genomic alteration*") × ("matched trial(s)" OR "trial matching" OR "trial availability") × "ClinicalTrials.gov": 0
21. thyroid × "clinical trials" × (landscape OR registered) × "ClinicalTrials.gov": 16
22. (tumor/tissue/histology-agnostic OR basket) × rare cancer(s) × (representation OR underrepresent* OR enrollment): 4
23. ATC × ("trial eligibility" OR "eligible for clinical trial" OR "clinical trial enrollment/participation" OR "trial participation"): 2
24. (basket OR "master protocol") × (rare tumors/cancers) × (TP53 OR "tumor suppressor"): 0
25. "TP53 Y220C" OR rezatapopt OR PC14586: 53
26. NF2 × (VT3989 OR "TEAD inhibitor" OR IK-930 OR IAG933 OR TEAD) × (trial OR phase) × (solid tumor* OR mesothelioma): 2
27. MTAP × (MRTX1719 OR AMG 193 OR TNG908 OR TNG462 OR IDE397 OR AG-270 OR "PRMT5 inhibitor") × (phase OR trial OR patients): 23
28. VE-BASKET OR (vemurafenib × nonmelanoma × basket): 15
29. (NCI-MATCH OR EAY131) × (dabrafenib OR "subprotocol H"): 4
30. pembrolizumab × KEYNOTE-158 × thyroid: 2
31. MyPathway: 16
32. ATC × basket × trial: 2

PMC full-text search (NCBI db=pmc, [body]). Each line gives the query, then the hit count.
- ATC × basket trial(s) × ClinicalTrials.gov × (tumor/tumour type OR histology): 31
- ATC × (rezatapopt OR PC14586): 7
- thyroid × (rezatapopt OR PC14586) × Y220C: 25
- ATC × NF2 × (TEAD OR VT3989 OR IK-930 OR IAG933): 16
- thyroid × (VT3989 OR IK-930 OR IAG933) × NF2: 20
- ATC × MTAP × (PRMT5 OR MAT2A): 10
- thyroid × (MRTX1719 OR AMG 193 OR TNG908 OR TNG462 OR IDE397 OR AG-270): 39
- ATC × (SMARCA2 OR SMARCA4 OR ARID1A OR SMARCB1) × (degrader OR tazemetostat): 30
- ATC × (NCI-MATCH OR EAY131): 68
- thyroid × TAPUR × anaplastic: 38
- ATC × (DRUP OR "Drug Rediscovery Protocol"): 9
- ATC × MyPathway: 14
- ATC × KEYNOTE-158: 63
- ATC × (CodeBreaK OR KRYSTAL OR sotorasib OR adagrasib): 75
- ATC × TP53 × ("no approved" OR undruggable OR "no targeted") × "clinical trial": 45
- ATC × ("clinical trial landscape" OR "trial landscape" OR "registered trials") × ClinicalTrials.gov: 6

I screened the top 15 titles for each query. Most hits are broad reviews that mention the drug in passing. Beyond the items listed above, none reported an ATC count in a matched trial.

Europe PMC REST: "anaplastic thyroid" AND "Y220C": 18 hits. The top results were the same as in PMC (OrienTHYring, Jones 2026, Gouda 2023 GENIE tumour-agnostic). The other Europe PMC search batches (about 30 queries, covering basket/ClinicalTrials.gov/tumour-type phrases and the trial-family names) failed with HTTP 503/500 or timeouts during this session. The PMC full-text queries above replaced them. Europe PMC fullTextXML did work for PMC10684308, PMC9840247, PMC12985277 and PMC12607031.

Citation chaining (OpenAlex cited_by):
- Colombo 2026 JCO: 0
- Kasim 2023: 35. Relevant: Khazen 2025 rare-disease baskets; Klaś 2024 seamless-trial reporting; Klaś 2024 Targeted Oncol meta-analysis. Nothing thyroid-specific.
- Hazim & Prasad 2018: 28. Relevant: OrienTHYring ESMO Open 2025 (item 2) cites it.
- Qazi 2026: 2, neither relevant.
- Haslam BMC 2023: 22. Haslam EJC 2023: 16, including Verkerk 2026 Nature (DRUP), title only.
- ROAR JCO 2018 (cited 973) and Ann Oncol 2022 (cited 423) were looked up, but their citing lists were not fully screened because they are too large. This is a gap.

Consensus:
- "basket trial results reporting by tumor type on ClinicalTrials.gov results database": 20 results; nothing new beyond Kasim/Haslam/Klaś/Williams.
- "anaplastic thyroid cancer clinical trial access genotype TP53 non-BRAF basket trials representation": 25 results; only Colombo 2026 and OrienTHYring address trial representation.
- One Consensus call was rate-limited.

SciSpace: one LLM-eligibility validation query (30 results). Closest to O4 were Tolas 2026 and Arogyasami 2026 (an audit of eligibility segmentation, not enrolment).

## Could not access
- Full texts of Colombo 2026 JCO abstract (abstract only exists), Hazim & Prasad 2018, Qazi 2026, the Zhang AACR abstract (abstract only exists), Dumbrava 2026 NEJM, Subbiah 2020 Cancer Discov, Rodon 2024 Ann Oncol. None were attempted beyond the API abstracts. No paywall or bot-check pages were encountered or circumvented.
- Europe PMC search endpoint: repeated HTTP 503/500 and timeouts.
- Semantic Scholar was skipped as instructed.

## What remains uncertain
- I could not establish whether anyone has audited ClinicalTrials.gov posted results specifically for the tumour-type breakdown of genotype-matched baskets, with a denominator like O4's 51 trials. Kasim 2023 is the nearest, at publication level with n=32 completed trials. Posters and abstracts at ASCO/ESMO that are not indexed in PubMed or OpenAlex could exist.
- O3's TP53 prevalence of about 37% matches the pan-cancer TCGA figure in Zhang 2026. ATC-specific TP53 frequencies in the papers I read are higher (Changoer 73.7% of 38 ATC). Check which figure the project's cohort supports before writing "~37% of ATC".
- An NF2 genotype-directed ATC arm (atezolizumab + cobimetinib for RAS/NF1/NF2 variants) appears in Khalid 2026's table. Its NCT number and status were not confirmed this session. If it is the MDACC ATC umbrella trial, O3 should note that NF2 has had at least one thyroid-specific matched arm in the past.
- Whether the PYNNACLE NEJM full text lists any thyroid patient is unknown.
- That clinicians already know non-BRAF ATC depends on basket access is plausible. OrienTHYring states it qualitatively. This search cannot measure it.
