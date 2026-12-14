> Compiled by an AI search agent on 14 Dec 2026. Not checked by a clinician or librarian, and the reviewer did not re-verify the citations. "Not found" means not found by this search. Paywalled papers were screened at abstract level only.

# C. ATC laboratory models by genotype — systematic prior-art search (testing observation O5)

**Date:** 2026-12-14. **Status:** compiled by an AI search agent, not checked by a clinician or librarian. Access level marked per item (FT = full text read, ABS = abstract only, DB = structured database record, SN = search snippet). "NOT FOUND" means not found by this session's search, never shown absent. Absence of a reported genotype in a model paper is **not** evidence the alteration is absent — most ATC model papers genotype only canonical drivers (BRAF/RAS/TP53/TERT), so SWI/SNF, MTAP, CDKN2A and MMR status is usually simply untested. No model name, citation, DOI or number below was invented; every one was retrieved live in this session.

This goes deeper than the earlier abstract-level pass (notes/PRIOR_ART_ATC_FOLLOWUPS_2026-12-14.md, Part 1 A/B3), which concluded only "not found by this search."

---

## VERDICT ON O5, split into parts

**O5 as stated is substantially, but not entirely, correct. Two of its specific claims are now contradicted and should be weakened.**

### Part 1 — Human ATC model with a SWI/SNF alteration reported as such: **FOUND (weak), with caveats.**
- O5 says "no authenticated human ATC cell line with SWI/SNF loss was found in DepMap, Cellosaurus or the Landa 2019 panel." This is **too strong on two counts**:
  1. **Landa 2019 itself reports SWI/SNF loss-of-function in its own thyroid cell-line panel.** FT (PMC6522280, efetch): "Genetic alterations in members of the SWI/SNF chromatin remodeling complex, such as ARID1A, ARID1B, ARID2, SMARCA4, SMARCD1, PBRM1 and ATRX were found in **18/58 (31%) cell lines. Some of these were loss-of-function mutations**, whereas others were missense VUS." Named truncating examples include ARID1A p.E1108* (CUTC5, papillary) and a homozygous truncating PBRM1 (MZ-CRC-1, medullary). The panel is 31 ATC-derived lines out of 58; the paper does not break the SWI/SNF-LOF lines down by histology in the text I could read (the per-line oncoprint is Figure 1, an image I could not fetch — 403 — and Suppl. Table S2 is behind a PMC captcha). So I cannot confirm *which* of the LOF-SWI/SNF lines are ATC-derived, but the blanket claim "none in the Landa panel" is not supportable.
  2. **Kasaian 2015 (BMC Cancer, PMC4683857, FT)** reports that the authenticated human **ATC cell line THJ-21T has a homozygous deletion on chromosome 9 "encompassing SMARCA2, a member of the SWI/SNF complex"** (complete loss), and describes SS18 translocation and BCL11A fusion (both SWI/SNF-associated) in sibling ATC lines THJ-16T/THJ-29T. SMARCA2 is a SWI/SNF ATPase subunit ("and related"). This is a deleting SWI/SNF alteration in an authenticated human ATC line, reported as such.
- **Caveat that keeps O5's spirit intact:** none of the SWI/SNF events found in *authenticated ATC lines* is a truncating/deleting hit in the "core" tumour-suppressor subunits O5 names first (ARID1A, ARID1B, ARID2, SMARCB1, PBRM1, ATRX). In Cellosaurus (73 records under NCIt C3878) **zero** ATC lines carry any curated SWI/SNF sequence variant at all. In CCLE/DepMap 2025 the SWI/SNF hits in authentic ATC (THAP) lines are all **missense** (8505C SMARCA4 D694E + SMARCD1 P44S; MB-1 SMARCA4 K581N; HOTHC SMARCA2 H116D) — no truncation, no homozygous deletion of ARID1A/SMARCB1/PBRM1/ATRX. The only truncating/deleting core-SWI/SNF ATC events in a public cell model are SMARCA2 loss (THJ-21T; a subunit whose loss is often epigenetic/passenger) and the frameshift/deletion SS18-/BCL11A-involving events in the THJ lines. **So: a core-tumour-suppressor-SWI/SNF-loss authenticated ATC *cell line* (ARID1A/ARID1B/ARID2/SMARCB1/PBRM1-null) is NOT FOUND; a SWI/SNF-subunit-deleted ATC line (SMARCA2, THJ-21T) and panel-level SWI/SNF LOF (Landa 2019) ARE reported.** O5 should be rewritten to this precision.
- Engineered/mouse SWI/SNF-loss thyroid models remain the main resource: **Saqcena 2021 (Cancer Discov, PMC8102308, FT)** built *Braf;Arid1a*, *Braf;Arid2*, *Braf;Smarcb1* **mouse** tumour lines (TBraf/A1a, /A2, /Sb1) with complete subunit loss, and explicitly states "this may require development of new in vitro [human] models" — i.e. the authors themselves flag the human-model gap. No human SWI/SNF-loss ATC line was generated.

### Part 2 — MTAP / CDKN2A homozygously-deleted ATC models: **FOUND — list below.**
- **CAL-62** (CVCL_1112; authentic ATC, DepMap ACH-000174): **homozygous deletion of MTAP + CDKN2A + CDKN2B** — discrete GISTIC −2 for all three in CCLE 2019 (DB), confirmed by near-null RNA in CCLE 2025 (MTAP 1.5, CDKN2A 0.2 log2-normalised vs ~5–7 in retained lines). This is a bona-fide authenticated human ATC line with a 9p21 homozygous deletion.
- **MB-1** (CVCL_2109; ATC, ACH-001356): MTAP 0.3 / CDKN2A 0.1 expression (effectively null) in CCLE 2025 — consistent with homozygous 9p21 loss (not in the 2019 discrete set, so expression-only evidence).
- **CDKN2A truncating/deleting point events in authenticated ATC lines (Cellosaurus, DB):** **THJ-29T** CDKN2A p.Gln70Serfs*102 homozygous frameshift (also confirmed FT in Kasaian 2015 and Pita 2023 with absent p16 protein); **MDA-T248** CDKN2A p.Asp74Asn homozygous (missense); **T238** CDKN2A p.Leu63Arg homozygous (missense). HTC-C3 CDKN2A mutated with absent p16 (Pita 2023, FT).
- **PDX with CDKN2A:** Maniakas 2021 (JCEM, PMC8530744, FT) — of 6 ATC PDX + 4 matched lines, two are "BRAF/TP53/CDKN2A" and "BRAF/CDKN2A" genotyped; MTAP not reported.
- **Caveat supporting O5's "only two known donors":** among *authenticated* ATC lines the confident homozygous-deletion donors are essentially CAL-62 and MB-1 (CGTH-W-1 and SW579 are 9p21-homdel but are the **same misidentified squamous line**, not authentic ATC; S-117 is a thyroid **sarcoma**). So O5's "two donors each for MTAP and CDKN2A deletion" is a fair summary for cell lines, provided point-mutation CDKN2A ATC lines (THJ-29T, T238, MDA-T248) are counted separately.

### Part 3 — MMR-deficient / MSI ATC models: **NOT FOUND among authenticated ATC lines; two non-ATC thyroid donors exist.**
- **Landa 2019 (FT):** the MMR-deficient / MSI thyroid lines in the validated panel are **T243 (poorly-differentiated, MSH2 p.Q130fs + microsatellite instability)** and the **FTC-133 / FTC-236 / FTC-238 series (follicular, complete MMR loss-of-function, hypermutated)** — all **non-ATC** histology. "MMR mutations only affected the stability of the T243 cell line STR profile." No ATC-derived MMR-deficient line is named.
- **Cellosaurus (DB):** every ATC line with an MSI annotation is **MSS (Sanger)**; no MSI-high ATC line. The only MMR point event in an authentic ATC line is KMH-2 MSH2 S124F (low-VAF missense, not LOF) and GATCI-cohort missense hits — none truncating.
- So O5's "only two known donors for MMR deficiency" is correct in substance, but those two donors (T243 PDTC; FTC-133-series FTC) are **not ATC** — worth stating explicitly.
- No MMR-deficient/MSI **ATC organoid or PDX** was found either.

### Part 4 — Published comparison of patient alteration frequency vs model availability for ATC: **NOT FOUND.**
- No paper was retrieved that tabulates ATC patient alteration frequencies against the genotypes available in cell lines / PDX / organoids. Reviews that come closest list models *or* frequencies but not the gap: Landa 2019 compares cell-line genotypes to primary-tumour frequencies qualitatively ("largely recapitulate… although precise CNAs only partially recapitulated") but does not frame it as a coverage/availability gap by alteration class.

### Part 5 — Maintained / versioned catalogue of ATC models with genotype + authentication status: **NOT FOUND.**
- No standalone, maintained ATC-model registry exists. Partial, static resources found: Landa 2019 (58-line validated panel with drivers + STR, one-off); Cellosaurus (per-line genotype + problematic flags, but pan-cancer, not ATC-curated); CCLE/DepMap & Sanger Cell Model Passports (pan-cancer); the review **"Combinatorial Therapies in Thyroid Cancer" (PMC7226736, FT)** has a table pairing lines (e.g. THJ-29T, T238) with genotype and tested drug, but it is a static review table, not a maintained genotype-vs-authentication registry. Narrative model reviews: **ENM 2022 "Preclinical Models of Follicular Cell-Derived Thyroid Cancer" (doi 10.3803/enm.2022.1636)**, **Kim NK 2026 organoid review (PMC13445780)**, **Rios-Morris 2025 organoid review (PMC12231088)** — none is a genotype/authentication catalogue.

---

## Table of ATC models found (name | type | source | reported genotype | STR/authentication reported | SWI-SNF / MTAP / CDKN2A / MMR status reported?)

Type: CL=cell line, PDX, ORG=organoid. "Reported?" columns: Y=explicitly reported in the source, DB=from Cellosaurus/CCLE curation, —=not reported in source. CN = copy-number (homozygous deletion).

| Model | Type | Source (identifier) | Reported genotype | STR auth? | SWI/SNF reported | MTAP | CDKN2A | MMR/MSI |
|---|---|---|---|---|---|---|---|---|
| CAL-62 | CL | Cellosaurus CVCL_1112; CCLE ACH-000174 (DB) | KRAS G12R, TP53 A161D, CREBBP E1541*, EP300 fs, NF2 E215* | DB STR | missense only (none core) | **CN homdel (−2)** | **CN homdel (−2)** | MSS (DB) |
| MB-1 | CL | Cellosaurus CVCL_2109; CCLE ACH-001356 (DB) | SMARCA4 K581N (missense) | DB STR | SMARCA4 missense | expr-null (~homdel) | expr-null (~homdel) | — |
| THJ-29T | CL | Cellosaurus CVCL_W922; Kasaian 2015 (PMC4683857, FT); Pita 2023 (PMC10641312, FT) | FGFR2-OGDH fusion, TP53 Q104*, **CDKN2A Q70Sfs*102 homozygous**, HDAC10 fs | DB STR; auth (Mayo) | BCL11A fusion (SWI/SNF-assoc, FT) | — | **Y truncating homozygous; p16 absent** | — |
| THJ-21T | CL | Cellosaurus CVCL_W921; Kasaian 2015 (FT) | BRAF V600E homozygous, TP53 | DB STR; auth (Mayo) | **SMARCA2 homozygous deletion (Y, FT)** | — | — | — |
| THJ-16T | CL | Cellosaurus CVCL_W920; Kasaian 2015 (FT) | MKRN1-BRAF fusion, PIK3CA E545K, TP53 | DB STR; auth | SS18-SLC5A11 + MECP2 fusions (SWI/SNF-assoc, FT) | — | — | — |
| T238 | CL | Cellosaurus CVCL_6299 (DB); PMC7226736 (FT) | BRAF V600E, **CDKN2A L63R homozygous**, PIK3CA E542K, TP53 S183* | DB STR | — | — | **Y (missense, homozygous)** | — |
| MDA-T248 | CL | Cellosaurus CVCL_A1CT (DB) | BRAF V600E, **CDKN2A D74N homozygous**, TP53 splice | DB STR | — | — | **Y (missense, homozygous)** | — |
| HTC-C3 | CL | Cellosaurus CVCL_1295 (DB); Pita 2023 (FT) | BRAF V600E, CDKN2A H66R+D108N, TP53; p16 absent | DB STR | — | — | **Y (mutated, p16 absent)** | MSS (DB) |
| 8505C | CL | Cellosaurus CVCL_1054; CCLE (DB) | BRAF V600E, NF2 E129*, TP53 R248G | DB STR | SMARCA4 D694E, SMARCD1 P44S (missense) | retained | retained | MSS (DB) |
| 6 ATC PDX + 4 matched CL (MD Anderson) | PDX+CL | Maniakas 2021 (PMC8530744, FT) | genotypes incl. BRAF/TP53/**CDKN2A**, BRAF/**CDKN2A**, TERT/KRAS/TP53/NF2/NFE2L2 | Y STR vs tumour | — | — | **Y (2 models CDKN2A)** | — |
| ATCWGS42-PDX, ATC125-PDX | PDX | Zeng 2026 (Cell Rep Med, PMC13293951, FT) | BRAF V600E; acquired MAST1 A733V | Y (WES) | — | — | — | — |
| CUTC60 (+CUTC60-PDX), CUTC5/CUTC48/CUTC61 | CL+PDX | Schweppe 2019 (PMC6711777, FT) | BRAF V600E (CUTC60/5); NF2 LOF | Y STR vs tumour | — | — | — | — |
| C3948 | CL | Pinto 2019 (PMC? ; Cellosaurus CVCL_XY60) | STK11 S216F, TP53 E346*, DIS3L2 | Y STR | — | — | — | — |
| 8 ATC lines (Lund) | CL | Gretarsson 2020 (ABS) | 5 TP53-mut, 3 BRAF V600E; complex karyotypes | Y (origin verified) | — | — | — | — |
| OGK-P / OGK-M (+ primagraft) | CL+PDX | Garg 2015 (PMC4318896, ABS) | TP53; PARD3 homozygous del (exons 3-22) | — | — | — | — | — |
| 7 "authentic" ATC lines (Onoda) | CL | Onoda 2014 (ABS, World J Surg) | retains original-tumour features | Y ("authentic") | — | — | — | — |
| PF49 | CL | Hegedűs 2020 (PMC7471186, FT) | BRAF + TERT-promoter (from PTC) | origin verified | — | — | — | — |
| 4 ATC lines (RhoB study) | CL | Marlow 2010 (PMC2999968, ABS) | BRAF/driver per line | Y STR | — | — | — | — |
| TCO001 / TCO002 | ORG | Kim NK 2026 (PMC13445780, FT) | TCO001 BRAF+TERT; TCO002 WT | IHC/lineage only | — | — | — | — |
| ATC PDO (3 patients) + PDOX | ORG+PDX | Zhang/Liu 2025 (PMC12748095, FT) | not genotyped (drug-screen focus) | — | — | — | — | — |
| 2 ATC PDTO (BRAF-WT, BRAF-V600E) | ORG | Rios-Morris 2025 (PMC12231088, FT, review of own work) | BRAF status only | — | — | — | — | — |
| OK-ATC1 (+PDX) | CL+PDX | Shimoda 2026 (Res Sq preprint, doi 10.21203/rs.3.rs-11448123/v1, ABS/OpenAlex) | BRAF V600E | preprint | — | — | — | — |

Misidentified / not authentic ATC (flagged in Cellosaurus, DB): **ARO** and **KAT-4** = HT-29 (colon) derivatives; **NPA** = M14 melanoma; **CGTH-W-1** and **SW579** = same squamous line (both 9p21-homdel but *not* authentic ATC); **S-117** = thyroid sarcoma. These should be excluded from any ATC-model count. Cellosaurus holds 73 records under NCIt C3878; roughly 15 are STR=False (unverified) and several are the misidentified lines above.

---

## Cohort frequency comparison (patient alteration frequencies, by cohort, recomputed live where possible)

| Cohort | N (ATC) | SWI/SNF | MTAP del | CDKN2A del | MMR-def / high-TMB | Source / access |
|---|---|---|---|---|---|---|
| GATCI (Zeng 2024) | 190 ATC | 13.7% any mut (0.5% truncating); **21.6% incl. homdel** | **27.4% homdel** | **27.9% homdel** | 7.9% MMR missense; TMB≥10 in 5.3% | cBioPortal `thyroid_gatci_2024`, recomputed live (DB) |
| MSK/Landa 2016 | 33 ATC (of 117 PDTC+ATC) | **39.4% any (21.2% truncating)** | n/r | 6.1% homdel | 12.1% MMR mut (6.1% truncating); TMB≥10 9.1% | cBioPortal `thyroid_mskcc_2016`, recomputed live (DB) |
| Pozdeyev 2018 | 196 ATC | SNF/SWI **18%** of ATC | n/r | CDKN2A/B+CCNE1 **29%** of ATC | mutation-high 6.1% (12/196); MMR-deficiency signature in subset (FT) | PMC6030480, FT |
| FoundationCORE (Zhang 2026) | 713 ATC | n/r | **MTAP 15.26% (highest-frequency unreported gene)**; co-deleted with CDKN2A/B | high (co-deleted) | n/r | PMC(AJCP), ABS |
| Qazi 2026 (GENIE-derived) | 350 ATC | n/r | n/r | n/r | MMR-assoc 3.7%; HRD 8.0% | PMC?/ABS (10.1200/PO-25-00655) |
| Nagano 2025 (Japan C-CAT) | 129 ATC | n/r | n/r | n/r | n/r (TERT 98/129, TP53 88/129) | PMC11886988, ABS |
| Landa 2019 cell-line panel | 58 lines (31 ATC) | **31% any (some LOF)** | n/r | CDKN2A mut 12%; 9p21 del in 27/58 | MMR mut ~15% of lines (T243, FTC-133 series) | PMC6522280, FT |

Reconciliation with O5's figures (19% SWI/SNF of 187, 25% MTAP, 25% CDKN2A, 12% MMR/high-TMB): the SWI/SNF ~19% and MTAP/CDKN2A ~25-28% are **well supported** (GATCI 27-28% homdel; Pozdeyev 18% SWI/SNF and 29% CDKN2A/B). The 12% MMR-deficient/high-TMB figure is at the **high end** — MSK 2016 gives 12%, but Pozdeyev gives ~6% mutation-high, Qazi gives 3.7% MMR; it is plausible only if MMR + high-TMB + HRD are pooled. The unnamed "187" cohort was not identified in this session; do not attribute it to a specific published cohort without checking.

---

## All queries with hit counts

**PubMed (E-utilities), ATC = ("anaplastic thyroid"[tiab] OR "undifferentiated thyroid"[tiab] OR Thyroid Carcinoma Anaplastic[mh]); MOD = cell line/xenograft/PDX/organoid/patient-derived:**
- ATC × MOD × (establish/characteriz/novel/new): **544**
- ATC × MOD × SWI/SNF (ARID1A/1B/2, SMARCB1/A4/A2, PBRM1, ATRX): **2** (both genomic-landscape papers, no model)
- ATC × MOD × (MTAP/CDKN2A/9p21/PRMT5/p16): **11**
- ATC × MOD × (mismatch repair/MSI/MSH2/MLH1/hypermut): **2**
- ATC × SWI/SNF (any): **22**
- ATC × MMR (any): **39**
- ATC × (MTAP/PRMT5/9p21): **5**
- ATC × strict establishment-in-title terms: **42**
- thyroid × "cell line(s)" in title × (genomic/sequencing/mutation/profil): **184**

**Europe PMC (full-text, open-access where marked):**
- ATC × MOD × SWI/SNF, OA: **179**
- ATC × MOD × (MTAP/PRMT5/9p21), OA: **82**
- ATC × MOD × CDKN2A-deletion/homozygous, OA: **81**
- ATC × MOD × MMR/MSI, OA: **348**
- ATC × title establishment × title model terms: **39**
- ATC × MOD × SWI/SNF (all): **244**
- ATC × MOD × MTAP/PRMT5/9p21 (all): **98**
- ATC × MOD × MMR (all): **426**
- catalogue/registry/panel × thyroid models × genotype: small, no registry found
- Targeted: MTAP-deletion × thyroid: 99; PRMT5/MAT2A × ATC: 89; CAL-62 × (MTAP/CDKN2A/p16): 48; MSI/MMR × "thyroid cancer cell line": 21; SWI/SNF × ATC cells: 61; ATC × catalogue/underrepresented × models: few, none a gap-analysis.

**OpenAlex citation chaining** (seed DOIs resolved: Landa 2019 = W2913765486 / 10.1158/1078-0432.ccr-18-2953; Schweppe 2008 = W2027855079 / 10.1210/jc.2008-1102; Saqcena 2021 = W3112658701; Maniakas 2021 = W3168498503): 194 + 575 + 112 + 15 citing works collected (857 unique); 41 were new-model / model-catalogue candidates — all individually reviewed; the model-establishment papers among them are already in the table; **no model catalogue and no frequency-vs-availability paper** surfaced.

**Structured databases queried:** Cellosaurus API (73 ATC records, parsed for variants/MSI/problematic flags); cBioPortal API (CCLE 2019 & 2025 thyroid lines — mutations, discrete & log2 CNA, expression; ATC cohorts GATCI 2024 and MSK 2016 — recomputed SWI/SNF, MTAP, CDKN2A, MMR, TMB frequencies); Sanger Cell Model Passports (model_list, 22 thyroid models, 9 ATC — all MSS, none with reported SWI/SNF/MMR/9p21 flag).

## Things I could not access (recorded, not worked around)
- **Landa 2019 Figure 1 oncoprint** (per-line SWI/SNF/MMR calls) and **Supplementary Tables S1-S3** (the .xlsx of per-line variants and STR): PMC bin returned a bot/CAPTCHA challenge; Europe PMC says the article is "not open access." So I could not confirm *which specific ATC-derived lines* carry truncating SWI/SNF or MMR variants in the Landa panel — only the panel-level statements in the body text.
- **DepMap portal downloads** (depmap.org/portal/api/download/files): returns a JS "Verification" page, not JSON — could not list files directly (used CCLE via cBioPortal instead, which covers the same models).
- **COSMIC Cell Lines Project**: redirects to a login wall (`/cell_lines/login`) — inaccessible.
- **CancerModels.Org / PDCM Finder API** (search_index, model_metadata): HTTP 500 on every endpoint tried — not reachable this session.
- **NCI PDMR**: public site redirects to a general NCI page; no API probed for ATC models.
- **AACR / Oxford / Elsevier article pages** (e.g. Clin Cancer Res, AJCP 713-case paper full text, Qazi full text): Cloudflare "Just a moment" / 403 — abstracts via PubMed only.
- **GENIE v20 patient-level data**: registration/terms required, not attempted.

## What remains uncertain
1. **Absence of a reported genotype ≠ absence of the alteration.** Most ATC model papers (Onoda, Gretarsson, Garg, Hegedűs, the organoid/PDO papers) genotype only BRAF/RAS/TP53/TERT. Any of these models could carry an unreported SWI/SNF, MTAP, CDKN2A or MMR alteration. The only models with *systematic* SWI/SNF/MMR/9p21 interrogation are those in Landa 2019, CCLE/DepMap and Cellosaurus — i.e. the long-established lines, not the newer PDX/organoid models.
2. I could not verify the Landa 2019 per-line SWI/SNF-LOF histology breakdown (captcha-blocked supp), so "a truncating core-SWI/SNF alteration in an authenticated ATC line exists in the Landa panel" can be neither confirmed nor excluded — only the 31%-with-some-LOF panel statement is certain.
3. The "187-patient" cohort and the exact 19/25/25/12% figures in O5 were not traced to a single identifiable published cohort in this session; they are *consistent with* GATCI/Pozdeyev/Landa-2016/FoundationCORE but should not be cited to one source without checking.
4. CAL-62's and MB-1's 9p21 homozygous deletions are from CCLE copy-number/expression calls (DB), not from a dedicated ATC-model paper; the point-mutation CDKN2A ATC lines (THJ-29T, T238, MDA-T248, HTC-C3) are the ones reported *as such* in primary literature.

## Net assessment for the project
O5's two headline novelty claims — **(4) no published patient-frequency-vs-model-availability comparison for ATC, and (5) no maintained genotype+authentication ATC-model registry — both hold up (NOT FOUND).** These are the defensible gaps. However, O5's model-scarcity premises need softening: MTAP/CDKN2A-homozygous-deleted authenticated ATC lines **do exist** (CAL-62, MB-1; plus CDKN2A-mutant THJ-29T/T238/MDA-T248/HTC-C3), a SWI/SNF-subunit-deleted ATC line exists (THJ-21T, SMARCA2), and Landa 2019 already reports panel-level SWI/SNF loss-of-function. The genuinely empty cells are: an authenticated ATC line with **core** SWI/SNF tumour-suppressor loss (ARID1A/ARID1B/ARID2/SMARCB1/PBRM1-null) and an **MMR-deficient/MSI ATC** model — those remain NOT FOUND, with the MMR-deficient thyroid donors that do exist (T243, FTC-133 series) being non-ATC histology.
