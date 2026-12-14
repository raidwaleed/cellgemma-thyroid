# Queries log — literature-curated ATC model catalogue

All searches run 2026-12-14. No person's name, email or project name was placed in any request
(one earlier attempt that used author surnames was blocked by the safety classifier and re-run with
term-only queries). Sources used without keys: NCBI E-utilities (tool=litsearch, no email),
Europe PMC REST, NCBI PMC efetch. Hit counts are as returned on the date above.

## Europe PMC REST (resultType=lite; note: searches full text, so counts are broad/loose)
| # | Query | Hits |
|---|-------|------|
| 1 | "anaplastic thyroid" AND "patient-derived xenograft" | 233 |
| 2 | "anaplastic thyroid" AND organoid | 198 |
| 3 | "anaplastic thyroid" AND "cell line" AND (established OR novel OR characterization) | 3307 |
| 4 | ("anaplastic thyroid" OR "undifferentiated thyroid") AND ("mouse model" OR "genetically engineered") | 1795 |
| 5 | ("anaplastic thyroid" OR "undifferentiated thyroid") AND Braf AND Trp53 | 73 |
| 6 | ("anaplastic thyroid" OR "undifferentiated thyroid") AND Braf AND (Pten OR Pik3ca) | 1408 |
| 7 | ("anaplastic thyroid" OR "undifferentiated thyroid") AND (Tert OR Nf2 OR Eif1ax) | 1551 |
| 8 | ("anaplastic thyroid" OR "undifferentiated thyroid") AND (Kras OR Hras) AND mouse | 867 |
| 9 | "anaplastic thyroid" AND PDOX | 20 |
| 10 | "anaplastic thyroid" AND syngeneic | 264 |

## NCBI PubMed (E-utilities, tool=litsearch)
| # | Query | Hits | Models retrieved from this query |
|---|-------|------|----------------------------------|
| N1 | BrafV600E Trp53 thyroid anaplastic mouse | 5 | McFadden 2014 (24711431); JoVE 2022 (36314843); Am J Cancer Res 2024 (39417187); JCI Hgf/Met 2018 (29990309); Oncogene 2016 (26477313) |
| N2 | thyroid specific Braf Pik3ca mouse anaplastic carcinoma | 3 | J Nucl Med 2019 (30464041); Charles 2014 (24770869) |
| N3 | Pten Braf thyroid mouse undifferentiated carcinoma | 11 | Thyroid 2026 RU3 (42644464); Clin Cancer Res 2023 (37289199); Head Neck 2017 (28467685) |
| N4 | (Kras OR Hras) thyroid mouse anaplastic carcinoma model | 36 | (screened; no additional ATC GEMM added beyond those captured) |
| N5 | Ret/PTC Trp53 thyroid mouse carcinoma | 0 | — |
| N6 | Tpo-Cre Braf Trp53 thyroid anaplastic | 2 | JoVE 2022 (36314843) |
| N7 | thyroid cancer syngeneic mouse cell line Braf anaplastic | 1 | Vanden Borre 2014 (24295207) |
| N8 | Eif1ax thyroid mouse model | 3 | Cancer Discov 2019 EIF1AX+RAS (30305285) — not reported as ATC histology, not catalogued; patient-matched lines paper (29846633) |
| N9 | anaplastic thyroid carcinoma organoid patient-derived established | 4 | Int J Endocrinol 2026 TCO001/TCO002 (42565153); Int J Cancer 2026 (41998812); Eur Thyroid J 2025 review (40540628) |
| N10 | anaplastic thyroid cancer cell line CUTC OR OCUT OR THJ OR SNU established | 1800 (loose) | (screened; CUTC/THJ/OCUT papers captured individually) |
| N11 | anaplastic thyroid carcinoma cell lines authentic establishment characterization | 2 | World J Surg 2014 OCUT series (24357248) |
| N12 | anaplastic thyroid carcinoma cell lines complex karyotype established 2020 | 1 | Acta Otolaryngol 2020 Lund series (31922436) |
| N13 | molecular fingerprinting anaplastic thyroid carcinoma cell lines verification | 1 | JCEM 2010 THJ establishment (20810568) |
| N14 | C3948 thyroid STK11 cell line | 1 | Endocrine 2019 C3948 (31368081) |
| N15 | OK-ATC1 anaplastic thyroid | 5672 (noise; term not indexed as a model) | OK-ATC1 preprint not retrievable this session (see inaccessible) |
| N16 | OCUT anaplastic thyroid cell line established | 5 | World J Surg 2014 (24357248); others pre-existing database lines |

## Full-text / abstract retrievals (what was actually read)
- Full text (Europe PMC fullTextXML or NCBI PMC efetch XML): PMC8102308 (Saqcena 2021), PMC6711777
  (Schweppe/CUTC 2019), PMC4683857 (Kasaian/THJ 2015), PMC7471186 (Hegedus/PF49 2020),
  PMC13293951 (Zeng 2026 PDX), PMC13445780 (Kim 2026 organoid), PMC12748095 (ATC PDO/PDOX 2025),
  PMC12231088 (Rios-Morris 2025 review).
- Abstract only: Maniakas 2021 (PMC8530744), Garg 2015 (PMC4318896/PMID 25365311),
  Pinto/C3948 2019 (31368081), Gretarsson/Lund 2020 (31922436), Onoda/OCUT 2014 (24357248),
  McFadden 2014 (24711431), Charles 2014 (24770869), JCI Hgf/Met 2018 (29990309),
  JoVE 2022 (36314843), Thyroid RU3 2026 (42644464), Vanden Borre 2014 (24295207),
  Marlow 2018 patient-matched lines+PDTX (29846633 / PMC6126888).

## Inaccessible sources (recorded, not worked around)
- **CancerModels.org / PDCM Finder API** (`/api/search_index`): HTTP 500, returns an HTML page, not JSON. Not reachable this session (same as the earlier prior-art pass).
- **NCI PDMR** (`pdmdb.cancer.gov/pls/apex/`): HTTP 404; no usable public API probed for ATC models.
- **Maniakas 2021** (JCEM, PMC8530744): "The publisher of this article does not allow downloading of the full text in XML form." Europe PMC fullTextXML returned HTTP 500. Abstract only — catalogued at ABS.
- **Marlow 2018 patient-matched lines + 10 PDTX** (JCEM, PMC6126888) and **Vanden Borre 2014** (Thyroid, PMC3993062): publisher blocks full-text XML; abstract only.
- **Europe PMC fullTextXML** intermittently returned HTTP 500 (e.g. PMC13293951, PMC8530744); recovered via NCBI PMC efetch where the article was open (Zeng 2026 succeeded; Maniakas remained blocked).
- **OK-ATC1** (Shimoda, Research Square preprint, listed in the prior-art note via OpenAlex): not retrievable as a citable record through E-utilities/Europe PMC this session; excluded (could not tie to a retrieved source).
- Marlow 2018 lists 7 lines (incl. THJ529/THJ560) and 10 PDTX (MC-Th-*) but the retrieved abstract does not give per-model histology, so individual ATC rows could not be added without inference.
