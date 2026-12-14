# Systematic prior-art search for five ATC observations (14 Dec 2026)

Three AI search agents used the PubMed API, Europe PMC and PMC full-text search, OpenAlex citation chains, Cellosaurus, cBioPortal and web search. Each was told to try to prove the observation wrong and to record every query with its hit count. None of this was checked by a clinician or librarian. An earlier, shallower search is in `../PRIOR_ART_ATC_FOLLOWUPS_2026-12-14.md`.

| Observation | Verdict | Closest prior work found |
|---|---|---|
| 1. Written eligibility criteria bar many ATC patients (ECOG ceiling, swallowing) | Stated by ATC trialists, not counted | Cabanillas et al., JAMA Oncol 2024; Subbiah et al., Ann Oncol 2022; OrienTHYring, ESMO Open 2025 (12 of 53 thyroid patients kept out of a trial by ECOG 2 or worse) |
| 2. ATC trials stop early more often; slow accrual and funding are the stated reasons | Stated by experts, not counted | Cabanillas 2024 ("most ATC trials have failed to complete enrollment"); individual closures such as FACT |
| 3. Thin genotype-matched trial coverage outside BRAF V600E | Partly published | OrienTHYring 2025; Colombo et al., JCO 2026 abstract (which concludes ATC is over-represented in baskets relative to incidence) |
| 4. Posted basket-trial results rarely break down tumour type | Partly published (for publications, not registry posts) | Kasim et al., Front Oncol 2023; Haslam et al. 2023 |
| 5. Common ATC alterations lack lab models | Novelty claims hold; two premises need softening (below) | Landa et al. 2019; Kasaian et al. 2015; Saqcena et al. 2021 |

Not found by any of the searches: a per-genotype count of trials an ATC patient can enter; a count of swallowing requirements in any cancer; a registry analysis of ATC or thyroid trial termination; a check of AI-coded eligibility against posted enrolment; a published comparison of patient alteration frequency against model availability for ATC; a maintained catalogue of ATC models with genotype and authentication.

## Points that bear on this repository's own results

- **SWI/SNF models.** The gap map's "no ATC cell line with SWI/SNF loss" uses a fixed six-gene definition (ARID1A, ARID1B, ARID2, SMARCA4, SMARCB1, PBRM1; truncating or homozygous deletion). The search reports that the ATC line THJ-21T carries a homozygous deletion that includes SMARCA2, a SWI/SNF subunit outside that definition (Kasaian 2015), and that Landa 2019 describes SWI/SNF alterations, some loss-of-function, in 18 of 58 thyroid lines of mixed histology. The accurate statement is: no authenticated ATC line with loss of one of the six listed subunits was found.
- **MMR models.** The gap map counts two ATC donors (HOTHC, KMH-2) from DepMap annotations. The search reports that all Cellosaurus ATC lines are microsatellite-stable and that the known MMR-deficient thyroid lines are not ATC. These disagree and have not been reconciled.
- **CDKN2A.** The gap map counts homozygous deletion only. The search lists further ATC lines with truncating CDKN2A mutations (for example THJ-29T), which are functionally p16-null but outside the definition.
- **TP53 frequency.** The gap map's 37% (70 of 187) pools two cohorts that disagree (about 70% in one, about 31% in the other; flagged as discordant in the patient layer). Other cohorts report about 70%. The pooled figure is probably too low.
- **MMR/TMB frequency.** The 12% used here is at the high end of published figures (about 4% to 12%).
- **Counter-evidence.** Colombo 2026 reads basket representation of ATC as high relative to incidence; one randomised ATC trial (RTOG 0912) completed accrual early; one centre enrolled 52 ATC patients with permissive criteria.
