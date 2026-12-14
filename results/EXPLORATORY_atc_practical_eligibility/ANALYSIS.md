# EXPLORATORY: practical eligibility barriers in open trials counted as available to ATC patients

**Status:** EXPLORATORY and descriptive. Not medical advice. The "restrictive" index below was constructed by a non-clinician and has not been validated. No clinician reviewed the design, the coding or these tables; review is required before any use. No wet-lab validation exists for anything in this repository.

**Verdict: INFORMATIVE after one post-freeze correction; UNINFORMATIVE as first run.** Read section 2 before the results.

Design: `notes/PREREG_ATC_PRACTICAL_ELIGIBILITY.md`, frozen before any eligibility text was read for these items (sha256 in the companion `.sha256.txt`). Text source: the gap-map registry snapshot of 8 Dec 2026. No new fetch.

## 1. What was asked

The gap map counted, per ATC subtype, open genotype-matched trials whose registry text does not exclude thyroid cancer (70 unique trials). For those trials, what do the written criteria demand on performance status, swallowing, brain metastases, washout, prior therapy, measurable disease, life expectancy and airway or vessel involvement? And how many trials per subtype remain once "restrictive" trials are removed?

"Restrictive for a typical ATC patient" was defined before coding as: ECOG ceiling 0 or 1, OR ability to swallow required, OR airway or major-vessel involvement excluded. A comparison sample of 70 open matched trials that list other tumour types (closed lists without thyroid) was coded in the same shuffled sheets.

## 2. What went wrong, and deviations

1. **First run returned UNINFORMATIVE on two word-check failures.** The script's grounding check looks for vocabulary supporting each code. Two codes had none by its patterns:
   - NCT07463677 (comparison group): life expectancy coded 13 weeks; the text reads "life expectance should be at least 3 months" (a sponsor misspelling the pattern missed). Both coders agreed. The script only sent grounding problems to the adjudicator for rows with no coder disagreement, and this row had a disagreement on another item, so the adjudicator was never shown it. The frozen text says such a violation goes to the adjudicator. It was sent in a second pass; the adjudicator kept the value with a documented override.
   - NCT07382544 (in scope): swallowing coded REQUIRED; the text reads "must be able to take PO medications". The adjudicator had already documented an override in the first pass. The script's route control (C3) did not honour overrides, although the frozen rule U4 allows a documented override for C2 and C3 alike. One line of the script was changed (sha256 before `895a5d4d…02d6`, after `39816da2…ba50`).
   - Both corrections were made **after the verdict line was seen and before any result table was read**. No code value changed; every result table is byte-identical before and after. The as-run verdict files are kept in `as_run_before_correction/`. A reader who prefers the strict reading should treat this analysis as UNINFORMATIVE.
2. **Adjudication blinding was built outside the script.** The script's adjudication list labels the two codings A and B; the frozen design requires the adjudicator not to know which coder gave which value. The cases were re-packaged with the two codings in seeded random order, unlabelled, and the decisions mapped back.
3. **AI coders, no clinician** (part of the design). Two AI coders on the same model; AI adjudicators on a different model of the same family. 33 of 140 rows adjudicated (29 disagreements on any item, 4 grounding checks), plus the second pass above. In two cases the adjudicator chose a value neither coder gave.
4. **Soft-consistency list not reviewed.** 22 rows where the text mentions a topic but the item is coded NOT_STATED are listed in `consistency_soft_review.csv` (14 concern brain metastases, 5 RECIST, 2 swallowing, 1 airway). As frozen, they change no code. Nobody has reviewed them; some may be missed criteria.
5. **Not blind in general.** Earlier project work read many of these texts for a different question (design section 0).

Controls: both coders 5 of 5 on hidden synthetic rows. Agreement before adjudication: ECOG ceiling 100% (kappa 1.00), swallowing 99%, brain metastases 96%, longest washout 92%, prior therapy 93%, RECIST 99%, life expectancy 100%, airway or vessel 98%. Agreement between two runs of the same model shows consistency, not correctness.

## 3. Results

### 3.1 The 70 open trials counted as available

| Item | Trials | Share (exact 95% interval) |
|---|---|---|
| ECOG ceiling 0 or 1 | 35 of 70 | 50% (38% to 62%) |
| Ability to swallow required | 27 of 70 | 39% (27% to 51%) |
| Brain metastases excluded unless treated and stable, or excluded outright | 34 of 70 | 49% (36% to 61%) |
| Brain metastases excluded outright | 3 of 70 | 4% |
| Airway or major-vessel involvement excluded | 3 of 70 | 4% |
| Prior therapy required | 38 of 70 | 54% (42% to 66%) |
| RECIST measurable disease required | 33 of 70 | 47% |
| Minimum life expectancy stated | 25 of 70 | 36%; median 12 weeks |
| Washout stated | 30 of 70 | median longest interval 28 days, shortest 14 |
| **Restrictive (composite)** | **43 of 70** | **61% (49% to 73%)** |

Silent text counts as "not restrictive", so every share is a lower bound. ECOG is not stated in 12 of the 70.

Thyroid-named trials (14): 8 restrictive (57%); 7 require swallowing; 2 exclude airway or vessel involvement. Baskets (56): 35 restrictive (63%).

### 3.2 Per subtype: open trials before and after removing restrictive ones

| Subtype | Open eligible (gap map) | Restrictive | Remaining | Remaining if ECOG 2 also counted as a barrier |
|---|---|---|---|---|
| BRAF V600E | 16 | 8 | 8 | 4 |
| RAS hotspot | 19 | 11 | 8 | 4 |
| MMR-deficient / TMB-high | 19 | 10 | 9 | 3 |
| ALK fusion | 8 | 5 | 3 | 1 |
| MTAP deletion | 7 | 6 | 1 | 1 |
| CDKN2A deletion | 5 | 3 | 2 | 0 |
| PI3K axis | 3 | 2 | 1 | 1 |
| RET fusion | 3 | 0 | 3 | 0 |
| NTRK fusion | 3 | 1 | 2 | 0 |
| SWI/SNF loss | 3 | 3 | **0** | 0 |
| TP53 altered | 1 | 1 | **0** | 0 |
| NF2 loss | 1 | 1 | **0** | 0 |

A trial is counted under every subtype it matches. Trial ids of the remaining trials are in `composite_by_subtype.csv`. TERT promoter and EIF1AX had no open eligible trial to begin with.

Three subtypes fall to zero: TP53 altered, NF2 loss and SWI/SNF loss. TP53 and NF2 were already one trial deep in the gap map. MTAP deletion falls from 7 to 1.

### 3.3 Are these trials unusually restrictive? No.

| Item | Trials counted as available (n=70) | Comparison sample (n=70) |
|---|---|---|
| ECOG ceiling 0 or 1 | 50% | 74% |
| Swallowing required | 39% | 43% |
| Brain metastases restricted | 49% | 43% |
| Airway or vessel excluded | 4% | 4% |
| Prior therapy required | 54% | 33% |
| Restrictive (composite) | 61% (49% to 73%) | 77% (66% to 86%) |

No test was computed (as frozen). The trials counted as available are, if anything, less restrictive than the comparison sample on performance status. The barriers are ordinary early-phase oncology criteria, not something aimed at thyroid patients. That was the expectation written into the design before coding. They bear on ATC because of what ATC patients are typically like, which is an assumption of this analysis and not something it measured.

### 3.4 Sensitivities (`sensitivity.csv`)

Composite without the ECOG leg: 29 of 70 (41%). Without the swallowing leg: 37 of 70 (53%). Without the airway leg: 41 of 70 (59%). Stricter composite (ECOG ceiling 0, 1 or 2 counts): 59 of 70 (84%). From coder A alone 44 of 70; from coder B alone 43 of 70.

## 4. How to read this

- The gap map said every assessable subtype was covered by at least one open trial on paper. On written criteria alone, about six in ten of those trials would bar a patient who is at ECOG 2 or cannot swallow, and three subtypes are left with no trial.
- This is a screen on registry text. "Remaining" does not mean accessible: a trial may have no open site, no slot, or a sponsor who does not take thyroid patients. "Restrictive" does not mean closed to every ATC patient: a fit patient who can swallow is not barred.
- Whether a ceiling of ECOG 1 is the right line for ATC is a clinical judgement this project cannot make. The table shows both lines.
- Whether this is new is not established here.

## 5. Limitations

- The composite is a constructed index by a non-clinician; the patient profile it assumes is not from a cited source.
- Registry eligibility text is a summary. Full protocols often carry more criteria, so real barriers are likely higher than shown.
- Small cells: per-subtype counts run from 0 to 19; no intervals are given for them.
- Swallowing is "not stated" in 37 of 70 trials. For an oral drug with no stated criterion the practical requirement may still exist. Coders were forbidden to infer route from outside knowledge.
- The gap-map eligibility coding this builds on has a known rule-level error (`notes/CORRECTIONS.md`, C-7) and was itself AI-coded.
- Trials are treated as independent; several share sponsors or master protocols.
- Snapshot of 8 Dec 2026; the registry changes.

## 6. What is not claimed

No claim about any individual trial's accessibility, about any sponsor, or about what any patient should do. No claim that trials discriminate against thyroid patients; the comparison shows the opposite. No claim of novelty.

## 7. Files

`trial_level_codes.csv`, `primary_quantities.csv`, `item_distributions.csv`, `composite_by_subtype.csv`, `comparison_descriptive.csv`, `sensitivity.csv`, `controls.csv`, `consistency_hard_failures_after_adjudication.csv`, `consistency_soft_review.csv`, `informativeness.json`, `as_run_before_correction/` (verdict files of the first run). Coder sheets are not in git (registry text).

## 8. Prior work (searched separately; unsealed after this analysis was run)

Source: `notes/PRIOR_ART_ATC_FOLLOWUPS_2026-12-14.md`, Part 2 E (AI search, mostly abstract level, not verified by the reviewer).
- The general case for broadening eligibility criteria (performance status, brain metastases, washout, prior therapy) is long established in ASCO and Friends of Cancer Research statements, and registry-text audits of brain-metastasis exclusions exist for common cancers.
- The ATA 2021 ATC guideline is reported to say that "inclusion and exclusion trial criteria should be streamlined to facilitate patient participation". That is a recommendation, not an audit.
- The search found no audit of eligibility text for ATC or thyroid trials, and no systematic study of swallowing requirements in any cancer. That is "not found", not "does not exist".
What this analysis adds is counts for a concern specialists have already stated.
