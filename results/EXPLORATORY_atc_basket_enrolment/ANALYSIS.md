# EXPLORATORY: do solid-tumour basket trials report thyroid participants?

**Status: EXPLORATORY. Verdict under the frozen rules: UNINFORMATIVE. Not medical advice. No clinician reviewed any part of this.**

Pre-registration: `notes/PREREG_ATC_BASKET_ENROLMENT.md`, sha256 `1d4752157b81d3aa27f9d976ea133d479c36bba2d349910fbf5a8330e7dc2544`, frozen 14 Dec 2026 before any results record of a candidate trial was fetched. Registry snapshot 14 Dec 2026 (`data/atc_basket_enrolment_raw/20261214T052932Z`, not in git).

## 1. Question

The gap map (`results/EXPLORATORY_atc_gap_map/ANALYSIS.md`) found that most anaplastic thyroid cancer (ATC) subtypes are "covered" only by solid-tumour basket trials whose registry text does not exclude thyroid cancer. This follow-up asked whether closed basket trials with results posted on ClinicalTrials.gov report any thyroid participant.

## 2. Verdict

**UNINFORMATIVE**, for two pre-registered reasons:

1. Only 5 basket trials were assessable (enrolment broken down by tumour type with no residual category). The frozen minimum was 25.
2. Control C3 failed (see section 5).

The numbers in section 3 are therefore descriptive only. The prevalence of thyroid participants in basket trials is **not estimated**.

## 3. What the data show (descriptive)

Funnel for solid-tumour basket trials without the catch-all flag:

| Step | Trials |
|---|---|
| Gap-map candidates coded as basket | 299 |
| Closed, not withdrawn, genotype-matched | 139 |
| Results posted | 51 |
| No breakdown of participants by tumour type | 32 (63%; exact 95% interval 48% to 76%) |
| Breakdown with a residual "other" category, thyroid not listed | 14 |
| Assessable (breakdown, no residual, or thyroid count given) | 5 |
| Of those, at least one thyroid participant | 3 |

Across all 295 coded trials, 234 had no tumour-type breakdown and 23 had a breakdown with a residual category.

Trials with a readable thyroid participant count (all groups):

| Trial | Gap-map eligibility group | Thyroid participants | Of which ATC |
|---|---|---|---|
| NCT02034110 | thyroid named | 36 | 36 |
| NCT01524978 | coded "thyroid excluded" (see section 6) | 12 | 12 |
| NCT02097225 | basket | 1 | 1 |
| NCT01902173 | basket | 1 | not separated |
| NCT02079740 | basket | 1 | not separated |
| NCT03037385 | thyroid named | 176 | not separated |
| NCT03157128 | thyroid named | 259 | 0 |
| NCT03899792 | thyroid named | 28 | 0 |
| NCT04280081 | thyroid named | 30 | not separated |
| NCT04462471 | non-anaplastic thyroid only | 8 | 0 |

The three basket trials that report thyroid participants report one each.

## 4. The one usable observation

**Posted registry results mostly cannot answer the question.** In about two thirds of basket trials with posted results, sponsors report demographics and dose arms but not tumour type; most of the rest pool some participants into "other". Whether thyroid patients are enrolled in these trials is therefore not visible in the registry. Answering it would need the trial publications or sponsor data, which were not searched.

This is a statement about reporting. It is not evidence that thyroid patients are, or are not, enrolled.

## 5. Controls and agreement

- **C1 positive (thyroid-named trials show thyroid participants): PASS**, 5 of 6 assessable.
- **C2 negative (closed-list and explicit-exclusion trials show none): NOT EVALUABLE**, 9 assessable against a minimum of 10. One of the 9 showed thyroid participants (NCT01524978, section 6).
- **C3 (dedicated thyroid trials never coded as a breakdown without thyroid): FAIL.** NCT03131206 was flagged by the script as a dedicated thyroid trial from its title or conditions, but its results list a thyroid cohort with zero participants (5 enrolled in total, trial terminated). The code looks right for the data; the control did not allow for a thyroid-named trial that enrolled no thyroid patient. The frozen rule is applied as written: FAIL.
- **Coder agreement:** 96.3%, Cohen's kappa 0.898 (95% interval 0.838 to 0.954); 17 of 295 rows adjudicated. Both coders were AI agents on the same model; the adjudicator was an AI agent on a different model of the same family. Agreement shows consistency, not correctness.

## 6. A coding error this exposed in the gap map

NCT01524978 was adjudicated in the gap map as "thyroid excluded, explicit" because its exclusion text names papillary thyroid cancer. Its posted results report 12 ATC participants. The gap-map rule treated the exclusion of one thyroid histology as exclusion of thyroid cancer; for ATC that was wrong here. The trial is closed, so no open-trial count or gap class in the gap map changes, but the same rule may have mis-coded other trials. Recorded in `notes/CORRECTIONS.md` (C-7).

## 7. Deviations and limitations

- Two coder rows had a count of 0 entered where thyroid was absent, not listed with zero; the build script rejected them. The count cells were blanked; the codes were not changed.
- The evidence packets cut very long outcome-label text (25 of 295 packets). Keyword hits were computed on the full text, but a count inside cut text could have been missed.
- Three packets were too long to read in one pass; one coder read the decisive fields in full and pattern-searched the remaining repetitive laboratory text.
- The coding manual was ambiguous in several places (reported by coders and adjudicator): whether a single-tumour thyroid trial with no group labelled "thyroid" counts as thyroid enrolled (literal answer: no); whether "not otherwise specified" within one tumour is a residual category; whether sub-sites within one organ are a tumour-type breakdown.
- Trials with posted results are a minority (51 of 139 baskets) and are skewed towards completed, US-regulated, industry trials.
- Trials are treated as independent; they are not.
- Publications were not searched.

## 8. What is not claimed

Nothing about how often thyroid or ATC patients enrol in basket trials, about access to any trial, or about any drug. No claim that the reporting observation is new.

## 9. Files

`funnel_by_group.csv`, `quantities_by_group.csv`, `trial_level_results.csv`, `controls.csv`, `informativeness.json`, `sensitivity_primary_SB.csv`, `tx_negative_control_hits_for_review.csv`, `coding_final/` (final codes, both coders' codes and notes, agreement, adjudication list).
