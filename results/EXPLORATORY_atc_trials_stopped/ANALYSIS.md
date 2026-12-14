# EXPLORATORY: why anaplastic thyroid cancer (ATC) treatment trials end early

**Status:** EXPLORATORY and descriptive. Not medical advice. No clinician reviewed the design, the coding or these tables; review is required before any use. No wet-lab validation exists for anything in this repository.

**Verdict under the frozen rules: INFORMATIVE** (17 stated reasons against a minimum of 15; 42 closed trials against a minimum of 15; both coders 12 of 12 on hidden controls; kappa 0.93).

Design: `notes/PREREG_ATC_TRIALS_STOPPED.md`, frozen before any thyroid or comparison query was run (sha256 in `notes/PREREG_ATC_TRIALS_STOPPED.sha256.txt`). Source: ClinicalTrials.gov API v2, snapshot fetched 2026-12-14T06:34:28Z. Raw records and coder sheets are not in git.

## 1. What was asked

As far as the registry says, how often do interventional treatment trials in ATC end early, and what reasons do sponsors give? Two groups are shown for context only: thyroid cancer other than ATC, and a fixed-seed sample of 200 closed treatment trials in biliary tract cancer (chosen before any record was seen, as another rare aggressive tumour).

## 2. Results

### 2.1 Share of closed treatment trials that stopped early (terminated, withdrawn or suspended)

| Group | Closed | Stopped | Share | Exact 95% interval |
|---|---|---|---|---|
| ATC | 42 | 18 | 43% | 28% to 59% |
| Thyroid cancer, not ATC | 217 | 42 | 19% | 14% to 25% |
| Biliary tract sample | 200 | 64 | 32% | 26% to 39% |

ATC breakdown: 10 terminated, 5 withdrawn before enrolling anyone, 3 suspended. No test was computed (as frozen). The ATC and other-thyroid intervals do not overlap; the ATC and biliary intervals do.

Sensitivities for ATC (`q1_sensitivity.csv`): start year 2010 or later, 12 of 28 (43%); unknown-status trials added as not stopped, 18 of 48 (38%); trials whose every listed condition is thyroid-named, 13 of 28 (46%). The ATC share stays between 38% and 46%.

### 2.2 Stated reasons (stopped trials with a written reason)

| Reason (primary code) | ATC (n=17) | Thyroid, not ATC (n=35) | Biliary sample (n=51) |
|---|---|---|---|
| Slow accrual | 7 (41%; 18% to 67%) | 12 (34%) | 17 (33%) |
| Sponsor, business or funding | 5 (29%; 10% to 56%) | 9 (26%) | 12 (24%) |
| Futility or efficacy | 2 (12%) | 5 (14%) | 7 (14%) |
| Investigator left, site or logistics | 1 (6%) | 2 (6%) | 2 (4%) |
| Other | 2 (12%) | 4 (11%) | 5 (10%) |
| Safety or toxicity | 0 | 2 (6%) | 1 (2%) |
| Drug supply | 0 | 0 | 3 (6%) |
| Superseded science | 0 | 0 | 4 (8%) |
| Regulatory | 0 | 1 (3%) | 0 |
| COVID | 0 | 0 | 0 |

All 17 ATC texts were specific enough to code (0 coded "not stated"); 3 of 38 other-thyroid texts and 7 of 58 biliary texts were too vague. One stopped ATC trial has no text. The two coders gave identical primary codes for all 17 ATC rows. Full table with intervals: `q2_reason_distribution.csv`.

Slow accrual is the most often stated reason in ATC, but the interval is wide (18% to 67%) and the pattern is close to the two context groups. The decision order ranked slow accrual below evidence-based causes, so a text naming both futility and accrual is coded futility; any-mention shares for ATC equal the primary shares.

### 2.3 Accrual rate (secondary, descriptive)

Participants per month, from actual enrolment and registry dates (`q4_accrual_rate.csv`):

| Group | Trials computable | Median per month | Quartiles | Median enrolled | Median months |
|---|---|---|---|---|---|
| ATC | 31 | 0.54 | 0.27 to 1.30 | 26 | 48 |
| Thyroid, not ATC | 198 | 1.00 | 0.41 to 3.33 | 41 | 37.5 |
| Biliary sample | 177 | 1.00 | 0.47 to 1.80 | 35 | 35 |

Completed ATC trials: median 0.58 per month, 27 participants over 50 months (21 trials). Rates are per trial, not per site; ATC trials list a median of 3 sites against 1 in the context groups, so the per-site gap is larger than the table shows, by an amount not computed here.

### 2.4 Dropped quantity

Actual against planned enrolment was not computed. The registry API returns only the current enrolment record, so the original target cannot be recovered, and record histories were not scraped. This was fixed in the design before the fetch.

## 3. How to read this

- About four in ten closed ATC treatment trials on the registry stopped early, roughly twice the share for other thyroid cancer. The share is higher than, but statistically compatible with, another rare aggressive tumour.
- Where a reason is given, slow accrual and sponsor or funding decisions together account for 12 of 17 ATC trials. No stopped ATC trial cites safety.
- The mix of reasons in ATC looks like the mix in the context groups. On this evidence ATC differs in how often trials stop and how slowly they accrue, not in why sponsors say they stop.
- Whether this is new is not established here. It is consistent with what is generally said about trials in rare cancers.

## 4. Limitations

- **Sponsor-written text.** A registry reason is what the sponsor chose to write, in a short free-text field. It is not the true reason. "Sponsor decision" may conceal accrual, efficacy or funding.
- **Small numbers.** 17 stated reasons; every ATC share has a wide interval. Three or four trials coded differently would change the ranking below the top two.
- **AI coders.** Two AI coders on the same model and an AI adjudicator on a different model of the same family (7 of 113 rows adjudicated). Agreement shows consistency, not correctness. The 12 hidden controls were synthetic.
- **Completed is not successful.** A completed trial may have missed its target; that could not be measured (section 2.4).
- **Group definition.** ATC trials are those naming ATC in conditions or titles, including 24 of 78 that also list other tumours. Trials that enrol ATC without naming it are missed.
- **Registry coverage.** Trials registered only elsewhere are absent. Three possible multiple registrations are listed and not merged. Trials are treated as independent; intervals are too narrow by an unknown amount.
- **Not provably blind.** Earlier work in this project fetched whole thyroid trial records. The reviewer does not recall reading any why-stopped text, but that cannot be verified.
- **One comparison tumour.** Biliary tract cancer was chosen from general knowledge; a different comparator could look different.
- **Snapshot.** Status and text are as of the fetch date.

## 5. What is not claimed

No claim about why any individual trial stopped, about any sponsor, about drug efficacy or safety, or about what would make ATC trials succeed. No causal claim. No claim of novelty.

## 6. Files

`funnel.csv`, `q1_closed_trials_stopped.csv`, `q1_sensitivity.csv`, `q2_summary.csv`, `q2_reason_distribution.csv`, `q2_by_status.csv`, `q2_sensitivity_coders_alone.csv`, `q4_accrual_rate.csv`, `q4_not_computable.csv`, `context_actual_enrolment.csv`, `context_characteristics.csv`, `controls.csv`, `informativeness.json`, `trial_level.csv`, `possible_multiple_registrations_for_review.csv`.

Reproduce: `python3 -I scripts/EXPLORATORY_atc_trials_stopped_fetch.py --run --prereg-sha256 <hash>`, then the build script with the same hash at each stage (a new fetch gives a new snapshot and may differ).

## 7. Prior work (searched separately; unsealed after this analysis was run)

Source: `notes/PRIOR_ART_ATC_FOLLOWUPS_2026-12-14.md`, Part 2 F (AI search, mostly abstract level, not verified by the reviewer).
- Registry termination-reason analyses are abundant across oncology. Reported shares citing poor accrual run from about a third to about a half, which is the range seen here for all three groups.
- The search found no analysis of stop reasons, or of termination rate, specific to ATC or thyroid cancer. That is "not found", not "does not exist".
- One randomised ATC trial is reported to have stopped at 80 of a planned 180 patients "due to rarity of disease and very low accrual" (Sosa 2014).
- One large commercial-database analysis reports that poor enrolment was not a common cause of failure in rare-cancer trials (Kasibhatla 2026), which cuts against reading this result as typical of rare cancers.
The ATC-specific numbers here are therefore a small addition to a well-established general finding.
