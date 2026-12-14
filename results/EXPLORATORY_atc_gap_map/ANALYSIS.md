# EXPLORATORY: anaplastic thyroid cancer (ATC) gap map

> **Corrections after release:** see `notes/CORRECTIONS.md` entries C-7 (one eligibility code), C-8 (SWI/SNF wording), C-9 (TP53 frequency probably too low) and C-10 (the two MMR / TMB-high ATC lines rest on a mutation-count proxy). The tables below are unchanged.

**Status: EXPLORATORY. Not medical advice. No clinician has reviewed any part of this. No wet-lab validation exists.**
Snapshot of public registries taken 8 Dec 2026 (`data/atc_gap_map_raw/20261208T185500Z`, not in git). Registry records change; anything here may already be out of date.

Pre-registration: `notes/PREREG_ATC_GAP_MAP.md` (sha256 `32b3b07001deb1a9b924f300110bddc4ac31cd89465b65eddc29acc7523dc73f`). It was frozen before any thyroid trial or model query was run. Section 2 below lists every place where the work departed from it.

## 1. Question

For each of 14 molecular subtypes of ATC, put three things side by side:

1. how common the subtype is in patients (two public cohorts, 187 patients);
2. whether a matched drug is approved, or is in an open trial whose registry text lets a thyroid cancer patient in;
3. how many authenticated ATC cell lines from independent donors carry the subtype.

A "gap" is a subtype that is common in patients but has no usable drug route, or no laboratory model.

## 2. Deviations from the frozen design (read before the results)

1. **AI coders, no clinician.** The frozen text requires two independent coders, at least one a clinician or biologist, and forbids an automated classifier as a coder. Both coders, and the adjudicators, were AI agents. The two coders ran on the same underlying model; the adjudicators ran on a different model from the same family. The reviewer's freeze note had declared automated coders, which contradicts the frozen section 5; the owner was told and chose to proceed. Agreement figures below therefore show consistency, not correctness.
2. **Calibration round skipped.** The 30-row calibration step was not run.
3. **One chunk recoded.** One coder-A eligibility chunk (33 trials) was first coded from truncated text. It was discarded and recoded from the full text before any agreement was computed. Logs of the other 157 chunks were screened for the same problem; none was found (heuristic screen, not proof).
4. **Post-freeze script correction, made after results had been seen.** An independent recomputation found that `scripts/EXPLORATORY_atc_gap_map_build.py` read Cellosaurus sequence variants from the `sv` column, which is empty in the download; the variants are in the `cc` column. The first model table therefore used DepMap calls only, although the pre-registration names Cellosaurus as a source. A second pattern error meant Cellosaurus TERT promoter entries never matched. Both were corrected (script sha256 before `072efed9…7e43`, after `5848ffdf…d045`). The pre-correction tables are kept as `models_by_*_PRECORRECTION.csv`. The corrected model layer is not blind.
5. **Sensitivity tables.** The build script did not output the sensitivities the pre-registration lists. They were produced by a separate script, `scripts/EXPLORATORY_atc_gap_map_sensitivity.py`, written independently from the pre-registration text. Three further sensitivities (h, i, j) are POST HOC.
6. **Known flaws in the frozen coding manual, left unchanged.** (a) The decision order puts "solid-tumour basket" before "paediatric only", so a children-only basket is coded thyroid-eligible. (b) The order puts the basket code before "conflict", so the manual's own example of a conflict can never be coded as one. (c) "Catch-all" is defined narrowly; trials whose only open-to-all part is dose escalation, or a tumour-agnostic biomarker cohort beside named tumours, were adjudicated as plain baskets. Adjudicators applied the text literally; 57 of 61 disputed eligibility rows ended as plain basket, which leans towards "eligible".

## 3. What was done

- **Trials:** 1,995 interventional trials of the listed agents (2,165 trial-by-subtype rows), from ClinicalTrials.gov. Each trial was coded for thyroid eligibility (blind to subtype) and each trial-by-subtype row for genotype match.
- **Labels:** 41 FDA label records, coded for whether the biomarker indication names thyroid cancer or is tumour-agnostic.
- **Agreement between the two AI coders:**

| Sheet | Rows | Agreement | Cohen's kappa (95% interval) | Rows adjudicated |
|---|---|---|---|---|
| Thyroid eligibility | 1,995 | 98.9% | 0.970 (0.957 to 0.982) | 61 |
| Genotype match | 2,165 | 95.8% | 0.934 (0.921 to 0.947) | 91 |
| Label | 41 | 100% | 1.000 | 0 |

- **Final eligibility codes:** thyroid excluded or closed list 1,539; solid-tumour basket 371 (72 catch-all only); thyroid named 48; not determinable 37.
- **Validation controls:** all six passed (BRAF V600E, NTRK and RET must come out as approved; ALK must not; EIF1AX and TERT promoter must come out as "no matched agent").
- **Independent recomputation:** the patient layer (21 rows) and the final gap table (252 cells) were recomputed with separate code; no differences. The model layer was recomputed and reproduced the pre-correction table exactly; that check is what exposed the bug in item 4.

## 4. Result

**No subtype is a "priority gap" under the frozen rule.** Every subtype that passed the patient gate has an approved agent or at least one open matched trial whose text admits thyroid patients.

| Subtype | Patients (carriers / assessable) | Frequency | Patient gate | Drug class | Open matched trials, thyroid eligible | Model tier (ATC donors) |
|---|---|---|---|---|---|---|
| BRAF V600E | 44 / 187 | 23.5% | pass | approved | 16 | supported (22) |
| RAS hotspot | 31 / 187 | 16.6% | pass | trial | 19 | supported (13) |
| TP53 altered | 70 / 187 | 37.4% | pass | trial | 1, partial match only | supported (31) |
| TERT promoter | 10 / 13 | n/a | not estimable | none | 0 | supported (36) |
| EIF1AX | 8 / 187 | 4.3% | below floor | none | 0 | poor (1) |
| MTAP deletion | 44 / 174 | 25.3% | pass | trial | 7 | poor (2) |
| CDKN2A deletion | 47 / 187 | 25.1% | pass | trial | 5, partial match only | poor (2) |
| PI3K axis | 36 / 187 | 19.3% | pass | trial | 3, partial match only | supported (6) |
| SWI/SNF loss | 35 / 187 | 18.7% | pass | trial | 3 | absent (0) |
| NF2 loss | 13 / 187 | 7.0% | pass | trial | 1, partial match only | supported (3) |
| MMR deficient / TMB-high | 23 / 187 | 12.3% | pass | approved | 19 | poor (2) |
| NTRK fusion | 0 / 13 | n/a | not estimable | approved | 3 | absent (0) |
| RET fusion | 0 / 13 | n/a | not estimable | approved | 3 | absent (0) |
| ALK fusion | 0 / 13 | n/a | not estimable | trial | 8 | absent (0) |

Full table: `gap_map.csv`. Trials behind each count: `sensitivity/open_eligible_trials_by_subtype.csv`.

## 5. How robust is "no priority gap"?

The drug class did not change under: coder A alone, coder B alone, stale trials removed, catch-all baskets counted, unverified lines counted, pre-correction model tables, strict adjudication (all 61 disputed rows counted as not eligible; POST HOC), or removing trials with a maximum age under 18 (POST HOC).

It changed under two readings:

- **Full genotype matches only (pre-registered sensitivity d).** TP53 altered and NF2 loss fall to "no matched agent in an open trial", which with a passing patient gate is a priority gap. CDKN2A deletion and PI3K axis fall to "agent exists, thyroid not eligible or unclear".
- **Thyroid-named trials only (POST HOC sensitivity j).** Every trial-level call except RAS falls to "agent exists, thyroid not eligible or unclear": TP53, MTAP, CDKN2A, PI3K, SWI/SNF, NF2 and ALK. In this snapshot those subtypes have no open matched trial that names thyroid cancer; their "covered" status rests entirely on solid-tumour baskets.

## 6. Observations (hypotheses for a clinician or laboratory to judge, nothing more)

1. **The "covered" calls for TP53 and NF2 are one trial deep.** TP53 alterations are the most common event here (37.4%). The single open eligible trial (NCT07372625) is a drug-interaction pharmacokinetic study of an agent for one TP53 variant (Y220C). For NF2 loss the single trial (NCT05789602) lists NF2 as one of several alternative alterations. Under the full-match reading both are priority gaps.
2. **Access for most subtypes depends on baskets that never mention thyroid.** See sensitivity j. Registry text admitting "any solid tumour" does not show that an ATC patient was ever screened or enrolled.
3. **Model gaps.** SWI/SNF loss is in 18.7% of patients and has no known authenticated ATC line. MTAP and CDKN2A deletion (about 25% each) have two donors each; MMR deficient / TMB-high (12.3%) has two.
   **Caveat that may explain part of this:** model counts are counts of *known* carriers. Lines outside DepMap usually have no copy-number or loss-of-function annotation in Cellosaurus, so deletions and SWI/SNF loss are likely under-recorded, while point mutations (BRAF, RAS, TP53, TERT) are well recorded. With Cellosaurus-only genotypes, MTAP, CDKN2A and EIF1AX have zero carriers. This layer shows where annotation or models are missing; it cannot tell the two apart.
4. **Fusion subtypes cannot be assessed in patients** (13 assessable; the structural-variant file held one record). No ATC line carries an NTRK, RET or ALK fusion.

## 7. Limitations

- All coding by AI; no clinician review; same-family models, so shared errors are possible.
- Eligibility is judged from registry text only. It says nothing about open sites, country, enrolment of thyroid patients, or actual access.
- Several counted trials are pharmacokinetic or mass-balance studies (NCT07372625, NCT07704658, NCT06672523), which are not treatment options in the usual sense. One counted trial is restricted to brain metastases (NCT02896335). NCT05039801 (PI3K) was a disputed row and its listed matched agent is not the title agent.
- Ten trials are counted under more than one subtype; subtype counts are not independent.
- Seven open rows sit exactly on the 24-month staleness boundary; none changes a class.
- Patient frequencies pool two cohorts by simple addition; five subtypes are discordant between cohorts (flagged in `patient_layer.csv`).
- Cell-line donors: some derivative lines (for example the OCUT-1 and OCUT-2 families) may be counted as separate donors; this was noticed by name only and not checked. No tier changes if they are merged.
- FDA labels only. PDX and organoid models were not assessed.
- Prior-art search (`notes/EXPLORATORY_PRIOR_ART_ATC_GAP_MAP.md`) was limited: the patient-frequency layer is already published; the trial-eligibility audit and model comparison were not found in that search, which does not establish that they are new.

## 8. What is not claimed

No claim that any drug works in ATC, that any trial is available to any patient, that any subtype is "untreatable", or that any finding here is new to the field. The table is a dated, AI-coded reading of public registries that needs review by a thyroid oncologist before any use.

## 9. Files

- `gap_map.csv`, `controls.csv`, `patient_layer.csv`, `models_by_subtype.csv`, `models_by_line.csv`, `models_by_*_PRECORRECTION.csv`
- `coding_final/`: final codes, both coders' codes and notes, agreement statistics, adjudication lists with notes
- `sensitivity/`: recomputed table, cell-by-cell comparison, all scenarios, trial lists, data checks
- `trial_candidates_internal.csv`: trial metadata
- Reproduce: `scripts/EXPLORATORY_atc_gap_map_fetch.py --run --prereg-sha256 <sha>`, then `scripts/EXPLORATORY_atc_gap_map_build.py --run --prereg-sha256 <sha>` (the coding files must be in `coding/`), then `scripts/EXPLORATORY_atc_gap_map_sensitivity.py`. The registry snapshot itself is not redistributed.
