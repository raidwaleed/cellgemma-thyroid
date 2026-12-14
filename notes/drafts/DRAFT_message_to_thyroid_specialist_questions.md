# DRAFT — NOT SENT — for the repository owner to edit and approve

Purpose: ask a thyroid oncologist or ATC laboratory which question they would want answered with public data, instead of presenting a finding. This replaces `DRAFT_message_to_thyroid_lab.md` as the suggested first contact; that older draft stays as a record.

## Email

Subject: Which public-data question on anaplastic thyroid cancer would be useful to you?

Dear [Dr / Prof name],

I am [name / affiliation]. I run an independent computational project on public anaplastic thyroid cancer (ATC) data, carried out with an AI assistant (Claude) under my direction. I am not a clinician. Before doing more, I would like to ask what would be useful to someone who treats or studies this disease.

So far the work has produced mostly negative results, each pre-registered. Five observations may interest you; please tell me if they are wrong or already well known:

1. **On written criteria, about six in ten "available" trials would bar a frail ATC patient.** In a December 2026 snapshot of ClinicalTrials.gov, 70 open genotype-matched trials had text that does not exclude thyroid cancer. Of these, 35 cap performance status at ECOG 1 and 27 require the ability to swallow; 43 have at least one of those or an airway or vessel exclusion. After removing those 43, no trial remains for TP53-altered, NF2-loss or SWI/SNF-loss ATC. These trials are not stricter than comparable trials for other tumours; the criteria are ordinary early-phase ones. The cut-off (ECOG 1) is my choice, not a clinical standard.
2. **ATC trials stop early about twice as often as other thyroid cancer trials.** 18 of 42 closed ATC treatment trials were terminated, withdrawn or suspended (43%), against 42 of 217 (19%) for other thyroid cancers. Of 17 stated reasons, 7 cite slow accrual and 5 cite sponsor or funding decisions; none cites safety.
3. **Trial coverage is thin for TP53-altered and NF2-loss ATC** even before the screen in point 1: each had one open matched trial, and only as a partial match.
4. **Registry results rarely show who enrolled.** Of 51 solid-tumour basket trials with posted results, 32 gave no breakdown by tumour type.
5. **No authenticated ATC cell line with SWI/SNF loss** was found in DepMap, Cellosaurus or the Landa 2019 panel, although about 19% of 187 sequenced patients carry such an alteration. Deletions were not assessable, so this is "not found", not "absent".

All coding was done by AI and no clinician has reviewed it. A literature search (also by AI, mostly at abstract level) found related published work for points 3 to 5, and general work on eligibility criteria and trial termination, but no audit specific to ATC for points 1 and 2.

My questions:

1. Are any of the five observations wrong, or already common knowledge? In particular, is ECOG 1 a sensible line for point 1?
2. Which of the questions below, if any, would be worth answering with public data? Or is there a better one?
   - Where do non-BRAF ATC patients (RAS-mutant, TP53-altered) appear in published basket-trial results, and with what outcomes?
   - Would a maintained list of ATC models (cell lines, xenografts, organoids, mouse models) with genotype and authentication status be useful to laboratories?
   - Published ATC cohorts disagree on how common some alterations are (for example TP53 and MTAP). Would reconciling them in a larger registry cohort help trial planning?
3. Would you be willing to look at about 50 rows of the trial-eligibility coding and tell me where it is wrong?

Code, pre-registrations and corrections are available: [repo URL once public].

With thanks,
[name / affiliation]

## Checklist for the owner before sending
1. Re-check each number against the `ANALYSIS.md` files under `results/EXPLORATORY_atc_practical_eligibility/`, `EXPLORATORY_atc_trials_stopped/`, `EXPLORATORY_atc_gap_map/`, `EXPLORATORY_atc_basket_enrolment/` and `EXPLORATORY_atc_model_regenotyping/`. Point 1 rests on an analysis that returned UNINFORMATIVE on its first run and INFORMATIVE after a disclosed correction; say so if asked.
2. The list under question 2 comes from an AI literature search (`notes/PRIOR_ART_ATC_FOLLOWUPS_2026-12-14.md`), not from any specialist's input.
3. Choose the recipient yourself; the draft names no person or lab. Add only your own name and affiliation.
4. Send only when you are ready to share the repository or a clean copy of it.
