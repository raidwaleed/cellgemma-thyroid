# DRAFT — NOT SENT — for the repository owner to edit and approve

Purpose: ask a thyroid oncologist or ATC laboratory which question they would want answered with public data, instead of presenting a finding. This replaces `DRAFT_message_to_thyroid_lab.md` as the suggested first contact; that older draft stays as a record.

## Email

Subject: Which public-data question on anaplastic thyroid cancer would be useful to you?

Dear [Dr / Prof name],

I am [name / affiliation]. I run an independent computational project on public anaplastic thyroid cancer (ATC) data, carried out with an AI assistant (Claude) under my direction. I am not a clinician. Before doing more, I would like to ask what would be useful to someone who treats or studies this disease.

So far the work has produced mostly negative results, each pre-registered. Three observations may interest you; please tell me if they are already well known:

1. **Trial coverage is thin for TP53-altered and NF2-loss ATC.** In a December 2026 snapshot of ClinicalTrials.gov, each had one open genotype-matched trial whose text admits thyroid patients, and only as a partial match. Outside BRAF V600E and RAS, no open matched trial named thyroid cancer; access rested on solid-tumour baskets.
2. **Registry results rarely show who enrolled.** Of 51 such basket trials with posted results, 32 gave no breakdown by tumour type.
3. **No authenticated ATC cell line with SWI/SNF loss** was found in DepMap, Cellosaurus or the Landa 2019 panel, although about 19% of 187 sequenced patients carry such an alteration. Deletions were not assessable, so this is "not found", not "absent".

All eligibility coding was done by AI and no clinician has reviewed it.

My questions:

1. Are any of the three observations wrong, or already common knowledge?
2. Which of the questions below, if any, would be worth answering with public data? Or is there a better one?
   - Among trials open to ATC patients on paper, how many exclude them in practice: poor performance status, inability to swallow oral drugs, brain metastases, long washout or screening periods?
   - Which public cell lines best resemble patient tumours, and which common alterations have no model?
   - What is reported about non-BRAF ATC (RAS-mutant, TP53-altered) in trials of immunotherapy or targeted agents?
   - Why do ATC trials stop early, according to the registry's stated reasons?
3. Would you be willing to look at about 50 rows of the trial-eligibility coding and tell me where it is wrong?

Code, pre-registrations and corrections are available: [repo URL once public].

With thanks,
[name / affiliation]

## Checklist for the owner before sending
1. Re-check each number against `results/EXPLORATORY_atc_gap_map/ANALYSIS.md`, `results/EXPLORATORY_atc_basket_enrolment/ANALYSIS.md` and `results/EXPLORATORY_atc_model_regenotyping/ANALYSIS.md`.
2. The list under question 2 is the assistant's guess at what a specialist might want. It is not based on any specialist's input.
3. Choose the recipient yourself; the draft names no person or lab. Add only your own name and affiliation.
4. Send only when you are ready to share the repository or a clean copy of it.
