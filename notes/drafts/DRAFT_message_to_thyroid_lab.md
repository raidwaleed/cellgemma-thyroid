# DRAFT — NOT SENT — for the repository owner to edit and approve

## Email

Subject: Question: YAP/TEAD–AP-1 dependence in NF2-altered anaplastic thyroid cancer?

Dear [Dr / Prof name],

I am [name / affiliation], running an independent computational project on public anaplastic thyroid cancer (ATC) data. The analysis was carried out with an AI assistant (Claude) under my direction. I would value your view on one question.

Does the NF2-altered subset of ATC depend on the YAP/TEAD–AP-1 axis? TEAD inhibitors are in early trials for NF2-altered tumours, and in a limited search I found no thyroid cohort.

The evidence is weak. In DepMap CRISPR data, FOSL1 was somewhat more essential in 34 NF2-loss lines than in 1,019 others after adjusting for tissue (difference -0.261, q 0.016). It clears the pre-set threshold (-0.25) by only 0.011; about half the effect comes from lung lines (without them, -0.163). Only 2 NF2-loss thyroid lines exist, so there is no thyroid check. The pathway and FOSL1 in ATC are already published (AP-1 with YAP/TAZ-TEAD: Zanconato 2015; FOSL1 and TEAD-inhibitor resistance: Paul 2025; FOSL1 in ATC, via NK-cell immune escape: Huo 2026, abstract only), as is NF2 loss acting through YAP-TEAD in RAS-driven thyroid cancer (Garcia-Rendueles 2015). I did not find FOSL1 tested in NF2-altered ATC. This is a hypothesis from public cell-line data with no wet-lab validation; five other analyses in the project found nothing that survived its own checks.

Is this already known to you, and would a FOSL1 knockdown or TEAD-inhibitor experiment in NF2-altered versus NF2-intact ATC lines seem worthwhile? I can share code and pre-registrations: [repo URL once public].

With thanks,
[name / affiliation]

## Checklist for the owner before sending
1. Re-check every number against `results/EXPLORATORY_atc_public_data/ANALYSIS_FOLLOWUP.md` section 7.
2. Citations were checked on 2026-12-08 (`notes/EXPLORATORY_CITATION_CHECK.md`): Paul 2025 in full text; Zanconato 2015, Huo 2026 and Garcia-Rendueles 2015 as abstracts only. Read them yourself before sending and update the trial status.
3. Choose the recipient yourself; the draft names no lab or person. Add only your own name and affiliation.
4. Send only after the repository is public and licence files are in place.
