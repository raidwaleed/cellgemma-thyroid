# DRAFT — NOT SENT — for the repository owner to edit and approve

Target: a discussion post on google/cellgemma-e4b (Hugging Face) or an email to the model authors.

## Message

Subject: Independent check of cellgemma-e4b on MIX-Seq lines absent from Tahoe-100M, and two questions

Dear CellGemma team,

I am [name / affiliation], writing about an independent, exploratory check of google/cellgemma-e4b (revision 6212145e, bf16). We pre-registered the analysis rules, hashed them before any generation, and used public data only. The analysis was carried out with an AI assistant (Claude) under my direction. Code and pre-registrations: [repo URL once public].

We ran trametinib on 62 MIX-Seq cell lines not in Tahoe-100M. Sign agreement of the top-100 up/down genes (chance 0.50): model 0.677, a Tahoe drug-average list 0.771 (difference -0.094, 95% interval -0.116 to -0.073), nearest-Tahoe-line copy 0.682 (model 0.680 on the same two replicates as the copy comparison). On 17 lines present in both datasets, a Tahoe-style control input scored 0.986 and a MIX-Seq-style input 0.890 against Tahoe truth (17 of 17 lines), but the two tied against MIX-Seq truth (n = 4).

Two requests:
1. Could you share the cell lines and drugs in the training, validation and test splits, so that unseen-line claims can be tested properly?
2. What is the recommended way to format non-Tahoe input (normalisation, gene ordering, prompt wrapper), and does a native-platform held-out evaluation exist?

Limits of our test: one outside dataset, mainly one drug, one-replicate truth at 0.1 uM, and platform shift cannot be separated from unseen-line status. "Held out" means only absent from Tahoe-100M and the ten listed fine-tuning datasets; the split manifest is unpublished. Outputs reached the 1,024-token cap in most generations; an audit found this largely immaterial to our metric, with two untested caveats. The Tahoe-style advantage appears only against Tahoe-derived truth. Your report shows the model beating mean shift on its internal unseen-line splits; our data and baseline differ, so we do not see a contradiction. We also know of related community posts on this model's discussion page and elsewhere, including one Zenodo preprint record I have not read in full.

Thank you for releasing the model.

Kind regards,
[name / affiliation]

## Checklist for the owner before sending
1. Re-check every number against `results/EXPLORATORY_heldout_mixseq*/ANALYSIS.md` and confirm the full model revision hash.
2. Insert the repo URL only once the repository is public and licence files are in place.
3. Re-check the discussion page for replies, new threads and the split manifest request (thread #1) since 2026-12-08.
4. Decide the channel (public post or email) and add your own name and affiliation; add no other personal details.
5. Read the community items named in `notes/EXPLORATORY_PRIOR_ART_CELLGEMMA*.md` in full before citing any of them.
