# EXPLORATORY — PREREG VI preparation report ($0, CPU only, no model output)

Companion to `notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md` (DRAFT, not frozen). Nothing was run on a GPU; nothing published.

## What was built
* `run_inputs/`: 96 profiles (62 PREREG V all-cell + 17 x 2 crossover pools), `followup_drugs.csv`, `slot_grid.csv` (328 slots), `MANIFEST.json` (sha256 of inputs, V files, sources, baselines, caches).
* `baselines/`: G, DM (0.05/0.5/5 uM), NN (centred Spearman), NN tissue-matched, NNraw, leave-line-out DM for the crossover lines, extra-drug gate tables, token-cap check, Tahoe trametinib 0.05 uM DE cache.
* Arms: `xo_tahoe` 102, `xo_mix` 102, `dose005` 124 = 328 generations; extra-drug arm 0 (gate failed); no longer-token arm.

## Verification
* `CG_FAKE=1` run of the real runner over the whole grid (scratch dir): 328 rows, unique slot keys and slot seeds, concentration 0.5 / 0.5 / 0.05 per arm, 17/17/62 lines, preflight built and checked all 328 real prompts.
* Analysis `--selftest` (synthetic text, scratch dir): platform-informed data -> H-X1 and H-X2 supported (d 0.044 and 0.063, p 0.0001, 0.0002), dose arm null; dose-informed data -> H-D1 and H-D2 supported (d 0.229, 0.227); random text -> none supported. In the dose-informed run H-X1 shows p 0.027 at d 0.002 from random dropout noise alone, which shows the nominal 0.05 rate is not a safeguard against a false positive of this size.
* The build asserts that the PREREG V G, DM and DM5 values are reproduced.

## Numbers (all computed)
Held-out 62 lines: G 0.509, DM 0.771, DM5 0.765, DM005 0.613, NN 0.682, NNtissue 0.667 (48 lines), NNraw 0.629; PREREG V model 0.677.
Crossover 17 lines vs Tahoe truth: G 0.751, DM leave-line-out 0.937, DM5 0.903, DM005 0.911, NN 0.828, NNtissue 0.837.
Input QC: top-1000 Jaccard Tahoe pool vs MIX pool 0.122; Tahoe pool A vs B 0.555; MIX pool vs V all-cell 0.913.
Extra-drug gate: Bortezomib gap 0.041, Afatinib gap 0.032 (M1 0.584), Everolimus gap 0.091 -> none qualifies.
Token cap (PREREG V): 99.7% at the cap; 96.6% list >= 100 genes in both directions, 3.4% do not.

## Did not work / caveats
* The first background gate run produced an empty log (cache build only); rerun in the foreground succeeded.
* An automatic WIP snapshot commit (`681feac`) captured early copies of three scripts and four baseline files during preparation; it is not a freeze. No pre-existing file was edited.
* Tahoe controls need about 15 min of public range reads; caches are git-ignored (`data/cellgemma_assets/followup/`).
* The "seen line" status of Tahoe lines is an assumption (split unpublished).
