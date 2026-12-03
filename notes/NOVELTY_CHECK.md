# Novelty check (EXPLORATORY background; not part of any pre-registered analysis)
Written 3 Dec 2026 (WITA, UTC+8) by an AI assistant (Claude Code) for Raidh. Answers "did we do novel work?".
**Search scope:** one Consensus query ("CellGemma predicted transcriptional response drug sensitivity evaluation") and one
alphaXiv query (keyword "CellGemma"), 3 Dec 2026. Titles and abstracts only. Finding nothing is not proof that nothing
exists: very recent preprints may not be indexed yet. Repeat the search before claiming priority anywhere.

## What appears new
- **No independent evaluation of CellGemma was found.** The only CellGemma items were Google's own release pages, both
  dated 1 Dec 2026: the announcement (alphaXiv `2612.cellgemma`) and the technical report
  (alphaXiv `deepmind-media:gemma/cellgemma-report`). None tested it against drug sensitivity, and none used thyroid lines.
- **The design is uncommon for this area:** pre-registered before any output existed, frozen and hashed inputs, a
  mandatory drug-potency baseline (B1), and the null reported as a null.

## Why "first" is a weak claim
- The model was two days old when this was written. Priority mostly reflects timing, and other external tests are likely
  soon. Whether and when to write it up is Raidh's decision (`notes/PAPER_OUTLINE.md`, open decisions).

## What is not new
- **The conclusion type:** simple baselines matching complex drug-response models is established, e.g. Bernett et al. 2026,
  *Nat Commun*, DrEval (doi:10.1038/s41467-026-72903-w; already in `notes/LITERATURE.md` B2).
- **The idea of predicting sensitivity from predicted expression:** other models report positive results, e.g. a latent
  diffusion model (Kim et al. 2026, *Bioinformatics*) and PertDiff (2026, *Bioinformatics*), both from abstracts only and
  **not yet citation-checked**. Our negative result for CellGemma with S1 contrasts with them, but it covers one model,
  one score, 13 lines and one dose.
- No new biology and no wet-lab work. This is a methods test, not a finding about treating thyroid cancer.

## Most original remaining piece
The input-shift test (`notes/PREREG_INPUT_SHIFT.md`; not run) asks whether a bulk RNA-seq input degrades a
single-cell-trained LLM virtual-cell model. No published answer to that specific question was found.

## Relevant caveat found
"Cell lines that share a well are not independent observations in the Tahoe-100M drug screen" (alphaXiv `2611.01604`,
Nov 2026; abstract only, not checked). It could affect the measured Tahoe A549 data used as truth in the input-shift test.
Recorded as a limitation in `notes/PREREG_INPUT_SHIFT.md`.

## Overall
A careful, reproducible negative result, novel mainly because it is early. A plausible short research note, not a major
finding.
