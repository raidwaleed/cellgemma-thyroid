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

---

## Addendum, 25 December 2026 (WITA): second search, after Rounds 1 and 2 were scored

Written by a Claude Code session (AI assistant) for Raidh, at his instruction "Novelty recheck". This addendum **does not edit
the 3 Dec text above**; where the two disagree, this one is later. It was written **after** both rounds were locked, run and
scored, so nothing here could have influenced any verdict. The locked protocols and both `ANALYSIS.md` files make no novelty
claim, so none of them is contradicted and none was edited.

**Search scope.** 25 Dec 2026: four alphaXiv/bioRxiv searches (CellGemma audits since 1 Dec; CellGemma + thyroid; CellGemma +
GEO drug-treated external validation; retrieval/line-up evaluation designs), one Consensus search (30 peer-reviewed and
preprint records), one web search. Four papers were then read in full text, not from abstracts. Metadata for all four was
verified against Crossref on 25 Dec; Europe PMC was checked for journal publication. Still not exhaustive.

### 1. The headline claim survives, narrowed

No test of CellGemma against **measured drug-treated thyroid transcriptomes** was found. The nearest things are not that:

- **CellGemma's own paper does thyroid work** (Wang et al., `doi:10.64898/2026.12.02.770332`): virtual knockdown and
  15,000-compound screens in GPNMB-low thyroid carcinoma models, then *prospective wet-lab* testing of five compounds with
  anti-GPNMB CAR-T cells. That is a prospective antigen-induction experiment, not a test of predicted transcriptional
  responses against measured drug-treated transcriptomes. But it does mean **thyroid is the model's own showcase lineage**,
  and B-CPAP (our Round 1 line) appears in it. Any novelty sentence must not imply nobody has used CellGemma on thyroid.
- **Rocha-Gomes** (`doi:10.64898/2026.12.06.771718`, read in full) uses UPenn thyroid lines (GSE346114: TPC-1, B-CPAP,
  IHH-4, FTC-133) — confirmed from the primary source as **untreated baseline** RNA-seq, for CAR-T escape axes and
  vital-organ safety. No drug-treated thyroid transcriptomes, no retrieval test.

### 2. What is NOT novel, and was wrongly treated as such

Two papers take the same methodological idea we used, and both predate our scoring. **Neither was known to the 3 Dec or
21 Dec checks.**

- **Dong et al., 5 Dec 2026** (`doi:10.64898/2026.12.04.771352`, 9 authors, bioRxiv; read in full) audited **CellGemma** with
  an explicit **cross-compound mismatched control**: "every compound's prediction was scored against every other compound's
  ground truth". Domain: mouse reproductive toxicology (Sertoli `Invs` knockout; PFAS exposure, GSE262137). Result: the
  matched compound scored **worse** than the mismatched ones (three matched replicates mean AUC 0.411 vs four mismatched
  0.464; ΔAUC = −0.054). So **the question "does CellGemma's prediction for a drug fit that drug's own measured response
  better than other drugs' responses?" was already asked of CellGemma, three weeks before we scored Round 2.**
  They also report an **input echo**: 68–87% of predicted down-regulated genes were already in the prompt's top-1,000
  expressed genes, against a 5.5% chance level — a mechanism that would produce exactly our generic-template result.
  Their design is weaker than ours (3 vs 4 compounds, one context, AUC against a thresholded list, explicitly
  "not registered… exploratory"); ours is an exact enumeration over all 576 re-pairings under a hashed, locked protocol.
- **Li, Duan et al., 24 Aug 2026** (`doi:10.64898/2026.08.19.745729`, 9 authors, bioRxiv; still a preprint on 25 Dec,
  not journal-published; read in full) built **scDrugPerturb-Bench** and named both of our descriptive findings:
  - **"Non-matching signature decoys"** — the true signature's support versus the best decoy from another case, i.e. our
    line-up test. Across 12 models, "the median true-first fraction… was about 1.9%", and the best model ranked the true
    signature first in only 14.9% of cases.
  - **"Generic-response shortcuts"** — a training-derived generic response program scoring *higher* than the case-specific
    signature. **This is our S5 all-drug-template finding, already named in the literature.**
  - A strength-matched decoy control gives median discrimination accuracy ≈ 48.7%, i.e. chance.
  CellGemma is **not** among their 12 models (they predate its release).

**Consequence for the write-up.** The line-up design is not ours, the generic-template failure mode is not ours, and
cross-compound mismatched-control testing of CellGemma is not ours. What is left, and is still defensible: the **lineage and
data type** (human thyroid cancer lines, measured drug-treated bulk GEO transcriptomes), the **hub-robust exact test** with a
pre-tabulated decision rule, and the **locked, hashed, one-shot execution**. That is a narrower claim than the 21 Dec note
implies, and the draft has been corrected accordingly.

### 3. Our results are corroborated by this prior art

This is the upside. Round 2's null is not an isolated oddity:
- Dong et al. found the matched compound scoring below mismatched ones on CellGemma, in a different domain.
- Li et al. found a median true-first rate near 1.9% across 12 models, and chance-level discrimination once response
  strength is controlled.
Our exact `p = 0.104` with 3 of 8 in the top 14 sits inside that picture rather than against it. Their **input echo** also
supplies a candidate mechanism for our two sharpest findings (the unnamed MAPK genes and the generic template outranking the
applied drug) — a candidate, untested on our numbers.

### 4. Audit cluster count

The 21 Dec note counted 11 CellGemma follow-ups posted 5–17 Dec. On 25 Dec the searches surfaced at least 14 CellGemma-related
items, plus unrelated virtual-cell models still appearing weekly (Macro 14 Dec, Looped Virtual Cell 16 Dec, CLAMP 20 Dec,
CREST 23 Dec). Nothing posted 18–25 Dec touches thyroid or drug-identity retrieval on CellGemma.

### 5. Standing instruction

**Do not write "first" anywhere.** The defensible sentence is now:
> To our knowledge, no published evaluation has tested CellGemma against measured drug-treated thyroid cancer cell-line
> transcriptomes; cross-compound mismatched-control testing of CellGemma has been reported in reproductive toxicology
> (Dong et al. 2026), and signature-specificity and generic-response-shortcut testing is established for other perturbation
> models (Li et al. 2026).

Re-check again immediately before any submission; this field moved enough in four days to invalidate part of the 21 Dec note.
