# EXPLORATORY: novelty shortlist (21 Dec 2026)

**Status: EXPLORATORY. Nothing in this note is a result.**
I looked only at sample labels and catalogue entries of the public thyroid datasets, not at their expression values, so a protocol can still be locked blind. Nothing was spent, committed, pushed or published. Written for Raidh: plain language, jargon explained as it appears.

---

## 1. Recommendation

Do **Option 1 (thyroid reality check)** first.
It closes the biggest open caveat in our own work: CellGemma agreeing with the 45-line Tahoe average (our "Link 1" result) does not show it has *thyroid-line-specific* skill. It costs $0 because the CellGemma outputs already exist, and nothing in the December wave of CellGemma audits appears to have done it.

| # | Idea | New? | Cost | Effort | What the answer tells us |
|---|------|------|------|--------|--------------------------|
| 1 | **Thyroid reality check.** For a thyroid line treated with drug X in a public dataset, does CellGemma's prediction for X resemble the measured response more than its predictions for the other 141 panel drugs do? | Looks open | $0 (optional GPU <= $2, needs your OK) | 1-2 days after the protocol is locked | Whether CellGemma has drug-specific and line-specific skill on thyroid, or returns a template |
| 2 | **Antigen-priming atlas in real Tahoe data.** Which drugs raise GPNMB, HLA-A/B/C, B2M, PD-L1 only in *some* lines, and can that be predicted from the line's baseline? | Partly open | $0, large download | 3-5 days | Whether drug "priming" of CAR-T targets is predictable, or must be tested drug by drug at the bench |
| 3 | **Replicate the viability "ceiling" with PRISM** (up to about 280 Tahoe drugs, versus the 39 we used) | Not new; strengthens Paper 1 | $0 | 2-3 days + a manual download | Whether our null (strict unseen-line + unseen-drug rho about 0) survives a roughly 5x larger drug set |
| 4 | **Palbociclib -> GPNMB.** Bench test only | Mechanism plausible, not new | wet lab | weeks | Computation is exhausted: no public palbociclib-treated thyroid data found |

---

## 2. What changed since the 3 Dec novelty check

`notes/NOVELTY_CHECK.md` (3 Dec) says no independent CellGemma evaluations exist. **That is no longer true** (I did not edit that file).

- As of 21 Dec, alphaXiv lists 11 CellGemma follow-up preprints posted 5-17 Dec, most of them audits. I read the relevant pages of five; for the other six I only saw abstract snippets.
- **Already taken, do not repeat:**
  - dose-awareness (Dong et al., 10.64898/2026.12.16.774690; pre-registered, A549/L1000);
  - "is it just its own static prior" (Pham et al., 10.64898/2026.12.06.771668; OSF pre-registered);
  - benchmark shortcuts, literature bias, and the GPNMB follow-up drugs (Rocha-Gomes, 10.64898/2026.12.06.771718);
  - A549 persister screen and drug-name blinding (Zahran, Zenodo 10.5281/zenodo.25075424);
  - AML drug sensitivity and antigen priming (Bayindir "LeukoFlux", 10.64898/2026.12.09.772087).
- **Not found in any of them:** a test against *measured drug-treated thyroid cell-line transcriptomes*. (Rocha-Gomes uses UPenn's thyroid RNA-seq GSE346114, which is untreated baseline data.)
- **New caution about Tahoe-100M itself.** Huang (NUS), arXiv 2611.01604, 1 Nov 2026: the ~50 cell lines in one Tahoe well are grown and sequenced together and share a "well effect" that a repeat well does not reproduce. Consequences for us (my reading, not yet tested on our numbers):
  - a "45-line consensus" for one drug is one well's answer, not 45 independent answers;
  - leave-one-line-out tests are inflated (the other lines of the same well sit in training), which fits what we saw;
  - our strict test (unseen line AND unseen drug) holds out the whole drug, so it avoids this leak.
  - Any new Tahoe analysis should treat the *well* as the experimental unit.

---

## 3. Public drug-treated thyroid data that exists (catalogue check only)

I scanned 347 GEO series (thyroid + perturbation keywords) and cross-matched against our 13 lines and the 158-row drug panel.

| GEO | Line (ours?) | Drug (in panel?) | Dose / time | Platform, replicates | Use |
|-----|--------------|------------------|-------------|----------------------|-----|
| GSE171483 | B-CPAP (yes) | Dabrafenib (yes); vemurafenib (no; PLX-4720 is the in-panel analogue) | dabrafenib 2 uM, vemurafenib 20 uM; 48 h | Affymetrix Clariom S microarray; 3 technical replicates | primary |
| GSE217620 | CAL-62 (yes) | Niraparib (yes) | read from the GEO record before locking | RNA-seq; 2 vs 2 | primary |
| GSE114069 | TT (yes) | Dinaciclib (yes) | 10 nM; 12 h and 24 h | RNA-seq; 2 vs 2 per time | primary, large dose gap vs our 5 uM |
| GSE178267 | 8505C (yes) | Vemurafenib (no; PLX-4720 analogue) | 2 uM | RNA-seq; 2 replicates | secondary (proxy drug) |

Checked and **not usable**: GSE235468 (16 lines incl. 11 of ours, but untreated profiles only), GSE346114 (B-CPAP, FTC-133, IHH-4, TPC-1, untreated), GSE221329 (CUTC lines, not ours), GSE190711 (ERK inhibitors not in panel), GSE266999 (auranofin, not in panel), GSE179786 (paclitaxel-resistant 8505C, not a clean drug-vs-vehicle design).
**No public palbociclib-treated thyroid transcriptome turned up** in the 347 series.

Existing CellGemma outputs: Dabrafenib, Dinaciclib, Niraparib, PLX-4720, Palbociclib, Trametinib, Ulixertinib, Paclitaxel each have 13 lines x 3 generations at 5 uM (about 5,700 generations in total in `results/full142_combined/scores_per_generation.csv`; raw gene lists in `results/tierA_runpod/` and `results/rest_gdsc2_runpod/`).

---

## 4. The options in detail

### Option 1: Thyroid reality check (recommended)

- **Question.** CellGemma returns lists of genes it thinks go up or down. For each real (line, drug) pair above, build a score = mean measured change of the genes CellGemma calls "up" minus the mean for the genes it calls "down". Do that for all 142 panel drugs in the same line. **Primary endpoint: does the true drug (or an in-panel same-target analogue) land in the top 14 of 142?** (A "retrieval" test.)
- **Why it is informative even with 4 pairs.** By luck a pair lands in the top 14 about 10% of the time; getting >= 3 of 4 by luck is roughly 0.4% (approximate, the pairs are not fully independent).
- **Secondary endpoints (all fixed in advance).**
  - Does CellGemma's *line-specific deviation* (its prediction for this line minus its own average across the 13 lines) correlate with the measured response? This tests "template vs real thyroid skill" without using Tahoe at all.
  - Same comparison against the Tahoe consensus, flagged as noisy because of the well effect.
  - B-CPAP x dabrafenib positive control: a published MAPK-output gene set (gene list to be copied from the source paper before locking) should fall in the measured data and in the prediction.
- **Novelty check.** Searched alphaXiv on 21 Dec for CellGemma + thyroid or genotype-dependent response; the audit cluster uses A549, L1000, BeatAML, KP4, CRC data. Not exhaustive.
- **Data / compute / cost.** Four GEO series (above) + existing generations. CPU only. $0. Optional: regenerate matched doses (e.g. dabrafenib 2 uM, dinaciclib 0.01 uM) on a rented GPU, likely a few dollars at most; **needs your explicit approval of the amount**.
- **How to lock.** `notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md` naming the pairs, score, top-14 rule, secondary endpoints, DE method, exclusions and the "no peeking" rule; hash it in a **new** file (not `FROZEN_SHA256SUMS.txt`); git commit **before** downloading any expression matrix. An OSF registration would make it citable but is outward-facing, so only with your approval.
- **What a null looks like.** True drug in the top 14 in <= 1 of 4 pairs, and no positive line-specific correlation. Reading: "on thyroid lines CellGemma behaves like a static template", consistent with the audit cluster but in the lineage that matters to us. I would also report real-replicate reliability so a null cannot be blamed on noisy data.
- **Risks.** Only 4-5 pairs, so a case series rather than a general claim; dose and time mismatch (5 uM vs 2 uM / 48 h; dinaciclib 5 uM vs 10 nM); microarray vs RNA-seq; verdicts depend on how "ground truth" is thresholded (Dong et al. and the "ground truth definition" preprint make this point), so use continuous scores and fix everything first.

### Option 2: Antigen-priming atlas (real Tahoe data, narrow antigen list)

- **Question.** For GPNMB, HLA-A/B/C, B2M, PD-L1 (and TPBG, LY6K if expressed): how much of a drug's effect is line-specific, and can it be predicted for an unseen line from its baseline expression?
- **Novelty.** The *concept* is not new: single-antigen drug screens exist, e.g. 1,114 FDA-approved drugs screened for B7-H3 upregulation [3], CRISPR plus drug work on BCMA (HDAC7, Sec61) [4], and ibrutinib -> CD19 (bioRxiv, May 2026). I found no Tahoe-scale atlas with a well-aware line-specificity decomposition, but only two searches were run.
- **Design hint from the NUS paper.** Use *within-well deviation* (a line's change minus the mean of the other lines in the same well) as the estimand; the well effect cancels there.
- **Data / cost.** Tahoe pseudobulk DE shards on Hugging Face (the repo script already reads 39 drugs by byte-range). Full-library size not measured yet. $0.
- **Lock.** Antigen list, estimand, within-well permutation null and unseen-line CV fixed first. Repo rule: *pause broad scans until 1-2 focal claims are locked*; this is narrower than earlier scans but still larger than Option 1, so do it after Option 1.
- **Null.** Line x drug interaction no larger than the within-well permutation null, or not predictable from baseline: "priming cannot be forecast; choose drugs empirically".

### Option 3: PRISM replication of the viability ceiling

- **Why not GDSC1.** Name-matching GDSC1+GDSC2 (621 compounds) against Tahoe gives only about 51 matches versus the 39 already used, so GDSC1 adds roughly a dozen drugs.
- **Why PRISM.** 284 of Tahoe's 356 unique drug names appear in the Broad Repurposing Hub (name match; an upper bound for what PRISM actually screened).
- **Blocker.** DepMap's download page returns a human-verification page to my container, so the PRISM files would have to be downloaded manually (or from a mirror I can verify).
- **Lock / null.** Fix the drug-name matching table and the strict unseen-line + unseen-drug split before computing any correlation. Null: rho stays near 0 beyond the drug-average baseline B1 with >= 100 matched drugs, which makes the ceiling claim much stronger. A positive would mean 39 drugs was hiding signal, which would change Paper 1's discussion.
- **Honest label.** A robustness extension, not a discovery.

### Option 4: Palbociclib -> GPNMB (bench only)

- GPNMB is a known senescence-associated antigen that rises with lysosomal stress [1][2], and palbociclib is known to push cells into senescence, so a rise is plausible. That is a mechanism argument, not a thyroid result.
- Real Tahoe pan-cancer data show only a small effect (mean GPNMB log2FC +0.219, 57.8% of lines positive; with the well caveat the effective number of lines is smaller). LeukoFlux reports near-zero priming effects in AML.
- No public data can test it in thyroid lines. Only a bench experiment can. Use the thresholds already in the wet-lab pack.

---

## 5. Dropped

- Dose-awareness audit: scooped (Dong et al.).
- "Does CellGemma beat its static prior" in general: scooped (Pham et al.).
- GDSC1 extension: about 12 extra drugs only.
- Re-running viability prediction with CellGemma: the ceiling study says even real transcriptomes do not beat B1 under strict CV.

## 6. Open items for Raidh

1. Which option to turn into a locked protocol (I recommend 1).
2. Whether to allow a small GPU spend for matched-dose regeneration (needs an amount from you; not required for Option 1).
3. Whether to commit this note to the dev branch (not done).
4. `notes/NOVELTY_CHECK.md` needs a dated addendum about the December audits (not done).

## 7. Sources and honesty notes

- Search-tool results, **not yet run through the OpenAlex verification used for `notes/LITERATURE.md`**.
- [1] Suda et al. 2021, Nature Aging: https://consensus.app/papers/details/w:30844cb8-722d-4398-854e-4f962a6e006d/?utm_source=claude_desktop
- [2] Suda et al. 2022, Scientific Reports: https://consensus.app/papers/details/w:d3c4a00b-b5f2-47a2-91ae-752be3d97017/?utm_source=claude_desktop
- [3] Lee et al. 2024, J Exp Clin Cancer Res (B7-H3 drug screen): https://consensus.app/papers/details/w:34e30478-0782-4f30-b50c-df8e582524fd/?utm_source=claude_desktop
- [4] Ramkumar et al. 2020, Blood Advances (BCMA CRISPR screens): https://consensus.app/papers/details/w:2276ef81-7e95-4908-b736-9c55e253c3d2/?utm_source=claude_desktop
- Huang 2026, arXiv 2611.01604 (Tahoe well effect): https://www.alphaxiv.org/abs/2611.01604
- Environment: I installed `pyarrow` (already listed in `requirements.txt`) in the cloud container to read Tahoe metadata. Scratch files (GEO scan, Tahoe drug list, Hub list) live in the session scratchpad and will not persist.
