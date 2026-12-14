# EXPLORATORY: re-genotyping ATC cell lines with Landa et al. 2019

**Status: EXPLORATORY. Verdict under the frozen rules: UNINFORMATIVE. Partly unblinded (figure legends, disclosed). No wet-lab work. Not for public release until the licence of the source supplement is clarified (line-level states derived from it are in this folder).**

Pre-registration: `notes/PREREG_ATC_MODEL_REGENOTYPING.md` with Amendment 1 and reviewer decisions, sha256 `0852c930e5865de32db16baa6b9cb548a7f9cd1fc9b0e267bb84fd70bc889784`, frozen 14 Dec 2026 before any Stage 2 genotype value was read. Source: Landa et al., Clin Cancer Res 2019, doi:10.1158/1078-0432.CCR-18-2953, supplementary table workbook downloaded manually by the owner (pinned by sha256 in Amendment 1; not in git).

## 1. Question

The gap map (`results/EXPLORATORY_atc_gap_map/ANALYSIS.md`) found few or no authenticated anaplastic thyroid cancer (ATC) cell lines carrying SWI/SNF loss (0 donors), MTAP or CDKN2A deletion (2 each), MMR deficiency (2) and EIF1AX mutation (1). Most lines were simply unannotated for these genes. Can a published sequencing panel of thyroid cell lines fill in the unknowns?

## 2. Verdict

**UNINFORMATIVE.** Only 1.2% of the 248 unknown line-by-subtype cells were resolved; the frozen minimum was 25%. Both positive controls passed (BRAF V600E 33 of 33 lines concordant with DepMap/Cellosaurus; TP53 39 of 41, 95%).

Why so little could be resolved, all fixed before any value was read:

- Only 30 of the 60 authenticated ATC lines are in the Landa panel.
- MTAP is not on the assay (MSK-IMPACT 341/410), and the source gives copy number only as broad recurrent regions, not per-gene deletion calls. MTAP and CDKN2A deletion therefore stay unknown for every line.
- Absence of a mutation was not accepted as proof of non-carrier status, because loss can also occur by deletion, which the source does not tabulate. The source could only add carriers.

## 3. Results (counts of independent donors among authenticated ATC lines)

| Subtype | Carriers before | Carriers after | Unknown before | Unknown after | Tier |
|---|---|---|---|---|---|
| EIF1AX mutation | 1 | 4 | 48 | 45 | POOR → SUPPORTED |
| MTAP deletion | 2 | 2 | 50 | 50 | POOR (unchanged) |
| CDKN2A deletion | 2 | 2 | 50 | 50 | POOR (unchanged) |
| SWI/SNF loss | 0 | 0 | 52 | 52 | ABSENT (unchanged) |
| MMR deficient / TMB-high | 2 | 2 | 48 | 48 | POOR (unchanged) |

The three new EIF1AX carriers are C-643 and HTh83 (splice-site variants) and ACT-1 (p.P2L). EIF1AX was below the patient-frequency floor in the gap map, so this tier change does not affect any gap call.

## 4. Descriptive observation (pre-registered as descriptive, never decisive)

**SWI/SNF:** 26 of the 52 donors unknown for SWI/SNF loss were sequenced in the Landa panel, which covers ARID1A, ARID1B, ARID2, SMARCA4, SMARCB1 and PBRM1. None of the 26 carries a truncating or splice variant in these genes; the variants listed for them are missense or in-frame. So for **mutational** SWI/SNF loss, no authenticated ATC line was found in either source. Loss by homozygous deletion is not assessed by this source, and 27 unknown donors were not in the panel at all. The model gap for SWI/SNF loss therefore stands, but it is "not found" rather than "shown absent".

**MMR:** no new loss-of-function MMR variant in the ATC lines screened. (The only frameshift MMR variants in the table are in follicular, not anaplastic, lines and one tumour sample.)

## 5. Limitations and deviations

- Partly unblinded: three figure legends and one table footnote stated genotypes before freeze (listed in Amendment 1, section A1.0). None concerns a counted state.
- Panel gene coverage was taken from cBioPortal's IMPACT341/IMPACT410 lists, not from the source.
- Cell-line identity can drift between laboratories; names were matched to Cellosaurus and all 30 matches agree on accession.
- In `landa_regenotyping_by_line.csv` the column named `passports_state` holds the state derived from the Landa source (the column name was reused from the Stage 1 code). Stage 1 (Sanger Passports) was not run.
- The 248 unknown cells differ from the 251 in the draft; the script's number is used.

## 6. What is not claimed

No claim that any ATC line lacks SWI/SNF, MTAP or CDKN2A alterations; only that none is recorded in the sources examined. No claim about drug response.

## 7. Files

`landa_regenotyping_by_subtype.csv`, `landa_regenotyping_by_line.csv`, `landa_controls.json`.
