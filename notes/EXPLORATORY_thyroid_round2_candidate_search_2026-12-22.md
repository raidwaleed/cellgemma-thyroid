# EXPLORATORY: thyroid reality check, round 2: public-data search (labels only)

**Status:** EXPLORATORY search, nothing locked. Written Tuesday 22 December 2026, about 21:25 WITA by a Claude Code session (an AI assistant) for Raidh. I read only the labels of GEO samples (cell line, drug, dose, replicate, file names), never any expression numbers, so a new locked test can still be written blind. $0 spent, nothing published, nothing sent. Related: `results/EXPLORATORY_thyroid_reality_check/ANALYSIS.md` (round 1: locked verdict NOT SUPPORTED, k = 2).

## 0. In plain words
- **What I did.** I searched GEO (the public archive of gene-expression data) a second time, wider than on 21 Dec: six queries, 1,238 series, then I read the label of every sample in the 409 most relevant ones. The first scan only matched names in each series' title and summary, so it missed series whose cell line and drug appear only in the sample labels.
- **What I found.** 10 series (9 usable) put one of our 13 cell lines in a drug-versus-control experiment, giving 13 usable comparisons. 9 of those 10 series were already in the earlier scan, which could not recognise them because it read only titles and summaries; the sample labels show the pairs. **3 comparisons (A1 to A3) use a drug CellGemma has already been run on**, so they need no new model runs. **10 (B1 to B10) use other drugs**, which would need a few dozen new model runs (about $0.5 by my rough estimate; each new drug also needs its chemical structure string).
- **What it means.** A fresh, larger test is possible inside our 13 lines: 9 primary-eligible pairs plus 4 secondary ones, none looked at yet. With 9 pairs, a model that typically ranks the true drug about 37th of 146 would be caught about 54 percent of the time, and one that typically ranks it about 18th about 83 percent of the time (section 4). Two cell lines (8505C and CAL-62) carry 8 of the 9 pairs, so the real power is somewhat lower.
- **What does not work yet.** Series on other thyroid lines (TPC-1, K1, KHM-5M, SW1736) cannot be run through our pipeline: the model input for a line is built from the repo's DepMap table, and none of those four lines is in it (section 3, point 7).
- **What I recommend.** Draft a locked "Round 2" protocol on the new pairs, with no data opened and no money spent until you approve a quote. Round 1's results are already known, so they stay separate.

## 1. How the search worked
- Six eSearch queries on GEO DataSets (series and sample level; exact text in `results/EXPLORATORY_thyroid_round2_search/QUERIES.txt`): 1,238 series, 893 of them not in the earlier 347-series scan.
- Prescreen (human, expression profiling or sequencing, 4 to 600 samples, thyroid wording or a thyroid line name plus treatment wording, or a sample-level hit): **409 series**. Per-sample label records fetched for all 409 (0 failures).
- Classifier: 111 series name a thyroid line in their sample labels or text; 40 of those also contain a drug name I recognise; 28 also have a control-like sample. I also read the 57 thyroid-line series with control samples but no recognised drug name (by title and sample groups), so that unfamiliar compounds such as THZ531 were not lost. A looser spelling check for our 13 lines found one more series (GSE198459), which is genetic (doxycycline-induced YAP) and has no drug.
- About 25 series were then read sample by sample, and the series records (file names) of 14 shortlisted series were read. Tables: `classified_series.tsv` (all 409) and `candidate_pairs_curated.tsv` (the pairs below).
- I reran the repo copies of the prescreen and classifier scripts on the stored label files and got byte-identical tables.
- Class meaning. **A:** our line and a panel drug (no new model runs). **B:** our line and another drug. **C:** another thyroid line and a panel drug. D (not tabulated): other line and other drug.

## 2. Candidate pairs
"Panel" is the 146-drug set CellGemma was already run on, for each of the 13 lines, at 5 uM. "Tahoe-100M drug table" says whether the compound is among the 379 entries of that screen's drug metadata (one of the chemical-screen datasets named in the CellGemma report; others it names, such as SciPlex and L1000, are not checked here).

### 2.1 Class A: our line, panel drug (no new model runs)
| ID | GEO series | Line | Drug, dose, time | Same drug or class in our 146-drug panel? | In the Tahoe-100M drug table? | Replicates; assay | Provisional use |
|---|---|---|---|---|---|---|---|
| A1 | [GSE327924](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327924) | 8505C | dabrafenib (cells carrying a control shRNA, "shCtrl"); dose and time not in the GEO records (paper needed) | Dabrafenib | yes | 4 vs 4; RNA-seq | primary-eligible |
| A2 | [GSE286108](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286108) | 8505C (empty-vector control line) | dabrafenib + trametinib (a combination); 10 uM + 10 nM; 4 days (the GEO text reads "10M"; uM is my reading) | Dabrafenib + Trametinib (the true "drug" is a pair) | yes (both) | 3 vs 3; RNA-seq | secondary |
| A3 | [GSE319513](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319513) | 8505C | KU-57788; 20 uM; 24 h and 48 h | NU7441 (KU-57788 is a name used for it in the literature; see section 6) | no | 3 vs 3 at each time; RNA-seq | primary-eligible only if a rule for author tables is written first |

- **A1 (GSE327924, 8505C):** data: GSE327924_RSEM.tsv.gz. Format: RSEM counts table. Public 2026-06-24; PubMed 42035477. Issues: the control cells carry a control shRNA, not parental cells; the two shTAZ (knockdown) arms are ignored.
- **A2 (GSE286108, 8505C):** data: GSE286108_DESeq2_C.csv.gz ; GSE286108_DESeq2_DT.csv.gz ; GSE286108_Gene_count_C.csv.gz ; GSE286108_Gene_count_DT.csv.gz. Format: counts in two files (control, treated) plus author DESeq2 tables. Public 2025-01-12; PubMed 40360477. Issues: the control is DMSO at day 0, not day 4, so the drug and four more days of culture are mixed up; two drugs, so a rule for combinations is needed; AhR-knockout arms are ignored.
- **A3 (GSE319513, 8505C):** data: GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx ; GSE319513_KU_48HVSCON_48H_Gene_differential_expression.xlsx. Format: author differential-expression tables only (two .xlsx files; no counts). Public 2026-06-24; PubMed 42049705. Issues: only differential-expression tables are public; the "treatment" field repeats the KU-57788 text on all 12 samples (controls included), so control vs treated rests on the sample titles (CON_ / KU_).

### 2.2 Class B: our line, other drug (new model runs needed for the drug)
| ID | GEO series | Line | Drug, dose, time | Same drug or class in our 146-drug panel? | In the Tahoe-100M drug table? | Replicates; assay | Provisional use |
|---|---|---|---|---|---|---|---|
| B1 | [GSE137697](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137697) | CAL-62 | THZ531 (CDK12/13 inhibitor); 100 nM and 400 nM; 6 h | none | no | 2 DMSO vs 2 vs 2; RNA-seq | primary-eligible |
| B2 | [GSE120176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120176) | B-CPAP | THZ1 (covalent CDK7 inhibitor); 100 nM; 6 h | none | no | 2 vs 2; RNA-seq | primary-eligible |
| B3 | [GSE120176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120176) | CAL-62 | THZ1 (covalent CDK7 inhibitor); 100 nM; 6 h | none | no | 2 vs 2; RNA-seq | primary-eligible |
| B4 | [GSE299493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299493) | CAL-62 | erianin; 50 nM; 48 h | none | no | 3 vs 3; RNA-seq | primary-eligible |
| B5 | [GSE266999](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266999) | 8505C | auranofin; 3 uM; time not in the GEO records (paper needed) | none | yes | 2 vs 2; RNA-seq | primary-eligible |
| B6 | [GSE190711](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190711) | 8505C | U0126 (MEK1/2 inhibitor); 10 uM; 24 h (the GEO labels write "mM", almost certainly a typo; paper to confirm) | none (the panel holds four other MEK inhibitors: PD0325901, Trametinib, Selumetinib, Refametinib) | no | 2 vs 2; RNA-seq | primary-eligible |
| B7 | [GSE190711](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190711) | CAL-62 | U0126 (MEK1/2 inhibitor); as B6 | as B6 | no | 2 vs 2; RNA-seq | primary-eligible |
| B8 | [GSE190711](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190711) | 8505C | DEL-22379 (ERK dimerization inhibitor); 1 and 10 uM; 24 h | none (the panel holds two ERK inhibitors, SCH772984 and Ulixertinib, which work differently) | no | 2 vs 2 per dose; RNA-seq | secondary |
| B9 | [GSE190711](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190711) | CAL-62 | DEL-22379 (ERK dimerization inhibitor); 1 and 10 uM; 24 h | as B8 | no | 2 vs 2 per dose; RNA-seq | secondary |
| B10 | [GSE55603](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55603) | B-CPAP | Y15 (FAK inhibitor); 10 uM; 24 h | none | no | 2 vs 2; array (Illumina HumanHT-12 V4.0) | secondary |
| B11 | [GSE26237](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26237) | RO82-W-1 | ionomycin and BAPTA-AM (calcium tool compounds); ionomycin 2 uM, BAPTA-AM 6 uM; 5 h a day for 4 days (GEO protocol text) | none | no | 2 control vs 2 ionomycin vs 2 BAPTA-AM; array (Agilent 4x44K) | exclude |

- **B1 (GSE137697, CAL-62):** data: GSE137697_RAW.tar. Format: per-sample files inside a .tar archive (format not yet checked). Public 2022-09-19; PubMed none in the GEO record. Issues: the ChIP-seq part of the same study is GSE137696 (not usable); GSE137698 has the same title and 12 samples.
- **B2 (GSE120176, B-CPAP):** data: GSE120176_RAW.tar. Format: per-sample files inside a .tar archive (format not yet checked). Public 2019-03-01; PubMed 30924726. Issues: GSE120175 is the ChIP-seq part; GSE120177 has the same title and 12 samples, so use GSE120176 (the RNA-seq part).
- **B3 (GSE120176, CAL-62):** data: GSE120176_RAW.tar. Format: as B2. Public 2019-03-01; PubMed 30924726. Issues: same series and same drug as B2, so the two are not independent.
- **B4 (GSE299493, CAL-62):** data: GSE299493_TPM.txt.gz ; GSE299493_raw_counts.txt.gz. Format: raw counts and TPM tables. Public 2025-09-24; PubMed 40978473. Issues: none seen.
- **B5 (GSE266999, 8505C):** data: GSE266999_RAW.tar. Format: per-sample files inside a .tar archive (format not yet checked). Public 2024-10-24; PubMed 39459033. Issues: the series also holds a second line (FRO) that is not one of ours.
- **B6 (GSE190711, 8505C):** data: GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx. Format: normalised counts in one Excel file. Public 2021-12-15; PubMed 36056964. Issues: shares its DMSO controls with B8.
- **B7 (GSE190711, CAL-62):** data: GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx. Format: as B6. Public 2021-12-15; PubMed 36056964. Issues: same series and drug as B6, so the two are not independent; shares its DMSO controls with B9.
- **B8 (GSE190711, 8505C):** data: GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx. Format: as B6. Public 2021-12-15; PubMed 36056964. Issues: shares its DMSO controls with B6.
- **B9 (GSE190711, CAL-62):** data: GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx. Format: as B6. Public 2021-12-15; PubMed 36056964. Issues: shares its DMSO controls with B7.
- **B10 (GSE55603, B-CPAP):** data: GSE55603_RAW.tar ; GSE55603_non-normalized.txt.gz. Format: non-normalised Illumina table plus a .tar archive. Public 2014-03-06; PubMed 25277206. Issues: the TPC-1 and K1 arms of the series are not our lines; 2014 array.
- **B11 (GSE26237, RO82-W-1):** data: GSE26237_RAW.tar. Format: per-sample files inside a .tar archive. Public 2010-12-22; PubMed 21454643. Issues: calcium tool compounds with intermittent exposure; 2010 array.

### 2.3 Class C: other thyroid line, panel drug (not runnable yet, see section 3, point 7)
| ID | GEO series | Line | Drug, dose, time | Same drug or class in our 146-drug panel? | In the Tahoe-100M drug table? | Replicates; assay | Provisional use |
|---|---|---|---|---|---|---|---|
| C1 | [GSE171473](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171473) | KHM-5M (not one of our 13 lines) | YK-4-279; 0.3 and 1 uM; 24 h | YK-4-279 | no | 3 vs 3 vs 3; RNA-seq | later |
| C2 | [GSE191148](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191148) | TPC-1 (not one of our 13 lines) | Nutlin-3a; 10 uM; 24 h | Nutlin-3a (-) | no | 2 vs 2; RNA-seq | later |
| C3 | [GSE191148](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191148) | K1 (not one of our 13 lines) | Nutlin-3a; 10 uM; 24 h | Nutlin-3a (-) | no | 2 vs 2; RNA-seq | later |

- **C1 (GSE171473, KHM-5M):** data: GSE171473_all_compare.txt.gz. Format: one table named "all_compare" (looks like a comparison table; to check). Public 2021-04-06; PubMed 34221969. Issues: the line has no baseline profile in this repo.
- **C2 (GSE191148, TPC-1):** data: GSE191148_TPC1_K1_HTSeq_counts.txt.gz. Format: HTSeq counts table (TPC-1 and K1 together). Public 2022-11-01; PubMed 36456590. Issues: the line has no baseline profile in this repo; the series also holds GSK2830371 and combination arms (not used here).
- **C3 (GSE191148, K1):** data: GSE191148_TPC1_K1_HTSeq_counts.txt.gz. Format: as C2. Public 2022-11-01; PubMed 36456590. Issues: same as C2.

Other-line series with other drugs (class D), not examined in detail: GSE211371 (TPC-1, pralsetinib, 50-day adaptation), GSE199018 to GSE199022 (TPC-1, RET and FGFR inhibitors), GSE264049 (KHM-5M, GDC-0994, an ERK inhibitor), GSE37441 (SW1736 and a melanoma line, vemurafenib 2 uM time course, array), GSE49414 (TPC-1, RPI-1, array). GSE121117 (SW1736, RNA-seq) shows only a genotype label, so its drug design is unclear from the labels.

### 2.4 Used in round 1, or excluded
- **Round 1 series (results already known, not part of a fresh test):** GSE171483, GSE217620, GSE114069 (sample key still unknown) and GSE178267 (old Excel format, unread); `results/EXPLORATORY_thyroid_reality_check/ANALYSIS.md` says which pair each fed.
- **Excluded, with reasons:** GSE168616 (1 vs 1, no replicates); GSE79400 (1 sample per group); GSE213940 (non-coding RNA array; valproic acid alone has 1 sample); GSE349074 (a targeted RT-PCR array with 1 sample per condition); GSE197534, GSE198459 and GSE102225 (genetic knockdown or overexpression, no drug); GSE137696, GSE120175 and GSE219292 (ChIP-seq, not expression); GSE137698 and GSE120177 (same titles as the studies above, with the sample counts of both parts added up, so they look like the combined series; not confirmed); GSE262493 (ATAC and bisulfite sequencing); GSE19934 and GSE49401 (microRNA arrays); GSE235468 and GSE346114 (untreated baselines); GSE152529 (237 samples, of which a single one is from one of our lines, TT2609-C02).

## 3. Design problems the protocol must handle
1. **Same line, same drug.** 8505C carries 4 and CAL-62 carries 4 of the 9 primary-eligible pairs; THZ1 appears twice (B2, B3) and U0126 twice (B6, B7). Pairs sharing a line or a compound share the model's habits, so they are not fully independent. The protocol should use a test that respects lines and compounds (for example a permutation within line) and say so up front.
2. **Messy controls and labels.** A1 uses control-shRNA cells, A2's control is day 0 rather than day 4, A3's treatment field is the same on every sample, controls included, B6 and B7 give doses in "mM". Each needs a written rule before any data is opened.
3. **Several file formats.** Counts (A1, A2, B4), per-sample files inside .tar archives (B1, B2, B3, B5; new parsing code), normalised counts in Excel (B6 to B9), an old array (B10) and, for A3, only author-made differential-expression tables.
4. **Dose gap.** Real doses run from 0.05 uM (erianin) to 20 uM (KU-57788); the existing outputs are at 5 uM. The primary test would use the 5 uM outputs, with dose-matched runs as a separate sensitivity analysis (section 5).
5. **Unfamiliar compounds.** Of the new compounds (B1 to B10) only auranofin (B5) is in the Tahoe-100M drug table. Among panel drugs, dabrafenib, trametinib and dinaciclib are in it, while niraparib, Nutlin-3a, YK-4-279 and NU7441 are not. The model may know less about some compounds than others, so a failure on one is a different finding from a failure on a well-known drug. Report compounds in and out of the Tahoe table separately.
6. **Combinations and classes.** A2 is a two-drug combination; U0126 has four same-target drugs in the panel. A "class success" has a much higher chance level (about 0.33 for a four-drug class) than a single-drug hit (0.095), so the single drug (added as a 147th candidate) must be the primary test and the class only secondary.
7. **New compounds and new lines need inputs the model prompt requires.** The prompt is built from the drug name and its chemical structure string (SMILES) plus the line's baseline profile (`rc.build_prompt(drug_name, smiles, conc, source, mean_global)` in `scripts/nb_cells_common.py`). (a) Each new compound needs a SMILES; PubChem name lookups: unchecked: PubChem answered HTTP 503 (server busy) to all eight name lookups (THZ531, THZ1, erianin, auranofin, U0126, DEL-22379, Y15, NU7441) on 22 Dec 2026, in two separate attempts, so whether each name resolves is not known. `scripts/step2b_resolve_smiles.py` does this lookup; auranofin also has a structure string in the Tahoe-100M drug table. (b) The 13 lines' baselines were built from the repo's DepMap 26Q3 expression (`scripts/step2d_build_model_inputs.py`). The repo's DepMap model table (2,154 models, 26 of thyroid lineage) has no entry for TPC-1, K1, KHM-5M or SW1736, and the CCLE 2019 annotation file has none of them either, so class C and D series cannot be run until a baseline source is chosen (for example the untreated samples of the same GEO series, which would mean opening expression values).

## 4. How many pairs are enough?
I model the true drug's rank among 146 as 146 x U^g, with U uniform: g = 1 is no skill, larger g is more skill, and the typical (median) rank is 146 x 0.5^g. "Moderate skill" (g = 2) is a typical rank of about 37th and the true drug in the top 14 in about 31 percent of pairs; "strong skill" (g = 3) is a typical rank of about 18th and top 14 in about 46 percent. The mean-rank test adds up the true drug's rank over all pairs and uses more information than the top-14 rule. Powers are the chance of reaching p at most 0.05 or p at most 0.01 and assume independent pairs, so real power is lower (section 3, point 1). The model is an assumption, not a measured property of CellGemma.

| Pairs | Mean-rank test, p<=0.05, moderate skill | p<=0.05, strong skill | p<=0.01, moderate skill | p<=0.01, strong skill | Top-14 rule at p<=0.05 (needs this many hits; chance if moderate) |
|---|---|---|---|---|---|
| 4 | 34% | 56% | 15% | 33% | 2 of 4 (37%) |
| 6 | 43% | 70% | 21% | 47% | 3 of 6 (27%) |
| 9 | 54% | 83% | 30% | 64% | 3 of 9 (56%) |
| 13 | 67% | 92% | 42% | 80% | 4 of 13 (61%) |

So 9 to 13 pairs would turn a "cannot tell" into a fair test, but even then only skill of at least moderate size is likely to show; a small effect would still be missed. Round 1 had k = 2.

## 5. What new model runs would cost (rough estimates, not quotes)
Basis: the repo's own earlier Runpod A100 runs cost about $0.0012 to $0.0014 per generation (`notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md`, section 13), and a start-up (model download and load) of about 0.4 to 0.6 hours at about $1.19 per hour, so about $0.45 to $0.70 (`notes/MORE_GPU_OPTIONS.md`). A "generation" is one model answer.
- **Stage 1: the new drugs at the existing 5 uM, 3 repeats each, 10 line-drug combinations (B1 to B10): 30 generations, about $0.49 to $0.74.** Class A needs nothing new.
- **Stage 2 (optional, later): dose-matched runs of all 146 panel drugs plus the new drug at each pair's real dose, 3 repeats.** 8 line-dose combinations for the primary pairs (11 for all pairs with a known single dose): 3,528 to 4,851 generations, roughly $4.7 to $7.5. This would also test the dose gap seen for dinaciclib in round 1.
- **Class C and D:** not costed, because those lines have no baseline profile in our pipeline (section 3, point 7).
A real quote is needed before any approval; I will not start a rental without your approval of a specific amount.

## 6. Limits of this search
- GEO only, and mostly text matching. Series that never name a thyroid line or a drug in their GEO text, or that sit in other archives (ArrayExpress, SRA only, supplementary tables), are not covered. The medullary line TT is too short to search by name, so it is found only through the wider thyroid wording.
- The sample-level query (Q3) was read only up to its first 3,000 of 8,247 matching samples, so some series that name a line only in their sample records may be missing.
- Dose or time is missing in GEO for A1 and B5; the papers may be needed (some papers are publisher-blocked from here).
- Chosen from labels only, but not blind to the existence of the series or to what their papers say.
- The synonym KU-57788 = NU7441 rests on the literature: Europe PMC finds the paired phrase "NU7441 (KU-57788)" in 25 articles and "NU7441, also known as KU-57788" in 2 (PubChem was rate-limited when I tried it). Cite a primary source at the lock.
- The search scripts are utilities (not unit-tested, not part of any locked analysis); the raw label files are not stored (public, re-fetchable).

## 7. Decisions for you
1. **Draft the locked Round 2 protocol** on the primary-eligible pairs (A1, A3 and B1 to B7), with A2 and B8 to B10 as secondary (recommended). Before any data is opened I would also read the papers for dose and time, peek at column names only in the processed files, resolve the structure strings, and cite a primary source for NU7441.
2. **Keep Round 1 separate** and report a pooled descriptive view at the end (recommended).
3. **Money:** none now. Stage 1 would be about $0.49 to $0.74 and Stage 2 roughly $4.7 to $7.5 (estimates), each asked separately with a quote.
4. **Alternative:** skip Round 2 and move to the next idea on the shortlist (the antigen-priming atlas in real Tahoe data).

## 8. Files
- `results/EXPLORATORY_thyroid_round2_search/`: `candidate_pairs_curated.tsv`, `classified_series.tsv`, `QUERIES.txt`, `earlier_scan_uids.txt`.
- `scripts/EXPLORATORY_thyroid_round2_search/`: `search_collect.py <outdir> <earlier_scan_uids.txt>`, then `prescreen.py <outdir> <earlier_scan_uids.txt>`, `fetch_labels_par.py <outdir>`, `classify.py <outdir> <repo root> <earlier_scan_uids.txt>`; viewers `show.py <classified.tsv> [classes [groups]]` and `designs.py <outdir> <GSE ids...>`. Run each with `python3 -I`.
