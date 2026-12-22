# EXPLORATORY PROTOCOL (DRAFT 1, NOT LOCKED): Round 2 of the thyroid reality check. Does CellGemma's predicted response single out the drug that was really applied, once "hub" drugs are controlled for?

**Written:** Tuesday 22 December 2026, about 21:52 WITA (Asia/Makassar, UTC+8); Draft 2 (pre-lock tasks) finished at about 22:15 WITA.
**Author:** Claude Code session (AI assistant) for Raidh Shaaz Waleed.
**Status:** DRAFT 2. **Nothing is locked, nothing has been generated or downloaded from measured data, nothing has been spent.** Raidh replied "Approve design" on 22 December 2026, which accepts D1 to D3, D6 and D7 (section 12); D4 (header-only look at the data files) and D5 (spending) are still open. Pre-lock tasks P1, P2, P3 and P6 are done (next section); P4 and P5 are not, and the lock has not happened. Everything here is **EXPLORATORY**: Paper #1's pre-registered core (`notes/PREREGISTRATION.md`, `FROZEN_SHA256SUMS.txt`) and the locked Round 1 files are not touched.
**Cost:** $0 for this draft. The plan needs one small paid step later (new CellGemma runs for drugs outside the panel; about 39 generations; rough guess $0.5 to $0.8, mostly GPU start-up; an earlier small speed-test run cost $0.54). **That step is NOT approved**; it needs a real quote and Raidh's go (section 7.7).

## What changed in Draft 2 (22 December 2026, after "Approve design")
- **Accepted by Raidh:** D1, D2, D3, D6, D7. **Still open:** D4 (header-only look at the data files) and D5 (spending). Nothing that needs either was done.
- **P1 done, structures resolved (section 7.4, Appendix E).** All seven new drugs resolved in PubChem and agree with an independent ChEMBL record on the full InChIKey (six drugs; auranofin, a gold complex, has no InChIKey in ChEMBL). PubChem's main interface kept answering "server busy", so its records were read through NCBI E-utilities. RDKit reproduces PubChem's key from each final string. Two things to know: auranofin uses the Tahoe-100M table's own SMILES, because the panel's recipe would keep only the sugar part of this gold complex; and for U0126 the two databases disagree on the double-bond geometry (same skeleton), so PubChem's exact-name record is used and the ambiguity is recorded. No pair was dropped.
- **P2 done, partly (sections 4 and 9).** The U0126 paper's Methods state a final concentration of 10 µM, so the "mM" in the GEO labels is a typo. The Methods of the dabrafenib (A1) and auranofin (B5) papers do not give the dose or time of the RNA-sequencing experiment, and I did not search their Results for it, to keep the blind; both stay "unknown" (this affects no gate and no arm choice). Learned from Methods only: A1 counts come from STAR and RSEM on hg38 (Gencode 41); B5 is QuantSeq 3' mRNA-Seq (counts of 3' tags per gene).
- **P3 done (D7).** PubChem's record for NU7441 (same compound and InChIKey as in the panel and in ChEMBL) lists KU-57788 as a synonym, and Europe PMC lists 45 records that mention both names, including the A3 paper itself; the A3 Methods give the supplier (TargetMol, product T6276) but no dose.
- **P6 done (section 4).** Class lists for S3 are fixed now: MEK = {PD0325901, Trametinib, Selumetinib, Refametinib}; BRAF = {Dabrafenib, SB590885, PLX-4720}. All have outputs in both lines. CI-1040 is in the panel but has no outputs; vemurafenib is not in the panel.
- **Not done:** P4 (needs D4), P5 (the analysis and generation scripts and tests; the parsers for the measured files depend on P4), the lock, the quote, any generation, any data download.

## 0. Plain-language summary (for Raidh)

- **Why a second round.** Round 1 could score only two of its three planned experiments. Its locked verdict was NOT SUPPORTED, but two experiments cannot rule out moderate skill. The December search (`notes/EXPLORATORY_thyroid_round2_candidate_search_2026-12-22.md`) found public thyroid drug experiments we had not used.
- **What Round 1 taught us, and what this draft does about it.** In Round 1 the model's *average* prediction over all drugs matched the real CAL-62 niraparib response better than niraparib's own prediction did (rank 1 against rank 3), and among the three drugs studied in Round 1 niraparib's prediction matched all three real responses best (ranks 3 to 4 of 146), including the two BRAF-inhibitor responses in B-CPAP. A "hub" drug that looks good for any response can fake a success. I tried the obvious fix (subtract the average prediction) on the Round 1 data and it did **not** remove the problem (section 6.2, Appendix B). So Round 2 does not only ask "is the true drug near the top of 146?". It asks whether each drug matches **its own** real response better than it matches the real responses to **other** drugs in the same cell line.
- **The test, as a line-up.** In each of two cell lines we have real responses to four different drugs (8505C: dabrafenib, NU7441 [named KU-57788 in its GEO series], auranofin, U0126; CAL-62: THZ531, THZ1, erianin, U0126). For every real response we place each drug's prediction among the 146 panel drugs (a percentile). If the model knows something drug-specific, each drug should do better for its own response than for the other three. We add up the four "own" percentiles per line and ask how often randomly re-pairing the four drugs with the four responses would do as well. That is counted exactly (24 re-pairings per line, 576 for both lines), so there is no random-number luck. Any shift that makes one drug look good for every response, or one response look easy for every drug, cancels out.
- **What counts as a pass:** exact chance 0.01 or lower is PASS, 0.05 or lower is SUGGESTIVE, anything else is NOT SUPPORTED (section 6.6).
- **How much it can detect (my simulation of made-up numbers, not CellGemma data; Appendix C).** If the model were moderately skilled (true drug typically around 37th of 146), the test would catch it about 39% of the time. If strongly skilled (typically around 18th), about 64%. So a second NOT SUPPORTED would mean "no strong skill in these thyroid lines", not "no skill". The model-skill assumption is mine and pairs are treated as independent, so the real power is probably a little lower.
- **The catch: it costs a little money.** Six of the eight test pairs use drugs that are not in our 146-drug panel (THZ531, THZ1, erianin, auranofin, U0126), so CellGemma has to be run for them first (3 repeats per cell line and drug; 39 generations including controls). Rough guess $0.5 to $0.8. Nothing is spent without your approval of a quoted amount.
- **What it cannot tell us.** Nothing about viability, patients or clinical use; nothing about thyroid lines other than 8505C and CAL-62; and the real doses are far from the 5 µM we asked the model about (section 9).
- **Expectations written before any Round 2 data are opened (mine, not facts).** NOT SUPPORTED is more likely than not: in Round 1 the BRAF-inhibitor pairs ranked below chance. For A1 (dabrafenib in 8505C) the model never lists any of the 10 MAPK-pathway genes (0 of 10, Appendix A), so I expect it to fail. The model's own repeats single out dabrafenib and NU7441 in 8505C perfectly (rank 1 of 146 every time), so there is something drug-specific in its output; whether it matches reality is exactly the question. U0126 is a MEK inhibitor and the panel holds four other MEK inhibitors, so a "MEK-like" match is the likeliest place for a positive (descriptive endpoint S3).

**What changes compared with Round 1** (details in the sections named):

| Item | Round 1 (locked) | Round 2 (this draft) |
|---|---|---|
| Primary question | is the true drug in the top 14 of 146? | does each drug match its own response better than the other drugs' responses in the same line? (6.4 to 6.6) |
| Pairs | 3 planned, 2 scorable | 8 primary in 2 lines; 5 secondary (section 4) |
| Model runs | all existing outputs | existing outputs for dabrafenib and NU7441; **new runs** for 5 other drugs (section 7) |
| Run-to-run drift check | not needed | 3 bridging regenerations and a gate G-gen (7.5) |
| Hubs / generic matches | descriptive flag (S5) | built into the test; S5 kept (6.7, 8) |
| Unreadable-file risk | one pair lost (anonymous "Sample 1..16" columns) | header-only look at the files **before** the lock, if approved (11, D4) |

## 1. Blinding statement (what I have and have not seen)
- **Round 2 measured data: nothing opened.** I read only public GEO catalogue text for the Round 2 series: sample titles and characteristics, series summaries, file names and sizes. The sample-record files also contain submitters' contact fields; I did not use them and none is copied into the repository (the manifest script reads only title, accession, characteristics and library description, and the committed manifest was scanned for contact words). No expression matrix, count table or processed table of a Round 2 series has been downloaded.
- **Round 1 measured data: seen, and used here as a development set** to check one scoring idea (section 6.2, Appendix B). That is allowed because Round 1 is finished; it means the template-adjustment rejection rests on three Round 1 responses only.
- **CellGemma predictions:** the existing outputs are frozen (hashes in section 3). I looked at them only in aggregate and only for model-only checks (Appendix A: self-retrieval, "hubness", shuffled-gene luck rates, whether the 10 MAPK genes are ever called). I computed **no** match between any prediction and any Round 2 measured response.
- **Papers:** for A3 I first read only the title and abstract on Europe PMC (to confirm that KU-57788 is a DNA-PKcs inhibitor). After the design approval I read **only the Methods sections** (picked by section title; Results, discussion and figure legends were not read) of four papers: A1 (PMID 42035477), B5 (PMID 39459033), B6 to B9 (PMID 36056964) and A3 (PMID 42049705), and printed their section headings. I extracted no gene list, fold change or effect direction from any of them. The papers behind B1, B3 and B4 were not read (their doses and times are in the GEO text).
- Any change after the lock goes into a deviations log (`results/EXPLORATORY_thyroid_round2/DEVIATIONS.md`, to be created at the lock), with the time and whether any score already existed.

## 2. Question, hypotheses and scope
- **H1 (primary):** within a cell line, CellGemma's prediction for the drug that was really applied matches that drug's measured response better, judged against the 146 panel drugs, than the predictions for the other drugs applied in that line do.
- **H0:** the drug labels are exchangeable among the measured responses of a line: the prediction carries no drug-specific information about which response belongs to which drug. (Hub drugs and "generic" responses do not violate H0; they cancel in the test, section 6.7.)
- **Not claimed:** anything about viability or clinical value; that 5 µM is the right dose; that the model "understands" biology; anything about lines other than 8505C and CAL-62; anything about Paper #1's pre-registered questions.
- **Training overlap (flag).** Tahoe-100M (one of several single-cell chemical-screen datasets named in the CellGemma report) lists auranofin and dabrafenib; it does not list THZ531, THZ1, erianin, U0126, DEL-22379, Y15 or NU7441 (checked by name against `drug_metadata.parquet`, 379 drugs; the report's other datasets were not checked). Whether the thyroid lines themselves are among the model's training cell lines was not checked.

## 3. Frozen inputs
| Item | Decision |
|---|---|
| Existing CellGemma outputs | `results/tierA_runpod/cellgemma_raw_outputs.csv` (sha256 `ad5dfd1182092dfeca56a9a40ddde2a001918a4418bfa0b654f3a7fc869fc803`) and `results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv` (sha256 `59b23376835dd3730812578e061e408394dd610630871afc1738e5205130fbd3`): 13 lines x 147 prompts (146 panel drugs + DMSO) x 3 repeats = 5,733 generations (1,989 + 3,744), 5 µM, T 0.7, 1,024-token cap. Used unchanged for every panel drug (dabrafenib and NU7441 in 8505C, and all 146 yardstick drugs). |
| Drug panel and parser | `drug_panel.csv` (sha256 `3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02`; 146 candidates with outputs); the frozen `parse()` in `scripts/score_cellgemma_outputs.py`; vote vector = 3-repeat mean of +1/-1 calls after HGNC mapping, exactly as in Round 1. |
| Round 1 code reused unchanged | `scripts/EXPLORATORY_thyroid_reality_check.py` functions (HGNC mapper, moderated t, gates, ranking helpers) are **imported, not copied or edited**; its hash is in the Round 2 lock. HGNC table and mapping files: `data/EXPLORATORY_thyroid_reality_check/` (hashes in its `MAPS_SOURCE.txt`). |
| New CellGemma outputs | produced after the lock by the frozen prompt builder `run_bundle/run_cellgemma.py` (sha256 `82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e`) with the line inputs in the frozen `run_bundle.zip`; settings and model revision in section 7.2; their hashes are committed **before** any measured file is downloaded (section 11). |
| Pair manifest | `results/EXPLORATORY_thyroid_round2/pair_manifest_DRAFT.tsv` (80 sample rows, 17 pair variants; every GSM and title checked against its expected pattern by `scripts/EXPLORATORY_thyroid_round2_manifest.py`; sha256 of the label files in its `.sources.json`). It becomes final at the lock. |
| New-drug structures | `data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv` (7 drugs) built offline by `scripts/EXPLORATORY_thyroid_round2_new_drug_smiles.py` from the committed public-record snapshots in `data/EXPLORATORY_thyroid_round2/source_snapshots/` (sha256 of every raw download in `RAW_INPUT_SHA256.json`); cross-checks in `new_drug_smiles_report.json`; summary in Appendix E. |
| Software | recorded at the lock (Python, numpy, scipy, pandas, openpyxl; the script for new runs also records torch and transformers). `xlrd` (old binary .xls) is not available; a file in that format would be "data not usable" unless pinned before the lock. |

## 4. The pairs
Each pair is one cell line, one drug and one published control-vs-treated comparison with at least 2 replicates per arm. GSM lists per arm are in the manifest. Rule used to pick doses and times, fixed now: dose closest to 5 µM on a log scale (ties to the higher dose); time closest to 24 h (ties to the earlier). The other arm of the same series is run as a sensitivity (S7).

**Primary pairs (8, two lines).** A line enters the primary test only if at least 3 of its pairs are informative.

| ID | Line | Drug (panel?) | Series, arms | Dose, time | Data format (from the catalogue; not yet opened) |
|---|---|---|---|---|---|
| A1 | 8505C | Dabrafenib (panel, existing outputs) | GSE327924: 4 control-shRNA vehicle vs 4 control-shRNA dabrafenib; shTAZ arms ignored | **not in GEO or in the paper's Methods** (unknown; Results not read) | RSEM counts table (STAR + RSEM on hg38, Gencode 41, per the paper's Methods) |
| A3 | 8505C | NU7441 (panel; the series calls it KU-57788) | GSE319513: 3 vs 3 | 20 µM, 24 h (48 h = S7; dose from the GEO text, the paper's Methods give only the supplier) | two author differential-expression `.xlsx` tables; **used only if they carry per-sample values** (5.5) |
| B5 | 8505C | Auranofin (new run) | GSE266999: 2 vs 2 (FRO arms ignored) | 3 µM (GEO text); **time not in GEO or in the paper's Methods** | per-sample files in a `.tar` (QuantSeq 3′ tag counts, per the paper's Methods) |
| B6 | 8505C | U0126 (new run) | GSE190711: 2 vs 2 | 10 µM (the paper's Methods state a final concentration of 10 µM; the GEO labels say "mM", a typo), 24 h | normalised counts in one Excel file |
| B1 | CAL-62 | THZ531 (new run) | GSE137697: 2 vs 2 | 400 nM, 6 h (100 nM = S7) | per-sample files in a `.tar` |
| B3 | CAL-62 | THZ1 (new run) | GSE120176: 2 vs 2 | 100 nM, 6 h | per-sample files in a `.tar` |
| B4 | CAL-62 | Erianin (new run) | GSE299493: 3 vs 3 | 50 nM, 48 h | raw counts and TPM tables |
| B7 | CAL-62 | U0126 (new run) | GSE190711: 2 vs 2 (shares its controls with B9) | 10 µM, 24 h | as B6 |

**Secondary pairs (descriptive; each can be added to the line-up only as a report, never to the primary test):** B2 (B-CPAP x THZ1, GSE120176; B-CPAP has only one primary-eligible response, so no within-line comparison is possible), B8 and B9 (8505C and CAL-62 x DEL-22379, GSE190711; 10 µM, 1 µM = S7), B10 (B-CPAP x Y15, GSE55603, Illumina array), A2 (8505C x dabrafenib + trametinib, GSE286108; a combination with a day-0 control, not time-matched).
**Excluded:** B11 (calcium tool compounds, intermittent exposure, 2010 array); the other-line series C1 to C3 and class D (no baseline profile for TPC-1, K1, KHM-5M, SW1736 in this repo; they need a baseline source chosen first). Round 1 pairs stay in Round 1 and are not pooled into any Round 2 p-value (S12 is a descriptive table only).
- **Same-target classes present in the panel (for S3, fixed in the script at the lock):** MEK {PD0325901, Trametinib, Selumetinib, Refametinib} for U0126; BRAF {Dabrafenib, SB590885, PLX-4720} for A1. No panel class is assigned to NU7441, THZ531, THZ1, erianin or auranofin.
- **Non-independence (stated now).** U0126 appears in both lines (B6, B7), so those two pairs are not independent evidence; THZ1 and DEL-22379 duplicates sit in secondary pairs.

## 5. How the measured response z is built (per pair; no CellGemma output used)
Round 1's pipeline, unchanged (imported), with these Round 2 specifics:
1. **Column assignment.** Samples are assigned to the control and treated arms from the manifest (GSM, title and library name in the GEO record). Every manifest GSM must map to exactly one column or file; otherwise **G3 fails** and the pair is "data not usable" (no guessing, the Round 1 lesson). GEO records for A1 and A3 carry a library name for each sample (A3: "Sample 1" to "Sample 12" in GSM order), which gives the key that was missing for Round 1's TT file.
2. **Gene symbols, scale, gene filter U, statistic.** As Round 1 sections 5.2 to 5.5: HGNC approved or unique previous symbols; counts become log2((count + 0.5) / (library size + 1) x 10^6), anything else (RPKM, TPM, normalised counts, arrays) becomes log2(x + 1) or the deposited log2 values; U = the 60% most highly expressed genes of the pair among the model vocabulary; z = Smyth moderated t of treated minus control.
3. **Per-sample archives (`.tar`) and Excel files.** Each per-sample file is read as one gene-ID column plus one numeric column; the Excel readers use `openpyxl`. Format rules for counts versus other scales are the Round 1 rules.
4. **Gates, measured data only:** G0 |U| at least 5,000; G1 Spearman-Brown reliability of the replicate contrasts at least 0.50 (as Round 1; with two replicates per arm there is one pair of contrasts, with three or four the mean of all pairs); **G2** (MAPK output genes) for A1 (BRAF inhibitor), B6 and B7 (MEK inhibitor): Round 1's G2 covered BRAF pairs only, so extending it to the MEK-inhibitor pairs is a Round 2 decision made now. Of the 10 MPAS genes present in U (at least 6 needed), at least 70% must fall with treatment; **G3** every manifest sample mapped. A pair that fails is "uninformative", is dropped from the primary line-up and nothing replaces it.
5. **A3 rule.** The two A3 files are author tables. If they carry per-sample counts or normalised values for all six samples of the chosen time point, the normal pipeline is used. If they carry only differential-expression statistics, A3 is dropped from the primary (no replicate-based gates are possible) and reported as a secondary using a signed z built from the author's p-value.

## 6. Prediction vectors, score, and the primary test
1. **Vote vector.** As Round 1 (section 6.1 there): frozen `parse()`, HGNC mapping, mean over the 3 repeats. New drugs use the new outputs; the existing 146 use the existing ones.
2. **Score.** rho(d, r) = Spearman correlation between drug d's vote vector and the measured z of response r over the genes of U (the raw Round 1 score).
   - **Template adjustment (subtracting the line's all-drug mean prediction) was tested and rejected.** On the three Round 1 responses it did not remove the generic match: median rho over all drugs went from about +0.02 to -0.10 (B-CPAP) and from +0.12 to -0.13 (CAL-62), i.e. the subtracted vectors still carry a negative template; niraparib stayed 4th to 5th in B-CPAP and became 9th in CAL-62 (Appendix B). On the model's own outputs the largest "hub" was just as strong after the subtraction in CAL-62 and B-CPAP (Appendix A).
   - **Standardising each drug's score against how it scores for other drugs' predictions was also tested and rejected:** it destroyed self-retrieval (top-14 rate 0.49, 0.28 and 0.37 against 0.87, 0.74 and 0.61 for the raw score) and made some drugs land in the top 14 for every response (Appendix A).
   - Both variants were judged on model outputs and Round 1 data only. The raw score stays primary because the line-up test below is what controls for hubs.
3. **Percentile.** pct(d, r) = (1 + c) / (M + 1), where c is the number of *other* panel drugs with rho at least as high as rho(d, r) (ties count against d) and M is the number of other panel drugs (145 if d is itself a panel drug, 146 otherwise). Lower is better. This puts every drug and response on one scale.
4. **Primary statistic.** For line L, let R_L be its informative primary responses (at least 3 needed) and d_r the drug applied for response r. T_L = sum over r in R_L of pct(d_r, r). T = T_8505C + T_CAL-62. Lower T is better.
5. **Null distribution.** For each line, all n_L! ways of assigning its n_L true drugs to its n_L responses (the real assignment is one of them). The joint set is the product over lines (576 for 4 + 4). Exact one-sided p = (number of joint re-pairings with T at most the observed T) / (total), computed by exact convolution (no random numbers). The identity is included, so the smallest possible p is 1/576 = 0.0017 for 4 + 4, 1/144 = 0.0069 for 3 + 4, 1/36 = 0.028 for 3 + 3, 1/24 = 0.042 for a single line of 4 and 1/6 = 0.17 for a single line of 3.
6. **Decision rule (fixed now).** p at most 0.01: **PASS**. p at most 0.05: **SUGGESTIVE**. Otherwise **NOT SUPPORTED**. **NO VERDICT** if no line has at least 3 informative primary responses, if the smallest possible p exceeds 0.05, or if the model-side gate G-gen (7.5) fails. PASS is reachable only if both lines qualify and at least one has four informative responses (4 + 4 or 3 + 4); with 3 + 3 or with one line alone the best possible verdict is SUGGESTIVE (a single line of 3 gives NO VERDICT).
7. **Why this controls for hubs.** If a drug's prediction is simply "close to everything" (a hub), it gets a good percentile for every response, so re-pairing drugs and responses leaves the total unchanged for that drug; the same holds for a response that is "easy" for every drug. Only an interaction (a drug doing better for its own response than for the others) moves T. In the simulation of Appendix C the test rejects at p at most 0.05 in 4.5% of cases with no skill and 6.6% with strong drug-level hubness (nominal 5%).
8. **What it does not control:** the real responses of two similar drugs in one line (for example THZ1 and THZ531 in CAL-62, or two MAPK drugs in 8505C) are alike, so swapping them changes little; this makes the test conservative for similar drugs, not invalid. Dependence between the same drug in two lines (U0126) is not modelled (limitation 9.8).

## 7. New CellGemma runs (needed for the primary test; after the lock, before any measured file is downloaded)
1. **What is generated.** 3 repeats (the existing design) for each of 13 line-drug combinations: **primary 6** (8505C: auranofin, U0126; CAL-62: THZ531, THZ1, erianin, U0126), **secondary 4** (B-CPAP: THZ1, Y15; 8505C: DEL-22379; CAL-62: DEL-22379), **bridging 3** (8505C: dabrafenib, NU7441; CAL-62: dabrafenib; panel drugs that already have outputs, regenerated only to check drift). 13 x 3 = 39 generations, all at 5 µM.
2. **Inputs and settings (copied from the existing runs; `run_bundle`, `modal/cellgemma_core.py`, `runpod/run_shard_runpod.py`).** Model `google/cellgemma-e4b` at the pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`; native bf16; Hugging Face generate with sampling, temperature 0.7, top-k 64 and top-p 0.95 from the model's generation config, at most 1,024 new tokens; the frozen prompt builder and the 13 line input files (top 1,000 expressed genes plus the mean-global list); seed formula of `cellgemma_core.batch_seed` with base seed 20261202; up to 16 conditions per generate call; `transformers==5.25.0`. The existing runs used an A100 80 GB community pod.
3. **Not bit-identical.** The 13 new conditions (39 generations) form different generate batches than the original 1,911 conditions (663 + 1,248), so the new repeats are not reproductions of what the original runs would have produced; they are samples drawn with the same settings. The bridging gate is there to catch a systematic difference.
4. **Drug names and structures.** The prompt needs a drug name and a SMILES string. Rule: (i) PubChem exact-name lookup gives the canonical isomeric SMILES and InChIKey; (ii) the InChIKey must agree with a second independent source (ChEMBL or the vendor page cited by the source paper); (iii) for auranofin the SMILES in the Tahoe-100M drug table is used if its InChIKey agrees; (iv) everything is recorded with its source in `data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv`, part of the lock. **If a compound cannot be confirmed from two sources before the lock, its pairs are removed from the primary before the lock, never after.** **Result (P1, done 22 December 2026):** all seven new drugs passed these checks and no pair was dropped (Appendix E; table `data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv`, built by `scripts/EXPLORATORY_thyroid_round2_new_drug_smiles.py` from committed snapshots of the public records). PubChem's main interface kept answering "server busy" (HTTP 503), so its records were read through NCBI E-utilities; the second source is ChEMBL, looked up by InChIKey. The strings follow the panel's own recipe (PubChem isomeric SMILES, largest fragment, RDKit canonical) with the one exception fixed in advance by rule (iii): auranofin uses the Tahoe-100M table's SMILES verbatim, because the largest-fragment step would keep only the sugar part of the gold complex. For auranofin ChEMBL holds the name but no InChIKey (metal complex); instead Tahoe's string is identical to PubChem's flat record (CID 24199313), which shares the InChIKey skeleton with the name-match record (CID 16667669).
5. **Gate G-gen (model outputs only, decided before any measured data are opened).** For each bridging combination, score the new 3-repeat mean vote vector against the 146 existing panel vote vectors of the same line (Spearman over the model vocabulary). Required: the same drug's existing vector ranks in the top 14 for at least 2 of the 3 bridging combinations (reference: held-out repeats of the existing outputs rank 1, 1, 1 for all three, Appendix A), **and** over all 39 new generations the mean number of called genes and the share of generations that stop at the token cap are within 25% of the existing outputs in the same lines. If G-gen fails the primary verdict is NO VERDICT ("new runs not comparable") and I stop and ask before any further spend.
6. **Order.** New outputs and a model-only report are committed with hashes before the `fetch` stage downloads any measured file, so the predictions cannot be influenced by the data.
7. **Money.** The two earlier runs cost $1.82 for 1,989 generations and $4.37 for 3,744 generations (measured from the account balance, start-up included: about $0.0009 to $0.0012 per generation), and a small speed test cost $0.54. A 39-generation job is dominated by pod start-up and model download, so my rough guess is $0.5 to $0.8 (about half an hour of an A100 at the earlier price of about $1.39 an hour). **Not approved.** I will bring a quote (GPU type, hourly price, hours, cap) before starting anything, and stop any pod I start.

## 8. Secondary endpoints (descriptive; none can change the verdict in 6.6)
- **S1 top-14 retrieval (Round 1 style).** For each informative primary pair: is the true drug within the top 14 of the 146 panel drugs (rank among 146 or 147)? Reported with the pair-specific "luck rate" from 10,000 shuffles of the gene order of z (as Round 1's S11), the exact chance of at least the observed number of successes, and the caution that this endpoint is **not hub-robust**.
- **S2 percentile matrices.** For each line a table with the true drugs as rows and the measured responses as columns; diagonal = the primary statistic's terms.
- **S3 class retrieval.** Best percentile among the drug's panel class (MEK members for U0126, BRAF members for A1), with chance from the class size.
- **S4 inverted sign.** Whether the true drug sits in the bottom 14.
- **S5 generic controls.** Position of the DMSO prediction and of the all-drug mean template among the panel for each response (flag if in the top 14).
- **S6 secondary pairs.** B2, B8, B9, B10, A2 reported in the same way (A3's table-only variant here if applicable). The model takes one drug per prompt, so A2 (a dabrafenib + trametinib combination) is scored twice, once with dabrafenib's and once with trametinib's existing vote vector.
- **S7 sensitivity arms.** A3 at 48 h, B1 at 100 nM, B8 and B9 at 1 µM.
- **S8 leave-one-pair-out.** The primary test repeated with each primary pair removed in turn (and with B7 removed, because U0126 appears twice).
- **S9 line retrieval** for the two panel drugs (A1, A3): rank of the true line among 13 using that drug's predictions from all lines.
- **S10 MAPK genes.** For A1, B6, B7: measured direction of the 10 MPAS genes and what the model called (for dabrafenib in 8505C the model calls none).
- **S11 luck rates** for every informative pair (as above).
- **S12 pooled descriptive table** of Round 1 and Round 2 results, with no pooled p-value.

## 9. Known limitations (stated in advance)
1. **Power.** Eight responses in two lines: about 39% power at moderate skill and 64% at strong skill (Appendix C). NOT SUPPORTED cannot rule out moderate skill.
2. **Two cell lines only (8505C, CAL-62).** B-CPAP, TT and the other lines are not in the primary test.
3. **Dose and time mismatch.** The model was asked at 5 µM. Measured: THZ531 400 nM (12.5 times lower), THZ1 100 nM (50 times), erianin 50 nM (100 times), auranofin 3 µM, U0126 10 µM, NU7441 20 µM, dabrafenib unknown. Times: 6 h (THZ531, THZ1), 48 h (erianin), 24 h (U0126, NU7441), unknown (A1, B5); the training data's exposure time was about 24 h (as stated in the Round 1 protocol). A dose-matched rerun (Stage 2) is optional and not approved (section 13).
4. **Different labs, platforms and conditions; cell-line identity not verified.** One GEO series labels B-CPAP as "anaplastic" carcinoma although it is papillary; the lines are taken by name.
5. **Small replicate numbers** (2 to 4 per arm); G1 flags the unreliable ones but cannot fix them.
6. **Truncated model output.** About 94% of generations stop at the 1,024-token cap, so only the first part of each gene list exists; in the three examples checked (Appendix A) the model called 654 to 755 genes at least once across the three repeats.
7. **New drugs come from a different run than the 146 panel drugs.** G-gen checks for drift but cannot prove equivalence.
8. **Non-independence.** U0126 appears in both lines; similar drugs (THZ1 and THZ531; MAPK drugs in 8505C) have similar responses. The exact test conditions on the observed matrices but does not model cross-line dependence.
9. **Hub control is built into the test, not proven.** The simulation (Appendix C) assumes simple additive hub shifts; real hubness may be more complex.
10. **Pair selection.** The pairs are the public ones that met the rule; they are not a random sample of drugs or lines.
11. **Scoring variants were examined on Round 1 data and model outputs.** The primary score is the raw Round 1 score; two alternatives were rejected on that evidence (6.2). Nothing was tuned on Round 2 data.
12. **File layouts unseen.** Until the header-only look (section 11, D4) or the `fetch` stage, the column layouts of the data files are unknown; a pair that cannot be read or mapped is dropped as "data not usable".

## 10. Interpretation, fixed in advance
- **PASS:** "In these two thyroid lines the model's predictions match the real response of the applied drug better than they match the real responses to the other applied drugs, beyond what re-pairing would give; drug-specific information transfers to measured thyroid data." Not a claim about viability or usefulness.
- **SUGGESTIVE:** hypothesis only; report which pairs drive it (S8) and why others might fail (dose, ceiling, gates).
- **NOT SUPPORTED:** "no evidence of drug-specific agreement in these case studies; the test could detect strong but not moderate skill." Together with Round 1 and Paper #1's Link 2 this would support the message that the model's thyroid outputs are of limited use for drug-specific questions.
- **NO VERDICT:** report gate values and stop; no replacement pairs.
- Reports go in `results/EXPLORATORY_thyroid_round2/ANALYSIS.md`, labelled EXPLORATORY, for Paper #2 only, never Paper #1.

## 11. Order of operations, and what must be settled before the lock
1. **Raidh reviewed Draft 1 and replied "Approve design" (22 December 2026):** D1 to D3, D6 and D7 are accepted as written; D4 and D5 remain open, separate yes/no answers.
2. **Pre-lock tasks, none needs any measured expression value:**
   - P1 **done** (22 December 2026): structures resolved and cross-checked for all seven new drugs, none dropped (section 7.4, Appendix E).
   - P2 **done, partly** (22 December 2026): U0126 = 10 µM confirmed; the dose and time of A1 and B5 are not stated in the papers' Methods and stay unknown (section 4); Results sections were deliberately not read.
   - P3 **done** (22 December 2026): PubChem lists KU-57788 as a synonym on the NU7441 record (same InChIKey as the panel and ChEMBL), and Europe PMC lists 45 records naming both; the A3 paper itself names KU-57788 (supplier TargetMol, T6276).
   - P4 **header-only structure look (NOT done; needs Raidh's explicit yes, D4):** download the data files of the seven series (a few tens of MB; sizes are in the candidate note), print only file names, table shapes, column names, ID type and whether entries are whole numbers; never a data value. This fixes the sample-to-column map for every pair before the lock and avoids another unreadable pair.
   - P5 (NOT done; the parsers for the measured files depend on P4) write the new-run script (a grid for the 13 conditions, 39 generations) and the Round 2 analysis script; write tests on synthetic data and on the frozen outputs only (including a test that the analysis stage cannot read measured files before the model-only gate is committed, and that the pairing test returns p near 1/576 for a planted perfect diagonal and about uniform p for random matrices).
   - P6 **done** (22 December 2026): S3 class lists fixed: MEK = {PD0325901, Trametinib, Selumetinib, Refametinib}; BRAF = {Dabrafenib, SB590885, PLX-4720} (section 4).
3. **Lock commit:** this protocol, the manifest, the SMILES table, both scripts, the tests, the pinned versions and the hashes of everything reused, in a NEW file `notes/EXPLORATORY_thyroid_round2_LOCK_SHA256.txt` (`FROZEN_SHA256SUMS.txt` and the Round 1 lock file are not edited), committed and pushed before any generation or measured download beyond P4.
4. **Generation stage (paid; separate approval of a quoted amount):** run the 13 conditions (39 generations), commit the outputs and the model-only G-gen report with hashes. G-gen must pass before step 5.
5. **`fetch` stage (needs Raidh's go):** download the measured files, check formats, build canonical matrices; prints only structure.
6. **`score` stage (one-shot, needs Raidh's go):** gates, primary test, secondary endpoints, tables, run record; a rerun needs a logged reason.
7. Write `ANALYSIS.md` with the verdict exactly as in 6.6.

Gates before running: `sha256sum -c FROZEN_SHA256SUMS.txt` shows 10/10 OK; `verify-lock` of Round 1 shows 14 files and no mismatches; Round 2 lock pushed; tests pass; nothing spent without an approved quote.

## 12. Decisions for Raidh
- **D1 (accepted 22 December 2026)** Use the within-line pairing test as the primary (hub-robust, lower power) instead of Round 1's top-14 count. Recommended.
- **D2 (accepted 22 December 2026)** Primary family = 8 pairs in 8505C and CAL-62 (A1, A3, B5, B6; B1, B3, B4, B7); B2 and the rest secondary. Recommended.
- **D3 (accepted 22 December 2026)** Dose and time rule: closest to 5 µM and to 24 h, other arm as sensitivity. Recommended.
- **D4 (OPEN)** Allow the header-only download and structure look of the seven data series before the lock (about a few tens of MB, prints no values). Recommended; this is a separate yes or no.
- **D5 (OPEN)** Money: nothing now. After the lock I bring a quote for about 39 generations (rough guess $0.5 to $0.8) and wait for your approval. The optional dose-matched Stage 2 (section 13) stays unapproved.
- **D6 (accepted 22 December 2026)** Accept the power (about 39% moderate, 64% strong) and the reading "NOT SUPPORTED means no strong skill". Alternative if you would rather not: skip Round 2 and take shortlist option 2 (antigen-priming atlas in real Tahoe data) instead.
- **D7 (accepted 22 December 2026)** Accept NU7441 = KU-57788 as a literature synonym; P3 is now done (see Draft 2 changes), so A3 stays primary.

## 13. Optional Stage 2 (NOT approved; no money without Raidh's approval of a quoted amount)
Regenerate CellGemma at each primary pair's measured dose, all 146 panel drugs plus the true drug, 3 repeats, for the 8 primary line-dose combinations: 8 x 147 x 3 = 3,528 generations. At the earlier measured rates (about $0.0009 to $0.0012 per generation, start-up included) that is roughly $3 to $4.5, so I would budget about $5; a real quote is needed. The same analysis would be run and reported separately; it would not replace the Stage 1 verdict.

## 14. Sources (existence checked against the stored GEO records or Europe PMC on 22 Dec 2026)
- Round 1: `notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md`, `results/EXPLORATORY_thyroid_reality_check/ANALYSIS.md`. Candidate search: `notes/EXPLORATORY_thyroid_round2_candidate_search_2026-12-22.md`.
- GEO series: GSE327924, GSE319513, GSE137697, GSE120176, GSE299493, GSE266999, GSE190711 (primary); GSE286108, GSE55603 (secondary); catalogue text only.
- A3 paper (PMID 42049705): title "Direct coupling and protective activation of DRP1 by the DNA-PKcs inhibitor KU-57788 synergizes with ferroptosis in anaplastic thyroid cancer cells" (DOI 10.1038/s41419-026-08595-3); its abstract describes KU-57788 as a selective DNA-PKcs inhibitor.
- Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol 2004. doi:10.2202/1544-6115.1027. Wagle M-C et al. A transcriptional MAPK Pathway Activity Score (MPAS). npj Precis Oncol 2018. doi:10.1038/s41698-018-0051-4.

## Appendix A. Model-only feasibility (existing outputs; no measured data)
Script `scripts/EXPLORATORY_thyroid_round2_prelock.py`, output `results/EXPLORATORY_thyroid_round2/prelock_feasibility.json` (22 Dec 2026). Hold out one generation per drug as a pseudo-response; candidates = mean of the other two repeats of every drug in the same line; chance of the top 14 is 0.0959. Variants: raw (Round 1 score); "adjusted" (candidate minus the line's all-drug mean vote vector); "adjusted + standardised" (then (score - mean) / SD over how the candidate scores against the other 145 candidates).

| Line | Variant | Same drug in top 14 (3 repeats x 146) | Median rank | Hubness: max / mean times a candidate lands in the top 14 for other drugs' pseudo-responses (435 possible) | Largest hubs |
|---|---|---|---|---|---|
| 8505C | raw | 0.872 | 1 | 168 / 39.4 | OF-1, Mirin, Crizotinib |
| 8505C | adjusted | 0.886 | 1 | 151 / 39.3 | HKMTI-1-005, AZD8186, XAV939 |
| 8505C | adjusted + standardised | 0.486 | 16 | 435 / 40.5 | AT13148, AZD7762, AZD8186 |
| CAL-62 | raw | 0.737 | 2 | 103 / 39.8 | EHT-1864, KRAS (G12C) Inhibitor-12, AZD8186 |
| CAL-62 | adjusted | 0.728 | 2 | 108 / 39.8 | GSK2578215A, EHT-1864, AZD8186 |
| CAL-62 | adjusted + standardised | 0.283 | 39.5 | 382 / 41.2 | AGI-5198, Veliparib, KRAS (G12C) Inhibitor-12 |
| B-CPAP | raw | 0.605 | 6 | 117 / 40.2 | Crizotinib, CPI-637, KU-55933 |
| B-CPAP | adjusted | 0.605 | 6 | 140 / 40.2 | AZD8186, KU-55933, Pazopanib |
| B-CPAP | adjusted + standardised | 0.368 | 32.5 | 428 / 40.9 | AZD3759, Mirin, AMG-319 |

- **Reading:** hubs exist (the strongest raw hub is about 4 times the mean in 8505C, about 2.6 times in CAL-62, 2.9 times in B-CPAP); subtracting the mean prediction does not remove them; the standardised variant breaks the score (self-retrieval collapses and some drugs land in the top 14 for every pseudo-response; its shuffled-gene luck rates were 0 or 1). The variants other than raw are not used.
- **Class A and bridging combinations (existing outputs):** 8505C x Dabrafenib: 665 genes called in at least one repeat; the same drug ranks 1, 1, 1 when each repeat is held out (raw and adjusted); shuffled-gene luck rate for reaching the top 14 about 0.09 (raw), 0.08 (adjusted). 8505C x NU7441: 755 genes; ranks 1, 1, 1; luck rate about 0.084 (raw) and 0.085 (adjusted). CAL-62 x Dabrafenib (bridging): 654 genes; ranks 1, 1, 1; luck rate about 0.097 (raw), 0.073 (adjusted). Luck rates come from 6,000 shuffles over a random 60% of the vocabulary (10,980 genes; standard error about 0.004). Across different draws of that gene set in earlier runs of the same script the raw rate ranged from about 0.084 to 0.103 and the adjusted rate from about 0.071 to 0.085, so every pair needs its own null (S11).
- **MAPK genes:** for 8505C x Dabrafenib none of the 10 MPAS genes is called in any repeat (in B-CPAP two of 10 were, Round 1 appendix).

## Appendix B. Development check on Round 1 data (already reported; no Round 2 data)
Script `scripts/EXPLORATORY_thyroid_round2_dev_on_round1.py` (imports the Round 1 locked script read-only), output `results/EXPLORATORY_thyroid_round2/dev_on_round1.json`. The raw ranks reproduce the locked Round 1 values (130, 3, 143), so the plumbing is sound.

| Response | Raw: true-drug rank / median rho over drugs / niraparib rank | Template-adjusted: true-drug rank / median rho / niraparib rank |
|---|---|---|
| P1 B-CPAP, dabrafenib | 130 / +0.02 / 4 | 135 / -0.10 / 5 |
| P2 CAL-62, niraparib | 3 / +0.121 / 3 (the all-drug template ranks 1st) | 9 / -0.13 / 9 |
| S-b B-CPAP, PLX-4720 stand-in | 143 / +0.025 / 4 | 143 / -0.099 / 4 |

Subtracting the template leaves each drug's vector as "its few calls minus a broad template", so the adjusted vectors correlate negatively with a response that resembles the template; the hub-like matches (niraparib, foretinib, lestaurtinib, XAV939) do not go away. This is why the primary test uses real responses of other drugs as the control instead.

## Appendix C. Power simulation (made-up numbers; no CellGemma or measured data)
Eight responses in two lines of four. The true drug's panel percentile is drawn as U^g (g = 1 no skill, 2 moderate: typical rank about 37th of 146 and top-14 chance 31%, 3 strong: typical rank about 18th and top-14 chance 46%); all other entries are uniform; pairs are treated as independent (optimistic). 6,000 simulated studies per row, exact 576-re-pairing test.

| Skill | p at most 0.05 | p at most 0.01 |
|---|---|---|
| none (g = 1) | 4.5% | 0.8% |
| none, with strong drug-level hub shifts (SD 1 on the logit scale) | 6.6% | 1.1% |
| moderate (g = 2) | 39% | 15% |
| strong (g = 3) | 64% | 33% |

For comparison, a Round 1 style top-14 count over 9 pairs (the 8 primary pairs plus B2; 3 or more successes, nominal chance 0.0959, exact tail 0.048) would have 57% (moderate) and 86% (strong) power in the same simulation, but it is not protected against hubs.

## Appendix D. Files made for this draft
`scripts/EXPLORATORY_thyroid_round2_prelock.py`, `scripts/EXPLORATORY_thyroid_round2_dev_on_round1.py`, `scripts/EXPLORATORY_thyroid_round2_manifest.py`; `results/EXPLORATORY_thyroid_round2/` (`prelock_feasibility.json`, `dev_on_round1.json`, `pair_manifest_DRAFT.tsv`, `pair_manifest_DRAFT.sources.json`). `scripts/EXPLORATORY_thyroid_round2_power_sim.py` (Appendix C; rerun reproduces the table, output in `power_sim_output.txt`). Added in Draft 2: `scripts/EXPLORATORY_thyroid_round2_new_drug_smiles.py` and `data/EXPLORATORY_thyroid_round2/` (`new_drug_smiles.tsv`, `new_drug_smiles_report.json`, `source_snapshots/` with the trimmed public records and the sha256 of every raw download). None is part of any lock yet.

## Appendix E. Structure strings for the drugs outside the panel (P1; generated from `new_drug_smiles.tsv`)
Recipe: PubChem isomeric SMILES, largest fragment, RDKit canonical (the panel's own recipe); auranofin: the Tahoe-100M table's string verbatim. "Key check" compares the full InChIKey of PubChem's record with the independent ChEMBL record, and RDKit's key of the final string with PubChem's.

| Drug | Role | PubChem CID | ChEMBL | Key check (PubChem vs ChEMBL; RDKit vs PubChem) | Formula | String given to the model |
|---|---|---|---|---|---|---|
| Auranofin | primary | 16667669 | CHEMBL1366 | n/a; skeleton identical | C20H34AuO9PS | `CCP(CC)CC.CC(=O)OCC1C(C(C(C(O1)[S-])OC(=O)C)OC(=O)C)OC(=O)C.[Au+]` |
| U0126 | primary | 3006531 | CHEMBL34704 | full InChIKey identical; full InChIKey identical | C18H16N6S2 | `N#CC(=C(/N)Sc1ccccc1N)/C(C#N)=C(\N)Sc1ccccc1N` |
| THZ531 | primary | 118025540 | CHEMBL4163879 | full InChIKey identical; full InChIKey identical | C30H32ClN7O2 | `CN(C)C/C=C/C(=O)Nc1ccc(C(=O)N2CCC[C@@H](Nc3ncc(Cl)c(-c4c[nH]c5ccccc45)n3)C2)cc1` |
| THZ1 | primary | 73602827 | CHEMBL3603847 | full InChIKey identical; full InChIKey identical | C31H28ClN7O2 | `CN(C)C/C=C/C(=O)Nc1ccc(C(=O)Nc2cccc(Nc3ncc(Cl)c(-c4c[nH]c5ccccc45)n3)c2)cc1` |
| Erianin | primary | 356759 | CHEMBL10557 | full InChIKey identical; full InChIKey identical | C18H22O5 | `COc1ccc(CCc2cc(OC)c(OC)c(OC)c2)cc1O` |
| DEL-22379 | secondary | 11224574 | CHEMBL5180742 | full InChIKey identical; full InChIKey identical | C26H28N4O3 | `COc1ccc2[nH]cc(/C=C3\C(=O)Nc4ccc(NC(=O)CCN5CCCCC5)cc43)c2c1` |
| Y15 | secondary | 78260 | CHEMBL374926 | full InChIKey identical; full InChIKey identical | C6H10N4 | `Nc1cc(N)c(N)cc1N` |

Notes per drug are in the `notes` column of the table (stereo ambiguity of U0126, the Z isomer of DEL-22379, the salt record of Y15, the gold complex auranofin). The two bridging drugs and the existing 146 use the panel's strings in `drug_panel.csv`.
