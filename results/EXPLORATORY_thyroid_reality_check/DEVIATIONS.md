# Deviations log: EXPLORATORY thyroid reality check

One entry per change after the lock commit (time in WITA, what, why, and whether any CellGemma-vs-measured score existed at that time).

- 2026-12-22 08:20:06 WITA: none at the lock commit.

## Entry 1: what the first `fetch` found, and one pre-declared sensitivity analysis (2026-12-22 08:30 WITA; no score exists yet)

**State.** Lock commit `9d5d420` was pushed at 08:21 WITA. `fetch` then ran once, at 08:22 WITA, with the locked script (`verify-lock` passed; no override was used). It printed only file names, sizes, column names and which column went to which arm. No expression value has been displayed or used, nothing has been scored, and no CellGemma-versus-measured quantity of any kind exists. The locked script, protocol, tests and mapping tables are unchanged.

**Findings, all handled by the locked rules.**
- **F1, GSE114069 (P3 TT x dinaciclib, and S-c): not assignable.** The data columns are named "Sample 1" to "Sample 16". The 16 GEO sample records list their titles in the order TT 12h 0 nM x2, 12h 10 nM x2, 24h 0 nM x2, 24h 10 nM x2, then the same layout for MZ-CRC-1 at 20 nM. But no public record I could read says which column is which sample: the series text, the 16 sample records and the 16 BioSample records carry titles, agent, dose and time but no "Sample k" key, and the source paper's full text cannot be downloaded (publisher restriction). Protocol 5.1 says "cannot be assigned unambiguously: data not usable (no guessing)", so **P3 and S-c are DATA NOT USABLE**. Read depth from SRA (largest/smallest sample 1.20) is too even to tell column orders apart, so no depth check is used.
- **F2, GSE178267 (S-a, secondary): unreadable.** The file is a binary .xls and `xlrd` is not in the pinned environment; `ENVIRONMENT.txt` pre-declares this case as data not usable. S-a stays unusable. A later, clearly post-hoc rescue (installing `xlrd`) is possible; it cannot change the verdict.
- **F3, GSE217620 (P2): scale rule.** The file is named "counts" but not all entries are whole numbers, so the locked rule chooses log2(x + 1). Applied as locked.
- **Parsed:** P1 (18,438 genes), P2 (14,742 genes) and S-b (18,438 genes).

**Effect on the verdict.** Only P1 and P2 can be scored, so k <= 2 and the **locked headline verdict** is: both in the top 14, PASS (nominal chance 0.0092; about 0.0077 with the shuffled-z rates 0.093 and 0.083); otherwise NOT SUPPORTED; if a gate fails, k <= 1 gives NO VERDICT.

**Pre-declared sensitivity analysis S12 (new files only; it never changes the headline verdict).** `scripts/EXPLORATORY_thyroid_reality_check_p3_assumed_order.py` scores P3 and S-c under the **assumption** that column "Sample k" is the k-th sample in the GEO listing (GSM3132043 to GSM3132058). This is an assumption, not a documented fact. It runs only after the locked `score` stage, once, and only if three outcome-blind checks pass (they use no CellGemma prediction and no treated-versus-control contrast; they print PASS/FAIL and counts only):
- **K0, layout.** After `Geneid` there are exactly 16 columns "Sample 1" to "Sample 16" in order, and the catalogue lists exactly 16 samples whose titles are, in GSM order, the 8 TT titles (12h_0nM_1, 12h_0nM_2, 12h_10nM_1, 12h_10nM_2, 24h_0nM_1, 24h_0nM_2, 24h_10nM_1, 24h_10nM_2) and the 8 MZ-CRC-1 titles (the same with 20nM).
- **A1, cell-line blocks.** On the genes in the top half by mean log-CPM, with each gene centred across the 16 samples, every sample must have a higher mean Pearson correlation with the other samples of its own assumed block (columns 1-8 = TT, 9-16 = MZ-CRC-1) than with the other block. Required: 16 of 16.
- **A2, replicate pairing.** Within each block separately (same genes, centred across the block's 8 samples), the most correlated other sample of each sample must be its assumed replicate (1 with 2, 3 with 4, 5 with 6, 7 with 8). Required: at least 12 of 16.
- **If any check fails,** P3x and S-cx are not computed and the report says "assumed order not supported by the data".
- **If all pass,** P3x (24 h) and S-cx (12 h) are scored with the same locked code (gates G0 and G1, no G2, the same 146 candidates and seeds) and labelled ASSUMED COLUMN ORDER.
- **What the checks cannot show:** which replicate pair is treated. That rests on the GEO listing order (0 nM before 10 nM within a time point) and stays an assumption.
- **Reporting rule (fixed now).** The report shows the locked verdict first. Next to it, as descriptive only, it shows what the locked decision table would give if P3x counted as P3, and it says plainly if the two differ. Nothing in this entry may be reinterpreted after the locked scores are seen.

Files for S12 (not part of the lock list): the script above and `tests/test_EXPLORATORY_thyroid_reality_check_p3_assumed_order.py`.

## Entry 2: the one-shot runs (2026-12-22 08:38 WITA)
- 08:35 WITA: locked `score` ran once with the locked script (lock verified, no override). Verdict NOT SUPPORTED (k = 2, 1 success).
- 08:36 WITA: pre-declared S12 ran once after it. K0, A1 (16 of 16) and A2 (14 of 16) passed, so P3x and S-cx were scored. Its descriptive three-pair verdict (SUGGESTIVE) differs from the locked verdict; per the reporting rule fixed in Entry 1, the locked verdict is the headline.
- No locked file, rule, threshold or output was changed after the lock. The only additions after the lock are Entry 1, the S12 script and its tests (committed before scoring), and the result files and `ANALYSIS.md`.

