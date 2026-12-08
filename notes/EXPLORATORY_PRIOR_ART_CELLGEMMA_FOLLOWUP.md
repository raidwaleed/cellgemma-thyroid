# Prior-art follow-up: two closest items and a truncation audit (2026-12-08)

Method note: pages were fetched through a tool that returns a summary of the page, not the raw text. Quotes below are the short quotes that tool returned; they were not checked against the raw page. The README fetch declined to reproduce the README verbatim, so it is a summary. Nothing was edited in the repo and nothing was committed.

## Check 1. The two unread closest items

### (i) github.com/cwlachap/cellgemma-ranking-ood
Opened: raw README.md (summary), paper/MANUSCRIPT.md via raw.githubusercontent.com (both halves; summary). Not opened: the PDF, notebooks, result files, release page text, any commit history. The README says development version-control history is not included, so a first-commit date cannot be read from the repo. The manuscript draft is v0.20.1, dated 2026-12-08 (same day as this check); the Amendment-13 run is dated 2026-12-07. The README says a bioRxiv posting is pending.

- Data and cell lines: Tahoe-100M DMSO controls for SW 900 and Hs 766T; LINCS L1000 plate ASG002_BICR6_24H_X1_B35 (BICR6, 119 compounds); DepMap 24Q2 SW 900 and DOK (raw and Tahoe-calibrated); Tabula Sapiens tongue/lung/skin and GEO/CELLxGENE oral tissue. Model runs mostly use the community Q8_0 GGUF in llama.cpp, with checks on BF16 GGUF and the official BF16 checkpoint under transformers. Token cap 8192.
- Compared: cultured vs primary-tissue "Source" cell profiles and uncalibrated vs Tahoe-calibrated DepMap builds, scored on whether generation terminates (SW 900 terminated 6/6, tissue 1/42; uncalibrated 0/8 vs calibrated 24/24; under transformers 1/10 vs 10/10). A pre-registered compound ranking on BICR6 vs measured L1000 reversal, and vs a mean-shift prior (MDG).
- Conclusion (their words): "Source construction convention, not cell identity, induces non-termination." Ranking: "CellGemma > MDG on 85/119, sign-test p = 3.3e-6", median 0.100 vs 0.091, "not separable from a magnitude-only predictor".
- Held-out status: they say the model card and report do not disclose whether BICR6 was held out, so the ranking "may be measured partly in distribution". They do not test MIX-Seq or any lines they can call held out.
- (a): No. Their model beats the mean-shift prior on most compounds (small gain) on a plate whose held-out status is unknown. No nearest-seen-line copy baseline on held-out lines.
- (b): Partial, different factor. They show strong sensitivity of generation behaviour (termination) to how the control-cell input is built (calibration to Tahoe convention, same cell line). They do not score response accuracy for the same lines under two platform styles against two truths.
- (c): No. The only overlap numbers are BF16 vs Q8 outputs (median signed Jaccard 0.440) and same-drug vs different-drug prefix Jaccard 0.198 vs 0.062 within capped tissue draws. No overlap of outputs for one line under two input styles.
- Verdict: **overlapping finding with different data** for (b) (input convention drives model behaviour, measured by termination, on other lines); **different** for (a) and (c).

### (ii) Zenodo preprint 10.5281/zenodo.24943842 (cited in HF discussion #30)
Opened: https://zenodo.org/doi/10.5281/zenodo.24943842 (record page, summary). Not opened: the PDF (cellgemma-preprint-v1-alex00010.pdf) or the GitHub repo alex00010/cellgemma-measured. Published 2026-12-07, v1, the only version. Title: "Measuring the setup, not the score: prompt format, rank-dominated magnitudes and evaluation-data ceilings in google/cellgemma-e4b". Author shown as alex00010 (the earlier prior-art file wrote alex000100 for the HF poster; the record shows alex00010, so the handle needs checking).

- Data: K562 (wrapped and unwrapped runs; CRISPRa), Tahoe, human iPSC-neuron CRISPRi, KLF1; 578 stored generations re-analysed on CPU.
- Compared: Gemma turn wrapper on/off; decoder magnitude vs list position; emitted direction vs the shipped mean_delta_global vector; split-half agreement of datasets.
- Conclusion (their words): "These are checks to run before trusting a CellGemma number, not a verdict on the model." "without it 79 of 144 runs emit a monotone gene list and none of the 117 wrapped k562 runs does". "the prior is better by 2.19 points (95 % CI 1.08 to 3.34)".
- (a): Partial, other data. Direction "mostly tracks" the shipped mean-shift vector; the model beats it only in the knockdown batch; the prior leads in compound runs. No held-out cell lines, no MIX-Seq, no nearest-seen-line copy.
- (b): Partial, different factor (prompt wrapper, not control-cell platform).
- (c): The record page shows no cross-input overlap figure for a line (the earlier note's replicate Jaccard 0.05 vs 0.34 came from the HF thread, not this page). Replicate agreement is mentioned only as affected by the wrapper.
- Verdict: **overlapping finding with different data** for (a) and (b); **different** for (c).

Overall: neither item shows (a), (b) or (c) as we measured them. Not found in either: held-out MIX-Seq lines, a drug-mean or nearest-seen-line comparison on held-out lines, a same-line Tahoe-style vs MIX-style swap scored against two truths, or cross-input top-100 overlap.

## Check 2. Truncation confound in our data

Sources: results/EXPLORATORY_heldout_mixseq/raw/cellgemma_raw_outputs.csv (328 generations) and results/EXPLORATORY_heldout_mixseq_followup/raw/cellgemma_raw_outputs.csv (328). Cap: MAX_NEW_TOKENS = 1024 (runpod/EXPLORATORY_run_input_shift_runpod.py line 50; the two heldout runner scripts import that runner's generation code). Recomputed from the raw CSVs: "cap" = new_tokens >= 1024; counts come from the frozen parse (de-duplicated). In every row, finished_eos = 0 coincides with hitting the cap, and finished_eos = 1 never coincides with it.

| Condition | n | hit cap | finished (EOS) | median parsed up / down | min up / min down | generations with <100 up / <100 down | unscorable (<20) |
|---|---|---|---|---|---|---|---|
| Run 1, trametinib, held-out lines | 186 | 100% | 0 | 237 / 244 | 46 / 7 | 1 / 6 | 2 |
| Run 1, trametinib, seen (IN_TAHOE) lines | 12 | 100% | 0 | 213 / 237 | 78 / 198 | 1 / 0 | 0 |
| Run 1, dabrafenib, held-out | 122 | 99.2% | 1 | 241 / 252 | 22 / 80 | 2 / 2 | 0 |
| Run 1, dabrafenib, seen | 8 | 100% | 0 | 236 / 228 | 217 / 201 | 0 / 0 | 0 |
| Run 2, dose 0.05 uM, held-out | 124 | 96.8% | 4 | 242 / 252 | 21 / 65 | 4 / 3 | 0 |
| Run 2, crossover, MIX-style input | 102 | 100% | 0 | 224.5 / 234.5 | 36 / 32 | 5 / 2 | 0 |
| Run 2, crossover, Tahoe-style input | 102 | 89.2% | 11 | 253 / 255 | 100 / 194 | 0 / 0 | 0 |

- Overall: 99.7% (run 1) and 95.4% (run 2) of generations hit the cap, matching our ANALYSIS files. Almost every output ends mid-list (last token is a signed gene in 99.4% / 99.7%).
- List length: the model writes about 240 up and 245 down distinct genes per generation (medians 239 / 246 in run 1), far above the 100/100 the metric uses. The 100th up and 100th down gene are reached after about 200 signed tokens, i.e. in the first ~40% of the text (median), and in all but 25 of 656 generations (the other 25 had fewer than 100 in one direction). The truncation point is therefore after the scored region for the great majority. Generations with fewer than 100 in one direction: 1.2% up / 2.4% down in run 1; in run 2 3.2% / 2.4% (0.05 uM), 4.9% / 2.0% (MIX-style), 0% (Tahoe-style).
- The 11 generations that terminated (Tahoe-style input, HCT15 and SW48 only; plus 1 dabrafenib, 4 at 0.05 uM) still gave 100+ genes each, except the dabrafenib one (22 up, 80 down) and 3 at 0.05 uM (21-80 up or 87 down).
- Repetition (share of signed tokens that were duplicates, dropped by the parse): 4.5-7.4% in run 1; 4.9% (0.05 uM), 11.0% (MIX-style), 1.6% (Tahoe-style) in run 2. This is a related degeneration signal; it is higher in the MIX-style arm.
- Difference between conditions: held-out vs seen lines cannot be compared on truncation (both 100%, and seen n = 12 and 8). Dose arms: 100% vs 96.8%. Tahoe-style vs MIX-style: 89.2% vs 100% capped (the only visible gap, driven by two lines); MIX-style also has more repetition and slightly shorter lists.

How the frozen scorer treats short lists (scripts/EXPLORATORY_heldout_mixseq_analyse.py and EXPLORATORY_heldout_followup_analyse.py, which use score_gene_lists in scripts/EXPLORATORY_input_shift_analyse.py and parse in scripts/score_cellgemma_outputs.py, SHA-checked): parse de-duplicates; a generation with fewer than 20 up or fewer than 20 down genes is unscorable and dropped (NaN, excluded from line means); otherwise the first up to 100 up and 100 down genes are scored with no padding. A list shorter than 100 is scored on the genes it has. Listed genes missing from the truth table (<50 UMI) are dropped. Only 2 of 656 generations were unscorable (both run 1 trametinib, held-out: RH30_SOFT_TISSUE with 7 down, UACC257_SKIN with 11 down). The follow-up analysis flags an arm as degraded only above 10% unscorable; none is close (0%).

Judgement: truncation as measured here is largely immaterial to (a), (b) and (c). The cap is hit by nearly everything, so it cannot differ between held-out and seen lines, and it falls after the 100/100 region used by the metric in about 96% of generations. Dropped generations are 2 of 198 in run 1 trametinib (1%) and none in run 2. Short lists affect at most about 5% of generations in any arm and are scored on fewer genes, which adds noise rather than a directional bias that I can show. Two caveats I did not test and the numbers cannot settle: (1) non-termination is a symptom of the model leaving its trained output pattern, as the cwlachap manuscript argues, so the capped, repetitive state itself could be part of the input-sensitivity effect in (b) and (c); the Tahoe-style input terminated in 11% of generations and MIX-style in 0%, with 1.6% vs 11.0% repeated tokens, so the two input arms do differ in output quality, a possible contributor to the (b) gap. (2) Whether M1 in the first 100 genes differs between terminated and capped generations was not computed (descriptive audit only; primary metric not recomputed). Observation (c) uses top-100 lists, so length truncation cannot lower overlap there beyond the few short lists.

## Could not access / not done
- cwlachap repo: no commit history in the repo, no PDF or notebook opened; first-publication date unknown beyond the draft date 2026-12-08 and the 2026-12-07 run date. Contents of subfolders (result JSONL files) not opened.
- Zenodo PDF and the alex00010/cellgemma-measured repo not opened; the Zenodo record page was read as a tool summary.
- All web content was read through a summarising fetch tool, not as raw text.
