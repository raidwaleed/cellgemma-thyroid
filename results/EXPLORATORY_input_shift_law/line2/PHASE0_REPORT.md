# Phase 0 report: second cell line for the input-shift law (EXPLORATORY, $0)

Date: 2026-12-07. No GPU, no paid API, no keys, nothing published, nothing committed by this work.

## 1. Headline findings

1. **Line chosen: HT-29** (Tahoe name "HT-29", Cellosaurus CVCL_0320, DepMap ACH-000552; colorectal; in the repo's
   DepMap 26Q3 Model.csv as "HT-29", lineage Bowel). It has all 24 panel drugs at 5 uM in the DE index (smallest treated
   n = 309, Dinaciclib), 3,703 usable DMSO control cells on plate12, and is a DepMap line. Minimum treated cells over the 24 drugs for the named candidates: HT-29 309, MIA PaCa-2 246, SW480 229, HS-578T 117,
   COLO 205 21 (too few for some drugs). HT-29 has the highest minimum and is the best-known DepMap line; this is a judgement call, not a test result.
2. **The shipped A549 "control cells" are not single cells.** Each of the 100 is the **sum of raw UMI counts of a pool of about
   20 real A549 DMSO_TF cells** (88 of 94 recovered pools have exactly 20 members, 5 have 21, 1 has 23), rescaled to 1,543 and log1p'd.
   The study's "single-cell" arm (T and M) is therefore a **20-cell micro-pseudobulk**, not single-cell input. It must be described that way.
3. Recipe validated: **94 of 100 shipped profiles reproduced exactly** (max abs error 1.1e-6 = the 6-decimal rounding in the file) from
   raw Tahoe-100M counts. See section 3.
4. HT-29 controls built (100 pseudo-cells, gate of >=50 passed) with an **approximate pooling rule** (the shipped file's rule for choosing pool
   members could not be recovered), validated at the distribution level only.
5. Measured truth fetched: 24 drugs x 19,720 genes, all complete.
6. DepMap bulk row for HT-29: **not obtained** (section 6).

## 2. Sources

- Tahoe-100M, HF dataset tahoebio/Tahoe-100M, public, read with HTTPS range reads only:
  - metadata/obs_metadata.parquet (2.29 GB; 96 row groups; read columns plate, BARCODE_SUB_LIB_ID, sample, gene_count, tscp_count, drug,
    cell_name, pass_filter, sublibrary for every row group, kept the 2,330,156 DMSO_TF rows of 100,648,790; about 0.7 GB transferred).
  - metadata/gene_metadata.parquet (1.3 MB; token_id -> gene_symbol), cell_line_metadata.parquet, sample_metadata.parquet, README.md.
  - data/train-NNNNN-of-03388.parquet expression shards. Rows are sorted by sublibrary (lib_xxxx) then barcode, so a cell is located by
    reading only the BARCODE_SUB_LIB_ID column of the 1-3 shards that hold its sublibrary, then reading only the row groups (1,000 rows)
    that contain target cells (columns genes, expressions, BARCODE_SUB_LIB_ID, drug, cell_line_id, plate, sample).
    Shards touched: 1912-2273 (plate12 sublibraries, probed range 1900-2299); 327 row groups for A549, 330 for HT-29.
    Expression shards have 28,225 rows / 29 row groups each; the dataset on HF has 3,388 shards (not 1,026; 1,026 is the DE parquet shard count).
  - metadata/pseudobulk_differential_expression/<shard> byte ranges for truth, as in the existing A549 fetch (row groups listed in
    truth_manifest_HT29.json per drug).
- Repo inputs (read only): data/cellgemma_assets/controls_sample.json (sha256 3b8508d7...d935 verified), results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz,
  results/EXPLORATORY_input_shift/inputs/drugs_24.csv.
- Download scratch (not in repo): /tmp/claude-0/-home-user-cellgemma-thyroid/672319c5-e549-5dfe-8e81-4e3ca781da4f/scratchpad/line2/ (obs_dmso.parquet sha256 187542fd...dbe, probe2.csv sha256 3d520b77...56).

## 3. Recipe and A549 validation (step 2)

Recipe recovered from the shipped file (token = integer gene id in the expression table):

1. take N raw DMSO_TF cells of one cell line and one plate (all A549 shipped cells: plate12, samples smp_2645 and smp_2646, pass_filter "full";
   shipped cell_id = BARCODE_SUB_LIB_ID of a seed cell, found in obs_metadata for 100/100);
2. map token_id -> gene_symbol with gene_metadata.parquet, UPPER-CASE it (this matters: 53 genes such as C3orf18 only match after upper-casing);
   drop the first list entry (CLS marker, value -2); keep genes in the 19,720-symbol universe. 15.9% of raw A549 counts (17.8% for HT-29) fall outside
   the universe and are dropped before normalisation;
3. sum the raw integer counts over the pool, divide by the pooled in-universe total, multiply by 1,543, log1p, round to 6 decimals.

Evidence it is a pool and not a smoothed cell:
- Shipped nonzero expm1 values are exact integer multiples of 1,543/T (T = pooled in-universe UMI total, 10,775 to 78,790; mean about 37,000), e.g. cell 0 has T = 40,731
  and 7,723 nonzero genes. A single Tahoe cell has about 1,300 genes / about 2,000 UMI (the seed cells' own tscp_count mean 1,999, gene_count mean 1,310).
- The seed's own raw counts are contained in its shipped profile (count <= pooled count for every gene, 100% of support).
- Solving shipped_counts = sum of cells (non-negative least squares over the 4,023 A549 plate12 DMSO cells with all counts <= shipped) returns a pool of
  weight-1 cells; no other cell qualifies. Reconstructed log1p vectors equal the shipped ones to 1.1e-6 in **94/100** cells.
- 5 shipped cells give a pool with 16-19 recovered members and error 0.17-0.40: their pools contain cells that are in obs_metadata but absent from the
  expression table (33 A549 plate12 DMSO cells have pass_filter "minimal", not in the expression data); 1 shipped seed (95_004_127-lib_1885) is itself one of them.
  So the shipped file was built from a larger cell set than the public expression table.
- The 99 recovered pools are **pairwise disjoint** (1,980 unique cells in 1,980 slots).
- Pools are expression-similar, not random: median cosine rank of pool members among 4,022 cells is about 208 in a 10-PC unscaled PCA vs about 2,011 random;
  within-pool variance of log tscp_count is 30% of total. Mixed across samples (52% same sample as seed, chance level) and across about 19 sublibraries.
  The exact neighbour rule (likely kNN in some embedding, k about 20, with unusual pool sizes 20/21/23) is NOT recovered.

Distribution-level validation of the approximate rule (seed + 19 nearest unused cells by Euclid in 10 unscaled PCs of log1p(CP10k) over universe genes; random seed order;
disjoint pools), A549 plate12, 100 pools (script mode validate; results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.json):

| set | mean nonzero genes | pairwise top-1000 Jaccard | cross Jaccard vs shipped |
|---|---|---|---|
| shipped 100 | 7,393 | **0.4496** (task text said about 0.47; same code, topk from build_inputs, gives 0.4496) | - |
| approximate kNN-20 recipe, seed 0 | 7,307 | 0.4510 | 0.4493 |
| approximate kNN-20 recipe, seed 1 | 7,233 | 0.4461 | 0.4492 |
| random pools of 20 | 7,732 | 0.5413 (too homogeneous) | 0.4881 |
| single raw cells | 1,403 | 0.1488 | 0.2220 |

Verdict: recipe **validated exactly** for the transformation (94/100 byte-level reconstructions); **validated statistically but not exactly** for pool selection.

## 4. HT-29 controls (step 3)

- File: data/cellgemma_assets/controls_HT-29.json (git-ignored directory, same as controls_sample.json). Same structure: {"tahoe": {cell_line "HT-29", cell_line_id "CVCL_0320",
  genes (identical 19,720 list and order), cells [100 x {cell_id, prompt_sentence, expression}]}}; no "k562" key. cell_id = seed barcode; prompt_sentence = top-1000 by the
  frozen repo topk rule (the shipped file's own sentences break value ties in an unknown order, so sentences differ from topk() at tied boundaries; the study builds prompts
  from "expression", not from prompt_sentence).
- Source cells: 3,703 HT-29 DMSO_TF cells, plate12, pass_filter "full", samples smp_2645 (1,706 in obs) and smp_2646 (2,048). All 100 pools from one plate and the same two DMSO
  wells as the A549 controls. 100 pools x 20 = 2,000 distinct cells, disjoint. Seed: numpy default_rng(20261207) permutation; rebuild reproduces the same sha256.
- Checks: expm1 sums 1,542.998-1,543.002; all finite; nonzero genes mean 7,289 (min 5,231, max 10,164; A549 7,393); pairwise top-1000 Jaccard 0.4496 (A549 0.4496); HT-29 vs A549 cross 0.304.
  Lineage sanity (mean expm1): KRT20 1.21 vs 0.00, EPCAM 0.65 vs 0.01, VIM 0.11 vs 2.00, SERPINE1 0.06 vs 2.31 (HT-29 vs A549).
- Gate 0 (>=50 clean cells): passed, 100/100.
- Provenance (pool members, UMI totals per pool): data/cellgemma_assets/controls_HT-29.provenance.json.

## 5. Measured truth (step 4)

results/EXPLORATORY_input_shift_law/line2/truth/EXPLORATORY_tahoe_HT29_5uM_24drugs.parquet, same 9 columns and dtypes as the A549 file, 473,280 rows (24 x 19,720),
264,933 finite padj in total. Plate rule as for A549 (most treated cells, ties lowest plate). Where the index lists a result in more than one chunk (shard boundary) all chunks are read
and de-duplicated (first version of the file, before this fix, had 18,163 genes for Paclitaxel and 19,648 for Ribociclib; superseded).

| drug | plate | n_cells_trt | n_cells_ctrl | genes in universe | finite padj | index chunks |
|---|---|---|---|---|---|---|
| 5-Fluorouracil | 12 | 2267 | 3703 | 19720 | 11702 | 1 |
| AZD-8055 | 3 | 1516 | 1926 | 19720 | 11103 | 1 |
| Alpelisib | 3 | 760 | 1926 | 19720 | 10214 | 1 |
| Bortezomib | 3 | 476 | 1926 | 19720 | 11785 | 1 |
| Capivasertib | 3 | 767 | 1926 | 19720 | 8591 | 1 |
| Dabrafenib | 3 | 2882 | 1926 | 19720 | 12814 | 1 |
| Dinaciclib | 9 | 309 | 2530 | 19720 | 11990 | 1 |
| Docetaxel | 14 | 2152 | 2387 | 19720 | 11621 | 1 |
| Erlotinib | 9 | 1141 | 2530 | 19720 | 7993 | 1 |
| Fulvestrant | 12 | 3702 | 3703 | 19720 | 11086 | 1 |
| Gemcitabine | 3 | 1978 | 1926 | 19720 | 11347 | 1 |
| Ipatasertib | 3 | 2402 | 1926 | 19720 | 12051 | 1 |
| Irinotecan | 3 | 2003 | 1926 | 19720 | 11232 | 1 |
| LJI308 | 3 | 848 | 1926 | 19720 | 10565 | 1 |
| Methotrexate | 12 | 2662 | 3703 | 19720 | 11994 | 1 |
| Paclitaxel | 3 | 2838 | 1926 | 19720 | 13178 | 2 |
| Ribociclib | 13 | 1733 | 2578 | 19720 | 11606 | 2 |
| Rucaparib (phosphate) | 9 | 2686 | 2530 | 19720 | 10190 | 1 |
| Trametinib (DMSO_TF solvate) | 9 | 1112 | 2530 | 19720 | 10740 | 1 |
| Vismodegib | 12 | 1695 | 3703 | 19720 | 10411 | 1 |
| crizotinib | 9 | 1289 | 2530 | 19720 | 10576 | 1 |
| olaparib | 3 | 738 | 1926 | 19720 | 10343 | 1 |
| palbociclib | 3 | 942 | 1926 | 19720 | 10948 | 1 |
| venetoclax | 3 | 780 | 1926 | 19720 | 10853 | 1 |

HT-29 truth comes from **five different plates** (3, 9, 12, 13, 14), each against its own plate-matched DMSO. The controls are plate12 only (as for A549, whose truth plates differ too).

## 6. DepMap bulk (step 5): not obtained

data/depmap_26q3 holds only A549_26Q3.csv (header + ACH-000681 rows) and Model.csv; the full OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv was downloaded by hand in a browser
after accepting the DepMap terms (notes/DATA_PROVENANCE.md) and is not in this container. depmap.org/portal/api/download/files returns a Cloudflare Turnstile verification page (not scriptable, and
not circumvented). The figshare search found only "Chronos parameters (Public 26Q3)" (no expression matrix). A bulk anchor needs the user to run, in a browser, the same download and extract
row ACH-000552 (IsDefaultEntryForModel == Yes) as for A549. Bulk anchor is optional and was skipped.

## 7. Caveats

- "Single-cell" controls are 20-cell pools in both lines. All claims about single-cell vs bulk input must say micro-pseudobulk.
- HT-29 pools use an approximate selection rule; exact A549 pool membership is not reproduced for new cells. Statistical match is good (nonzero genes, Jaccard) but not proven equivalent.
- A549 reconstruction used only expression-table cells; 33 "minimal" cells and thus 5 shipped pools (and 1 seed) cannot be reproduced exactly.
- Controls are from one plate (plate12, two wells); truth for HT-29 spans 5 plates; batch/plate effects between control and truth are not corrected.
- Selection of HT-29 over the other candidates was by minimum treated-cell count and DepMap/recognisability, not tested otherwise.
- obs_metadata and expression tables disagree on cell count (100.65M vs 95.62M rows); the difference is the pass_filter == "minimal" cells.
- Tie-breaking and 6-dp rounding follow the shipped file; prompt_sentence tie order differs.
- Shard probe range (1900-2299) was chosen after sampling every 25th shard; it is valid for plate12 sublibraries only. Other plates need a different --shard-lo/--shard-hi.

## 8. Files produced and sha256

| file | sha256 |
|---|---|
| data/cellgemma_assets/controls_HT-29.json | ef0207da90627341bd5f244dd33177bed26f70376f124faadd05c911cda4f830 |
| data/cellgemma_assets/controls_HT-29.provenance.json | 9977e21750cff23d178bfc32ee8f397ecd1b3d4467f2af6ba5d7a0313e29432a |
| results/EXPLORATORY_input_shift_law/line2/truth/EXPLORATORY_tahoe_HT29_5uM_24drugs.parquet | 52ec624cb935e911e84d1b10e39b905496c1a3881fdb6d7990f7f286567d97f8 |
| results/EXPLORATORY_input_shift_law/line2/truth/truth_manifest_HT29.json | 787e089f4ac88642d0ea201c02b6a0230768ff45a22ad80ba225c112485a2bae |
| results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.json | c051685c70b60defdc2fe42235716b956c57e163d5bbc68eb7a2873fd4aefe2a |
| results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.per_cell.csv | 10cf808efbb20d14946d212ee6d9320a565c38b6626826e48a42daa60800fadf |
| scripts/EXPLORATORY_line2_fetch.py | 31d5e370fcdfacd4183b4117fafec9549336c2bb1e3e2529aafb7fb72c5be71a |
| scripts/EXPLORATORY_line2_controls.py | 3ada6d560854296e3665251c3ce38f58a291190cc32a760d173049ce29281a36 |

(Hashes of this report itself are not listed; it is edited after hashing.)
