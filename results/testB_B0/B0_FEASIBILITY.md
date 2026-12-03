# Test B, step B0: feasibility gate (notes/PREREG_FOLLOWUP.md §3.1)
Run 3 Dec 2026 (WITA, UTC+8). **Data availability only. No predicted-versus-measured number was computed**, no model
was run, nothing was spent. Downloads were metadata and small asset files only, kept outside the repo in a scratch folder.

## Verdict
| Part | Gate | Why |
|---|---|---|
| **B1** ceiling check (Tahoe) | **PASS** on data | Measured pseudobulk DE exists for the drugs we need at 5 µM and can be fetched selectively (below). |
| **B2** held-out check | **FAIL as written** | No measured data exists that is verifiably held out from CellGemma's training (below). Per §3.1(3) this is reported as "not done", not worked around. |

## B1 — Tahoe-100M (`tahoebio/Tahoe-100M` on Hugging Face)
- Reachable from this session. Holds `metadata/pseudobulk_differential_expression/`: 1,026 Parquet shards, ≈ 91 GB total,
  DESeq2-style columns (`gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj`) per drug × line × dose,
  with treated and control cell counts.
- **Selective fetch works.** Inspected via HTTP range reads only: every row group belongs to a single
  (drug, line, concentration) and carries min/max statistics, so the rows we need can be located from the footers
  (≈ 5.75 MB per shard, ≈ 1.3 s each, so ≈ 6 GB and ~20 min to index all shards) and fetched alone. One shard held
  67 such results at ≈ 59,500 rows each, i.e. ≈ 1.4 MB per result.
- **Overlap with our panel:** 24 GDSC2 panel drugs match a Tahoe drug by exact PubChem CID (29 by InChIKey connectivity
  block, the looser rule the panel used); **all 24 have a 5 µM condition.** List: `tahoe_matched_gdsc2_panel_drugs.csv`.
- Cell lines: `cell_line_metadata.parquet` lists 102 distinct names (99 DepMap IDs) across 15 organs, **none thyroid**.
  How many of these carry a 5 µM result for each of the 24 drugs is fixed only by the footer index, not yet built.
- **These are CellGemma training data.** B1 is a ceiling check on our pipeline, as §3.2 already says, not evidence of
  generalisation.

## B2 — why it fails
1. **Both measured sources are CellGemma training sources.** Tahoe and L1000 are both in its training mixture (model
   card; preprint M.2.3).
2. **The held-out lists are not public in the material we have.** The preprint (M.2.3) describes held-out compounds and
   cell lines synchronised across screens, but neither the model card nor our copy of the technical report lists which
   ones. So no Tahoe or L1000 drug × line pair can be *verified* as unseen by the released checkpoint.
3. **Our panel's "unseen" drugs have no measured profile by construction.** `seen_tier = unseen_in_checked_sources`
   means absent from Tahoe, L1000 and sci-Plex 3, which are exactly the candidate measured sources.
4. **No thyroid line in either source.** Tahoe: none (above). L1000: no thyroid-like line ID among all signature cell IDs.

For the record, L1000 is otherwise usable: 72 GDSC2 panel drugs match an L1000 `trt_cp` compound by InChIKey block;
2,746 signatures at 4–11 µM and 24 h across 41 lines (most in MCF7, PC3, A549, VCAP, A375). The uncompressed LINCS2020
level-5 matrix on public S3 is 35.5 GB and accepts byte-range requests, so a subset read is plausible (not tested).
GEO's copies are gzipped (20 GB + 5 GB) and cannot be range-read.

## Assets
`data/cellgemma_assets/` re-fetched from the pinned model revision `6212145e…`; both frozen hashes verify:
`decoders/tahoe/mean_delta_global.json` → `a1aede84…8407` ✓, `controls_sample.json` → `3b8508d7…d935` ✓. (A first fetch
of the mean-delta file used the wrong path and got a 15-byte "Entry not found"; the correct path matches.)

## What the authors have already measured (quoted, not our result)
The model card reports gene-level accuracy (Pearson Δ, CellGemma vs mean-shift baseline) on its own held-out splits,
e.g. Tahoe unseen perturbation 0.56 vs 0.26; Tahoe unseen cell line 0.73 vs 0.59; L1000 unseen perturbation 0.34 vs
0.18; **L1000 unseen cell line 0.15 vs 0.13**. So "is CellGemma right about genes at all, on held-out data" is
partly answered by the authors already: yes in-distribution, with the smallest margin over baseline in the setting
nearest ours (an unseen cell line). We cannot check those numbers independently because the splits are not published.

## Consequence for Test B
- B2 as pre-registered cannot run. The question it was meant to answer is, in part, already reported by the authors.
- B1 can run, but it only checks our pipeline on training data. Cost: ≈ $0.0035 per condition at R = 3 (measured),
  24 drugs × (number of Tahoe lines with a 5 µM result) conditions; the upper bound at all 102 listed names is
  2,448 conditions ≈ $8.6, before the index fixes the real count. **Not approved; nothing will be rented.**
- A different question is possible with this same data and is closer to our actual failure: run the same Tahoe
  drug × line pairs twice, once with Tahoe's own control profile and once with that line's **DepMap bulk** profile
  rescaled exactly as for the thyroid lines, and see whether the bulk input degrades gene accuracy. That would test
  declared threat 1 (input distribution shift) directly. It is **a new design**: it needs its own written
  pre-registration and Raidh's approval before anything is computed, and is not started.
