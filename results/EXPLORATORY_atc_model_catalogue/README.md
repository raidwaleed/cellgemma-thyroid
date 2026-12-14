# EXPLORATORY: a catalogue of anaplastic thyroid cancer (ATC) laboratory models

**Status: EXPLORATORY. AI-compiled, not reviewed by a clinician or a bench scientist. Not validated in any laboratory.**

This folder is a working list of laboratory models of anaplastic (undifferentiated)
thyroid cancer — immortalised cell lines, patient-derived xenografts (PDX), organoids,
and genetically engineered mouse models (GEMM) — with the driver genotypes each source
reports. It exists to answer one practical question for a thyroid-cancer lab: **which
common ATC driver alterations already have a model, and which do not.** The patient-side
companion to it is the gap map in `../EXPLORATORY_atc_gap_map/`.

It is a dated snapshot assembled by AI agents from public databases and the published
literature. It is a starting index, not an authority: every row should be checked against
its cited source before it is relied on, and absence from this list is not evidence that a
model does not exist.

## Two parts

**1. `cell_lines.csv` — database cell lines (77 lines, 74 donors).**
Built by a frozen script (`../../scripts/EXPLORATORY_atc_model_catalogue_build.py`) from:
- **Cellosaurus 57.0** (cell-line identity, synonyms, sex, age, parent line, same-donor
  grouping, STR identity markers, problematic/contaminated flags, MSI annotation).
- **DepMap 24Q4** `OmicsSomaticMutations` (per-line mutation calls for the 13 lines DepMap
  sequences), from which the genotype columns and the coding-mutation count are derived.

Each line has a status for 14 genotypes (`CARRIER` / `NONCARRIER` / `UNKNOWN`) and, for
each, the source of the call. **`UNKNOWN` means no call was found in these sources — it is
not wild-type.** Only 13 of the 77 lines are in DepMap with full sequencing; 22 lines have
no genotype call at all. `cell_line_summary.csv` tallies carriers per genotype.

**2. `literature_models.csv` — models read from papers (29 rows).**
Cell lines, PDX, organoids and mouse models curated by an AI agent from the primary
literature, with per-row genotypes, an evidence quote, and the DOI/PMID/PMCID. Covers
8 cell lines or series, 4 PDX, 1 organoid and a PDOX series, 8 GEMMs and 2 mouse-line sets.
`literature_search_queries.md` logs every search and its hit count.

Genotype columns here use `NOT_REPORTED` where the paper is silent (again, not wild-type).
Where only an abstract was available, the genotype is panel-level, not per-named-model;
the `access_level` column marks each row `FT` (full text) or `ABS` (abstract only).

## How the two parts were checked

- **Database part:** the genotype calls are reproduced by the frozen script from DepMap;
  re-running the script reproduces the table.
- **Literature part:** independently checked after curation. All 29 cited DOIs were resolved
  against Crossref and NCBI and confirmed to point to the stated paper; the four rows that
  the curator left with a bracketed placeholder instead of an author now carry the real
  first author (Zhang 2025, Knauf 2018, He 2022, Zhu 2026); and every evidence quote was
  confirmed to appear in the source full text or abstract. This checks that the rows report
  what their papers say — it is **not** a laboratory validation of the models.

## What the catalogue shows about model gaps

Counting authenticated ATC-histotype lines (database part) plus models from the literature:

| Driver alteration | Models with the alteration | Note |
|---|---|---|
| BRAF V600E | many (28 DepMap/Cellosaurus lines; most literature models) | well covered |
| RAS hotspot | 13 database lines + literature | covered |
| TP53 altered | 36 database lines + literature | covered (see C-9 on frequency) |
| TERT promoter | 41 database lines + literature | covered |
| PI3K pathway | 7 database lines + literature | covered |
| CDKN2A deletion | 2 STR-authenticated ATC lines (CAL-62, MB-1) + 1 unverified (CCLFTHYR0003T); THJ-29T (frameshift); 2 MD Anderson PDX | thin |
| MTAP deletion | 2 database lines (CAL-62, MB-1) | thin; rarely annotated |
| NF2 loss | 4 database lines; 1 MD Anderson PDX | thin |
| **SWI/SNF core-subunit loss** | **0 human models; mouse only** | **gap** |
| **Mismatch-repair deficiency** | **0 (on real MMR evidence)** | **gap** |

Two points matter for a lab reading this:

- **SWI/SNF is a real human-model gap.** No authenticated human ATC model carries loss of
  one of the six core SWI/SNF tumour-suppressor subunits (ARID1A, ARID1B, ARID2, SMARCA4,
  SMARCB1, PBRM1). THJ-21T carries a homozygous deletion of SMARCA2, a SWI/SNF ATPase that
  is **not** one of those six core tumour suppressors. THJ-16T carries EP300/SS18-associated
  events, also non-core. The only models with core-subunit loss are the Saqcena 2021 mouse
  GEMMs and the cell lines derived from them (Arid1a, Arid2 or Smarcb1 knockouts). So the
  specific, actionable request to labs is: an authenticated human ATC line with ARID1A,
  ARID2 or SMARCB1 loss.
- **MTAP and MMR are under-annotated, not necessarily absent.** MTAP deletion is recorded
  for only the two DepMap lines that have copy-number data; most lines are simply not tested
  for it. On genuine mismatch-repair evidence (an MMR-gene loss-of-function call, not a high
  total mutation count) no ATC line qualifies — see correction C-10 in `../../notes/CORRECTIONS.md`.

## Deliberate exclusions and limits

- **Landa 2019 data are not used.** The supplementary genotypes from that paper (which we
  hold privately, licence unstated) are excluded from this catalogue on purpose, so the whole
  folder can be shared. The three extra EIF1AX carriers found there are therefore not here.
- **Abstract-only literature rows** (`access_level = ABS`): Maniakas 2021, Vanden Borre 2014,
  Garg 2015 and several series were read from abstracts because the publisher blocked full-text
  retrieval. Their genotypes are panel-level.
- **Unreachable repositories:** CancerModels.org / PDCM Finder and the NCI PDMR were
  unreachable on the fetch date, so any ATC PDX held only there is missing.
- **Four Broad `CCLFTHYR*` lines** have no Cellosaurus accession yet; they are carried by
  their DepMap id.
- The literature search was AI-run and term-only; it is not a systematic review and will have
  missed models.

## How to update

1. Re-run `../../scripts/EXPLORATORY_atc_model_catalogue_build.py` after a new DepMap or
   Cellosaurus release to refresh the database part (edit the dated input paths at the top).
2. Add literature rows by hand to `literature_models.csv`, keeping the 25-column schema,
   one evidence quote and a resolvable DOI/PMID per row.

Sources: Cellosaurus 57.0; DepMap 24Q4; literature fetched 14 December 2026.
Nothing in this folder has been sent anywhere or made public.
