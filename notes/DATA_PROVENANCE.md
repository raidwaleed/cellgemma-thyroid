# Data provenance (2 Dec 2026, Asia/Makassar / UTC+8)

## CellGemma
Official weights: https://huggingface.co/google/cellgemma-e4b
API reports gated=false, license apache-2.0. Model card saved at notes/cellgemma/README.md.
Preprint: https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf
No weights were downloaded (shards total 15,461,140,028 bytes / 14.40 GiB).

## Official DepMap Public 26Q3 (added 2 Dec 2026, ~03:47–03:49 WITA)
Downloaded via a browser after accepting the DepMap Terms, then copied (not moved)
from /home/box/Downloads/ into data/depmap_26q3/. SHA-256 matches the Downloads originals.

  data/depmap_26q3/Model.csv
    789,805 bytes, 2,554 models (unique ModelID), 48 columns
    sha256 65eb1895800e71a963a3ab56e5d08c8d006cb0d9e7aa68f7e34a3810a2a3cbc7

  data/depmap_26q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
    394,997,160 bytes
    sha256 252d1fedc7014953b19ffe5d68151b4df973c8078b12c9e5ccd97e292548d177
    Values are log2(TPM+1) for protein-coding genes (DepMap forum, Simone, 26 Oct 2026).
    2,314 profile rows, 2,130 unique ModelIDs, 19,218 gene columns named "SYMBOL (Entrez)".
    Leading columns: unnamed row index, SequencingID, ModelConditionID, ModelID,
    IsDefaultEntryForMC, IsDefaultEntryForModel.
    Every ModelID has exactly one row with IsDefaultEntryForModel == "Yes"
    (172 models have 2–4 rows total). Default-for-model rows are always also
    default-for-condition. Processed tables use that single default row per model.

The community Model.csv used earlier (ChanghaoKan/crispr-depmap, 2,154 models) is retained
under data/depmap/ for comparison. Official 26Q3 adds 400 models and no thyroid-lineage
ModelIDs beyond the previous 26. Compared fields for those 26 thyroid lines were identical,
including KMH-2 COSMICID 2054094 and a blank COSMICID for TT.

## Older expression fallback (still kept)
Official Broad CCLE 2019 RNA-seq RSEM gene TPM
  https://data.broadinstitute.org/ccle/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz
  thyroid-column subset: data/processed/ccle2019_rsem_genes_tpm_thyroid_subset.csv
  Units: TPM, Ensembl gene_id with version. Not log2(TPM+1). Superseded for this project
  by the official 26Q3 matrix, which is the preferred baseline.

## GDSC
Primary: Cell Model Passports GDSC release 8.5 (27 Oct 2023)
  https://cmp.cog.sanger.ac.uk/download/GDSC1_fitted_dose_response_27Oct23.xlsx
  https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx
Also Sanger FTP “current_release”, which is still 8.4 (24 Jul 2022):
  https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/current_release/
Counts for the thyroid SID sets were identical in 8.4 and 8.5.

## Passports model list
https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv (13 Oct 2026).
Note: model_list_latest.csv.gz on the same host has last-modified 2021-04-27 and is stale.

## Drug-count matching rule
Use SANGER_MODEL_ID only. Stripping punctuation makes TT (thyroid, SIDM00484) collide with
T-T (esophagus, SIDM00322). Authoritative counts:
  data/processed/gdsc_drug_count_summaries_sid_only.csv
  and the official-26Q3 overlap table:
  data/processed/depmap_26q3_thyroid_gdsc_overlap.csv

## Step 2 prep additions (2 Dec 2026, Asia/Makassar)
- `data/gdsc/*27Oct23.csv` read blinded (metadata columns only) for the 13 thyroid lines; see `notes/PREREGISTRATION.md` section 0.
- PubChem PUG REST (public, no key) for SMILES; cache `data/panel/pubchem_cache.json`.
- Seen-set sources: `data/seen_sets/` (Tahoe-100M drug/sample/cell-line metadata from HF `tahoebio/Tahoe-100M`; GEO GSE92742 + GSE70138 `pert_info`; GEO GSE139944 GSM4150378 hash-table metadata).
- CellGemma helper assets: `data/cellgemma_assets/` (controls_sample.json, tahoe/l1000/sciplex/emeraldbay mean_delta_global.json + config.json, tokenizer.json) from https://huggingface.co/google/cellgemma-e4b (public, not gated). Official Space code: `notes/space_ref/` from https://huggingface.co/spaces/google/cellgemma.
- Gene sets: `data/genesets/` MSigDB 2026.1.Hs (h.all, c2.cgp) from data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/.
- Python venv `venv_prep/` (pandas, pyarrow, rdkit, tokenizers) is scratch and not part of the record.

## Step 3: GDSC 8.5 sensitivity table (2 Dec 2026, Asia/Makassar)
Measured AUC / LN_IC50 / RMSE / official Z_SCORE for the 13 thyroid lines × 158 panel drugs, assigned dataset only, matched on SANGER_MODEL_ID. See `notes/GDSC_SENSITIVITY_TABLE.md`. The preregistration file was not changed. No model-output comparison was done.
Fitted-data column definitions: https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Fitted_Data_Description.pdf (saved as `notes/GDSC_Fitted_Data_Description.pdf`) and https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/.

---

## Post-2 Dec 2026 Additions: Exploratory Human Cohorts, Reference Atlases & Upstream Licenses (Updated 5 Dec 2026, WITA)

All exploratory analyses added after Study #1 (`Studies #2–#5` and the 45-line `Tahoe-100M × GDSC2` ceiling analysis) download public datasets into `$CELLGEMMA_CACHE_DIR` (default `<repo>/.cache`, excluded from git) or query public read-only APIs. None of these raw cohorts are redistributed in git.

### Upstream Dataset & Model License Summary

| Resource | Source / Access | Version / Scope Used | Upstream License / Terms of Use |
|---|---|---|---|
| **CellGemma (`google/cellgemma-e4b`)** | Hugging Face (`google/cellgemma-e4b`, rev `6212145e0131...`) + Stage-2 decoders | `7.73B` bf16 + `tahoe/k562/norman/parse` MLPs | **Apache-2.0** (not gated) |
| **AlphaGenome 2 (`v2.1.0`) & AlphaGenome Atlas** | Google DeepMind API (`alphagenome==2.1.0`) & public Atlas tracks | Zero-shot `encode_cells`, `predict_interval`, `predict_variant`, thyroid saturation | **AlphaGenome Non-Commercial API Terms** — **`0` ML models trained on outputs**; no proprietary weights redistributed; strictly non-commercial research |
| **DepMap Public 26Q3** | Broad Institute DepMap Portal (`depmap.org/portal/data_page/`) | `Model.csv`, `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` | **CC BY 4.0** (plus DepMap Portal Terms: non-clinical research use, attribution required, respect underlying third-party rights) |
| **Broad CCLE 2019 (Legacy Fallback)** | Broad Institute (`data.broadinstitute.org/ccle/`) | `Cell_lines_annotations_20181226.txt`, `CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz` | **Legacy Broad CCLE Terms** (not explicitly marked CC BY 4.0; see Redistribution Audit below) |
| **GDSC / Cell Model Passports (Rel. 8.4 / 8.5)** | Wellcome Sanger Institute (`cancerrxgene.org`, `cellmodelpassports.sanger.ac.uk`) | Fitted dose-response `8.5`, `Cell_Lines_Details.xlsx`, compound/model tables | **Open-access academic/research portal terms** (Sanger Institute / GDSC; attribution required; check Sanger redistribution terms before public bundling) |
| **Tahoe-100M** | Hugging Face (`tahoebio/Tahoe-100M`) | `45–50` human cancer cell lines (`0.05 / 0.50 / 5.0 µM` pseudobulk DE & metadata) | **CC0 1.0** (public domain dedication; cite Zhang et al. / Tahoe Therapeutics) |
| **NCBI GEO Human Cohorts (6 Hospitals)** | `GSE193581` (Lu et al. 2023, `PMID:37053016`), `GSE148673` (Gao et al. 2021, `PMID:33462507`), `GSE33630` (Tomás/Dom et al. 2012, `PMID:22266856`), `GSE65144` (von Roemeling et al. 2015, `PMID:25675381`), `GSE76039` (Landa et al. 2016, `PMID:26878173`), `GSE250521` (Liao et al. 2025, `PMID:40157360`) | Publicly deposited de-identified single-cell RNA-seq (`91,399` cells), bulk microarrays (`n = 167`), and 10x Visium 2D spatial transcriptomics (`16` slices, `10,415` ATC spots) | **NCBI GEO Open-Access Public Data** (de-identified research deposits; cite primary publications; no redistribution of raw matrices in git) |
| **TCGA-THCA (`thca_tcga`)** | cBioPortal Firehose Legacy / GDC (`PMID:25417114`) | `n = 501` 450K methylation + mRNA + survival; `n = 516` somatic mutations | **TCGA Open-Access Tier** (NIH/NCI Genomic Data Sharing Policy; open-access processed somatic/expression/methylation data; cite TCGA Research Network) |
| **MSKCC Thyroid (`thyroid_mskcc_2016`)** | cBioPortal (`PMID:26878173`) | `n = 117` MSK-IMPACT genomic cohort (`n = 37` linked to `GSE76039`) | **cBioPortal Open-Access Public Study** (cite Landa et al., *JCI* 2016) |
| **GATCI 2024 (`thyroid_gatci_2024`)** | cBioPortal (`PMID:38412093`) | `n = 190` ATC samples (`158` unique patients; `n = 113` unique patients with GISTIC CNA) | **cBioPortal Open-Access Public Study** (harmonized multi-center meta-cohort; cite Zeng et al., *Cell Reports* 2024) |
| **PCAWG Thyroid WGS** | ICGC/TCGA PCAWG public somatic summary (`PMID:32025007`, `PMID:32025015`) | `n = 48` thyroid whole genomes (open-tier somatic non-coding/splice calls) | **ICGC/TCGA Open-Access Tier** (cite PCAWG Consortium, *Nature* 2020) |
| **Human Protein Atlas (HPA v25)** | `v25.proteinatlas.org` (`PMID:25613900`, `PMID:34321199`) | `proteinatlas.tsv.zip`, `rna_single_cell_type.tsv.zip` (`155` cell types), `normal_ihc_data.tsv.zip` | **CC BY-SA 3.0 / CC BY 4.0** (HPA v25 explicitly uses **CC BY 4.0**; requires version attribution `v25.proteinatlas.org` and primary citations) |
| **UniProtKB (Reviewed Human)** | `rest.uniprot.org` (`SL-0039` / `KW-1003` plasma membrane) | `2,770` reviewed human plasma-membrane protein entries | **CC BY 4.0** (UniProt Consortium) |
| **MSigDB `2026.1.Hs`** | Broad Institute (`gsea-msigdb.org`) | `h.all` (50 Hallmarks) & `c2.cgp` | **CC BY 4.0** (Broad Institute MSigDB; cite Liberzon et al. 2015) |
| **PubChem / Ensembl / ClinVar / ClinicalTrials.gov / DailyMed** | Public REST APIs (NIH/NLM, EBI, FDA) | SMILES, GRCh38 coordinates/dbSNP, clinical trial & FDA label metadata | **Public Domain / Open API** (US Government public domain for NIH/NLM/FDA; EMBL-EBI open data for Ensembl) |

---

### Tracked `data/` Redistribution Terms Audit (Action Required Before Making Repo Public)

While this repository remains **PRIVATE**, all tracked files under `data/` are preserved intact so Study #1 and all unit tests remain 100% reproducible. **Before ever flipping this repository to public**, review the following tracked upstream files against their redistribution terms:

1. **DepMap Public 26Q3 (`CC BY 4.0` — attribution required, check portal terms):**
   - `data/depmap_26q3/Model.csv` and `data/depmap_26q3/A549_26Q3.csv` (note: the 395 MB expression matrix `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` is already excluded from git).
   - Derived thyroid subsets under `data/processed/depmap_26q3_*`, `data/processed/cellgemma_inputs_tahoe_scale/*`, and `data/processed/cellgemma_source_26q3/*` (note: `data/processed/cellgemma_inputs_tahoe_scale/*` is read-only under Study #1's frozen protocol; retain clear Broad DepMap CC BY 4.0 attribution if published).
2. **Legacy CCLE 2019 & Community DepMap Mirror (Flagged — verify or omit before public release):**
   - `data/ccle2019/Cell_lines_annotations_20181226.txt` and `data/processed/ccle2019_*`: Broad CCLE 2019 predates DepMap's explicit CC BY 4.0 portal license; if publishing the repo publicly, replace with download instructions or verify redistribution permission.
   - `data/depmap/Model.csv` and `data/depmap/ChanghaoKan_Model.csv`: retained only for historical comparison against official 26Q3; not needed for Study #1 reproduction and can be replaced with a provenance note before a public release.
3. **Sanger GDSC & Cell Model Passports Metadata (Flagged — check Sanger redistribution terms before public release):**
   - `data/gdsc/Cell_Lines_Details.xlsx`, `data/gdsc/screened_compounds_rel_8.4.csv`, `data/gdsc/screened_compounds_rel_8.5_inchi.csv`
   - `data/passports/model_dataset_availability_20260727.csv`, `data/passports/model_list_20261013.csv`, `data/passports/model_list_latest.csv.gz`
   - Derived thyroid GDSC tables under `data/processed/gdsc85_*` (raw fitted dose-response matrices `GDSC*_fitted_dose_response_27Oct23.*` are already excluded from git).
4. **MSigDB (`CC BY 4.0`) & Tahoe/L1000/SciPlex Metadata:**
   - `data/genesets/*.gmt` (MSigDB `2026.1.Hs`, CC BY 4.0 — include Broad MSigDB attribution; `preregistered_genesets_frozen.json` is part of `FROZEN_SHA256SUMS.txt`).
   - `data/seen_sets/` (Tahoe-100M metadata is CC0 1.0; `l1000_*` and `sciplex3_*` are NCBI GEO public metadata tables).

