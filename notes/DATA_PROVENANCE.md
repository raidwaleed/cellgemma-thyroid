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
