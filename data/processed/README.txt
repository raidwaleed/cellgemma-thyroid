Processed tables from step 1 (2 Dec 2026, Asia/Makassar).

AUTHORITATIVE drug-count summary:
  gdsc_drug_count_summaries_sid_only.csv
  Matched GDSC fitted dose-response rows by SANGER_MODEL_ID only.

DO NOT use gdsc_drug_count_summaries.csv for reported counts.
  That first pass also matched on a stripped name, which incorrectly
  merged esophageal line T-T (SIDM00322, COSMIC 1299064) with medullary
  thyroid line TT (SIDM00484, COSMIC 930299), because both normalize to "TT".

Other files:
  thyroid_line_identity_and_gdsc_overlap.csv
    Cross-source IDs and per-line GDSC1/GDSC2 unique-drug counts (per-line
    counts were merged on SANGER_MODEL_ID and are not affected by the T-T issue).
  depmap_model_csv_oncotree_lineage_thyroid.csv
    OncotreeLineage == Thyroid rows from the community-redistributed Model.csv.
  passports_thyroid_models_20261013.csv
    Official Cell Model Passports model list (file dated 13 Oct 2026), tissue=Thyroid.
  gdsc_cell_lines_details_thyroid.csv
    Thyroid/THCA rows from GDSC Cell_Lines_Details.xlsx (FTP current_release / 8.4).
  gdsc_per_line_drug_counts.csv
    Per SANGER_MODEL_ID counts from the first pass (includes a T-T row if present;
    prefer the per-line columns in the identity table, which are SID-merged).
  ccle2019_annotations_thyroid.csv
    Thyroid-related rows from official CCLE Cell_lines_annotations_20181226.txt.
  ccle2019_rsem_genes_tpm_thyroid_subset.csv
    Official CCLE RSEM gene TPM (29 Sep 2018 file), subset to *_THYROID columns.
    Units are TPM, not DepMap log2(TPM+1). Retained as a historical CCLE fallback;
    official 26Q3 log2(TPM+1) is now available (see below).

Official DepMap Public 26Q3 (preferred; copied 2 Dec 2026):
  ../depmap_26q3/Model.csv
  ../depmap_26q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
  depmap_26q3_model_oncotree_lineage_thyroid.csv
    26 OncotreeLineage==Thyroid models from official 26Q3 Model.csv, with expression/GDSC flags.
  depmap_26q3_thyroid_gdsc_overlap.csv
    Same 15-line SID-matched overlap as before, plus 26Q3 expression availability.
  depmap_26q3_thyroid_expression_log2tpm1.csv
    Lines x genes for the 23 thyroid-lineage models that have a default 26Q3 profile.
    Gene columns are uppercase HGNC symbols with the ' (Entrez)' suffix removed.
    Values remain log2(TPM+1). Left-side metadata: ModelID, CellLineName, SangerModelID,
    SequencingID, ModelConditionID. Default row chosen by IsDefaultEntryForModel == Yes
    (exactly one such row per ModelID in the 26Q3 file).
  depmap_26q3_thyroid_expression_profile_manifest.csv
  cellgemma_source_26q3/<ModelID>_<CellLineName>_source.txt
    One file per thyroid-lineage model with a default profile (23 files). Ranked top 1,000
    genes with log2(TPM+1) > 0; see file headers for preprocessing caveats.
    Overlap lines K5 (ACH-002148) and KMH-2 (ACH-002397) have no 26Q3 expression.
