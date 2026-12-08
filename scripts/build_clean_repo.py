#!/usr/bin/env python3
"""Assemble a CLEAN export of the pre-registered work (EXPLORATORY project, public data only).

Usage:  python3 scripts/build_clean_repo.py --out /path/outside/the/repo [--drop-balance-prereg] [--report-only-screens]

  --drop-balance-prereg   owner option (b): leave out the two hash-pinned pre-registration files that show a prepaid balance
                          (notes/PREREG_INPUT_SHIFT_LAW.md, notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md) and their .sha256.txt
                          companions. Default is option (a): keep all four verbatim, balance figure visible, hashes verify.
  --report-only-screens   print every hit of the path/identifier screen, the balance screen and the novelty screen with
                          file:line and type, and do not fail on them (diagnostic; other screens still fail as usual).

* Copies ONLY the files in ALLOWLIST (explicit paths, no globs) from the repo that holds this script.
* Third-party tables and row-level extracts of third-party data are NOT copied (owner decision, 2026-12-08). Instead the
  output gets THIRD_PARTY_DATA.md and third_party_data.sha256 (path, sha256, size, source dataset, regeneration command
  per removed file), computed from the source files; DATA_PROVENANCE.md is generated from the same table.
* Applies the explicit REDACTIONS (exact-match, per file, never to hash-pinned files): compute-account balances and one local
  scratch path. Never copies __pycache__ directories or *.pyc files (skipped if present in the sources, purged from the output).
* Writes README.md (the drafted text) and MANIFEST.sha256 (sha256 of every file in the output).
* Re-screens the OUTPUT and exits non-zero on: any email-like string, secret-like pattern, labelled phone number,
  PDF file, any path named in the corrections register, any file over 20 MB, any listed third-party file present,
  any file under data/ other than the frozen gene-set JSON, any "/tmp/claude" string, "/home/<user>/" or "/Users/<user>/"
  absolute path or UUID-shaped identifier in a text file (exemptions: PATHID_EXEMPT, exact file:line:type only), any money amount
  within 2 lines of "balance", "credit" or "spend" (exemptions: BALANCE_EXEMPT, exact file:line only), and any NEW
  (unreviewed) novelty-wording hit in Markdown/text files (reviewed hits: NOVELTY_REVIEWED; the screen reports counts).
* Warns (does not fail) on: AI-assistant names in prose, overstatement words, dangling relative references,
  hash companions that cannot be verified.
* Never runs git, never touches the network, never modifies the source repo.
"""
import argparse, gzip, hashlib, os, re, shutil, sys, zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# ---------------------------------------------------------------------------------------------
# Explicit allowlist (generated from notes/CLEAN_REPO_MANIFEST.md). Add a file here on purpose or not at all.
# ---------------------------------------------------------------------------------------------
ALLOWLIST = (
    '.gitignore',
    'FROZEN_SHA256SUMS.txt',
    'LICENSE',
    'LICENSE-CC-BY-4.0.txt',
    'LICENSING.md',
    'SUMMARY.md',
    'data/genesets/preregistered_genesets_frozen.json',
    'drug_panel.csv',
    'modal/cellgemma_core.py',
    'notebooks/cellgemma_kaggle_bf16.ipynb',
    'notebooks/cellgemma_kaggle_main_tierA.ipynb',
    'notebooks/run_cellgemma.py',
    'notes/CORRECTIONS.md',
    'notes/EXPLORATORY_CITATION_CHECK.md',
    'notes/EXPLORATORY_NOTE_aggregation_invariance.md',
    'notes/EXPLORATORY_PRIOR_ART_CELLGEMMA.md',
    'notes/EXPLORATORY_PRIOR_ART_CELLGEMMA_FOLLOWUP.md',
    'notes/PREREGISTRATION.md',
    'notes/PREREG_ATC_ADHESION_REPLICATION.md',
    'notes/PREREG_ATC_ADHESION_REPLICATION.sha256.txt',
    'notes/PREREG_ATC_BRAFI_RESISTANCE.md',
    'notes/PREREG_ATC_BRAFI_RESISTANCE.sha256.txt',
    'notes/PREREG_ATC_DEPENDENCIES.md',
    'notes/PREREG_ATC_DEPENDENCIES.sha256.txt',
    'notes/PREREG_ATC_DRUG_SENSITIVITY.md',
    'notes/PREREG_ATC_DRUG_SENSITIVITY.sha256.txt',
    'notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md',
    'notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.sha256.txt',
    'notes/PREREG_ATC_PATIENT_EXPRESSION.md',
    'notes/PREREG_ATC_PATIENT_EXPRESSION.sha256.txt',
    'notes/PREREG_FOLLOWUP.md',
    'notes/PREREG_HELDOUT_MIXSEQ.md',
    'notes/PREREG_HELDOUT_MIXSEQ.sha256.txt',
    'notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md',
    'notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.sha256.txt',
    'notes/PREREG_INPUT_SHIFT.md',
    'notes/PREREG_INPUT_SHIFT_LAW.md',
    'notes/PREREG_INPUT_SHIFT_LAW.sha256.txt',
    'notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md',
    'notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.sha256.txt',
    'notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_B.md',
    'notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_B.sha256.txt',
    'notes/PREREG_SELF_HASH.sha256',
    'notes/STEP4_DEVIATIONS.md',
    'notes/cellgemma_kaggle_main_tierA.sha256',
    'requirements.txt',
    'results/EXPLORATORY_atc_adhesion_replication/gates.csv',
    'results/EXPLORATORY_atc_adhesion_replication/summary.json',
    'results/EXPLORATORY_atc_adhesion_replication_posthoc/gates.csv',
    'results/EXPLORATORY_atc_adhesion_replication_posthoc/primary_per_gene.csv',
    'results/EXPLORATORY_atc_adhesion_replication_posthoc/summary.json',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C1_res_vs_par_untreated_8505C.csv.gz',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C1_res_vs_par_untreated_WRO.csv.gz',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C2_res_vs_par_vemurafenib_8505C.csv.gz',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C2_res_vs_par_vemurafenib_WRO.csv.gz',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_candidates_down_shared_descriptive.csv',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_candidates_up_8505C_annotated.csv',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_candidates_up_WRO.csv',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_candidates_up_shared_annotated.csv',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_input_sha256.txt',
    'results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_summary.json',
    'results/EXPLORATORY_atc_dependencies/design_inputs/check_info.json',
    'results/EXPLORATORY_atc_dependencies/design_inputs/data_manifest.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_BRAF_thyroid_all_genes.csv.gz',
    'results/EXPLORATORY_atc_dependencies/exploratory_BRAF_thyroid_all_passing.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_BRAF_thyroid_top50_by_delta_no_filter.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_BRAF_thyroid_top50_passing.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_BRAF_thyroid_watchlist.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_RAS_thyroid_all_genes.csv.gz',
    'results/EXPLORATORY_atc_dependencies/exploratory_RAS_thyroid_all_passing.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_RAS_thyroid_top50_by_delta_no_filter.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_RAS_thyroid_top50_passing.csv',
    'results/EXPLORATORY_atc_dependencies/exploratory_RAS_thyroid_watchlist.csv',
    'results/EXPLORATORY_atc_dependencies/positive_controls.csv',
    'results/EXPLORATORY_atc_dependencies/primary_ATC_all_genes.csv.gz',
    'results/EXPLORATORY_atc_dependencies/primary_ATC_all_passing.csv',
    'results/EXPLORATORY_atc_dependencies/primary_ATC_top50_by_delta_no_filter.csv',
    'results/EXPLORATORY_atc_dependencies/primary_ATC_top50_passing.csv',
    'results/EXPLORATORY_atc_dependencies/primary_ATC_watchlist.csv',
    'results/EXPLORATORY_atc_dependencies/secondary_all_thyroid_all_genes.csv.gz',
    'results/EXPLORATORY_atc_dependencies/secondary_all_thyroid_all_passing.csv',
    'results/EXPLORATORY_atc_dependencies/secondary_all_thyroid_top50_by_delta_no_filter.csv',
    'results/EXPLORATORY_atc_dependencies/secondary_all_thyroid_top50_passing.csv',
    'results/EXPLORATORY_atc_dependencies/secondary_all_thyroid_watchlist.csv',
    'results/EXPLORATORY_atc_dependencies/summary.json',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_calibration_random_sets.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_class_enrichment_ATC.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_class_enrichment_THY.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_family_calls_ATC.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_family_calls_THY.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_ATC_D1.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_ATC_D1_dependency_first.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_ATC_D2.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_ATC_D2_dependency_first.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_THY_D1.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_THY_D1_dependency_first.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_THY_D2.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_join_THY_D2_dependency_first.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_leads_ATC.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_leads_THY.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_CTRPv2.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_GDSC1.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_GDSC2.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_PRISM_primary.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_PRISM_secondary.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_CTRPv2.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_GDSC1.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_GDSC2.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_PRISM_primary.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_PRISM_secondary.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_positive_controls_pancancer.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_positive_controls_thyroid_descriptive.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_strata_braf_vs_ras_within_thyroid_descriptive.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_strata_vs_nonthyroid_descriptive.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_summary.json',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_watchlist_drugs_ATC.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_watchlist_drugs_THY.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_coverage_extra.json',
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_positive_control_group_sizes.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_screen_coverage_summary.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_lines_by_screen_n_entries.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_lines_long.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/power/EXPLORATORY_power_simulation_synthetic.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C2_RAS_hotspot_and_TP53mut_all_genes.csv.gz',
    'results/EXPLORATORY_atc_genotype_dependencies/C2_RAS_hotspot_and_TP53mut_hits.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C2_RAS_hotspot_and_TP53mut_top50_by_adj_delta_no_filter.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C3_CDKN2A_MTAP_codeleted_all_genes.csv.gz',
    'results/EXPLORATORY_atc_genotype_dependencies/C3_CDKN2A_MTAP_codeleted_hits.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C3_CDKN2A_MTAP_codeleted_top50_by_adj_delta_no_filter.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C5_PI3K_axis_loss_or_activation_all_genes.csv.gz',
    'results/EXPLORATORY_atc_genotype_dependencies/C5_PI3K_axis_loss_or_activation_hits.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C5_PI3K_axis_loss_or_activation_top50_by_adj_delta_no_filter.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C6_SWI_SNF_loss_all_genes.csv.gz',
    'results/EXPLORATORY_atc_genotype_dependencies/C6_SWI_SNF_loss_hits.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C6_SWI_SNF_loss_top50_by_adj_delta_no_filter.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C7_NF2_loss_all_genes.csv.gz',
    'results/EXPLORATORY_atc_genotype_dependencies/C7_NF2_loss_hits.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/C7_NF2_loss_top50_by_adj_delta_no_filter.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/EXPLORATORY_candidates_batch2_genotype_track.tsv',
    'results/EXPLORATORY_atc_genotype_dependencies/class_admission.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/check_info.json',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/class_admission.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/class_lineage_composition.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/class_overlap_nonthyroid.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/cohort_input_sha256.json',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/component_sizes_nonthyroid.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/control_and_prior_art_gene_availability.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/data_manifest.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/patient_frequencies.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/synlethdb_partner_counts.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/thyroid_lines_class_membership.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/join_nominees_to_drug_targets.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/positive_controls_G1.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/power/power_synthetic.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/summary.json',
    'results/EXPLORATORY_atc_genotype_dependencies/thyroid_heldout_consistency.csv',
    'results/EXPLORATORY_atc_patient_expression/EXPLORATORY_candidate_scores.tsv',
    'results/EXPLORATORY_atc_patient_expression/EXPLORATORY_candidates_batch1_dependency_track.tsv',
    'results/EXPLORATORY_atc_patient_expression/EXPLORATORY_control_genes.tsv',
    'results/EXPLORATORY_atc_patient_expression/EXPLORATORY_input_sha256.txt',
    'results/EXPLORATORY_atc_patient_expression/EXPLORATORY_summary.json',
    'results/EXPLORATORY_atc_patient_expression_batch2/EXPLORATORY_candidate_scores.tsv',
    'results/EXPLORATORY_atc_patient_expression_batch2/EXPLORATORY_control_genes.tsv',
    'results/EXPLORATORY_atc_patient_expression_batch2/EXPLORATORY_summary.json',
    'results/EXPLORATORY_atc_public_data/ANALYSIS.md',
    'results/EXPLORATORY_atc_public_data/ANALYSIS_FOLLOWUP.md',
    'results/EXPLORATORY_component_test/ANALYSIS.md',
    'results/EXPLORATORY_component_test/EXPLORATORY_component_per_line.csv',
    'results/EXPLORATORY_component_test/EXPLORATORY_component_summary.json',
    'results/EXPLORATORY_heldout_mixseq/ANALYSIS.md',
    'results/EXPLORATORY_heldout_mixseq/PREP_REPORT.md',
    'results/EXPLORATORY_heldout_mixseq/analysis/EXPLORATORY_heldout_H3_matrix_output_line_by_truth_line.csv',
    'results/EXPLORATORY_heldout_mixseq/analysis/EXPLORATORY_heldout_per_generation.csv',
    'results/EXPLORATORY_heldout_mixseq/analysis/EXPLORATORY_heldout_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq/analysis/EXPLORATORY_heldout_summary.json',
    'results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baseline_gene_lists.json',
    'results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baselines_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baselines_summary.json',
    'results/EXPLORATORY_heldout_mixseq/cross_assay_mixseq_vs_tahoe_all_plates.csv',
    'results/EXPLORATORY_heldout_mixseq/cross_assay_mixseq_vs_tahoe_headline.csv',
    'results/EXPLORATORY_heldout_mixseq/cross_assay_summary_lines_ge40.csv',
    'results/EXPLORATORY_heldout_mixseq/download_manifest.csv',
    'results/EXPLORATORY_heldout_mixseq/line_labels_cell_counts_and_mutation_flags.csv',
    'results/EXPLORATORY_heldout_mixseq/model_inputs_profile_table.csv',
    'results/EXPLORATORY_heldout_mixseq/model_inputs_summary.json',
    'results/EXPLORATORY_heldout_mixseq/model_inputs_within_line_jaccard.csv',
    'results/EXPLORATORY_heldout_mixseq/qc_cell_quality_composition.csv',
    'results/EXPLORATORY_heldout_mixseq/qc_cells_per_line_condition.csv',
    'results/EXPLORATORY_heldout_mixseq/qc_gene_universe_coverage.csv',
    'results/EXPLORATORY_heldout_mixseq/raw/cellgemma_raw_outputs.csv',
    'results/EXPLORATORY_heldout_mixseq/raw/runner.log',
    'results/EXPLORATORY_heldout_mixseq/raw/runner_state.json',
    'results/EXPLORATORY_heldout_mixseq/reliability_pseudocount_sensitivity_F50.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_split_half_dabrafenib_by_BRAF_MUT_F50.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_split_half_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_split_half_summary.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_split_half_summary_by_drug.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_trametinib_by_cell_bin_filter50.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_trametinib_cellnumber_rank_corr.json',
    'results/EXPLORATORY_heldout_mixseq/reliability_trametinib_cross_experiment_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq/reliability_trametinib_summary.csv',
    'results/EXPLORATORY_heldout_mixseq/run_inputs/MANIFEST.json',
    'results/EXPLORATORY_heldout_mixseq/run_inputs/drugs_mixseq2.csv',
    'results/EXPLORATORY_heldout_mixseq/run_inputs/line_table.csv',
    'results/EXPLORATORY_heldout_mixseq/run_inputs/slot_grid.csv',
    'results/EXPLORATORY_heldout_mixseq/usable_lines_per_drug.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/ANALYSIS.md',
    'results/EXPLORATORY_heldout_mixseq_followup/PREP_REPORT.md',
    'results/EXPLORATORY_heldout_mixseq_followup/analysis/EXPLORATORY_followup_crossover_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/analysis/EXPLORATORY_followup_dose_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/analysis/EXPLORATORY_followup_per_generation.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/analysis/EXPLORATORY_followup_per_generation_V_tram_0p5.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/analysis/EXPLORATORY_followup_summary.json',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baseline_gene_lists.json',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baselines_crossover_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baselines_heldout_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baselines_summary.json',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_extra_drug_gate.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_extra_drug_gate_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_nn_similarity_spearman.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_token_cap_check.json',
    'results/EXPLORATORY_heldout_mixseq_followup/download_manifest.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/posthoc/posthoc_output_overlap_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/posthoc/posthoc_summary.json',
    'results/EXPLORATORY_heldout_mixseq_followup/raw/cellgemma_raw_outputs.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/raw/runner.log',
    'results/EXPLORATORY_heldout_mixseq_followup/raw/runner_state.json',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/MANIFEST.json',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/crossover_line_table.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/followup_drugs.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/profile_table.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/slot_grid.csv',
    'results/EXPLORATORY_input_shift/ANALYSIS.md',
    'results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv',
    'results/EXPLORATORY_input_shift/G2_index_log.txt',
    'results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz',
    'results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_drug_metrics.csv',
    'results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_generation_metrics.csv',
    'results/EXPLORATORY_input_shift/analysis/EXPLORATORY_summary.json',
    'results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv',
    'results/EXPLORATORY_input_shift/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift/inputs/inputs_manifest.json',
    'results/EXPLORATORY_input_shift/run_state.json',
    'results/EXPLORATORY_input_shift/truth/truth_manifest.json',
    'results/EXPLORATORY_input_shift_law/ANALYSIS.md',
    'results/EXPLORATORY_input_shift_law/addendumA/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift_law/addendumA/inputs/law_inputs_manifest.json',
    'results/EXPLORATORY_input_shift_law/analysis/EXPLORATORY_law_per_drug_metrics.csv',
    'results/EXPLORATORY_input_shift_law/analysis/EXPLORATORY_law_summary.json',
    'results/EXPLORATORY_input_shift_law/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift_law/inputs/law_inputs_manifest.json',
    'results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.json',
    'results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.per_cell.csv',
    'results/EXPLORATORY_input_shift_law/line2/PHASE0_REPORT.md',
    'results/EXPLORATORY_input_shift_law/line2/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift_law/line2/inputs/law_inputs_manifest.json',
    'results/EXPLORATORY_input_shift_law/line2/truth/truth_manifest_HT29.json',
    'results/EXPLORATORY_input_shift_law/posthoc/B0_per_generation_positions.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/B0_truncation_reach_summary.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/B_arm_metrics_by_variant_and_truncation.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/B_contrasts_bootstrap.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_D.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_M.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_T.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_d1543.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_d20000.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_d500.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_d5000.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_k10.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_k3.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_M1_matrix_k30.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_arm_specificity_summary.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_drug_classes.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_identification_by_arm_bootstrap.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_identification_contrasts_bootstrap.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_most_confused_per_drug.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_pair_confusion_all_arms_avg.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_per_drug_strength_and_rightM1.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_right_drug_M1_vs_response_strength.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_truth_pearson_log2fc.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_truth_sign_agreement.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/C_truth_spearman_log2fc.csv',
    'results/EXPLORATORY_input_shift_law/posthoc/POSTHOC_ANALYSIS.md',
    'results/EXPLORATORY_input_shift_law/posthoc/posthoc_summary.json',
    'results/EXPLORATORY_input_shift_law/raw/cellgemma_raw_outputs.csv',
    'results/EXPLORATORY_input_shift_law/raw/runner.log',
    'results/EXPLORATORY_input_shift_law/raw/runner_state.json',
    'results/EXPLORATORY_input_shift_law/run2/ANALYSIS.md',
    'results/EXPLORATORY_input_shift_law/run2/analysis/EXPLORATORY_addenda_per_drug_metrics.csv',
    'results/EXPLORATORY_input_shift_law/run2/analysis/EXPLORATORY_addenda_summary.json',
    'results/EXPLORATORY_input_shift_law/run2/analysis/EXPLORATORY_posthoc_cross_line_control.json',
    'results/EXPLORATORY_input_shift_law/run2/analysis/HT29_ident_M1_matrix_h_d500.csv',
    'results/EXPLORATORY_input_shift_law/run2/analysis/HT29_ident_M1_matrix_h_k1.csv',
    'results/EXPLORATORY_input_shift_law/run2/analysis/HT29_ident_M1_matrix_h_u100.csv',
    'results/EXPLORATORY_input_shift_law/run2/raw/cellgemma_raw_outputs.csv',
    'results/EXPLORATORY_input_shift_law/run2/raw/runner.log',
    'results/EXPLORATORY_input_shift_law/run2/raw/runner_state.json',
    'results/EXPLORATORY_input_shift_law/run2_inputs/drugs_24.csv',
    'results/full142_combined/score_stdout.txt',
    'results/full142_combined/scores_per_condition.csv',
    'results/full142_combined/scores_per_generation.csv',
    'results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv',
    'results/rest_gdsc2_runpod/merge_report.json',
    'results/step4_full142/ANALYSIS.md',
    'results/step4_full142/EXPLORATORY_drug_class_gap.csv',
    'results/step4_full142/EXPLORATORY_drug_level_meanS1_vs_meanAUC.png',
    'results/step4_full142/bar_rho_per_line_CI.png',
    'results/step4_full142/scatter_S1_vs_AUC_per_line.png',
    'results/step4_full142/secondary1_per_drug_rho.csv',
    'results/step4_full142/step4_results_per_line.csv',
    'results/step4_full142/step4_results_tests.csv',
    'results/step4_full142/step4_stdout.txt',
    'results/step4_full142/step4_summary.json',
    'results/step4_full142/step5_F2_drug_counts.csv',
    'results/step4_full142/step5_F3_line_specific.csv',
    'results/testB_B0/B0_FEASIBILITY.md',
    'results/testB_B0/tahoe_matched_gdsc2_panel_drugs.csv',
    'results/tierA_runpod/cellgemma_raw_outputs.csv',
    'results/tierA_runpod/merge_report.json',
    'run_bundle.zip',
    'run_bundle/drug_panel.csv',
    'run_bundle/run_cellgemma.py',
    'runpod/EXPLORATORY_run_heldout_followup_runpod.py',
    'runpod/EXPLORATORY_run_heldout_mixseq_runpod.py',
    'runpod/EXPLORATORY_run_input_shift_law_runpod.py',
    'runpod/EXPLORATORY_run_input_shift_runpod.py',
    'scripts/EXPLORATORY_atc_adhesion_replication_analyse.py',
    'scripts/EXPLORATORY_atc_adhesion_replication_posthoc.py',
    'scripts/EXPLORATORY_atc_brafi_resistance_analyse.py',
    'scripts/EXPLORATORY_atc_brafi_resistance_fetch.py',
    'scripts/EXPLORATORY_atc_dependencies_analyse.py',
    'scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py',
    'scripts/EXPLORATORY_atc_genotype_cohort_frequencies.py',
    'scripts/EXPLORATORY_atc_genotype_dependencies_analyse.py',
    'scripts/EXPLORATORY_atc_patient_expression_analyse.py',
    'scripts/EXPLORATORY_atc_patient_expression_fetch.py',
    'scripts/EXPLORATORY_atc_patient_expression_prepare.py',
    'scripts/EXPLORATORY_component_test.py',
    'scripts/EXPLORATORY_heldout_followup_analyse.py',
    'scripts/EXPLORATORY_heldout_followup_build_inputs.py',
    'scripts/EXPLORATORY_heldout_followup_posthoc.py',
    'scripts/EXPLORATORY_heldout_mixseq_analyse.py',
    'scripts/EXPLORATORY_heldout_mixseq_build_inputs.py',
    'scripts/EXPLORATORY_heldout_mixseq_prep.py',
    'scripts/EXPLORATORY_input_shift_analyse.py',
    'scripts/EXPLORATORY_input_shift_build_inputs.py',
    'scripts/EXPLORATORY_input_shift_fetch_truth.py',
    'scripts/EXPLORATORY_input_shift_law_addenda_analyse.py',
    'scripts/EXPLORATORY_input_shift_law_addendumA_build_inputs.py',
    'scripts/EXPLORATORY_input_shift_law_addendumB_build_inputs.py',
    'scripts/EXPLORATORY_input_shift_law_analyse.py',
    'scripts/EXPLORATORY_input_shift_law_build_inputs.py',
    'scripts/EXPLORATORY_law_truncation_and_specificity.py',
    'scripts/EXPLORATORY_line2_controls.py',
    'scripts/EXPLORATORY_line2_fetch.py',
    'scripts/EXPLORATORY_tahoe_de_index.py',
    'scripts/score_cellgemma_outputs.py',
    'scripts/step4_compare_gdsc.py',
    'scripts/step4_summary_table.py',
    'tests/test_EXPLORATORY_input_shift.py',
)
# Paths named in the "Locations" blocks of notes/CORRECTIONS.md (overstated wording). Must never be in the output.
CORRECTIONS_LISTED = (
    'CONTEXT.md',
    'notes/DATA_PROVENANCE.md',
    'notes/PAPER1_CELLGEMMA_THYROID_BENCHMARK.pdf',
    'notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.md',
    'notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.pdf',
    'notes/PAPER2_REDTEAM_AUDIT.md',
    'notes/PREREG_ALPHAGENOME2.md',
    'notes/WETLAB_COLLABORATOR_PACK.md',
    'notes/WETLAB_COLLABORATOR_PACK.pdf',
    'results/EXPLORATORY_alphagenome2_gate0/ANALYSIS.md',
    'results/EXPLORATORY_interactive_explorer/atc_research_explorer.html',
    'results/EXPLORATORY_study2b_enhancer_surfaceome_replication/ANALYSIS.md',
    'results/EXPLORATORY_study3_full_scope_multiomic/ANALYSIS.md',
    'results/EXPLORATORY_study3c_reviewer_proofing/ANALYSIS.md',
    'results/EXPLORATORY_study3c_reviewer_proofing/EXPLORATORY_study3c_wetlab_summary.json',
    'results/EXPLORATORY_study3c_reviewer_proofing/fig_study3c_wetlab_and_reviewer_proofing.pdf',
    'results/EXPLORATORY_study3d_class_safety_combos/ANALYSIS.md',
    'results/EXPLORATORY_study4_bluesky_discovery/ANALYSIS.md',
    'results/EXPLORATORY_study4_bluesky_discovery/fig_study4a_unbiased_surfaceome.pdf',
    'results/EXPLORATORY_study5_deep_validation/ANALYSIS.md',
    'results/EXPLORATORY_study5_deep_validation/EXPLORATORY_study5b_genetic_subtypes.csv',
    'results/EXPLORATORY_study5_deep_validation/fig_study5_deep_validation.pdf',
    'results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md',
    'results/STUDY2_alphagenome2_thyroid_patients/ANALYSIS.md',
    'results/STUDY2_alphagenome2_thyroid_patients/STUDY2_summary.json',
    'results/STUDY2_alphagenome2_thyroid_patients/fig_study2_patient_progression.pdf',
    'results/STUDY2_alphagenome2_thyroid_patients/fig_study2_patient_progression.png',
    'scripts/EXPLORATORY_plot_study2b.py',
    'scripts/EXPLORATORY_plot_study3b.py',
    'scripts/EXPLORATORY_plot_study3c.py',
    'scripts/EXPLORATORY_plot_study4.py',
    'scripts/EXPLORATORY_plot_study5.py',
    'scripts/EXPLORATORY_redteam_audit_paper2.py',
    'scripts/EXPLORATORY_study2b_enhancer_surfaceome_replication.py',
    'scripts/EXPLORATORY_study3a_ag2_multiomic_epigenetics.py',
    'scripts/EXPLORATORY_study3c_wetlab_validation.py',
    'scripts/EXPLORATORY_study4a_unbiased_surfaceome_discovery.py',
    'scripts/EXPLORATORY_study5a_spatial_protein_safety.py',
    'scripts/EXPLORATORY_study5b_drugs_subtypes_splicing_promoters.py',
    'scripts/STUDY2_alphagenome2_thyroid_patients.py',
    'scripts/STUDY2_plot_patient_progression.py',
    'scripts/build_manuscript_pdfs.py',
    'tests/test_EXPLORATORY_study3c.py',
    'tests/test_STUDY2_alphagenome2_thyroid_patients.py',
)

# Present in the source but deliberately NOT copied; no owner decision yet (decisions 7, 10, 12 untouched; see the manifest).
# Reported only. Two small documentation files for the not-shipped derived tables are listed here as well.
OWNER_DECISION = (
    'data/panel/DRUG_PANEL_README.md',
    'data/processed/README.txt',
    'notes/EXPLORATORY_GPNMB_AUDIT.md',
    'notes/GDSC_SENSITIVITY_TABLE.md',
    'notes/LITERATURE.md',
    'results/EXPLORATORY_a549_s1_viability/ANALYSIS.md',
    'results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_per_generation_s1.csv',
    'results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_summary.json',
    'results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_vs_gdsc2_24drugs.csv',
    'results/EXPLORATORY_figures/fig1_thyroid142_primary_and_tanimoto.pdf',
    'results/EXPLORATORY_figures/fig1_thyroid142_primary_and_tanimoto.png',
    'results/EXPLORATORY_figures/fig2_a549_input_shift_and_mt_ribo.pdf',
    'results/EXPLORATORY_figures/fig2_a549_input_shift_and_mt_ribo.png',
    'results/EXPLORATORY_figures/fig3_tahoe45_gdsc2_viability_ceiling.pdf',
    'results/EXPLORATORY_figures/fig3_tahoe45_gdsc2_viability_ceiling.png',
    'results/EXPLORATORY_gpnmb_audit/ANALYSIS.md',
    'results/EXPLORATORY_gpnmb_audit/EXPLORATORY_gpnmb_audit_summary.json',
    'results/EXPLORATORY_gpnmb_audit/a549_5uM_gpnmb_baseline_24drugs.csv',
    'results/EXPLORATORY_gpnmb_audit/nvp_bhg712_gpnmb_measured.csv',
    'results/EXPLORATORY_mechanistic_diagnostics/ANALYSIS.md',
    'results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_a549_c1_drop_diagnostics.csv',
    'results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_mechanistic_summary.json',
    'results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_source_profile_mt_ribo.csv',
    'results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_thyroid142_tanimoto_diagnostics.csv',
    'results/EXPLORATORY_nonlinear_viability_ceiling/ANALYSIS.md',
    'results/EXPLORATORY_nonlinear_viability_ceiling/EXPLORATORY_2D_oof_predictions.csv',
    'results/EXPLORATORY_nonlinear_viability_ceiling/EXPLORATORY_nonlinear_ceiling_results.csv',
    'results/EXPLORATORY_nonlinear_viability_ceiling/EXPLORATORY_nonlinear_ceiling_summary.json',
    'results/pilot/cellgemma_raw_outputs.csv',
    'results/pilot/run_state.json',
    'results/pilot/selftest_output.txt',
    'results/step4_comparison/ANALYSIS.md',
    'results/step4_comparison/EXPLORATORY_drug_class_gap.csv',
    'results/step4_comparison/EXPLORATORY_drug_level_meanS1_vs_meanAUC.png',
    'results/step4_comparison/bar_rho_per_line_CI.png',
    'results/step4_comparison/scatter_S1_vs_AUC_per_line.png',
    'results/step4_comparison/secondary1_per_drug_rho.csv',
    'results/step4_comparison/step4_results_per_line.csv',
    'results/step4_comparison/step4_results_tests.csv',
    'results/step4_comparison/step4_stdout.txt',
    'results/step4_comparison/step4_summary.json',
    'results/step4_comparison/step5_F2_drug_counts.csv',
    'results/step4_comparison/step5_F3_line_specific.csv',
    'scripts/EXPLORATORY_a549_s1_vs_gdsc2.py',
    'scripts/EXPLORATORY_bulk_mt_and_tanimoto_diagnostic.py',
    'scripts/EXPLORATORY_gpnmb_audit.py',
    'scripts/build_run_notebooks.py',
    'scripts/nb_cells_common.py',
    'scripts/nb_cells_t4.py',
    'scripts/t4_load.py',
    'tests/fixtures/cellgemma_e4b_cfg/config.json',
    'tests/fixtures/cellgemma_e4b_config.json',
    'tests/test_device_map_cpu.py',
    'tests/test_notebooks_cpu.py',
    'tests/test_patches_cpu.py',
)

# ---------------------------------------------------------------------------------------------
# Decision A (2026-12-08): third-party tables and row-level extracts are NOT shipped. Every file below is left out of the
# export and listed, with its sha256 and size taken from the source file at build time, in THIRD_PARTY_DATA.md and
# third_party_data.sha256. (path, recipe key); the recipe says which dataset it comes from and which repo script regenerates it.
# ---------------------------------------------------------------------------------------------
THIRD_PARTY_FILES = (
    ('data/ccle2019/Cell_lines_annotations_20181226.txt', 'raw_ccle'),
    ('data/depmap/ChanghaoKan_Model.csv', 'raw_depmap_model'),
    ('data/depmap/Model.csv', 'raw_depmap_model'),
    ('data/depmap_26q3/A549_26Q3.csv', 'raw_depmap26q3'),
    ('data/depmap_26q3/Model.csv', 'raw_depmap26q3'),
    ('data/gdsc/Cell_Lines_Details.xlsx', 'raw_gdsc'),
    ('data/gdsc/screened_compounds_rel_8.4.csv', 'raw_gdsc'),
    ('data/gdsc/screened_compounds_rel_8.5_inchi.csv', 'raw_gdsc'),
    ('data/genesets/c2.cgp.v2026.1.Hs.symbols.gmt', 'raw_msigdb_c2'),
    ('data/genesets/h.all.v2026.1.Hs.symbols.gmt', 'msigdb_hallmark'),
    ('data/panel/candidate_smiles_resolution.csv', 'panel_smiles'),
    ('data/panel/candidates_annotated.csv', 'panel_annotated'),
    ('data/panel/candidates_blinded.csv', 'panel_blinded'),
    ('data/panel/gdsc_thyroid13_curve_counts_blinded.csv', 'panel_blinded'),
    ('data/panel/pubchem_cache.json', 'panel_smiles'),
    ('data/passports/model_dataset_availability_20260727.csv', 'raw_passports'),
    ('data/passports/model_list_20261013.csv', 'raw_passports'),
    ('data/passports/model_list_latest.csv.gz', 'raw_passports'),
    ('data/processed/ccle2019_annotations_thyroid.csv', 'proc_ccle'),
    ('data/processed/ccle2019_rsem_genes_tpm_thyroid_subset.csv', 'proc_ccle'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-000058_ML-1.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-000174_CAL-62.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-000191_BHT-101.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-000716_TT2609-C02.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-000903_FTC-133.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001306_8305C.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001307_8505C.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001321_TT.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001350_HTC-C3.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001384_RO82-W-1.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001443_ASH-3.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/ACH-001528_IHH-4.json', 'proc_model_inputs'),
    ('data/processed/cellgemma_inputs_tahoe_scale/_summary.csv', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000058_ML-1_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000174_CAL-62_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000191_BHT-101_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000456_B-CPAP_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000716_TT2609-C02_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000897_FTC-238_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-000903_FTC-133_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001306_8305C_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001307_8505C_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001321_TT_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001350_HTC-C3_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001356_MB-1_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001384_RO82-W-1_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001443_ASH-3_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001501_FTC-236_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-001528_IHH-4_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-002041_HOTHC_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-002440_CCLF_THYR_0008_T_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-003468_CCLF_THYR_0003_T_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-003469_CCLF_THYR_0004_T_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-003470_CCLF_THYR_0005_T_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-003471_CCLF_THYR_0006_T_source.txt', 'proc_model_inputs'),
    ('data/processed/cellgemma_source_26q3/ACH-003472_CCLF_THYR_0009_T_source.txt', 'proc_model_inputs'),
    ('data/processed/depmap_26q3_model_oncotree_lineage_thyroid.csv', 'proc_depmap26q3'),
    ('data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv', 'proc_depmap26q3'),
    ('data/processed/depmap_26q3_thyroid_expression_profile_manifest.csv', 'proc_depmap26q3'),
    ('data/processed/depmap_26q3_thyroid_gdsc_overlap.csv', 'proc_depmap26q3'),
    ('data/processed/depmap_model_csv_oncotree_lineage_thyroid.csv', 'proc_step1'),
    ('data/processed/gdsc85_panel_maxconc_vs_5uM.csv', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel158_AUC_wide.csv', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel158_LN_IC50_wide.csv', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel158_build_summary.json', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel158_coverage_gaps.csv', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel158_high_rmse_ge0.2.csv', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv', 'proc_gdsc85'),
    ('data/processed/gdsc85_thyroid13_panel_unassigned_cross_dataset_curves.csv', 'proc_gdsc85'),
    ('data/processed/gdsc_cell_lines_details_thyroid.csv', 'proc_step1'),
    ('data/processed/gdsc_drug_count_summaries.csv', 'proc_step1'),
    ('data/processed/gdsc_drug_count_summaries_sid_only.csv', 'proc_step1'),
    ('data/processed/gdsc_per_line_drug_counts.csv', 'proc_step1'),
    ('data/processed/passports_thyroid_models_20261013.csv', 'proc_step1'),
    ('data/processed/thyroid_line_identity_and_gdsc_overlap.csv', 'proc_step1'),
    ('data/seen_sets/l1000_p1_pert_info.txt.gz', 'raw_seen_sets'),
    ('data/seen_sets/l1000_p2_pert_info.txt.gz', 'raw_seen_sets'),
    ('data/seen_sets/sciplex3_hash_meta.txt.gz', 'raw_seen_sets'),
    ('data/seen_sets/seen_compounds_all_sources.csv', 'raw_seen_sets'),
    ('data/seen_sets/tahoe_cell_line_metadata.parquet', 'raw_seen_sets'),
    ('data/seen_sets/tahoe_drug_metadata.parquet', 'raw_seen_sets'),
    ('data/seen_sets/tahoe_sample_metadata.parquet', 'raw_seen_sets'),
    ('results/EXPLORATORY_atc_dependencies/design_inputs/thyroid_lines_with_crispr_and_drivers.csv', 'atc_dep_lines'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_drug_target_table.csv', 'drug_targets'),
    ('results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_line_coding_variants_passports.csv', 'atc_coverage_lines'),
    ('results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_line_genotype_flags.csv', 'atc_coverage_lines'),
    ('results/EXPLORATORY_atc_genotype_dependencies/design_inputs/patient_level_calls.csv', 'patient_calls'),
    ('results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_tahoe_dabrafenib_0p5_5uM_DE.parquet', 'tahoe_de_heldout'),
    ('results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet', 'tahoe_de_heldout'),
    ('results/EXPLORATORY_heldout_mixseq/line_features_figshare.csv', 'mixseq_features'),
    ('results/EXPLORATORY_heldout_mixseq/run_inputs/mixseq_profiles.json', 'prof_mixseq'),
    ('results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet', 'mixseq_truth'),
    ('results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_tahoe_matched_lines_3drugs_3doses.parquet', 'tahoe_matched'),
    ('results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_tahoe_trametinib_0p05uM_DE.parquet', 'tahoe_de_followup'),
    ('results/EXPLORATORY_heldout_mixseq_followup/crossover_pool_barcodes.csv', 'barcodes'),
    ('results/EXPLORATORY_heldout_mixseq_followup/run_inputs/followup_profiles.json', 'prof_followup'),
    ('results/EXPLORATORY_input_shift/inputs/arm_D_profile.json', 'prof_a549_arms'),
    ('results/EXPLORATORY_input_shift/inputs/arm_M_profile.json', 'prof_a549_arms'),
    ('results/EXPLORATORY_input_shift/inputs/arm_T_profiles.json', 'prof_a549_arms'),
    ('results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet', 'tahoe_a549'),
    ('results/EXPLORATORY_input_shift_law/addendumA/inputs/law_profiles.json', 'prof_law_addA'),
    ('results/EXPLORATORY_input_shift_law/inputs/law_profiles.json', 'prof_law_v2'),
    ('results/EXPLORATORY_input_shift_law/line2/inputs/law_profiles.json', 'prof_law_addB'),
    ('results/EXPLORATORY_input_shift_law/line2/truth/EXPLORATORY_tahoe_HT29_5uM_24drugs.parquet', 'tahoe_ht29'),
    ('results/EXPLORATORY_input_shift_law/run2_inputs/law_profiles.json', 'prof_law_addB'),
    ('results/step4_comparison/gdsc1_drugs_descriptive.csv', 'step4_rows'),
    ('results/step4_comparison/step4_long_line_x_drug.csv', 'step4_rows'),
    ('results/step4_comparison/step5_F1_top10_per_line_direction.csv', 'step4_rows'),
    ('results/step4_full142/gdsc1_drugs_descriptive.csv', 'step4_rows'),
    ('results/step4_full142/step4_long_line_x_drug.csv', 'step4_rows'),
    ('results/step4_full142/step5_F1_top10_per_line_direction.csv', 'step4_rows'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-000058_ML-1.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-000174_CAL-62.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-000191_BHT-101.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-000716_TT2609-C02.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-000903_FTC-133.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001306_8305C.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001307_8505C.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001321_TT.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001350_HTC-C3.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001384_RO82-W-1.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001443_ASH-3.json', 'prof_depmap_thyroid'),
    ('run_bundle/cellgemma_inputs_tahoe_scale/ACH-001528_IHH-4.json', 'prof_depmap_thyroid'),
)
NO_SCRIPT = "no fetch script in the repository; obtain from the provider"
RECIPES = {
    "msigdb_hallmark": ("MSigDB Hallmark gene sets, release v2026.1.Hs (h.all.v2026.1.Hs.symbols.gmt)", NO_SCRIPT),
    "raw_msigdb_c2": ("MSigDB c2.cgp gene sets, release v2026.1.Hs (c2.cgp.v2026.1.Hs.symbols.gmt)", NO_SCRIPT),
    "mixseq_truth": ("MIX-Seq (McFarland et al. 2020), figshare article 10298696: pseudobulk truth built from the downloaded files",
                     "python3 -I scripts/EXPLORATORY_heldout_mixseq_prep.py --work <scratch dir> core (downloads and md5-verifies the figshare files, then writes this file)"),
    "mixseq_features": ("MIX-Seq (McFarland et al. 2020), figshare article 10298696: line feature table",
                        "python3 -I scripts/EXPLORATORY_heldout_mixseq_prep.py --work <scratch dir> all (the features step runs in every mode)"),
    "tahoe_matched": ("Tahoe-100M pseudobulk differential expression (Hugging Face tahoebio/Tahoe-100M, metadata/pseudobulk_differential_expression/): rows for matched lines, 3 drugs, 3 doses",
                      "python3 -I scripts/EXPLORATORY_heldout_mixseq_prep.py --work <scratch dir> tahoe (HTTP range reads of the public files)"),
    "tahoe_de_heldout": ("Tahoe-100M pseudobulk differential expression (Hugging Face tahoebio/Tahoe-100M): cached DE rows for the drug-mean baselines",
                         "python3 -I scripts/EXPLORATORY_heldout_mixseq_build_inputs.py tahoe"),
    "tahoe_de_followup": ("Tahoe-100M pseudobulk differential expression (Hugging Face tahoebio/Tahoe-100M): cached DE rows, trametinib 0.05 uM",
                          "python3 -I scripts/EXPLORATORY_heldout_followup_build_inputs.py tahoe_de"),
    "tahoe_a549": ("Tahoe-100M pseudobulk differential expression (Hugging Face tahoebio/Tahoe-100M): A549, 5 uM, 24 drugs (filtered rows)",
                   "python3 -I scripts/EXPLORATORY_input_shift_fetch_truth.py"),
    "tahoe_ht29": ("Tahoe-100M pseudobulk differential expression (Hugging Face tahoebio/Tahoe-100M): HT-29, 5 uM, 24 drugs (filtered rows)",
                   "python3 -I scripts/EXPLORATORY_line2_fetch.py --line HT-29"),
    "prof_mixseq": ("Model-input gene lists derived from MIX-Seq (figshare 10298696) DMSO cell profiles",
                    "python3 -I scripts/EXPLORATORY_heldout_mixseq_build_inputs.py inputs (needs the prep outputs named in the script header)"),
    "prof_followup": ("Model-input gene lists derived from MIX-Seq (figshare 10298696) and Tahoe-100M control-cell profiles",
                      "python3 -I scripts/EXPLORATORY_heldout_followup_build_inputs.py inputs (needs the earlier fetch modes, see the script header)"),
    "prof_a549_arms": ("Model-input gene lists derived from Tahoe-100M control cells (CellGemma controls_sample.json) and DepMap 26Q3 A549 expression",
                       "python3 -I scripts/EXPLORATORY_input_shift_build_inputs.py"),
    "prof_law_v2": ("Model-input gene lists derived from Tahoe-100M control cells (CellGemma controls_sample.json)",
                    "python3 -I scripts/EXPLORATORY_input_shift_law_build_inputs.py"),
    "prof_law_addA": ("Model-input gene lists derived from Tahoe-100M control cells (CellGemma controls_sample.json)",
                      "python3 -I scripts/EXPLORATORY_input_shift_law_addendumA_build_inputs.py"),
    "prof_law_addB": ("Model-input gene lists derived from Tahoe-100M HT-29 control cells (CellGemma controls_HT-29.json) and the A549 points",
                      "python3 -I scripts/EXPLORATORY_input_shift_law_addendumB_build_inputs.py (writes this file and the merged run file)"),
    "prof_depmap_thyroid": ("Model-input gene lists derived from DepMap Public 26Q3 expression (13 thyroid lines); loose copies of the files that remain inside the hash-pinned run_bundle.zip",
                            "python3 scripts/step2d_build_model_inputs.py (reads data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv; this script is not in the export)"),
    "drug_targets": ("Drug-target annotations of GDSC, PRISM and CTRPv2 screens (provider annotation tables), row-level table",
                     "python3 -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py analyse (needs data/atc_drug_sensitivity/ from the providers)"),
    "atc_coverage_lines": ("DepMap / Sanger Cell Model Passports mutation records and genotype flags of thyroid lines (row-level extract)",
                           "python3 -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py coverage"),
    "atc_dep_lines": ("DepMap 24Q4 / Sanger Cell Model Passports driver-mutation calls of thyroid lines (row-level extract)",
                      "python3 -I scripts/EXPLORATORY_atc_dependencies_analyse.py --check"),
    "barcodes": ("Cell barcode lists of Tahoe-100M and MIX-Seq cells (row-level extract)",
                 "python3 -I scripts/EXPLORATORY_heldout_followup_build_inputs.py inputs"),
    "step4_rows": ("GDSC release 8.5 AUC and LN_IC50 values per cell line and drug (row-level) next to the project's model scores",
                   "python3 scripts/step4_compare_gdsc.py (needs data/processed/gdsc85_thyroid13_panel158_*.csv, themselves regenerated by scripts/step3_build_gdsc_sensitivity_table.py, which is not in the export)"),
    "patient_calls": ("cBioPortal studies thyroid_mskcc_2016 and thyroid_gatci_2024: per-patient genotype calls (patient-level data)",
                      "python3 -I scripts/EXPLORATORY_atc_genotype_cohort_frequencies.py --fetch, then --tabulate (public cBioPortal API)"),
    "panel_smiles": ("PubChem (compound names and GDSC InChIKeys resolved to SMILES) and GDSC screened-compound annotation",
                     "python3 scripts/step2b_resolve_smiles.py (free public PubChem API; script is not in the export)"),
    "panel_blinded": ("GDSC release 8.5 screened-compound and curve metadata: candidate drug lists and per-drug curve counts",
                      "python3 scripts/step2a_gdsc_curve_counts_blinded.py (script is not in the export)"),
    "panel_annotated": ("Candidate drug table annotated with GDSC, PubChem and public training-source flags (Tahoe-100M, LINCS L1000, sci-Plex 3)",
                        "python3 scripts/step2e_seen_flags.py (script is not in the export; needs data/seen_sets/ from the providers)"),
    "proc_model_inputs": ("DepMap Public 26Q3 expression, 13 thyroid lines: per-line model-input source and rank-list files",
                          "python3 scripts/step2d_build_model_inputs.py (script is not in the export)"),
    "proc_gdsc85": ("GDSC release 8.5 (27 Oct 2023) fitted dose-response values: thyroid lines x panel drugs",
                    "python3 scripts/step3_build_gdsc_sensitivity_table.py (script is not in the export; needs the GDSC8.5 fitted dose-response files from the provider)"),
    "proc_depmap26q3": ("DepMap Public 26Q3 (Model.csv, OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv): thyroid-line subsets",
                        NO_SCRIPT),
    "proc_step1": ("DepMap / Cell Model Passports / GDSC / CCLE thyroid-line metadata subsets",
                   "python3 scripts/step1_intersect_gdsc_depmap.py (script is not in the export)"),
    "proc_ccle": ("CCLE 2019 (Cell_lines_annotations_20181226.txt; RSEM gene TPM 29 Sep 2018): thyroid subsets", NO_SCRIPT),
    "raw_ccle": ("CCLE 2019 cell line annotations (Cell_lines_annotations_20181226.txt)", NO_SCRIPT),
    "raw_depmap_model": ("DepMap Model.csv (community-redistributed copies as recorded in the repository notes)", NO_SCRIPT),
    "raw_depmap26q3": ("DepMap Public 26Q3 (Model.csv; A549_26Q3.csv expression file supplied by the owner)", NO_SCRIPT),
    "raw_gdsc": ("GDSC (Cell_Lines_Details.xlsx; screened_compounds_rel_8.4.csv; screened_compounds_rel_8.5_inchi.csv)", NO_SCRIPT),
    "raw_passports": ("Sanger Cell Model Passports (model list and model dataset availability tables)", NO_SCRIPT),
    "raw_seen_sets": ("Public training-source metadata: LINCS L1000 perturbation info (GSE92742, GSE70138), sci-Plex 3 (GSE139944), Tahoe-100M cell-line, drug and sample metadata; combined list built by scripts/step2c_build_seen_sets.py",
                      NO_SCRIPT),
}

# Files that stay in the export although they derive from third-party data, because they are hash-pinned (kept verbatim).
PINNED_THIRD_PARTY = (
    ("data/genesets/preregistered_genesets_frozen.json",
     "gene sets taken from MSigDB Hallmark and c2.cgp v2026.1.Hs; pinned by FROZEN_SHA256SUMS.txt"),
    ("run_bundle.zip",
     "contains the frozen per-line model-input gene lists derived from DepMap 26Q3 expression; pinned by FROZEN_SHA256SUMS.txt"),
)

# Kept, but computed statistics over third-party data (not raw data). Listed for the owner's review (decision A, borderline).
BORDERLINE_CATEGORIES = {
    "stat_dep": "per-gene test statistics computed by the project over DepMap 24Q4 CRISPR gene-effect data",
    "stat_geno": "per-gene adjusted statistics computed by the project over DepMap 24Q4 CRISPR data, by genotype class",
    "stat_brafi": "per-gene log fold changes computed by the project from GEO GSE178267 expression tables; also carries group-mean FPKM columns",
    "stat_drug": "per-drug or per-entry selectivity statistics computed by the project over GDSC, PRISM and CTRPv2 response data",
    "line_meta": "per-line metadata, flags or counts assembled by the project from DepMap, Passports, GDSC or MIX-Seq line annotations",
    "stat_gdsc": "comparison statistics and ranks computed by the project from GDSC 8.5 measurements and the model scores",
    "tahoe_index": "index of provider file row-group positions read from Tahoe-100M parquet footers (no expression values)",
    "stat_lists": "top-gene lists and per-gene counts derived by the project from Tahoe-100M DE and SynLethDB data",
}
BORDERLINE_KEPT = (
    ('results/EXPLORATORY_atc_adhesion_replication_posthoc/primary_per_gene.csv', 'line_meta'),
    ('results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C1_res_vs_par_untreated_8505C.csv.gz', 'stat_brafi'),
    ('results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C1_res_vs_par_untreated_WRO.csv.gz', 'stat_brafi'),
    ('results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C2_res_vs_par_vemurafenib_8505C.csv.gz', 'stat_brafi'),
    ('results/EXPLORATORY_atc_brafi_resistance/EXPLORATORY_C2_res_vs_par_vemurafenib_WRO.csv.gz', 'stat_brafi'),
    ('results/EXPLORATORY_atc_dependencies/exploratory_BRAF_thyroid_all_genes.csv.gz', 'stat_dep'),
    ('results/EXPLORATORY_atc_dependencies/exploratory_RAS_thyroid_all_genes.csv.gz', 'stat_dep'),
    ('results/EXPLORATORY_atc_dependencies/primary_ATC_all_genes.csv.gz', 'stat_dep'),
    ('results/EXPLORATORY_atc_dependencies/secondary_all_thyroid_all_genes.csv.gz', 'stat_dep'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_class_enrichment_ATC.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_class_enrichment_THY.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_family_calls_ATC.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_family_calls_THY.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_leads_ATC.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_leads_THY.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_CTRPv2.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_GDSC1.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_GDSC2.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_PRISM_primary.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_ATC_PRISM_secondary.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_CTRPv2.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_GDSC1.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_GDSC2.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_PRISM_primary.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_per_entry_THY_PRISM_secondary.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_positive_controls_pancancer.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_strata_braf_vs_ras_within_thyroid_descriptive.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_strata_vs_nonthyroid_descriptive.csv', 'stat_drug'),
    ('results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_lines_by_screen_n_entries.csv', 'line_meta'),
    ('results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_lines_long.csv', 'line_meta'),
    ('results/EXPLORATORY_atc_genotype_dependencies/C2_RAS_hotspot_and_TP53mut_all_genes.csv.gz', 'stat_geno'),
    ('results/EXPLORATORY_atc_genotype_dependencies/C3_CDKN2A_MTAP_codeleted_all_genes.csv.gz', 'stat_geno'),
    ('results/EXPLORATORY_atc_genotype_dependencies/C5_PI3K_axis_loss_or_activation_all_genes.csv.gz', 'stat_geno'),
    ('results/EXPLORATORY_atc_genotype_dependencies/C6_SWI_SNF_loss_all_genes.csv.gz', 'stat_geno'),
    ('results/EXPLORATORY_atc_genotype_dependencies/C7_NF2_loss_all_genes.csv.gz', 'stat_geno'),
    ('results/EXPLORATORY_atc_genotype_dependencies/design_inputs/control_and_prior_art_gene_availability.csv', 'stat_lists'),
    ('results/EXPLORATORY_atc_genotype_dependencies/design_inputs/synlethdb_partner_counts.csv', 'stat_lists'),
    ('results/EXPLORATORY_atc_genotype_dependencies/design_inputs/thyroid_lines_class_membership.csv', 'line_meta'),
    ('results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_baseline_gene_lists.json', 'stat_lists'),
    ('results/EXPLORATORY_heldout_mixseq/line_labels_cell_counts_and_mutation_flags.csv', 'line_meta'),
    ('results/EXPLORATORY_heldout_mixseq/run_inputs/line_table.csv', 'line_meta'),
    ('results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_baseline_gene_lists.json', 'stat_lists'),
    ('results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv', 'tahoe_index'),
    ('results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz', 'tahoe_index'),
    ('results/step4_full142/secondary1_per_drug_rho.csv', 'stat_gdsc'),
    ('results/step4_full142/step4_results_per_line.csv', 'stat_gdsc'),
    ('results/step4_full142/step5_F3_line_specific.csv', 'stat_gdsc'),
)

# Decision C (2026-12-08): compute-account balances are redacted in the clean copy of files that are NOT hash-pinned.
# One explicit exact-match rule per file: (path, old text, new text). The old text must occur exactly once. No regex.
# Hash-pinned files that still show a balance (kept verbatim so their hashes verify): notes/PREREG_INPUT_SHIFT_LAW.md,
# notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md.
REDACTIONS = (
    ("results/EXPLORATORY_heldout_mixseq/ANALYSIS.md", "(about $0.83, above the $0.70 cap)", "([amount redacted], above the $0.70 cap)"),
    ("results/EXPLORATORY_heldout_mixseq/ANALYSIS.md", "(balance 9.927 to 9.485)", "(balance [amount redacted])"),
    ("results/EXPLORATORY_heldout_mixseq_followup/ANALYSIS.md", "(balance 9.485 to 8.842)", "(balance [amount redacted])"),
    ("results/step4_full142/ANALYSIS.md", "balance, $12.47 -> $8.10)", "balance, [amount redacted])"),
    # DESIGN_INPUT_SHIFT_LAW.md is no longer copied (novelty claims; see EXCLUDED_BY_DECISION), so its balance rule was removed.
    # Local scratch path with a session identifier (the file is not hash-pinned; checked against every pin file in the output).
    ("results/EXPLORATORY_input_shift_law/line2/PHASE0_REPORT.md",
     "/tmp/claude-0/-home-user-cellgemma-thyroid/672319c5-e549-5dfe-8e81-4e3ca781da4f/scratchpad/line2/", "[local scratch path]"),
)
PINNED_BALANCE_FILES = ("notes/PREREG_INPUT_SHIFT_LAW.md", "notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md")
# Owner option (b): files removed from the copy by --drop-balance-prereg (the two pinned files and their hash companions).
DROP_BALANCE_PREREG = (
    "notes/PREREG_INPUT_SHIFT_LAW.md", "notes/PREREG_INPUT_SHIFT_LAW.sha256.txt",
    "notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md", "notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.sha256.txt",
)
# Explicit exemptions of the money-amount-near-"balance/credit/spend" screen: (path, line, line-hash prefix, reason). No blanket rules.
#   pinned_balance_owner_decision: the amount lines of the two hash-pinned files that show a prepaid balance (owner's choice, manifest section 10,
#     item 5: keep verbatim, or --drop-balance-prereg; the files are absent under the flag and these entries are then unused).
#   cost_or_cap_not_balance: reviewed; a budget cap or a measured run cost near the word "balance"/"spend", not an account balance.
# A changed line (different hash) is a new hit and fails the build.
BALANCE_EXEMPT = (
    ('notes/PREREG_INPUT_SHIFT_LAW.md', 90, 'd8002764', 'pinned_balance_owner_decision'),
    ('notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md', 40, '5bb9ad37', 'pinned_balance_owner_decision'),
    ('notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md', 41, 'aeb519c1', 'pinned_balance_owner_decision'),
    ('notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md', 42, 'fd93f1a7', 'pinned_balance_owner_decision'),
    ('notes/PREREG_FOLLOWUP.md', 176, '6f897ee4', 'cost_or_cap_not_balance'),
    ('notes/PREREG_HELDOUT_MIXSEQ.md', 136, '86470bfb', 'cost_or_cap_not_balance'),
    ('notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md', 162, '875ec984', 'cost_or_cap_not_balance'),
    ('notes/PREREG_INPUT_SHIFT.md', 110, '231fa0b2', 'cost_or_cap_not_balance'),
    ('notes/PREREG_INPUT_SHIFT.md', 111, '7b080fc7', 'cost_or_cap_not_balance'),
    ('results/EXPLORATORY_heldout_mixseq/ANALYSIS.md', 52, '2840bca3', 'cost_or_cap_not_balance'),
    ('results/EXPLORATORY_heldout_mixseq/ANALYSIS.md', 54, 'df004bc6', 'cost_or_cap_not_balance'),
    ('results/EXPLORATORY_heldout_mixseq_followup/ANALYSIS.md', 118, 'ec7162dd', 'cost_or_cap_not_balance'),
    ('results/step4_full142/ANALYSIS.md', 17, 'fcf489f5', 'cost_or_cap_not_balance'),
    ('results/step4_full142/ANALYSIS.md', 19, '2400cbff', 'cost_or_cap_not_balance'),
)
# Files deliberately left out although they were considered for the export: (path, reason). Not hash-pinned (checked at build time).
EXCLUDED_BY_DECISION = (
    ("notes/DESIGN_INPUT_SHIFT_LAW.md",
     "contains novelty claims in the design rationale (\"very novel\", \"No published work ...\", \"Novel as ...\"); it is a design note, not a pre-registration, and is not hash-pinned"),
)
# Explicit exemptions of the path/identifier screen: (path, line, type). Hash-pinned files only; owner decision (manifest section 10).
# Types: tmp_claude_path, abs_home_path, uuid_session_id. Filled from the report-only run; see the manifest.
PATHID_EXEMPT = (
)

# Generated files (not copied from the source).
GENERATED = ("README.md", "MANIFEST.sha256", "THIRD_PARTY_DATA.md", "third_party_data.sha256", "DATA_PROVENANCE.md")
OWNER_PLACEHOLDER = "[owner to add a public address of their choice]"

# Datasets as recorded in the pre-registrations: (name, version or identifier as recorded, recorded in, used for).
DATASETS = (
    ("DepMap Public 24Q4: CRISPRGeneEffect (Chronos), Model.csv, screen map and omics tables", "24Q4", "PREREG_ATC_DEPENDENCIES.md; PREREG_ATC_GENOTYPE_DEPENDENCIES.md; PREREG_ATC_BRAFI_RESISTANCE.md; PREREG_ATC_ADHESION_REPLICATION.md", "cell-line dependency analyses"),
    ("DepMap Public 26Q3: OmicsExpressionTPMLogp1HumanProteinCodingGenes, Model.csv, A549 expression file", "26Q3", "PREREGISTRATION.md; PREREG_INPUT_SHIFT.md; PREREG_INPUT_SHIFT_LAW.md", "model inputs for thyroid lines and A549"),
    ("GDSC1 and GDSC2 fitted dose-response, screened compounds (InChI table)", "release 8.5 (27 Oct 2023)", "PREREGISTRATION.md; PREREG_ATC_DRUG_SENSITIVITY.md", "benchmark comparison, drug-sensitivity analysis"),
    ("PRISM Repurposing, primary and secondary screens", "20Q2 (figshare re-release)", "PREREG_ATC_DRUG_SENSITIVITY.md", "drug-sensitivity analysis"),
    ("CTRPv2 as an ORCESTRA/PharmacoGx PharmacoSet", "Zenodo record 3747829", "PREREG_ATC_DRUG_SENSITIVITY.md", "drug-sensitivity analysis"),
    ("Sanger Cell Model Passports: mutation file and model list", "mutation file dated 2025-03-18", "PREREG_ATC_DRUG_SENSITIVITY.md; PREREG_ATC_ADHESION_REPLICATION.md", "line genotypes and metadata"),
    ("CCLE 2019 annotations and CCLE_mutation_data.csv", "as named in the pre-registrations", "PREREG_ATC_ADHESION_REPLICATION.md; PREREG_INPUT_SHIFT.md", "line metadata"),
    ("MSigDB Hallmark and c2.cgp gene sets", "v2026.1.Hs", "PREREGISTRATION.md", "frozen gene sets for the first benchmark and the patient-expression analysis"),
    ("Tahoe-100M (Hugging Face tahoebio/Tahoe-100M), pseudobulk differential expression and control cells", "as named in the pre-registrations", "PREREG_HELDOUT_MIXSEQ.md; PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md; PREREG_INPUT_SHIFT.md; PREREG_INPUT_SHIFT_LAW_ADDENDUM_B.md", "truth and baselines for the model tests"),
    ("MIX-Seq (McFarland et al. 2020), figshare article 10298696", "figshare 10298696", "PREREG_HELDOUT_MIXSEQ.md", "held-out truth and model inputs"),
    ("google/cellgemma-e4b (model) and its control-cell assets", "as named in the pre-registrations", "PREREGISTRATION.md; PREREG_HELDOUT_MIXSEQ.md; PREREG_INPUT_SHIFT_LAW.md", "the model under test; weights not redistributed"),
    ("GEO series GSE178267 and GSE327924 (cell-line RNA-seq), GSE286108", "accessions as named", "PREREG_ATC_BRAFI_RESISTANCE.md", "BRAF-inhibitor resistance analysis"),
    ("GEO series GSE33630, GSE126698, GSE193581, GSE232237, GSE65144, GSE53072, GSE76039 (patient and tissue expression)", "accessions as named", "PREREG_ATC_PATIENT_EXPRESSION.md", "patient-expression analysis"),
    ("Human Protein Atlas RNA tissue consensus", "v25", "PREREG_ATC_PATIENT_EXPRESSION.md", "bulk-tissue expression flag"),
    ("cBioPortal studies thyroid_mskcc_2016 and thyroid_gatci_2024", "study ids as named", "PREREG_ATC_GENOTYPE_DEPENDENCIES.md", "patient genotype frequencies"),
    ("SynLethDB 3.0, table Human.SL.detailed.tsv", "Zenodo record 22843223", "PREREG_ATC_GENOTYPE_DEPENDENCIES.md", "prior-art partner counts"),
    ("DGIdb", "dump dated 2024-06-10", "PREREG_ATC_DEPENDENCIES.md", "druggability annotation"),
    ("KEGG pathway hsa04510 (REST service; local copy frozen)", "local copy dated 2026-12-08", "PREREG_ATC_ADHESION_REPLICATION.md", "secondary gene set"),
    ("DEMETER2 (Novartis DRIVE) RNAi data and the Project Score replicate map", "files as named", "PREREG_ATC_ADHESION_REPLICATION.md", "RNAi cross-check"),
)

README_TEXT = "# cellgemma-thyroid (clean export)\n\n**Status: EXPLORATORY. Public data and public model outputs only. No wet-lab work was done and no wet-lab validation exists. Nothing here is medical advice.**\n\nThis repository holds the pre-registered analyses of one computational project, with the analysis rules, their SHA-256 hashes, the code that ran them, and the result tables.\n\n## What is in here\n- An outside test of a published model (`google/cellgemma-e4b`): the original thyroid drug-sensitivity benchmark (frozen files), a held-out check on MIX-Seq cell lines, a follow-up on input platform and prompt dose, and two earlier input-shift tests on a lung line.\n- Six analyses of public data on anaplastic thyroid cancer (cell-line dependencies, patient expression, drug sensitivity, an RNAi cross-check, BRAF-inhibitor resistance, genotype-context dependencies).\n- Start with `SUMMARY.md` (five-minute summary, outcomes including nulls) and `notes/CORRECTIONS.md` (corrections register; read it with the original files).\n\n## What is not in here\nRaw third-party datasets (DepMap, GDSC, PRISM, GEO, cBioPortal and others) and model weights are not redistributed. Neither are derived tables that are copies or row-level extracts of them: per-line expression, per-drug response values, mutation calls, gene-set files, the model-input gene lists built from them, the pseudobulk truth tables, and patient-level calls. `THIRD_PARTY_DATA.md` lists every such file the project has, with its sha256, size, source dataset and the script that regenerates it (or says that no fetch script exists); `third_party_data.sha256` holds the same hashes for `sha256sum -c`. `DATA_PROVENANCE.md` lists the datasets and versions the pre-registrations record. Results the project computed over third-party data (statistics, ranks, counts) are kept and marked in section 2 of `THIRD_PARTY_DATA.md`. Two hash-pinned files that derive from third-party data are kept verbatim (section 3 there).\nEarlier studies whose wording is overstated (listed in `notes/CORRECTIONS.md`) are left out of this repository.\n\n`SUMMARY.md` cites `notes/PREREG_ALPHAGENOME2.md` and `STUDY2_PREREG_SHA256.txt`, which are not in this clean copy (Study 2 is excluded; see CORRECTIONS C-1). DepMap, GDSC, PRISM and CTRPv2 have no fetch script in the repository and must be obtained from the providers at the versions listed in `DATA_PROVENANCE.md`.\n\n## The corrections register cites files that are not here\n`notes/CORRECTIONS.md` is included on purpose. It cites paths of the earlier studies (the Paper 2 draft, the Study 2 to 5 result folders, the collaborator pack and others) that are not in this repository, because those studies were left out. Read it as a record of what was claimed and corrected, not as an index of this repository. Some write-ups that are included also point to files that were left out.\n\n## Check the record\n```bash\nsha256sum -c MANIFEST.sha256          # every file in this export\nsha256sum -c FROZEN_SHA256SUMS.txt    # files frozen by the first pre-registration\nsha256sum -c notes/PREREG_ATC_DEPENDENCIES.sha256.txt   # one per pre-registration\n```\nEach `notes/PREREG_*.sha256.txt` pins one pre-registration file. @@LAW_QUIRK@@\n\n## Edits made by the export\nPre-registrations, their hash files and the frozen files are verbatim. In the files below, compute-account balance figures were replaced with `[amount redacted]` and, in one file, a local scratch path with `[local scratch path]` (exact-match edits); none of them is hash-pinned:\n@@REDACTED@@\n@@PINNED_BAL@@ Pre-registrations that say they were written by an AI assistant are kept as written.\n\n## Self-tests and tests (CPU, no network)\nAnalysis scripts offer `--selftest`; see `scripts/`. Tests: `pytest tests/` (needs the packages in `requirements.txt`). The self-tests use synthetic data. Anything that reads the real inputs needs the data fetched first.\n\n## What needs the data fetched first\n@@NEEDS_DATA@@\n\n## Limits\nSmall samples (7 anaplastic thyroid cancer lines in CRISPR screens), cell lines are not patients, tests across tracks are not independent or corrected jointly, and a Study-1-style score is not an effect size. No claim of novelty is made; searches for prior work were limited and are described in the prior-art notes.\n\n## Licence\nCode: MIT (`LICENSE`). Text, tables and figures made by the project: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Third-party data and model weights keep their own terms; see `LICENSING.md`.\n\n## Authorship and assistance\nAuthor: Raidh Shaaz Waleed. Contact: [owner to add a public address of their choice].\n\nThis project was carried out by the author using Claude, an AI assistant made by Anthropic. Under the author's direction, Claude wrote the code, drafted the pre-registrations, ran the analyses and drafted the text, and separate Claude sessions were used to check numbers and wording independently. The author decided what to test, approved spending and publication, and takes responsibility for the content. No wet-lab work was done and no wet-lab validation exists.\n"
README_NEEDS_DATA = ('`scripts/EXPLORATORY_heldout_mixseq_analyse.py --selftest <scratch dir>` and `scripts/EXPLORATORY_heldout_followup_analyse.py --selftest <scratch dir>` stop with a FileNotFoundError on this export. They read the cached model assets under data/cellgemma_assets (git-ignored; not distributed), the MIX-Seq truth table, the Tahoe-100M differential-expression tables and the run-input profile files, which are listed in `THIRD_PARTY_DATA.md` with the commands that regenerate them. The follow-up test also needs a git-ignored cache of crossover pool expression next to its run inputs. Regenerate with `scripts/EXPLORATORY_heldout_mixseq_prep.py` (modes `core` and `tahoe`) and the two `*_build_inputs.py` scripts first. This is expected, not a defect of the export.', '`pytest tests/` on this export: 6 passed, 2 skipped (the model-asset cache and the arm inputs are absent). If the model-asset cache is present, one test in `tests/test_EXPLORATORY_input_shift.py` fails instead of skipping, because it reads the DepMap 26Q3 thyroid expression subset (data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv), which is not distributed and has no fetch script in the repository.', '`notebooks/run_cellgemma.py --selftest` needs `torch` and `huggingface_hub` and downloads model assets; it was not run for this export.', 'Running any analysis on real data (not its `--selftest`) needs the provider downloads named in each pre-registration. Fetch scripts in the exported code exist for the GEO files (`EXPLORATORY_atc_brafi_resistance_fetch.py`, `EXPLORATORY_atc_patient_expression_fetch.py`), cBioPortal (`EXPLORATORY_atc_genotype_cohort_frequencies.py --fetch`), MIX-Seq (`EXPLORATORY_heldout_mixseq_prep.py`, mode `fetch`) and Tahoe-100M (`EXPLORATORY_input_shift_fetch_truth.py`, `EXPLORATORY_line2_fetch.py`). For the other datasets (DepMap, GDSC, PRISM, CTRPv2 and so on) the exported code has no fetch script; `THIRD_PARTY_DATA.md` says so file by file.')
PATTERNS = {
    "email": re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9\-]+(?:\.[A-Za-z0-9\-]+)*\.[A-Za-z]{2,}"),
    "phone": re.compile(r"(?i)\b(?:tel|phone|fax|mobile|whatsapp)\b[^\n]{0,20}[+\d(][\d\s().\-]{7,}\d|(?<![\w.])\+\d{1,3}[ .\-]\(?\d{2,4}\)?[ .\-]\d{3,4}[ .\-]\d{3,4}(?!\d)"),
    "google_key": re.compile(r"AIza[0-9A-Za-z_\-]{30,}"),
    "runpod_key": re.compile(r"\brpa_[A-Za-z0-9]{16,}"),
    "treg_key": re.compile(r"treg_live_[A-Za-z0-9]+"),
    "hf_token": re.compile(r"\bhf_[A-Za-z0-9]{30,}"),
    "github_token": re.compile(r"\b(?:ghp|gho|ghs|ghu|github_pat)_[A-Za-z0-9_]{20,}"),
    "sk_key": re.compile(r"\bsk-[A-Za-z0-9\-]{20,}"),
    "aws_key": re.compile(r"\bAKIA[0-9A-Z]{16}\b"),
    "slack_token": re.compile(r"\bxox[abprs]-[A-Za-z0-9\-]{10,}"),
    "private_key": re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
    "ssh_key": re.compile(r"\bssh-(?:rsa|ed25519) [A-Za-z0-9+/=]{40,}"),
    "presigned_url": re.compile(r"X-Amz-(?:Signature|Credential|Security-Token)=", re.I),
    "secret_assignment": re.compile(r"(?i)\b(?:password|passwd|secret|api[_-]?key|access[_-]?token|auth[_-]?token)\b\s*[=:]\s*['\"][^'\"\s]{8,}['\"]"),
    "bearer": re.compile(r"(?i)\bbearer\s+[A-Za-z0-9._\-]{20,}"),
    "pod_url": re.compile(r"(?i)\b[a-z0-9]{10,16}-\d{2,5}\.proxy\.runpod\.net|api\.runpod\.ai/v2/[a-z0-9]{8,}"),
    "pod_id_value": re.compile(r"(?i)\bpod[ _-]?id\b[\"']?\s*[:=]\s*[\"'`]?(?!\[?redacted)[a-z0-9]{10,}"),
    "abs_home_path": re.compile(r"/home/(?!user/cellgemma)[a-z][\w.\-]*/|/Users/[A-Za-z][\w.\-]*/|C:\\Users\\"),
}
BYTE_PATTERNS = {k: re.compile(v.pattern.encode()) for k, v in PATTERNS.items() if k in ("google_key", "runpod_key", "hf_token", "github_token", "aws_key", "private_key", "presigned_url")}
# stricter e-mail test for binary (compressed) files: random bytes otherwise give short false matches
BYTE_PATTERNS["email"] = re.compile(rb"(?<![A-Za-z0-9._%+\-])[A-Za-z0-9._%+\-]{3,}@[A-Za-z0-9\-]{3,}(?:\.[A-Za-z0-9\-]{2,})*\.[A-Za-z]{2,6}(?![A-Za-z])")
# Output screen for local scratch paths and session identifiers (fails the build; exemptions only via PATHID_EXEMPT).
PATHID_PATTERNS = {
    "tmp_claude_path": re.compile(r"/tmp/claude"),
    "abs_home_path": re.compile(r"/home/[A-Za-z][\w.\-]*/|/Users/[A-Za-z][\w.\-]*/"),
    "uuid_session_id": re.compile(r"(?i)(?<![0-9a-f])[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}(?![0-9a-f])"),
}
# Money amount near the words balance/credit/spend, within 2 lines either way (fails the build; exemptions only via BALANCE_EXEMPT).
BALANCE_WORD = re.compile(r"(?i)\b(?:balance|credits?|spen[dt]|spending)\b")
MONEY = re.compile(r"(?i)\$\s?\d[\d,]*(?:\.\d+)?|\b\d[\d,]*(?:\.\d+)?\s?(?:USD|dollars?)\b|\bbalance\b[^\n]{0,12}\d+\.\d{2,}")
# Novelty / overclaim wording in Markdown and text files (report-only; the build fails only on a hit not listed in NOVELTY_REVIEWED).
NOVELTY_PATTERN = re.compile(r"(?i)\bnovel|\bfirst to\b|\bno published work|\bunstudied|\bnever been\b|\bbreakthrough|\bcure")
NOVELTY_EXT = (".md", ".txt")
# Reviewed novelty hits: (path, line, line-hash prefix, class). class: "negation" (disclaimer, fine), "quote" (quotation inside the corrections
# register, fine), "claim_ok" (not a novelty claim for this project, e.g. a sentence about a third party or the word used in a technical sense).
# Filled from the report-only run; see the manifest. A hit whose file, line or line hash differs is NEW and fails the build.
NOVELTY_REVIEWED = (
    ('LICENSE-CC-BY-4.0.txt', 323, '17e7f2e4', 'claim_ok'),
    ('LICENSE-CC-BY-4.0.txt', 324, '77947247', 'claim_ok'),
    ('README.md', 47, 'f21a8ff9', 'negation'),
    ('SUMMARY.md', 58, 'f8589794', 'negation'),
    ('notes/CORRECTIONS.md', 15, 'fb4c0dad', 'negation'),
    ('notes/CORRECTIONS.md', 51, '975de793', 'quote'),
    ('notes/CORRECTIONS.md', 81, 'bb07ef3a', 'negation'),
    ('notes/CORRECTIONS.md', 84, '28d50d4c', 'quote'),
    ('notes/CORRECTIONS.md', 85, 'e593d271', 'quote'),
    ('notes/CORRECTIONS.md', 86, 'ce8d4b8b', 'quote'),
    ('notes/CORRECTIONS.md', 87, 'b9f33b52', 'quote'),
    ('notes/CORRECTIONS.md', 88, '3fc23a7b', 'quote'),
    ('notes/CORRECTIONS.md', 91, 'e2612188', 'quote'),
    ('notes/CORRECTIONS.md', 92, '07a3cf5f', 'negation'),
    ('notes/CORRECTIONS.md', 93, '9501a57e', 'negation'),
    ('notes/CORRECTIONS.md', 101, '04231807', 'quote'),
    ('notes/CORRECTIONS.md', 114, '848c0c43', 'quote'),
    ('notes/CORRECTIONS.md', 147, 'c82627ab', 'negation'),
    ('notes/EXPLORATORY_PRIOR_ART_CELLGEMMA.md', 65, '9fae271c', 'claim_ok'),
    ('notes/EXPLORATORY_PRIOR_ART_CELLGEMMA.md', 152, '51f6dfa3', 'negation'),
    ('notes/PREREGISTRATION.md', 5, 'd38e25db', 'claim_ok'),
    ('notes/PREREG_ATC_ADHESION_REPLICATION.md', 3, 'e899814e', 'negation'),
    ('notes/PREREG_ATC_ADHESION_REPLICATION.md', 91, '91a9a0b4', 'negation'),
    ('notes/PREREG_ATC_BRAFI_RESISTANCE.md', 3, 'a46a89f7', 'negation'),
    ('notes/PREREG_ATC_BRAFI_RESISTANCE.md', 102, '94ebab2c', 'negation'),
    ('notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md', 3, '9b36cd92', 'negation'),
    ('notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md', 137, '04d02a19', 'negation'),
    ('notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md', 193, 'a31eb3b9', 'negation'),
    ('notes/PREREG_INPUT_SHIFT.md', 9, '6c298b65', 'claim_ok'),
    ('notes/PREREG_INPUT_SHIFT.md', 15, '6af6800b', 'claim_ok'),
    ('notes/PREREG_INPUT_SHIFT.md', 139, 'e0ed784b', 'claim_ok'),
    ('results/EXPLORATORY_atc_public_data/ANALYSIS.md', 3, 'c85769a3', 'negation'),
    ('results/EXPLORATORY_atc_public_data/ANALYSIS_FOLLOWUP.md', 3, 'a115ce78', 'negation'),
    ('results/EXPLORATORY_atc_public_data/ANALYSIS_FOLLOWUP.md', 187, '27eab4c9', 'negation'),
)
WARN_PATTERNS = {
    "ai_name": re.compile(r"(?i)\b(claude(?: code)?|anthropic|gemini|antigravity|chatgpt|openai|copilot|codex|co-authored-by)\b"),
    "overstatement": re.compile(r"(?i)\b(proves?|proven|wet-?lab|real-patient|causally|unstudied|genuinely novel|independent hospitals?)\b"),
}
TEXT_EXT = {".md", ".txt", ".py", ".json", ".csv", ".tsv", ".sh", ".ipynb", ".html", ".gmt", ".log", ".yml", ".yaml", ".sha256", ""}
LARGE = 50 * 1024 * 1024
MAX_FILE = 20 * 1000 * 1000


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fail(msg):
    print("ERROR:", msg, file=sys.stderr)
    sys.exit(2)


def check_out(out):
    out = Path(out).expanduser().resolve()
    try:
        out.relative_to(REPO)
        fail("--out must be outside the repository (%s)" % REPO)
    except ValueError:
        pass
    try:
        REPO.relative_to(out)
        fail("--out must not contain the repository")
    except ValueError:
        pass
    if out.exists():
        if not out.is_dir():
            fail("--out exists and is not a directory")
        if any(out.iterdir()):
            fail("--out is not empty; refusing to write into it")
    return out


def iter_text_lines(path):
    """Yield (member, lineno, line) for text-like content; None for unreadable binary."""
    low = path.name.lower()
    try:
        if low.endswith(".gz"):
            with gzip.open(path, "rt", errors="replace") as f:
                data = f.read(60_000_000)
            for i, l in enumerate(data.split("\n"), 1):
                yield path.name, i, l
        elif low.endswith(".zip"):
            with zipfile.ZipFile(path) as z:
                for n in z.namelist():
                    data = z.read(n).decode("utf-8", "replace")
                    for i, l in enumerate(data.split("\n"), 1):
                        yield n, i, l
        else:
            with open(path, "rb") as f:
                b = f.read()
            if b"\0" in b[:4096]:
                return
            for i, l in enumerate(b.decode("utf-8", "replace").split("\n"), 1):
                yield path.name, i, l
    except Exception as e:  # unreadable archives are reported by caller
        yield "ERR", 0, "unreadable: %s" % e


def check_tables():
    """Consistency of the embedded tables; stops the build on any contradiction."""
    al = set(ALLOWLIST)
    tp = [p for p, _ in THIRD_PARTY_FILES]
    if len(tp) != len(set(tp)):
        fail("THIRD_PARTY_FILES has duplicate paths")
    for p, k in THIRD_PARTY_FILES:
        if k not in RECIPES:
            fail("no recipe %s for %s" % (k, p))
        if p in al:
            fail("third-party file is also allowlisted: %s" % p)
        if p in OWNER_DECISION:
            fail("third-party file is also in OWNER_DECISION: %s" % p)
        if not (REPO / p).is_file():
            fail("third-party file missing from the source (cannot hash it): %s" % p)
    for p, _ in PINNED_THIRD_PARTY:
        if p not in al:
            fail("pinned exception is not allowlisted: %s" % p)
    for p, c in BORDERLINE_KEPT:
        if p not in al or c not in BORDERLINE_CATEGORIES:
            fail("borderline entry not allowlisted or unknown category: %s" % p)
    for p, old, new in REDACTIONS:
        if p not in al:
            fail("redaction target not allowlisted: %s" % p)
        if p in PINNED_BALANCE_FILES:
            fail("refusing to redact a hash-pinned file: %s" % p)
    for p in OWNER_DECISION:
        if p in al:
            fail("owner-decision path is also allowlisted: %s" % p)
    for p, why in EXCLUDED_BY_DECISION:
        if p in al or p in OWNER_DECISION:
            fail("excluded-by-decision path is also allowlisted or owner-decision: %s" % p)
        if not (REPO / p).is_file():
            fail("excluded-by-decision path not found in the source (stale entry): %s" % p)
    for p in DROP_BALANCE_PREREG + PINNED_BALANCE_FILES:
        if p not in al:
            fail("balance-prereg path is not allowlisted: %s" % p)
    for p, ln, h, why in BALANCE_EXEMPT:
        if p not in al or why not in ("pinned_balance_owner_decision", "cost_or_cap_not_balance"):
            fail("balance exemption for an unknown file or reason: %s:%s" % (p, ln))
        if (why == "pinned_balance_owner_decision") != (p in PINNED_BALANCE_FILES):
            fail("balance exemption reason does not match the file: %s:%s" % (p, ln))
    for p, ln, k in PATHID_EXEMPT:
        if p.split("!")[0] not in al or k not in PATHID_PATTERNS:
            fail("path/identifier exemption refers to an unknown file or type: %s:%s" % (p, ln))
    for p, ln, h, c in NOVELTY_REVIEWED:
        if c not in ("negation", "quote", "claim_ok"):
            fail("unknown novelty class for %s:%s" % (p, ln))


def iter_pins(out):
    """Yield (sums_file, sha256, relative path) for the frozen sums and the pre-registration companions in the output."""
    for sums in [out / "FROZEN_SHA256SUMS.txt"] + sorted((out / "notes").glob("*.sha256*")):
        if not sums.is_file():
            continue
        for l in sums.read_text(encoding="utf-8", errors="replace").split("\n"):
            m = re.match(r"^([0-9a-f]{64})\s+\*?(.+?)\s*$", l)
            if not m:
                continue
            h, rel = m.groups()
            if not (out / rel).is_file():
                m2 = re.match(r"^(.+?\.(?:md|txt|py|csv|json|ipynb|zip))\b", rel)
                if m2 and (out / m2.group(1)).is_file():
                    rel = m2.group(1)  # companion carries a free-text annotation after the file name
            yield sums.relative_to(out).as_posix(), h, rel


def apply_redactions(out):
    pinned = {rel for _, _, rel in iter_pins(out)}
    done = []
    for p, old, new in REDACTIONS:
        if p in pinned:
            fail("redaction target is hash-pinned: %s" % p)
        f = out / p
        t = f.read_text(encoding="utf-8")
        n = t.count(old)
        if n != 1:
            fail("redaction for %s: expected exactly 1 match, found %d" % (p, n))
        f.write_text(t.replace(old, new), encoding="utf-8")
        done.append(p)
    return done


def third_party_rows():
    rows = []
    for p, key in THIRD_PARTY_FILES:
        src = REPO / p
        ds, regen = RECIPES[key]
        # name a script that is not part of this export, for the reader
        if "not in the export" not in regen and any(s not in ALLOWLIST for s in re.findall(r"scripts/[A-Za-z0-9_]+\.py", regen)):
            regen = regen + " [script is in the source repository only, not in this export]"
        rows.append((p, sha256_file(src), src.stat().st_size, ds, regen))
    return sorted(rows)


def esc(s):
    return s.replace("|", "/")


def write_third_party(out, rows):
    L = []
    L.append("# Third-party data left out of this export\n")
    L.append("Decision of the owner, 2026-12-08: this export does not redistribute third-party tables or row-level extracts of third-party datasets. "
             "Each file below exists in the source project but was not copied. The table gives the original repository-relative path, the sha256 and the size of the "
             "source file, the dataset it comes from, and which script in the project regenerates it. `third_party_data.sha256` holds the same hashes in `sha256sum` format: "
             "after regenerating a file at its original path, `sha256sum -c third_party_data.sha256 --ignore-missing` checks it. A regenerated file need not be byte-identical "
             "if the provider has changed its files since; a mismatch is a reason to read the pre-registration, not proof of an error.\n")
    L.append("Where the table says \"no fetch script in the repository; obtain from the provider\", the project did not keep code that downloads or builds that file. "
             "Terms of use of the datasets have not been verified by the project; see `LICENSING.md`. No URL is given here unless an existing script in this export contains it.\n")
    L.append("Scripts marked \"not in this export\" exist in the source project but belong to earlier steps that are not exported.\n")
    L.append("## 1. Files not copied (%d)\n" % len(rows))
    L.append("| Original path | sha256 | Bytes | Source dataset | How to regenerate |")
    L.append("|---|---|---|---|---|")
    for p, h, n, ds, rg in rows:
        L.append("| `%s` | `%s` | %d | %s | %s |" % (p, h, n, esc(ds), esc(rg)))
    L.append("\n## 2. Kept in this export, borderline: computed statistics over third-party data (%d files)\n" % len(BORDERLINE_KEPT))
    L.append("These are results the project computed (statistics, ranks, counts, short lists), not copies of raw data. They are kept so the analyses can be read; "
             "the owner may still decide to drop any of them.\n")
    L.append("| Path | What it is |")
    L.append("|---|---|")
    for p, c in sorted(BORDERLINE_KEPT):
        L.append("| `%s` | %s |" % (p, BORDERLINE_CATEGORIES[c]))
    L.append("\n## 3. Hash-pinned files kept verbatim although they derive from third-party data\n")
    L.append("| Path | Why it stays |")
    L.append("|---|---|")
    for p, why in PINNED_THIRD_PARTY:
        L.append("| `%s` | %s |" % (p, why))
    L.append("\n## 4. Model outputs\n")
    L.append("The raw generations of the model under test (`raw/cellgemma_raw_outputs.csv` and the tier-A and rest-of-GDSC2 equivalents) are project-generated and are kept. "
             "They hold the generated gene lists and run metadata only; the model inputs (the cell sentences) are not embedded in them.\n")
    (out / "THIRD_PARTY_DATA.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    (out / "third_party_data.sha256").write_text("".join("%s  %s\n" % (h, p) for p, h, n, ds, rg in rows), encoding="utf-8")


def write_provenance(out, nrows, drop_balance=False):
    L = []
    L.append("# Data provenance (short)\n")
    L.append("This note lists the public datasets that the pre-registrations name, with the version or identifier recorded there. It is generated from the same table as "
             "`THIRD_PARTY_DATA.md`. It makes no claim beyond what the pre-registrations record, and it does not state licence terms (they have not been verified; see `LICENSING.md`).\n")
    L.append("| Dataset | Version or identifier as recorded | Recorded in | Used for |")
    L.append("|---|---|---|---|")
    for n, v, r, u in DATASETS:
        L.append("| %s | %s | %s | %s |" % (esc(n), esc(v), esc(r), esc(u)))
    L.append("\n## What is and is not redistributed here\n")
    L.append("- **Not redistributed:** raw third-party datasets, derived tables that are copies or row-level extracts of them, and model weights. "
             "The %d files left out of this export are listed in `THIRD_PARTY_DATA.md` with their sha256, source dataset and the script that regenerates them." % nrows)
    L.append("- **Redistributed:** project-written code, pre-registrations with their hash files, write-ups, and result tables computed by the project "
             "(statistics, ranks, counts, short lists). Section 2 of `THIRD_PARTY_DATA.md` marks the borderline ones that are computed statistics over third-party data.")
    L.append("- **Also redistributed:** the raw generations of the model under test, which are project-generated.")
    L.append("- **Kept verbatim because their hashes are pinned:** `data/genesets/preregistered_genesets_frozen.json` (gene sets taken from MSigDB) and `run_bundle.zip` "
             "(model inputs derived from DepMap 26Q3 expression).")
    if drop_balance:
        L.append("- **Not included, by the owner's choice:** `notes/PREREG_INPUT_SHIFT_LAW.md` and `notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md` "
                 "(and their hash companions), although the table above names the first as a record.")
    L.append("\nThe original provenance note of the source project is not exported: the corrections register lists it among the files with overstated wording. "
             "This note replaces it.\n")
    (out / "DATA_PROVENANCE.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def make_readme(redacted, drop_balance=False):
    items = "\n".join("- `%s`" % p for p in sorted(set(redacted)))
    needs = "\n".join("- " + x for x in README_NEEDS_DATA)
    if drop_balance:
        quirk = ("Two pre-registration files that show a prepaid balance (`notes/PREREG_INPUT_SHIFT_LAW.md` and "
                 "`notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md`) and their hash companions are not included, by the owner's choice; "
                 "other files that cite them point to files that are not here.")
        pinned = ("The two hash-pinned pre-registration files that show a prepaid balance are not included, together with their hash companions "
                  "(owner's choice).")
    else:
        quirk = ("Note: the companion for `PREREG_INPUT_SHIFT_LAW` carries a free-text annotation after the file name, so `sha256sum -c` "
                 "cannot open it as written; compare its hash by hand.")
        pinned = ("Two hash-pinned files (`notes/PREREG_INPUT_SHIFT_LAW.md` and `notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md`) still show a "
                  "prepaid balance verbatim, so that their hashes verify.")
    return (README_TEXT.replace("@@REDACTED@@", items).replace("@@NEEDS_DATA@@", needs)
            .replace("@@LAW_QUIRK@@", quirk).replace("@@PINNED_BAL@@", pinned))


def screen(out, tp_paths):
    fails, warns, unscanned = [], {}, []
    cm = out / "notes" / "CORRECTIONS.md"
    parsed_corr = set()
    if cm.exists():
        inloc = False
        for l in cm.read_text(encoding="utf-8", errors="replace").split("\n"):
            if l.startswith("- **Locations"):
                inloc = True
                continue
            if l.startswith("- **"):
                inloc = False
            if inloc:
                m = re.match(r"  - `([^`]+)`", l)
                if m and "*" not in m.group(1):
                    parsed_corr.add(m.group(1))
    corr_all = set(CORRECTIONS_LISTED) | parsed_corr
    files = sorted(p for p in out.rglob("*") if p.is_file())
    for p in files:
        rel = p.relative_to(out).as_posix()
        if rel in corr_all:
            fails.append(("corrections_listed_path", rel, 0))
        if rel in tp_paths:
            fails.append(("third_party_file_present", rel, 0))
        if rel.startswith("data/") and rel != "data/genesets/preregistered_genesets_frozen.json":
            fails.append(("data_dir_file", rel, 0))
        with open(p, "rb") as f:
            head = f.read(5)
        if rel.lower().endswith(".pdf") or head == b"%PDF-":
            fails.append(("pdf_file", rel, 0))
        if p.stat().st_size > MAX_FILE:
            fails.append(("file_over_20MB", rel, 0))
        textlike = p.suffix.lower() in TEXT_EXT or p.name.lower().endswith((".gz", ".zip"))
        if textlike:
            for member, ln, line in iter_text_lines(p):
                if member == "ERR":
                    unscanned.append(rel)
                    continue
                if len(line) > 50000:
                    line = line[:50000]
                for k, rx in PATTERNS.items():
                    if rx.search(line):
                        fails.append((k, rel if member == p.name else "%s!%s" % (rel, member), ln))
                for k, rx in WARN_PATTERNS.items():
                    if rx.search(line):
                        warns.setdefault(k, []).append((rel, ln))
        else:
            data = p.read_bytes()
            hit = False
            for k, rx in BYTE_PATTERNS.items():
                if rx.search(data):
                    fails.append((k, rel, 0))
                    hit = True
            if not hit:
                unscanned.append(rel + " (binary, byte-level scan only)")
    # dangling relative references in Markdown (warning only); THIRD_PARTY_DATA.md names missing files on purpose
    ref = re.compile(r"`((?:notes|results|scripts|data|tests|runpod|modal|notebooks|run_bundle)/[A-Za-z0-9_./\-]+\.[A-Za-z0-9]+)`")
    dangling = {}
    for p in files:
        if p.suffix.lower() == ".md" and p.name != "THIRD_PARTY_DATA.md":
            for i, l in enumerate(p.read_text(encoding="utf-8", errors="replace").split("\n"), 1):
                for m in ref.finditer(l):
                    t = m.group(1)
                    if "*" not in t and not (out / t).exists():
                        dangling.setdefault(p.relative_to(out).as_posix(), set()).add(t)
    return fails, warns, unscanned, dangling


def line_hash(line):
    return hashlib.sha256(line.strip().encode("utf-8", "replace")).hexdigest()[:8]


def is_bytecode(rel):
    parts = rel.replace("\\", "/").split("/")
    return "__pycache__" in parts or rel.lower().endswith((".pyc", ".pyo"))


def purge_bytecode(out):
    """Remove __pycache__ directories and *.pyc/*.pyo files from the output (they can appear if a source script was imported)."""
    n = 0
    for p in sorted(out.rglob("*"), key=lambda x: -len(x.parts)):
        rel = p.relative_to(out).as_posix()
        if p.is_file() and is_bytecode(rel):
            p.unlink()
            n += 1
        elif p.is_dir() and p.name == "__pycache__":
            shutil.rmtree(p, ignore_errors=True)
    return n


def members_lines(path):
    """{member: [lines]} for a text-like file (members of gz/zip archives separately); {} when unreadable or binary."""
    d = {}
    for member, ln, line in iter_text_lines(path):
        if member == "ERR":
            return {}
        d.setdefault(member, []).append(line)
    return d


def new_screens(out):
    """Path/identifier, money-near-balance and novelty-wording screens over the output. Values are never returned, only locations.
    Returns (pathid, balance, novelty): lists of (type, rel, line, line_hash) with rel = 'file' or 'file!member'."""
    pathid, balance, novelty = [], [], []
    for p in sorted(x for x in out.rglob("*") if x.is_file()):
        rel = p.relative_to(out).as_posix()
        textlike = p.suffix.lower() in TEXT_EXT or p.name.lower().endswith((".gz", ".zip"))
        if not textlike:
            continue
        for member, lines in members_lines(p).items():
            r = rel if member == p.name else "%s!%s" % (rel, member)
            money_lines = set()
            kw_lines = set()
            for i, line in enumerate(lines, 1):
                line = line[:50000]
                for k, rx in PATHID_PATTERNS.items():
                    if rx.search(line):
                        pathid.append((k, r, i, line_hash(line)))
                if MONEY.search(line):
                    money_lines.add(i)
                if BALANCE_WORD.search(line):
                    kw_lines.add(i)
                if rel.lower().endswith(NOVELTY_EXT) and NOVELTY_PATTERN.search(line):
                    novelty.append(("novelty_wording", r, i, line_hash(line)))
            for i in sorted(money_lines):
                if any((j in kw_lines) for j in range(i - 2, i + 3)):
                    balance.append(("money_near_balance", r, i, line_hash(lines[i - 1])))
    pathid = [h for h in pathid if (h[1], h[2], h[0]) not in set(PATHID_EXEMPT)]
    bex = {(p, ln, h) for p, ln, h, _ in BALANCE_EXEMPT}
    balance = [h for h in balance if (h[1], h[2], h[3]) not in bex]
    return pathid, balance, novelty


def verify_hashes(out):
    """Check the frozen sums and the pre-registration companions inside the output. Returns (ok, bad, unverifiable)."""
    ok, bad, unver = 0, [], []
    for src, h, rel in iter_pins(out):
        p = out / rel
        if p.is_file() and sha256_file(p) == h:
            ok += 1
        elif p.is_file():
            bad.append((src, rel))
        else:
            unver.append((src, rel))
    return ok, bad, unver


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="empty or new directory OUTSIDE the repository")
    ap.add_argument("--drop-balance-prereg", action="store_true",
                    help="owner option (b): omit the two hash-pinned pre-registrations that show a prepaid balance and their .sha256.txt companions")
    ap.add_argument("--report-only-screens", action="store_true",
                    help="print the path/identifier, balance and novelty screen hits (file:line and type) without failing on them")
    a = ap.parse_args()
    out = check_out(a.out)
    missing = [p for p in ALLOWLIST if not (REPO / p).is_file()]
    if missing:
        fail("allowlisted files missing from the source: %s" % missing[:5])
    dup = len(ALLOWLIST) - len(set(ALLOWLIST))
    if dup:
        fail("allowlist has %d duplicate entries" % dup)
    for p in ALLOWLIST:
        if p in CORRECTIONS_LISTED or p.lower().endswith(".pdf"):
            fail("allowlist contains a forbidden path: %s" % p)
        if p in GENERATED:
            fail("allowlist contains a generated file name: %s" % p)
    check_tables()
    skipped_bytecode = [p for p in ALLOWLIST if is_bytecode(p)]
    dropped = list(DROP_BALANCE_PREREG) if a.drop_balance_prereg else []
    copy_list = [p for p in ALLOWLIST if p not in skipped_bytecode and p not in dropped]
    out.mkdir(parents=True, exist_ok=True)
    total = 0
    for p in copy_list:
        dst = out / p
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / p, dst)
        if sha256_file(REPO / p) != sha256_file(dst):
            fail("copy verification failed for %s" % p)
        total += dst.stat().st_size
    purged = purge_bytecode(out)
    redacted = apply_redactions(out)
    rows = third_party_rows()
    write_third_party(out, rows)
    write_provenance(out, len(rows), a.drop_balance_prereg)
    (out / "README.md").write_text(make_readme([p for p, _, _ in REDACTIONS], a.drop_balance_prereg), encoding="utf-8")
    lines = []
    for p in sorted(x for x in out.rglob("*") if x.is_file() and x.name != "MANIFEST.sha256"):
        lines.append("%s  %s" % (sha256_file(p), p.relative_to(out).as_posix()))
    (out / "MANIFEST.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")

    tp_paths = {p for p, _ in THIRD_PARTY_FILES}
    fails, warns, unscanned, dangling = screen(out, tp_paths)
    for p in sorted(x for x in out.rglob("*") if x.is_file()):
        if is_bytecode(p.relative_to(out).as_posix()):
            fails.append(("bytecode_file", p.relative_to(out).as_posix(), 0))
    pathid, balhits, novhits = new_screens(out)
    reviewed = {(f, l, h): c for f, l, h, c in NOVELTY_REVIEWED}
    nov_unreviewed = [h for h in novhits if (h[1], h[2], h[3]) not in reviewed]
    nov_stale = [k for k in reviewed if k not in {(h[1], h[2], h[3]) for h in novhits}]
    ok, bad, unver = verify_hashes(out)
    allf = [x for x in out.rglob("*") if x.is_file()]
    print("mode                : %s" % ("OPTION (b): --drop-balance-prereg, %d files left out" % len(dropped) if a.drop_balance_prereg
                                       else "option (a, default): the two pinned balance pre-registrations are kept verbatim"))
    print("copied files        : %d allowlisted + %d generated (%s)" % (len(copy_list), len(GENERATED), ", ".join(GENERATED)))
    print("excluded by decision: %d (%s)" % (len(EXCLUDED_BY_DECISION), ", ".join(p for p, _ in EXCLUDED_BY_DECISION)))
    print("bytecode            : %d allowlisted bytecode paths skipped, %d files/dirs purged from the output" % (len(skipped_bytecode), purged))
    print("files in output     : %d, %.1f MB" % (len(allf), sum(x.stat().st_size for x in allf) / 1e6))
    print("largest file        : %.1f MB" % (max(x.stat().st_size for x in allf) / 1e6))
    print("left out (third party, listed in THIRD_PARTY_DATA.md): %d files, %.1f MB" % (len(rows), sum(r[2] for r in rows) / 1e6))
    print("not copied (owner)  : %d paths listed in OWNER_DECISION (no decision yet)" % len(OWNER_DECISION))
    print("borderline kept     : %d files (computed statistics over third-party data)" % len(BORDERLINE_KEPT))
    print("redactions applied  : %d exact-match rules in %d files" % (len(redacted), len(set(redacted))))
    print("hash checks         : %d ok, %d mismatched, %d unverifiable" % (ok, len(bad), len(unver)))
    for s, r in bad:
        print("  MISMATCH", s, r)
    for s, r in unver:
        print("  UNVERIFIABLE", s, r)
    print("unscanned/partial   : %d" % len(unscanned))
    for k, v in sorted(warns.items()):
        print("WARN %-16s: %d lines in %d files" % (k, len(v), len({x[0] for x in v})))
    pinned_bal = [p for p in PINNED_BALANCE_FILES if (out / p).is_file()]
    print("EXEMPT balances     : %d hash-pinned files keep a balance figure verbatim, %d exempt lines (%s)"
          % (len(pinned_bal), len([e for e in BALANCE_EXEMPT if e[0] in pinned_bal]), ", ".join(pinned_bal) or "none"))
    print("EXEMPT cost/cap     : %d reviewed lines (budget caps and run costs, not balances)" % len([e for e in BALANCE_EXEMPT if e[3] == "cost_or_cap_not_balance"]))
    print("EXEMPT path/id      : %d explicit file:line:type exemptions" % len(PATHID_EXEMPT))
    nclass = {}
    for h in novhits:
        c = reviewed.get((h[1], h[2], h[3]), "UNREVIEWED")
        nclass[c] = nclass.get(c, 0) + 1
    print("novelty wording     : %d hits in Markdown/text; reviewed %s; unreviewed %d; stale review entries %d"
          % (len(novhits), ", ".join("%s=%d" % kv for kv in sorted(nclass.items()) if kv[0] != "UNREVIEWED") or "none", len(nov_unreviewed), len(nov_stale)))
    if a.report_only_screens:
        for k, f, ln, h in pathid + balhits + novhits:
            print("  REPORT %-20s %s:%s  [line-hash %s]" % (k, f, ln, h))
    else:
        for k, f, ln, h in pathid + balhits:
            fails.append((k, f, ln))
        for k, f, ln, h in nov_unreviewed:
            fails.append(("novelty_unreviewed", f, ln))
    print("WARN dangling refs  : %d references in %d markdown files" % (sum(len(v) for v in dangling.values()), len(dangling)))
    if bad:
        fails.append(("hash_mismatch", ";".join(r for _, r in bad), 0))
    if OWNER_PLACEHOLDER in (out / "README.md").read_text(encoding="utf-8"):
        print("OPEN PLACEHOLDER    : README.md still contains %s (Authorship and assistance); the owner must fill it in before publishing" % OWNER_PLACEHOLDER)
    if fails:
        print("\nSCREEN FAILED (%d hits). Values are never printed:" % len(fails))
        for k, f, ln in fails[:200]:
            print("  FAIL %-24s %s:%s" % (k, f, ln))
        sys.exit(1)
    print("\nSCREEN PASSED: no email-like string, secret-like pattern, phone number, PDF, corrections-listed path, file over 20 MB, "
          "listed third-party file or data/ file in the output.")
    print("Output:", out)


if __name__ == "__main__":
    main()
