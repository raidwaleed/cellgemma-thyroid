#!/usr/bin/env python3
"""Assemble a CLEAN export of the pre-registered work (EXPLORATORY project, public data only).

Usage:  python3 scripts/build_clean_repo.py --out /path/outside/the/repo

* Copies ONLY the files in ALLOWLIST (explicit paths, no globs) from the repo that holds this script.
* Writes a drafted README.md and MANIFEST.sha256 (sha256 of every file in the output).
* Re-screens the OUTPUT and exits non-zero on: any email-like string, secret-like pattern,
  labelled phone number, PDF file, or any path named in the corrections register.
* Warns (does not fail) on: AI-assistant names in prose, overstatement words, dangling relative
  references, files above 50 MB, unverifiable hash companions.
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
    'data/genesets/h.all.v2026.1.Hs.symbols.gmt',
    'data/genesets/preregistered_genesets_frozen.json',
    'drug_panel.csv',
    'modal/cellgemma_core.py',
    'notebooks/cellgemma_kaggle_bf16.ipynb',
    'notebooks/cellgemma_kaggle_main_tierA.ipynb',
    'notebooks/run_cellgemma.py',
    'notes/CORRECTIONS.md',
    'notes/DESIGN_INPUT_SHIFT_LAW.md',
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
    'results/EXPLORATORY_atc_dependencies/design_inputs/thyroid_lines_with_crispr_and_drivers.csv',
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
    'results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_drug_target_table.csv',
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
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_line_coding_variants_passports.csv',
    'results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_line_genotype_flags.csv',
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
    'results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_tahoe_dabrafenib_0p5_5uM_DE.parquet',
    'results/EXPLORATORY_heldout_mixseq/baselines/EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet',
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
    'results/EXPLORATORY_heldout_mixseq/run_inputs/mixseq_profiles.json',
    'results/EXPLORATORY_heldout_mixseq/run_inputs/slot_grid.csv',
    'results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet',
    'results/EXPLORATORY_heldout_mixseq/truth/EXPLORATORY_tahoe_matched_lines_3drugs_3doses.parquet',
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
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_tahoe_trametinib_0p05uM_DE.parquet',
    'results/EXPLORATORY_heldout_mixseq_followup/baselines/EXPLORATORY_token_cap_check.json',
    'results/EXPLORATORY_heldout_mixseq_followup/crossover_pool_barcodes.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/download_manifest.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/posthoc/posthoc_output_overlap_per_line.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/posthoc/posthoc_summary.json',
    'results/EXPLORATORY_heldout_mixseq_followup/raw/cellgemma_raw_outputs.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/raw/runner.log',
    'results/EXPLORATORY_heldout_mixseq_followup/raw/runner_state.json',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/MANIFEST.json',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/crossover_line_table.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/followup_drugs.csv',
    'results/EXPLORATORY_heldout_mixseq_followup/run_inputs/followup_profiles.json',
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
    'results/EXPLORATORY_input_shift/inputs/arm_D_profile.json',
    'results/EXPLORATORY_input_shift/inputs/arm_M_profile.json',
    'results/EXPLORATORY_input_shift/inputs/arm_T_profiles.json',
    'results/EXPLORATORY_input_shift/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift/inputs/inputs_manifest.json',
    'results/EXPLORATORY_input_shift/run_state.json',
    'results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet',
    'results/EXPLORATORY_input_shift/truth/truth_manifest.json',
    'results/EXPLORATORY_input_shift_law/ANALYSIS.md',
    'results/EXPLORATORY_input_shift_law/addendumA/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift_law/addendumA/inputs/law_inputs_manifest.json',
    'results/EXPLORATORY_input_shift_law/addendumA/inputs/law_profiles.json',
    'results/EXPLORATORY_input_shift_law/analysis/EXPLORATORY_law_per_drug_metrics.csv',
    'results/EXPLORATORY_input_shift_law/analysis/EXPLORATORY_law_summary.json',
    'results/EXPLORATORY_input_shift_law/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift_law/inputs/law_inputs_manifest.json',
    'results/EXPLORATORY_input_shift_law/inputs/law_profiles.json',
    'results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.json',
    'results/EXPLORATORY_input_shift_law/line2/A549_recipe_validation.per_cell.csv',
    'results/EXPLORATORY_input_shift_law/line2/PHASE0_REPORT.md',
    'results/EXPLORATORY_input_shift_law/line2/inputs/drugs_24.csv',
    'results/EXPLORATORY_input_shift_law/line2/inputs/law_inputs_manifest.json',
    'results/EXPLORATORY_input_shift_law/line2/inputs/law_profiles.json',
    'results/EXPLORATORY_input_shift_law/line2/truth/EXPLORATORY_tahoe_HT29_5uM_24drugs.parquet',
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
    'results/EXPLORATORY_input_shift_law/run2_inputs/law_profiles.json',
    'results/full142_combined/score_stdout.txt',
    'results/full142_combined/scores_per_condition.csv',
    'results/full142_combined/scores_per_generation.csv',
    'results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv',
    'results/rest_gdsc2_runpod/merge_report.json',
    'results/step4_full142/ANALYSIS.md',
    'results/step4_full142/EXPLORATORY_drug_class_gap.csv',
    'results/step4_full142/EXPLORATORY_drug_level_meanS1_vs_meanAUC.png',
    'results/step4_full142/bar_rho_per_line_CI.png',
    'results/step4_full142/gdsc1_drugs_descriptive.csv',
    'results/step4_full142/scatter_S1_vs_AUC_per_line.png',
    'results/step4_full142/secondary1_per_drug_rho.csv',
    'results/step4_full142/step4_long_line_x_drug.csv',
    'results/step4_full142/step4_results_per_line.csv',
    'results/step4_full142/step4_results_tests.csv',
    'results/step4_full142/step4_stdout.txt',
    'results/step4_full142/step4_summary.json',
    'results/step4_full142/step5_F1_top10_per_line_direction.csv',
    'results/step4_full142/step5_F2_drug_counts.csv',
    'results/step4_full142/step5_F3_line_specific.csv',
    'results/testB_B0/B0_FEASIBILITY.md',
    'results/testB_B0/tahoe_matched_gdsc2_panel_drugs.csv',
    'results/tierA_runpod/cellgemma_raw_outputs.csv',
    'results/tierA_runpod/merge_report.json',
    'run_bundle.zip',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-000058_ML-1.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-000174_CAL-62.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-000191_BHT-101.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-000716_TT2609-C02.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-000903_FTC-133.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001306_8305C.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001307_8505C.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001321_TT.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001350_HTC-C3.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001384_RO82-W-1.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001443_ASH-3.json',
    'run_bundle/cellgemma_inputs_tahoe_scale/ACH-001528_IHH-4.json',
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

# Present in the source but deliberately NOT copied; the owner must decide (see the manifest). Reported only.
OWNER_DECISION = (
    'data/panel/DRUG_PANEL_README.md',
    'data/panel/candidate_smiles_resolution.csv',
    'data/panel/candidates_annotated.csv',
    'data/panel/candidates_blinded.csv',
    'data/panel/gdsc_thyroid13_curve_counts_blinded.csv',
    'data/panel/pubchem_cache.json',
    'data/processed/README.txt',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-000058_ML-1.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-000174_CAL-62.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-000191_BHT-101.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-000716_TT2609-C02.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-000903_FTC-133.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001306_8305C.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001307_8505C.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001321_TT.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001350_HTC-C3.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001384_RO82-W-1.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001443_ASH-3.json',
    'data/processed/cellgemma_inputs_tahoe_scale/ACH-001528_IHH-4.json',
    'data/processed/cellgemma_inputs_tahoe_scale/_summary.csv',
    'data/processed/cellgemma_source_26q3/ACH-000058_ML-1_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-000174_CAL-62_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-000191_BHT-101_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-000456_B-CPAP_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-000716_TT2609-C02_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-000897_FTC-238_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-000903_FTC-133_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001306_8305C_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001307_8505C_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001321_TT_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001350_HTC-C3_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001356_MB-1_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001384_RO82-W-1_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001443_ASH-3_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001501_FTC-236_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-001528_IHH-4_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-002041_HOTHC_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-002440_CCLF_THYR_0008_T_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-003468_CCLF_THYR_0003_T_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-003469_CCLF_THYR_0004_T_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-003470_CCLF_THYR_0005_T_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-003471_CCLF_THYR_0006_T_source.txt',
    'data/processed/cellgemma_source_26q3/ACH-003472_CCLF_THYR_0009_T_source.txt',
    'data/processed/depmap_26q3_model_oncotree_lineage_thyroid.csv',
    'data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv',
    'data/processed/depmap_26q3_thyroid_expression_profile_manifest.csv',
    'data/processed/depmap_26q3_thyroid_gdsc_overlap.csv',
    'data/processed/gdsc85_panel_maxconc_vs_5uM.csv',
    'data/processed/gdsc85_thyroid13_panel158_AUC_wide.csv',
    'data/processed/gdsc85_thyroid13_panel158_LN_IC50_wide.csv',
    'data/processed/gdsc85_thyroid13_panel158_build_summary.json',
    'data/processed/gdsc85_thyroid13_panel158_coverage_gaps.csv',
    'data/processed/gdsc85_thyroid13_panel158_high_rmse_ge0.2.csv',
    'data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv',
    'data/processed/gdsc85_thyroid13_panel_unassigned_cross_dataset_curves.csv',
    'notes/DATA_PROVENANCE.md',
    'notes/EXPLORATORY_GPNMB_AUDIT.md',
    'notes/GDSC_SENSITIVITY_TABLE.md',
    'notes/LITERATURE.md',
    'results/EXPLORATORY_a549_s1_viability/ANALYSIS.md',
    'results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_per_generation_s1.csv',
    'results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_summary.json',
    'results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_vs_gdsc2_24drugs.csv',
    'results/EXPLORATORY_atc_genotype_dependencies/design_inputs/patient_level_calls.csv',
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
    'results/EXPLORATORY_heldout_mixseq/line_features_figshare.csv',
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
    'results/step4_comparison/gdsc1_drugs_descriptive.csv',
    'results/step4_comparison/scatter_S1_vs_AUC_per_line.png',
    'results/step4_comparison/secondary1_per_drug_rho.csv',
    'results/step4_comparison/step4_long_line_x_drug.csv',
    'results/step4_comparison/step4_results_per_line.csv',
    'results/step4_comparison/step4_results_tests.csv',
    'results/step4_comparison/step4_stdout.txt',
    'results/step4_comparison/step4_summary.json',
    'results/step4_comparison/step5_F1_top10_per_line_direction.csv',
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

README_TEXT = '# cellgemma-thyroid (clean export)\n\n**Status: EXPLORATORY. Public data and public model outputs only. No wet-lab work was done and no wet-lab validation exists. Nothing here is medical advice.**\n\nThis repository holds the pre-registered analyses of one computational project, with the analysis rules, their SHA-256 hashes, the code that ran them, and the result tables.\n\n## What is in here\n- An outside test of a published model (`google/cellgemma-e4b`): the original thyroid drug-sensitivity benchmark (frozen files), a held-out check on MIX-Seq cell lines, a follow-up on input platform and prompt dose, and two earlier input-shift tests on a lung line.\n- Six analyses of public data on anaplastic thyroid cancer (cell-line dependencies, patient expression, drug sensitivity, an RNAi cross-check, BRAF-inhibitor resistance, genotype-context dependencies).\n- Start with `SUMMARY.md` (five-minute summary, outcomes including nulls) and `notes/CORRECTIONS.md` (corrections register; read it with the original files).\n\n## What is not in here\nRaw third-party datasets (DepMap, GDSC, PRISM, GEO, cBioPortal and others) and model weights are not redistributed; scripts fetch them from the providers. Earlier studies whose wording is overstated (listed in `notes/CORRECTIONS.md`) are left out of this repository. Paths named in the corrections register may therefore not exist here.\n\n## Check the record\n```bash\nsha256sum -c MANIFEST.sha256          # every file in this export\nsha256sum -c FROZEN_SHA256SUMS.txt    # files frozen by the first pre-registration\nsha256sum -c notes/PREREG_ATC_DEPENDENCIES.sha256.txt   # one per pre-registration\n```\nEach `notes/PREREG_*.sha256.txt` pins one pre-registration file. Note: the companion for `PREREG_INPUT_SHIFT_LAW` carries a free-text annotation after the file name, so `sha256sum -c` cannot open it as written; compare its hash by hand.\n\n## Self-tests (CPU, no network)\nAnalysis scripts offer `--selftest`; see `scripts/`. Tests: `pytest tests/` (needs the packages in `requirements.txt`; some tests need `torch` and `transformers`).\n\n## Limits\nSmall samples (7 anaplastic thyroid cancer lines in CRISPR screens), cell lines are not patients, tests across tracks are not independent or corrected jointly, and a Study-1-style score is not an effect size. No claim of novelty is made; searches for prior work were limited and are described in the prior-art notes.\n\n## Licence\nCode: MIT (`LICENSE`). Text, tables and figures made by the project: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Third-party data and model weights keep their own terms; see `LICENSING.md`.\n\n## Authorship and assistance\n[owner to complete: author line, contact, and any disclosure of assistance used in producing code and text]\n'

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
WARN_PATTERNS = {
    "ai_name": re.compile(r"(?i)\b(claude(?: code)?|anthropic|gemini|antigravity|chatgpt|openai|copilot|codex|co-authored-by)\b"),
    "compute_balance": re.compile(r"(?i)\bbalance\b[^\n]{0,12}\d+\.\d{2,}"),
    "overstatement": re.compile(r"(?i)\b(proves?|proven|wet-?lab|real-patient|causally|unstudied|genuinely novel|independent hospitals?)\b"),
}
TEXT_EXT = {".md", ".txt", ".py", ".json", ".csv", ".tsv", ".sh", ".ipynb", ".html", ".gmt", ".log", ".yml", ".yaml", ".sha256", ""}
LARGE = 50 * 1024 * 1024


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


def screen(out):
    fails, warns, unscanned = [], {}, []
    parsed_corr = set()
    cm = out / "notes" / "CORRECTIONS.md"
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
        with open(p, "rb") as f:
            head = f.read(5)
        if rel.lower().endswith(".pdf") or head == b"%PDF-":
            fails.append(("pdf_file", rel, 0))
        if p.stat().st_size > LARGE:
            warns.setdefault("file_over_50MB", []).append((rel, 0))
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
    # dangling relative references in Markdown (warning only)
    ref = re.compile(r"`((?:notes|results|scripts|data|tests|runpod|modal|notebooks|run_bundle)/[A-Za-z0-9_./\-]+\.[A-Za-z0-9]+)`")
    dangling = {}
    for p in files:
        if p.suffix.lower() == ".md":
            for i, l in enumerate(p.read_text(encoding="utf-8", errors="replace").split("\n"), 1):
                for m in ref.finditer(l):
                    t = m.group(1)
                    if "*" not in t and not (out / t).exists():
                        dangling.setdefault(p.relative_to(out).as_posix(), set()).add(t)
    return fails, warns, unscanned, dangling


def verify_hashes(out):
    """Check the frozen sums and the pre-registration companions inside the output. Returns (ok, bad, unverifiable)."""
    ok, bad, unver = 0, [], []
    def chk(h, rel, src):
        nonlocal ok
        p = out / rel
        if p.is_file() and sha256_file(p) == h:
            ok += 1
        elif p.is_file():
            bad.append((src, rel))
        else:
            unver.append((src, rel))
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
            chk(h, rel, sums.relative_to(out).as_posix())
    return ok, bad, unver


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="empty or new directory OUTSIDE the repository")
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
    out.mkdir(parents=True, exist_ok=True)
    total = 0
    for p in ALLOWLIST:
        dst = out / p
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / p, dst)
        if sha256_file(REPO / p) != sha256_file(dst):
            fail("copy verification failed for %s" % p)
        total += dst.stat().st_size
    (out / "README.md").write_text(README_TEXT, encoding="utf-8")
    lines = []
    for p in sorted(x for x in out.rglob("*") if x.is_file()):
        lines.append("%s  %s" % (sha256_file(p), p.relative_to(out).as_posix()))
    (out / "MANIFEST.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")

    fails, warns, unscanned, dangling = screen(out)
    ok, bad, unver = verify_hashes(out)
    print("copied files        : %d (+ README.md, MANIFEST.sha256)" % len(ALLOWLIST))
    print("bytes copied        : %.1f MB" % (total / 1e6))
    print("not copied (owner)  : %d paths listed in OWNER_DECISION" % len(OWNER_DECISION))
    print("hash checks         : %d ok, %d mismatched, %d unverifiable" % (ok, len(bad), len(unver)))
    for s, r in bad:
        print("  MISMATCH", s, r)
    for s, r in unver:
        print("  UNVERIFIABLE", s, r)
    print("unscanned/partial   : %d" % len(unscanned))
    for k, v in sorted(warns.items()):
        print("WARN %-16s: %d lines in %d files" % (k, len(v), len({x[0] for x in v})))
    print("WARN dangling refs  : %d references in %d markdown files" % (sum(len(v) for v in dangling.values()), len(dangling)))
    if bad:
        fails.append(("hash_mismatch", ";".join(r for _, r in bad), 0))
    if fails:
        print("\nSCREEN FAILED (%d hits). Values are never printed:" % len(fails))
        for k, f, ln in fails[:200]:
            print("  FAIL %-22s %s:%s" % (k, f, ln))
        sys.exit(1)
    print("\nSCREEN PASSED: no email-like string, secret-like pattern, phone number, PDF or corrections-listed path in the output.")
    print("Output:", out)


if __name__ == "__main__":
    main()
