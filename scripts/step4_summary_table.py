#!/usr/bin/env python3
"""Flatten results/step4_comparison/step4_summary.json into step4_results_tests.csv (one row per test/estimate)."""
import json, csv
from pathlib import Path
import os
O = Path(os.environ.get("STEP4_OUT", Path(__file__).resolve().parent.parent / "results/step4_comparison")); R = json.load(open(O / "step4_summary.json"))
rows = [
 ("PRIMARY (confirmatory)", "mean per-line Spearman S1 vs GDSC2 AUC (T)", R["primary"]["T_obs"], R["primary"]["p_one_sided"], "", f"{R['primary']['n_lines_rho_negative']}/13 lines rho<0; H1 supported={R['primary']['support_H1']}"),
 ("Baseline B1", "mean per-line Spearman B1 (non-thyroid mean AUC) vs AUC", R["baseline_B1"]["mean_rho_B1_AUC"], "", "", "descriptive"),
 ("Baseline B1", "mean per-line partial Spearman S1 vs AUC | B1", R["baseline_B1"]["mean_partial_S1_AUC_given_B1"], "", "", "descriptive"),
 ("Secondary 1 (exploratory)", "median per-drug rho across lines (line-centred)", R["secondary1"]["median_rho_d"], R["secondary1"]["p_one_sided"], R["holm_adjusted_exploratory"]["secondary1"], f"{R['secondary1']['n_drugs']} drugs"),
 ("Secondary 2 (exploratory)", "T with S1_alt (Whitfield proliferation)", R["secondary2"]["S1_alt"]["T_obs"], R["secondary2"]["S1_alt"]["p_one_sided"], R["holm_adjusted_exploratory"]["secondary2_S1_alt"], f"{R['secondary2']['S1_alt']['n_lines_neg']}/13 lines rho<0"),
 ("Secondary 2 (exploratory)", "T with S_len (list length)", R["secondary2"]["S_len"]["T_obs"], R["secondary2"]["S_len"]["p_one_sided"], R["holm_adjusted_exploratory"]["secondary2_S_len"], f"{R['secondary2']['S_len']['n_lines_neg']}/13 lines rho<0"),
 ("Robustness (descriptive)", "T with LN_IC50", R["robustness_descriptive"]["LN_IC50"], "", "", ""),
 ("Robustness (descriptive)", "T, drugs with GDSC max conc >= 5 uM on all lines", R["robustness_descriptive"]["maxconc_ge5uM"]["mean_rho"], "", "", f"{R['robustness_descriptive']['maxconc_ge5uM']['n_drugs']} drugs"),
 ("Robustness (descriptive)", "T with R=1 (rep 0 only)", R["robustness_descriptive"]["R1_rep0_only"], "", "", ""),
 ("EXPLORATORY", "T after dropping generations that ended on EOS", R["robustness_descriptive"]["EXPLORATORY_drop_generations_ended_on_EOS"]["mean_rho"], "", "", f"{R['robustness_descriptive']['EXPLORATORY_drop_generations_ended_on_EOS']['n_generations_dropped']} generations dropped"),
 ("EXPLORATORY", "mean per-line Pearson r S1 vs AUC", R["EXPLORATORY_pearson_mean_r"], "", "", ""),
 ("EXPLORATORY", "drug-level Spearman (mean S1 vs mean AUC over lines)", R["EXPLORATORY_overall_drug_level"]["spearman_meanS1_vs_meanAUC"], R["EXPLORATORY_overall_drug_level"]["p_two_sided_descriptive"], "", f"two-sided, n={R['EXPLORATORY_overall_drug_level']['n']}"),
] + [("Robustness (descriptive)", f"T within seen_tier={k}", v["mean_rho"], "", "", f"{v['n_drugs']} drugs") for k, v in R["robustness_descriptive"]["by_seen_tier"].items()]
with open(O / "step4_results_tests.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["block", "quantity", "estimate", "p_one_sided_or_noted", "holm_adjusted", "note"]); w.writerows(rows)
print(open(O / "step4_results_tests.csv").read())
