"""Unit & regression checks for EXPLORATORY AlphaGenome 2 Gate-0 Feasibility Audit."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_alphagenome2_gate0 import energy_distance, pair_geometry_metrics

OUT_DIR = Path("results/EXPLORATORY_alphagenome2_gate0")


def test_parameter_free_geometry_metrics_exactness():
    rng = np.random.default_rng(7)
    X = rng.normal(0.0, 0.05, size=(20, 16))
    assert energy_distance(X, X) == 0.0

    Y = rng.normal(2.0, 0.05, size=(20, 16))
    m = pair_geometry_metrics(X, Y, n_perm=100, seed=7)
    assert m["centroid_euclidean"] > 5.0
    assert m["energy_distance"] > 5.0
    assert m["nearest_centroid_loo_bal_acc"] == 1.0
    assert m["perm_p_centroid_euc"] <= 0.02


def test_gate0_artifacts_and_schema_complete():
    expected = [
        "EXPLORATORY_gate0_summary.json",
        "EXPLORATORY_ag2_thyroid_catalog.csv",
        "EXPLORATORY_plate3_cell_inventory.csv",
        "EXPLORATORY_plate3_empirical_log2fc.csv",
        "EXPLORATORY_gate0_1_variant_scores_full.csv",
        "EXPLORATORY_gate0_1_variant_summary.csv",
        "EXPLORATORY_gate0_2_centroid_cosine.csv",
        "EXPLORATORY_gate0_2_centroid_euclidean.csv",
        "EXPLORATORY_gate0_2_pairwise_metrics.csv",
        "EXPLORATORY_gate0_2_pca_coords.csv",
        "EXPLORATORY_gate0_3A_tert_c228t_conditioned.csv",
        "EXPLORATORY_gate0_3B_loci_conditioned.csv",
        "EXPLORATORY_gate0_3B_vs_measured_tahoe.csv",
        "fig_ag2_gate0_overview.png",
        "fig_ag2_gate0_overview.pdf",
        "ANALYSIS.md",
    ]
    for fname in expected:
        p = OUT_DIR / fname
        assert p.exists() and p.stat().st_size > 100, f"Missing or empty artifact: {p}"


def test_gate0_key_quantitative_invariants():
    summary = json.loads((OUT_DIR / "EXPLORATORY_gate0_summary.json").read_text())
    assert summary["status"] == "EXPLORATORY_GATE0_ONLY"
    assert summary["gate0_1"]["n_thyroid_conditions"] == 9
    assert summary["gate0_1"]["study1_thyroid_lines_in_ag2"] == []

    # Gate-0.2: Trametinib > 2x well noise in all 3 lines; A549 bulk > 6x A549 well noise
    p2 = pd.read_csv(OUT_DIR / "EXPLORATORY_gate0_2_pairwise_metrics.csv")
    tram_w1 = p2[(p2["comparison_type"] == "drug_vs_DMSO_w1") & (p2["group_a"].str.contains("Trametinib"))]
    assert len(tram_w1) == 3
    assert (tram_w1["ratio_to_own_line_well_noise"] > 2.0).all()
    assert (tram_w1["nearest_centroid_loo_bal_acc"] > 0.94).all()

    a549_bulk = p2[p2["comparison_type"] == "bulk_vs_scRNA_same_line"]
    assert len(a549_bulk) == 2
    assert (a549_bulk["ratio_to_own_line_well_noise"] > 6.0).all()
    assert (a549_bulk["centroid_cosine"] < 0.60).all()

    # Gate-0.3B: Zero-shot promoter SC_ATAC and SC_EXPR_DENOISED track real Tahoe log2FC
    corrs = summary["gate0_3"]["drug_pred_vs_measured_correlations"]
    assert corrs["ag2_sc_expr_denoised"]["n_points"] == 24
    assert corrs["ag2_sc_expr_denoised"]["spearman_rho"] > 0.70
    assert corrs["ag2_sc_expr_denoised"]["spearman_p"] < 1e-4
    assert corrs["ag2_sc_atac_prom_mean"]["spearman_rho"] > 0.50
    assert corrs["ag2_sc_atac_prom_mean"]["spearman_p"] < 0.01


def test_no_secret_in_gate0_outputs():
    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        return
    for p in OUT_DIR.iterdir():
        if p.suffix in {".csv", ".json", ".md"}:
            txt = p.read_text(errors="ignore")
            assert api_key not in txt, f"API key leaked in {p}!"
