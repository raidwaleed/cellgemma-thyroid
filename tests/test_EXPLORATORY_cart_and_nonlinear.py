"""Unit and regression checks for EXPLORATORY Experiment #1 (CAR-T/immune bridge)
and Experiment #2 (nonlinear 45-line x 39-drug viability ceiling)."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_cart_immune_bridge import mask_genes_in_adata, parse_gene_tokens
from scripts.EXPLORATORY_nonlinear_viability_ceiling import partial_spearman

EXP1_DIR = Path("results/EXPLORATORY_cart_immune_bridge")
EXP2_DIR = Path("results/EXPLORATORY_nonlinear_viability_ceiling")


def test_parse_and_mask_helpers():
    up, dn = parse_gene_tokens("+GPNMB -RRM2 +HLA-A +GPNMB")
    assert up == {"GPNMB": 1, "HLA-A": 2}
    assert dn == {"RRM2": 1}

    X = sparse.csr_matrix(np.array([[5, 3, 2], [1, 4, 7]], dtype=np.int32))
    a = ad.AnnData(X=X, var=pd.DataFrame(index=pd.Index(["ENSG1", "ENSG2", "ENSG3"])))
    am = mask_genes_in_adata(a, {"ENSG1", "ENSG3"})
    assert int(am.X[:, [0, 2]].sum()) == 0
    assert int(am.X[:, [1]].sum()) == 7
    # Original untouched
    assert int(a.X.sum()) == 22


def test_partial_spearman_removes_confounder():
    rng = np.random.default_rng(123)
    z = rng.normal(size=200)
    x = z + rng.normal(0, 0.2, size=200)
    y = z + rng.normal(0, 0.2, size=200)
    ps = partial_spearman(x, y, z)
    assert abs(ps) < 0.20


def test_exp1_artifacts_and_key_invariants():
    expected = [
        "ANALYSIS.md",
        "EXPLORATORY_cart_immune_summary.json",
        "EXPLORATORY_thyroid142_cart_immune_rates.csv",
        "EXPLORATORY_thyroid_spotlight_per_line.csv",
        "EXPLORATORY_thyroid_cellgemma_vs_tahoe45_29drugs.csv",
        "EXPLORATORY_thyroid_vs_tahoe45_gene_correlations.csv",
        "EXPLORATORY_ag2_cart_chromatin_raw.csv",
        "EXPLORATORY_ag2_cart_chromatin_vs_measured.csv",
        "EXPLORATORY_treg_clinical_literature_check.json",
        "fig_cart_immune_bridge.png",
        "fig_cart_immune_bridge.pdf",
    ]
    for fn in expected:
        p = EXP1_DIR / fn
        assert p.exists() and p.stat().st_size > 100, f"Missing/empty: {p}"

    corr = pd.read_csv(EXP1_DIR / "EXPLORATORY_thyroid_vs_tahoe45_gene_correlations.csv").set_index("gene")
    assert corr.loc["B2M", "spearman_rho_excl_pol2"] > 0.80
    assert corr.loc["HLA-A", "spearman_rho_excl_pol2"] > 0.70
    assert corr.loc["GPNMB", "spearman_rho_excl_pol2"] > 0.40
    assert corr.loc["GPNMB", "spearman_p_excl_pol2"] < 0.05

    summ = json.loads((EXP1_DIR / "EXPLORATORY_cart_immune_summary.json").read_text())
    um = summ["layer3_ag2_stats"]["unmasked_vs_masked_consistency"]
    assert um["ag2_sc_expr_denoised"]["r"] > 0.99
    assert um["ag2_sc_atac_prom_mean"]["r"] > 0.99


def test_exp2_artifacts_and_2d_personalization_null():
    expected = [
        "ANALYSIS.md",
        "EXPLORATORY_nonlinear_ceiling_results.csv",
        "EXPLORATORY_2D_oof_predictions.csv",
        "EXPLORATORY_nonlinear_ceiling_summary.json",
    ]
    for fn in expected:
        p = EXP2_DIR / fn
        assert p.exists() and p.stat().st_size > 100, f"Missing/empty: {p}"

    df = pd.read_csv(EXP2_DIR / "EXPLORATORY_nonlinear_ceiling_results.csv")
    assert len(df) == 30  # 2 feature sets x 3 split regimes x 5 models
    d2 = df[df["split_regime"] == "2D_5x5_unseen_line_and_drug"]
    assert len(d2) == 10
    # Every single model family has non-significant partial|B1 and <= 0 within-drug rho on 2D unseen!
    assert (d2["p_signflip_partial_B1"] > 0.05).all()
    assert (d2["mean_within_drug_rho"] < 0.0).all()


def test_no_secrets_leaked():
    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    treg_token = ""
    treg_cfg = Path.home() / ".treg" / "config.json"
    if treg_cfg.exists():
        try:
            treg_token = str(json.loads(treg_cfg.read_text()).get("token", "")).strip()
        except Exception:
            treg_token = ""
    for base in [EXP1_DIR, EXP2_DIR]:
        for p in base.iterdir():
            if p.suffix in {".csv", ".json", ".md"}:
                txt = p.read_text(errors="ignore")
                if api_key:
                    assert api_key not in txt, f"AG2 API key leaked in {p}"
                if treg_token:
                    assert treg_token not in txt, f"Treg token leaked in {p}"
