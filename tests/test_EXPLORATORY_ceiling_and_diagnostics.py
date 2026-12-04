#!/usr/bin/env python3
"""Unit tests for EXPLORATORY mechanistic diagnostics and Tahoe-100M x GDSC2 viability ceiling scripts.
Verifies:
  1. All 10 frozen SHA-256 checksums are intact.
  2. Verified Tahoe x GDSC2 drug concordance has no epimer collisions (e.g. Epirubicin != Doxorubicin)
     and verified cell-line concordance has exact DepMap -> Sanger ID mapping (A549 == SIDM00903).
  3. Zero data leakage in nested GroupKFold Ridge CV and 2D block CV on synthetic noise data.
  4. Mechanistic diagnostic outputs exist and pass internal sanity bounds.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def _load_mod(rel: str, name: str):
    spec = importlib.util.spec_from_file_location(name, str(ROOT / rel))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_frozen_checksums_intact():
    lines = [
        ln for ln in (ROOT / "FROZEN_SHA256SUMS.txt").read_text(encoding="utf-8").strip().splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]
    assert len(lines) == 10
    for line in lines:
        exp, rel = line.split(None, 1)
        h = hashlib.sha256((ROOT / rel.strip()).read_bytes()).hexdigest()
        assert h == exp, f"Frozen file modified: {rel}"


def test_verified_tahoe_gdsc2_concordance_integrity():
    drugs_csv = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_drugs_verified.csv"
    lines_csv = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_lines_verified.csv"
    assert drugs_csv.exists() and lines_csv.exists()
    drugs = pd.read_csv(drugs_csv)
    lines = pd.read_csv(lines_csv)

    # Exact 1-to-1 GDSC2 drug IDs, zero NaN, no Epirubicin <-> Doxorubicin epimer mismatch
    assert drugs["gdsc_drug_id"].isna().sum() == 0
    assert drugs["gdsc_drug_id"].duplicated().sum() == 0
    epi = drugs[drugs["gdsc_drug_name"] == "Epirubicin"]
    assert len(epi) == 1 and "Epirubicin" in epi["tahoe_drug"].iloc[0]
    assert not any("Doxorubicin" in s for s in drugs["tahoe_drug"].astype(str))
    # Rucaparib matched via PubChem CID
    assert "Rucaparib" in set(drugs["gdsc_drug_name"])

    # Exact cell-line ID verification: no NaN DepMap IDs, A549 == SIDM00903 / ACH-000681
    assert lines["Cell_ID_DepMap"].isna().sum() == 0
    assert lines["SANGER_MODEL_ID"].duplicated().sum() == 0
    a549 = lines[lines["Cell_Name_Vevo"] == "A549"]
    assert len(a549) == 1
    assert a549["SANGER_MODEL_ID"].iloc[0] == "SIDM00903"
    assert a549["Cell_ID_DepMap"].iloc[0] == "ACH-000681"


def test_nested_cv_zero_leakage_on_random_noise():
    mod = _load_mod("scripts/EXPLORATORY_tahoe_gdsc2_analyse.py", "tahoe_analyse")
    rng = np.random.default_rng(12345)
    n_lines, n_drugs = 10, 12
    n = n_lines * n_drugs
    X = rng.normal(size=(n, 200)).astype(np.float32)
    y = rng.normal(size=n)
    lines = np.repeat(np.arange(n_lines), n_drugs)
    drugs = np.tile(np.arange(n_drugs), n_lines)

    oof_lolo, _ = mod.ridge_nested_cv_predict(X, y, lines, n_splits=5, inner_splits=3)
    oof_2d = mod.ridge_2d_block_cv(X, y, lines, drugs, n_line_folds=5, n_drug_folds=4)
    assert np.isfinite(oof_lolo).all()
    assert np.isfinite(oof_2d).all()
    # On pure independent noise, out-of-fold correlation must be small (no leakage)
    r1 = np.corrcoef(oof_lolo, y)[0, 1]
    r2 = np.corrcoef(oof_2d, y)[0, 1]
    assert abs(r1) < 0.35, f"Suspicious leakage in LOLO CV: r={r1}"
    assert abs(r2) < 0.35, f"Suspicious leakage in 2D CV: r={r2}"


def test_mechanistic_diagnostics_outputs_consistent():
    s_path = ROOT / "results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_mechanistic_summary.json"
    assert s_path.exists()
    s = json.loads(s_path.read_text(encoding="utf-8"))
    assert s["chemical_tanimoto"]["n_panel_gdsc2_drugs"] == 142
    assert s["output_composition_and_c1_drivers"]["thyroid_full142"]["n_gen_drugs"] == 5694
    assert s["output_composition_and_c1_drivers"]["a549_by_arm"]["D"]["n_gen"] == 240
    # DepMap bulk must have far higher ribosomal top-100 than Tahoe single-cell controls
    assert (
        s["source_profiles"]["thyroid_13_depmap_summary"]["ribo_in_top100_mean"]
        > 10 * s["source_profiles"]["tahoe_100_controls_A549"]["ribo_in_top100_mean"]
    )


def test_dual_gram_ridge_matches_sklearn_exact():
    from sklearn.linear_model import Ridge

    mod = _load_mod("scripts/EXPLORATORY_tahoe_gdsc2_analyse.py", "tahoe_analyse_eq")
    rng = np.random.default_rng(77)
    X_tr = rng.normal(size=(60, 250))
    X_te = rng.normal(size=(25, 250))
    y_tr = rng.normal(size=60)
    mu, sd = X_tr.mean(axis=0), X_tr.std(axis=0)
    Xtr_s = (X_tr - mu) / sd
    Xte_s = (X_te - mu) / sd

    K_tr = Xtr_s @ Xtr_s.T
    K_te = Xte_s @ Xtr_s.T
    alpha = 100.0
    pred_dual = mod._dual_ridge_eigh(K_tr, K_te, y_tr, [alpha])[alpha]
    mdl_p = mod.fit_primal_dual_ridge(Xtr_s, y_tr, alpha)
    pred_primal = mdl_p.predict(Xte_s)

    sk = Ridge(alpha=alpha, fit_intercept=True).fit(Xtr_s, y_tr)
    pred_sk = sk.predict(Xte_s)
    assert np.max(np.abs(pred_dual - pred_sk)) < 1e-10
    assert np.max(np.abs(pred_primal - pred_sk)) < 1e-10
    assert np.max(np.abs(mdl_p.coef_ - sk.coef_)) < 1e-10


def test_ceiling_summary_and_figures_present_and_consistent():
    ceil_dir = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling"
    manifest = json.loads((ceil_dir / "EXPLORATORY_fetch_manifest.json").read_text(encoding="utf-8"))
    assert manifest["n_lines_verified"] == 45
    assert manifest["n_drugs_verified"] == 39
    assert manifest["n_total_jobs"] == 2196
    assert manifest["n_genes_matched_min_after_repair"] == 19720

    summary = json.loads((ceil_dir / "EXPLORATORY_tahoe_gdsc2_ceiling_summary.json").read_text(encoding="utf-8"))
    assert summary["cohort_5uM"] == {"n_pairs": 1674, "n_lines": 45, "n_drugs": 39}
    assert summary["cohort_dose_matched"] == {"n_pairs": 1674, "n_lines": 45, "n_drugs": 39}
    assert summary["part3_zero_shot_transfer_thyroid142"]["all_142_drugs_pred_AUC"]["n_drugs"] == 142
    assert summary["part3_zero_shot_transfer_thyroid142"]["tahoe_overlap_drugs_pred_AUC"]["n_drugs"] == 29
    assert summary["part3_zero_shot_transfer_thyroid142"]["strictly_unseen_drugs_pred_AUC"]["n_drugs"] == 113

    cons = json.loads((ceil_dir / "EXPLORATORY_thyroid_vs_tahoe45_summary.json").read_text(encoding="utf-8"))
    assert cons["n_drugs_shared"] == 29
    assert 0.5 < cons["mean_Thyroid13_M1"] < 1.0

    fig_dir = ROOT / "results/EXPLORATORY_figures"
    for stem in (
        "fig1_thyroid142_primary_and_tanimoto",
        "fig2_a549_input_shift_and_mt_ribo",
        "fig3_tahoe45_gdsc2_viability_ceiling",
    ):
        for ext in (".png", ".pdf"):
            p = fig_dir / f"{stem}{ext}"
            assert p.exists() and p.stat().st_size > 10_000, f"Missing or tiny figure: {p}"


