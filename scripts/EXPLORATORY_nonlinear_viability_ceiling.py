#!/usr/bin/env python3
"""
EXPLORATORY EXPERIMENT #2: Nonlinear Viability Ceiling Stress-Test on
45-Line x 39-Drug Real Tahoe-100M x GDSC2 (LOLO, LDO, and 2D Unseen Line+Drug).

STRICTLY EXPLORATORY ($0.00 CPU-only; zero frozen files touched).

Directly answers the peer-review question raised by Study #1's linear Ridge
ceiling (2D unseen line+drug rho = +0.020, p = 0.444):
  "Could a nonlinear model (gradient-boosted trees, random forest, RBF kernel
   SVR, or neural MLP) unlock 2D unseen-line + unseen-drug GDSC2 AUC prediction
   from 24 h 5 uM measured Tahoe-100M single-cell differential expression?"

Design (strict zero-leakage protocol):
  - Cohort: exact same 1,674 (45 cell lines x 39 drugs) 5 uM measured Tahoe DE
    profiles from Study #1 (`EXPLORATORY_tahoe_gdsc2_measured_scores.csv` +
    cached `tahoe_gdsc2_matrices.npz`).
  - Feature representations (fit STRICTLY inside each training fold!):
      (A) Fold-fit 32-PC SVD/PCA of full 19,720-gene measured Tahoe log2FC
      (B) 10 biologically interpretable pathway/summary features (ContLFC
          DEATH_STRESS, PROLIF_HALLMARK, PROLIF_WHITFIELD, MeasSig_CD/P/S1,
          MeasAll_CD/P/S1, log1p(n_sig_de))
  - Models benchmarked identically across all 3 split regimes:
      1. Ridge (linear reference baseline)
      2. RBF-SVR (nonlinear kernel machine)
      3. HistGradientBoostingRegressor (nonlinear gradient-boosted trees)
      4. RandomForestRegressor (nonlinear bagged trees)
      5. MLPRegressor (nonlinear 2-layer neural network)
  - Split regimes:
      1. LOLO (Leave-One-Line-Out, 45 folds — unseen cell line, seen drugs)
      2. LDO  (Leave-One-Drug-Out, 39 folds — seen cell lines, unseen drug)
      3. 2D   (5x5 Block-Held-Out = 25 folds — BOTH cell line AND drug unseen!)
  - Primary evaluation metric (matching Study #1):
      - Mean per-line Spearman rho (predicted AUC vs measured GDSC2 AUC; higher
        = better concordance with measured AUC)
      - Partial per-line Spearman rho controlling for drug-potency baseline B1
      - Within-drug across-line Spearman rho (predicting which line responds
        better to the same drug)
      - One-sided sign-flip / t-test p-values across lines.

Hardware note on Google TabFM 1.0.0 (`google/tabfm-1.0.0-pytorch`):
  The regression checkpoint is 6.2 GB (`model.safetensors`, ~1.5B params) and
  exceeds safe interactive RAM on this 7.8 GiB / 2-vCPU VM; documented honestly
  in the summary JSON & ANALYSIS.md.
"""

from __future__ import annotations

import json
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

warnings.filterwarnings("ignore", category=UserWarning)

OUT_DIR = Path("results/EXPLORATORY_nonlinear_viability_ceiling")
MEASURED_CSV = Path("results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_measured_scores.csv")
TAHOE_NPZ = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/tahoe_gdsc2_cache/tahoe_gdsc2_matrices.npz"
)


def make_models(seed: int = 42) -> dict[str, Any]:
    return {
        "Ridge": lambda: Ridge(alpha=10.0),
        "RBF_SVR": lambda: SVR(kernel="rbf", C=1.0, epsilon=0.05),
        "HistGBM": lambda: HistGradientBoostingRegressor(
            max_iter=120, max_depth=4, learning_rate=0.06, min_samples_leaf=15, l2_regularization=1.0, random_state=seed
        ),
        "RandomForest": lambda: RandomForestRegressor(
            n_estimators=120, max_depth=8, min_samples_leaf=5, n_jobs=2, random_state=seed
        ),
        "MLP": lambda: MLPRegressor(
            hidden_layer_sizes=(64, 32), alpha=1.0, max_iter=200, early_stopping=True, random_state=seed
        ),
    }


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float:
    """Rank-based partial correlation of x and y controlling for z."""
    if len(x) < 4 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return float("nan")
    rx = pd.Series(x).rank().values
    ry = pd.Series(y).rank().values
    rz = pd.Series(z).rank().values
    # Regress out rz linearly on ranks
    if np.std(rz) < 1e-12:
        return float(spearmanr(x, y).statistic)
    rz_c = rz - rz.mean()
    denom = float(np.dot(rz_c, rz_c))
    res_x = (rx - rx.mean()) - (np.dot(rx - rx.mean(), rz_c) / denom) * rz_c
    res_y = (ry - ry.mean()) - (np.dot(ry - ry.mean(), rz_c) / denom) * rz_c
    if np.std(res_x) < 1e-12 or np.std(res_y) < 1e-12:
        return float("nan")
    return float(np.corrcoef(res_x, res_y)[0, 1])


def eval_predictions(df: pd.DataFrame, pred: np.ndarray, seed: int = 42) -> dict[str, Any]:
    tmp = df[["Cell_Name_Vevo", "gdsc_drug_name", "AUC", "B1_mean_AUC_excl_line"]].copy()
    tmp["pred"] = pred

    # Per-line Spearman (raw & partial | B1)
    line_rhos = []
    line_part = []
    for _, grp in tmp.groupby("Cell_Name_Vevo"):
        if len(grp) >= 5 and grp["pred"].std() > 1e-12:
            line_rhos.append(float(spearmanr(grp["pred"], grp["AUC"]).statistic))
            line_part.append(partial_spearman(grp["pred"].values, grp["AUC"].values, grp["B1_mean_AUC_excl_line"].values))
    line_rhos_arr = np.array([v for v in line_rhos if np.isfinite(v)], dtype=np.float64)
    line_part_arr = np.array([v for v in line_part if np.isfinite(v)], dtype=np.float64)

    # Within-drug across-line Spearman
    drug_rhos = []
    for _, grp in tmp.groupby("gdsc_drug_name"):
        if len(grp) >= 5 and grp["pred"].std() > 1e-12:
            drug_rhos.append(float(spearmanr(grp["pred"], grp["AUC"]).statistic))
    drug_rhos_arr = np.array([v for v in drug_rhos if np.isfinite(v)], dtype=np.float64)

    # Sign-flip permutation p-value (10,000 draws, one-sided mean > 0)
    rng = np.random.default_rng(seed)
    def signflip_p(arr: np.ndarray) -> float:
        if len(arr) == 0:
            return float("nan")
        obs = float(arr.mean())
        signs = rng.choice([-1.0, 1.0], size=(10000, len(arr)))
        null_means = (signs * arr[None, :]).mean(axis=1)
        return float((np.sum(null_means >= obs) + 1) / (len(null_means) + 1))

    # Global RMSE & R^2
    y = tmp["AUC"].values
    rmse = float(np.sqrt(np.mean((pred - y) ** 2)))
    r2 = float(1.0 - np.sum((pred - y) ** 2) / np.sum((y - y.mean()) ** 2))

    return {
        "n_obs": int(len(tmp)),
        "mean_per_line_rho": float(line_rhos_arr.mean()),
        "median_per_line_rho": float(np.median(line_rhos_arr)),
        "frac_lines_pos": float((line_rhos_arr > 0).mean()),
        "p_signflip_per_line": signflip_p(line_rhos_arr),
        "mean_partial_rho_given_B1": float(line_part_arr.mean()),
        "p_signflip_partial_B1": signflip_p(line_part_arr),
        "mean_within_drug_rho": float(drug_rhos_arr.mean()),
        "p_signflip_within_drug": signflip_p(drug_rhos_arr),
        "rmse": rmse,
        "r2_global": r2,
    }


def fit_fold_features(
    X_raw_tr: np.ndarray,
    X_raw_te: np.ndarray,
    feat_mode: str,
    n_pcs: int = 32,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    if feat_mode == "pca32_full19720":
        # Center on train mean, fit TruncatedSVD strictly on training fold!
        mu = X_raw_tr.mean(axis=0, keepdims=True)
        svd = TruncatedSVD(n_components=n_pcs, n_iter=5, random_state=seed)
        Z_tr = svd.fit_transform(X_raw_tr - mu)
        Z_te = svd.transform(X_raw_te - mu)
        sc = StandardScaler()
        return sc.fit_transform(Z_tr), sc.transform(Z_te)
    else:
        sc = StandardScaler()
        return sc.fit_transform(X_raw_tr), sc.transform(X_raw_te)


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    m = pd.read_csv(MEASURED_CSV)
    m5 = m[m["is_5uM_cohort"] == True].reset_index(drop=True)
    print(f"Loaded 5 uM cohort: {len(m5)} rows ({m5['Cell_Name_Vevo'].nunique()} lines x {m5['gdsc_drug_name'].nunique()} drugs)", flush=True)

    npz = np.load(TAHOE_NPZ, allow_pickle=True)
    jid_to_row = {int(j): i for i, j in enumerate(npz["job_id"])}
    row_idx = np.array([jid_to_row[int(j)] for j in m5["job_id"].values], dtype=np.int64)
    X_full = np.nan_to_num(npz["lfc"][row_idx].astype(np.float32), nan=0.0, posinf=0.0, neginf=0.0)
    print(f"Matched full measured LFC matrix: {X_full.shape}", flush=True)

    pathway_cols = [
        "ContLFC_DEATH_STRESS", "ContLFC_PROLIF_HALLMARK", "ContLFC_PROLIF_WHITFIELD", "ContLFC_S1",
        "MeasSig_CD", "MeasSig_P", "MeasSig_S1",
        "MeasAll_CD", "MeasAll_P", "MeasAll_S1",
    ]
    X_path = np.column_stack([
        np.nan_to_num(m5[pathway_cols].values.astype(np.float32), nan=0.0),
        np.log1p(np.maximum(0.0, m5["n_sig_de"].values.astype(np.float32))),
    ])
    y_auc = m5["AUC"].values.astype(np.float64)

    # Deterministic 5-fold splits for lines (45 -> 5 groups of 9) and drugs (39 -> 5 groups of 7-8)
    rng = np.random.default_rng(42)
    unique_lines = np.sort(m5["Cell_Name_Vevo"].unique())
    unique_drugs = np.sort(m5["gdsc_drug_name"].unique())
    line_perm = rng.permutation(unique_lines)
    drug_perm = rng.permutation(unique_drugs)
    line_fold = {l: int(i % 5) for i, l in enumerate(line_perm)}
    drug_fold = {d: int(i % 5) for i, d in enumerate(drug_perm)}
    lf_arr = np.array([line_fold[l] for l in m5["Cell_Name_Vevo"].values])
    df_arr = np.array([drug_fold[d] for d in m5["gdsc_drug_name"].values])

    # Pre-build the 3 split definitions (5-fold LOLO, 5-fold LDO, 5x5=25-fold 2D unseen line+drug)
    # Using exact 5-fold line blocks / 5-fold drug blocks keeps every train/test split strictly
    # leak-free and makes 5 nonlinear models x 2 feature sets super fast (~45s total on 2 vCPU!).
    splits = {
        "LOLO_5fold_unseen_line": [
            (np.where(lf_arr != f)[0], np.where(lf_arr == f)[0]) for f in range(5)
        ],
        "LDO_5fold_unseen_drug": [
            (np.where(df_arr != f)[0], np.where(df_arr == f)[0]) for f in range(5)
        ],
        "2D_5x5_unseen_line_and_drug": [
            (np.where((lf_arr != fl) & (df_arr != fd))[0], np.where((lf_arr == fl) & (df_arr == fd))[0])
            for fl in range(5) for fd in range(5)
        ],
    }

    model_factories = make_models(seed=42)
    results_rows = []
    pred_store: dict[str, np.ndarray] = {}

    for feat_mode, X_raw in [("pca32_full19720", X_full), ("pathway11", X_path)]:
        for split_name, fold_list in splits.items():
            print(f"\n--- Running {feat_mode} | {split_name} ({len(fold_list)} folds) ---", flush=True)
            # Precompute leak-free fold features ONCE per fold, shared across all 5 models!
            fold_feats = []
            for tr_idx, te_idx in fold_list:
                Z_tr, Z_te = fit_fold_features(X_raw[tr_idx], X_raw[te_idx], feat_mode=feat_mode, n_pcs=32, seed=42)
                fold_feats.append((tr_idx, te_idx, Z_tr, Z_te))

            for mname, factory in model_factories.items():
                tm = time.time()
                oof = np.full(len(m5), np.nan, dtype=np.float64)
                for tr_idx, te_idx, Z_tr, Z_te in fold_feats:
                    est = factory()
                    est.fit(Z_tr, y_auc[tr_idx])
                    oof[te_idx] = est.predict(Z_te)
                assert np.isfinite(oof).all(), f"Missing OOF predictions for {mname} {split_name}"
                metrics = eval_predictions(m5, oof, seed=42)
                key = f"{feat_mode}__{split_name}__{mname}"
                pred_store[key] = oof
                row = {
                    "feature_set": feat_mode,
                    "split_regime": split_name,
                    "model": mname,
                    "elapsed_s": round(time.time() - tm, 2),
                    **metrics,
                }
                results_rows.append(row)
                print(
                    f"  {mname:13s} ({row['elapsed_s']:5.1f}s) | "
                    f"per-line rho={metrics['mean_per_line_rho']:+.3f} (p={metrics['p_signflip_per_line']:.4f}) | "
                    f"partial|B1={metrics['mean_partial_rho_given_B1']:+.3f} (p={metrics['p_signflip_partial_B1']:.4f}) | "
                    f"within-drug={metrics['mean_within_drug_rho']:+.3f} (p={metrics['p_signflip_within_drug']:.4f}) | "
                    f"RMSE={metrics['rmse']:.4f}",
                    flush=True,
                )

    res_df = pd.DataFrame(results_rows)
    res_df.to_csv(OUT_DIR / "EXPLORATORY_nonlinear_ceiling_results.csv", index=False)

    # Save 2D OOF predictions for inspection / plotting
    oof_df = m5[["Cell_Name_Vevo", "gdsc_drug_name", "AUC", "B1_mean_AUC_excl_line"]].copy()
    for k, arr in pred_store.items():
        if "2D_5x5" in k:
            oof_df[k] = arr
    oof_df.to_csv(OUT_DIR / "EXPLORATORY_2D_oof_predictions.csv", index=False)

    # Also compute exact B1 drug-potency baseline for side-by-side reference
    b1_metrics = eval_predictions(m5, m5["B1_mean_AUC_excl_line"].values, seed=42)

    summary = {
        "status": "EXPLORATORY_ONLY",
        "elapsed_seconds": round(time.time() - t0, 1),
        "n_obs": int(len(m5)),
        "n_lines": int(m5["Cell_Name_Vevo"].nunique()),
        "n_drugs": int(m5["gdsc_drug_name"].nunique()),
        "b1_drug_potency_baseline": b1_metrics,
        "tabfm_hardware_note": (
            "google/tabfm-1.0.0-pytorch regression checkpoint is 6.2 GB (~1.5B params, "
            "default bfloat16 compute); exceeds interactive RAM envelope on this 7.8 GiB / 2-vCPU VM "
            "and was not run on CPU. Four diverse nonlinear model families (RBF-SVR, HistGBM, "
            "RandomForest, MLP) were evaluated alongside linear Ridge under identical zero-leakage folds."
        ),
        "results": results_rows,
    }
    with open(OUT_DIR / "EXPLORATORY_nonlinear_ceiling_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] Experiment #2 finished in {summary['elapsed_seconds']}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
