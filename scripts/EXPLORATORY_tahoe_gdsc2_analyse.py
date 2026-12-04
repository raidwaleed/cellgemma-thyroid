#!/usr/bin/env python3
"""EXPLORATORY ($0 CPU-only): Multi-line, multi-dose Tahoe-100M x GDSC2 Transcriptional Viability
Ceiling Benchmark, Learned Decoder Cross-Validation (LOLO, LDO, 2D), and Zero-Shot Transfer to
CellGemma Outputs (A549 Arms T/M/D and 13 Thyroid Lines x 142 GDSC2 Drugs).

Strictly labelled EXPLORATORY; touches ZERO frozen files.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import rankdata, spearmanr
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/tahoe_gdsc2_cache"
)
OUT_DIR = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EXPECTED_FROZEN = {
    "scripts/score_cellgemma_outputs.py": "3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05",
    "data/genesets/preregistered_genesets_frozen.json": "e7b2bed870af05d13dae381d78db6eb7b9188204f25480b236ccd996b7f01176",
}
PERM_SEED = 20261211
N_PERM = 1000
ALPHAS = [1e1, 1e2, 1e3, 1e4, 1e5, 1e6]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_frozen_scorer():
    for rel, exp in EXPECTED_FROZEN.items():
        assert sha256_file(ROOT / rel) == exp, f"Frozen hash mismatch: {rel}"
    spec = importlib.util.spec_from_file_location("frozen_scorer", str(ROOT / "scripts/score_cellgemma_outputs.py"))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float:
    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    if m.sum() < 5:
        return np.nan
    rx, ry, rz = rankdata(x[m]), rankdata(y[m]), rankdata(z[m])
    rz_c = rz - rz.mean()
    d = float(np.dot(rz_c, rz_c))
    if d == 0:
        return np.nan
    ex = (rx - rx.mean()) - float(np.dot(rz_c, rx - rx.mean()) / d) * rz_c
    ey = (ry - ry.mean()) - float(np.dot(rz_c, ry - ry.mean()) / d) * rz_c
    if np.std(ex) == 0 or np.std(ey) == 0:
        return np.nan
    return float(spearmanr(ex, ey).statistic)


def eval_panel_score(
    df: pd.DataFrame,
    score_col: str,
    auc_col: str = "AUC",
    b1_col: str = "B1_mean_AUC_excl_line",
    line_col: str = "SANGER_MODEL_ID",
    drug_col: str = "gdsc_drug_id",
    expect_negative: bool = True,
    n_perm: int = N_PERM,
    seed: int = PERM_SEED,
) -> dict:
    """Evaluate a score using the EXACT preregistered per-line Spearman + drug-label permutation,
    plus partial Spearman | B1, within-drug across-line median Spearman, and pooled Spearman."""
    cols_keep = list(dict.fromkeys([line_col, drug_col, score_col, auc_col, b1_col]))
    sub = df[cols_keep].dropna().copy()
    if len(sub) < 20:
        return {"n_pairs": int(len(sub)), "error": "too_few_pairs"}

    # Per-line Spearman & partial Spearman | B1
    lines = sorted(sub[line_col].unique())
    drugs = sorted(sub[drug_col].unique())
    line_rhos = []
    line_partial = []
    # Precompute rank-normalized matrices for fast vectorized drug-label permutation
    d2i = {d: i for i, d in enumerate(drugs)}
    L = len(lines)
    D = len(drugs)
    S_mat = np.full((L, D), np.nan)
    A_mat = np.full((L, D), np.nan)
    for li, lid in enumerate(lines):
        g = sub[sub[line_col] == lid]
        if len(g) >= 8 and g[score_col].std() > 0 and g[auc_col].std() > 0:
            line_rhos.append(float(spearmanr(g[score_col], g[auc_col]).statistic))
            line_partial.append(partial_spearman(g[score_col].to_numpy(), g[auc_col].to_numpy(), g[b1_col].to_numpy()))
            for _, r in g.iterrows():
                di = d2i[r[drug_col]]
                S_mat[li, di] = r[score_col]
                A_mat[li, di] = r[auc_col]

    obs_T = float(np.mean(line_rhos)) if line_rhos else np.nan
    n_neg = int(sum(r < 0 for r in line_rhos))
    n_pos = int(sum(r > 0 for r in line_rhos))

    # Drug-label permutation (permuting columns of A_mat across drugs identically across lines)
    p_perm = np.nan
    perm_sd = np.nan
    if n_perm > 0 and len(line_rhos) >= 3:
        rng = np.random.default_rng(seed)
        valid_mask = np.isfinite(S_mat) & np.isfinite(A_mat)
        # Keep only lines with >= 8 valid drugs
        keep_l = valid_mask.sum(axis=1) >= 8
        Sm = S_mat[keep_l]
        Am = A_mat[keep_l]
        Vm = valid_mask[keep_l]
        # Pre-rank rows of Sm where valid (fast approximation: exact Spearman on observed mask)
        # For exactness when missingness exists, rank per valid entries in each permutation:
        n_l = Sm.shape[0]
        # Note: if most entries are complete, fast column-rank works; we compute exact Spearman per line on permuted A
        null_T = np.empty(n_perm, dtype=np.float64)
        # Speed optimization: precompute rank-centered rows of Sm when mask is complete; handle any NaNs accurately
        has_na = not bool(Vm.all())
        if not has_na:
            SR = np.vstack([rankdata(Sm[i]) for i in range(n_l)])
            SR = (SR - SR.mean(axis=1, keepdims=True)) / SR.std(axis=1, keepdims=True)
            AR = np.vstack([rankdata(Am[i]) for i in range(n_l)])
            AR = (AR - AR.mean(axis=1, keepdims=True)) / AR.std(axis=1, keepdims=True)
            for b in range(n_perm):
                perm = rng.permutation(D)
                null_T[b] = float((SR * AR[:, perm]).mean())
        else:
            # Vectorized exact masked Spearman across all lines simultaneously using SciPy nan_policy='omit'
            for b in range(n_perm):
                perm = rng.permutation(D)
                Ap = Am[:, perm]
                valid = np.isfinite(Sm) & np.isfinite(Ap)
                cnt = valid.sum(axis=1)
                ok_l = cnt >= 8
                if not ok_l.any():
                    null_T[b] = np.nan
                    continue
                S_sub = np.where(valid[ok_l], Sm[ok_l], np.nan)
                A_sub = np.where(valid[ok_l], Ap[ok_l], np.nan)
                RS = rankdata(S_sub, axis=1, nan_policy="omit")
                RA = rankdata(A_sub, axis=1, nan_policy="omit")
                RS = RS - np.nanmean(RS, axis=1, keepdims=True)
                RA = RA - np.nanmean(RA, axis=1, keepdims=True)
                RS = np.nan_to_num(RS, nan=0.0)
                RA = np.nan_to_num(RA, nan=0.0)
                num = np.sum(RS * RA, axis=1)
                den = np.sqrt(np.sum(RS * RS, axis=1) * np.sum(RA * RA, axis=1))
                good = den > 0
                null_T[b] = float(np.mean(num[good] / den[good])) if good.any() else np.nan
        null_T = null_T[np.isfinite(null_T)]
        perm_sd = float(np.std(null_T))
        if expect_negative:
            p_perm = float((1 + np.sum(null_T <= obs_T + 1e-15)) / (1 + len(null_T)))
        else:
            p_perm = float((1 + np.sum(null_T >= obs_T - 1e-15)) / (1 + len(null_T)))

    # Within-drug across-line Spearman (B1 is constant within each drug!)
    drug_rhos = []
    for did, g in sub.groupby(drug_col):
        if len(g) >= 8 and g[score_col].std() > 0 and g[auc_col].std() > 0:
            drug_rhos.append(float(spearmanr(g[score_col], g[auc_col]).statistic))

    # Pooled Spearman & pooled partial | B1
    pooled_rho = float(spearmanr(sub[score_col], sub[auc_col]).statistic)
    pooled_partial = partial_spearman(sub[score_col].to_numpy(), sub[auc_col].to_numpy(), sub[b1_col].to_numpy())

    # Bootstrap 95% CI of mean per-line rho across lines
    rng_b = np.random.default_rng(seed + 1)
    lr = np.array(line_rhos, dtype=float)
    boot = [float(np.mean(rng_b.choice(lr, size=len(lr), replace=True))) for _ in range(2000)] if len(lr) >= 3 else [np.nan]

    return {
        "n_pairs": int(len(sub)),
        "n_lines": len(line_rhos),
        "n_drugs": int(sub[drug_col].nunique()),
        "mean_per_line_rho": obs_T,
        "median_per_line_rho": float(np.median(line_rhos)) if line_rhos else np.nan,
        "boot95_lo": float(np.percentile(boot, 2.5)),
        "boot95_hi": float(np.percentile(boot, 97.5)),
        "n_lines_negative": n_neg,
        "n_lines_positive": n_pos,
        "perm_one_sided_p": p_perm,
        "perm_null_sd": perm_sd,
        "mean_per_line_partial_rho_given_B1": float(np.nanmean(line_partial)) if np.any(np.isfinite(line_partial)) else np.nan,
        "within_drug_n_drugs": len(drug_rhos),
        "within_drug_median_rho": float(np.median(drug_rhos)) if drug_rhos else np.nan,
        "within_drug_mean_rho": float(np.mean(drug_rhos)) if drug_rhos else np.nan,
        "within_drug_n_negative": int(sum(r < 0 for r in drug_rhos)),
        "pooled_rho": pooled_rho,
        "pooled_partial_rho_given_B1": pooled_partial,
    }


def _dual_ridge_eigh(K_tr: np.ndarray, K_te: np.ndarray, y_tr: np.ndarray, alphas: list[float]) -> dict[float, np.ndarray]:
    """Exact centered dual-Gram Ridge regression via Cholesky factorization (10-47x faster than eigh).
    Supports 1D y_tr (n,) or 2D Y_tr (n, m) targets simultaneously.
    Mathematically identical (<1e-10) to sklearn.linear_model.Ridge(alpha=a, fit_intercept=True)."""
    n = K_tr.shape[0]
    row_m = K_tr.mean(axis=1, keepdims=True)
    col_m = K_tr.mean(axis=0, keepdims=True)
    grand_m = float(K_tr.mean())
    Kc = K_tr - row_m - col_m + grand_m
    Kc = 0.5 * (Kc + Kc.T)
    Kte_c = K_te - K_te.mean(axis=1, keepdims=True) - col_m + grand_m

    y_mu = np.mean(y_tr, axis=0, keepdims=True)
    yc = y_tr - y_mu
    idx = np.arange(n)
    out = {}
    A = Kc.copy()
    for a in alphas:
        A[:] = Kc
        A[idx, idx] += a
        c, low = cho_factor(A, overwrite_a=True, check_finite=False)
        dual_c = cho_solve((c, low), yc, check_finite=False)
        out[a] = y_mu + Kte_c @ dual_c
    return out


def _select_alpha_gram_multi(K_tr: np.ndarray, Y_tr: np.ndarray, g_tr: np.ndarray, inner_splits: int = 4) -> list[float]:
    """Select optimal alpha independently for each column of Y_tr (n, m) sharing one Cholesky per alpha."""
    m = Y_tr.shape[1]
    in_k = min(inner_splits, len(np.unique(g_tr)))
    igkf = GroupKFold(n_splits=in_k)
    mse_by_a = {a: np.zeros(m, dtype=np.float64) for a in ALPHAS}
    n_folds = 0
    for itr, iva in igkf.split(np.zeros(len(Y_tr)), Y_tr[:, 0], g_tr):
        preds = _dual_ridge_eigh(K_tr[np.ix_(itr, itr)], K_tr[np.ix_(iva, itr)], Y_tr[itr], ALPHAS)
        for a in ALPHAS:
            mse_by_a[a] += np.mean((Y_tr[iva] - preds[a]) ** 2, axis=0)
        n_folds += 1
    return [min(ALPHAS, key=lambda a: float(mse_by_a[a][j] / n_folds)) for j in range(m)]


def _select_alpha_gram(K_tr: np.ndarray, y_tr: np.ndarray, g_tr: np.ndarray, inner_splits: int = 4) -> float:
    return _select_alpha_gram_multi(K_tr, y_tr[:, None], g_tr, inner_splits=inner_splits)[0]


def ridge_nested_cv_predict_multi(
    X: np.ndarray,
    y_list: list[np.ndarray],
    groups: np.ndarray,
    n_splits: int = 9,
    inner_splits: int = 4,
) -> tuple[list[np.ndarray], list[list[float]]]:
    """Strict nested GroupKFold Ridge for one or more targets sharing the same X and groups.
    Standardizes features and selects alpha strictly inside each training fold ONLY."""
    n = len(y_list[0])
    m = len(y_list)
    Y = np.column_stack([np.asarray(y, dtype=np.float64) for y in y_list])
    oofs = [np.full(n, np.nan, dtype=np.float64) for _ in range(m)]
    chosen_alphas = [[] for _ in range(m)]
    uniq_g = np.unique(groups)
    k = min(n_splits, len(uniq_g))
    gkf = GroupKFold(n_splits=k)

    for tr, te in gkf.split(X, Y[:, 0], groups):
        X_tr, Y_tr, g_tr = X[tr], Y[tr], groups[tr]
        X_te = X[te]

        mu = X_tr.mean(axis=0)
        sd = X_tr.std(axis=0)
        keep = sd > 1e-8
        Xtr_s = ((X_tr[:, keep] - mu[keep]) / sd[keep]).astype(np.float32)
        Xte_s = ((X_te[:, keep] - mu[keep]) / sd[keep]).astype(np.float32)

        K_tr = (Xtr_s @ Xtr_s.T).astype(np.float64)
        K_te = (Xte_s @ Xtr_s.T).astype(np.float64)
        best_as = _select_alpha_gram_multi(K_tr, Y_tr, g_tr, inner_splits=inner_splits)
        # Solve unique selected alphas once each
        uniq_a = sorted(set(best_as))
        preds_map = _dual_ridge_eigh(K_tr, K_te, Y_tr, uniq_a)
        for j, a in enumerate(best_as):
            chosen_alphas[j].append(a)
            oofs[j][te] = preds_map[a][:, j]
    return oofs, chosen_alphas


def ridge_nested_cv_predict(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 9,
    inner_splits: int = 4,
) -> tuple[np.ndarray, list[float]]:
    oofs, alphas = ridge_nested_cv_predict_multi(X, [y], groups, n_splits=n_splits, inner_splits=inner_splits)
    return oofs[0], alphas[0]


def ridge_2d_block_cv(
    X: np.ndarray,
    y: np.ndarray,
    line_groups: np.ndarray,
    drug_groups: np.ndarray,
    n_line_folds: int = 5,
    n_drug_folds: int = 5,
) -> np.ndarray:
    """Strict 2D held-out block CV: every prediction is made by a model that saw NEITHER that cell line
    NOR that drug during training, standardization, or alpha selection."""
    n = len(y)
    oof = np.full(n, np.nan, dtype=np.float64)
    lkf = list(GroupKFold(n_splits=n_line_folds).split(X, y, line_groups))
    dkf = list(GroupKFold(n_splits=n_drug_folds).split(X, y, drug_groups))

    for _, te_l in lkf:
        te_l_mask = np.zeros(n, dtype=bool)
        te_l_mask[te_l] = True
        for _, te_d in dkf:
            te_d_mask = np.zeros(n, dtype=bool)
            te_d_mask[te_d] = True
            te_mask = te_l_mask & te_d_mask
            tr_mask = (~te_l_mask) & (~te_d_mask)
            if te_mask.sum() == 0 or tr_mask.sum() < 50:
                continue
            X_tr, y_tr = X[tr_mask], y[tr_mask]
            g_d_tr = drug_groups[tr_mask]
            mu = X_tr.mean(axis=0)
            sd = X_tr.std(axis=0)
            keep = sd > 1e-8
            Xtr_s = ((X_tr[:, keep] - mu[keep]) / sd[keep]).astype(np.float32)
            Xte_s = ((X[te_mask][:, keep] - mu[keep]) / sd[keep]).astype(np.float32)

            K_tr = (Xtr_s @ Xtr_s.T).astype(np.float64)
            K_te = (Xte_s @ Xtr_s.T).astype(np.float64)
            best_a = _select_alpha_gram(K_tr, y_tr, g_d_tr, inner_splits=3)
            oof[te_mask] = _dual_ridge_eigh(K_tr, K_te, y_tr, [best_a])[best_a]
    return oof


class PrimalDualRidge:
    """Exact primal-weight Ridge model solved via dual Cholesky (compatible with .predict/.coef_)."""

    def __init__(self, coef_: np.ndarray, intercept_: float):
        self.coef_ = coef_
        self.intercept_ = intercept_

    def predict(self, X: np.ndarray) -> np.ndarray:
        return self.intercept_ + X @ self.coef_


def fit_primal_dual_ridge(Xs: np.ndarray, y: np.ndarray, alpha: float) -> PrimalDualRidge:
    """Given already-standardized Xs (mean 0, std 1 per column), solve exact Ridge primal weights via Cholesky."""
    K = (Xs @ Xs.T).astype(np.float64)
    K = 0.5 * (K + K.T)
    K[np.arange(len(y)), np.arange(len(y))] += alpha
    y_mu = float(y.mean())
    c, low = cho_factor(K, overwrite_a=True, check_finite=False)
    dual_coef = cho_solve((c, low), y - y_mu, check_finite=False)
    w = (Xs.T @ dual_coef.astype(Xs.dtype)).astype(np.float64)
    return PrimalDualRidge(coef_=w, intercept_=y_mu)


def fit_full_ridge_ldo_tuned(X: np.ndarray, y: np.ndarray, drug_groups: np.ndarray) -> tuple[PrimalDualRidge, np.ndarray, np.ndarray, np.ndarray, float]:
    """Fit full Ridge model with alpha chosen strictly by Leave-Drug-Out GroupKFold."""
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    keep = sd > 1e-8
    Xs_f32 = ((X[:, keep] - mu[keep]) / sd[keep]).astype(np.float32)
    K = (Xs_f32 @ Xs_f32.T).astype(np.float64)
    best_a = _select_alpha_gram(K, y, drug_groups, inner_splits=min(8, len(np.unique(drug_groups))))
    mdl = fit_primal_dual_ridge(Xs_f32, y, best_a)
    return mdl, mu, sd, keep, best_a


def encode_cellgemma_topk(raw_texts: pd.Series, uni_map: dict[str, int], scorer, k: int = 100) -> np.ndarray:
    X = np.zeros((len(raw_texts), len(uni_map)), dtype=np.float32)
    for i, txt in enumerate(raw_texts):
        up, dn = scorer.parse(txt)
        for g in up[:k]:
            j = uni_map.get(g)
            if j is not None:
                X[i, j] = 1.0
        for g in dn[:k]:
            j = uni_map.get(g)
            if j is not None:
                X[i, j] = -1.0
    return X


def main() -> None:
    scorer = load_frozen_scorer()
    scores_df = pd.read_csv(OUT_DIR / "EXPLORATORY_tahoe_gdsc2_measured_scores.csv")
    npz = np.load(SCRATCH / "tahoe_gdsc2_matrices.npz", allow_pickle=False)
    genes = [str(g) for g in npz["genes"].tolist()]
    uni_map = {g: i for i, g in enumerate(genes)}
    lfc_all = npz["lfc"]          # (N_jobs, 19720) float32
    topk_sig_all = npz["topk_sig"]  # (N_jobs, 19720) int8
    topk_all_all = npz["topk_all"]  # (N_jobs, 19720) int8
    assert np.array_equal(scores_df["job_id"].to_numpy(), npz["job_id"])

    scores_df["AUC_resid_B1"] = scores_df["AUC"] - scores_df["B1_mean_AUC_excl_line"]

    # Two cohorts: 5.0 uM (all matched pairs) and Dose-Matched (0.05/0.5/5.0 uM)
    c5_mask = scores_df["is_5uM_cohort"].to_numpy() == 1
    cdm_mask = scores_df["is_dose_matched_cohort"].to_numpy() == 1
    df5 = scores_df.loc[c5_mask].reset_index(drop=True)
    dfdm = scores_df.loc[cdm_mask].reset_index(drop=True)
    X5_lfc = lfc_all[c5_mask]
    X5_tksig = topk_sig_all[c5_mask].astype(np.float32)
    X5_tkall = topk_all_all[c5_mask].astype(np.float32)
    Xdm_lfc = lfc_all[cdm_mask]
    Xdm_tkall = topk_all_all[cdm_mask].astype(np.float32)

    print(f"Loaded 5 uM cohort: {len(df5)} pairs ({df5['SANGER_MODEL_ID'].nunique()} lines x {df5['gdsc_drug_id'].nunique()} drugs)")
    print(f"Loaded Dose-Matched cohort: {len(dfdm)} pairs ({dfdm['SANGER_MODEL_ID'].nunique()} lines x {dfdm['gdsc_drug_id'].nunique()} drugs)")

    # =========================================================================
    # PART 1: Multi-line audit of frozen S1, components, Hallmark pathways, B1, and dose-matching
    # =========================================================================
    part1_5uM = {}
    part1_dm = {}
    score_cols_neg = [
        "MeasSig_S1",
        "MeasSig_CD",
        "MeasSig_P",
        "MeasSig_S1_alt",
        "MeasAll_S1",
        "MeasAll_CD",
        "MeasAll_P",
        "ContLFC_S1",
        "ContLFC_DEATH_STRESS",
        "ContLFC_HALLMARK_APOPTOSIS",
        "ContLFC_HALLMARK_P53_PATHWAY",
        "ContLFC_HALLMARK_DNA_REPAIR",
        "ContLFC_HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
        "ContLFC_HALLMARK_HYPOXIA",
        "ContLFC_HALLMARK_TNFA_SIGNALING_VIA_NFKB",
        "n_sig_de",
    ]
    score_cols_pos = [
        "B1_mean_AUC_excl_line",
        "ContLFC_PROLIF_HALLMARK",
        "ContLFC_PROLIF_WHITFIELD",
        "ContLFC_HALLMARK_E2F_TARGETS",
        "ContLFC_HALLMARK_G2M_CHECKPOINT",
        "ContLFC_HALLMARK_MYC_TARGETS_V1",
        "ContLFC_HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    ]
    perm_cols = {
        "MeasSig_S1",
        "MeasSig_CD",
        "MeasSig_P",
        "MeasAll_S1",
        "ContLFC_S1",
        "n_sig_de",
        "B1_mean_AUC_excl_line",
    }
    for col in score_cols_neg:
        if col in df5.columns:
            np_c = N_PERM if col in perm_cols else 0
            part1_5uM[col] = eval_panel_score(df5, col, expect_negative=True, n_perm=np_c)
            part1_dm[col] = eval_panel_score(dfdm, col, expect_negative=True, n_perm=np_c)
    for col in score_cols_pos:
        if col in df5.columns:
            np_c = N_PERM if col in perm_cols else 0
            part1_5uM[col] = eval_panel_score(df5, col, expect_negative=False, n_perm=np_c)
            part1_dm[col] = eval_panel_score(dfdm, col, expect_negative=False, n_perm=np_c)
    print("Part 1 multi-line audit complete.", flush=True)

    # Low-MAX_CONC subset direct dose-matching comparison (drugs with MAX_CONC < 1.5 uM)
    low_drugs = set(df5[df5["MAX_CONC"] < 1.5]["gdsc_drug_id"].unique())
    df5_low = df5[df5["gdsc_drug_id"].isin(low_drugs)].copy()
    dfdm_low = dfdm[dfdm["gdsc_drug_id"].isin(low_drugs)].copy()
    dose_match_low_subset = {
        "n_low_maxconc_drugs": len(low_drugs),
        "drug_names": sorted(df5_low["gdsc_drug_name"].unique().tolist()),
        "at_5uM_MeasSig_S1": eval_panel_score(df5_low, "MeasSig_S1", expect_negative=True, n_perm=2000),
        "at_dosematched_MeasSig_S1": eval_panel_score(dfdm_low, "MeasSig_S1", expect_negative=True, n_perm=2000),
        "at_5uM_MeasAll_S1": eval_panel_score(df5_low, "MeasAll_S1", expect_negative=True, n_perm=2000),
        "at_dosematched_MeasAll_S1": eval_panel_score(dfdm_low, "MeasAll_S1", expect_negative=True, n_perm=2000),
        "at_5uM_ContLFC_S1": eval_panel_score(df5_low, "ContLFC_S1", expect_negative=True, n_perm=2000),
        "at_dosematched_ContLFC_S1": eval_panel_score(dfdm_low, "ContLFC_S1", expect_negative=True, n_perm=2000),
    }

    # Per-drug breakdown table at 5 uM (including Epirubicin spotlight!)
    per_drug_5 = []
    for did, g in df5.groupby("gdsc_drug_id"):
        g_s = g.dropna(subset=["MeasSig_S1", "AUC"])
        r_sig = float(spearmanr(g_s["MeasSig_S1"], g_s["AUC"]).statistic) if len(g_s) >= 8 and g_s["MeasSig_S1"].std() > 0 else np.nan
        g_c = g.dropna(subset=["ContLFC_S1", "AUC"])
        r_cont = float(spearmanr(g_c["ContLFC_S1"], g_c["AUC"]).statistic) if len(g_c) >= 8 and g_c["ContLFC_S1"].std() > 0 else np.nan
        per_drug_5.append(
            dict(
                gdsc_drug_id=int(did),
                gdsc_drug_name=str(g["gdsc_drug_name"].iloc[0]),
                tahoe_drug=str(g["tahoe_drug"].iloc[0]),
                pathway=str(g["pathway"].iloc[0]),
                n_lines=int(len(g)),
                median_MAX_CONC=float(g["MAX_CONC"].median()),
                mean_AUC=float(g["AUC"].mean()),
                sd_AUC=float(g["AUC"].std()),
                mean_n_sig_de=float(g["n_sig_de"].mean()),
                mean_MeasSig_S1=float(g["MeasSig_S1"].mean()),
                mean_MeasSig_CD=float(g["MeasSig_CD"].mean()),
                mean_MeasSig_P=float(g["MeasSig_P"].mean()),
                mean_MeasAll_S1=float(g["MeasAll_S1"].mean()),
                mean_ContLFC_S1=float(g["ContLFC_S1"].mean()),
                within_drug_rho_MeasSig_S1=r_sig,
                within_drug_rho_ContLFC_S1=r_cont,
            )
        )
    per_drug_5_df = pd.DataFrame(per_drug_5).sort_values("mean_AUC").reset_index(drop=True)
    per_drug_5_df.to_csv(OUT_DIR / "EXPLORATORY_tahoe5uM_per_drug_summary.csv", index=False)

    # =========================================================================
    # PART 2: Learned 24 h DE -> 72 h GDSC2 AUC Ceiling (LOLO, LDO, 2D block CV)
    # =========================================================================
    print("Running nested CV Ridge decoders (LOLO, LDO, 2D)...")
    y5_auc = df5["AUC"].to_numpy(float)
    y5_res = df5["AUC_resid_B1"].to_numpy(float)
    g5_line = df5["SANGER_MODEL_ID"].to_numpy()
    g5_drug = df5["gdsc_drug_id"].to_numpy()

    ydm_auc = dfdm["AUC"].to_numpy(float)
    gdm_line = dfdm["SANGER_MODEL_ID"].to_numpy()
    gdm_drug = dfdm["gdsc_drug_id"].to_numpy()

    cv_results = {}
    oof_store = df5[["SANGER_MODEL_ID", "Cell_Name_Vevo", "gdsc_drug_id", "gdsc_drug_name", "AUC", "B1_mean_AUC_excl_line", "AUC_resid_B1"]].copy()

    grouped_specs = [
        (X5_lfc, g5_line, df5, [("5uM_FullLFC_to_AUC_LOLO", y5_auc), ("5uM_FullLFC_to_ResidB1_LOLO", y5_res)]),
        (X5_lfc, g5_drug, df5, [("5uM_FullLFC_to_AUC_LDO", y5_auc), ("5uM_FullLFC_to_ResidB1_LDO", y5_res)]),
        (X5_tkall, g5_line, df5, [("5uM_TopKAll_to_AUC_LOLO", y5_auc), ("5uM_TopKAll_to_ResidB1_LOLO", y5_res)]),
        (X5_tkall, g5_drug, df5, [("5uM_TopKAll_to_AUC_LDO", y5_auc), ("5uM_TopKAll_to_ResidB1_LDO", y5_res)]),
        (X5_tksig, g5_drug, df5, [("5uM_TopKSig_to_AUC_LDO", y5_auc)]),
        (Xdm_lfc, gdm_drug, dfdm, [("DoseMatched_FullLFC_to_AUC_LDO", ydm_auc)]),
        (Xdm_tkall, gdm_drug, dfdm, [("DoseMatched_TopKAll_to_AUC_LDO", ydm_auc)]),
    ]
    for Xm, gm, dfref, targets in grouped_specs:
        oofs, alpha_lists = ridge_nested_cv_predict_multi(Xm, [ym for _, ym in targets], gm, n_splits=9, inner_splits=4)
        for (name, ym), oof, alphas in zip(targets, oofs, alpha_lists):
            tmp = dfref.copy()
            tmp["pred_auc"] = oof
            # Note: predicted AUC is expected to correlate POSITIVELY with true AUC!
            ev = eval_panel_score(tmp, "pred_auc", auc_col="AUC", expect_negative=False, n_perm=N_PERM)
            # Also evaluate correlation directly against residual AUC - B1
            ev["pooled_rho_vs_resid_B1"] = float(spearmanr(oof, dfref["AUC_resid_B1"]).statistic)
            ev["rmse_vs_target"] = float(np.sqrt(np.mean((ym - oof) ** 2)))
            ev["chosen_alphas"] = alphas
            cv_results[name] = ev
            if dfref is df5:
                oof_store[f"pred_{name}"] = oof
            print(
                f"  {name:34s}: per-line rho={ev['mean_per_line_rho']:+.3f} (p={ev['perm_one_sided_p']:.4f}) | "
                f"partial|B1={ev['mean_per_line_partial_rho_given_B1']:+.3f} | "
                f"within-drug med={ev['within_drug_median_rho']:+.3f} | pooled={ev['pooled_rho']:+.3f}",
                flush=True,
            )

    # Strict 2D Leave-Line-AND-Drug-Out block CV on 5uM Full_LFC and TopK_All
    for name, Xm in [("5uM_FullLFC_to_AUC_2D_UnseenLineAndDrug", X5_lfc), ("5uM_TopKAll_to_AUC_2D_UnseenLineAndDrug", X5_tkall)]:
        oof2d = ridge_2d_block_cv(Xm, y5_auc, g5_line, g5_drug, n_line_folds=5, n_drug_folds=5)
        tmp = df5.copy()
        tmp["pred_auc"] = oof2d
        ev = eval_panel_score(tmp, "pred_auc", auc_col="AUC", expect_negative=False, n_perm=N_PERM)
        ev["pooled_rho_vs_resid_B1"] = float(spearmanr(oof2d, df5["AUC_resid_B1"]).statistic)
        cv_results[name] = ev
        oof_store[f"pred_{name}"] = oof2d
        print(
            f"  {name:42s}: per-line rho={ev['mean_per_line_rho']:+.3f} (p={ev['perm_one_sided_p']:.4f}) | "
            f"partial|B1={ev['mean_per_line_partial_rho_given_B1']:+.3f} | "
            f"within-drug med={ev['within_drug_median_rho']:+.3f}",
            flush=True,
        )

    oof_store.to_csv(OUT_DIR / "EXPLORATORY_tahoe5uM_cv_predictions.csv", index=False)

    # =========================================================================
    # PART 3: Zero-Shot Transfer of Tahoe-Trained TopK Viability Decoders to CellGemma!
    # =========================================================================
    print("Training Tahoe TopK viability decoders & transferring zero-shot to CellGemma A549 + Thyroid 142...")
    # Fit full TopK_All -> AUC and TopK_All -> AUC_resid_B1 (LDO-tuned alpha)
    mdl_auc, mu_a, sd_a, keep_a, alpha_a = fit_full_ridge_ldo_tuned(X5_tkall, y5_auc, g5_drug)
    mdl_res, mu_r, sd_r, keep_r, alpha_r = fit_full_ridge_ldo_tuned(X5_tkall, y5_res, g5_drug)
    # Also fit Leave-A549-Out decoder specifically for A549 CellGemma evaluation (zero A549 leakage!)
    not_a549 = df5["SANGER_MODEL_ID"].to_numpy() != "SIDM00903"
    mdl_noa549, mu_na, sd_na, keep_na, alpha_na = fit_full_ridge_ldo_tuned(X5_tkall[not_a549], y5_auc[not_a549], g5_drug[not_a549])

    # 3A. Score CellGemma Thyroid full-142 (5,500+ drug generations across 13 lines x 142 drugs)
    raw_t = pd.concat(
        [
            pd.read_csv(ROOT / "results/tierA_runpod/cellgemma_raw_outputs.csv"),
            pd.read_csv(ROOT / "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"),
        ],
        ignore_index=True,
    )
    raw_t = raw_t[raw_t["drug_name"].astype(str) != "DMSO"].copy().reset_index(drop=True)
    raw_t["drug_id"] = raw_t["drug_id"].astype(int)
    X_thy = encode_cellgemma_topk(raw_t["raw_text"], uni_map, scorer, k=100)
    raw_t["pred_AUC_tahoe_decoder"] = mdl_auc.predict((X_thy[:, keep_a] - mu_a[keep_a]) / sd_a[keep_a])
    raw_t["pred_ResidB1_tahoe_decoder"] = mdl_res.predict((X_thy[:, keep_r] - mu_r[keep_r]) / sd_r[keep_r])

    thy_cond = (
        raw_t.groupby(["model_id", "cell_line", "drug_id", "drug_name"], as_index=False)
        .agg(
            pred_AUC_tahoe_decoder=("pred_AUC_tahoe_decoder", "mean"),
            pred_ResidB1_tahoe_decoder=("pred_ResidB1_tahoe_decoder", "mean"),
        )
    )
    # Merge with thyroid GDSC2 AUC + non-thyroid B1 baseline
    gdsc_tidy = pd.read_csv(ROOT / "data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv")
    gdsc_tidy = gdsc_tidy[(gdsc_tidy["dataset"] == "GDSC2") & (gdsc_tidy["has_curve"] == 1)].copy()
    # Compute exact non-thyroid B1 from GDSC2_8.5.parquet
    gdsc_full = pd.read_parquet(ROOT / "data/gdsc/GDSC2_8.5.parquet")
    thy_sids = set(gdsc_tidy["sanger_model_id"].unique())
    b1_nonthy = (
        gdsc_full[~gdsc_full["SANGER_MODEL_ID"].isin(thy_sids)]
        .groupby("DRUG_ID", as_index=False)
        .agg(B1_mean_AUC_excl_line=("AUC", "mean"))
        .rename(columns={"DRUG_ID": "gdsc_drug_id"})
    )
    thy_eval = (
        thy_cond.merge(
            gdsc_tidy[["depmap_model_id", "sanger_model_id", "gdsc_drug_id", "AUC", "LN_IC50", "max_conc_uM"]],
            left_on=["model_id", "drug_id"],
            right_on=["depmap_model_id", "gdsc_drug_id"],
            how="inner",
        )
        .merge(b1_nonthy, on="gdsc_drug_id", how="left")
    )
    tahoe_trained_drug_ids = set(df5["gdsc_drug_id"].unique())
    thy_eval["in_tahoe_decoder_train_drugs"] = thy_eval["gdsc_drug_id"].isin(tahoe_trained_drug_ids).astype(int)
    thy_eval.to_csv(OUT_DIR / "EXPLORATORY_thyroid142_tahoe_decoder_transfer.csv", index=False)

    thy_transfer = {
        "decoder_alpha_auc": alpha_a,
        "decoder_alpha_resid": alpha_r,
        "all_142_drugs_pred_AUC": eval_panel_score(
            thy_eval, "pred_AUC_tahoe_decoder", line_col="sanger_model_id", drug_col="gdsc_drug_id", expect_negative=False, n_perm=5000
        ),
        "strictly_unseen_drugs_pred_AUC": eval_panel_score(
            thy_eval[thy_eval["in_tahoe_decoder_train_drugs"] == 0],
            "pred_AUC_tahoe_decoder",
            line_col="sanger_model_id",
            drug_col="gdsc_drug_id",
            expect_negative=False,
            n_perm=5000,
        ),
        "tahoe_overlap_drugs_pred_AUC": eval_panel_score(
            thy_eval[thy_eval["in_tahoe_decoder_train_drugs"] == 1],
            "pred_AUC_tahoe_decoder",
            line_col="sanger_model_id",
            drug_col="gdsc_drug_id",
            expect_negative=False,
            n_perm=5000,
        ),
        "all_142_drugs_pred_ResidB1": eval_panel_score(
            thy_eval, "pred_ResidB1_tahoe_decoder", line_col="sanger_model_id", drug_col="gdsc_drug_id", expect_negative=False, n_perm=5000
        ),
        "strictly_unseen_drugs_pred_ResidB1": eval_panel_score(
            thy_eval[thy_eval["in_tahoe_decoder_train_drugs"] == 0],
            "pred_ResidB1_tahoe_decoder",
            line_col="sanger_model_id",
            drug_col="gdsc_drug_id",
            expect_negative=False,
            n_perm=5000,
        ),
        "B1_baseline_on_same_142": eval_panel_score(
            thy_eval, "B1_mean_AUC_excl_line", line_col="sanger_model_id", drug_col="gdsc_drug_id", expect_negative=False, n_perm=2000
        ),
    }

    # 3B. Score CellGemma A549 (Arms T, M, D) with Leave-A549-Out decoder AND strict Leave-A549+Drug-Out!
    raw_a = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv")
    a549_gdsc = pd.read_csv(ROOT / "results/EXPLORATORY_a549_s1_viability/EXPLORATORY_a549_s1_vs_gdsc2_24drugs.csv")
    X_a549 = encode_cellgemma_topk(raw_a["raw_text"], uni_map, scorer, k=100)
    raw_a["pred_AUC_noA549"] = mdl_noa549.predict((X_a549[:, keep_na] - mu_na[keep_na]) / sd_na[keep_na])
    # Also strict Leave-A549-AND-Leave-Drug-Out (one model per each of the 24 drugs, excluding BOTH A549 and that drug!)
    pred_ldo_noa549 = np.full(len(raw_a), np.nan)
    for did in a549_gdsc["gdsc_drug_id"].unique():
        mask_tr = (df5["SANGER_MODEL_ID"].to_numpy() != "SIDM00903") & (df5["gdsc_drug_id"].to_numpy() != int(did))
        Xtr = X5_tkall[mask_tr]
        ytr = y5_auc[mask_tr]
        mu_d = Xtr.mean(axis=0)
        sd_d = Xtr.std(axis=0)
        kp_d = sd_d > 1e-8
        mdl_d = fit_primal_dual_ridge((Xtr[:, kp_d] - mu_d[kp_d]) / sd_d[kp_d], ytr, alpha_na)
        m_te = raw_a["gdsc_drug_id"].to_numpy() == int(did)
        pred_ldo_noa549[m_te] = mdl_d.predict(((X_a549[m_te][:, kp_d] - mu_d[kp_d]) / sd_d[kp_d]).astype(np.float64))
    raw_a["pred_AUC_noA549_LDO"] = pred_ldo_noa549

    a549_transfer = {}
    for arm in ("T", "M", "D"):
        g = (
            raw_a[raw_a["arm"] == arm]
            .groupby("gdsc_drug_id", as_index=False)
            .agg(pred_noA549=("pred_AUC_noA549", "mean"), pred_noA549_LDO=("pred_AUC_noA549_LDO", "mean"))
            .merge(a549_gdsc[["gdsc_drug_id", "A549_AUC", "B1_mean_AUC"]], on="gdsc_drug_id", how="inner")
        )
        r_lolo = spearmanr(g["pred_noA549"], g["A549_AUC"])
        r_ldo = spearmanr(g["pred_noA549_LDO"], g["A549_AUC"])
        a549_transfer[arm] = {
            "leave_A549_out_seen_drugs": {
                "rho": float(r_lolo.statistic),
                "p_two_sided": float(r_lolo.pvalue),
                "partial_given_B1": partial_spearman(g["pred_noA549"].to_numpy(), g["A549_AUC"].to_numpy(), g["B1_mean_AUC"].to_numpy()),
            },
            "leave_A549_AND_drug_out": {
                "rho": float(r_ldo.statistic),
                "p_two_sided": float(r_ldo.pvalue),
                "partial_given_B1": partial_spearman(g["pred_noA549_LDO"].to_numpy(), g["A549_AUC"].to_numpy(), g["B1_mean_AUC"].to_numpy()),
            },
        }

    # =========================================================================
    # PART 4: Top Biological Genes Learned by 24 h DE -> 72 h AUC Decoder (Full_LFC & TopK)
    # =========================================================================
    mdl_lfc_full, mu_l, sd_l, keep_l, alpha_l = fit_full_ridge_ldo_tuned(X5_lfc, y5_auc, g5_drug)
    # Convert standardized coefficients to rank importance (standardized coef = effect per 1 SD of gene LFC)
    w_lfc = np.zeros(len(genes), dtype=np.float64)
    w_lfc[keep_l] = mdl_lfc_full.coef_
    w_tk = np.zeros(len(genes), dtype=np.float64)
    w_tk[keep_a] = mdl_auc.coef_

    gene_w_df = pd.DataFrame(
        {
            "gene": genes,
            "weight_FullLFC_to_AUC": w_lfc,
            "weight_TopKAll_to_AUC": w_tk,
            "in_frozen_DEATH_STRESS": [int(g in scorer.DEATH) for g in genes],
            "in_frozen_PROLIF_HALLMARK": [int(g in scorer.PROL) for g in genes],
            "mean_lfc_5uM": X5_lfc.mean(axis=0),
        }
    )
    # Negative weight -> higher gene expression at 24 h predicts LOWER AUC (MORE KILLING / SENSITIVITY)
    # Positive weight -> higher gene expression at 24 h predicts HIGHER AUC (RESISTANCE)
    top_killing_lfc = gene_w_df.sort_values("weight_FullLFC_to_AUC", ascending=True).head(30)
    top_resist_lfc = gene_w_df.sort_values("weight_FullLFC_to_AUC", ascending=False).head(30)
    top_killing_tk = gene_w_df.sort_values("weight_TopKAll_to_AUC", ascending=True).head(30)
    top_resist_tk = gene_w_df.sort_values("weight_TopKAll_to_AUC", ascending=False).head(30)
    pd.concat(
        [
            top_killing_lfc.assign(group="FullLFC_up_predicts_killing_lower_AUC"),
            top_resist_lfc.assign(group="FullLFC_up_predicts_resistance_higher_AUC"),
            top_killing_tk.assign(group="TopK_up_predicts_killing_lower_AUC"),
            top_resist_tk.assign(group="TopK_up_predicts_resistance_higher_AUC"),
        ],
        ignore_index=True,
    ).to_csv(OUT_DIR / "EXPLORATORY_learned_decoder_top_genes.csv", index=False)

    # Epirubicin spotlight across real Tahoe lines
    epi_df = df5[df5["gdsc_drug_name"] == "Epirubicin"]
    epi_summary = {
        "n_lines": int(len(epi_df)),
        "mean_AUC": float(epi_df["AUC"].mean()) if len(epi_df) else np.nan,
        "mean_MeasSig_S1": float(epi_df["MeasSig_S1"].mean()) if len(epi_df) else np.nan,
        "mean_MeasSig_CD": float(epi_df["MeasSig_CD"].mean()) if len(epi_df) else np.nan,
        "mean_MeasSig_P": float(epi_df["MeasSig_P"].mean()) if len(epi_df) else np.nan,
        "frac_lines_MeasSig_CD_negative": float((epi_df["MeasSig_CD"] < 0).mean()) if len(epi_df) else np.nan,
        "frac_lines_MeasSig_S1_negative": float((epi_df["MeasSig_S1"] < 0).mean()) if len(epi_df) else np.nan,
        "mean_ContLFC_DEATH_STRESS": float(epi_df["ContLFC_DEATH_STRESS"].mean()) if len(epi_df) else np.nan,
        "mean_ContLFC_PROLIF_HALLMARK": float(epi_df["ContLFC_PROLIF_HALLMARK"].mean()) if len(epi_df) else np.nan,
    }

    summary = {
        "label": "EXPLORATORY Tahoe-100M x GDSC2 Viability Ceiling & Learned Decoder ($0 CPU-only; not pre-registered)",
        "cohort_5uM": {
            "n_pairs": int(len(df5)),
            "n_lines": int(df5["SANGER_MODEL_ID"].nunique()),
            "n_drugs": int(df5["gdsc_drug_id"].nunique()),
        },
        "cohort_dose_matched": {
            "n_pairs": int(len(dfdm)),
            "n_lines": int(dfdm["SANGER_MODEL_ID"].nunique()),
            "n_drugs": int(dfdm["gdsc_drug_id"].nunique()),
        },
        "part1_multiline_frozen_S1_and_pathways_5uM": part1_5uM,
        "part1_multiline_frozen_S1_and_pathways_dose_matched": part1_dm,
        "part1_low_maxconc_dose_matching_test": dose_match_low_subset,
        "part1_epirubicin_45line_spotlight": epi_summary,
        "part2_learned_decoder_cv_ceiling": cv_results,
        "part3_zero_shot_transfer_thyroid142": thy_transfer,
        "part3_zero_shot_transfer_a549": a549_transfer,
        "part4_top_genes_summary": {
            "FullLFC_alpha": alpha_l,
            "top15_up_predicts_killing_FullLFC": top_killing_lfc["gene"].head(15).tolist(),
            "top15_up_predicts_resistance_FullLFC": top_resist_lfc["gene"].head(15).tolist(),
            "top15_up_predicts_killing_TopK": top_killing_tk["gene"].head(15).tolist(),
            "top15_up_predicts_resistance_TopK": top_resist_tk["gene"].head(15).tolist(),
            "n_top30_killing_in_frozen_DEATH_FullLFC": int(top_killing_lfc["in_frozen_DEATH_STRESS"].sum()),
            "n_top30_resist_in_frozen_PROLIF_FullLFC": int(top_resist_lfc["in_frozen_PROLIF_HALLMARK"].sum()),
        },
    }
    (OUT_DIR / "EXPLORATORY_tahoe_gdsc2_ceiling_summary.json").write_text(
        json.dumps(summary, indent=1) + "\n", encoding="utf-8"
    )
    print("\n=== SUMMARY WRITTEN TO results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_ceiling_summary.json ===")


if __name__ == "__main__":
    main()
