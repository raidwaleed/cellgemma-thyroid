#!/usr/bin/env python3
"""EXPLORATORY diagnostic (post-PRE-REGISTRATION III, $0 CPU-only):
Decompose the chain (Predicted Genes -> S1 -> GDSC2 AUC) on A549 (SIDM00903 / ACH-000681)
across the 24 Tahoe-matched GDSC2 drugs at 5 uM.

Strictly labelled EXPLORATORY; never modifies any frozen file or pre-registration.
Reuses frozen scripts/score_cellgemma_outputs.py and data/genesets/preregistered_genesets_frozen.json
after SHA-256 verification.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_FROZEN = {
    "scripts/score_cellgemma_outputs.py": "3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05",
    "data/genesets/preregistered_genesets_frozen.json": "e7b2bed870af05d13dae381d78db6eb7b9188204f25480b236ccd996b7f01176",
}
A549_SANGER_ID = "SIDM00903"
A549_MODEL_ID = "ACH-000681"
PERM_SEED = 20261210
N_PERM = 10_000


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_frozen_scorer():
    for rel, exp in EXPECTED_FROZEN.items():
        got = sha256_file(ROOT / rel)
        assert got == exp, f"Frozen SHA-256 mismatch for {rel}: {got} != {exp}"
    spec = importlib.util.spec_from_file_location("frozen_scorer", str(ROOT / "scripts/score_cellgemma_outputs.py"))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def score_gene_lists(up: list[str], dn: list[str], scorer) -> dict:
    if len(up) < scorer.MIN_DIR or len(dn) < scorer.MIN_DIR:
        return dict(CD=np.nan, P=np.nan, S1=np.nan, P_alt=np.nan, S1_alt=np.nan, n_up=len(up), n_down=len(dn))
    U = up[: scorer.K]
    D = dn[: scorer.K]
    cd = scorer.frac(U, scorer.DEATH) - scorer.frac(D, scorer.DEATH)
    p = scorer.frac(D, scorer.PROL) - scorer.frac(U, scorer.PROL)
    pa = scorer.frac(D, scorer.PROL_ALT) - scorer.frac(U, scorer.PROL_ALT)
    return dict(CD=cd, P=p, S1=cd + p, P_alt=pa, S1_alt=cd + pa, n_up=len(up), n_down=len(dn))


def spearman_perm_one_sided(x: np.ndarray, y: np.ndarray, expect_negative: bool, seed: int = PERM_SEED) -> dict:
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[mask], y[mask]
    n = len(xv)
    if n < 3 or np.std(xv) == 0 or np.std(yv) == 0:
        return dict(n=int(n), rho=float("nan"), p_two_sided=float("nan"), p_perm_one_sided=float("nan"))
    res = spearmanr(xv, yv)
    rho = float(res.statistic)
    p_two = float(res.pvalue)
    rx = rankdata(xv)
    ry = rankdata(yv)
    rx = (rx - rx.mean()) / rx.std()
    ry = (ry - ry.mean()) / ry.std()
    rng = np.random.default_rng(seed)
    n_ext = 0
    for _ in range(N_PERM):
        pr = float(np.dot(rx, rng.permutation(ry)) / n)
        if (expect_negative and pr <= rho + 1e-15) or ((not expect_negative) and pr >= rho - 1e-15):
            n_ext += 1
    return dict(n=int(n), rho=rho, p_two_sided=p_two, p_perm_one_sided=float((1 + n_ext) / (1 + N_PERM)))


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> dict:
    mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    xv, yv, zv = x[mask], y[mask], z[mask]
    n = len(xv)
    if n < 4:
        return dict(n=int(n), partial_rho=float("nan"), p_two_sided=float("nan"))
    rx, ry, rz = rankdata(xv), rankdata(yv), rankdata(zv)
    # OLS residuals of rx and ry on rz
    rz_c = rz - rz.mean()
    denom = float(np.dot(rz_c, rz_c))
    bx = float(np.dot(rz_c, rx - rx.mean()) / denom)
    by = float(np.dot(rz_c, ry - ry.mean()) / denom)
    ex = (rx - rx.mean()) - bx * rz_c
    ey = (ry - ry.mean()) - by * rz_c
    if np.std(ex) == 0 or np.std(ey) == 0:
        return dict(n=int(n), partial_rho=float("nan"), p_two_sided=float("nan"))
    res = spearmanr(ex, ey)
    return dict(n=int(n), partial_rho=float(res.statistic), p_two_sided=float(res.pvalue))


def main() -> None:
    scorer = load_frozen_scorer()

    drugs_path = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"
    raw_path = ROOT / "results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv"
    truth_path = ROOT / "results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
    gdsc_path = ROOT / "data/gdsc/GDSC2_fitted_dose_response_27Oct23.xlsx"

    drugs = pd.read_csv(drugs_path).sort_values("tahoe_drug").reset_index(drop=True)
    drug_ids = set(drugs["gdsc_drug_id"].astype(int).tolist())

    # 1. Load GDSC2 8.5 strictly by SANGER_MODEL_ID == SIDM00903 (streaming read_only for speed)
    import openpyxl

    wb = openpyxl.load_workbook(gdsc_path, read_only=True, data_only=True)
    ws = wb.active
    rows_iter = ws.iter_rows(values_only=True)
    hdr = list(next(rows_iter))
    idx_drug = hdr.index("DRUG_ID")
    idx_sid = hdr.index("SANGER_MODEL_ID")
    idx_cell = hdr.index("CELL_LINE_NAME")
    idx_auc = hdr.index("AUC")
    idx_ic50 = hdr.index("LN_IC50")
    idx_z = hdr.index("Z_SCORE")
    idx_rmse = hdr.index("RMSE")
    idx_maxc = hdr.index("MAX_CONC")
    kept = []
    for row in rows_iter:
        did = row[idx_drug]
        if did is not None and int(did) in drug_ids:
            kept.append(
                (
                    int(did),
                    str(row[idx_sid]) if row[idx_sid] is not None else "",
                    str(row[idx_cell]) if row[idx_cell] is not None else "",
                    float(row[idx_auc]) if row[idx_auc] is not None else np.nan,
                    float(row[idx_ic50]) if row[idx_ic50] is not None else np.nan,
                    float(row[idx_z]) if row[idx_z] is not None else np.nan,
                    float(row[idx_rmse]) if row[idx_rmse] is not None else np.nan,
                    float(row[idx_maxc]) if row[idx_maxc] is not None else np.nan,
                )
            )
    wb.close()
    sub_all = pd.DataFrame(
        kept,
        columns=["DRUG_ID", "SANGER_MODEL_ID", "CELL_LINE_NAME", "AUC", "LN_IC50", "Z_SCORE", "RMSE", "MAX_CONC"],
    )

    a549_rows = sub_all[sub_all["SANGER_MODEL_ID"] == A549_SANGER_ID].copy()
    assert a549_rows["CELL_LINE_NAME"].str.upper().nunique() == 1 and a549_rows["CELL_LINE_NAME"].iloc[0].upper() == "A549"

    # Check duplicates per DRUG_ID on A549
    dup_counts = a549_rows.groupby("DRUG_ID").size()
    a549_agg = (
        a549_rows.groupby("DRUG_ID", as_index=False)
        .agg(
            n_curves_a549=("AUC", "count"),
            A549_AUC=("AUC", "mean"),
            A549_LN_IC50=("LN_IC50", "mean"),
            A549_Z_SCORE=("Z_SCORE", "mean"),
            A549_RMSE=("RMSE", "mean"),
            A549_MAX_CONC=("MAX_CONC", "mean"),
        )
        .rename(columns={"DRUG_ID": "gdsc_drug_id"})
    )

    # Non-A549 pan-cancer potency baseline B1 (mean AUC across all other GDSC2 lines)
    other_rows = sub_all[sub_all["SANGER_MODEL_ID"] != A549_SANGER_ID]
    b1_agg = (
        other_rows.groupby("DRUG_ID", as_index=False)
        .agg(B1_mean_AUC=("AUC", "mean"), B1_n_lines=("SANGER_MODEL_ID", "nunique"))
        .rename(columns={"DRUG_ID": "gdsc_drug_id"})
    )

    # 2. Score all 720 CellGemma A549 generations with frozen score_row()
    raw = pd.read_csv(raw_path)
    assert len(raw) == 720
    sc = pd.DataFrame([scorer.score_row(t) for t in raw["raw_text"]])
    gen_scored = pd.concat([raw.drop(columns=["raw_text"]), sc], axis=1)

    arm_aggs = {}
    for arm in ("T", "M", "D"):
        a = (
            gen_scored[gen_scored["arm"] == arm]
            .groupby("tahoe_drug", as_index=False)
            .agg(
                **{
                    f"{arm}_S1": ("S1", "mean"),
                    f"{arm}_S1_sd": ("S1", "std"),
                    f"{arm}_CD": ("CD", "mean"),
                    f"{arm}_P": ("P", "mean"),
                    f"{arm}_S1_alt": ("S1_alt", "mean"),
                }
            )
        )
        arm_aggs[arm] = a

    # 3. Score measured Tahoe A549 5 uM DE gene lists with the EXACT same frozen gene sets (K=100)
    truth = pd.read_parquet(truth_path)
    truth["gene_upper"] = truth["gene_name"].astype(str).str.strip().str.upper()
    meas_sig_rows = []
    meas_all_rows = []
    for tdrug, g in truth.groupby("tahoe_drug"):
        # Significant (padj < 0.05) up/down ranked by log2FoldChange (same §3 definition as PREREG_INPUT_SHIFT)
        sig = g[g["padj"].notna() & (g["padj"] < 0.05) & g["log2FoldChange"].notna()]
        up_sig = sig[sig["log2FoldChange"] > 0].sort_values("log2FoldChange", ascending=False)["gene_upper"].tolist()
        dn_sig = sig[sig["log2FoldChange"] < 0].sort_values("log2FoldChange", ascending=True)["gene_upper"].tolist()
        r_sig = score_gene_lists(up_sig, dn_sig, scorer)
        meas_sig_rows.append(
            dict(tahoe_drug=tdrug, **{f"MeasSig_{k}": v for k, v in r_sig.items()})
        )
        # Unfiltered top-100 up/down by log2FoldChange (sensitivity check)
        fin = g[g["log2FoldChange"].notna()]
        up_all = fin[fin["log2FoldChange"] > 0].sort_values("log2FoldChange", ascending=False)["gene_upper"].tolist()
        dn_all = fin[fin["log2FoldChange"] < 0].sort_values("log2FoldChange", ascending=True)["gene_upper"].tolist()
        r_all = score_gene_lists(up_all, dn_all, scorer)
        meas_all_rows.append(
            dict(tahoe_drug=tdrug, **{f"MeasAll_{k}": v for k, v in r_all.items()})
        )

    tbl = drugs[["tahoe_drug", "gdsc_drug_id", "panel_drug_name", "pathway_group", "seen_tier"]].copy()
    tbl = tbl.merge(a549_agg, on="gdsc_drug_id", how="left").merge(b1_agg, on="gdsc_drug_id", how="left")
    for arm in ("T", "M", "D"):
        tbl = tbl.merge(arm_aggs[arm], on="tahoe_drug", how="left")
    tbl = tbl.merge(pd.DataFrame(meas_sig_rows), on="tahoe_drug", how="left")
    tbl = tbl.merge(pd.DataFrame(meas_all_rows), on="tahoe_drug", how="left")

    matched = tbl[tbl["A549_AUC"].notna()].copy()
    missing_drugs = tbl.loc[tbl["A549_AUC"].isna(), ["tahoe_drug", "gdsc_drug_id", "panel_drug_name"]].to_dict("records")

    auc = matched["A549_AUC"].to_numpy(dtype=float)
    ln_ic50 = matched["A549_LN_IC50"].to_numpy(dtype=float)
    b1 = matched["B1_mean_AUC"].to_numpy(dtype=float)

    # Link A: Does CellGemma S1/CD/P agree with Measured Tahoe S1/CD/P across all 24 drugs?
    link_gene_to_s1 = {}
    for arm in ("T", "M", "D"):
        link_gene_to_s1[arm] = {}
        for metric in ("S1", "CD", "P"):
            link_gene_to_s1[arm][metric] = spearman_perm_one_sided(
                tbl[f"{arm}_{metric}"].to_numpy(dtype=float),
                tbl[f"MeasSig_{metric}"].to_numpy(dtype=float),
                expect_negative=False,
            )

    # Also check Arm-to-Arm S1 consistency (T vs M, M vs D)
    arm_s1_agreement = {
        "T_vs_M_S1": spearman_perm_one_sided(tbl["T_S1"].to_numpy(float), tbl["M_S1"].to_numpy(float), expect_negative=False),
        "M_vs_D_S1": spearman_perm_one_sided(tbl["M_S1"].to_numpy(float), tbl["D_S1"].to_numpy(float), expect_negative=False),
        "T_vs_D_S1": spearman_perm_one_sided(tbl["T_S1"].to_numpy(float), tbl["D_S1"].to_numpy(float), expect_negative=False),
    }

    # Link B: Does S1 (from Arms T/M/D OR Measured Tahoe DE) predict A549 GDSC2 AUC?
    vs_auc = {
        "B1_potency_vs_A549_AUC": spearman_perm_one_sided(b1, auc, expect_negative=False),
    }
    for src in ("T", "M", "D", "MeasSig", "MeasAll"):
        vs_auc[src] = {}
        for metric in ("S1", "CD", "P", "S1_alt"):
            arr = matched[f"{src}_{metric}"].to_numpy(dtype=float)
            vs_auc[src][metric] = {
                "vs_AUC": spearman_perm_one_sided(arr, auc, expect_negative=True),
                "vs_AUC_partial_given_B1": partial_spearman(arr, auc, b1),
                "vs_LN_IC50": spearman_perm_one_sided(arr, ln_ic50, expect_negative=True),
            }

    out_dir = ROOT / "results/EXPLORATORY_a549_s1_viability"
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_path = out_dir / "EXPLORATORY_a549_s1_vs_gdsc2_24drugs.csv"
    gen_path = out_dir / "EXPLORATORY_a549_per_generation_s1.csv"
    sum_path = out_dir / "EXPLORATORY_a549_s1_summary.json"

    tbl.to_csv(tbl_path, index=False)
    gen_scored.to_csv(gen_path, index=False)

    summary = {
        "label": "EXPLORATORY (post-PRE-REGISTRATION III; not pre-registered; $0 CPU-only)",
        "cell_line": "A549",
        "model_id": A549_MODEL_ID,
        "sanger_model_id": A549_SANGER_ID,
        "gdsc2_source_sha256": sha256_file(gdsc_path),
        "n_drugs_panel_input_shift": len(tbl),
        "n_drugs_with_a549_gdsc2_auc": len(matched),
        "drugs_missing_a549_gdsc2": missing_drugs,
        "a549_duplicate_drug_ids": {int(k): int(v) for k, v in dup_counts[dup_counts > 1].items()},
        "arm_s1_means_all24": {
            src: {
                m: float(tbl[f"{src}_{m}"].mean())
                for m in ("S1", "CD", "P", "S1_alt")
            }
            for src in ("T", "M", "D", "MeasSig", "MeasAll")
        },
        "arm_s1_agreement": arm_s1_agreement,
        "link_cellgemma_vs_measured_tahoe_s1": link_gene_to_s1,
        "link_s1_vs_a549_gdsc2_auc": vs_auc,
    }
    sum_path.write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
