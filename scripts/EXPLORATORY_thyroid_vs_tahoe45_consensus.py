#!/usr/bin/env python3
"""EXPLORATORY ($0 CPU-only): Compare CellGemma's unseen-thyroid (13 DepMap-bulk lines) predicted 5 uM
gene lists against the 45-line non-thyroid Tahoe-100M pan-cancer consensus DE across all 29 shared drugs,
plus extract exact top-100 DEATH_STRESS / PROLIF_HALLMARK gene frequencies for Epirubicin, Dinaciclib,
and Palbociclib (both real Tahoe 45-line 5 uM / 0.5 uM and CellGemma thyroid).

Strictly labelled EXPLORATORY; touches ZERO frozen files.
"""
from __future__ import annotations

import importlib.util
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/tahoe_gdsc2_cache"
)
OUT_DIR = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    spec = importlib.util.spec_from_file_location("sc", str(ROOT / "scripts/score_cellgemma_outputs.py"))
    sc = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(sc)

    df = pd.read_csv(OUT_DIR / "EXPLORATORY_tahoe_gdsc2_measured_scores.csv")
    d5 = df[df["is_5uM_cohort"] == 1].reset_index(drop=True)
    z = np.load(SCRATCH / "tahoe_gdsc2_matrices.npz", allow_pickle=False)
    genes = [str(g) for g in z["genes"].tolist()]
    uni_map = {g: i for i, g in enumerate(genes)}
    lfc_all = z["lfc"]
    lfc5 = lfc_all[df["is_5uM_cohort"].to_numpy() == 1]

    # Pan-cancer 45-line consensus LFC for each of the 29 shared thyroid drugs
    drugs_29 = sorted(d5[d5["in_thyroid_panel_142"] == 1]["gdsc_drug_id"].unique().tolist())
    consensus = {}
    for did in drugs_29:
        m = d5["gdsc_drug_id"].to_numpy() == did
        consensus[int(did)] = lfc5[m].mean(axis=0)

    # Baseline G (mean_delta_global)
    mdg = {k.upper(): float(v) for k, v in json.loads((ROOT / "data/cellgemma_assets/tahoe/mean_delta_global.json").read_text()).items()}
    g_up = [k for k, v in sorted(mdg.items(), key=lambda kv: -kv[1]) if v > 0 and k in uni_map][:100]
    g_dn = [k for k, v in sorted(mdg.items(), key=lambda kv: kv[1]) if v < 0 and k in uni_map][:100]

    raw = pd.concat(
        [
            pd.read_csv(ROOT / "results/tierA_runpod/cellgemma_raw_outputs.csv"),
            pd.read_csv(ROOT / "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"),
        ],
        ignore_index=True,
    )
    raw = raw[raw["drug_name"].astype(str) != "DMSO"].copy()
    raw["drug_id"] = raw["drug_id"].astype(int)
    raw29 = raw[raw["drug_id"].isin(set(consensus.keys()))].copy()

    def m1_score(up: list[str], dn: list[str], ref_lfc: np.ndarray) -> float:
        if len(up) < 20 or len(dn) < 20:
            return np.nan
        u_ok = [ref_lfc[uni_map[g]] > 0 for g in up[:100] if g in uni_map and ref_lfc[uni_map[g]] != 0]
        d_ok = [ref_lfc[uni_map[g]] < 0 for g in dn[:100] if g in uni_map and ref_lfc[uni_map[g]] != 0]
        if not u_ok or not d_ok:
            return np.nan
        return float(0.5 * (np.mean(u_ok) + np.mean(d_ok)))

    # Link to A549 C1 drop where available (24 drugs)
    a549_pd = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_drug_metrics.csv")
    d24 = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv")[["gdsc_drug_id", "tahoe_drug"]]
    a549_m = a549_pd.merge(d24, on="tahoe_drug", how="inner")[["gdsc_drug_id", "M_M1", "D_M1", "diff_C1_M1"]]

    rows = []
    for did, g_ref in consensus.items():
        g_m1 = m1_score(g_up, g_dn, g_ref)
        sub = raw29[raw29["drug_id"] == did]
        dname = str(sub["drug_name"].iloc[0])
        m1s = [m1_score(*sc.parse(t), g_ref) for t in sub["raw_text"]]
        rows.append(
            dict(
                gdsc_drug_id=int(did),
                drug_name=dname,
                n_gens=int(len(m1s)),
                n_scored=int(np.isfinite(m1s).sum()),
                G_M1_vs_tahoe45=g_m1,
                Thyroid13_M1_vs_tahoe45=float(np.nanmean(m1s)),
                Thyroid13_M1_sd=float(np.nanstd(m1s)),
                delta_Thyroid_minus_G=float(np.nanmean(m1s) - g_m1),
            )
        )
    res = pd.DataFrame(rows).merge(a549_m, on="gdsc_drug_id", how="left").sort_values("Thyroid13_M1_vs_tahoe45", ascending=False)
    res.to_csv(OUT_DIR / "EXPLORATORY_thyroid13_vs_tahoe45_consensus_29drugs.csv", index=False)

    # Check correlation between unseen-thyroid M1 and A549 Arm D M1 / C1 drop across the 24 shared drugs
    ov24 = res.dropna(subset=["D_M1"]).copy()
    r_d = spearmanr(ov24["Thyroid13_M1_vs_tahoe45"], ov24["D_M1"])
    r_c1 = spearmanr(ov24["Thyroid13_M1_vs_tahoe45"], ov24["diff_C1_M1"])

    # Epirubicin / Dinaciclib / Palbociclib gene-level molecular spotlight
    spotlight = {}
    d_idx = [i for i, g in enumerate(genes) if g in sc.DEATH]
    p_idx = [i for i, g in enumerate(genes) if g in sc.PROL]
    for drug in ["Epirubicin", "Dinaciclib", "Palbociclib"]:
        m5 = (df["gdsc_drug_name"] == drug) & (df["is_5uM_cohort"] == 1)
        ml = (df["gdsc_drug_name"] == drug) & (df["is_5uM_cohort"] == 0)
        v5 = lfc_all[m5.to_numpy()].mean(axis=0)
        entry = {
            "tahoe45_5uM_n_lines": int(m5.sum()),
            "tahoe45_5uM_mean_AUC": float(df.loc[m5, "AUC"].mean()),
            "tahoe45_5uM_MeasSig_S1": float(df.loc[m5, "MeasSig_S1"].mean()),
            "tahoe45_5uM_DEATH_top5_UP": [[genes[i], round(float(v5[i]), 3)] for i in sorted(d_idx, key=lambda i: -v5[i])[:5]],
            "tahoe45_5uM_DEATH_top5_DN": [[genes[i], round(float(v5[i]), 3)] for i in sorted(d_idx, key=lambda i: v5[i])[:5]],
            "tahoe45_5uM_PROL_top5_DN": [[genes[i], round(float(v5[i]), 3)] for i in sorted(p_idx, key=lambda i: v5[i])[:5]],
            "tahoe45_5uM_PROL_top5_UP": [[genes[i], round(float(v5[i]), 3)] for i in sorted(p_idx, key=lambda i: -v5[i])[:5]],
        }
        if ml.sum() > 0:
            vl = lfc_all[ml.to_numpy()].mean(axis=0)
            entry["tahoe45_low_conc_uM"] = float(df.loc[ml, "target_conc"].iloc[0])
            entry["tahoe45_low_MeasSig_S1"] = float(df.loc[ml, "MeasSig_S1"].mean())
            entry["tahoe45_low_DEATH_top5_UP"] = [[genes[i], round(float(vl[i]), 3)] for i in sorted(d_idx, key=lambda i: -vl[i])[:5]]
            entry["tahoe45_low_DEATH_top5_DN"] = [[genes[i], round(float(vl[i]), 3)] for i in sorted(d_idx, key=lambda i: vl[i])[:5]]
        sub_t = raw[raw["drug_name"] == drug]
        du, dd, pu, pd_c = Counter(), Counter(), Counter(), Counter()
        for t in sub_t["raw_text"]:
            up, dn = sc.parse(t)
            for g in up[:100]:
                if g in sc.DEATH:
                    du[g] += 1
                if g in sc.PROL:
                    pu[g] += 1
            for g in dn[:100]:
                if g in sc.DEATH:
                    dd[g] += 1
                if g in sc.PROL:
                    pd_c[g] += 1
        entry["thyroid_cellgemma_n_gens"] = int(len(sub_t))
        entry["thyroid_cellgemma_DEATH_top6_UP"] = du.most_common(6)
        entry["thyroid_cellgemma_DEATH_top6_DN"] = dd.most_common(6)
        entry["thyroid_cellgemma_PROL_top6_DN"] = pd_c.most_common(6)
        entry["thyroid_cellgemma_PROL_top6_UP"] = pu.most_common(6)
        spotlight[drug] = entry

    summary = {
        "label": "EXPLORATORY unseen-thyroid vs 45-line Tahoe consensus M1 & Pol-II shutdown spotlight ($0 CPU-only)",
        "n_drugs_shared": int(len(res)),
        "mean_Thyroid13_M1": float(res["Thyroid13_M1_vs_tahoe45"].mean()),
        "median_Thyroid13_M1": float(res["Thyroid13_M1_vs_tahoe45"].median()),
        "mean_Baseline_G_M1": float(res["G_M1_vs_tahoe45"].mean()),
        "mean_delta_Thyroid_minus_G": float(res["delta_Thyroid_minus_G"].mean()),
        "n_drugs_beating_G": int((res["delta_Thyroid_minus_G"] > 0).sum()),
        "n_drugs_Thyroid_M1_ge_0_85": int((res["Thyroid13_M1_vs_tahoe45"] >= 0.85).sum()),
        "corr_Thyroid13_M1_vs_A549_ArmD_M1_n24": {"rho": float(r_d.statistic), "p_two_sided": float(r_d.pvalue)},
        "corr_Thyroid13_M1_vs_A549_C1_drop_n24": {"rho": float(r_c1.statistic), "p_two_sided": float(r_c1.pvalue)},
        "molecular_spotlight": spotlight,
    }
    (OUT_DIR / "EXPLORATORY_thyroid_vs_tahoe45_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "molecular_spotlight"}, indent=1))


if __name__ == "__main__":
    main()
