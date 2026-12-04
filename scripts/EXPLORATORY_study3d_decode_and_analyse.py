#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3D — STEP 2 (CPU-only, $0.00):
Official Stage 2 CellGemma ExpressionDecoder Reconstruction & Complete Analysis:
  1. FDA CDK4/6i Class Head-to-Head (Palbociclib vs Abemaciclib vs Ribociclib
     in 13 real human ATCs, paired with Study #3B DMSO & Palbociclib + Tahoe lab!)
  2. Triple-Lock Epigenetic (Taz+Decit+Vorin) & MAPK/CDK4/6 Combos (Dab+Tram+Taz,
     Palbo+Tram, Palbo+Dab+Tram) in 13 real human ATCs
  3. Healthy Human Normal Thyroid Safety Controls (5 primary Normal thyroids
     NORM03/07/18/19/20 vs 13 ATCs across DMSO, Palbo, Abema, Palbo+Taz,
     Dab+Tram, Taz+Decit+Vorin)
  4. Dual PRC1+PRC2 Polycomb Lock (KO_CBX2_EZH2 vs Study #3B KO_CBX2 & KO_EZH2)
     + Unbiased 50-Hallmark Pathway Scoring across ALL Study #3D arms!
"""

from __future__ import annotations

import json
import pathlib
import sys
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, pearsonr, spearmanr, wilcoxon

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study3b_decode_and_analyse import (
    ALL_TRACK_GENES,
    TRACK_PANELS,
    load_decoder,
    reconstruct_stage2,
)
from scripts.EXPLORATORY_study3c_unbiased_study3b_deepdive import load_gmt

SCRATCH_ROOT = (
    pathlib.Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox")
    / "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707"
    / "scratch"
)
BASELINES_3D = SCRATCH_ROOT / "study3d_runpod_staging" / "study3d_patient_baselines.npz"
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3d_class_safety_combos"
RAW_3D_CSV = OUT_DIR / "EXPLORATORY_study3d_cellgemma_raw_outputs.csv"

STUDY3B_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic"
STUDY3B_PANEL = STUDY3B_DIR / "EXPLORATORY_study3b_stage2_panel_lfc.csv"
STUDY3C_HALLMARKS = REPO_ROOT / "results" / "EXPLORATORY_study3c_reviewer_proofing" / "EXPLORATORY_study3c_hallmark_pathways.csv"


def main() -> None:
    assert RAW_3D_CSV.exists(), f"Missing {RAW_3D_CSV}"
    raw3d = pd.read_csv(RAW_3D_CSV)
    print(f"Loaded {len(raw3d)} Study #3D CellGemma generations (all finite={bool((raw3d['finite_ok']==1).all())})")

    npz = np.load(BASELINES_3D, allow_pickle=True)
    decoders = {ds: load_decoder(ds) for ds in ("tahoe", "k562")}
    hallmarks = load_gmt(REPO_ROOT / "data" / "genesets" / "h.all.v2026.1.Hs.symbols.gmt")

    panel_rows: list[dict[str, Any]] = []
    # Accumulate full-transcriptome total LFC / residual vectors per (tissue_group, cond_id, decoder, patient_id)
    pat_res_acc: dict[tuple[str, str, str, str], list[np.ndarray]] = {}
    cohort_res_acc: dict[tuple[str, str, str], list[np.ndarray]] = {}

    for _, r in raw3d.iterrows():
        ds = str(r["decoder"])
        pid = str(r["patient_id"])
        cid = str(r["cond_id"])
        cohort = str(r["hospital_cohort"])
        tgrp = "Normal" if cohort == "GSE193581_NormalThyroid" else "ATC"
        dec, genes, g_to_idx = decoders[ds]
        ctrl = npz[f"{ds}__{pid}__ctrl"].astype(np.float32)
        base = npz[f"{ds}__{pid}__base"].astype(np.float32)
        pred_expr, total_lfc, res_vec, up, dn = reconstruct_stage2(r["raw_text"], ctrl, base, g_to_idx, dec)

        pat_res_acc.setdefault((tgrp, cid, ds, pid), []).append(res_vec)
        cohort_res_acc.setdefault((cid, ds, cohort), []).append(res_vec)

        raw_toks = str(r["raw_text"]).split()
        raw_up = {t[1:].upper() for t in raw_toks if t.startswith("+") and len(t) > 1}
        raw_dn = {t[1:].upper() for t in raw_toks if t.startswith("-") and len(t) > 1}

        rec: dict[str, Any] = {
            "row_id": r["row_id"],
            "patient_id": pid,
            "hospital_cohort": cohort,
            "tissue_group": tgrp,
            "cond_id": cid,
            "label": r["label"],
            "modality": r["modality"],
            "decoder": ds,
            "is_combo": int(r["is_combo"]),
            "rep": int(r["rep"]),
            "n_up_valid": len(up),
            "n_down_valid": len(dn),
            "res_l2_norm": float(np.linalg.norm(res_vec)),
        }
        for pname, plist in TRACK_PANELS.items():
            idxs = [g_to_idx[g] for g in plist if g in g_to_idx]
            rec[f"panel_res_{pname}"] = float(res_vec[idxs].mean()) if idxs else float("nan")
            rec[f"panel_lfc_{pname}"] = float(total_lfc[idxs].mean()) if idxs else float("nan")
        for g in ALL_TRACK_GENES:
            idx = g_to_idx.get(g)
            rec[f"res_{g}"] = float(res_vec[idx]) if idx is not None else float("nan")
            rec[f"lfc_{g}"] = float(total_lfc[idx]) if idx is not None else float("nan")
            rec[f"s1_{g}"] = (1 if g in raw_up else 0) - (1 if g in raw_dn else 0)
        panel_rows.append(rec)

    df3d = pd.DataFrame(panel_rows)
    df3d.to_csv(OUT_DIR / "EXPLORATORY_study3d_stage2_panel_lfc.csv", index=False)

    # Combine with Study #3B ATC panel rows for seamless paired ATC comparisons (DMSO, Palbo, Dab+Tram, Palbo+Taz, singles, KO_EZH2/CBX2)
    df3b = pd.read_csv(STUDY3B_PANEL)
    df3b["tissue_group"] = "ATC"
    common_cols = [c for c in df3d.columns if c in df3b.columns]
    comb_df = pd.concat([df3b[common_cols], df3d[common_cols]], ignore_index=True)

    pat_all = (
        comb_df.groupby(["tissue_group", "cond_id", "label", "modality", "decoder", "patient_id", "hospital_cohort"], as_index=False)
        .mean(numeric_only=True)
    )

    # -------------------------------------------------------------------------
    # 1. FDA CDK4/6i CLASS HEAD-TO-HEAD & TRIPLE-LOCK COMBOS IN 13 REAL ATCs
    # -------------------------------------------------------------------------
    atc_pat = pat_all[pat_all["tissue_group"] == "ATC"].copy()
    atc_dmso = atc_pat[atc_pat["cond_id"] == "DRUG_DMSO"].set_index("patient_id")
    atc_palbo = atc_pat[atc_pat["cond_id"] == "DRUG_Palbociclib"].set_index("patient_id")

    key_genes = [
        "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "IRF1",
        "IDO1", "CD274", "PDCD1LG2", "CD47",
        "GPNMB", "CD276", "PLAUR", "CD44",
        "PAX8", "FOXE1", "SLC5A5", "TG", "TPO", "TSHR",
        "MKI67", "TOP2A", "CDK1", "MYC", "CDKN1A", "VIM", "EZH2",
    ]
    focus_atc_conds = [
        "DRUG_Palbociclib", "DRUG_Abemaciclib", "DRUG_Ribociclib", "DRUG_DMSO",
        "DRUG_Tazemetostat", "DRUG_Decitabine", "DRUG_Vorinostat",
        "COMBO_Tazemetostat_Decitabine_Vorinostat",
        "COMBO_Dabrafenib_Trametinib", "COMBO_Dabrafenib_Trametinib_Tazemetostat",
        "COMBO_Palbociclib_Tazemetostat", "COMBO_Palbociclib_Trametinib",
        "COMBO_Palbociclib_Dabrafenib_Trametinib",
        "KO_EZH2", "KO_CBX2", "KO_CBX2_EZH2",
    ]
    atc_summary_rows = []
    for cid in focus_atc_conds:
        sub = atc_pat[atc_pat["cond_id"] == cid].set_index("patient_id")
        if len(sub) == 0:
            continue
        ds = str(sub["decoder"].iloc[0])
        rec: dict[str, Any] = {
            "tissue_group": "ATC",
            "cond_id": cid,
            "label": str(sub["label"].iloc[0]),
            "decoder": ds,
            "n_patients": len(sub),
        }
        # Compute DMSO-subtracted (for tahoe) or raw residual (for k562)
        for g in key_genes:
            if ds == "tahoe":
                common_p = sub.index.intersection(atc_dmso.index)
                diff = sub.loc[common_p, f"res_{g}"] - atc_dmso.loc[common_p, f"res_{g}"]
            else:
                diff = sub[f"res_{g}"]
            v = diff.dropna().values
            rec[f"d_{g}"] = round(float(v.mean()), 5) if len(v) else np.nan
            if len(v) >= 6 and np.any(v != 0):
                rec[f"p_{g}"] = float(wilcoxon(v).pvalue)
            else:
                rec[f"p_{g}"] = np.nan
            # Also Stage-1 net hit fraction across the 26 gens
            s1_sub = comb_df[(comb_df["tissue_group"] == "ATC") & (comb_df["cond_id"] == cid)]
            rec[f"s1up_{g}"] = int((s1_sub[f"s1_{g}"] > 0).sum())
            rec[f"s1dn_{g}"] = int((s1_sub[f"s1_{g}"] < 0).sum())
        # Composite 4-gene MHC-I vs DMSO
        if ds == "tahoe":
            common_p = sub.index.intersection(atc_dmso.index)
            mhci_v = np.mean([sub.loc[common_p, f"res_{g}"].values - atc_dmso.loc[common_p, f"res_{g}"].values for g in ("HLA-A", "HLA-B", "HLA-C", "B2M")], axis=0)
            rec["d_MHCI4"] = round(float(mhci_v.mean()), 5)
            rec["n_pos_MHCI4"] = int((mhci_v > 0).sum())
            rec["p_MHCI4_vs_DMSO"] = float(wilcoxon(mhci_v).pvalue) if np.any(mhci_v != 0) else 1.0
        else:
            rec["d_MHCI4"] = np.nan
            rec["n_pos_MHCI4"] = 0
            rec["p_MHCI4_vs_DMSO"] = np.nan
        atc_summary_rows.append(rec)

    atc_sum_df = pd.DataFrame(atc_summary_rows)
    atc_sum_df.to_csv(OUT_DIR / "EXPLORATORY_study3d_atc13_class_and_combos.csv", index=False)

    # Head-to-head paired Wilcoxon tests: Palbociclib vs Abemaciclib & Palbociclib vs Ribociclib in 13 ATCs
    h2h_tests: dict[str, Any] = {}
    for comp_cid in ("DRUG_Abemaciclib", "DRUG_Ribociclib", "COMBO_Palbociclib_Trametinib", "COMBO_Palbociclib_Dabrafenib_Trametinib", "COMBO_Tazemetostat_Decitabine_Vorinostat"):
        sub = atc_pat[atc_pat["cond_id"] == comp_cid].set_index("patient_id")
        common_p = atc_palbo.index.intersection(sub.index)
        h2h_tests[f"Palbo_vs_{comp_cid}"] = {}
        for g in ("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "IDO1", "CD274", "GPNMB", "PLAUR", "MKI67", "CDK1", "TG"):
            diff = (atc_palbo.loc[common_p, f"res_{g}"] - sub.loc[common_p, f"res_{g}"]).values
            p = float(wilcoxon(diff).pvalue) if np.any(diff != 0) else 1.0
            h2h_tests[f"Palbo_vs_{comp_cid}"][g] = {
                "palbo_minus_other": round(float(diff.mean()), 5),
                "n_palbo_gt": int((diff > 0).sum()),
                "wilcoxon_p": p,
            }

    # -------------------------------------------------------------------------
    # 2. REAL HEALTHY NORMAL THYROID (n=5) vs MALIGNANT ATC (n=13) SAFETY AUDIT
    # -------------------------------------------------------------------------
    norm_pat = pat_all[pat_all["tissue_group"] == "Normal"].copy()
    norm_dmso = norm_pat[norm_pat["cond_id"] == "DRUG_DMSO"].set_index("patient_id")

    safety_conds = [
        "DRUG_Palbociclib", "DRUG_Abemaciclib",
        "COMBO_Palbociclib_Tazemetostat", "COMBO_Dabrafenib_Trametinib",
        "COMBO_Tazemetostat_Decitabine_Vorinostat",
    ]
    safety_genes = [
        "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "IRF1",
        "IDO1", "CD274", "CD47", "GPNMB", "CD276", "PLAUR", "CD44",
        "PAX8", "FOXE1", "NKX2-1", "SLC5A5", "TG", "TPO", "TSHR",
        "MKI67", "TOP2A", "CDK1", "MYC",
    ]
    safety_rows = []
    for cid in safety_conds:
        sn = norm_pat[norm_pat["cond_id"] == cid].set_index("patient_id")
        sa = atc_pat[atc_pat["cond_id"] == cid].set_index("patient_id")
        cn = sn.index.intersection(norm_dmso.index)
        ca = sa.index.intersection(atc_dmso.index)
        for g in safety_genes:
            vn = (sn.loc[cn, f"res_{g}"] - norm_dmso.loc[cn, f"res_{g}"]).values
            va = (sa.loc[ca, f"res_{g}"] - atc_dmso.loc[ca, f"res_{g}"]).values
            _, mw_p = mannwhitneyu(va, vn, alternative="two-sided")
            # Stage-1 hit rates in Normal (out of 10 gens) & ATC (out of 26 gens)
            s1n = comb_df[(comb_df["tissue_group"] == "Normal") & (comb_df["cond_id"] == cid)][f"s1_{g}"]
            s1a = comb_df[(comb_df["tissue_group"] == "ATC") & (comb_df["cond_id"] == cid)][f"s1_{g}"]
            safety_rows.append({
                "cond_id": cid,
                "label": str(sn["label"].iloc[0]),
                "gene": g,
                "normal5_vsDMSO": round(float(vn.mean()), 5),
                "atc13_vsDMSO": round(float(va.mean()), 5),
                "atc_minus_normal": round(float(va.mean() - vn.mean()), 5),
                "mw_p_atc_vs_norm": float(mw_p),
                "norm_s1_up10": int((s1n > 0).sum()),
                "norm_s1_dn10": int((s1n < 0).sum()),
                "atc_s1_up26": int((s1a > 0).sum()),
                "atc_s1_dn26": int((s1a < 0).sum()),
            })
    safety_df = pd.DataFrame(safety_rows)
    safety_df.to_csv(OUT_DIR / "EXPLORATORY_study3d_normal_vs_atc_safety.csv", index=False)

    # -------------------------------------------------------------------------
    # 3. UNBIASED 50-HALLMARK PATHWAYS FOR ALL STUDY #3D ARMS (ATC & Normal)
    # -------------------------------------------------------------------------
    # Compute DMSO patient-level residual matrices for Study #3B ATC (from baselines + raw) AND Study #3D Normal
    raw3b_dmso = pd.read_csv(STUDY3B_DIR / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv")
    raw3b_dmso = raw3b_dmso[raw3b_dmso["cond_id"] == "DRUG_DMSO"]
    npz3b = np.load(SCRATCH_ROOT / "study3b_runpod_staging" / "study3b_patient_baselines.npz", allow_pickle=True)
    dec_t, genes_t, g2i_t = decoders["tahoe"]
    atc_dmso_full: dict[str, np.ndarray] = {}
    for pid, grp in raw3b_dmso.groupby("patient_id"):
        ctrl = npz3b[f"tahoe__{pid}__ctrl"].astype(np.float32)
        base = npz3b[f"tahoe__{pid}__base"].astype(np.float32)
        vecs = [reconstruct_stage2(rt, ctrl, base, g2i_t, dec_t)[2] for rt in grp["raw_text"]]
        atc_dmso_full[str(pid)] = np.mean(vecs, axis=0)

    norm_dmso_full: dict[str, np.ndarray] = {}
    for (tgrp, cid, ds, pid), vecs in pat_res_acc.items():
        if tgrp == "Normal" and cid == "DRUG_DMSO":
            norm_dmso_full[pid] = np.mean(vecs, axis=0)

    hm_rows = []
    seen_arms = sorted({(tgrp, cid, ds) for (tgrp, cid, ds, _) in pat_res_acc.keys() if cid != "DRUG_DMSO"})
    for tgrp, cid, ds in seen_arms:
        _, genes, g2i = decoders[ds]
        pids = sorted({pid for (tg, c, d, pid) in pat_res_acc.keys() if tg == tgrp and c == cid and d == ds})
        mat = []
        for pid in pids:
            v = np.mean(pat_res_acc[(tgrp, cid, ds, pid)], axis=0)
            if ds == "tahoe":
                ref = atc_dmso_full[pid] if tgrp == "ATC" else norm_dmso_full[pid]
                v = v - ref
            mat.append(v)
        mat_arr = np.vstack(mat)
        mean_vec = mat_arr.mean(axis=0)
        bg_mu = float(mean_vec.mean())
        bg_sd = float(mean_vec.std()) + 1e-9
        lbl = str(raw3d[raw3d["cond_id"] == cid]["label"].iloc[0])
        for hname, hgenes in sorted(hallmarks.items()):
            idxs = [g2i[g] for g in hgenes if g in g2i]
            if len(idxs) < 10:
                continue
            g_mu = float(mean_vec[idxs].mean())
            z = (g_mu - bg_mu) / (bg_sd / np.sqrt(len(idxs)))
            pat_means = mat_arr[:, idxs].mean(axis=1)
            wp = float(wilcoxon(pat_means).pvalue) if (len(pat_means) >= 5 and np.any(pat_means != 0)) else np.nan
            hm_rows.append({
                "tissue_group": tgrp, "cond_id": cid, "label": lbl, "decoder": ds,
                "hallmark": hname, "n_genes": len(idxs), "n_patients": len(pids),
                "mean_eff": round(g_mu, 6), "z_score": round(z, 3), "wilcoxon_p": wp,
            })
    hm_df = pd.DataFrame(hm_rows)
    hm_df.to_csv(OUT_DIR / "EXPLORATORY_study3d_hallmark_pathways.csv", index=False)

    # Cross-hospital concordance on the 7 new ATC conditions (GSE193581 n=8 vs MD Anderson n=5)
    hosp_rows = []
    for cid, ds in sorted({(c, d) for (tg, c, d, _) in pat_res_acc.keys() if tg == "ATC"}):
        v1 = np.mean(cohort_res_acc[(cid, ds, "GSE193581_Lu2023")], axis=0)
        v2 = np.mean(cohort_res_acc[(cid, ds, "GSE148673_MDAnderson2021")], axis=0)
        r_all, _ = pearsonr(v1, v2)
        top100 = np.argsort(-np.abs(v1 + v2))[:100]
        sign100 = float((np.sign(v1[top100]) == np.sign(v2[top100])).mean() * 100.0)
        hosp_rows.append({
            "cond_id": cid, "decoder": ds,
            "pearson_r_full_genome": round(float(r_all), 4),
            "top100_sign_agree_pct": round(sign100, 1),
        })
    hosp_df = pd.DataFrame(hosp_rows)
    hosp_df.to_csv(OUT_DIR / "EXPLORATORY_study3d_hospital_concordance.csv", index=False)

    # Print clean executive tables
    print("\n=== 1. FDA CDK4/6i CLASS & COMBOS IN 13 REAL HUMAN ATCs (Stage-2 vs DMSO) ===")
    cols_show = ["label", "d_MHCI4", "d_HLA-A", "d_HLA-B", "d_HLA-C", "d_B2M", "d_IDO1", "d_CD274", "d_GPNMB", "d_PLAUR", "d_TG", "d_MKI67", "d_CDK1"]
    print(atc_sum_df[cols_show].round(4).to_string(index=False))

    print("\n=== 2. HEAD-TO-HEAD PAIRED WILCOXON (Palbo vs Abema & Ribo, 13 ATCs) ===")
    for k in ("Palbo_vs_DRUG_Abemaciclib", "Palbo_vs_DRUG_Ribociclib"):
        print(f"  {k}:")
        for g in ("HLA-A", "HLA-B", "HLA-C", "B2M", "IDO1", "CD274", "GPNMB", "MKI67", "CDK1"):
            d = h2h_tests[k][g]
            print(f"    {g:6s}: Palbo-Other={d['palbo_minus_other']:+.4f} ({d['n_palbo_gt']}/13, p={d['wilcoxon_p']:.5f})")

    print("\n=== 3. HEALTHY NORMAL THYROID (n=5) vs MALIGNANT ATC (n=13) SAFETY AUDIT (Palbociclib) ===")
    pal_s = safety_df[safety_df["cond_id"] == "DRUG_Palbociclib"]
    print(pal_s[["gene", "normal5_vsDMSO", "atc13_vsDMSO", "atc_minus_normal", "mw_p_atc_vs_norm", "norm_s1_up10", "atc_s1_up26"]].to_string(index=False))

    print("\n=== 4. UNBIASED HALLMARK TOP PATHWAYS (STUDY #3D ARMS) ===")
    for (tg, cid), grp in hm_df.groupby(["tissue_group", "cond_id"]):
        gs = grp.sort_values("z_score", ascending=False)
        up3 = [(r.hallmark, round(r.z_score, 1)) for r in gs.head(3).itertuples()]
        dn3 = [(r.hallmark, round(r.z_score, 1)) for r in gs.tail(3).iloc[::-1].itertuples()]
        print(f"  [{tg:6s}] {cid:40s} UP={up3} | DN={dn3}")

    print("\n=== 5. CROSS-HOSPITAL CONCORDANCE (GSE193581 vs MD Anderson) ===")
    print(hosp_df.to_string(index=False))

    summary = {
        "status": "EXPLORATORY_STUDY3D_COMPLETE",
        "n_generations": int(len(raw3d)),
        "all_finite": bool((raw3d["finite_ok"] == 1).all()),
        "h2h_tests": h2h_tests,
        "hospital_concordance": hosp_rows,
    }
    (OUT_DIR / "EXPLORATORY_study3d_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved Study #3D decoded tables & summary -> {OUT_DIR}")


if __name__ == "__main__":
    main()
