#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3C — MODULE 1 ($0.00 CPU-only):
Unbiased Genome-Wide (~19.7k-Gene) Discovery, MSigDB Hallmark Pathway Enrichment,
True Combinatorial Epistasis (Combo - [SingleA + SingleB]), Individual 13-Patient
Responder Heterogeneity, and Leave-Out-ATC14 (n=12) Robustness Audit on Study #3B.

Zero new GPU compute; strictly re-analyzes the verified 572 real-human-ATC
CellGemma generations via Google DeepMind's official Stage-2 ExpressionDecoders.
"""

from __future__ import annotations

import json
import pathlib
import sys
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study3b_decode_and_analyse import (
    BASELINES_NPZ,
    OUT_DIR as S3_DIR,
    RAW_CSV,
    load_decoder,
    reconstruct_stage2,
)

OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3c_reviewer_proofing"
HALLMARK_GMT = REPO_ROOT / "data" / "genesets" / "h.all.v2026.1.Hs.symbols.gmt"


def load_gmt(path: pathlib.Path) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                sets[parts[0]] = {g.upper() for g in parts[2:] if g}
    return sets


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(RAW_CSV)
    npz = np.load(BASELINES_NPZ, allow_pickle=True)
    hallmarks = load_gmt(HALLMARK_GMT)
    print(f"Loaded {len(raw)} Study #3B generations and {len(hallmarks)} MSigDB Hallmark gene sets.")

    decoders = {ds: load_decoder(ds) for ds in ["tahoe", "k562", "norman", "parse"]}

    # Full-genome Stage-2 residual vectors per (cond_id, patient_id) averaged across 2 reps
    # plus Stage-1 raw UP/DN hit counts across all genes (not just 35 curated!)
    pat_res: dict[tuple[str, str], np.ndarray] = {}
    pat_res_acc: dict[tuple[str, str], list[np.ndarray]] = {}
    cond_ds: dict[str, str] = {}
    cond_lbl: dict[str, str] = {}
    cond_s1_up: dict[str, dict[str, int]] = {}
    cond_s1_dn: dict[str, dict[str, int]] = {}

    for _, r in raw.iterrows():
        cid = str(r["cond_id"])
        pid = str(r["patient_id"])
        ds = str(r["decoder"])
        cond_ds[cid] = ds
        cond_lbl[cid] = str(r["label"])
        dec, genes, g_to_idx = decoders[ds]
        ctrl = npz[f"{ds}__{pid}__ctrl"].astype(np.float32)
        base = npz[f"{ds}__{pid}__base"].astype(np.float32)
        _, _, res_vec, _, _ = reconstruct_stage2(r["raw_text"], ctrl, base, g_to_idx, dec)
        pat_res_acc.setdefault((cid, pid), []).append(res_vec)

        toks = str(r["raw_text"]).split()
        us = {t[1:].upper() for t in toks if t.startswith("+") and len(t) > 1}
        ds_ = {t[1:].upper() for t in toks if t.startswith("-") and len(t) > 1}
        u_map = cond_s1_up.setdefault(cid, {})
        d_map = cond_s1_dn.setdefault(cid, {})
        for g in us:
            u_map[g] = u_map.get(g, 0) + 1
        for g in ds_:
            d_map[g] = d_map.get(g, 0) + 1

    patients = sorted({pid for _, pid in pat_res_acc.keys()})
    for k, arrs in pat_res_acc.items():
        pat_res[k] = np.mean(arrs, axis=0)

    # -------------------------------------------------------------------------
    # 1. UNBIASED TOP-15 UP & TOP-15 DOWN GENES (ACROSS ALL ~18k-19.7k GENES!)
    # -------------------------------------------------------------------------
    key_conds = [
        "DRUG_Palbociclib", "COMBO_Palbociclib_Tazemetostat", "DRUG_Selumetinib",
        "COMBO_Dabrafenib_Trametinib", "DRUG_Trametinib", "DRUG_Dabrafenib",
        "DRUG_Tazemetostat", "DRUG_Decitabine", "DRUG_Vorinostat",
        "KO_EZH2", "KO_MYC", "KO_CDK4_CDK6", "KO_CBX2", "KO_DNMT1", "KO_GABPA",
        "ACT_PAX8_FOXE1", "ACT_PAX8", "ACT_NKX2_1", "CYTO_IFNG", "CYTO_TNF",
    ]
    top_rows = []
    for cid in key_conds:
        ds = cond_ds[cid]
        _, genes, _ = decoders[ds]
        mat = np.stack([pat_res[(cid, p)] for p in patients], axis=0)  # (13, G)
        # For tahoe drugs, also compute DMSO-subtracted residual!
        if ds == "tahoe":
            dmso_mat = np.stack([pat_res[("DRUG_DMSO", p)] for p in patients], axis=0)
            eff = mat - dmso_mat
        else:
            eff = mat
        mean_eff = eff.mean(axis=0)
        u_map = cond_s1_up[cid]
        d_map = cond_s1_dn[cid]
        up_idx = np.argsort(mean_eff)[::-1][:15]
        dn_idx = np.argsort(mean_eff)[:15]
        for rank, idx in enumerate(up_idx, 1):
            g = genes[idx]
            top_rows.append({
                "cond_id": cid, "label": cond_lbl[cid], "direction": "UP", "rank": rank,
                "gene": g, "mean_stage2_eff": round(float(mean_eff[idx]), 5),
                "n_patients_pos": int((eff[:, idx] > 1e-6).sum()),
                "s1_up26": u_map.get(g, 0), "s1_dn26": d_map.get(g, 0),
            })
        for rank, idx in enumerate(dn_idx, 1):
            g = genes[idx]
            top_rows.append({
                "cond_id": cid, "label": cond_lbl[cid], "direction": "DOWN", "rank": rank,
                "gene": g, "mean_stage2_eff": round(float(mean_eff[idx]), 5),
                "n_patients_neg": int((eff[:, idx] < -1e-6).sum()),
                "s1_up26": u_map.get(g, 0), "s1_dn26": d_map.get(g, 0),
            })
    top_df = pd.DataFrame(top_rows)
    top_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_unbiased_top15_genes.csv", index=False)

    # -------------------------------------------------------------------------
    # 2. UNBIASED MSigDB HALLMARK PATHWAY ENRICHMENT (ALL 50 HALLMARKS!)
    # -------------------------------------------------------------------------
    hm_rows = []
    for cid in key_conds:
        ds = cond_ds[cid]
        _, genes, g_to_idx = decoders[ds]
        mat = np.stack([pat_res[(cid, p)] for p in patients], axis=0)
        if ds == "tahoe":
            mat = mat - np.stack([pat_res[("DRUG_DMSO", p)] for p in patients], axis=0)
        mean_eff = mat.mean(axis=0)
        bg_mean = float(mean_eff.mean())
        bg_std = float(mean_eff.std() + 1e-9)
        for hname, hset in sorted(hallmarks.items()):
            idxs = [g_to_idx[g] for g in hset if g in g_to_idx]
            if len(idxs) < 10:
                continue
            vals = mean_eff[idxs]
            # Per-patient pathway score -> paired Wilcoxon across 13 patients vs 0!
            pat_pw = mat[:, idxs].mean(axis=1)
            nz = pat_pw[np.abs(pat_pw) > 1e-12]
            pw_p = float(wilcoxon(nz).pvalue) if len(nz) >= 1 else 1.0
            z_enr = (float(vals.mean()) - bg_mean) / (bg_std / np.sqrt(len(idxs)))
            hm_rows.append({
                "cond_id": cid, "label": cond_lbl[cid], "hallmark": hname.replace("HALLMARK_", ""),
                "n_genes": len(idxs),
                "mean_stage2_eff": round(float(vals.mean()), 6),
                "z_score": round(float(z_enr), 3),
                "n_pat_pos": int((pat_pw > 0).sum()),
                "wilcoxon_p_13pat": pw_p,
            })
    hm_df = pd.DataFrame(hm_rows)
    hm_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_hallmark_pathways.csv", index=False)

    # -------------------------------------------------------------------------
    # 3. TRUE COMBINATORIAL EPISTASIS (Combo - [SingleA + SingleB])
    # -------------------------------------------------------------------------
    epistasis_pairs = [
        ("Dabrafenib+Trametinib", "COMBO_Dabrafenib_Trametinib", "DRUG_Dabrafenib", "DRUG_Trametinib"),
        ("Palbociclib+Tazemetostat", "COMBO_Palbociclib_Tazemetostat", "DRUG_Palbociclib", "DRUG_Tazemetostat"),
    ]
    epi_rows = []
    dmso_mat = np.stack([pat_res[("DRUG_DMSO", p)] for p in patients], axis=0)
    _, tahoe_genes, _ = decoders["tahoe"]
    for name, c_combo, c_a, c_b in epistasis_pairs:
        m_c = np.stack([pat_res[(c_combo, p)] for p in patients], axis=0) - dmso_mat
        m_a = np.stack([pat_res[(c_a, p)] for p in patients], axis=0) - dmso_mat
        m_b = np.stack([pat_res[(c_b, p)] for p in patients], axis=0) - dmso_mat
        syn = m_c - (m_a + m_b)
        mean_syn = syn.mean(axis=0)
        for direction, idxs in [("SYNERGY_UP", np.argsort(mean_syn)[::-1][:12]), ("ANTAGONISM_DOWN", np.argsort(mean_syn)[:12])]:
            for rank, idx in enumerate(idxs, 1):
                epi_rows.append({
                    "combo": name, "direction": direction, "rank": rank, "gene": tahoe_genes[idx],
                    "combo_eff": round(float(m_c[:, idx].mean()), 5),
                    "single_a_eff": round(float(m_a[:, idx].mean()), 5),
                    "single_b_eff": round(float(m_b[:, idx].mean()), 5),
                    "epistasis_delta": round(float(mean_syn[idx]), 5),
                    "n_patients_same_sign": int(((syn[:, idx] > 0) if direction == "SYNERGY_UP" else (syn[:, idx] < 0)).sum()),
                })
    epi_df = pd.DataFrame(epi_rows)
    epi_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_combinatorial_epistasis.csv", index=False)

    # -------------------------------------------------------------------------
    # 4. INDIVIDUAL PATIENT RESPONDERS & LEAVE-OUT-ATC14 (n=12) ROBUSTNESS CHECK
    # -------------------------------------------------------------------------
    panel_df = pd.read_csv(S3_DIR / "EXPLORATORY_study3b_stage2_panel_lfc.csv")
    pat_lvl = panel_df.groupby(["cond_id", "patient_id", "hospital_cohort"], as_index=False).mean(numeric_only=True)

    # Per-patient responder table for headline therapies + baseline expression predictors
    _, t_genes, t_idx = decoders["tahoe"]
    pat_resp_rows = []
    for pid in patients:
        ctrl_t = npz[f"tahoe__{pid}__ctrl"].astype(np.float32)
        p_pal = pat_lvl[(pat_lvl["cond_id"] == "DRUG_Palbociclib") & (pat_lvl["patient_id"] == pid)].iloc[0]
        p_dms = pat_lvl[(pat_lvl["cond_id"] == "DRUG_DMSO") & (pat_lvl["patient_id"] == pid)].iloc[0]
        p_ifn = pat_lvl[(pat_lvl["cond_id"] == "CYTO_IFNG") & (pat_lvl["patient_id"] == pid)].iloc[0]
        p_pax = pat_lvl[(pat_lvl["cond_id"] == "ACT_PAX8_FOXE1") & (pat_lvl["patient_id"] == pid)].iloc[0]
        p_dt = pat_lvl[(pat_lvl["cond_id"] == "COMBO_Dabrafenib_Trametinib") & (pat_lvl["patient_id"] == pid)].iloc[0]

        mhci_pal = float(np.mean([p_pal[f"res_{g}"] - p_dms[f"res_{g}"] for g in ["HLA-A", "HLA-B", "HLA-C", "B2M"]]))
        mhci_ifn = float(np.mean([p_ifn[f"res_{g}"] for g in ["HLA-A", "HLA-B", "HLA-C", "B2M"]]))
        pat_resp_rows.append({
            "patient_id": pid,
            "hospital_cohort": p_pal["hospital_cohort"],
            "base_B2M": round(float(ctrl_t[t_idx["B2M"]]), 4),
            "base_HLA_A": round(float(ctrl_t[t_idx["HLA-A"]]), 4),
            "base_MKI67": round(float(ctrl_t[t_idx["MKI67"]]), 4),
            "base_MYC": round(float(ctrl_t[t_idx["MYC"]]), 4),
            "base_VIM": round(float(ctrl_t[t_idx["VIM"]]), 4),
            "base_PAX8": round(float(ctrl_t[t_idx["PAX8"]]), 4),
            "base_CD276": round(float(ctrl_t[t_idx["CD276"]]), 4),
            "base_PLAUR": round(float(ctrl_t[t_idx["PLAUR"]]), 4),
            "palbo_vsDMSO_MHCI4": round(mhci_pal, 5),
            "palbo_vsDMSO_GPNMB": round(float(p_pal["res_GPNMB"] - p_dms["res_GPNMB"]), 5),
            "palbo_vsDMSO_MKI67": round(float(p_pal["res_MKI67"] - p_dms["res_MKI67"]), 5),
            "palbo_IDO1": round(float(p_pal["res_IDO1"]), 5),
            "ifng_MHCI4": round(mhci_ifn, 5),
            "ifng_IDO1": round(float(p_ifn["res_IDO1"]), 5),
            "pax8foxe1_TDS": round(float(p_pax["panel_res_THYROID_TDS"]), 5),
            "pax8foxe1_SLC5A5_s1": round(float(p_pax["s1_SLC5A5"]), 3),
            "pax8foxe1_TSHR_s1": round(float(p_pax["s1_TSHR"]), 3),
            "dabtram_TG_s1": round(float(p_dt["s1_TG"]), 3),
            "dabtram_PLAUR_s1": round(float(p_dt["s1_PLAUR"]), 3),
        })
    resp_df = pd.DataFrame(pat_resp_rows)
    resp_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_per_patient_responders.csv", index=False)

    # Sensitivity check: leave-out ATC14 (23 malignant cells) -> n=12 exact Wilcoxon p-values
    def paired_w_subset(cid_a: str, cid_b: str, col: str, drop_pid: str | None = None) -> dict[str, Any]:
        sa = pat_lvl[pat_lvl["cond_id"] == cid_a].set_index("patient_id")[col]
        sb = pat_lvl[pat_lvl["cond_id"] == cid_b].set_index("patient_id")[col].reindex(sa.index)
        if drop_pid:
            sa = sa.drop(index=drop_pid)
            sb = sb.drop(index=drop_pid)
        diff = (sa - sb).values
        nz = diff[np.abs(diff) > 1e-12]
        p = float(wilcoxon(nz).pvalue) if len(nz) >= 1 else 1.0
        return {"n": len(diff), "mean_diff": round(float(diff.mean()), 5), "n_pos": int((diff > 1e-9).sum()), "wilcoxon_p": p}

    robust = {}
    for g in ["HLA-A", "HLA-B", "HLA-C", "B2M", "GPNMB", "MKI67", "CDK1"]:
        robust[f"Palbo_vs_DMSO_{g}_all13"] = paired_w_subset("DRUG_Palbociclib", "DRUG_DMSO", f"res_{g}", None)
        robust[f"Palbo_vs_DMSO_{g}_noATC14"] = paired_w_subset("DRUG_Palbociclib", "DRUG_DMSO", f"res_{g}", "ATC14")
    for g in ["IDO1", "IRF1", "B2M", "HLA-C"]:
        robust[f"Palbo_vs_IFNG_{g}_all13"] = paired_w_subset("DRUG_Palbociclib", "CYTO_IFNG", f"res_{g}", None)
        robust[f"Palbo_vs_IFNG_{g}_noATC14"] = paired_w_subset("DRUG_Palbociclib", "CYTO_IFNG", f"res_{g}", "ATC14")

    # Baseline correlates of Palbociclib MHC-I response & PAX8+FOXE1 TDS response across 13 patients
    base_corrs = {}
    for target_col in ["palbo_vsDMSO_MHCI4", "palbo_vsDMSO_GPNMB", "pax8foxe1_TDS"]:
        base_corrs[target_col] = {}
        for bcol in ["base_B2M", "base_HLA_A", "base_MKI67", "base_MYC", "base_VIM", "base_PAX8", "base_CD276", "base_PLAUR"]:
            r, p = spearmanr(resp_df[bcol], resp_df[target_col])
            base_corrs[target_col][bcol] = {"rho": round(float(r), 4), "p": round(float(p), 4)}

    summary = {"leave_out_atc14_robustness": robust, "baseline_response_correlates": base_corrs}
    (OUT_DIR / "EXPLORATORY_study3c_deepdive_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== 1. UNBIASED TOP HALLMARK PATHWAYS (KEY CONDITIONS) ===")
    for cid in ["DRUG_Palbociclib", "CYTO_IFNG", "COMBO_Dabrafenib_Trametinib", "COMBO_Palbociclib_Tazemetostat", "ACT_PAX8_FOXE1", "KO_EZH2", "KO_CDK4_CDK6"]:
        sub = hm_df[hm_df["cond_id"] == cid].sort_values("z_score", ascending=False)
        top_up = [(r.hallmark, round(r.z_score, 2)) for _, r in sub.head(4).iterrows()]
        top_dn = [(r.hallmark, round(r.z_score, 2)) for _, r in sub.tail(4).iterrows()]
        print(f"  {cond_lbl[cid]:25s} | UP: {top_up}\n  {'':25s} | DN: {top_dn}")

    print("\n=== 2. UNBIASED TOP-10 UP/DOWN GENES FOR HEADLINE CONDITIONS ===")
    for cid in ["DRUG_Palbociclib", "CYTO_IFNG", "ACT_PAX8_FOXE1", "COMBO_Dabrafenib_Trametinib"]:
        u = top_df[(top_df["cond_id"] == cid) & (top_df["direction"] == "UP")].head(10)
        d = top_df[(top_df["cond_id"] == cid) & (top_df["direction"] == "DOWN")].head(8)
        print(f"\n  {cond_lbl[cid]}:")
        print("    TOP UP:  ", [(r.gene, round(r.mean_stage2_eff, 3), f"{r.s1_up26}/26") for _, r in u.iterrows()])
        print("    TOP DOWN:", [(r.gene, round(r.mean_stage2_eff, 3), f"{r.s1_dn26}/26") for _, r in d.iterrows()])

    print("\n=== 3. TRUE COMBINATORIAL EPISTASIS (Combo - [A + B]) ===")
    for nm, g in epi_df.groupby("combo"):
        print(f"\n  {nm}:")
        print("    SYNERGY UP:    ", [(r.gene, round(r.epistasis_delta, 3), f"C={r.combo_eff:+.2f} vs A={r.single_a_eff:+.2f}+B={r.single_b_eff:+.2f}") for _, r in g[g["direction"]=="SYNERGY_UP"].head(6).iterrows()])
        print("    ANTAGONISM DN: ", [(r.gene, round(r.epistasis_delta, 3), f"C={r.combo_eff:+.2f} vs A={r.single_a_eff:+.2f}+B={r.single_b_eff:+.2f}") for _, r in g[g["direction"]=="ANTAGONISM_DOWN"].head(6).iterrows()])

    print("\n=== 4. INDIVIDUAL 13-PATIENT RESPONDERS ===")
    print(resp_df[["patient_id","hospital_cohort","palbo_vsDMSO_MHCI4","palbo_vsDMSO_GPNMB","palbo_vsDMSO_MKI67","ifng_MHCI4","ifng_IDO1","pax8foxe1_TDS","pax8foxe1_SLC5A5_s1","pax8foxe1_TSHR_s1","dabtram_TG_s1"]].to_string(index=False))

    print("\n=== 5. LEAVE-OUT-ATC14 (n=12) ROBUSTNESS CHECK ===")
    for k, v in robust.items():
        if "noATC14" in k:
            print(f"  {k:36s}: n={v['n']} diff={v['mean_diff']:+.5f} pos={v['n_pos']}/{v['n']} p={v['wilcoxon_p']:.5g}")


if __name__ == "__main__":
    main()
