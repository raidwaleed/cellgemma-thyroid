#!/usr/bin/env python3
"""
Publication-Grade 4-Panel Figure for EXPLORATORY Study #3D (Real-Human-Patient
CellGemma Follow-Up: FDA CDK4/6i Class Head-to-Head, Healthy Normal Thyroid
Safety Controls, Triple-Lock Epigenetic & MAPK Combos, and Dual CBX2+EZH2 KO).
"""

from __future__ import annotations

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT_DIR = pathlib.Path("results/EXPLORATORY_study3d_class_safety_combos")
S3C_DIR = pathlib.Path("results/EXPLORATORY_study3c_reviewer_proofing")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.3,
    "axes.titlesize": 9.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
    "savefig.dpi": 300,
})


def main() -> None:
    atc = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_atc13_class_and_combos.csv").set_index("cond_id")
    safe = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_normal_vs_atc_safety.csv")
    hm3d = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_hallmark_pathways.csv")
    hm3d["hallmark"] = hm3d["hallmark"].str.replace("^HALLMARK_", "", regex=True)
    hm3c = pd.read_csv(S3C_DIR / "EXPLORATORY_study3c_hallmark_pathways.csv")
    hm3c["hallmark"] = hm3c["hallmark"].str.replace("^HALLMARK_", "", regex=True)

    fig = plt.figure(figsize=(16.6, 12.2), constrained_layout=False)
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.945, top=0.902, bottom=0.078, wspace=0.26, hspace=0.38)

    fig.suptitle(
        "EXPLORATORY Study #3D: FDA CDK4/6i Class, Healthy Normal Thyroid Safety Controls & Multi-Drug Combos",
        fontsize=12.2, fontweight="bold", y=0.972,
    )
    fig.text(
        0.5, 0.940,
        "242 native bf16 CellGemma + Stage-2 ExpressionDecoder generations • 13 Real ATC Patients (2 Hospitals) + 5 Healthy Normal Thyroids • Exact Single-Cell Depths",
        ha="center", fontsize=8.7, color="#444444", style="italic",
    )

    # =========================================================================
    # PANEL A: FDA CDK4/6 Inhibitor Class Head-to-Head in 13 Real ATC Patients
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    a_genes = ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "IRF1", "IDO1", "CD274", "GPNMB", "PLAUR", "MKI67", "CDK1"]
    a_drugs = [
        ("DRUG_Palbociclib", "Palbociclib (Study #3B)", "#d62728"),
        ("DRUG_Ribociclib", "Ribociclib (Study #3D)", "#9b59b6"),
        ("DRUG_Abemaciclib", "Abemaciclib (Study #3D)", "#e67e22"),
    ]
    xa = np.arange(len(a_genes))
    wa = 0.25
    for idx, (cid, lbl, col) in enumerate(a_drugs):
        if cid in atc.index:
            vals = [float(atc.loc[cid, f"d_{g}"]) if f"d_{g}" in atc.columns else 0.0 for g in a_genes]
            axA.bar(xa + (idx - 1) * wa, vals, width=wa, color=col, edgecolor="#222", lw=0.45, label=lbl, alpha=0.92)
    axA.axhline(0.0, color="#222", lw=0.9)
    axA.axvline(5.5, color="#888", lw=0.8, ls=":")
    axA.axvline(7.5, color="#888", lw=0.8, ls=":")
    axA.set_xticks(xa)
    axA.set_xticklabels([g if g != "CD274" else "CD274\n(PD-L1)" for g in a_genes], rotation=24, ha="right", fontsize=7.4)
    axA.set_ylabel("Stage-2 Residual Δ vs DMSO\n(Mean across 13 Real ATC Patients)")
    axA.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95)
    axA.set_title("A. FDA CDK4/6 Inhibitor Class Head-to-Head in 13 Real ATC Patients", pad=10)

    # =========================================================================
    # PANEL B: Healthy Normal Thyroid (n=5) vs Malignant ATC (n=13) Safety Audit
    # =========================================================================
    axB = fig.add_subplot(gs[0, 1])
    pal_s = safe[safe["cond_id"] == "DRUG_Palbociclib"].set_index("gene")
    b_genes = ["HLA-A", "HLA-B", "HLA-C", "B2M", "GPNMB", "CD276", "PLAUR", "CD44", "PAX8", "TG", "TPO", "TSHR", "MKI67", "CDK1"]
    b_genes = [g for g in b_genes if g in pal_s.index]
    xb = np.arange(len(b_genes))
    wb = 0.36
    v_atc = [float(pal_s.loc[g, "atc13_vsDMSO"]) for g in b_genes]
    v_nrm = [float(pal_s.loc[g, "normal5_vsDMSO"]) for g in b_genes]
    axB.bar(xb - wb / 2, v_atc, width=wb, color="#d62728", edgecolor="#222", lw=0.45, label="Malignant ATC (n=13, 2 hospitals)", alpha=0.92)
    axB.bar(xb + wb / 2, v_nrm, width=wb, color="#2ca02c", edgecolor="#222", lw=0.45, label="Healthy Normal Thyroid (n=5)", alpha=0.90)
    axB.axhline(0.0, color="#222", lw=0.9)
    axB.axvline(3.5, color="#888", lw=0.8, ls=":")
    axB.axvline(7.5, color="#888", lw=0.8, ls=":")
    axB.axvline(11.5, color="#888", lw=0.8, ls=":")
    axB.set_xticks(xb)
    axB.set_xticklabels(b_genes, rotation=32, ha="right", fontsize=7.4)
    axB.set_ylabel("Palbociclib Stage-2 Δ vs Matched DMSO")
    axB.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95)
    axB.set_title("B. Safety Specificity: Palbociclib in Malignant ATC vs Healthy Normal Thyroid", pad=10)

    # =========================================================================
    # PANEL C: Multi-Drug Combos (Epigenetic Triple-Lock & MAPK+CDK4/6i) in 13 ATCs
    # =========================================================================
    axC = fig.add_subplot(gs[1, 0])
    c_conds = [
        ("DRUG_Palbociclib", "Palbo"),
        ("COMBO_Palbociclib_Tazemetostat", "Palbo+Taz"),
        ("COMBO_Palbociclib_Trametinib", "Palbo+Tram"),
        ("COMBO_Palbociclib_Dabrafenib_Trametinib", "Palbo+Dab+Tram"),
        ("COMBO_Dabrafenib_Trametinib", "Dab+Tram"),
        ("COMBO_Dabrafenib_Trametinib_Tazemetostat", "Dab+Tram+Taz"),
        ("COMBO_Tazemetostat_Decitabine_Vorinostat", "Taz+Decit+Vorin"),
    ]
    c_genes = ["d_MHCI4", "d_B2M", "d_TAP1", "d_IDO1", "d_CD274", "d_GPNMB", "d_PLAUR", "d_VIM", "d_MKI67", "d_CDK1"]
    c_glbl = ["Pan-MHC-I", "B2M", "TAP1", "IDO1", "PD-L1", "GPNMB", "PLAUR", "VIM (EMT)", "MKI67", "CDK1"]
    mat_c = np.zeros((len(c_conds), len(c_genes)))
    for ri, (cid, _) in enumerate(c_conds):
        for ci, col in enumerate(c_genes):
            mat_c[ri, ci] = float(atc.loc[cid, col]) if (cid in atc.index and col in atc.columns) else 0.0
    vmax_c = max(0.25, float(np.nanpercentile(np.abs(mat_c), 98)))
    imC = axC.imshow(mat_c, cmap="RdBu_r", vmin=-vmax_c, vmax=vmax_c, aspect="auto")
    axC.set_xticks(range(len(c_glbl)))
    axC.set_xticklabels(c_glbl, rotation=30, ha="right", fontsize=7.5)
    axC.set_yticks(range(len(c_conds)))
    axC.set_yticklabels([c[1] for c in c_conds], fontsize=7.6)
    for ri in range(len(c_conds)):
        for ci in range(len(c_genes)):
            v = mat_c[ri, ci]
            if abs(v) >= 0.015:
                tc = "white" if abs(v) > 0.62 * vmax_c else "#111111"
                axC.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=6.4, color=tc, fontweight="bold")
    cbarC = fig.colorbar(imC, ax=axC, fraction=0.036, pad=0.02)
    cbarC.set_label("Stage-2 Δ vs DMSO (13 Real ATCs)", fontsize=7.5)
    axC.set_title("C. Combinatorial Therapy Landscape (Triple-Lock & MAPK+CDK4/6i)", pad=10)

    # =========================================================================
    # PANEL D: Unbiased 50-Hallmark Mechanism Map (CDK4/6i Class, Combos & CBX2+EZH2 KO)
    # =========================================================================
    axD = fig.add_subplot(gs[1, 1])
    d_cols = [
        ("3c", "ATC", "DRUG_Palbociclib", "Palbo (ATC)"),
        ("3d", "Normal", "DRUG_Palbociclib", "Palbo (Norm)"),
        ("3d", "ATC", "DRUG_Ribociclib", "Ribo (ATC)"),
        ("3d", "ATC", "DRUG_Abemaciclib", "Abema (ATC)"),
        ("3d", "ATC", "COMBO_Palbociclib_Trametinib", "Palbo+Tram"),
        ("3d", "ATC", "COMBO_Palbociclib_Dabrafenib_Trametinib", "Palbo+Dab+Tr"),
        ("3d", "ATC", "COMBO_Tazemetostat_Decitabine_Vorinostat", "Taz+Dec+Vor"),
        ("3c", "ATC", "KO_EZH2", "EZH2 KO"),
        ("3d", "ATC", "KO_CBX2_EZH2", "CBX2+EZH2 KO"),
    ]
    d_hms = [
        ("INTERFERON_ALPHA_RESPONSE", "IFN-α Response"),
        ("INTERFERON_GAMMA_RESPONSE", "IFN-γ Response"),
        ("ALLOGRAFT_REJECTION", "Allograft / Immune"),
        ("TNFA_SIGNALING_VIA_NFKB", "TNFα / NF-κB"),
        ("EPITHELIAL_MESENCHYMAL_TRANSITION", "EMT"),
        ("HYPOXIA", "Hypoxia"),
        ("P53_PATHWAY", "p53 Pathway"),
        ("MYC_TARGETS_V1", "MYC Targets"),
        ("E2F_TARGETS", "E2F Targets"),
        ("G2M_CHECKPOINT", "G2/M Checkpoint"),
    ]
    mat_d = np.zeros((len(d_hms), len(d_cols)))
    for ri, (hk, _) in enumerate(d_hms):
        for ci, (src, tg, cid, _) in enumerate(d_cols):
            if src == "3c":
                sub = hm3c[(hm3c["cond_id"] == cid) & (hm3c["hallmark"] == hk)]
            else:
                sub = hm3d[(hm3d["tissue_group"] == tg) & (hm3d["cond_id"] == cid) & (hm3d["hallmark"] == hk)]
            mat_d[ri, ci] = float(sub["z_score"].iloc[0]) if len(sub) else 0.0

    imD = axD.imshow(mat_d, cmap="RdBu_r", vmin=-14.0, vmax=22.0, aspect="auto")
    axD.set_xticks(range(len(d_cols)))
    axD.set_xticklabels([c[3] for c in d_cols], rotation=32, ha="right", fontsize=7.2)
    axD.set_yticks(range(len(d_hms)))
    axD.set_yticklabels([h[1] for h in d_hms], fontsize=7.5)
    for ri in range(len(d_hms)):
        for ci in range(len(d_cols)):
            v = mat_d[ri, ci]
            if abs(v) >= 2.5:
                tc = "white" if (v > 12.0 or v < -8.0) else "#111111"
                axD.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=6.1, color=tc, fontweight="bold")
    cbarD = fig.colorbar(imD, ax=axD, fraction=0.036, pad=0.02)
    cbarD.set_label("Unbiased Hallmark Z-Score", fontsize=7.5)
    axD.set_title("D. Unbiased 50-Hallmark Pathways (Class, Safety, Combos & CBX2+EZH2 KO)", pad=10)

    png_out = OUT_DIR / "fig_study3d_class_safety_combos.png"
    pdf_out = OUT_DIR / "fig_study3d_class_safety_combos.pdf"
    fig.savefig(png_out, dpi=300)
    fig.savefig(pdf_out)
    plt.close(fig)
    print(f"[SAVED] {png_out} & {pdf_out}")


if __name__ == "__main__":
    main()
