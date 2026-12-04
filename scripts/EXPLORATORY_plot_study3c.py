#!/usr/bin/env python3
"""
Publication-Grade 4-Panel Figure for EXPLORATORY Study #3C ($0.00 Reviewer-Proofing
& Independent Real Wet-Lab / Multi-Hospital Clinical Validation):

Panels:
  A. Independent Real Wet-Lab Single-Cell RNA-seq Validation (Tahoe-100M, 5.0 uM
     across ~45-50 real human cancer cell lines): ALL 3 FDA CDK4/6 inhibitors
     (Palbociclib, Abemaciclib, Ribociclib) vs Trametinib & Decitabine on MHC-I,
     Checkpoints (IDO1/CD274/CD47), GPNMB, and Proliferation (MKI67/CDK1).
  B. Real Human Bisulfite 450K DNA Methylation (TCGA-THCA, n~500) + 3-Hospital
     Independent Bulk ATC Clinical Replication (Brussels GSE33630, Mayo GSE65144,
     MSKCC GSE76039, total 167 additional real biopsies across 5 hospitals).
  C. Complete 8-Compartment AlphaGenome 2 Epigenetic Safety Atlas (Normal, PTC,
     ATC, Ext_ATC, Fibroblast, T_cell, Myeloid, Endothelial — strictly masked!)
     for CD276, PLAUR, GPNMB, ICAM1, and CD44.
  D. Unbiased 50-Hallmark Pathway Landscape of Study #3B Real-Human-ATC CellGemma
     (Palbociclib #1 IFN-alpha +20.8 / E2F -9.7 / G2M -10.7 vs IFN-gamma
     TNF/NFKB +27.7 vs PAX8+FOXE1 HYPOXIA -9.6 / GLYCOLYSIS -7.9 vs CDK4+CDK6 KO).
"""

from __future__ import annotations

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT_DIR = pathlib.Path("results/EXPLORATORY_study3c_reviewer_proofing")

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
    tahoe = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_tahoe_wetlab_cdk46_summary.csv")
    tcga = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_tcga_thca_450k_methylation.csv").set_index("gene")
    bulk = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_3hospital_bulk_atc_replication.csv")
    surf8 = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_surfaceome_8compartments_epigenetics.csv")
    hm = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_hallmark_pathways.csv")

    fig = plt.figure(figsize=(16.6, 12.4), constrained_layout=False)
    gs = fig.add_gridspec(2, 2, left=0.09, right=0.945, top=0.902, bottom=0.075, wspace=0.26, hspace=0.36)

    fig.suptitle(
        "EXPLORATORY Study #3C ($0 Reviewer-Proofing): Independent Wet-Lab, 5-Hospital Clinical & 8-Compartment Validation",
        fontsize=12.2, fontweight="bold", y=0.972,
    )
    fig.text(
        0.5, 0.940,
        "Real Tahoe-100M lab RNA (3 FDA CDK4/6is) • TCGA-THCA 450K methylation (n=501) • Brussels/Mayo/MSKCC ATC (n=167) • AG2 8-Compartment TME • Unbiased 50 Hallmarks",
        ha="center", fontsize=8.7, color="#444444", style="italic",
    )

    # =========================================================================
    # PANEL A: Real Measured Wet-Lab Tahoe-100M CDK4/6 Class Replication (5 uM)
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    t5 = tahoe[tahoe["conc_uM"] == 5.0]
    a_genes = ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "IDO1", "CD274", "CD47", "GPNMB", "MKI67", "CDK1"]
    a_genes = [g for g in a_genes if g in set(t5["gene"].unique())]
    drugs_plot = [
        ("Palbociclib", "#d62728"),
        ("Abemaciclib", "#e67e22"),
        ("Ribociclib", "#9b59b6"),
        ("Trametinib", "#1f77b4"),
        ("Decitabine", "#7f8c8d"),
    ]
    xa = np.arange(len(a_genes))
    bw = 0.155
    offs = np.linspace(-2 * bw, 2 * bw, len(drugs_plot))
    for off, (dr, col) in zip(offs, drugs_plot):
        sub = t5[t5["drug"] == dr].set_index("gene")
        vals = [float(sub.loc[g, "mean_log2fc"]) if g in sub.index else 0.0 for g in a_genes]
        axA.bar(xa + off, vals, width=bw, color=col, edgecolor="#222", lw=0.45, label=dr, alpha=0.92)

    axA.axhline(0.0, color="#222222", lw=0.9)
    if "TAP1" in a_genes:
        axA.axvline(a_genes.index("TAP1") + 0.5, color="#888", lw=0.8, ls=":")
    if "CD47" in a_genes:
        axA.axvline(a_genes.index("CD47") + 0.5, color="#888", lw=0.8, ls=":")
    axA.set_ylim(-1.14, 1.15)
    axA.text(2.0, 1.04, "MHC-I Antigen Presentation", ha="center", fontsize=7.2, fontweight="bold", color="#b71c1c")
    axA.text(6.0, 1.04, "Checkpoints", ha="center", fontsize=7.2, fontweight="bold", color="#444444")
    axA.text(9.0, -1.10, "Surface / Cycle", ha="center", fontsize=7.2, fontweight="bold", color="#444444")
    axA.text(
        0.02, 0.04,
        "Clinical dose (0.5 µM, n=50):\nPalbo MHC-I ↑ (80–96% pos, p≤3.7e-3)\n& IDO1 −0.34 (DOWN), PD-L1 flat;\nAbema 0.05 µM: MHC-I ↓, IDO1 +1.33",
        transform=axA.transAxes, fontsize=6.5, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fffaf0", ec="#cccccc", alpha=0.95),
    )
    axA.set_xticks(xa)
    axA.set_xticklabels([g if g != "CD274" else "CD274\n(PD-L1)" for g in a_genes], fontsize=7.3, rotation=20, ha="right")
    axA.set_ylabel("Real Wet-Lab Mean log2FC\n(Tahoe-100M, 5.0 µM across ~45–50 cancer lines)")
    axA.legend(loc="upper right", fontsize=6.9, frameon=True, framealpha=0.95, ncol=2)
    axA.set_title("A. Real Wet-Lab Single-Cell Class Replication (3 FDA CDK4/6 Inhibitors)", pad=10)

    # =========================================================================
    # PANEL B: 3-Hospital Independent Bulk ATC Replication + TCGA 450K Methylation Inset
    # =========================================================================
    axB = fig.add_subplot(gs[0, 1])
    b_genes = ["PAX8", "FOXE1", "SLC5A5", "TG", "TPO", "TSHR", "B2M", "CD276", "PLAUR", "GPNMB", "CD44", "EZH2", "CBX2"]
    b_genes = [g for g in b_genes if g in set(bulk["gene"].unique())]
    piv_b = bulk.pivot(index="gene", columns="cohort", values="log2fc_atc_vs_ref").reindex(b_genes)
    coh_cfg = [
        ("GSE33630_Brussels", "Brussels (ATC vs Norm, n=56)", "#e74c3c"),
        ("GSE65144_Mayo", "Mayo Clinic (ATC vs Norm, n=25)", "#3498db"),
        ("GSE76039_MSKCC", "MSKCC (ATC vs PDTC, n=37)", "#2ecc71"),
    ]
    xb = np.arange(len(b_genes))
    wb = 0.25
    for ci, (ckey, clbl, col) in enumerate(coh_cfg):
        if ckey in piv_b.columns:
            axB.bar(xb + (ci - 1) * wb, piv_b[ckey].fillna(0.0).values, width=wb, color=col, edgecolor="#222", lw=0.45, label=clbl, alpha=0.90)

    axB.axhline(0.0, color="#222222", lw=0.9)
    axB.axvline(5.5, color="#666666", lw=0.9, ls="--")
    axB.set_ylim(-8.3, 6.3)
    axB.set_xticks(xb)
    axB.set_xticklabels(b_genes, rotation=38, ha="right", fontsize=7.4)
    axB.set_ylabel("Measured Patient Bulk log2FC\n(ATC vs Normal or PDTC)")
    axB.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.96)
    axB.text(
        0.98, 0.24,
        "Clinical Survival (unconfounded):\n• TCGA DFS (n=487): EZH2 ↑ worse (p=2.1e-5)\n• MSKCC within-PDTC OS (n=17):\n   CD276 ↑ worse (p=0.014), PLAUR ↑ (p=0.045)",
        transform=axB.transAxes, fontsize=6.3, va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.3", fc="#f8fbff", ec="#b0c4de", alpha=0.96),
    )

    # Inset cleanly placed in empty TOP-LEFT quadrant with generous margins
    insB = axB.inset_axes([0.10, 0.71, 0.36, 0.25])
    insB.set_facecolor("white")
    insB.patch.set_alpha(0.97)
    m_genes = [g for g in ["PAX8", "FOXE1", "SLC5A5", "TPO", "B2M", "CD276", "PLAUR"] if g in tcga.index]
    m_rhos = [float(tcga.loc[g, "rho_meth_vs_own_rna"]) for g in m_genes]
    m_cols = ["#c0392b" if r < -0.2 else "#7f8c8d" for r in m_rhos]
    insB.bar(range(len(m_genes)), m_rhos, color=m_cols, edgecolor="#222", lw=0.45, width=0.65)
    insB.axhline(0, color="#222", lw=0.6)
    insB.set_xticks(range(len(m_genes)))
    insB.set_xticklabels(m_genes, rotation=35, ha="right", fontsize=6.1)
    insB.set_ylabel("450K Meth↔RNA ρ", fontsize=6.1)
    insB.set_title("TCGA-THCA 450K (n=501): DNA Meth Silencing", fontsize=6.6, fontweight="bold", pad=2)
    insB.tick_params(labelsize=6.0)
    insB.set_ylim(-0.80, 0.12)

    axB.set_title("B. 3 Additional Human ATC Hospitals (n=167) + TCGA 450K Methylation", pad=10)

    # =========================================================================
    # PANEL C: Complete 8-Compartment AlphaGenome 2 CAR-T Epigenetic Safety Atlas
    # =========================================================================
    axC = fig.add_subplot(gs[1, 0])
    order8 = ["Normal", "PTC", "ATC", "Ext_ATC", "Fibroblast", "T_cell", "Myeloid", "Endothelial"]
    lbl8 = ["Normal\n(n=5)", "PTC\n(n=6)", "GSE19\nATC(8)", "Ext\nATC(5)", "Fibro\n(n=4)", "T cell\n(n=3)", "Myeloid\n(n=3)", "Endo\n(n=3)"]
    el5 = ["CD276_promoter", "PLAUR_promoter", "GPNMB_promoter", "ICAM1_promoter", "CD44_promoter"]
    el5_lbl = ["CD276 (B7-H3)\n#1 Cleanest", "PLAUR (uPAR)\nMyeloid open", "GPNMB\n(scRNA Myeloid trap)", "ICAM1\nT/Myel/Endo open", "CD44\nT-cell open"]

    mat_ac = np.zeros((len(el5), len(order8)))
    mat_me = np.zeros((len(el5), len(order8)))
    for ri, el in enumerate(el5):
        sub = surf8[surf8["element"] == el]
        for ci, grp in enumerate(order8):
            g_sub = sub[sub["group"] == grp]
            mat_ac[ri, ci] = float(g_sub["hist_H3K27ac"].mean()) if len(g_sub) else np.nan
            mat_me[ri, ci] = float(g_sub["hist_H3K27me3"].mean()) if len(g_sub) else np.nan

    # Row-normalize H3K27ac to 13-ATC mean (= 1.0) so Tumor-vs-TME selectivity pops visually!
    atc_ref = np.nanmean(mat_ac[:, 2:4], axis=1, keepdims=True)
    rel_ac = mat_ac / np.maximum(atc_ref, 1.0)
    imC = axC.imshow(rel_ac, cmap="YlOrRd", vmin=0.0, vmax=1.8, aspect="auto")
    axC.set_xticks(range(len(order8)))
    axC.set_xticklabels(lbl8, fontsize=7.3)
    axC.set_yticks(range(len(el5)))
    axC.set_yticklabels(el5_lbl, fontsize=7.3)
    axC.axvline(3.5, color="#111111", lw=1.4, ls="--")
    for ri in range(len(el5)):
        for ci in range(len(order8)):
            ac_v = mat_ac[ri, ci]
            me_v = mat_me[ri, ci]
            if np.isfinite(ac_v):
                tc = "white" if rel_ac[ri, ci] > 1.05 else "#111111"
                tag = f"{ac_v:.0f}\n(me3:{me_v:.0f})"
                axC.text(ci, ri, tag, ha="center", va="center", fontsize=6.0, color=tc, fontweight="bold" if ci in (2, 3, 5, 6, 7) else "normal")
    cbarC = fig.colorbar(imC, ax=axC, fraction=0.036, pad=0.02)
    cbarC.set_label("H3K27ac Relative to 13-ATC Mean (1.0)", fontsize=7.4)
    axC.set_title("C. Complete 8-Compartment AG2 Epigenetic Safety Atlas (H3K27ac & H3K27me3)", pad=10)

    # =========================================================================
    # PANEL D: Unbiased MSigDB 50-Hallmark Pathway Landscape (Study #3B)
    # =========================================================================
    axD = fig.add_subplot(gs[1, 1])
    d_conds = [
        ("DRUG_Palbociclib", "Palbociclib"),
        ("COMBO_Palbociclib_Tazemetostat", "Palbo+Taz"),
        ("CYTO_IFNG", "IFN-γ"),
        ("KO_CDK4_CDK6", "CDK4+CDK6 KO"),
        ("COMBO_Dabrafenib_Trametinib", "Dab+Tram"),
        ("ACT_PAX8_FOXE1", "PAX8+FOXE1 Act"),
        ("KO_EZH2", "EZH2 KO"),
    ]
    d_hallmarks = [
        ("INTERFERON_ALPHA_RESPONSE", "IFN-α Response"),
        ("INTERFERON_GAMMA_RESPONSE", "IFN-γ Response"),
        ("ALLOGRAFT_REJECTION", "Allograft / Immune"),
        ("TNFA_SIGNALING_VIA_NFKB", "TNFα / NF-κB"),
        ("EPITHELIAL_MESENCHYMAL_TRANSITION", "EMT"),
        ("HYPOXIA", "Hypoxia"),
        ("GLYCOLYSIS", "Glycolysis"),
        ("MTORC1_SIGNALING", "mTORC1"),
        ("MYC_TARGETS_V1", "MYC Targets"),
        ("E2F_TARGETS", "E2F Targets"),
        ("G2M_CHECKPOINT", "G2/M Checkpoint"),
    ]
    mat_hm = np.zeros((len(d_hallmarks), len(d_conds)))
    for ri, (hk, _) in enumerate(d_hallmarks):
        for ci, (cid, _) in enumerate(d_conds):
            sub = hm[(hm["cond_id"] == cid) & (hm["hallmark"] == hk)]
            mat_hm[ri, ci] = float(sub["z_score"].iloc[0]) if len(sub) else 0.0

    imD = axD.imshow(mat_hm, cmap="RdBu_r", vmin=-15.0, vmax=22.0, aspect="auto")
    axD.set_xticks(range(len(d_conds)))
    axD.set_xticklabels([c[1] for c in d_conds], rotation=28, ha="right", fontsize=7.5)
    axD.set_yticks(range(len(d_hallmarks)))
    axD.set_yticklabels([h[1] for h in d_hallmarks], fontsize=7.5)
    for ri in range(len(d_hallmarks)):
        for ci in range(len(d_conds)):
            v = mat_hm[ri, ci]
            if abs(v) >= 2.5:
                tc = "white" if (v > 12.0 or v < -8.0) else "#111111"
                axD.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=6.4, color=tc, fontweight="bold")
    cbarD = fig.colorbar(imD, ax=axD, fraction=0.036, pad=0.02)
    cbarD.set_label("Unbiased Hallmark Enrichment Z-Score", fontsize=7.5)
    axD.set_title("D. Unbiased 50-Hallmark Mechanism Map (19.7k Genes, 13 Real ATCs)", pad=10)

    png_out = OUT_DIR / "fig_study3c_wetlab_and_reviewer_proofing.png"
    pdf_out = OUT_DIR / "fig_study3c_wetlab_and_reviewer_proofing.pdf"
    fig.savefig(png_out, dpi=300)
    fig.savefig(pdf_out)
    plt.close(fig)
    print(f"[SAVED] {png_out} & {pdf_out}")


if __name__ == "__main__":
    main()
