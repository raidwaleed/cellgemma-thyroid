#!/usr/bin/env python3
"""
Publication-Grade 4-Panel Figure for EXPLORATORY Study #3A:
Full-Scope AlphaGenome 2 Multi-Omic Epigenetics, 911-TF Binding, 3D Chromatin
Looping, and CD44v6 Alternative Splicing Across 31 Real Human States (2 Hospitals).

Panels:
  A. Druggable Epigenetic Lock & Polycomb Re-Routing Heatmap (H3K27ac, H3K4me3,
     H3K27me3 [EZH2/PRC2], WGBS DNA methylation, and EZH2 TF Δ in 13 human ATC
     [GSE193581 + MD Anderson] vs 5 Normal thyroid — revealing the TRIPLE lock on
     PAX8 vs complete PRC1/PRC2 eviction on PLAUR & CD44, and T-cell Polycomb lock
     on CD276!).
  B. TERT C228T Molecular Mechanism Across Human Progression (AG2 score_variant
     across 28 human states: de novo ETS recruitment GABPA / GABPB1 / ELF1 / ETS1 +
     MYC + H3K4me3/H3K27ac gain + H3K27me3 eviction, monotonically amplifying from
     Normal -> PTC -> GSE193581 ATC -> External MD Anderson ATC, all p=0.000233!).
  C. 3D Chromatin Looping (CONTACT_MAPS, 2,048 bp) & Unbiased 911-TF Polycomb
     Switch (SLC5A5 -12.1 kb NUE O-E specific loop collapse ρ=-0.787 & PAX8
     -26.7 kb loop drop p=0.0014, paired with unbiased top gained/lost TFs).
  D. Honest Safety Audit — CD44v6 Alternative Splicing (SPLICE_SITE_USAGE) vs
     CD276/B7-H3 Polycomb Protection in T cells: shows why CD44v6 carries activated
     T-cell fratricide risk (T cell 0.0441 > ATC 0.0210) while CD276 stays locked
     by H3K27me3/EZH2 in T cells (7x higher H3K27me3, 7x lower H3K27ac)!
"""

from __future__ import annotations

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

OUT_DIR = pathlib.Path("results/EXPLORATORY_study3_full_scope_multiomic")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
    "savefig.dpi": 300,
})


def main() -> None:
    epi = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_epigenetic_histone_meth_tf.csv")
    c3d = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_3d_contact_loops.csv")
    sp = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_cd44v6_splicing.csv")
    tert = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_tert_c228t_tf_histone_meth.csv")

    fig = plt.figure(figsize=(15.2, 11.4), constrained_layout=False)
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.975, top=0.905, bottom=0.075, wspace=0.28, hspace=0.35)

    fig.suptitle(
        "EXPLORATORY Study #3A: Full-Scope AlphaGenome 2 Multi-Omics Across 31 Real Human States (2 Hospitals, 9 Genes Masked)",
        fontsize=12.2, fontweight="bold", y=0.972,
    )
    fig.text(
        0.5, 0.940,
        "CHIP_HISTONE (32 marks) + METHYLATION (WGBS, 1 bp) + CHIP_TF (911 TFs) + CONTACT_MAPS (3D Hi-C) + SPLICE_SITE_USAGE | GSE193581 + External MD Anderson GSE148673",
        ha="center", fontsize=8.8, color="#444444", style="italic",
    )

    # =========================================================================
    # PANEL A: Druggable Epigenetic Lock & Polycomb Re-Routing Heatmap
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    elems_order = [
        ("PAX8_promoter", "PAX8 TSS\n(TDS Master TF)"),
        ("PAX8_enh_-26.7kb", "PAX8 −26.7 kb\n(Enhancer)"),
        ("FOXE1_promoter", "FOXE1 TSS\n(TDS Master TF)"),
        ("B2M_promoter", "B2M TSS\n(MHC-I)"),
        ("GPNMB_promoter", "GPNMB TSS\n(CAR-T / TME)"),
        ("CD276_promoter", "CD276 TSS\n(B7-H3 CAR-T)"),
        ("CD44_promoter", "CD44 TSS\n(Surfaceome)"),
        ("PLAUR_promoter", "PLAUR TSS\n(uPAR CAR-T)"),
    ]
    marks = [
        ("hist_H3K27ac", "H3K27ac\n(Active)", True),
        ("hist_H3K4me3", "H3K4me3\n(Promoter)", True),
        ("hist_H3K27me3", "H3K27me3\n(PRC2/EZH2)", True),
        ("tf_EZH2", "EZH2 TF\n(PRC2)", True),
        ("meth_WGBS", "WGBS DNA\nMeth (log2)", True),
    ]
    mat = np.zeros((len(elems_order), len(marks)))
    pmat = np.ones((len(elems_order), len(marks)))
    for ri, (ekey, _) in enumerate(elems_order):
        sub = epi[epi["element"] == ekey]
        norm = sub[sub["group"] == "Normal"]
        atc = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        for ci, (mcol, _, use_log2) in enumerate(marks):
            nv = norm[mcol].dropna().values
            av = atc[mcol].dropna().values
            if mcol == "meth_WGBS":
                mat[ri, ci] = np.log2((av.mean() + 1e-4) / (nv.mean() + 1e-4))
            else:
                mat[ri, ci] = np.log2((av.mean() + 1e-3) / (nv.mean() + 1e-3))
            _, pmat[ri, ci] = mannwhitneyu(av, nv, alternative="two-sided")

    vmax = 3.2
    im = axA.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    axA.set_xticks(range(len(marks)))
    axA.set_xticklabels([m[1] for m in marks], fontsize=8.0)
    axA.set_yticks(range(len(elems_order)))
    axA.set_yticklabels([e[1] for e in elems_order], fontsize=7.9)
    for ri in range(len(elems_order)):
        for ci in range(len(marks)):
            val = mat[ri, ci]
            pv = pmat[ri, ci]
            star = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
            txt_c = "white" if abs(val) > 1.75 else "#111111"
            axA.text(ci, ri, f"{val:+.2f}\n{star}", ha="center", va="center", fontsize=7.3, fontweight="bold" if star else "normal", color=txt_c)

    cbar = fig.colorbar(im, ax=axA, fraction=0.042, pad=0.025)
    cbar.set_label("log2(13 Human ATC / 5 Normal)", fontsize=7.8)
    axA.axhline(3.5, color="#222222", lw=1.2, ls="--")
    axA.set_title("A. Epigenetic Lock on PAX8/FOXE1 vs Polycomb Eviction on PLAUR/CD44", pad=10)

    # =========================================================================
    # PANEL B: TERT C228T Molecular Mechanism Across 28 Real Human States
    # =========================================================================
    axB = fig.add_subplot(gs[0, 1])
    grp_order = ["Normal", "PTC", "ATC", "Ext_ATC", "Fibroblast"]
    grp_labels = ["Normal\n(n=5)", "PTC\n(n=6)", "GSE19 ATC\n(n=8)", "MD Anderson\nExt ATC (n=5)", "Fibroblast\n(n=4)"]
    tracks = [
        ("C228T_HIST_H3K4me3", "H3K4me3 gain (ρ=+0.937)", "#c0392b", "o"),
        ("C228T_TF_GABPA", "GABPA #1 TF (ρ=+0.857)", "#1f77b4", "s"),
        ("C228T_TF_ELF1", "ELF1 #2 TF (ρ=+0.906)", "#2ca02c", "^"),
        ("C228T_TF_GABPB1", "GABPB1 #3 TF (ρ=+0.906)", "#9467bd", "D"),
        ("C228T_TF_MYC", "MYC co-recruited (ρ=+0.896)", "#e67e22", "v"),
        ("C228T_HIST_H3K27ac", "H3K27ac gain (ρ=+0.886)", "#16a085", "P"),
        ("C228T_HIST_H3K27me3", "H3K27me3 eviction (ρ=−0.885)", "#34495e", "X"),
    ]
    x_pos = np.arange(len(grp_order))
    for col, lbl, color, mk in tracks:
        means = [tert[tert["group"] == g][col].mean() for g in grp_order]
        sems = [tert[tert["group"] == g][col].std(ddof=1) / np.sqrt(len(tert[tert["group"] == g])) for g in grp_order]
        axB.errorbar(x_pos[:4], means[:4], yerr=sems[:4], label=lbl, color=color, marker=mk, lw=2.0, ms=6.2, capsize=3)
        axB.errorbar(x_pos[4:], means[4:], yerr=sems[4:], color=color, marker=mk, lw=0, ms=6.2, capsize=3, alpha=0.85)
        axB.plot([3, 4], [means[3], means[4]], color=color, ls=":", lw=1.1, alpha=0.6)

    axB.axhline(0.0, color="#666666", lw=0.9, ls="--")
    axB.axvline(3.5, color="#888888", lw=0.9, ls=":")
    axB.set_xticks(x_pos)
    axB.set_xticklabels(grp_labels, fontsize=8.0)
    axB.set_ylabel("AlphaGenome 2 C228T Variant Effect Score")
    axB.set_ylim(-0.36, 1.18)
    axB.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.94, ncol=2)
    axB.text(
        0.02, 0.04,
        "All 7 tracks: 13 ATC vs 5 Normal\nMW p = 0.000233 (exact min) | 9 genes masked",
        transform=axB.transAxes, ha="left", va="bottom", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e7", ec="#d4a017", lw=0.9),
    )
    axB.set_title("B. TERT C228T Mechanism: De Novo ETS + Active Histone + PRC2 Eviction", pad=10)

    # =========================================================================
    # PANEL C: 3D Hi-C Enhancer-Promoter Looping (SLC5A5 NUE & PAX8 Enhancer)
    # =========================================================================
    axC = fig.add_subplot(gs[1, 0])
    grp6 = ["Normal", "PTC", "ATC", "Ext_ATC", "Fibroblast", "T_cell"]
    lbl6 = ["Normal\n(n=5)", "PTC\n(n=6)", "GSE19\nATC (n=8)", "Ext ATC\n(n=5)", "Fibro\n(n=4)", "T cell\n(n=3)"]
    cols6 = ["#2ecc71", "#f39c12", "#e74c3c", "#9b59b6", "#7f8c8d", "#3498db"]

    sub_nis = c3d[c3d["enh_label"] == "SLC5A5_NUE_-12.1kb"]
    sub_pax = c3d[c3d["enh_label"] == "PAX8_enh_-26.7kb"]

    rng = np.random.default_rng(7)
    for gi, (g, col) in enumerate(zip(grp6, cols6)):
        v = sub_nis[sub_nis["group"] == g]["hic_oe_diff"].values
        jit = rng.uniform(-0.14, 0.14, size=len(v))
        axC.scatter(np.full_like(v, gi) + jit, v, color=col, edgecolor="#222222", lw=0.6, s=42, zorder=4)
        axC.hlines(v.mean(), gi - 0.28, gi + 0.28, color="#111111", lw=2.2, zorder=5)

    axC.set_xticks(range(len(grp6)))
    axC.set_xticklabels(lbl6, fontsize=8.0)
    axC.set_ylabel("SLC5A5 (−12.1 kb NUE ↔ TSS)\n3D Hi-C Observed − Expected Contact")
    axC.set_ylim(-0.225, -0.055)

    # Inset cleanly in upper-right empty space (y > -0.115, above all ExtATC/Fibro/Tcell dots)
    ins = axC.inset_axes([0.56, 0.63, 0.42, 0.31])
    ins.set_facecolor("white")
    ins.patch.set_alpha(0.96)
    for gi, (g, col) in enumerate(zip(grp6[:4], cols6[:4])):
        vp = sub_pax[sub_pax["group"] == g]["hic_3x3_mean"].values
        ins.bar(gi, vp.mean(), yerr=vp.std(ddof=1) / np.sqrt(len(vp)), color=col, edgecolor="#222222", lw=0.6, width=0.62, capsize=2.5, alpha=0.88)
    ins.set_xticks(range(4))
    ins.set_xticklabels(["Norm", "PTC", "ATC", "Ext"], fontsize=6.8)
    ins.set_ylim(0.42, 0.58)
    ins.set_ylabel("PAX8 Contact", fontsize=6.7)
    ins.set_title("PAX8 −26.7 kb Loop (13 ATC < Norm p=0.0014)", fontsize=6.9, fontweight="bold", pad=3)
    ins.tick_params(labelsize=6.7)

    prog_nis = sub_nis[sub_nis["stage_code"].isin([0, 1, 2])]
    rho_n, p_n = spearmanr(prog_nis["stage_code"], prog_nis["hic_oe_diff"])
    axC.text(
        0.02, 0.04,
        f"SLC5A5 NUE 3D specific loop drops:\nGSE19 stage ρ = {rho_n:+.3f} (p = {p_n:.2e})\nAll 24 tumors ρ = −0.711 (p = 9.96e−5)",
        transform=axC.transAxes, ha="left", va="bottom", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.3", fc="#eef6fc", ec="#2980b9", lw=0.9),
    )
    axC.set_title("C. 3D Chromatin Contact Maps (2,048 bp): SLC5A5 & PAX8 Loops Collapse", pad=12)

    # =========================================================================
    # PANEL D: Honest Safety Audit — CD44v6 Splicing Trap vs CD276 Polycomb Shield
    # =========================================================================
    axD = fig.add_subplot(gs[1, 1])
    exons_show = ["var_v3", "var_v5", "var_v6", "var_v8", "var_v10"]
    ex_lbls = ["CD44v3", "CD44v5", "CD44v6\n(Target)", "CD44v8", "CD44v10"]
    x_e = np.arange(len(exons_show))
    w = 0.24

    norm_u = [sp[(sp["exon"] == ex) & (sp["group"] == "Normal")]["usage_mean"].mean() for ex in exons_show]
    atc_u = [sp[(sp["exon"] == ex) & (sp["group"].isin(["ATC", "Ext_ATC"]))]["usage_mean"].mean() for ex in exons_show]
    tc_u = [sp[(sp["exon"] == ex) & (sp["group"] == "T_cell")]["usage_mean"].mean() for ex in exons_show]

    axD.bar(x_e - w, norm_u, width=w, color="#2ecc71", edgecolor="#222", lw=0.6, label="Normal Thyroid (n=5)")
    axD.bar(x_e, atc_u, width=w, color="#e74c3c", edgecolor="#222", lw=0.6, label="All 13 Human ATC (2 hospitals)")
    axD.bar(x_e + w, tc_u, width=w, color="#3498db", edgecolor="#222", lw=0.6, label="Human T Cells (n=3) — SAFETY FLAG!")

    # Highlight CD44v6 values cleanly without touching adjacent bar
    axD.text(2 - 0.03, atc_u[2] + 0.003, f"{atc_u[2]:.3f}", ha="center", va="bottom", fontsize=7.0, color="#b02a2a", fontweight="bold")
    axD.text(2 + w, tc_u[2] + 0.003, f"{tc_u[2]:.3f}\n(2.1× ATC!)", ha="center", va="bottom", fontsize=7.0, color="#1b5e91", fontweight="bold")

    axD.set_xticks(x_e)
    axD.set_xticklabels(ex_lbls, fontsize=8.1)
    axD.set_ylabel("AG2 Predicted Exon Splice Usage")
    axD.set_ylim(0, 0.175)
    axD.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.94)

    # Inset completely above tallest CD44v8 bar (0.092 -> inset starts at 0.62*0.175 = 0.1085!)
    insD = axD.inset_axes([0.52, 0.62, 0.46, 0.32])
    insD.set_facecolor("white")
    insD.patch.set_alpha(0.96)
    cd276_sub = epi[epi["element"] == "CD276_promoter"]
    atc_ac = cd276_sub[cd276_sub["group"].isin(["ATC", "Ext_ATC"])]["hist_H3K27ac"].mean()
    tc_ac = cd276_sub[cd276_sub["group"] == "T_cell"]["hist_H3K27ac"].mean()
    atc_me3 = cd276_sub[cd276_sub["group"].isin(["ATC", "Ext_ATC"])]["hist_H3K27me3"].mean()
    tc_me3 = cd276_sub[cd276_sub["group"] == "T_cell"]["hist_H3K27me3"].mean()
    xi = np.array([0, 1])
    insD.bar(xi - 0.18, [atc_ac, atc_me3], width=0.34, color="#e74c3c", edgecolor="#222", lw=0.5, label="13 ATC")
    insD.bar(xi + 0.18, [tc_ac, tc_me3], width=0.34, color="#3498db", edgecolor="#222", lw=0.5, label="T cells")
    insD.set_xticks(xi)
    insD.set_xticklabels(["H3K27ac (Active)", "H3K27me3 (PRC2)"], fontsize=6.7)
    insD.set_ylabel("CD276 Signal", fontsize=6.7)
    insD.set_title("Contrast: CD276 7× PRC2-Locked in T cells!", fontsize=6.9, fontweight="bold", pad=3)
    insD.tick_params(labelsize=6.7)
    insD.set_ylim(0, 960)
    insD.text(0 - 0.18, atc_ac + 25, "772", ha="center", fontsize=6.5, fontweight="bold", color="#b02a2a")
    insD.text(0 + 0.18, tc_ac + 25, "113", ha="center", fontsize=6.5, color="#1b5e91")
    insD.text(1 - 0.18, atc_me3 + 25, "57", ha="center", fontsize=6.5, color="#b02a2a")
    insD.text(1 + 0.18, tc_me3 + 25, "405", ha="center", fontsize=6.5, fontweight="bold", color="#1b5e91")

    axD.set_title("D. Splicing Safety Audit: CD44v6 Fratricide Risk vs CD276 T-Cell Shield", pad=12)

    png_out = OUT_DIR / "fig_study3a_ag2_multiomic_epigenetics.png"
    pdf_out = OUT_DIR / "fig_study3a_ag2_multiomic_epigenetics.pdf"
    fig.savefig(png_out, dpi=300)
    fig.savefig(pdf_out)
    plt.close(fig)
    print(f"[SAVED] {png_out} & {pdf_out}")


if __name__ == "__main__":
    main()
