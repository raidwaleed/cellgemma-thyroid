#!/usr/bin/env python3
"""
Generate a 4-panel publication-grade summary figure for the EXPLORATORY
AlphaGenome 2 Gate-0 Feasibility Audit.

Outputs (in results/EXPLORATORY_alphagenome2_gate0/):
  - fig_ag2_gate0_overview.png (300 DPI)
  - fig_ag2_gate0_overview.pdf (vector)
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy.stats import pearsonr, spearmanr

OUT_DIR = Path("results/EXPLORATORY_alphagenome2_gate0")


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    summary = json.loads((OUT_DIR / "EXPLORATORY_gate0_summary.json").read_text())
    pc_vars = [100.0 * v for v in summary["gate0_2"]["pca_var_explained_top3"]]

    s1 = pd.read_csv(OUT_DIR / "EXPLORATORY_gate0_1_variant_summary.csv")
    p2 = pd.read_csv(OUT_DIR / "EXPLORATORY_gate0_2_pairwise_metrics.csv")
    pca = pd.read_csv(OUT_DIR / "EXPLORATORY_gate0_2_pca_coords.csv")
    t3b = pd.read_csv(OUT_DIR / "EXPLORATORY_gate0_3B_vs_measured_tahoe.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.2, 11.2), dpi=300)
    fig.subplots_adjust(left=0.135, right=0.975, top=0.905, bottom=0.075, wspace=0.29, hspace=0.36)

    fig.suptitle(
        "EXPLORATORY Gate-0 Feasibility Audit: AlphaGenome 2 (v2.1.0) × Tahoe-100M plate3 × DepMap 26Q3",
        fontsize=13, fontweight="bold", y=0.965, color="#111827",
    )
    fig.text(
        0.55, 0.935,
        "Pre-preregistration CPU-only audit ($0.00, 0 frozen files modified) — thyroid variant specificity, scRNA vs bulk modality shift, and drug-conditioned DNA chromatin predictions",
        ha="center", fontsize=8.8, color="#4B5563",
    )

    # ------------------------------------------------------------------
    # Panel A: Gate-0.1 Thyroid Cell-Type Specificity (ATAC risk-oriented)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    atac_df = s1[s1["output_type"] == "ATAC"].copy()
    v_order = [
        "TERT_C250T", "TERT_C228T", "FOXE1_rs1867277", "DIRC3_rs966423",
        "FOXE1_rs965513", "PTCSC3_NKX2-1_rs944289", "NRG1_rs2439302",
    ]
    v_pretty = [
        "TERT C250T\n(somatic)", "TERT C228T\n(somatic)", "FOXE1 rs1867277\n(GWAS 5'UTR)",
        "DIRC3 rs966423\n(GWAS 2q35)", "FOXE1 rs965513\n(GWAS -59kb)",
        "PTCSC3 rs944289\n(GWAS 14q13)", "NRG1 rs2439302\n(GWAS 8p12)",
    ]
    c_order = ["thyroid_follicular_cell", "thyroid_gland_bulk", "thyroid_fibroblast", "A549_catalog", "HT29_catalog"]
    c_labels = ["Thyroid\nFollicular", "Thyroid\nBulk", "Thyroid\nFibroblast", "A549\n(KRAS)", "HT-29\n(BRAF)"]
    piv = atac_df.pivot_table(index="variant_label", columns="condition_label", values="mean_risk_score", aggfunc="first")
    mat = piv.loc[v_order, c_order].values

    vis = np.arcsinh(mat * 10.0) / np.arcsinh(20.0)
    ax.imshow(vis, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(c_order)))
    ax.set_xticklabels(c_labels, fontsize=8)
    ax.set_yticks(range(len(v_order)))
    ax.set_yticklabels(v_pretty, fontsize=7.9)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_col = "white" if abs(vis[i, j]) > 0.55 else "#111827"
            ax.text(
                j, i, f"{val:+.3f}", ha="center", va="center", fontsize=7.4,
                fontweight="bold" if i < 2 or abs(val) >= 0.035 else "normal",
                color=txt_col,
            )
    ax.axhline(1.5, color="#111827", lw=1.4, ls="--")
    ax.set_title("A. Gate-0.1: Local ATAC Effect (Risk − Ref) Across 5 Catalog Conditions", loc="left", pad=8)
    ax.text(
        0.0, -0.18,
        "Color scale: arcsinh(10×) so somatic TERT (+0.59 to +1.93) and GWAS (±0.01–0.11) are both legible.\n"
        "0/13 Study #1 thyroid lines are in AG2's 265-line catalog; follicular cell beats bulk & fibroblast on TERT & DIRC3.",
        transform=ax.transAxes, fontsize=7.2, color="#4B5563",
    )

    # ------------------------------------------------------------------
    # Panel B: Gate-0.2 PCA of encode_cells (256-D) — Real scRNA vs Bulk Shift
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    line_colors = {
        "LOX-IMVI": "#2563EB",
        "A549": "#059669",
        "HT-29": "#D97706",
        "8505C": "#DC2626",
        "B-CPAP": "#9333EA",
    }
    for (cl, src), grp in pca.groupby(["cell_line", "source"]):
        marker = "o" if src == "tahoe_plate3" else "^"
        alpha = 0.20 if src == "tahoe_plate3" else 0.50
        size = 11 if src == "tahoe_plate3" else 20
        ax.scatter(grp["PC1"], grp["PC2"], c=line_colors[cl], marker=marker, s=size, alpha=alpha, edgecolors="none")

    cent = pca.groupby(["label", "source", "cell_line", "condition"])[["PC1", "PC2"]].mean().reset_index()
    sc_label_offsets = {
        "LOX-IMVI": (0.042, 0.045, "left"),
        "A549": (-0.050, 0.032, "right"),
        "HT-29": (0.0, 0.036, "center"),
    }
    for cl in ["LOX-IMVI", "A549", "HT-29"]:
        c_dmso = cent[(cent["cell_line"] == cl) & (cent["condition"] == "DMSO_w1")].iloc[0]
        c_tram = cent[(cent["cell_line"] == cl) & (cent["condition"] == "Trametinib")].iloc[0]
        ax.scatter(c_dmso["PC1"], c_dmso["PC2"], c=line_colors[cl], marker="o", s=72, edgecolors="black", lw=1.0, zorder=5)
        ax.scatter(c_tram["PC1"], c_tram["PC2"], c=line_colors[cl], marker="s", s=72, edgecolors="black", lw=1.0, zorder=5)
        ax.annotate(
            "", xy=(c_tram["PC1"], c_tram["PC2"]), xytext=(c_dmso["PC1"], c_dmso["PC2"]),
            arrowprops=dict(arrowstyle="->", color="#111827", lw=1.5), zorder=6,
        )
        dx, dy, ha = sc_label_offsets[cl]
        ax.annotate(
            f"{cl}\n(scRNA)", xy=(c_dmso["PC1"], c_dmso["PC2"]),
            xytext=(c_dmso["PC1"] + dx, c_dmso["PC2"] + dy),
            ha=ha, va="center", fontsize=7.7, fontweight="bold", color=line_colors[cl],
            arrowprops=dict(arrowstyle="-", color=line_colors[cl], lw=0.7, alpha=0.6),
        )

    bulk_label_pos = {
        "B-CPAP": (0.140, -0.075, "center"),
        "A549": (0.005, -0.175, "right"),
        "8505C": (0.065, -0.228, "center"),
    }
    for cl in ["A549", "8505C", "B-CPAP"]:
        c_b2 = cent[(cent["cell_line"] == cl) & (cent["condition"] == "Bulk_2k")].iloc[0]
        c_b50 = cent[(cent["cell_line"] == cl) & (cent["condition"] == "Bulk_50k")].iloc[0]
        ax.scatter(c_b2["PC1"], c_b2["PC2"], c=line_colors[cl], marker="^", s=85, edgecolors="black", lw=1.0, zorder=6)
        ax.scatter(c_b50["PC1"], c_b50["PC2"], c=line_colors[cl], marker="D", s=62, edgecolors="black", lw=0.9, zorder=6)
        tx, ty, ha = bulk_label_pos[cl]
        ax.annotate(
            f"{cl} Bulk", xy=(c_b2["PC1"], c_b2["PC2"]), xytext=(tx, ty),
            ha=ha, va="center", fontsize=7.7, fontweight="bold", color=line_colors[cl],
            arrowprops=dict(arrowstyle="-", color=line_colors[cl], lw=0.8),
        )

    a549_sc = cent[(cent["cell_line"] == "A549") & (cent["condition"] == "DMSO_w1")].iloc[0]
    a549_bk = cent[(cent["cell_line"] == "A549") & (cent["condition"] == "Bulk_2k")].iloc[0]
    ax.annotate(
        "", xy=(a549_bk["PC1"], a549_bk["PC2"]), xytext=(a549_sc["PC1"], a549_sc["PC2"]),
        arrowprops=dict(arrowstyle="<->", color="#B91C1C", lw=1.6, ls="--"), zorder=4,
    )
    ax.text(
        -0.015, -0.088,
        "SAME LINE (A549)\nBulk 2k vs scRNA:\n6.35× A549 well noise\ncosine = 0.54",
        ha="center", va="center", fontsize=7.4, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec="#DC2626", lw=0.9),
    )

    ax.set_xlim(-0.245, 0.215)
    ax.set_ylim(-0.255, 0.175)
    ax.set_xlabel(f"PC1 ({pc_vars[0]:.1f}% var) — Lineage & Perturbation Variance")
    ax.set_ylabel(f"PC2 ({pc_vars[1]:.1f}% var) — Modality Shift (scRNA Top vs Bulk Bottom)")
    ax.set_title("B. Gate-0.2: AG2 Single-Cell Encoder (encode_cells) Space", loc="left", pad=8)
    leg_elems = [
        Line2D([0], [0], marker="o", color="w", label="scRNA DMSO", markerfacecolor="#4B5563", markeredgecolor="k", markersize=6.5),
        Line2D([0], [0], marker="s", color="w", label="scRNA Trametinib", markerfacecolor="#4B5563", markeredgecolor="k", markersize=6.5),
        Line2D([0], [0], marker="^", color="w", label="DepMap Bulk 2k", markerfacecolor="#4B5563", markeredgecolor="k", markersize=7),
        Line2D([0], [0], marker="D", color="w", label="DepMap Bulk 50k", markerfacecolor="#4B5563", markeredgecolor="k", markersize=6),
    ]
    ax.legend(handles=leg_elems, loc="lower left", fontsize=7.3, frameon=True, framealpha=0.94)
    ax.grid(alpha=0.22, ls=":")

    # ------------------------------------------------------------------
    # Panel C: Gate-0.2 Quantitative Distance Bar Chart (Noise vs Drug vs Bulk)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    noise_base = float(p2[p2["comparison_type"] == "well_replicate_noise"]["centroid_euclidean"].mean())
    a549_noise = float(p2[(p2["group"] == "A549") & (p2["comparison_type"] == "well_replicate_noise")]["centroid_euclidean"].iloc[0])
    bars_spec = [
        ("DMSO w1 vs w2\n(well noise, 3-line mean)", noise_base, "#9CA3AF", "1.0× noise | 58% LOO"),
        ("Palbociclib vs DMSO\n(3-line mean)", float(p2[p2["group_a"].str.contains("Palbociclib") & (p2["comparison_type"] == "drug_vs_DMSO_w1")]["centroid_euclidean"].mean()), "#60A5FA", "1.7× noise | 80% LOO"),
        ("Dabrafenib vs DMSO\n(3-line mean)", float(p2[p2["group_a"].str.contains("Dabrafenib") & (p2["comparison_type"] == "drug_vs_DMSO_w1")]["centroid_euclidean"].mean()), "#3B82F6", "1.8× noise | 88% LOO"),
        ("Trametinib vs DMSO\n(3-line mean)", float(p2[p2["group_a"].str.contains("Trametinib") & (p2["comparison_type"] == "drug_vs_DMSO_w1")]["centroid_euclidean"].mean()), "#1D4ED8", "2.3× noise | 97% LOO"),
        ("Different cancer types\n(scRNA, 3-pair mean)", float(p2[p2["comparison_type"] == "scRNA_different_lines"]["centroid_euclidean"].mean()), "#059669", "4.2× noise | 96% LOO"),
        ("SAME line A549:\nBulk 2k vs scRNA", float(p2[p2["group_a"] == "A549__Bulk_2k"]["centroid_euclidean"].iloc[0]), "#DC2626", f"{float(p2[p2['group_a'] == 'A549__Bulk_2k']['centroid_euclidean'].iloc[0]) / a549_noise:.2f}× A549 noise | 100%"),
        ("SAME line A549:\nBulk 50k vs scRNA", float(p2[p2["group_a"] == "A549__Bulk_50k"]["centroid_euclidean"].iloc[0]), "#991B1B", f"{float(p2[p2['group_a'] == 'A549__Bulk_50k']['centroid_euclidean'].iloc[0]) / a549_noise:.2f}× A549 noise | 100%"),
    ]
    y_pos = np.arange(len(bars_spec))
    vals = [b[1] for b in bars_spec]
    cols = [b[2] for b in bars_spec]
    ax.barh(y_pos, vals, color=cols, edgecolor="#1F2937", lw=0.6, height=0.62)
    ax.axvline(noise_base, color="#6B7280", ls="--", lw=1.0)
    for idx, (_, val, _, suffix) in enumerate(bars_spec):
        ax.text(
            val + 0.005, idx, f"{val:.3f} ({suffix})",
            va="center", ha="left", fontsize=7.5,
            fontweight="bold" if idx in (3, 5, 6) else "normal",
            color="#111827",
        )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([b[0] for b in bars_spec], fontsize=7.9)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.49)
    ax.set_xlabel("Centroid Euclidean Distance in AG2 256-D Cell Embedding Space")
    ax.set_title("C. Gate-0.2: Drug Signal Clears Well Noise, But Bulk Shift Dwarfs All", loc="left", pad=8)
    ax.grid(axis="x", alpha=0.22, ls=":")

    # ------------------------------------------------------------------
    # Panel D: Gate-0.3B Zero-Shot Drug-Conditioned Promoter SC_ATAC vs Measured Tahoe log2FC
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    drug_sub = t3b[t3b["condition"].isin(["Trametinib", "Dabrafenib", "Palbociclib"])].copy()
    gene_colors = {"DUSP6": "#2563EB", "ETV5": "#059669", "RRM2": "#D97706", "TERT": "#DC2626"}
    drug_markers = {"Trametinib": "s", "Dabrafenib": "o", "Palbociclib": "^"}

    x_all = drug_sub["log2fc_vs_DMSO_mean"].values
    y_atac = drug_sub["pred_log2fc_dmean__ag2_sc_atac_prom_mean"].values
    y_expr = drug_sub["pred_log2fc_dmean__ag2_sc_expr_denoised"].values
    r_atac, p_atac = pearsonr(x_all, y_atac)
    rho_atac, sp_atac = spearmanr(x_all, y_atac)
    r_expr, p_expr = pearsonr(x_all, y_expr)
    rho_expr, sp_expr = spearmanr(x_all, y_expr)

    dmso_sub = t3b[t3b["condition"].isin(["DMSO_w1", "DMSO_w2"])]
    well_band = float(dmso_sub["pred_log2fc_dmean__ag2_sc_atac_prom_mean"].abs().max())
    ax.axhspan(-well_band, well_band, color="#E5E7EB", alpha=0.55, zorder=0)
    ax.axhline(0, color="#6B7280", lw=0.8, ls="--", zorder=1)
    ax.axvline(0, color="#6B7280", lw=0.8, ls="--", zorder=1)
    ax.text(3.35, well_band - 0.012, f"DMSO well noise\n(±{well_band:.2f})", ha="right", va="top", fontsize=6.8, color="#4B5563")

    for _, r in drug_sub.iterrows():
        edge = "#111827" if r["cell_line"] == "LOX-IMVI" else "#6B7280"
        lw = 1.15 if r["cell_line"] == "LOX-IMVI" else 0.7
        ax.scatter(
            r["log2fc_vs_DMSO_mean"],
            r["pred_log2fc_dmean__ag2_sc_atac_prom_mean"],
            c=gene_colors[r["gene"]],
            marker=drug_markers[r["condition"]],
            s=64, edgecolors=edge, linewidths=lw, zorder=4,
        )

    ann_specs = [
        ("LOX-IMVI", "TERT", "Trametinib", "LOX TERT (Tram)\nSC_ATAC = -0.52", (14, -4), "left"),
        ("A549", "TERT", "Trametinib", "A549 TERT (Tram)\n[0 UMI in DMSO!]", (-10, 22), "right"),
        ("LOX-IMVI", "ETV5", "Trametinib", "LOX ETV5\n(Tram)", (-6, -28), "center"),
        ("LOX-IMVI", "RRM2", "Palbociclib", "LOX RRM2\n(Palbo)", (10, 14), "left"),
        ("LOX-IMVI", "DUSP6", "Trametinib", "LOX DUSP6\n(Tram)", (-46, 22), "center"),
    ]
    for cl, gn, cd, txt, (dx, dy), ha in ann_specs:
        m = drug_sub[(drug_sub["cell_line"] == cl) & (drug_sub["gene"] == gn) & (drug_sub["condition"] == cd)]
        if len(m):
            rr = m.iloc[0]
            ax.annotate(
                txt,
                xy=(rr["log2fc_vs_DMSO_mean"], rr["pred_log2fc_dmean__ag2_sc_atac_prom_mean"]),
                xytext=(dx, dy), textcoords="offset points", ha=ha,
                fontsize=7.3, fontweight="bold", color=gene_colors[gn],
                arrowprops=dict(arrowstyle="-", color="#6B7280", lw=0.75),
            )

    slope, intercept = np.polyfit(x_all, y_atac, 1)
    xs = np.linspace(x_all.min() - 0.3, x_all.max() + 0.3, 50)
    ax.plot(xs, slope * xs + intercept, color="#111827", lw=1.2, ls=":", zorder=2)

    stats_txt = (
        f"24 real (line × drug × locus) pairs:\n"
        f"Unseen SC_ATAC (TSS ±500bp):\n"
        f"  r = {r_atac:+.2f} (p={p_atac:.3f}), ρ = {rho_atac:+.2f} (p={sp_atac:.4f})\n"
        f"SC_EXPR_DENOISED:\n"
        f"  r = {r_expr:+.2f} (p={p_expr:.4f}), ρ = {rho_expr:+.2f} (p={sp_expr:.1e})\n"
        f"Note: A549 Bulk TERT SC_ATAC = +1.04 artifact"
    )
    ax.text(
        0.98, 0.03, stats_txt, transform=ax.transAxes,
        fontsize=7.2, va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.35", fc="#F9FAFB", ec="#D1D5DB", lw=0.9),
    )

    ax.set_xlim(-7.5, 3.5)
    ax.set_ylim(-0.59, 0.135)
    ax.set_xlabel("Real Measured Tahoe-100M plate3 Pseudobulk log2FC (Drug vs DMSO)")
    ax.set_ylabel("AG2 Zero-Shot Promoter SC_ATAC log2FC (TSS ±500 bp)")
    ax.set_title("D. Gate-0.3B: Drug-Conditioned Chromatin Tracks Measured Expression", loc="left", pad=8)
    leg_d = [
        Patch(facecolor="#2563EB", label="DUSP6"),
        Patch(facecolor="#059669", label="ETV5"),
        Patch(facecolor="#D97706", label="RRM2"),
        Patch(facecolor="#DC2626", label="TERT"),
        Line2D([0], [0], marker="s", color="w", label="Trametinib", markerfacecolor="#4B5563", markeredgecolor="k", markersize=6),
        Line2D([0], [0], marker="o", color="w", label="Dabrafenib", markerfacecolor="#4B5563", markeredgecolor="k", markersize=6),
        Line2D([0], [0], marker="^", color="w", label="Palbociclib", markerfacecolor="#4B5563", markeredgecolor="k", markersize=6),
    ]
    ax.legend(handles=leg_d, loc="upper left", ncol=2, fontsize=7.0, frameon=True, framealpha=0.94)
    ax.grid(alpha=0.22, ls=":")

    png_path = OUT_DIR / "fig_ag2_gate0_overview.png"
    pdf_path = OUT_DIR / "fig_ag2_gate0_overview.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
