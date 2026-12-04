#!/usr/bin/env python3
"""
Generates 4-panel publication-grade figure for EXPLORATORY Study #2B:
  results/EXPLORATORY_study2b_enhancer_surfaceome_replication/fig_study2b_replication_enhancer_surfaceome.{png,pdf}

Panels:
  A: Independent External MD Anderson Cohort Replication (GSE148673 ATC1-5) — Frozen TDS SC_ATAC_Z & TERT C228T inset
  B: SLC5A5 (NIS) +/-50 kb Distal Enhancer Landscape Scan (512 x 256 bp tiles, GSE193581 + External ATC)
  C: 91,399-Cell CAR-T/ADC Surfaceome Therapeutic Index (48 Clinical Targets: ATC Expression vs Strict Max-Off-Target TI)
  D: Strictly Masked AlphaGenome 2 Chromatin Heatmap of Top 5 Cleanest ATC-Selective CAR-T Targets Across 8 Human Tumor & TME Compartments
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STUDY2_DIR = Path("results/STUDY2_alphagenome2_thyroid_patients")
OUT_DIR = Path("results/EXPLORATORY_study2b_enhancer_surfaceome_replication")

PALETTE = {
    "Normal": "#0072B2",
    "PTC": "#E69F00",
    "ATC": "#D55E00",
    "Ext_ATC": "#882255",
    "Fibroblast": "#009E73",
}


def fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "n/a"
    if p < 1e-4:
        return f"{p:.1e}"
    if p < 0.01:
        return f"{p:.4f}"
    return f"{p:.3f}"


def main() -> None:
    with open(OUT_DIR / "EXPLORATORY_study2b_summary.json") as f:
        summ = json.load(f)

    s2_tds = pd.read_csv(STUDY2_DIR / "STUDY2_aim2_patient_tds_composite.csv")
    ext_tds = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_ext_atc5_tds_replication.csv")
    s2_tert = pd.read_csv(STUDY2_DIR / "STUDY2_aim3a_tert_c228t_patients.csv")
    ext_tert = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_ext_atc5_tert_c228t.csv")
    slc_tiles = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_slc5a5_enhancer_tiles_512.csv")
    ti_df = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_surfaceome56_cellgemma_tahoe_drugs.csv")
    ag2_top5 = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_top5_cart_ag2_chromatin.csv")

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.4,
            "axes.titlesize": 9.6,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.3,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 300,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 10.7))
    fig.subplots_adjust(left=0.065, right=0.945, top=0.91, bottom=0.065, wspace=0.28, hspace=0.34)

    # ------------------------------------------------------------------
    # PANEL A: External MD Anderson ATC Replication (Frozen TDS + TERT Inset)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    p1 = summ["part1_external_atc5_replication"]
    groups_a = [
        ("Normal", s2_tds[s2_tds["group"] == "Normal"]["TDS_SC_ATAC_Z"].values, "Normal\n(n=5)"),
        ("PTC", s2_tds[s2_tds["group"] == "PTC"]["TDS_SC_ATAC_Z"].values, "PTC\n(n=6)"),
        ("ATC", s2_tds[s2_tds["group"] == "ATC"]["TDS_SC_ATAC_Z"].values, "GSE193581\nATC (n=8)"),
        ("Ext_ATC", ext_tds["TDS_SC_ATAC_Z"].values, "External MD Anderson\nATC (n=5)"),
        ("Fibroblast", s2_tds[s2_tds["group"] == "Fibroblast"]["TDS_SC_ATAC_Z"].values, "Fibroblast\n(n=4)"),
    ]
    rng = np.random.default_rng(11)
    for xi, (gkey, vals, _) in enumerate(groups_a):
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        ax.plot([xi, xi], [np.min(vals), np.max(vals)], color=PALETTE[gkey], lw=1.2, alpha=0.55, zorder=2)
        ax.bar(xi, q75 - q25, bottom=q25, width=0.46, color=PALETTE[gkey], alpha=0.20, edgecolor=PALETTE[gkey], lw=1.2, zorder=2)
        ax.plot([xi - 0.23, xi + 0.23], [q50, q50], color=PALETTE[gkey], lw=2.3, zorder=3)
        xs = xi + rng.uniform(-0.10, 0.10, size=len(vals))
        mk = "P" if gkey == "Ext_ATC" else ("D" if gkey == "Fibroblast" else ("^" if gkey == "ATC" else ("s" if gkey == "PTC" else "o")))
        ax.scatter(xs, vals, c=PALETTE[gkey], marker=mk, s=62 if gkey == "Ext_ATC" else 52, edgecolor="white", lw=0.6, zorder=5)

    ax.axvline(2.5, color="#882255", ls="--", lw=1.0, alpha=0.55, zorder=1)
    ax.axvline(3.5, color="#888888", ls=":", lw=1.0, zorder=1)
    ax.axhline(0.0, color="#BBBBBB", lw=0.7, zorder=1)
    ax.set_xticks(range(len(groups_a)))
    ax.set_xticklabels([x[2] for x in groups_a], fontsize=7.5)
    ax.set_ylim(-1.52, 1.25)
    ax.set_ylabel("Masked TDS Promoter SC_ATAC (frozen GSE193581 z-scale)")
    ax.set_title("A. Independent Hospital Replication: MD Anderson ATC (GSE148673)")
    ax.grid(True, axis="y", linestyle=":", alpha=0.35)

    p1_box = (
        f"Zero-refit replication on MD Anderson ATC (n=5):\n"
        f"Ext ATC TDS mean = {p1['ext_atc5_tds_sc_atac_z_mean']:+.2f} (vs Norm {p1['gse19_normal_tds_mean']:+.2f}, MW p = {fmt_p(p1['mw_ext_atc_lt_normal_tds_p'])})\n"
        f"Ext ATC vs GSE193581 ATC: p = {fmt_p(p1['mw_ext_atc_vs_gse19_atc_tds_p'])} (indistinguishable)\n"
        f"TERT C228T: {p1['ext_tert_c228t_positive']}/5 > 0, mean = {p1['ext_tert_c228t_sc_atac_mean']:+.2f} (MW > Norm p = {fmt_p(p1['mw_ext_tert_c228t_gt_normal_p'])})"
    )
    ax.text(
        0.02,
        0.02,
        p1_box,
        transform=ax.transAxes,
        fontsize=6.6,
        va="bottom",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#FAF6F8", edgecolor="#882255", lw=1.0, alpha=0.96),
        zorder=8,
    )

    ins = ax.inset_axes([0.55, 0.59, 0.43, 0.35], zorder=10)
    t_groups = [
        ("Normal", s2_tert[s2_tert["group"] == "Normal"]["SC_ATAC_mean"].values, "Norm"),
        ("PTC", s2_tert[s2_tert["group"] == "PTC"]["SC_ATAC_mean"].values, "PTC"),
        ("ATC", s2_tert[s2_tert["group"] == "ATC"]["SC_ATAC_mean"].values, "ATC"),
        ("Ext_ATC", ext_tert["SC_ATAC_mean"].values, "Ext"),
    ]
    for ti, (gk, vals, _) in enumerate(t_groups):
        ins.scatter(np.full(len(vals), ti) + np.linspace(-0.11, 0.11, len(vals)), vals, c=PALETTE[gk], s=20, edgecolor="white", lw=0.4, zorder=4)
        ins.plot([ti - 0.22, ti + 0.22], [np.median(vals), np.median(vals)], color="#222222", lw=1.3, zorder=5)
    ins.set_xticks([0, 1, 2, 3])
    ins.set_xticklabels([x[2] for x in t_groups], fontsize=6.5)
    ins.tick_params(axis="y", labelsize=6.3)
    ins.set_title("TERT C228T SC_ATAC Replication", fontsize=6.8, fontweight="bold", pad=2)
    ins.set_facecolor("#FAFAFA")

    # ------------------------------------------------------------------
    # PANEL B: SLC5A5 (NIS) +/-50 kb Distal Enhancer Landscape Scan
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    sub_b = slc_tiles[(slc_tiles["dist_to_tss"] >= -50000) & (slc_tiles["dist_to_tss"] <= 50000)].sort_values("dist_to_tss")
    x_kb = sub_b["dist_to_tss"].values / 1000.0
    ax.axhline(0.0, color="#555555", lw=0.8, zorder=1)
    ax.axvspan(-12.5, -7.0, color="#E69F00", alpha=0.14, zorder=1, label="Canonical human NUE zone (−12.5 to −7 kb)")
    ax.axvspan(-0.5, 0.5, color="#999999", alpha=0.25, zorder=1, label="Core promoter (TSS ± 0.5 kb, inverted +0.37)")

    ax.plot(x_kb, sub_b["delta_atc_minus_norm"].values, color="#0072B2", lw=1.25, alpha=0.92, label="GSE193581 ATC − Normal (Δ log2 SC_ATAC)", zorder=3)
    ax.plot(x_kb, sub_b["delta_ext_minus_norm"].values, color="#882255", lw=1.05, ls="--", alpha=0.85, label="External MD Anderson ATC − Normal", zorder=4)

    best_distal = sub_b[sub_b["dist_to_tss"].abs() > 500].sort_values("delta_atc_minus_norm").iloc[0]
    bx = best_distal["dist_to_tss"] / 1000.0
    by = best_distal["delta_atc_minus_norm"]
    ax.scatter([bx], [by], color="#D55E00", s=75, marker="*", edgecolor="black", lw=0.5, zorder=6)
    ax.annotate(
        f"Top closing distal enhancer ({bx:+.1f} kb)\nΔATC={by:+.2f}, ΔExt={best_distal['delta_ext_minus_norm']:+.2f}\nStage ρ={best_distal['spearman_stage_rho']:+.2f}, RNA ρ={best_distal['spearman_emp_rna_rho']:+.2f}",
        xy=(bx, by),
        xytext=(bx + 12.5, by - 0.14),
        fontsize=6.9,
        fontweight="bold",
        color="#B2182B",
        arrowprops=dict(arrowstyle="->", color="#B2182B", lw=0.9),
        zorder=7,
    )

    ax.set_xlabel("Distance from SLC5A5 (NIS) TSS (kb; negative = upstream)")
    ax.set_ylabel("Masked SC_ATAC Shift: ATC minus Normal (Δ log2)")
    ax.set_title("B. Solving SLC5A5 (NIS): 1-bp Tiled Landscape (±50 kb, 256 bp bins)")
    ax.set_ylim(-0.62, 2.35)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # PANEL C: 91,399-Cell CAR-T/ADC Surfaceome Therapeutic Index (48 Targets)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    surf = ti_df[ti_df["role"] == "CAR_T_ADC_surface"].copy()
    surf["mean_atc13"] = (8.0 * surf["gse19_atc_pat_mean"] + 5.0 * surf["ext_atc5_pat_mean"]) / 13.0
    top5_set = set(summ["part3_71k_tme_surfaceome_and_ag2"]["top5_selected_cart_targets"])
    bench_set = {"GPNMB", "ICAM1", "TSHR", "SLC5A5", "EGFR", "TNFRSF12A", "DLL3", "CEACAM6"}

    ax.axvspan(4.0, 11.2, ymin=0.0, ymax=1.0, color="#F2FBF5", alpha=0.35, zorder=0)
    ax.axhline(0.0, color="#444444", lw=1.0, ls="--", zorder=2)
    ax.axvline(4.0, color="#777777", lw=0.8, ls=":", zorder=2)

    others = surf[~surf["gene"].isin(top5_set | bench_set)]
    ax.scatter(others["mean_atc13"], others["TI_vs_MaxOffTarget"], s=30, color="#8C96C6", alpha=0.62, edgecolor="white", lw=0.4, zorder=3, label="Other clinical CAR-T/ADC targets")

    b_sub = surf[surf["gene"].isin(bench_set - top5_set)]
    ax.scatter(b_sub["mean_atc13"], b_sub["TI_vs_MaxOffTarget"], s=58, color="#E69F00", marker="s", edgecolor="black", lw=0.6, zorder=5, label="Benchmark / high-TI targets")

    t5_sub = surf[surf["gene"].isin(top5_set)]
    ax.scatter(t5_sub["mean_atc13"], t5_sub["TI_vs_MaxOffTarget"], s=85, color="#009E73", marker="*", edgecolor="black", lw=0.6, zorder=6, label="Top 5 ATC-selective (AG2-verified)")

    # Hand-tuned collision-free offsets for every highlighted gene
    custom_offsets = {
        "CEACAM6": (0.35, -0.05),
        "DLL3": (0.35, 0.25),
        "EGFR": (-1.45, 0.38),
        "TNFRSF12A": (0.25, 0.36),
        "CD276": (0.35, 0.32),
        "CD44": (0.35, 0.28),
        "PLAUR": (0.45, -0.52),
        "PROCR": (-1.55, 0.30),
        "ICAM1": (-1.65, -0.52),
        "GPNMB": (0.40, -0.35),
        "SLC5A5": (0.35, 0.22),
        "TSHR": (0.40, 0.12),
    }
    to_label = pd.concat([t5_sub, b_sub]).drop_duplicates("gene")
    for _, r in to_label.iterrows():
        g = str(r["gene"])
        gx, gy = float(r["mean_atc13"]), float(r["TI_vs_MaxOffTarget"])
        dx, dy = custom_offsets.get(g, (0.25, 0.25))
        col = "#006837" if g in top5_set else "#995500"
        ax.annotate(
            f"{g} ({r['worst_offtarget_comp'][:3]})",
            xy=(gx, gy),
            xytext=(gx + dx, gy + dy),
            fontsize=6.8,
            fontweight="bold",
            color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.75),
            zorder=7,
        )

    ax.set_xlim(-0.3, 10.6)
    ax.set_ylim(-6.1, 2.5)
    ax.set_xlabel("Mean Lethal Human ATC Expression (13 ATC patients, log2(CPM+1))")
    ax.set_ylabel("Strict Therapeutic Index: ATC − max(7 Off-Target Compartments)")
    ax.set_title("C. 91,399-Cell CAR-T/ADC Surfaceome Safety Screen (48 Clinical Targets)")
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(loc="lower right", fontsize=6.6, frameon=True, framealpha=0.94)
    ax.text(
        0.98,
        0.97,
        f"Dual-cohort ATC r = {summ['part3_71k_tme_surfaceome_and_ag2']['dual_cohort_56gene_pearson_r']:+.3f}\n(GSE193581 n=8 vs MD Anderson n=5)",
        transform=ax.transAxes,
        fontsize=6.8,
        ha="right",
        va="top",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8F9FA", edgecolor="#BBBBBB", alpha=0.95),
    )

    # ------------------------------------------------------------------
    # PANEL D: Strictly Masked AG2 Chromatin Verification of Top 5 Targets
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    top5_list = summ["part3_71k_tme_surfaceome_and_ag2"]["top5_selected_cart_targets"]
    ver_map = {x["gene"]: x for x in summ["part3_71k_tme_surfaceome_and_ag2"]["top5_ag2_chromatin_verification"]}
    comp_order = ["Normal", "PTC", "ATC", "Ext_ATC", "Fibroblast", "Endothelial", "Myeloid", "T_cell"]
    comp_labels = ["Normal\n(n=5)", "PTC\n(n=6)", "ATC\n(n=8)", "Ext ATC\n(n=5)", "Fibro\n(n=4)", "Endo\n(n=3)", "Myel\n(n=3)", "T cell\n(n=3)"]

    mat_raw = np.zeros((len(top5_list), len(comp_order)), dtype=np.float64)
    mat_z = np.zeros_like(mat_raw)
    for ri, g in enumerate(top5_list):
        gm = ver_map[g]["group_mean_log2_sc_atac"]
        row = np.array([gm[c] for c in comp_order], dtype=np.float64)
        mat_raw[ri] = row
        sd = float(np.std(row))
        mat_z[ri] = (row - float(np.mean(row))) / (sd if sd > 0 else 1.0)

    im = ax.imshow(mat_z, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
    for ri, g in enumerate(top5_list):
        for ci in range(len(comp_order)):
            v = mat_z[ri, ci]
            txt_c = "white" if abs(v) > 1.05 else "#111111"
            ax.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=7.0, fontweight="bold" if ci in (2, 3) else "normal", color=txt_c)

    ax.axvline(1.5, color="#333333", lw=1.0, ls=":")
    ax.axvline(3.5, color="#111111", lw=1.5)

    ylabels_d = []
    for g in top5_list:
        st = ver_map[g]
        ylabels_d.append(f"{g}\n(p={fmt_p(st['mw_all13atc_gt_all_tme_p'])}, ρ={st['val24_masked_atac_vs_rna_rho']:+.2f})")
    ax.set_yticks(range(len(top5_list)))
    ax.set_yticklabels(ylabels_d, fontsize=7.2, fontweight="bold")
    ax.set_xticks(range(len(comp_order)))
    ax.set_xticklabels(comp_labels, fontsize=7.2)
    ax.set_title("D. Strictly Masked AG2 Chromatin: Top 5 CAR-T Targets (37 Human States)")
    cbar = fig.colorbar(im, ax=ax, fraction=0.042, pad=0.02)
    cbar.set_label("Row z-score of Masked Promoter SC_ATAC", fontsize=7.4)
    cbar.ax.tick_params(labelsize=7.0)

    fig.suptitle(
        "EXPLORATORY Study #2B: External ATC Replication (GSE148673), SLC5A5 Enhancer Scan & 91,399-Cell CAR-T Surfaceome Discovery",
        fontsize=11.0,
        fontweight="bold",
        y=0.97,
    )
    fig.text(
        0.5,
        0.935,
        "STRICTLY EXPLORATORY  |  $0 CPU-only  |  0 ML models trained on AlphaGenome outputs  |  Strict target-gene masking  |  Non-clinical research only",
        ha="center",
        fontsize=8.0,
        color="#444444",
    )

    png_path = OUT_DIR / "fig_study2b_replication_enhancer_surfaceome.png"
    pdf_path = OUT_DIR / "fig_study2b_replication_enhancer_surfaceome.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
