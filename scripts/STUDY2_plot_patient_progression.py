#!/usr/bin/env python3
"""
Generates 4-panel publication-grade figure for Study #2 (Pre-registered):
  results/STUDY2_alphagenome2_thyroid_patients/fig_study2_patient_progression.{png,pdf}

Panels:
  A: Aim 1 — AlphaGenome 2 encode_cells PCA (19 human thyroid patients + 4 Fibroblasts + 8 DepMap bulk ATC)
  B: Aim 2a (Primary Endpoint) — Strictly 13-gene-masked TDS Promoter Chromatin (Normal -> PTC -> ATC vs Fibroblast)
  C: Aim 2a & 2b — Per-locus ATC-minus-Normal masked promoter SC_ATAC shift (7 TDS vs 5 CAR-T/MHC-I loci) + empirical RNA validation
  D: Aim 3 — AlphaGenome Atlas unbiased TERT core-promoter saturation scan (~1,500 SNVs, UBERON:0002046) + patient-conditioned C228T inset
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT_DIR = Path("results/STUDY2_alphagenome2_thyroid_patients")

# Okabe-Ito colorblind-safe palette
PALETTE = {
    "Normal": "#0072B2",       # Blue
    "PTC": "#E69F00",          # Orange
    "ATC": "#D55E00",          # Vermilion
    "Fibroblast": "#009E73",   # Bluish green
    "Bulk_ATC_2k": "#666666",  # Mid gray
    "Bulk_ATC_50k": "#111111", # Black
}

MARKERS = {
    "Normal": "o",
    "PTC": "s",
    "ATC": "^",
    "Fibroblast": "D",
    "Bulk_ATC_2k": "X",
    "Bulk_ATC_50k": "P",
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
    with open(OUT_DIR / "STUDY2_summary.json") as f:
        summ = json.load(f)

    pca_df = pd.read_csv(OUT_DIR / "STUDY2_aim1_patient_pca.csv")
    tds_df = pd.read_csv(OUT_DIR / "STUDY2_aim2_patient_tds_composite.csv")
    gstats = pd.read_csv(OUT_DIR / "STUDY2_aim2_gene_level_stats.csv")
    tert_pt = pd.read_csv(OUT_DIR / "STUDY2_aim3a_tert_c228t_patients.csv")
    tert_sat = pd.read_csv(OUT_DIR / "STUDY2_aim3b_atlas_tert_saturation.csv")

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.titlesize": 9.8,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.5,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 300,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.2))
    fig.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.07, wspace=0.28, hspace=0.33)

    # ------------------------------------------------------------------
    # PANEL A: Aim 1 — encode_cells Patient PCA + Bulk Modality Cliff
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    h1 = summ["aim1_H1"]
    var1, var2 = h1["pca_all31_var_top3"][0] * 100, h1["pca_all31_var_top3"][1] * 100

    group_labels = {
        "Normal": "Normal follicular (n=5)",
        "PTC": "PTC malignant (n=6)",
        "ATC": "ATC malignant (n=8)",
        "Fibroblast": "Thyroid fibroblast (n=4)",
        "Bulk_ATC_2k": "DepMap bulk ATC 2k (n=4)",
        "Bulk_ATC_50k": "DepMap bulk ATC 50k (n=4)",
    }
    for grp in ["Normal", "PTC", "ATC", "Fibroblast", "Bulk_ATC_2k", "Bulk_ATC_50k"]:
        sub = pca_df[pca_df["group"] == grp]
        ax.scatter(
            sub["PC1_all31"],
            sub["PC2_all31"],
            c=PALETTE[grp],
            marker=MARKERS[grp],
            s=62 if grp in ("Normal", "PTC", "ATC") else 56,
            edgecolor="white",
            linewidth=0.6,
            alpha=0.92,
            label=group_labels[grp],
            zorder=4,
        )

    # Connect matched Normal -> PTC pairs
    for n_id, p_id in [("NORM03", "PTC03"), ("NORM07", "PTC07")]:
        rn = pca_df[pca_df["patient_id"] == n_id].iloc[0]
        rp = pca_df[pca_df["patient_id"] == p_id].iloc[0]
        ax.annotate(
            "",
            xy=(rp["PC1_all31"], rp["PC2_all31"]),
            xytext=(rn["PC1_all31"], rn["PC2_all31"]),
            arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9, ls="--", alpha=0.7),
            zorder=3,
        )

    ax.set_xlabel(f"PC1 ({var1:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var2:.1f}% variance)")
    ax.set_title("A. Aim 1: Patient Single-Cell Space vs Bulk ATC Modality Cliff")
    ax.set_ylim(-0.145, 0.195)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=6.9, frameon=True, framealpha=0.92, ncol=1)

    h1_box = (
        f"H1a Epi vs Fib: p={fmt_p(h1['h1a_lineage_p'])} ({'PASS' if h1['h1a_pass'] else 'FAIL'})\n"
        f"H1b ATC vs Norm: p={fmt_p(h1['h1b_atc_vs_normal_p'])} (LOO axis ρ={h1['h1b_loo_axis_spearman_rho']:+.2f})\n"
        f"H1c Bulk/Bio cliff: {h1['ratio_bulk2k_over_normal_atc']:.2f}x (2k), "
        f"{h1['ratio_bulk50k_over_normal_atc']:.2f}x (50k) ({'PASS' if h1['h1c_pass'] else 'FAIL'})"
    )
    ax.text(
        0.50,
        0.025,
        h1_box,
        transform=ax.transAxes,
        fontsize=6.9,
        va="bottom",
        ha="center",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8F9FA", edgecolor="#BBBBBB", alpha=0.96),
        zorder=8,
    )

    # ------------------------------------------------------------------
    # PANEL B: Aim 2a (Primary) — Masked TDS Promoter Chromatin Shutdown
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    h2a = summ["aim2_H2"]["h2a_primary"]
    groups_b = ["Normal", "PTC", "ATC", "Fibroblast"]
    xpos = {g: i for i, g in enumerate(groups_b)}

    rng = np.random.default_rng(7)
    for g in groups_b:
        sub = tds_df[tds_df["group"] == g]
        vals = sub["TDS_SC_ATAC_Z"].values
        x0 = xpos[g]
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        ax.plot([x0, x0], [np.min(vals), np.max(vals)], color=PALETTE[g], lw=1.2, alpha=0.5, zorder=2)
        ax.bar(x0, q75 - q25, bottom=q25, width=0.42, color=PALETTE[g], alpha=0.18, edgecolor=PALETTE[g], lw=1.1, zorder=2)
        ax.plot([x0 - 0.21, x0 + 0.21], [q50, q50], color=PALETTE[g], lw=2.2, zorder=3)

        jitter = rng.uniform(-0.10, 0.10, size=len(vals))
        xs = x0 + jitter
        ax.scatter(
            xs,
            vals,
            c=PALETTE[g],
            marker=MARKERS[g],
            s=58,
            edgecolor="white",
            linewidth=0.6,
            zorder=5,
        )

    for pair_id in ["PAIR_03", "PAIR_07"]:
        sp = tds_df[tds_df["pair_id"] == pair_id].set_index("group")
        if "Normal" in sp.index and "PTC" in sp.index:
            ax.plot(
                [xpos["Normal"] + 0.08, xpos["PTC"] - 0.08],
                [sp.loc["Normal", "TDS_SC_ATAC_Z"], sp.loc["PTC", "TDS_SC_ATAC_Z"]],
                color="#444444",
                ls="--",
                lw=0.9,
                alpha=0.75,
                zorder=4,
            )

    ax.axvline(2.5, color="#888888", ls=":", lw=1.1)
    ax.axhline(0.0, color="#BBBBBB", ls="-", lw=0.7, zorder=1)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["Normal\n(n=5)", "PTC\n(n=6)", "ATC\n(n=8)", "Fibroblast\n(n=4, ctrl)"])
    ax.set_ylim(-1.32, 1.18)
    ax.set_ylabel("Masked TDS Promoter SC_ATAC (mean z-score, 7 loci)")
    ax.set_title("B. Aim 2a (Primary): Masked-Gene Chromatin Shutdown in Human ATC")
    ax.grid(True, axis="y", linestyle=":", alpha=0.35)

    verdict_col = "#006837" if h2a["pass"] else "#B2182B"
    h2a_box = (
        f"PRIMARY H2a: {'PASS' if h2a['pass'] else 'FAIL'} (13 genes masked)\n"
        f"Stage ρ = {h2a['spearman_stage_rho']:+.3f} (1-sided p = {fmt_p(h2a['spearman_stage_p_onesided'])})\n"
        f"MW ATC < Norm: p = {fmt_p(h2a['mw_atc_lt_normal_p_onesided'])}\n"
        f"MW Norm > Fib: p = {fmt_p(h2a['mw_normal_gt_fib_p_onesided'])}\n"
        f"vs Unseen RNA: ρ = {h2a['val_composite_sc_atac_vs_emp_rna_rho']:+.3f} (p = {fmt_p(h2a['val_composite_sc_atac_vs_emp_rna_p'])})"
    )
    ax.text(
        0.02,
        0.03,
        h2a_box,
        transform=ax.transAxes,
        fontsize=6.8,
        va="bottom",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8F9FA", edgecolor=verdict_col, lw=1.1, alpha=0.96),
        zorder=8,
    )

    # ------------------------------------------------------------------
    # PANEL C: Aim 2a & 2b — Per-Locus ATC - Normal Masked SC_ATAC Shift
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    sub_c = gstats[gstats["panel"].isin(["H2a_TDS", "H2b_Immune"])].copy()
    tds_part = sub_c[sub_c["panel"] == "H2a_TDS"].sort_values("delta_atc_minus_normal_log2_atac", ascending=True)
    imm_part = sub_c[sub_c["panel"] == "H2b_Immune"].sort_values("delta_atc_minus_normal_log2_atac", ascending=True)
    ordered_c = pd.concat([imm_part, tds_part], ignore_index=True)

    # Generous vertical gap between H2b Immune (0..4) and H2a TDS (6.1..12.1)
    y_pos = np.array([i if i < len(imm_part) else i + 1.1 for i in range(len(ordered_c))])

    deltas = ordered_c["delta_atc_minus_normal_log2_atac"].values
    colors_c = [
        "#0072B2" if (p == "H2a_TDS" and d < 0) else ("#D55E00" if d >= 0 else "#CC79A7")
        for p, d in zip(ordered_c["panel"], deltas)
    ]

    ax.barh(y_pos, deltas, height=0.66, color=colors_c, alpha=0.86, edgecolor="#333333", lw=0.5, zorder=3)
    ax.axvline(0.0, color="#222222", lw=0.9, zorder=4)
    ax.axhline(len(imm_part) + 0.15, color="#888888", ls="--", lw=0.9)

    xmax = max(np.max(np.abs(deltas)) * 1.48, 1.2)
    ax.set_xlim(-xmax, xmax * 1.15)
    for y, (_, r) in zip(y_pos, ordered_c.iterrows()):
        d = r["delta_atc_minus_normal_log2_atac"]
        hp = r["holm_p_atc_vs_normal"]
        star = "**" if hp < 0.01 else ("*" if hp < 0.05 else "")
        vr = r["val_masked_atac_vs_emp_rna_rho"]
        vr_txt = f"RNA ρ={vr:+.2f}" if np.isfinite(vr) else "RNA n/a"
        if d >= 0:
            ax.text(d + 0.03 * xmax, y, f"{d:+.2f}{star} ({vr_txt})", va="center", ha="left", fontsize=6.9, color="#222222")
        else:
            ax.text(0.03 * xmax, y, f"{d:+.2f}{star} ({vr_txt})", va="center", ha="left", fontsize=6.9, color="#222222")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ordered_c["gene"].tolist(), fontweight="bold")
    ax.set_xlabel("Masked Promoter SC_ATAC Shift: ATC minus Normal (Δ log2)")
    ax.set_title("C. Aim 2a/2b: TDS Chromatin Collapse vs CAR-T & MHC-I Loci")
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)

    ax.text(-0.96 * xmax, y_pos[-1] + 0.55, "7 TDS Differentiation Loci (H2a)", fontsize=7.4, fontweight="bold", color="#0072B2", va="bottom")
    ax.text(-0.96 * xmax, len(imm_part) - 0.35, "5 CAR-T / MHC-I / PD-L1 Loci (H2b)", fontsize=7.4, fontweight="bold", color="#D55E00", va="bottom")
    ax.set_ylim(-0.7, y_pos[-1] + 1.25)

    # ------------------------------------------------------------------
    # PANEL D: Aim 3 — AlphaGenome Atlas TERT Core Promoter Saturation
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    h3a = summ["aim3a_H3a"]
    h3b = summ["aim3b_H3b"]

    x_dist = tert_sat["dist_to_tss"].values
    y_atac = tert_sat["thyroid_ATAC"].values
    p99 = float(np.percentile(y_atac, 99.0))

    bg = ~tert_sat["variant"].isin(["chr5:1295113:G>A", "chr5:1295135:G>A"])
    ax.scatter(x_dist[bg], y_atac[bg], s=9, color="#8C96C6", alpha=0.48, edgecolors="none", zorder=2, label=f"All other SNVs (n={int(bg.sum())})")
    ax.axhline(0.0, color="#666666", lw=0.7, zorder=1)
    ax.axhline(p99, color="#D55E00", lw=0.9, ls="--", alpha=0.8, zorder=2, label=f"99th percentile ({p99:+.3f})")

    c228 = tert_sat[tert_sat["variant"] == "chr5:1295113:G>A"].iloc[0]
    c250 = tert_sat[tert_sat["variant"] == "chr5:1295135:G>A"].iloc[0]

    ax.scatter([c228["dist_to_tss"]], [c228["thyroid_ATAC"]], s=95, color="#D55E00", marker="*", edgecolor="black", lw=0.6, zorder=6)
    ax.scatter([c250["dist_to_tss"]], [c250["thyroid_ATAC"]], s=95, color="#E69F00", marker="*", edgecolor="black", lw=0.6, zorder=6)

    ax.annotate(
        f"TERT C228T\n#{h3b['TERT_C228T']['rank_ATAC_pos']}/{h3b['n_tert_promoter_snvs']} ({h3b['TERT_C228T']['pct_rank_ATAC_signed']:.2f}%ile)",
        xy=(c228["dist_to_tss"], c228["thyroid_ATAC"]),
        xytext=(c228["dist_to_tss"] - 170, c228["thyroid_ATAC"] - 0.03),
        fontsize=7.3,
        fontweight="bold",
        color="#B2182B",
        arrowprops=dict(arrowstyle="->", color="#B2182B", lw=0.9),
        zorder=7,
    )
    ax.annotate(
        f"TERT C250T\n#{h3b['TERT_C250T']['rank_ATAC_pos']}/{h3b['n_tert_promoter_snvs']} ({h3b['TERT_C250T']['pct_rank_ATAC_signed']:.2f}%ile)",
        xy=(c250["dist_to_tss"], c250["thyroid_ATAC"]),
        xytext=(c250["dist_to_tss"] + 45, c250["thyroid_ATAC"] - 0.11),
        fontsize=7.3,
        fontweight="bold",
        color="#995500",
        arrowprops=dict(arrowstyle="->", color="#995500", lw=0.9),
        zorder=7,
    )

    ax.set_xlabel("Position relative to TERT TSS (bp; negative = upstream promoter)")
    ax.set_ylabel("AlphaGenome Atlas Thyroid ATAC (UBERON:0002046)")
    ax.set_title("D. Aim 3: Atlas TERT Promoter Saturation & Patient C228T Scoring")
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.0, frameon=True, framealpha=0.9)

    ins = ax.inset_axes([0.55, 0.08, 0.43, 0.34])
    ins_groups = ["Normal", "PTC", "ATC", "Fibroblast"]
    for gi, g in enumerate(ins_groups):
        vals = tert_pt[tert_pt["group"] == g]["SC_ATAC_mean"].values
        ins.scatter(
            np.full(len(vals), gi) + np.linspace(-0.12, 0.12, len(vals)),
            vals,
            c=PALETTE[g],
            marker=MARKERS[g],
            s=22,
            edgecolor="white",
            lw=0.4,
            zorder=4,
        )
        ins.plot([gi - 0.22, gi + 0.22], [np.median(vals), np.median(vals)], color="#222222", lw=1.4, zorder=5)
    ins.axhline(0.0, color="#888888", lw=0.6, ls=":")
    ins.set_xticks([0, 1, 2, 3])
    ins.set_xticklabels(["Norm", "PTC", "ATC", "Fib"], fontsize=6.5)
    ins.tick_params(axis="y", labelsize=6.5)
    ins.set_title(
        f"Patient C228T SC_ATAC ({h3a['n_primary_sc_atac_positive']}/19 >0, ρ={h3a['stage_spearman_sc_atac_rho']:+.2f})",
        fontsize=6.6,
        fontweight="bold",
        pad=2,
    )
    ins.set_facecolor("#FAFAFA")

    fig.suptitle(
        "Study #2 (Pre-Registered): AlphaGenome 2 & Atlas Zero-Shot Chromatin Modeling of Primary Human Thyroid Cancer (GSE193581, N = 19 Patients)",
        fontsize=11.4,
        fontweight="bold",
        y=0.97,
    )
    fig.text(
        0.5,
        0.935,
        "Strict 13-Gene Masked Ablation (zero target-gene leakage)  |  $0 CPU-only  |  0 ML models trained on AlphaGenome outputs  |  Non-clinical research only",
        ha="center",
        fontsize=8.2,
        color="#444444",
    )

    png_path = OUT_DIR / "fig_study2_patient_progression.png"
    pdf_path = OUT_DIR / "fig_study2_patient_progression.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
