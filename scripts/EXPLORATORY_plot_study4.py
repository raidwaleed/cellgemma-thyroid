#!/usr/bin/env python3
"""
Publication-Grade 4-Panel Figures for EXPLORATORY Study #4 ($0.00 Blue-Sky Discovery):
  1. fig_study4a_unbiased_surfaceome.{png,pdf}
  2. fig_study4b_noncoding_regulatory.{png,pdf}
"""

from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT_DIR = pathlib.Path("results/EXPLORATORY_study4_bluesky_discovery")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.2,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
    "savefig.dpi": 300,
})


def plot_study4a() -> None:
    surf = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_unbiased_surfaceome_all.csv")
    top35 = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_top35_5hospital_novelty.csv")
    gate = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_logic_gate_and_pairs.csv")
    ag2 = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_novel_targets_ag2_8comp.csv")

    fig = plt.figure(figsize=(16.8, 12.6), constrained_layout=False)
    gs = fig.add_gridspec(2, 2, left=0.08, right=0.955, top=0.898, bottom=0.072, wspace=0.25, hspace=0.35)

    fig.suptitle(
        "EXPLORATORY Study #4A ($0): Unbiased 2,822-Protein Human Surfaceome, HPA Vital-Organ Safety & 2-Antigen CAR-T Logic Gates",
        fontsize=12.0, fontweight="bold", y=0.972,
    )
    fig.text(
        0.5, 0.940,
        "91,399 cells (2 hospitals, 9 compartments) • HPA 50-organ safety • 5-hospital ATC replication • GATCI 2024 (n=190) • TCGA 450K • Strictly masked AG2 (37 states)",
        ha="center", fontsize=8.5, color="#444444", style="italic",
    )

    # -------------------------------------------------------------------------
    # PANEL A: Genome-Wide Surfaceome Scatter (TME Cleanliness vs HPA Vital-8)
    # -------------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    sc_df = surf[(surf["Dual_ATC_geom_cpm"] >= 15.0) & surf["hpa_vital8_max_ntpm"].notna()].copy()
    sc_df["x"] = np.log2(sc_df["TI_post_thyroidectomy"] + 1.0)
    sc_df["y"] = np.log2(sc_df["hpa_vital8_max_ntpm"] + 1.0)
    sc_df["sz"] = np.clip(np.sqrt(sc_df["Dual_ATC_geom_cpm"]) * 3.8, 10, 140)

    is_bench = sc_df["gene"].isin(["CD276", "PLAUR", "GPNMB", "ICAM1", "IL13RA2", "EGFR"])
    is_win = sc_df["gene"].isin(["TPBG", "LY6K", "LGR5", "CDCP1", "PTPRR", "EPHB2", "SLC16A1"])
    bg = sc_df[~(is_bench | is_win)]

    axA.scatter(bg["x"], bg["y"], s=bg["sz"], c="#bdc3c7", alpha=0.45, edgecolors="none", zorder=2, label="Other expressed surfaceome (n=1,400+)")
    axA.scatter(sc_df[is_bench]["x"], sc_df[is_bench]["y"], s=sc_df[is_bench]["sz"] * 1.4, c="#2980b9", edgecolor="#111", lw=0.8, alpha=0.92, zorder=4, label="Prior 48-target CAR-T benchmarks")
    axA.scatter(sc_df[is_win]["x"], sc_df[is_win]["y"], s=sc_df[is_win]["sz"] * 1.5, c="#e74c3c", edgecolor="#111", lw=0.9, alpha=0.95, zorder=5, label="Novel unbiased discoveries (0 ATC papers)")

    # CD276 reference quadrant lines (Cleaner TME to right, Safer vital organs ABOVE after inverted y!)
    cd = sc_df[sc_df["gene"] == "CD276"].iloc[0]
    axA.axvline(cd["x"], color="#2980b9", ls="--", lw=0.9, alpha=0.7)
    axA.axhline(cd["y"], color="#2980b9", ls="--", lw=0.9, alpha=0.7)
    axA.axvspan(cd["x"], 4.35, ymin=0.585, ymax=1.0, color="#eafaf1", alpha=0.45, zorder=1)
    axA.text(4.25, 0.25, "BEAT CD276 ON BOTH\nTME + VITAL ORGANS", ha="right", va="top", fontsize=7.0, fontweight="bold", color="#1e8449")

    axA.invert_yaxis()
    axA.set_xlim(-0.08, 4.35)
    axA.set_ylim(10.35, -0.15)

    annots = [
        ("LY6K", (3.00, 1.55), "left", "#c0392b", "LY6K (TI 5.6x, HPA 2.5\n25% GATCI amp, 0 trials)"),
        ("IL13RA2", (2.25, 0.70), "center", "#1f618d", "IL13RA2 (TI 7.2x\nPDTC OS p=0.013)"),
        ("LGR5", (3.20, 2.95), "left", "#c0392b", "LGR5 (TI 10.0x, HPA 3.1\nsubset 2/13, colon crypt)"),
        ("TPBG", (0.12, 2.15), "left", "#c0392b", "TPBG / 5T4 (TI 1.5x, HPA 9.4\n5/5 hosp, 8/13 ATC pts!)"),
        ("CDCP1", (1.28, 4.95), "left", "#c0392b", "CDCP1 (8/13 pts\nTCGA Δmeth −0.43)"),
        ("PTPRR", (2.82, 4.45), "left", "#a93226", "PTPRR (TI 4.4x\nbrain 12.1 nTPM)"),
        ("CD276", (0.04, 5.45), "left", "#1f618d", "CD276 (TI 0.69x\nHPA 16.6 Heart)"),
        ("PLAUR", (0.98, 9.15), "left", "#1f618d", "PLAUR (650.6 nTPM\nBone Marrow!)"),
        ("GPNMB", (1.02, 7.65), "left", "#1f618d", "GPNMB (302.4 nTPM\nHeart / 548 Skin!)"),
        ("SLC16A1", (2.52, 6.10), "left", "#7f8c8d", "SLC16A1 (63.6 Heart)"),
    ]
    for gname, (tx, ty), ha_mode, col, lbl in annots:
        sub = sc_df[sc_df["gene"] == gname]
        if not len(sub):
            continue
        r = sub.iloc[0]
        axA.annotate(
            lbl, xy=(r["x"], r["y"]), xytext=(tx, ty),
            fontsize=6.3, fontweight="bold" if gname in ("TPBG", "LY6K", "CD276") else "normal",
            color=col, ha=ha_mode, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, alpha=0.8),
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.90, lw=0.55),
            zorder=7,
        )

    axA.set_xlabel("Single-Cell TME Therapeutic Index: log2(TI_post_thyroidectomy + 1)  [Higher = Cleaner]")
    axA.set_ylabel("Normal Vital-Organ Burden: log2(HPA Vital-8 Max nTPM + 1)\n[Inverted: Higher on plot = SAFER]")
    axA.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.95)
    axA.set_title("A. Unbiased Genome-Wide Surfaceome vs HPA Vital-Organ Safety", pad=10)

    # -------------------------------------------------------------------------
    # PANEL B: 5-Hospital Bulk Replication + Patient Prevalence + GATCI Amp
    # -------------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    b_order = ["TPBG", "LY6K", "CDCP1", "LGR5", "PTPRR", "EPHB2", "SLC16A1", "CD276", "IL13RA2", "PLAUR", "GPNMB"]
    t_idx = top35.set_index("gene")
    b_genes = [g for g in b_order if g in t_idx.index]
    yb = np.arange(len(b_genes))
    bh = 0.25

    br_v = [float(t_idx.loc[g, "brussels_log2fc"]) if pd.notna(t_idx.loc[g, "brussels_log2fc"]) else 0.0 for g in b_genes]
    ma_v = [float(t_idx.loc[g, "mayo_log2fc"]) if pd.notna(t_idx.loc[g, "mayo_log2fc"]) else 0.0 for g in b_genes]
    ms_v = [float(t_idx.loc[g, "mskcc_log2fc"]) if pd.notna(t_idx.loc[g, "mskcc_log2fc"]) else 0.0 for g in b_genes]

    axB.barh(yb - bh, br_v, height=bh, color="#e74c3c", alpha=0.9, label="Brussels GSE33630 (ATC vs Norm)")
    axB.barh(yb, ma_v, height=bh, color="#3498db", alpha=0.9, label="Mayo Clinic GSE65144 (ATC vs Norm)")
    axB.barh(yb + bh, ms_v, height=bh, color="#2ecc71", alpha=0.9, label="MSKCC GSE76039 (ATC vs PDTC)")
    axB.axvline(0.0, color="#222", lw=0.8)
    axB.axhline(6.5, color="#555", ls=":", lw=1.0)
    axB.text(
        6.18, 6.50, "▲ Novel Unbiased  |  ▼ Prior Benchmarks",
        ha="right", va="center", fontsize=6.4, color="#444", style="italic",
        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.92),
    )

    # Right-side inline clinical badges: Prevalence (n/13), GATCI Amp%, PubMed ATC
    for yi, g in enumerate(b_genes):
        r = t_idx.loc[g]
        n13 = int(r["n_atc13_ge50cpm"])
        amp = f"{r['gatci_amp_pct']:.0f}%" if pd.notna(r.get("gatci_amp_pct")) else "NA"
        pm = int(r.get("pubmed_atc_papers", 0))
        vmax = max(br_v[yi], ma_v[yi], ms_v[yi], 0.1)
        axB.text(
            max(vmax + 0.08, 1.35), yi,
            f"{n13}/13 pts | Amp {amp} | PM:{pm}",
            va="center", ha="left", fontsize=6.5,
            fontweight="bold" if g in ("TPBG", "LY6K", "CDCP1", "CD276") else "normal",
            color="#922b21" if g in ("TPBG", "LY6K", "CDCP1") else "#2c3e50",
        )

    axB.set_yticks(yb)
    axB.set_yticklabels([f"{g} (5T4)" if g == "TPBG" else g for g in b_genes], fontsize=7.6, fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlim(-0.35, 6.30)
    axB.set_xlabel("Independent Bulk ATC Cohort log2 Fold-Change (3 External Hospitals)")
    axB.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.95)
    axB.set_title("B. 5-Hospital Clinical Replication, Patient Prevalence & GATCI Amplification", pad=10)

    # -------------------------------------------------------------------------
    # PANEL C: Strictly Target-Masked AG2 8-Compartment Epigenetic Verification
    # -------------------------------------------------------------------------
    axC = fig.add_subplot(gs[1, 0])
    c_genes = ["LY6K", "TPBG", "CD276", "EPHB2", "LGR5", "PTPRR", "LRP1"]
    c_genes = [g for g in c_genes if g in set(ag2["gene"].unique())]
    c_grps = ["Normal", "PTC", "ATC", "Ext_ATC", "Fibroblast", "Endothelial", "Myeloid", "T_cell"]
    piv_k27 = ag2.pivot_table(index="gene", columns="group", values="hist_H3K27ac", aggfunc="mean").reindex(index=c_genes, columns=c_grps)
    mat = np.log2(piv_k27.values + 1.0)
    im = axC.imshow(mat, aspect="auto", cmap="YlOrRd", vmin=4.5, vmax=10.5)

    for ri, g in enumerate(c_genes):
        for ci, grp in enumerate(c_grps):
            val = piv_k27.iloc[ri, ci]
            txt_col = "white" if mat[ri, ci] > 8.2 else "#111111"
            axC.text(ci, ri, f"{val:.0f}", ha="center", va="center", fontsize=7.0, color=txt_col, fontweight="bold" if grp in ("ATC", "Ext_ATC") else "normal")

    # Add right-margin Epi-TI & verdict
    for ri, g in enumerate(c_genes):
        sub = ag2[ag2["gene"] == g]
        n_k27 = sub[sub["group"] == "Normal"]["hist_H3K27ac"].mean()
        a_k27 = sub[sub["group"].isin(["ATC", "Ext_ATC"])]["hist_H3K27ac"].mean()
        tme_m = max(sub[sub["group"] == c]["hist_H3K27ac"].mean() for c in ["Fibroblast", "Endothelial", "Myeloid", "T_cell"])
        epi_ti = a_k27 / max(tme_m, 1e-4)
        fold = a_k27 / max(n_k27, 1e-4)
        tag = f" {fold:.1f}x | Epi-TI {epi_ti:.2f}x"
        col = "#1e8449" if (fold >= 1.5 and epi_ti >= 1.0) else ("#7f8c8d" if g == "CD276" else "#c0392b")
        axC.text(len(c_grps) - 0.42, ri, tag, va="center", ha="left", fontsize=6.7, fontweight="bold", color=col)

    axC.set_xticks(np.arange(len(c_grps)))
    axC.set_xticklabels(["Normal\n(n=5)", "PTC\n(n=6)", "ATC\n(n=8)", "Ext_ATC\n(n=5)", "Fibro\n(n=4)", "Endo\n(n=3)", "Myeloid\n(n=3)", "T_cell\n(n=3)"], fontsize=7.0)
    axC.set_yticks(np.arange(len(c_genes)))
    axC.set_yticklabels([f"{g} (5T4)" if g == "TPBG" else g for g in c_genes], fontsize=7.8, fontweight="bold")
    axC.axvline(3.5, color="#111", lw=1.4, ls="--")
    axC.set_xlim(-0.5, len(c_grps) + 1.85)
    cbar = fig.colorbar(im, ax=axC, fraction=0.032, pad=0.02)
    cbar.set_label("log2(H3K27ac + 1)", fontsize=7.2)
    axC.set_title("C. Strictly Masked AG2 8-Compartment H3K27ac (37 States, Zero Target Leakage)", pad=10)

    # -------------------------------------------------------------------------
    # PANEL D: Single-Cell 2-Antigen AND / AND_NOT CAR-T Logic-Gate Pareto Frontier
    # -------------------------------------------------------------------------
    axD = fig.add_subplot(gs[1, 1])
    g_s = gate[(gate["gate_type"] == "SINGLE") & (gate["Dual_ATC_geom_pct"] >= 15.0)]
    g_a = gate[(gate["gate_type"] == "AND") & (gate["Dual_ATC_geom_pct"] >= 18.0)]
    g_n = gate[(gate["gate_type"] == "AND_NOT") & (gate["Dual_ATC_geom_pct"] >= 20.0)]

    axD.scatter(g_a["Dual_ATC_geom_pct"], g_a["selectivity_post_thy"], s=14, c="#1abc9c", alpha=0.35, edgecolors="none", label=f"2-Antigen AND gates (n={len(g_a)})", zorder=2)
    axD.scatter(g_n["Dual_ATC_geom_pct"], g_n["selectivity_post_thy"], s=24, marker="D", c="#9b59b6", alpha=0.55, edgecolors="none", label=f"AND NOT iCAR gates (n={len(g_n)})", zorder=3)
    axD.scatter(g_s["Dual_ATC_geom_pct"], g_s["selectivity_post_thy"], s=36, c="#34495e", edgecolor="white", lw=0.5, alpha=0.85, label=f"Single-antigen CAR-T (n={len(g_s)})", zorder=4)

    # Hero singles & hero logic gates (explicit clean coordinates, zero border clipping!)
    heroes = [
        ("SINGLE", "CD276", "NONE", "#2980b9", (45.5, 0.78), "left", "CD276 single\n(42% ATC, 1.2x)"),
        ("SINGLE", "TPBG", "NONE", "#2980b9", (58.0, 2.95), "center", "TPBG single\n(67% ATC, 2.0x)"),
        ("SINGLE", "LY6K", "NONE", "#2980b9", (44.0, 4.35), "left", "LY6K single\n(38% ATC, 5.2x)"),
        ("AND", "EPHB2", "TPBG", "#d35400", (46.5, 13.5), "left", "EPHB2 AND TPBG\n(38% ATC, 13.3x, 2.4% Fib)"),
        ("AND", "PTPRR", "TPBG", "#d35400", (18.2, 26.5), "left", "PTPRR AND TPBG\n(34% ATC, 23.7x, 0.3% Fib)"),
        ("AND_NOT", "PTPRR", "CLDN5", "#8e44ad", (49.5, 25.0), "left", "PTPRR AND NOT CLDN5\n(42% ATC, 22.4x, 1.4% Endo)"),
        ("AND", "PTPRR", "LRP1", "#c0392b", (48.0, 50.0), "left", "PTPRR AND LRP1\n(40% ATC, 33.8x, 0.7% TME)"),
        ("AND", "LY6K", "ART4", "#c0392b", (27.5, 76.0), "left", "LY6K AND ART4\n(27% ATC, 43.7x, 0.0% Fib)"),
    ]
    for gt, ga, gb, col, (tx, ty), ha_mode, lbl in heroes:
        sub = gate[(gate["gate_type"] == gt) & (((gate["gene_a"] == ga) & (gate["gene_b"] == gb)) | ((gate["gene_a"] == gb) & (gate["gene_b"] == ga)))]
        if not len(sub):
            continue
        r = sub.iloc[0]
        mk = "D" if gt == "AND_NOT" else ("*" if gt == "AND" else "o")
        sz = 120 if gt == "AND" else (75 if gt == "AND_NOT" else 70)
        axD.scatter([r["Dual_ATC_geom_pct"]], [r["selectivity_post_thy"]], s=sz, marker=mk, c=col, edgecolor="#111", lw=0.8, zorder=6)
        axD.annotate(
            lbl, xy=(r["Dual_ATC_geom_pct"], r["selectivity_post_thy"]),
            xytext=(tx, ty),
            fontsize=6.3, fontweight="bold", color=col,
            ha=ha_mode, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75),
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.92, lw=0.55),
            zorder=7,
        )

    axD.set_yscale("log")
    axD.set_xlim(17, 76)
    axD.set_ylim(0.55, 130)
    axD.set_xlabel("Dual-Hospital ATC Cell Coverage: Geom. Mean % Positive Cells (GSE19 + MD Anderson)")
    axD.set_ylabel("Post-Thyroidectomy Single-Cell Selectivity\n(Dual ATC % / [Max Off-Target TME % + 0.5%], log scale)")
    axD.legend(loc="lower left", fontsize=6.8, frameon=True, framealpha=0.95)
    axD.set_title("D. Single-Cell 2-Antigen CAR-T Logic-Gate Pareto Frontier (91,399 Cells)", pad=10)

    for ext in ("png", "pdf"):
        fig.savefig(OUT_DIR / f"fig_study4a_unbiased_surfaceome.{ext}")
    plt.close(fig)
    print(f"Saved {OUT_DIR / 'fig_study4a_unbiased_surfaceome.png'}", flush=True)


def plot_study4b() -> None:
    prof = pd.read_csv(OUT_DIR / "EXPLORATORY_study4b_atlas_1bp_profiles.csv.gz")
    som = pd.read_csv(OUT_DIR / "EXPLORATORY_study4b_823tumors_noncoding_atlas_scored.csv")
    pc = pd.read_csv(OUT_DIR / "EXPLORATORY_study4b_patient_conditioned_variants.csv")

    fig = plt.figure(figsize=(17.0, 12.6), constrained_layout=False)
    gs = fig.add_gridspec(2, 2, left=0.125, right=0.960, top=0.898, bottom=0.075, wspace=0.25, hspace=0.36)

    fig.suptitle(
        "EXPLORATORY Study #4B ($0): 1-bp AlphaGenome Atlas Cis-Regulatory Switches & 871-Tumor Non-Coding/Splice Discovery",
        fontsize=12.0, fontweight="bold", y=0.972,
    )
    fig.text(
        0.5, 0.940,
        "19,500 1-bp Atlas SNVs (Adult Thyroid) • Ensembl/ClinVar/dbSNP intersection • 871 real thyroid tumors (GATCI+MSKCC+TCGA+PCAWG) • 24-patient masked AG2",
        ha="center", fontsize=8.5, color="#444444", style="italic",
    )

    # -------------------------------------------------------------------------
    # PANEL A: 1-bp AlphaGenome Atlas Saturation Landscape (PAX8 & FOXE1 TSS)
    # -------------------------------------------------------------------------
    sub_gsA = gs[0, 0].subgridspec(2, 1, hspace=0.34)
    axA1 = fig.add_subplot(sub_gsA[0, 0])
    axA2 = fig.add_subplot(sub_gsA[1, 0])

    for ax, el, title_str, col_neg, col_pos, hero_annots in [
        (
            axA1, "PAX8_promoter", "A1. PAX8 Promoter 1-bp Atlas Saturation (Adult Thyroid ATAC)", "#c0392b", "#27ae60",
            [(-58, -1.877, "-58 bp AP-1 (TGAGTGA)\nATAC -1.88 (> TERT C250T!)", (-112, -1.55)),
             (-1, -0.834, "Real rs1694016599 (-1 bp Inr)\nATAC -0.83, RNA -0.48", (28, -1.42))],
        ),
        (
            axA2, "FOXE1_promoter", "A2. FOXE1 Promoter 1-bp Atlas Saturation (Adult Thyroid ATAC)", "#8e44ad", "#16a085",
            [(-24, -1.337, "-24 bp TATA-box (TTTAA)\nATAC -1.34, RNA -1.08 (>2x drop!)", (-112, -1.25)),
             (-28, -0.925, "Real rs1830612404 (-28 bp)\nATAC -0.93, RNA -0.56", (28, -1.18))],
        ),
    ]:
        sub = prof[(prof["element"] == el) & (prof["rel_to_center_bp"].between(-115, 115))]
        by_pos = sub.groupby("rel_to_center_bp")["atlas_atac"].agg(["min", "max"]).reset_index()
        ax.vlines(by_pos["rel_to_center_bp"], 0, by_pos["min"], color=col_neg, lw=1.0, alpha=0.82)
        ax.vlines(by_pos["rel_to_center_bp"], 0, by_pos["max"], color=col_pos, lw=1.0, alpha=0.75)
        ax.axhline(0.0, color="#222", lw=0.7)
        ax.axvline(0.0, color="#555", lw=0.8, ls=":")
        ax.axhline(-0.971, color="#e67e22", ls="--", lw=0.8, alpha=0.75)
        ax.text(114, -0.91, "|TERT C228T| ref (0.97)", ha="right", va="bottom", fontsize=6.0, color="#d35400", style="italic")
        for rx, ry, lbl, (tx, ty) in hero_annots:
            ax.scatter([rx], [ry], s=32, c="#111", zorder=6)
            ax.annotate(
                lbl, xy=(rx, ry), xytext=(tx, ty), fontsize=6.2, fontweight="bold", color="#111",
                ha="left", va="center",
                arrowprops=dict(arrowstyle="->", color="#111", lw=0.75),
                bbox=dict(boxstyle="round,pad=0.16", fc="#fffdf5", ec="#888", lw=0.5, alpha=0.93),
                zorder=7,
            )
        ax.set_xlim(-118, 118)
        ax.set_ylim(-2.15 if el == "PAX8_promoter" else -1.65, 1.05)
        ax.set_ylabel("Atlas ATAC Δ")
        ax.set_title(title_str, fontsize=8.8, pad=4)
    axA2.set_xlabel("Distance from Transcription Start Site (bp, strand-oriented)")

    # -------------------------------------------------------------------------
    # PANEL B: 871-Tumor Real Somatic Non-Coding/Splice Scan in AlphaGenome Atlas
    # -------------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    s_plot = som[som["atlas_avi"].notna()].copy()
    s_plot["func_score"] = np.nanmax(
        np.vstack([
            s_plot["atlas_atac"].abs().fillna(0.0).values,
            s_plot["atlas_splice_site_maxabs"].abs().fillna(0.0).values,
            s_plot["atlas_splice_usage_maxabs"].abs().fillna(0.0).values,
        ]),
        axis=0,
    )
    rng = np.random.default_rng(7)
    s_plot["x_jit"] = s_plot["n_tumors_total"].astype(float) * np.exp(rng.normal(0, 0.035, len(s_plot)))

    is_tert = s_plot["gene"] == "TERT"
    is_eif = s_plot["gene"] == "EIF1AX"
    is_ts = s_plot["gene"].isin(["B2M", "PTEN", "TP53", "CD276", "PRPH"])
    is_pass = s_plot["gene"].isin(["MAP2K5", "TFAP2E-AS1", "CCDC122"])
    bg_s = s_plot[~(is_tert | is_eif | is_ts | is_pass)]

    axB.scatter(bg_s["x_jit"], bg_s["func_score"], s=20, c="#95a5a6", alpha=0.45, edgecolors="none", label=f"Other somatic non-coding/splice (n={len(bg_s)})")
    axB.scatter(s_plot[is_pass]["x_jit"], s_plot[is_pass]["func_score"], s=52, marker="x", c="#7f8c8d", lw=1.6, label="Recurrent Atlas-NULL passengers (MAP2K5/CCDC122)", zorder=4)
    axB.scatter(s_plot[is_ts]["x_jit"], s_plot[is_ts]["func_score"], s=65, marker="s", c="#2980b9", edgecolor="#111", lw=0.7, label="Rare catastrophic knockouts (B2M/PTEN/TP53/CD276)", zorder=5)
    axB.scatter(s_plot[is_eif]["x_jit"], s_plot[is_eif]["func_score"], s=95, marker="D", c="#e67e22", edgecolor="#111", lw=0.8, label="EIF1AX X113_splice (6 SNV alleles, n=13+2 indels)", zorder=6)
    axB.scatter(s_plot[is_tert]["x_jit"], s_plot[is_tert]["func_score"], s=130, marker="*", c="#c0392b", edgecolor="#111", lw=0.8, label="TERT 5'Flank C228T (n=49) & C250T (n=9)", zorder=7)

    axB.axhline(0.5, color="#27ae60", ls="--", lw=0.9, alpha=0.75)
    axB.text(68, 0.52, "High-Impact Functional Switch (≥ 0.50)", ha="right", va="bottom", fontsize=6.5, color="#1e8449", fontweight="bold")
    axB.set_xscale("log")
    axB.set_xlim(0.75, 78)
    axB.set_ylim(-0.08, 2.08)

    b_ann = [
        ("chr5:1295113:G>A", (15.0, 1.15), "#c0392b", "TERT C228T (n=49)\nATAC +0.97, OS p=0.003"),
        ("chr5:1295135:G>A", (15.0, 1.46), "#c0392b", "TERT C250T (n=9)\nATAC +1.47"),
        ("chrX:20130608:C>T", (4.5, 1.17), "#d35400", "EIF1AX X113_splice\n6 alleles (n=15 total!)\nSpliceSite 0.984–0.996"),
        ("chr15:44715422:G>A", (1.65, 1.38), "#1f618d", "B2M X23_splice (MSKCC)\nSpliceUsage 0.990!"),
        ("chr10:87925558:G>A", (2.3, 0.78), "#1f618d", "PTEN/TP53 Splice\n(SpliceSite 0.996–0.999)"),
        ("chr15:73699642:G>A", (1.7, 0.28), "#1f618d", "CD276 M1? Start-Loss\n(AVI 1.91, ATAC/Splice ~0)"),
        ("chr15:67692480:C>T", (6.5, 0.16), "#555555", "MAP2K5 / TFAP2E-AS1 / CCDC122\n(n=3–4 GATCI, Atlas ≈ 0.01 NULL!)"),
    ]
    for vk, (tx, ty), col, lbl in b_ann:
        sub = s_plot[s_plot["var_key"] == vk]
        if not len(sub):
            continue
        r = sub.iloc[0]
        axB.annotate(
            lbl, xy=(r["x_jit"], r["func_score"]), xytext=(tx, ty),
            fontsize=6.2, fontweight="bold", color=col, ha="left", va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75),
            bbox=dict(boxstyle="round,pad=0.17", fc="white", ec=col, alpha=0.92, lw=0.55),
            zorder=8,
        )

    axB.set_xlabel("Recurrence Across 871 Real Human Thyroid Tumors (n patients, log scale)")
    axB.set_ylabel("AlphaGenome Atlas Thyroid Functional Impact\nmax(|ATAC|, |SpliceSite|, |SpliceUsage|)")
    axB.legend(loc="upper left", fontsize=6.1, frameon=True, framealpha=0.96, ncol=1)
    axB.set_title("B. 871-Tumor Real Somatic Non-Coding & Splice Landscape (Atlas-Filtered)", pad=10)

    # -------------------------------------------------------------------------
    # PANEL C: Patient-Conditioned AG2 Stage-Dependent Chromatin & Expr Rewiring
    # -------------------------------------------------------------------------
    axC = fig.add_subplot(gs[1, 0])
    c_vars = [
        ("TERT_C228T_ctrl", "TERT C228T\n(Ctrl, −CBX2/+POLR2G)"),
        ("SOMATIC_PTEN_PTEN_Splice_Site", "PTEN X70_splice\n(MSKCC, ρ=+0.86)"),
        ("PROM_PLAUR_rs1286952600", "PLAUR rs1286952600\n(2.2x ATC Expr KO!)"),
        ("PROM_PAX8_rs1694016599", "PAX8 rs1694016599\n(−1 bp Inr, −POLR2G)"),
        ("PROM_FOXE1_rs1830612404", "FOXE1 rs1830612404\n(−28 bp TATA, −POLR2G)"),
        ("PROM_CD276_rs1211800283", "CD276 rs1211800283\n(−142 bp, +CBX2)"),
    ]
    yc = np.arange(len(c_vars))
    bh = 0.20

    norm_atac, atc_atac, norm_expr, atc_expr = [], [], [], []
    p_labels = []
    for vl, _ in c_vars:
        sub = pc[pc["variant_label"] == vl]
        sn = sub[sub["group"] == "Normal"]
        sa = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        norm_atac.append(float(sn["sc_atac_score"].mean()))
        atc_atac.append(float(sa["sc_atac_score"].mean()))
        norm_expr.append(float(sn["sc_expr_target_gene"].mean()))
        atc_expr.append(float(sa["sc_expr_target_gene"].mean()))
        from scipy.stats import mannwhitneyu
        p = float(mannwhitneyu(sa["sc_atac_score"].dropna(), sn["sc_atac_score"].dropna()).pvalue)
        p_labels.append(f"p={p:.3g}")

    axC.barh(yc - 1.5 * bh, norm_atac, height=bh, color="#85c1e9", edgecolor="#222", lw=0.4, label="Normal (n=5): SC_ATAC")
    axC.barh(yc - 0.5 * bh, atc_atac, height=bh, color="#2980b9", edgecolor="#222", lw=0.4, label="13 Human ATCs: SC_ATAC")
    axC.barh(yc + 0.5 * bh, norm_expr, height=bh, color="#f5b7b1", edgecolor="#222", lw=0.4, label="Normal (n=5): Target SC_EXPR")
    axC.barh(yc + 1.5 * bh, atc_expr, height=bh, color="#c0392b", edgecolor="#222", lw=0.4, label="13 Human ATCs: Target SC_EXPR")
    axC.axvline(0.0, color="#222", lw=0.85)

    for yi, pl in enumerate(p_labels):
        xmax = max(norm_atac[yi], atc_atac[yi], norm_expr[yi], atc_expr[yi], 0.0)
        axC.text(xmax + 0.04, yi, f"ATAC {pl}", va="center", ha="left", fontsize=6.5, fontweight="bold", color="#1b4f72")

    axC.set_yticks(yc)
    axC.set_yticklabels([lbl for _, lbl in c_vars], fontsize=7.0)
    axC.invert_yaxis()
    axC.set_xlim(-1.82, 1.30)
    axC.set_xlabel("Patient-Conditioned AlphaGenome 2 Variant Effect Score (Strictly Target-Masked)")
    axC.legend(loc="lower left", fontsize=6.4, frameon=True, framealpha=0.95, ncol=2)
    axC.set_title("C. Patient-Conditioned AG2 Rewiring Across 24 Real Patients (Normal vs 13 ATC)", pad=10)

    # -------------------------------------------------------------------------
    # PANEL D: Constitutive Splicing Knockouts (AG2) + Clinical OS Survival
    # -------------------------------------------------------------------------
    axD = fig.add_subplot(gs[1, 1])
    sp_vars = [
        ("SOMATIC_B2M_B2M_Splice_Site", "B2M X23_splice\n(MSKCC Somatic)"),
        ("PROM_B2M_rs863225287", "B2M rs863225287\n(ClinVar Pathogenic!)"),
        ("SOMATIC_EIF1AX_EIF1AX_Splice_Site", "EIF1AX X113_splice\n(n=15 Recurrent)"),
        ("SOMATIC_PTEN_PTEN_Splice_Site", "PTEN X70_splice\n(MSKCC Somatic)"),
        ("PROM_PLAUR_rs1286952600", "PLAUR rs1286952600\n(Exon-1/5'SS Switch)"),
        ("SOMATIC_CD276_CD276_Translation_Start_Site", "CD276 M1? Start\n(Non-Splice Ctrl)"),
    ]
    xd = np.arange(len(sp_vars))
    grps_d = [("Normal", "#5dade2", "Normal (n=5)"), ("PTC", "#f4d03f", "PTC (n=6)"), ("ATC", "#e74c3c", "GSE19 ATC (n=8)"), ("Ext_ATC", "#922b21", "MD Anderson ATC (n=5)")]
    bw = 0.19
    offs = np.linspace(-1.5 * bw, 1.5 * bw, len(grps_d))

    for off, (gname, col, lbl) in zip(offs, grps_d):
        vals = []
        for vl, _ in sp_vars:
            sub = pc[(pc["variant_label"] == vl) & (pc["group"] == gname)]["splice_usage_maxabs"].dropna()
            vals.append(float(sub.mean()) if len(sub) else 0.0)
        axD.bar(xd + off, vals, width=bw, color=col, edgecolor="#222", lw=0.45, label=lbl)

    axD.set_xticks(xd)
    axD.set_xticklabels([lbl for _, lbl in sp_vars], fontsize=6.9, rotation=14, ha="right")
    axD.set_ylim(0, 1.28)
    axD.set_ylabel("Patient-Conditioned AG2 Max |Splice Site Usage Δ|")
    axD.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.95, ncol=2)

    axD.text(
        0.50, 0.72,
        "Real Clinical OS (Log-Rank):\n"
        "• TERT 5'Flank (MSKCC n=115):\n  16.3 vs 72.4 mo (p = 0.0030*)\n"
        "• EIF1AX Splice (MSKCC / GATCI):\n  29.6 vs 33.2 / 3.8 vs 4.1 mo (n.s.)\n"
        "• PAX8 / FOXE1 / PLAUR / CD276\n  promoters: 0/871 somatic hits\n  (epigenetic, NOT cis-mutated!)",
        transform=axD.transAxes, fontsize=6.4, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.32", fc="#fdfefe", ec="#7f8c8d", lw=0.75, alpha=0.95),
    )
    axD.set_title("D. Constitutive Splicing Disruption in 24 Real Patients & Clinical OS", pad=10)

    for ext in ("png", "pdf"):
        fig.savefig(OUT_DIR / f"fig_study4b_noncoding_regulatory.{ext}")
    plt.close(fig)
    print(f"Saved {OUT_DIR / 'fig_study4b_noncoding_regulatory.png'}", flush=True)


if __name__ == "__main__":
    plot_study4a()
    plot_study4b()
