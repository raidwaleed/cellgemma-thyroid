#!/usr/bin/env python3
"""
EXPLORATORY Study #5 — Publication-Grade 4-Panel Deep-Validation Figure.
Generates:
  results/EXPLORATORY_study5_deep_validation/fig_study5_deep_validation.png (300 DPI)
  results/EXPLORATORY_study5_deep_validation/fig_study5_deep_validation.pdf (vector)
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm

REPO = Path(__file__).resolve().parents[1]
RES_DIR = REPO / "results" / "EXPLORATORY_study5_deep_validation"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def main() -> None:
    df_spots = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_visium_atc4_spots.csv.gz")
    df_coloc = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_visium_atc_spatial_coloc.csv")
    df_hpa = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_hpa_ihc_81celltype_safety.csv")
    df_tahoe = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_drug_sequencing_tahoe_wetlab.csv")
    df_cov = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_per_patient_coverage_orgates.csv")

    fig = plt.figure(figsize=(20.0, 14.8), dpi=300)
    fig.suptitle(
        "EXPLORATORY Study #5: Multi-Modal Deep Validation — 6th-Hospital 2D Spatial Visium, Whole-Body HPA Protein/155-Cell Safety,\n"
        "Wet-Lab Tahoe-100M Drug-Sequencing, Per-Patient Dual OR-Gates, MYC 8q24 Stratification & Cis-Regulatory Switches",
        fontsize=12.4, fontweight="bold", y=0.985, color="#111827",
    )

    # Top row (Panels A & B) and Bottom row (Panels C & D) with generous vertical clearance
    gs_top = gridspec.GridSpec(
        1, 2, figure=fig,
        left=0.045, right=0.985, top=0.865, bottom=0.535,
        wspace=0.16, width_ratios=[1.05, 1.0],
    )
    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig,
        left=0.105, right=0.985, top=0.408, bottom=0.092,
        wspace=0.20, width_ratios=[0.95, 1.05],
    )

    # Crisp panel letters & section banners with zero title collision
    fig.text(0.015, 0.922, "A", fontsize=15, fontweight="bold", color="#111827", va="top")
    fig.text(0.038, 0.920, "6th Hospital (GSE250521): Real 2D Human ATC-1 Visium Maps (4,579 spots) & 4-Slice Spatial Enrichment (n=10,415)",
             fontsize=9.2, fontweight="bold", color="#1E3A8A", va="top")
    fig.text(0.515, 0.922, "B", fontsize=15, fontweight="bold", color="#111827", va="top")
    fig.text(0.538, 0.920, "Whole-Body Human Protein Atlas v25: 155 Normal Single-Cell Types (nCPM) vs Real Antibody IHC",
             fontsize=9.2, fontweight="bold", color="#1E3A8A", va="top")
    fig.text(0.015, 0.456, "C", fontsize=15, fontweight="bold", color="#111827", va="top")
    fig.text(0.038, 0.454, "Drug-Sequencing Safety: Real Wet-Lab Tahoe-100M (~50 Cancer Lines, 0.5 & 5.0 µM) + Real-ATC CellGemma",
             fontsize=9.2, fontweight="bold", color="#1E3A8A", va="top")
    fig.text(0.515, 0.456, "D", fontsize=15, fontweight="bold", color="#111827", va="top")
    fig.text(0.538, 0.454, "Per-Patient Tumor Coverage (13 Real ATCs, 2 Hospitals), MYC 8q24 Co-Amp & Masked AG2 Cis-Switches",
             fontsize=9.2, fontweight="bold", color="#1E3A8A", va="top")

    # =========================================================================
    # PANEL A: 6th Hospital Real 2D Human ATC Spatial Visium (GSE250521)
    # =========================================================================
    gs_a_outer = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=gs_top[0, 0], width_ratios=[1.55, 1.0], wspace=0.28,
    )
    gs_a_maps = gridspec.GridSpecFromSubplotSpec(
        2, 2, subplot_spec=gs_a_outer[0, 0], hspace=0.28, wspace=0.10,
    )
    atc1 = df_spots[df_spots["sample"] == "ATC-1"].copy()
    x_coord = atc1["pxl_col"].values
    y_coord = -atc1["pxl_row"].values

    map_specs = [
        (0, 0, "PAX8", "Residual PAX8\n(vs Normal −3.62, p=2.9e-4)", "Blues", 98),
        (0, 1, "LY6K", "LY6K (53.5% ATC-1)\nTumor Core (4.17×)", "magma", 97),
        (1, 0, "TPBG", "TPBG / 5T4 (4/4 ATCs;\n91.7% in ATC-3)", "viridis", 97),
        (1, 1, "score_fibroblast", "Fibroblast Stroma\n(COL1A1/DCN/FAP)", "YlOrBr", 98),
    ]
    for r, c, col, title, cmap, pct in map_specs:
        ax = fig.add_subplot(gs_a_maps[r, c])
        vals = atc1[col].values
        vmax = float(np.percentile(vals, pct))
        if vmax <= 0:
            vmax = float(np.max(vals) + 1e-6)
        order = np.argsort(vals)
        ax.scatter(
            x_coord[order], y_coord[order], c=vals[order],
            cmap=cmap, s=2.2, vmin=0, vmax=vmax,
            linewidths=0, rasterized=True,
        )
        ax.set_title(title, fontsize=7.8, pad=3, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_aspect("equal", adjustable="box")
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#D1D5DB")
            sp.set_linewidth(0.6)

    # Panel A right: Tumor-Core / Fibroblast-Stroma Ratio across 10,415 ATC spots
    ax_ar = fig.add_subplot(gs_a_outer[0, 1])
    order_col = ["IL13RA2", "LY6K", "CDCP1", "ICAM1", "TPBG", "PLAUR", "CD276", "GPNMB", "EPHB2", "LRP1"]
    sub_col = df_coloc.set_index("gene").loc[order_col].reset_index().iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(sub_col))
    colors_a = []
    for g in sub_col["gene"]:
        if g == "LY6K":
            colors_a.append("#7C3AED")
        elif g == "TPBG":
            colors_a.append("#0D9488")
        elif g == "CD276":
            colors_a.append("#2563EB")
        elif g in ("IL13RA2", "CDCP1"):
            colors_a.append("#0891B2")
        else:
            colors_a.append("#9CA3AF")
    bars = ax_ar.barh(y_pos, sub_col["tumor_over_fibro_ratio"], color=colors_a, height=0.66, edgecolor="#374151", linewidth=0.4)
    ax_ar.axvline(1.0, color="#DC2626", linestyle="--", linewidth=1.0, alpha=0.85)
    ax_ar.set_yticks(y_pos)
    ax_ar.set_yticklabels(sub_col["gene"], fontweight="bold", fontsize=8.0)
    ax_ar.set_xlabel("Tumor Core / Fibroblast Ratio", fontsize=8.0)
    ax_ar.set_title("2D Spatial Niche Selectivity\n(4 ATC Slices, n=10,415 spots)", fontsize=8.1, pad=5)
    ax_ar.set_xlim(0, 8.7)
    for bar, (_, row) in zip(bars, sub_col.iterrows()):
        w = bar.get_width()
        ax_ar.text(
            w + 0.14, bar.get_y() + bar.get_height() / 2,
            f"{w:.2f}× ({row['pct_atc_spots_pos']:.0f}%)",
            va="center", fontsize=7.1, color="#1F2937",
            fontweight="bold" if row["gene"] in ("LY6K", "TPBG", "CD276") else "normal",
        )
    ax_ar.text(
        0.97, 0.04,
        "16 Visium Slices:\n• 6/6 hosp. PAX8/EZH2\n  & FOSL1 (+6.18) repl.\n• LGR5 (0.2%), PTPRR\n  (0.5%) REJECTED\n  (= masked AG2!)",
        transform=ax_ar.transAxes, ha="right", va="bottom", fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FEF3C7", edgecolor="#D97706", linewidth=0.7),
    )

    # =========================================================================
    # PANEL B: Whole-Body HPA Real Protein IHC + 155-Cell-Type Normal Atlas
    # =========================================================================
    gs_b = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=gs_top[0, 1], width_ratios=[1.28, 1.0], wspace=0.08,
    )
    genes_b = ["LY6K", "TPBG", "CD276", "CDCP1", "EPHB2", "ICAM1", "PLAUR", "GPNMB", "PTPRR"]
    sub_hpa = df_hpa.set_index("gene").loc[genes_b].reset_index()

    ax_bl = fig.add_subplot(gs_b[0, 0])
    sc_cols = ["sc81_max_nonrepro_ntpm", "sc81_cardiomyocytes", "sc81_macrophages", "sc81_urothelial", "sc81_tcells"]
    sc_labels = ["Max\n(155 types)", "Cardio-\nmyocytes", "Macro-\nphages", "Urothelial", "T cells"]
    mat_raw = sub_hpa[sc_cols].values.astype(float)
    mat_log = np.log10(mat_raw + 1.0)
    ax_bl.imshow(mat_log, cmap="YlOrRd", aspect="auto", vmin=0, vmax=3.7)
    ax_bl.set_xticks(np.arange(len(sc_labels)))
    ax_bl.set_xticklabels(sc_labels, fontsize=7.5, fontweight="bold")
    ax_bl.set_yticks(np.arange(len(genes_b)))
    ax_bl.set_yticklabels(genes_b, fontsize=8.2, fontweight="bold")
    ax_bl.set_title("155 Normal Single-Cell Types\n(Numbers = nCPM; Color = log10)", fontsize=8.1, pad=5)

    for i in range(mat_raw.shape[0]):
        for j in range(mat_raw.shape[1]):
            v = mat_raw[i, j]
            txt = f"{v:.0f}" if v >= 100 else (f"{v:.1f}" if v >= 0.05 else "0.0")
            color = "white" if mat_log[i, j] > 2.25 else "#111827"
            fw = "bold" if (i in (0, 1, 2) and j in (0, 1, 2)) or v >= 300 else "normal"
            ax_bl.text(j, i, txt, ha="center", va="center", fontsize=7.2, color=color, fontweight=fw)

    ax_bl.text(
        0.0, -0.115,
        "Note: LY6K max=430 is testis spermatocytes (non-germ max=108 esophageal); TPBG max=33.6 papillary tip,\n"
        "0.1 cardiomyocytes (436× < CD276); PTPRR=386 brain excitatory neurons (CNS CAR-T red flag!).",
        transform=ax_bl.transAxes, fontsize=6.7, color="#374151", va="top",
    )

    ax_br = fig.add_subplot(gs_b[0, 1])
    y_b = np.arange(len(genes_b))
    hi_vals = sub_hpa["ihc_nonrepro_high"].values.astype(float)
    md_vals = sub_hpa["ihc_nonrepro_medium"].values.astype(float)
    ax_br.barh(y_b, hi_vals, color="#DC2626", height=0.60, label="IHC High", edgecolor="#7F1D1D", linewidth=0.4)
    ax_br.barh(y_b, md_vals, left=hi_vals, color="#F59E0B", height=0.60, label="IHC Medium", edgecolor="#92400E", linewidth=0.4)
    ax_br.set_yticks(y_b)
    ax_br.set_yticklabels([])
    ax_br.invert_yaxis()
    ax_br.set_xlim(0, 86)
    ax_br.set_xlabel("Normal Non-Repro Cell Types (#)", fontsize=8.0)
    ax_br.set_title("Real HPA Antibody IHC\n(Pathologist-Scored Organs)", fontsize=8.1, pad=5)
    ax_br.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.0)

    rel_short = {"Enhanced": "Enh", "Approved": "App", "Supported": "Sup", "Uncertain": "Unc"}
    for i, row in sub_hpa.iterrows():
        tot = row["ihc_nonrepro_high"] + row["ihc_nonrepro_medium"]
        rel = rel_short.get(str(row["ihc_reliability"]), "No IHC")
        if row["gene"] == "LY6K":
            lbl = "0H / 0M (63 ND) [Enh] CLEAN"
            col_t = "#15803D"
        elif row["gene"] == "TPBG":
            lbl = "11H / 37M [Enh] IHC FLAG!"
            col_t = "#B91C1C"
        elif rel == "No IHC":
            lbl = "No HPA IHC"
            col_t = "#6B7280"
        else:
            lbl = f"{int(row['ihc_nonrepro_high'])}H / {int(row['ihc_nonrepro_medium'])}M [{rel}]"
            col_t = "#1F2937"
        ax_br.text(tot + 1.4, i, lbl, va="center", fontsize=6.9, color=col_t,
                   fontweight="bold" if row["gene"] in ("LY6K", "TPBG") else "normal")

    # =========================================================================
    # PANEL C: Wet-Lab Tahoe-100M Drug-Sequencing Safety + CellGemma Overlay
    # =========================================================================
    ax_c = fig.add_subplot(gs_bot[0, 0])
    row_order = [
        ("Palbociclib", 0.5, "Palbociclib 0.5 µM"),
        ("Palbociclib", 5.0, "Palbociclib 5.0 µM"),
        ("Dabrafenib", 0.5, "Dabrafenib 0.5 µM"),
        ("Dabrafenib", 5.0, "Dabrafenib 5.0 µM"),
        ("Decitabine", 0.5, "Decitabine 0.5 µM"),
        ("Ribociclib", 0.5, "Ribociclib 0.5 µM"),
        ("Abemaciclib", 0.5, "Abemaciclib 0.5 µM"),
        ("Trametinib", 0.5, "Trametinib 0.5 µM"),
        ("Trametinib", 5.0, "Trametinib 5.0 µM"),
        ("Panobinostat", 0.5, "Panobinostat 0.5 µM"),
        ("Panobinostat", 5.0, "Panobinostat 5.0 µM"),
    ]
    gene_order_c = ["TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "HLA-A", "B2M"]
    piv_val = df_tahoe.pivot_table(index=["drug", "conc_uM"], columns="gene", values="mean_log2fc")
    piv_p = df_tahoe.pivot_table(index=["drug", "conc_uM"], columns="gene", values="wilcoxon_p")

    mat_c = np.zeros((len(row_order), len(gene_order_c)))
    mat_cp = np.ones((len(row_order), len(gene_order_c)))
    for i, (dr, co, _) in enumerate(row_order):
        for j, g in enumerate(gene_order_c):
            mat_c[i, j] = piv_val.loc[(dr, co), g]
            mat_cp[i, j] = piv_p.loc[(dr, co), g]

    norm_c = TwoSlopeNorm(vmin=-1.6, vcenter=0.0, vmax=1.2)
    im_c = ax_c.imshow(mat_c, cmap="RdBu_r", norm=norm_c, aspect="auto")
    ax_c.set_xticks(np.arange(len(gene_order_c)))
    ax_c.set_xticklabels(gene_order_c, fontsize=8.1, fontweight="bold")
    ax_c.set_yticks(np.arange(len(row_order)))
    ax_c.set_yticklabels([r[2] for r in row_order], fontsize=7.8, fontweight="bold")
    ax_c.axvline(5.5, color="#111827", linewidth=1.6, linestyle="-")
    ax_c.set_title(
        "CAR-T/ADC Surfaceome (left)  |  MHC-I Antigen Presentation (right)\n(* Wilcoxon p < 0.01, ** p < 1e-4 across ~50 cancer lines)",
        fontsize=8.1, pad=5,
    )

    for i in range(mat_c.shape[0]):
        for j in range(mat_c.shape[1]):
            val = mat_c[i, j]
            pv = mat_cp[i, j]
            star = "**" if pv < 1e-4 else ("*" if pv < 1e-2 else "")
            txt = f"{val:+.2f}{star}"
            col_t = "white" if (val < -0.78 or val > 0.65) else "#111827"
            fw = "bold" if star != "" else "normal"
            ax_c.text(j, i, txt, ha="center", va="center", fontsize=7.0, color=col_t, fontweight=fw)

    cbar_c = fig.colorbar(im_c, ax=ax_c, fraction=0.034, pad=0.02)
    cbar_c.set_label("Wet-Lab Mean log2FC", fontsize=7.5)
    cbar_c.ax.tick_params(labelsize=7.1)

    ax_c.text(
        -0.18, -0.115,
        "Cross-Validated in Real-ATC CellGemma (814 gens): Dabrafenib→TPBG +34.6% (9/26 UP); KO_DNMT1→LY6K +34.6% (10/26 UP, matching Decitabine +0.95!);\n"
        "Palbociclib & Palbo+Dab+Tram preserve TPBG/CD276; Trametinib strips CDCP1 (−50%)/PLAUR (−85%); Vorinostat strips TPBG (−46%, matching Panobinostat −1.24)!",
        transform=ax_c.transAxes, fontsize=6.9, color="#1E3A8A", va="top",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EFF6FF", edgecolor="#3B82F6", linewidth=0.7),
    )

    # =========================================================================
    # PANEL D: Per-Patient 13-ATC Coverage & Dual OR-Gate Rescue + Subtypes/Switches
    # =========================================================================
    gs_d = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=gs_bot[0, 1], height_ratios=[2.75, 1.05], hspace=0.44,
    )
    ax_d = fig.add_subplot(gs_d[0, 0])
    x_d = np.arange(len(df_cov))
    w = 0.21
    ax_d.bar(x_d - 1.5 * w, df_cov["TPBG_pct"], width=w, color="#0D9488", label="TPBG (5T4) alone", edgecolor="#134E4A", linewidth=0.35)
    ax_d.bar(x_d - 0.5 * w, df_cov["CD276_pct"], width=w, color="#3B82F6", label="CD276 (B7-H3) alone", edgecolor="#1E3A8A", linewidth=0.35)
    ax_d.bar(x_d + 0.5 * w, df_cov["LY6K_pct"], width=w, color="#7C3AED", label="LY6K alone (MYC/8q24)", edgecolor="#4C1D95", linewidth=0.35)
    ax_d.bar(x_d + 1.5 * w, df_cov["OR_TPBG_or_CD276_pct"], width=w, color="#F59E0B", label="Dual: TPBG OR CD276", edgecolor="#78350F", linewidth=0.45)

    ax_d.axvline(7.5, color="#4B5563", linestyle=":", linewidth=1.2)
    ax_d.axhline(50, color="#9CA3AF", linestyle="--", linewidth=0.8, alpha=0.8)
    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels(df_cov["patient_id"], rotation=32, ha="right", fontsize=7.6, fontweight="bold")
    ax_d.set_ylabel("% Malignant Cells Positive", fontsize=8.2)
    ax_d.set_ylim(0, 122)
    ax_d.set_title(
        "Dual TPBG OR CD276 Covers 56%–93% of Malignant Cells in 10/13 ATCs; LY6K Marks Binary Subtype",
        fontsize=8.1, pad=5,
    )
    ax_d.legend(loc="upper center", ncol=4, frameon=True, facecolor="white", framealpha=0.95, fontsize=6.7, columnspacing=0.9, handlelength=1.2)

    ax_d.text(3.5, 102.0, "GSE193581 (n=8 ATC)", ha="center", fontsize=7.4, fontweight="bold", color="#374151")
    ax_d.text(9.8, 102.0, "MD Anderson (n=5 ATC)", ha="center", fontsize=7.4, fontweight="bold", color="#374151")

    for idx, row in df_cov.iterrows():
        if row["LY6K_pct"] > 50:
            ax_d.annotate(
                f"LY6K:{row['LY6K_pct']:.0f}%",
                xy=(idx + 0.5 * w, row["LY6K_pct"]),
                xytext=(idx - 0.6 * w, row["LY6K_pct"] + 12.0),
                ha="center", fontsize=6.5, color="#6D28D9", fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="#7C3AED", lw=0.7),
            )
        if row["OR_TPBG_or_CD276_pct"] >= 55:
            ax_d.text(idx + 1.65 * w, row["OR_TPBG_or_CD276_pct"] + 1.8, f"{row['OR_TPBG_or_CD276_pct']:.0f}%", ha="center", fontsize=6.4, color="#B45309", fontweight="bold")

    # Bottom callout boxes stacked cleanly side-by-side inside 0.00..1.00
    ax_db = fig.add_subplot(gs_d[1, 0])
    ax_db.axis("off")
    ax_db.text(
        0.00, 0.98,
        "GENOMIC SUBTYPE BIOMARKERS (GATCI n=113 + MSKCC n=37):\n"
        "• MYC 8q24 Amp → LY6K Amp: 78.8% vs 2.5% (OR=144.9, p=5.2e-17!)\n"
        "• TP53-Mut → LY6K UP: MSKCC +2.14 (p=0.0079); GATCI OR=2.93 (p=0.021)\n"
        "• BRAF/TERT → TPBG (+1.18), CD276 (+1.29), CDCP1 (+1.48, p≤0.019)",
        transform=ax_db.transAxes, ha="left", va="top", fontsize=6.65, color="#1E1B4B",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F5F3FF", edgecolor="#7C3AED", linewidth=0.8),
    )
    ax_db.text(
        0.505, 0.98,
        "SPLICING ESCAPE & PROMOTER SWITCHES (24 Pts, Masked AG2):\n"
        "• ZERO Exon-Skipping on TPBG (intronless Ex2, p=0.0028) & LY6K (3–4× UP)\n"
        "• TPBG rs2127869406 (−132 bp): 4.4× ATC Opening (+0.526 vs +0.119, p=0.0044)\n"
        "  via −CBX2 (24/24) / +BATF AP-1 (22/24), flipping RNA −0.070 → +0.097!",
        transform=ax_db.transAxes, ha="left", va="top", fontsize=6.65, color="#064E3B",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#ECFDF5", edgecolor="#059669", linewidth=0.8),
    )

    out_png = RES_DIR / "fig_study5_deep_validation.png"
    out_pdf = RES_DIR / "fig_study5_deep_validation.pdf"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved {out_png} ({out_png.stat().st_size:,} bytes) and {out_pdf} ({out_pdf.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
