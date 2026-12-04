#!/usr/bin/env python3
"""EXPLORATORY ($0 CPU-only): Generate publication-quality multi-panel figures (300 DPI PNG + vector PDF)
summarising the full experimental chain:
  - Fig 1: Thyroid 142-drug primary null (per-line rho + B1 baseline) + RDKit Tanimoto stability vs viability paradox
  - Fig 2: PRE-REGISTRATION III A549 input-shift M1 across G/T/M/D + bulk vs single-cell MT/ribosomal shift mechanism
  - Fig 3: 45-line x 39-drug Tahoe-100M x GDSC2 viability ceiling (frozen S1, dose-matching, CV decoders, thyroid transfer)

Strictly labelled EXPLORATORY; touches ZERO frozen files.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "results/EXPLORATORY_figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.12,
})

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_YELLOW = "#E69F00"
C_GREY = "#6E7781"
C_DARK = "#24292F"


def make_fig1() -> None:
    per_line = pd.read_csv(ROOT / "results/step4_full142/step4_results_per_line.csv")
    tan_df = pd.read_csv(ROOT / "results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_thyroid142_tanimoto_diagnostics.csv")
    mech = json.loads((ROOT / "results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_mechanistic_summary.json").read_text())

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: Per-line Spearman(S1, AUC) with 95% CI vs B1 baseline
    ax = axes[0]
    pl = per_line.sort_values("spearman_S1_AUC", ascending=True).reset_index(drop=True)
    y = np.arange(len(pl))
    colors = [C_BLUE if r < 0 else C_ORANGE for r in pl["spearman_S1_AUC"]]
    ax.axvline(0.0, color=C_DARK, lw=0.9, ls="--", alpha=0.7)
    ax.axvline(-0.013, color=C_BLUE, lw=1.4, ls=":", label="Mean T = −0.013 (p = 0.399)")
    ax.axvline(float(pl["spearman_B1_AUC"].mean()), color=C_GREY, lw=1.6, ls="-.", label=f"Mean B1 baseline = +{pl['spearman_B1_AUC'].mean():.2f}")

    # Plot S1 error bars
    xerr_lo = pl["spearman_S1_AUC"] - pl["ci95_lo"]
    xerr_hi = pl["ci95_hi"] - pl["spearman_S1_AUC"]
    ax.errorbar(
        pl["spearman_S1_AUC"], y, xerr=[xerr_lo, xerr_hi],
        fmt="o", color=C_DARK, ecolor=C_GREY, elinewidth=1.2, capsize=2.5, ms=5.5, zorder=3
    )
    for yi, r, c in zip(y, pl["spearman_S1_AUC"], colors):
        ax.scatter([r], [yi], color=c, s=36, zorder=4)
    # Also plot B1 per line as hollow grey diamonds
    ax.scatter(pl["spearman_B1_AUC"], y, marker="D", facecolors="none", edgecolors=C_GREY, s=30, lw=1.2, zorder=3, label="B1 per line (non-thyroid mean AUC)")

    ax.set_yticks(y)
    ax.set_yticklabels(pl["cell_line"])
    ax.set_xlim(-0.42, 0.96)
    ax.set_xlabel("Spearman ρ vs measured GDSC2 AUC (142 drugs)")
    ax.set_title("A. Thyroid primary test (S1) vs potency baseline (B1)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 0.02), frameon=True, framealpha=0.94, fontsize=7.6)
    ax.text(-0.40, 12.15, "← expected (S1)", fontsize=8, color=C_BLUE, ha="left")
    ax.text(0.03, 12.15, "wrong sign →", fontsize=8, color=C_ORANGE, ha="left")

    # Panel B: RDKit ECFP4 Tanimoto to Tahoe vs repeat stability + stratified viability rho inset
    ax2 = axes[1]
    bins_order = ["structurally_novel (<0.40)", "moderate_analog (0.40-0.85)", "exact_or_near (>=0.85)"]
    bin_labels = ["Novel vs Tahoe\n(<0.40, n=91)", "Moderate analog\n(0.40–0.85, n=22)", "Tahoe exact/near\n(≥0.85, n=29)"]
    strat = mech["chemical_tanimoto"]["stratified_by_tanimoto"]["tan_tahoe_bin"]
    x = np.arange(3)
    w = 0.35
    jacc = [strat[b]["mean_rep_jaccard"] for b in bins_order]
    rhos = [strat[b]["mean_per_line_rho"] for b in bins_order]

    b1 = ax2.bar(x - w / 2, jacc, width=w, color=C_TEAL, alpha=0.88, label="Repeat top-100 Jaccard (higher = more reproducible)")
    b2 = ax2.bar(x + w / 2, rhos, width=w, color=[C_BLUE if r < 0 else C_ORANGE for r in rhos], alpha=0.88, label="Mean per-line ρ(S1, AUC) (expected < 0)")
    ax2.axhline(0.0, color=C_DARK, lw=0.9)
    for bar, val in zip(b1, jacc):
        ax2.text(bar.get_x() + bar.get_width() / 2, val + 0.012, f"{val:.2f}", ha="center", va="bottom", fontsize=8, color=C_DARK)
    for bar, val in zip(b2, rhos):
        va = "bottom" if val >= 0 else "top"
        off = 0.012 if val >= 0 else -0.014
        ax2.text(bar.get_x() + bar.get_width() / 2, val + off, f"{val:+.3f}", ha="center", va=va, fontsize=8, fontweight="bold",
                 color=C_ORANGE if val > 0 else C_BLUE)

    ax2.set_xticks(x)
    ax2.set_xticklabels(bin_labels)
    ax2.set_ylim(-0.28, 0.45)
    ax2.set_ylabel("Score / correlation")
    ax2.set_title("B. Chemical recognition vs viability paradox (EXPLORATORY)")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.8)
    ax2.text(
        0.02, 0.03,
        "Across 142 drugs vs Tahoe ECFP4 Tanimoto:\n"
        "• Repeat Jaccard ρ = +0.362 (p = 9.8×10⁻⁶)\n"
        "• S1 repeat SD ρ = −0.281 (p = 6.9×10⁻⁴)",
        transform=ax2.transAxes, ha="left", va="bottom", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F6F8FA", edgecolor="#D0D7DE")
    )

    fig.suptitle("Thyroid 142-Drug Null & Chemical-Space Stability Diagnostic", fontsize=11.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_thyroid142_primary_and_tanimoto.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_thyroid142_primary_and_tanimoto.pdf")
    plt.close(fig)


def make_fig2() -> None:
    pd_a549 = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_drug_metrics.csv")
    mech = json.loads((ROOT / "results/EXPLORATORY_mechanistic_diagnostics/EXPLORATORY_mechanistic_summary.json").read_text())

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), gridspec_kw={"width_ratios": [1.05, 1.1]})

    # Panel A: PRE-REGISTRATION III M1 across G, T, M, D (24 drugs)
    ax = axes[0]
    arms = ["G_M1", "T_M1", "M_M1", "D_M1"]
    labels = ["Baseline G\n(mean_delta)", "Arm T\n(10 Tahoe)", "Arm M\n(100-ctrl mean)", "Arm D\n(DepMap bulk)"]
    cols = [C_GREY, C_TEAL, C_BLUE, C_ORANGE]
    xpos = np.arange(4)

    # Paired light lines per drug
    for _, r in pd_a549.iterrows():
        ax.plot(xpos, [r[a] for a in arms], color="#C8D1D9", lw=0.75, alpha=0.65, zorder=1)
    # Jittered scatter + mean bar/marker
    rng = np.random.default_rng(42)
    for i, (a, c) in enumerate(zip(arms, cols)):
        vals = pd_a549[a].to_numpy(float)
        jit = rng.uniform(-0.08, 0.08, size=len(vals))
        ax.scatter(np.full(len(vals), i) + jit, vals, color=c, alpha=0.55, s=22, zorder=2)
        m = float(np.mean(vals))
        ax.hlines(m, i - 0.24, i + 0.24, color=C_DARK, lw=2.4, zorder=4)
        y_lbl = m + 0.045 if i == 0 else 1.045
        ax.text(i, y_lbl, f"mean {m:.3f}",
                ha="center", va="center", fontsize=8.1, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=c, lw=1.0), zorder=5)

    ax.axhline(0.50, color=C_DARK, ls=":", lw=0.9, alpha=0.6, label="Random base rate (0.50)")
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels)
    ax.set_ylim(0.38, 1.10)
    ax.set_ylabel("Directional agreement M1 (24 A549 5 µM drugs)")
    ax.set_title("A. PRE-REGISTRATION III: Bulk input-shift test (A549)")
    ax.text(
        0.03, 0.04,
        "V (T − G): Δ = +0.240, p = 0.0001 (PASS)\n"
        "C1 (M − D): Δ₁ = +0.0195 (med +0.007), Holm p = 0.039\n"
        "  → below <0.020 negligible threshold; D still 91.6%\n"
        "C2 (T − M): Δ₂ = −0.0032, Holm p = 0.886 (null)",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F6F8FA", edgecolor="#D0D7DE")
    )

    # Panel B: Bulk length-normalization shift (Source top-100 MT+Ribo vs Output Ribo UP/DOWN flip)
    ax2 = axes[1]
    sp = mech["source_profiles"]
    oc = mech["output_composition_and_c1_drivers"]
    groups = ["Tahoe\nArm T", "Tahoe\nArm M", "DepMap\nA549 (D)", "DepMap\nThyroid (13)"]
    src_ribo = [
        sp["tahoe_100_controls_A549"]["ribo_in_top100_mean"],
        sp["a549_arm_M"]["ribo_in_top100"],
        sp["a549_arm_D_depmap"]["ribo_in_top100"],
        sp["thyroid_13_depmap_summary"]["ribo_in_top100_mean"],
    ]
    src_mt = [
        sp["tahoe_100_controls_A549"]["mt_in_top100_mean"],
        sp["a549_arm_M"]["mt_in_top100"],
        sp["a549_arm_D_depmap"]["mt_in_top100"],
        sp["thyroid_13_depmap_summary"]["mt_in_top100_mean"],
    ]
    out_ribo_net = [
        oc["a549_by_arm"]["T"]["ribo_up_top100_mean"] - oc["a549_by_arm"]["T"]["ribo_dn_top100_mean"],
        oc["a549_by_arm"]["M"]["ribo_up_top100_mean"] - oc["a549_by_arm"]["M"]["ribo_dn_top100_mean"],
        oc["a549_by_arm"]["D"]["ribo_up_top100_mean"] - oc["a549_by_arm"]["D"]["ribo_dn_top100_mean"],
        oc["thyroid_full142"]["ribo_up_top100_mean"] - oc["thyroid_full142"]["ribo_dn_top100_mean"],
    ]
    trunc = [
        100 * oc["a549_by_arm"]["T"]["trunc_rate"],
        100 * oc["a549_by_arm"]["M"]["trunc_rate"],
        100 * oc["a549_by_arm"]["D"]["trunc_rate"],
        100 * oc["thyroid_full142"]["trunc_rate"],
    ]

    x2 = np.arange(4)
    w = 0.34
    ax2.bar(x2 - w / 2, src_ribo, width=w, color=C_BLUE, alpha=0.85, label="Input Source top-100: Ribosomal (RPL*/RPS*)")
    ax2.bar(x2 - w / 2, src_mt, width=w, bottom=src_ribo, color=C_YELLOW, alpha=0.90, label="Input Source top-100: Mitochondrial (MT-*)")
    ax2_r = ax2.twinx()
    ax2_r.spines["top"].set_visible(False)
    ax2_r.axhline(0, color=C_ORANGE, ls="--", lw=0.9, alpha=0.6)
    ax2_r.plot(x2 + w / 2, out_ribo_net, marker="s", color=C_ORANGE, lw=2.0, ms=6.5, label="Output top-100 net Ribosomal (UP − DOWN)")
    for xi, val, tr in zip(x2, out_ribo_net, trunc):
        ax2_r.text(xi + w / 2, val + (0.9 if val >= 0 else -1.4), f"{val:+.1f}", ha="center", fontsize=8, fontweight="bold", color=C_ORANGE)
        ax2.text(xi - w / 2, src_ribo[xi] + src_mt[xi] + 1.5, f"trunc\n{tr:.0f}%", ha="center", va="bottom", fontsize=7.3, color=C_GREY)

    ax2.set_xticks(x2)
    ax2.set_xticklabels(groups)
    ax2.set_ylim(0, 82)
    ax2_r.set_ylim(-14, 15)
    ax2.set_ylabel("Genes in top-100 Source: prompt (count)")
    ax2_r.set_ylabel("Output net Ribosomal (UP − DOWN in top-100)", color=C_ORANGE)
    ax2.set_title("B. Assay-shift mechanism: TPM length-norm → ribo/MT flip")
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, framealpha=0.92, fontsize=7.5)

    fig.suptitle("Input-Shift Evaluation & Bulk-vs-Single-Cell Assay Shift Mechanism (EXPLORATORY)", fontsize=11.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_a549_input_shift_and_mt_ribo.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_a549_input_shift_and_mt_ribo.pdf")
    plt.close(fig)


def make_fig3() -> None:
    sum_path = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_ceiling_summary.json"
    if not sum_path.exists():
        print("Skipping Fig 3: tahoe_gdsc2_ceiling_summary.json not generated yet.")
        return
    s = json.loads(sum_path.read_text())
    p1_5 = s["part1_multiline_frozen_S1_and_pathways_5uM"]
    p1_dm = s["part1_multiline_frozen_S1_and_pathways_dose_matched"]
    p2 = s["part2_learned_decoder_cv_ceiling"]
    p3 = s["part3_zero_shot_transfer_thyroid142"]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9), gridspec_kw={"width_ratios": [1.08, 1.18, 1.05]})

    # Panel A: Real Tahoe-100M x GDSC2 (45 lines x 39 drugs): Frozen S1 & perturbation magnitude vs B1
    ax = axes[0]
    items_a = [
        ("MeasSig S1 (5 µM)", -p1_5["MeasSig_S1"]["mean_per_line_rho"], p1_5["MeasSig_S1"]["boot95_lo"], p1_5["MeasSig_S1"]["boot95_hi"], True),
        ("MeasSig S1 (dose-matched)", -p1_dm["MeasSig_S1"]["mean_per_line_rho"], p1_dm["MeasSig_S1"]["boot95_lo"], p1_dm["MeasSig_S1"]["boot95_hi"], True),
        ("MeasAll S1 (5 µM)", -p1_5["MeasAll_S1"]["mean_per_line_rho"], p1_5["MeasAll_S1"]["boot95_lo"], p1_5["MeasAll_S1"]["boot95_hi"], True),
        ("ContLFC S1 (5 µM)", -p1_5["ContLFC_S1"]["mean_per_line_rho"], p1_5["ContLFC_S1"]["boot95_lo"], p1_5["ContLFC_S1"]["boot95_hi"], True),
        ("ContLFC S1 (dose-matched)", -p1_dm["ContLFC_S1"]["mean_per_line_rho"], p1_dm["ContLFC_S1"]["boot95_lo"], p1_dm["ContLFC_S1"]["boot95_hi"], True),
        ("n_sig_DE count (5 µM)", -p1_5["n_sig_de"]["mean_per_line_rho"], p1_5["n_sig_de"]["boot95_lo"], p1_5["n_sig_de"]["boot95_hi"], True),
        ("n_sig_DE (dose-matched)", -p1_dm["n_sig_de"]["mean_per_line_rho"], p1_dm["n_sig_de"]["boot95_lo"], p1_dm["n_sig_de"]["boot95_hi"], True),
        ("Baseline B1 (non-target AUC)", p1_5["B1_mean_AUC_excl_line"]["mean_per_line_rho"], p1_5["B1_mean_AUC_excl_line"]["boot95_lo"], p1_5["B1_mean_AUC_excl_line"]["boot95_hi"], False),
    ]
    # Plot ALIGNED direction (+ = predicts sensitivity in expected direction)
    y_a = np.arange(len(items_a))
    vals_a = [it[1] for it in items_a]
    lo_a = [(-it[3] if it[4] else it[2]) for it in items_a]
    hi_a = [(-it[2] if it[4] else it[3]) for it in items_a]
    cols_a = [C_GREY if "B1" in it[0] else (C_BLUE if v > 0 else C_ORANGE) for it, v in zip(items_a, vals_a)]

    ax.axvline(0.0, color=C_DARK, lw=0.9, ls="--")
    ax.barh(y_a, vals_a, color=cols_a, alpha=0.82, height=0.62)
    ax.errorbar(vals_a, y_a, xerr=[np.array(vals_a) - np.array(lo_a), np.array(hi_a) - np.array(vals_a)],
                fmt="none", ecolor=C_DARK, elinewidth=1.2, capsize=2.5)
    for yi, v, lo, hi in zip(y_a, vals_a, lo_a, hi_a):
        if v >= 0:
            ax.text(max(v, hi) + 0.03, yi, f"{v:+.2f}", va="center", ha="left", fontsize=7.8, fontweight="bold")
        else:
            ax.text(min(v, lo) - 0.03, yi, f"{v:+.2f}", va="center", ha="right", fontsize=7.8, fontweight="bold")
    ax.set_yticks(y_a)
    ax.set_yticklabels([it[0] for it in items_a])
    ax.invert_yaxis()
    ax.set_xlim(-0.36, 1.02)
    ax.set_xlabel("Aligned per-line ρ (higher = better sensitivity ranking)")
    ax.set_title(f"A. Real Tahoe DE ({s['cohort_5uM']['n_lines']} lines × {s['cohort_5uM']['n_drugs']} drugs)")

    # Panel B: Learned CV viability ceiling (Raw per-line rho vs Partial | B1 vs Within-drug median rho)
    ax2 = axes[1]
    cv_keys = [
        ("Full LFC\nLOLO (unseen line)", "5uM_FullLFC_to_AUC_LOLO"),
        ("Top-100 list\nLOLO (unseen line)", "5uM_TopKAll_to_AUC_LOLO"),
        ("Full LFC\nLDO (unseen drug)", "5uM_FullLFC_to_AUC_LDO"),
        ("Top-100 list\nLDO (unseen drug)", "5uM_TopKAll_to_AUC_LDO"),
        ("Full LFC\n2D (unseen both)", "5uM_FullLFC_to_AUC_2D_UnseenLineAndDrug"),
        ("Top-100 list\n2D (unseen both)", "5uM_TopKAll_to_AUC_2D_UnseenLineAndDrug"),
    ]
    y_b = np.arange(len(cv_keys))
    h = 0.25
    r_raw = [p2[k]["mean_per_line_rho"] for _, k in cv_keys]
    r_part = [p2[k]["mean_per_line_partial_rho_given_B1"] for _, k in cv_keys]
    r_wd = [p2[k]["within_drug_median_rho"] for _, k in cv_keys]

    ax2.axvline(0.0, color=C_DARK, lw=0.9, ls="--")
    ax2.barh(y_b - h, r_raw, height=h, color=C_BLUE, alpha=0.88, label="Mean per-line ρ(pred, AUC)")
    ax2.barh(y_b, r_part, height=h, color=C_TEAL, alpha=0.88, label="Partial ρ(pred, AUC | B1)")
    ax2.barh(y_b + h, r_wd, height=h, color=C_PURPLE, alpha=0.88, label="Within-drug median ρ (across lines)")
    for yi, v1, v2, v3 in zip(y_b, r_raw, r_part, r_wd):
        ax2.text(v1 + (0.02 if v1 >= 0 else -0.02), yi - h, f"{v1:+.2f}", va="center", ha="left" if v1 >= 0 else "right", fontsize=7.4, color=C_BLUE, fontweight="bold")
        ax2.text(v2 + (0.02 if v2 >= 0 else -0.02), yi, f"{v2:+.2f}", va="center", ha="left" if v2 >= 0 else "right", fontsize=7.2, color=C_TEAL)
        if abs(v3) >= 0.05:
            ax2.text(v3 + (0.02 if v3 >= 0 else -0.02), yi + h, f"{v3:+.2f}", va="center", ha="left" if v3 >= 0 else "right", fontsize=7.2, color=C_PURPLE)
    ax2.set_yticks(y_b)
    ax2.set_yticklabels([lbl for lbl, _ in cv_keys])
    ax2.invert_yaxis()
    ax2.set_xlim(-0.28, 0.96)
    ax2.set_xlabel("Out-of-fold Spearman ρ (real Tahoe 5 µM → GDSC2 AUC)")
    ax2.set_title("B. Learned Ridge viability ceiling (nested CV)")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.3)

    # Panel C: Zero-shot transfer of Tahoe-trained Top-100 decoder to CellGemma Thyroid (142 drugs)
    ax3 = axes[2]
    tr_items = [
        ("Tahoe-overlap drugs\n(n=29, seen in decoder)", p3["tahoe_overlap_drugs_pred_AUC"]),
        ("All 142 thyroid drugs\n(pred AUC)", p3["all_142_drugs_pred_AUC"]),
        ("Strictly unseen drugs\n(n=113, zero overlap)", p3["strictly_unseen_drugs_pred_AUC"]),
        ("All 142 thyroid drugs\n(pred AUC − B1 resid)", p3["all_142_drugs_pred_ResidB1"]),
        ("B1 potency baseline\n(non-thyroid mean)", p3["B1_baseline_on_same_142"]),
    ]
    y_c = np.arange(len(tr_items))
    v_raw = [it[1]["mean_per_line_rho"] for it in tr_items]
    v_part = [it[1]["mean_per_line_partial_rho_given_B1"] if "B1 potency" not in it[0] else 0.0 for it in tr_items]

    ax3.axvline(0.0, color=C_DARK, lw=0.9, ls="--")
    ax3.barh(y_c - 0.16, v_raw, height=0.30, color=[C_GREY if "B1 potency" in it[0] else C_BLUE for it in tr_items], alpha=0.88, label="Mean per-line ρ")
    ax3.barh(y_c[:-1] + 0.16, v_part[:-1], height=0.30, color=C_TEAL, alpha=0.88, label="Partial ρ | B1")
    for yi, vr in zip(y_c, v_raw):
        ax3.text(vr + (0.025 if vr >= 0 else -0.025), yi - 0.16, f"{vr:+.2f}", va="center", ha="left" if vr >= 0 else "right", fontsize=7.8, fontweight="bold")
    for yi, vp in zip(y_c[:-1], v_part[:-1]):
        ax3.text(vp + (0.025 if vp >= 0 else -0.025), yi + 0.16, f"{vp:+.2f}", va="center", ha="left" if vp >= 0 else "right", fontsize=7.4, color=C_TEAL)

    ax3.set_yticks(y_c)
    ax3.set_yticklabels([it[0] for it in tr_items])
    ax3.invert_yaxis()
    ax3.set_xlim(-0.26, 0.98)
    ax3.set_xlabel("Spearman ρ on 13 thyroid lines (CellGemma outputs)")
    ax3.set_title("C. Zero-shot transfer to Thyroid CellGemma")
    ax3.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.94, fontsize=7.5)

    fig.suptitle("Multi-Line Tahoe-100M × GDSC2 Viability Ceiling & Learned Decoder Transfer (EXPLORATORY)", fontsize=11.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_tahoe45_gdsc2_viability_ceiling.png", dpi=300)
    fig.savefig(FIG_DIR / "fig3_tahoe45_gdsc2_viability_ceiling.pdf")
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated figures in", FIG_DIR)


if __name__ == "__main__":
    main()
