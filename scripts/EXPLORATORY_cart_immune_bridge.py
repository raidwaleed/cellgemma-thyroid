#!/usr/bin/env python3
"""
EXPLORATORY EXPERIMENT #1: CAR-T Surfaceome (GPNMB, ICAM1), MHC-I Antigen
Presentation (HLA-A, B2M), and Thyroid Redifferentiation (SLC5A5, TSHR, TG)
Across CellGemma (142 drugs x 13 thyroid lines) x Real 45-Line Tahoe-100M x
AlphaGenome 2 Zero-Shot Promoter Chromatin (+ Masked-Gene Ablation Control).

STRICTLY EXPLORATORY ($0.00 CPU-only; zero frozen files touched; zero ML models
trained on AlphaGenome outputs; non-commercial research only).

Inspired by Google DeepMind's Dec 1, 2026 CellGemma thyroid CAR-T validation
(GPNMB upregulation to sensitize resistant thyroid cancer cells to CAR-T), this
script connects all three layers:
  Layer 1: Full 142-drug x 13-thyroid-line CellGemma screen (5,733 generations
           already on disk) for 8 immunotherapy & thyroid differentiation targets.
  Layer 2: Cross-validation against real measured 45-line Tahoe-100M single-cell
           DE log2FC across all 29 overlapping drugs (with Pol-II shutdown check).
  Layer 3: AlphaGenome 2 (v2.1.0) predict_interval on 4 immunotherapy loci
           (GPNMB, HLA-A, B2M, ICAM1) conditioned on real Tahoe-100M plate3
           raw-UMI cells (LOX-IMVI & A549 x DMSO_w1, DMSO_w2, Trametinib,
           Dabrafenib, Palbociclib) BOTH unmasked AND with a strict
           MASKED-GENE ABLATION (zeroing all 4 target genes in adata.X prior
           to conditioning so zero target-gene input leakage is possible!).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import pearsonr, spearmanr

from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, dna_output

# Reuse verified loaders/helpers from Gate-0 script
import sys
REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_alphagenome2_gate0 import (
    DEFAULT_CACHE_DIR,
    api_call_with_retry,
    compute_empirical_plate3_pseudobulk,
    load_tahoe_metadata_and_shards,
    subsample_adata,
)

OUT_DIR = Path("results/EXPLORATORY_cart_immune_bridge")
TAHOE_NPZ = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/tahoe_gdsc2_cache/tahoe_gdsc2_matrices.npz"
)

PANEL_GENES = [
    {"gene": "GPNMB",  "group": "CAR_T_antigen",   "ensembl_id": "ENSG00000136235", "chrom": "chr7",  "start": 23235967,  "end": 23275111,  "strand": "+", "tss": 23235967},
    {"gene": "ICAM1",  "group": "CAR_T_antigen",   "ensembl_id": "ENSG00000090339", "chrom": "chr19", "start": 10271093,  "end": 10286617,  "strand": "+", "tss": 10271093},
    {"gene": "CD274",  "group": "Checkpoint",      "ensembl_id": "ENSG00000120217", "chrom": "chr9",  "start": 5450503,   "end": 5470566,   "strand": "+", "tss": 5450503},
    {"gene": "HLA-A",  "group": "MHC_I_antigen",   "ensembl_id": "ENSG00000206503", "chrom": "chr6",  "start": 29941260,  "end": 29949606,  "strand": "+", "tss": 29941260},
    {"gene": "B2M",    "group": "MHC_I_antigen",   "ensembl_id": "ENSG00000166710", "chrom": "chr15", "start": 44711253,  "end": 44718851,  "strand": "+", "tss": 44711253},
    {"gene": "SLC5A5", "group": "Thyroid_rediff",  "ensembl_id": "ENSG00000105641", "chrom": "chr19", "start": 17871939,  "end": 17895174,  "strand": "+", "tss": 17871939},
    {"gene": "TSHR",   "group": "Thyroid_rediff",  "ensembl_id": "ENSG00000165409", "chrom": "chr14", "start": 80954989,  "end": 81146306,  "strand": "+", "tss": 80954989},
    {"gene": "TG",     "group": "Thyroid_rediff",  "ensembl_id": "ENSG00000042832", "chrom": "chr8",  "start": 132866953, "end": 133134903, "strand": "+", "tss": 132866953},
]

AG2_LOCI = [g for g in PANEL_GENES if g["gene"] in {"GPNMB", "HLA-A", "B2M", "ICAM1"}]
POL2_SHUTDOWN_DRUGS = {"Epirubicin", "Dinaciclib"}

TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9_.-]+)")


def parse_gene_tokens(raw_text: str) -> tuple[dict[str, int], dict[str, int]]:
    """Returns 1-indexed rank maps for +GENE and -GENE tokens in a CellGemma generation."""
    up_ranks: dict[str, int] = {}
    dn_ranks: dict[str, int] = {}
    u_i = 0
    d_i = 0
    for sign, gene in TOKEN_RE.findall(str(raw_text)):
        if sign == "+":
            u_i += 1
            if gene not in up_ranks:
                up_ranks[gene] = u_i
        else:
            d_i += 1
            if gene not in dn_ranks:
                dn_ranks[gene] = d_i
    return up_ranks, dn_ranks


def run_layer1_thyroid_cellgemma(out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("\n=== LAYER 1: 142 Drugs x 13 Thyroid Lines CellGemma Surfaceome/Immune Screen ===", flush=True)
    dp = pd.read_csv("drug_panel.csv")
    dp["gdsc_drug_id_str"] = dp["gdsc_drug_id"].astype(str)
    meta_cols = ["gdsc_drug_id_str", "drug_name", "gdsc_pathway", "pathway_group", "gdsc_putative_target", "seen_tier", "run_tier"]
    dp_meta = dp[meta_cols].drop_duplicates(subset=["gdsc_drug_id_str"])

    raw_files = [
        "results/tierA_runpod/cellgemma_raw_outputs.csv",
        "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv",
    ]
    dfs = []
    for rf in raw_files:
        d = pd.read_csv(rf, usecols=["cell_line", "drug_id", "drug_name", "rep", "raw_text"])
        dfs.append(d)
    raw = pd.concat(dfs, ignore_index=True)
    raw["drug_id_str"] = raw["drug_id"].astype(str)
    # Exclude DMSO vehicle control rows
    raw = raw[~raw["drug_name"].astype(str).str.upper().str.contains("DMSO")].copy()
    print(f"  Loaded {len(raw)} drug generations across {raw['cell_line'].nunique()} lines x {raw['drug_id_str'].nunique()} drugs.", flush=True)

    # Load thyroid subtype metadata if available
    subtype_map: dict[str, str] = {}
    thy_meta_path = Path("data/processed/thyroid_13_cell_lines.csv")
    if thy_meta_path.exists():
        tm = pd.read_csv(thy_meta_path)
        name_col = [c for c in tm.columns if "name" in c.lower() or "line" in c.lower()][0]
        sub_col = [c for c in tm.columns if "type" in c.lower() or "hist" in c.lower() or "sub" in c.lower()]
        if sub_col:
            subtype_map = dict(zip(tm[name_col].astype(str), tm[sub_col[0]].astype(str)))

    target_set = {g["gene"] for g in PANEL_GENES}
    gen_rows = []
    for cl, did, dname, rep, txt in zip(
        raw["cell_line"].values,
        raw["drug_id_str"].values,
        raw["drug_name"].values,
        raw["rep"].values,
        raw["raw_text"].values,
    ):
        up_r, dn_r = parse_gene_tokens(txt)
        row = {"cell_line": cl, "subtype": subtype_map.get(cl, ""), "gdsc_drug_id_str": did, "drug_name": dname, "rep": rep}
        for g in target_set:
            u = up_r.get(g)
            d = dn_r.get(g)
            row[f"up_{g}"] = 1 if u is not None else 0
            row[f"dn_{g}"] = 1 if d is not None else 0
            row[f"rank_up_{g}"] = float(u) if u is not None else np.nan
        gen_rows.append(row)
    gen_df = pd.DataFrame(gen_rows)

    # Aggregate per (drug, gene)
    agg_rows = []
    for (did, dname), grp in gen_df.groupby(["gdsc_drug_id_str", "drug_name"]):
        n_gen = len(grp)
        for ginfo in PANEL_GENES:
            g = ginfo["gene"]
            n_up = int(grp[f"up_{g}"].sum())
            n_dn = int(grp[f"dn_{g}"].sum())
            # Lines with majority of repeats predicting +GENE
            by_line = grp.groupby("cell_line")[f"up_{g}"].mean()
            n_lines_up = int((by_line >= 0.5).sum())
            n_lines_any = int((by_line > 0).sum())
            mean_rank = float(grp[f"rank_up_{g}"].mean()) if n_up > 0 else np.nan
            agg_rows.append(
                {
                    "gdsc_drug_id_str": did,
                    "drug_name": dname,
                    "gene": g,
                    "gene_group": ginfo["group"],
                    "n_gens": n_gen,
                    "n_up": n_up,
                    "n_down": n_dn,
                    "up_rate": n_up / n_gen,
                    "down_rate": n_dn / n_gen,
                    "net_rate": (n_up - n_dn) / n_gen,
                    "n_lines_majority_up": n_lines_up,
                    "n_lines_any_up": n_lines_any,
                    "mean_up_rank": mean_rank,
                }
            )
    drug_gene_df = pd.DataFrame(agg_rows).merge(dp_meta.drop(columns=["drug_name"]), on="gdsc_drug_id_str", how="left")
    drug_gene_df.to_csv(out_dir / "EXPLORATORY_thyroid142_cart_immune_rates.csv", index=False)

    # Per-line breakdown for top composite CAR-T/MHC-I drugs (Palbociclib, Foretinib, Gemcitabine, Trametinib, Dabrafenib)
    spotlight_drugs = ["Palbociclib", "Foretinib", "Gemcitabine", "Trametinib", "Dabrafenib", "Dactolisib", "SCH772984"]
    sub_gen = gen_df[gen_df["drug_name"].isin(spotlight_drugs)]
    per_line_rows = []
    for (dname, cl, sub), grp in sub_gen.groupby(["drug_name", "cell_line", "subtype"]):
        rec = {"drug_name": dname, "cell_line": cl, "subtype": sub, "n_reps": len(grp)}
        for ginfo in PANEL_GENES:
            g = ginfo["gene"]
            rec[f"up_{g}"] = int(grp[f"up_{g}"].sum())
            rec[f"dn_{g}"] = int(grp[f"dn_{g}"].sum())
        per_line_rows.append(rec)
    per_line_df = pd.DataFrame(per_line_rows)
    per_line_df.to_csv(out_dir / "EXPLORATORY_thyroid_spotlight_per_line.csv", index=False)

    print("  Top 5 drugs per gene in 13 unseen thyroid lines (CellGemma net_rate):", flush=True)
    for ginfo in PANEL_GENES:
        g = ginfo["gene"]
        top5 = drug_gene_df[drug_gene_df["gene"] == g].sort_values(["net_rate", "n_up"], ascending=False).head(5)
        s = "; ".join(f"{r.drug_name} ({r.n_up}/{r.n_gens}, {r.seen_tier})" for _, r in top5.iterrows())
        print(f"    {g:7s}: {s}", flush=True)
    return drug_gene_df, per_line_df


def run_layer2_tahoe45_crossval(drug_gene_df: pd.DataFrame, out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("\n=== LAYER 2: Cross-Validation vs Real 45-Line Tahoe-100M (29 Overlapping Drugs) ===", flush=True)
    npz = np.load(TAHOE_NPZ, allow_pickle=True)
    genes = list(npz["genes"])
    jids = npz["job_id"]
    lfc = npz["lfc"]
    jid_to_row = {int(j): i for i, j in enumerate(jids)}

    m = pd.read_csv("results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_measured_scores.csv")
    m5 = m[m["is_5uM_cohort"] == True].copy()
    m5["gdsc_drug_id_str"] = m5["gdsc_drug_id"].astype(str)

    # Also grab per-drug mean GDSC2 AUC on thyroid for Link-1 vs Link-2 comparison
    thy_gdsc = pd.read_csv("results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_thyroid142_tahoe_decoder_transfer.csv")
    thy_gdsc["gdsc_drug_id_str"] = thy_gdsc["gdsc_drug_id"].astype(str) if "gdsc_drug_id" in thy_gdsc.columns else ""

    trows = []
    for ginfo in PANEL_GENES:
        g = ginfo["gene"]
        if g not in genes:
            continue
        gi = genes.index(g)
        vals = np.array([float(lfc[jid_to_row[int(j)], gi]) for j in m5["job_id"]], dtype=np.float64)
        tmp = m5[["gdsc_drug_id_str", "gdsc_drug_name"]].copy()
        tmp["lfc"] = vals
        for (did, dname), grp in tmp.groupby(["gdsc_drug_id_str", "gdsc_drug_name"]):
            trows.append(
                {
                    "gdsc_drug_id_str": did,
                    "tahoe_gdsc_name": dname,
                    "gene": g,
                    "tahoe45_n_lines": int(len(grp)),
                    "tahoe45_mean_lfc": float(grp["lfc"].mean()),
                    "tahoe45_median_lfc": float(grp["lfc"].median()),
                    "tahoe45_frac_pos": float((grp["lfc"] > 0).mean()),
                }
            )
    tahoe_df = pd.DataFrame(trows)
    merged = drug_gene_df.merge(tahoe_df, on=["gdsc_drug_id_str", "gene"], how="inner")
    merged["is_pol2_shutdown"] = merged["drug_name"].isin(POL2_SHUTDOWN_DRUGS)
    merged.to_csv(out_dir / "EXPLORATORY_thyroid_cellgemma_vs_tahoe45_29drugs.csv", index=False)

    corr_rows = []
    for ginfo in PANEL_GENES:
        g = ginfo["gene"]
        sub = merged[merged["gene"] == g].dropna(subset=["net_rate", "tahoe45_mean_lfc"])
        if len(sub) < 5:
            continue
        rho_all, p_all = spearmanr(sub["net_rate"], sub["tahoe45_mean_lfc"])
        r_all, pr_all = pearsonr(sub["net_rate"], sub["tahoe45_mean_lfc"])
        sub_nopol = sub[~sub["is_pol2_shutdown"]]
        rho_np, p_np = spearmanr(sub_nopol["net_rate"], sub_nopol["tahoe45_mean_lfc"])
        r_np, pr_np = pearsonr(sub_nopol["net_rate"], sub_nopol["tahoe45_mean_lfc"])
        # Top-5 drug overlap
        top5_cg = set(sub.sort_values("net_rate", ascending=False).head(5)["drug_name"])
        top5_th = set(sub.sort_values("tahoe45_mean_lfc", ascending=False).head(5)["drug_name"])
        top5_th_np = set(sub_nopol.sort_values("tahoe45_mean_lfc", ascending=False).head(5)["drug_name"])
        top5_cg_np = set(sub_nopol.sort_values("net_rate", ascending=False).head(5)["drug_name"])

        # Palbociclib specific rank & numbers
        pal = sub[sub["drug_name"] == "Palbociclib"]
        pal_cg = float(pal["net_rate"].iloc[0]) if len(pal) else np.nan
        pal_th = float(pal["tahoe45_mean_lfc"].iloc[0]) if len(pal) else np.nan
        pal_fp = float(pal["tahoe45_frac_pos"].iloc[0]) if len(pal) else np.nan

        corr_rows.append(
            {
                "gene": g,
                "gene_group": ginfo["group"],
                "n_drugs_all": int(len(sub)),
                "spearman_rho_all": float(rho_all),
                "spearman_p_all": float(p_all),
                "pearson_r_all": float(r_all),
                "pearson_p_all": float(pr_all),
                "n_drugs_excl_pol2": int(len(sub_nopol)),
                "spearman_rho_excl_pol2": float(rho_np),
                "spearman_p_excl_pol2": float(p_np),
                "pearson_r_excl_pol2": float(r_np),
                "pearson_p_excl_pol2": float(pr_np),
                "top5_overlap_all": int(len(top5_cg & top5_th)),
                "top5_overlap_excl_pol2": int(len(top5_cg_np & top5_th_np)),
                "top5_shared_excl_pol2": ",".join(sorted(top5_cg_np & top5_th_np)),
                "palbociclib_thyroid_cg_net_rate": pal_cg,
                "palbociclib_tahoe45_mean_lfc": pal_th,
                "palbociclib_tahoe45_frac_pos": pal_fp,
            }
        )
    corr_df = pd.DataFrame(corr_rows)
    corr_df.to_csv(out_dir / "EXPLORATORY_thyroid_vs_tahoe45_gene_correlations.csv", index=False)

    print("  Unseen-Thyroid CellGemma vs Real 45-Line Tahoe-100M (29 drugs):", flush=True)
    cols = ["gene", "spearman_rho_all", "spearman_p_all", "spearman_rho_excl_pol2", "spearman_p_excl_pol2", "palbociclib_thyroid_cg_net_rate", "palbociclib_tahoe45_mean_lfc", "palbociclib_tahoe45_frac_pos"]
    print(corr_df[cols].round(4).to_string(index=False), flush=True)
    return merged, corr_df


def mask_genes_in_adata(adata: ad.AnnData, ensembl_ids_to_zero: set[str]) -> ad.AnnData:
    """Returns a copy of adata with the specified Ensembl gene columns strictly set to 0."""
    a = adata.copy()
    mask_cols = np.array([eid in ensembl_ids_to_zero for eid in a.var_names], dtype=bool)
    if sparse.issparse(a.X):
        X = a.X.tocsc(copy=True)
        for col_idx in np.where(mask_cols)[0]:
            X.data[X.indptr[col_idx] : X.indptr[col_idx + 1]] = 0
        X.eliminate_zeros()
        a.X = X.tocsr()
    else:
        X = np.array(a.X, copy=True)
        X[:, mask_cols] = 0
        a.X = X
    return a


def run_layer3_alphagenome2_chromatin_and_masking(
    cache_dir: Path,
    out_dir: Path,
    max_cond_cells: int = 64,
    force: bool = False,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    print("\n=== LAYER 3: AlphaGenome 2 Promoter Chromatin + MASKED-GENE ABLATION (GPNMB, HLA-A, B2M, ICAM1) ===", flush=True)
    raw_csv = out_dir / "EXPLORATORY_ag2_cart_chromatin_raw.csv"
    cmp_csv = out_dir / "EXPLORATORY_ag2_cart_chromatin_vs_measured.csv"

    _, _, tahoe_adatas, _ = load_tahoe_metadata_and_shards(cache_dir)
    emp_genes = [g["gene"] for g in AG2_LOCI]
    emp_df = compute_empirical_plate3_pseudobulk(tahoe_adatas, emp_genes)
    emp_df.to_csv(out_dir / "EXPLORATORY_plate3_cart_empirical_log2fc.csv", index=False)

    mask_ensgs = {g["ensembl_id"] for g in AG2_LOCI}

    if raw_csv.exists() and not force:
        print("  Layer 3 raw CSV already exists; reusing (--force to rerun).", flush=True)
        loci_df = pd.read_csv(raw_csv)
    else:
        api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
        if not api_key:
            raise RuntimeError("ALPHA_GENOME_API_KEY not set")
        client = dna_client.create(api_key)

        cond_specs: list[tuple[str, str, str, str, ad.AnnData]] = []
        for cl in ["LOX-IMVI", "A549"]:
            for cond in ["DMSO_w1", "DMSO_w2", "Trametinib", "Dabrafenib", "Palbociclib"]:
                a_sub = subsample_adata(tahoe_adatas[(cl, cond)], max_cells=max_cond_cells, seed=42)
                cond_specs.append((f"{cl}__{cond}__unmasked", cl, cond, "unmasked", a_sub))
                a_masked = mask_genes_in_adata(a_sub, mask_ensgs)
                # Sanity assert: zero UMI left on all 4 masked genes
                mcols = [i for i, e in enumerate(a_masked.var_names) if e in mask_ensgs]
                assert len(mcols) == 4 and int(a_masked.X[:, mcols].sum()) == 0, "Masking failed!"
                cond_specs.append((f"{cl}__{cond}__masked", cl, cond, "masked", a_masked))

        rows = []
        total_calls = len(cond_specs) * len(AG2_LOCI)
        k = 0
        for locus in AG2_LOCI:
            iv = genome.Interval(locus["chrom"], locus["start"], locus["end"]).resize(dna_client.SEQUENCE_LENGTH_100KB)
            tss_rel = locus["tss"] - iv.start
            prom_lo = max(0, tss_rel - 500)
            prom_hi = min(iv.width, tss_rel + 500)
            gene_lo = max(0, locus["start"] - iv.start)
            gene_hi = min(iv.width, locus["end"] - iv.start)

            for cid, cl, cond, mode, adata in cond_specs:
                k += 1
                print(f"  [L3 {k:02d}/{total_calls}] {locus['gene']:6s} | {cid}", flush=True)
                pred = api_call_with_retry(
                    client.predict_interval,
                    interval=iv,
                    requested_outputs=[
                        dna_output.OutputType.SC_GENE_EXPRESSION_DENOISED,
                        dna_output.OutputType.SC_ATAC,
                        dna_output.OutputType.ATAC,
                        dna_output.OutputType.RNA_SEQ,
                    ],
                    cell_conditioning=adata,
                    cell_condition_name=cid,
                    sleep_after=0.10,
                )
                ged_ad = pred.sc_gene_expression_denoised.to_anndata()
                gmask = ged_ad.obs["gene_name"] == locus["gene"]
                smask = ged_ad.var["strand"] == locus["strand"]
                sc_expr = float(ged_ad.X[gmask.values][:, smask.values].mean()) if (gmask.any() and smask.any()) else float("nan")

                sc_atac_prom = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean())
                atac_prom = float(pred.atac.values[prom_lo:prom_hi, :].mean())

                rna_smask = (pred.rna_seq.metadata["strand"] == locus["strand"]).values
                rna_body = float(pred.rna_seq.values[gene_lo:gene_hi, rna_smask].mean()) if rna_smask.any() else float(pred.rna_seq.values[gene_lo:gene_hi, :].mean())

                rows.append(
                    {
                        "gene": locus["gene"],
                        "gene_group": locus["group"],
                        "condition_id": cid,
                        "cell_line": cl,
                        "condition": cond,
                        "mask_mode": mode,
                        "n_cells": int(adata.n_obs),
                        "ag2_sc_expr_denoised": sc_expr,
                        "ag2_rna_seq_body": rna_body,
                        "ag2_sc_atac_prom_mean": sc_atac_prom,
                        "ag2_atac_prom_mean": atac_prom,
                    }
                )
        loci_df = pd.DataFrame(rows)
        loci_df.to_csv(raw_csv, index=False)

    # Compute log2FC vs same-mode DMSO mean & merge with real plate3 empirical log2FC
    eps = 1e-4
    ref_w1 = loci_df[loci_df["condition"] == "DMSO_w1"].set_index(["cell_line", "gene", "mask_mode"])
    ref_w2 = loci_df[loci_df["condition"] == "DMSO_w2"].set_index(["cell_line", "gene", "mask_mode"])
    cmp_rows = []
    for _, r in loci_df.iterrows():
        key = (r["cell_line"], r["gene"], r["mask_mode"])
        w1 = ref_w1.loc[key]
        w2 = ref_w2.loc[key]
        rec = dict(r)
        for mcol in ["ag2_sc_expr_denoised", "ag2_rna_seq_body", "ag2_sc_atac_prom_mean", "ag2_atac_prom_mean"]:
            vm = 0.5 * (float(w1[mcol]) + float(w2[mcol]))
            rec[f"pred_log2fc_dmean__{mcol}"] = float(np.log2((float(r[mcol]) + eps) / (vm + eps)))
        cmp_rows.append(rec)
    cmp_df = pd.DataFrame(cmp_rows).merge(
        emp_df[["cell_line", "condition", "gene", "cpm", "frac_cells_detected", "log2fc_vs_DMSO_mean"]],
        on=["cell_line", "condition", "gene"],
        how="left",
    )
    cmp_df.to_csv(cmp_csv, index=False)

    # Compute unmasked vs masked correlations against real measured plate3 log2FC (24 drug x line x locus points each!)
    # AND direct correlation between unmasked and masked predictions (proving trans-regulatory invariance!)
    stats: dict[str, Any] = {}
    for mode in ["unmasked", "masked"]:
        sub = cmp_df[(cmp_df["mask_mode"] == mode) & (cmp_df["condition"].isin(["Trametinib", "Dabrafenib", "Palbociclib"]))].dropna(
            subset=["log2fc_vs_DMSO_mean", "pred_log2fc_dmean__ag2_sc_atac_prom_mean"]
        )
        stats[mode] = {}
        for mcol in ["ag2_sc_expr_denoised", "ag2_rna_seq_body", "ag2_sc_atac_prom_mean", "ag2_atac_prom_mean"]:
            x = sub["log2fc_vs_DMSO_mean"].values
            y = sub[f"pred_log2fc_dmean__{mcol}"].values
            pr, pp = pearsonr(x, y)
            sr, sp = spearmanr(x, y)
            stats[mode][mcol] = {"n": int(len(x)), "r": float(pr), "p_r": float(pp), "rho": float(sr), "p_rho": float(sp)}

    # Unmasked vs Masked agreement across the 24 drug perturbations
    u_sub = cmp_df[(cmp_df["mask_mode"] == "unmasked") & (cmp_df["condition"].isin(["Trametinib", "Dabrafenib", "Palbociclib"]))].sort_values(["cell_line", "gene", "condition"])
    m_sub = cmp_df[(cmp_df["mask_mode"] == "masked") & (cmp_df["condition"].isin(["Trametinib", "Dabrafenib", "Palbociclib"]))].sort_values(["cell_line", "gene", "condition"])
    stats["unmasked_vs_masked_consistency"] = {}
    for mcol in ["ag2_sc_expr_denoised", "ag2_sc_atac_prom_mean", "ag2_atac_prom_mean"]:
        col = f"pred_log2fc_dmean__{mcol}"
        pr, pp = pearsonr(u_sub[col].values, m_sub[col].values)
        sr, sp = spearmanr(u_sub[col].values, m_sub[col].values)
        stats["unmasked_vs_masked_consistency"][mcol] = {"r": float(pr), "p_r": float(pp), "rho": float(sr), "p_rho": float(sp)}

    print("  Layer 3 Summary — Predicted vs Measured plate3 log2FC (24 drug x line x locus pairs):", flush=True)
    for mode in ["unmasked", "masked"]:
        print(f"    [{mode.upper()}]", flush=True)
        for mcol, sdict in stats[mode].items():
            print(f"      {mcol:24s}: r={sdict['r']:+.3f} (p={sdict['p_r']:.4g}), rho={sdict['rho']:+.3f} (p={sdict['p_rho']:.4g})", flush=True)
    print("  Unmasked vs Masked-Gene Ablation Consistency (24 drug pairs):", flush=True)
    for mcol, sdict in stats["unmasked_vs_masked_consistency"].items():
        print(f"    {mcol:24s}: r={sdict['r']:+.4f} (p={sdict['p_r']:.3e}), rho={sdict['rho']:+.4f}", flush=True)

    return cmp_df, stats


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Exp #1: CAR-T/Immune Surfaceome Bridge")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--max-cond-cells", type=int, default=64)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    drug_gene_df, _ = run_layer1_thyroid_cellgemma(args.out_dir)
    _, corr_df = run_layer2_tahoe45_crossval(drug_gene_df, args.out_dir)
    _, ag2_stats = run_layer3_alphagenome2_chromatin_and_masking(args.cache_dir, args.out_dir, max_cond_cells=args.max_cond_cells, force=args.force)

    summary = {
        "status": "EXPLORATORY_ONLY",
        "elapsed_seconds": round(time.time() - t0, 1),
        "panel_genes": [g["gene"] for g in PANEL_GENES],
        "ag2_loci_with_masked_ablation": [g["gene"] for g in AG2_LOCI],
        "layer2_gene_correlations": corr_df.to_dict("records"),
        "layer3_ag2_stats": ag2_stats,
    }
    with open(args.out_dir / "EXPLORATORY_cart_immune_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] Experiment #1 finished in {summary['elapsed_seconds']}s -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
