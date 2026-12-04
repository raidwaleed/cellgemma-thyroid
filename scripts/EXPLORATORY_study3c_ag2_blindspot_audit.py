#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3C — MODULE 3 ($0.00 CPU-only):
AlphaGenome 2 Reviewer-#2 Blind-Spot Audit (strictly masked, 0 ML models trained):

  Part A: Complete 8-Compartment CAR-T Surfaceome Epigenetic Safety Atlas
    Adds Myeloid (n=3) and Endothelial (n=3) TME compartments (exact Study #2B
    EXTRA_TME_CONTROLS) to Study #3A's CHIP_HISTONE + METHYLATION + 911 CHIP_TF
    across CD276, PLAUR, GPNMB, ICAM1, and CD44 (strictly masked!).
  Part B: Full Thyroid Differentiation Network Lock (TG, TPO, TSHR promoters)
    Tests whether TG, TPO, and TSHR share PAX8's H3K27ac / H3K27me3 / WGBS /
    CBX2 epigenetic lock across all 31 human states (5 Normal, 6 PTC, 8 ATC,
    5 External MD Anderson ATC, 4 Fibroblasts, 3 T cells; strictly masked!).
  Part C: Honest SLC5A5 (NIS) Genomic Neighborhood Audit (RPL18A TSS overlap!)
    Explicitly dissects chr19:17,854,000-17,875,000 at 128-bp resolution,
    separating RPL18A TSS (-12,071 bp) from clean non-coding upstream elements
    (-16.2 kb & -13.1 kb), canonical intronic hNUE (-9.3 kb), and SLC5A5 TSS.
"""

from __future__ import annotations

import concurrent.futures
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, dna_output

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import (
    EXTERNAL_ATC_FILES,
    EXTRA_TME_CONTROLS,
    load_all_cohorts_and_71k_surfaceome,
    mask_arbitrary_ensgs,
)
from scripts.EXPLORATORY_study3a_ag2_multiomic_epigenetics import (
    _extract_region_multiomic,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import (
    FIBROBLAST_CONTROLS,
    PRIMARY_COHORT,
    api_call_with_retry,
    load_gene_metadata,
)

OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3c_reviewer_proofing"

# All 13 masked genes (Study #3A 9 genes + TG, TPO, TSHR, ICAM1)
MASK13_ENSGS = {
    "ENSG00000125618",  # PAX8
    "ENSG00000178919",  # FOXE1
    "ENSG00000105641",  # SLC5A5
    "ENSG00000166710",  # B2M
    "ENSG00000103855",  # CD276
    "ENSG00000011422",  # PLAUR
    "ENSG00000136235",  # GPNMB
    "ENSG00000026508",  # CD44
    "ENSG00000164362",  # TERT
    "ENSG00000042832",  # TG
    "ENSG00000115705",  # TPO
    "ENSG00000165409",  # TSHR
    "ENSG00000090339",  # ICAM1
}

SURF_LOCI = [
    {"gene": "CD276", "chrom": "chr15", "tss": 73683966, "strand": "+"},
    {"gene": "PLAUR", "chrom": "chr19", "tss": 43670547, "strand": "-"},
    {"gene": "GPNMB", "chrom": "chr7", "tss": 23235967, "strand": "+"},
    {"gene": "ICAM1", "chrom": "chr19", "tss": 10271093, "strand": "+"},
    {"gene": "CD44", "chrom": "chr11", "tss": 35138721, "strand": "+"},
]

TDS_EXTRA_LOCI = [
    {"gene": "TG", "chrom": "chr8", "tss": 132866953, "strand": "+"},
    {"gene": "TPO", "chrom": "chr2", "tss": 1373933, "strand": "+"},
    {"gene": "TSHR", "chrom": "chr14", "tss": 80954989, "strand": "+"},
]

SLC5A5_ELEMENTS = [
    ("SLC5A5_intergenic_-16.2kb", 17855781),
    ("SLC5A5_intergenic_-13.1kb", 17858853),
    ("RPL18A_TSS_overlap_-12.1kb", 17859877),
    ("SLC5A5_canonical_hNUE_-9.3kb", 17862693),
    ("SLC5A5_promoter_0kb", 17871939),
]


def main() -> None:
    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY is not set.")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    _, sym_to_col, ensg_names, sym_names = load_gene_metadata()
    data = load_all_cohorts_and_71k_surfaceome(sym_to_col, ensg_names, sym_names)

    # Build ALL 37 strictly 13-gene-masked states:
    # 5 Normal + 6 PTC + 8 GSE19 ATC + 5 Ext ATC + 4 Fib + 3 T_cell + 3 Myeloid + 3 Endothelial
    states31: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        sc = {"Normal": 0, "PTC": 1, "ATC": 2}[sp["group"]]
        states31.append((pid, sp["group"], sc, mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK13_ENSGS)))
    for eid, _ in EXTERNAL_ATC_FILES:
        states31.append((eid, "Ext_ATC", 3, mask_arbitrary_ensgs(data["ext_cond_raw_adatas"][eid], MASK13_ENSGS)))
    for sp in FIBROBLAST_CONTROLS:
        pid = sp["patient_id"]
        states31.append((pid, "Fibroblast", -1, mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK13_ENSGS)))
    for sp in EXTRA_TME_CONTROLS:
        if sp["group"] == "T_cell":
            pid = sp["patient_id"]
            states31.append((pid, "T_cell", -2, mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK13_ENSGS)))

    extra_myel_endo: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in EXTRA_TME_CONTROLS:
        if sp["group"] in ("Myeloid", "Endothelial"):
            pid = sp["patient_id"]
            sc = -3 if sp["group"] == "Myeloid" else -4
            extra_myel_endo.append((pid, sp["group"], sc, mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK13_ENSGS)))

    states37 = states31 + extra_myel_endo
    print(f"Prepared {len(states37)} strictly 13-gene-masked real human states (incl. {len(extra_myel_endo)} Myeloid/Endothelial).", flush=True)

    client = dna_client.create(api_key)
    req_mods = [
        dna_output.OutputType.SC_ATAC,
        dna_output.OutputType.CHIP_HISTONE,
        dna_output.OutputType.METHYLATION,
        dna_output.OutputType.CHIP_TF,
    ]
    SEQ_LEN = dna_client.SEQUENCE_LENGTH_100KB

    def predict_one(iv: genome.Interval, adata: ad.AnnData, pid: str):
        return api_call_with_retry(
            lambda: client.predict_interval(
                interval=iv, requested_outputs=req_mods,
                cell_conditioning=adata, cell_condition_name=pid,
            )
        )

    # -------------------------------------------------------------------------
    # PART A: Myeloid & Endothelial on CD276, PLAUR, GPNMB, CD44 + ALL 37 states on ICAM1
    # -------------------------------------------------------------------------
    print("\n=== PART A: Completing 8-Compartment CAR-T Surfaceome Epigenetics (Myeloid, Endothelial, ICAM1) ===", flush=True)
    part_a_rows = []
    for loc in SURF_LOCI:
        target_states = states37 if loc["gene"] == "ICAM1" else extra_myel_endo
        iv = genome.Interval(loc["chrom"], loc["tss"] - 1000, loc["tss"] + 1000).resize(SEQ_LEN)
        tl = time.time()
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(predict_one, iv, ad_, pid): (pid, grp, sc) for pid, grp, sc, ad_ in target_states}
            for fut in concurrent.futures.as_completed(futs):
                pid, grp, sc = futs[fut]
                pred = fut.result()
                feats, tf_vec, tf_names = _extract_region_multiomic(pred, iv, loc["tss"], half_win_bp=512, strand=loc["strand"])
                # Also grab CBX2/CBX8/RNF2 directly
                tf_map = dict(zip(tf_names, tf_vec))
                feats["tf_CBX2"] = float(tf_map.get("CBX2", np.nan))
                feats["tf_CBX8"] = float(tf_map.get("CBX8", np.nan))
                part_a_rows.append({
                    "patient_id": pid, "group": grp, "stage_code": sc,
                    "gene": loc["gene"], "element": f"{loc['gene']}_promoter",
                    "strictly_masked_13genes": True, **feats,
                })
        print(f"  {loc['gene']:6s} ({len(target_states):2d} states) done in {time.time()-tl:.1f}s", flush=True)

    # Merge with Study #3A's 31 states for CD276, PLAUR, GPNMB, CD44 to form complete 37-state 8-compartment table!
    s3a_epi = pd.read_csv(REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic" / "EXPLORATORY_study3a_epigenetic_histone_meth_tf.csv")
    s3a_surf = s3a_epi[s3a_epi["element"].isin(["CD276_promoter", "PLAUR_promoter", "GPNMB_promoter", "CD44_promoter"])].copy()
    part_a_df = pd.DataFrame(part_a_rows)
    common_cols = [c for c in part_a_df.columns if c in s3a_surf.columns]
    surf8_df = pd.concat([s3a_surf[common_cols], part_a_df[common_cols]], ignore_index=True)
    surf8_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_surfaceome_8compartments_epigenetics.csv", index=False)

    # -------------------------------------------------------------------------
    # PART B: Full TDS Epigenetic Lock (TG, TPO, TSHR across 31 states)
    # -------------------------------------------------------------------------
    print("\n=== PART B: Full TDS Epigenetic Lock (TG, TPO, TSHR promoters across 31 states) ===", flush=True)
    tds_rows = []
    for loc in TDS_EXTRA_LOCI:
        iv = genome.Interval(loc["chrom"], loc["tss"] - 1000, loc["tss"] + 1000).resize(SEQ_LEN)
        tl = time.time()
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(predict_one, iv, ad_, pid): (pid, grp, sc) for pid, grp, sc, ad_ in states31}
            for fut in concurrent.futures.as_completed(futs):
                pid, grp, sc = futs[fut]
                pred = fut.result()
                feats, tf_vec, tf_names = _extract_region_multiomic(pred, iv, loc["tss"], half_win_bp=512, strand=loc["strand"])
                tf_map = dict(zip(tf_names, tf_vec))
                feats["tf_CBX2"] = float(tf_map.get("CBX2", np.nan))
                feats["tf_CBX8"] = float(tf_map.get("CBX8", np.nan))
                tds_rows.append({
                    "patient_id": pid, "group": grp, "stage_code": sc,
                    "gene": loc["gene"], "element": f"{loc['gene']}_promoter",
                    "strictly_masked_13genes": True, **feats,
                })
        print(f"  {loc['gene']:6s} (31 states) done in {time.time()-tl:.1f}s", flush=True)
    tds_df = pd.DataFrame(tds_rows)
    tds_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_tg_tpo_tshr_epigenetic_lock.csv", index=False)

    # -------------------------------------------------------------------------
    # PART C: Honest SLC5A5 Neighborhood Audit (RPL18A TSS vs Intergenic -16.2/-13.1kb vs hNUE -9.3kb)
    # -------------------------------------------------------------------------
    print("\n=== PART C: SLC5A5 Neighborhood Dissection (RPL18A TSS vs Intergenic vs Canonical hNUE) ===", flush=True)
    iv_slc = genome.Interval("chr19", 17855000, 17875000).resize(SEQ_LEN)
    slc_rows = []
    tl = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(predict_one, iv_slc, ad_, pid): (pid, grp, sc) for pid, grp, sc, ad_ in states31}
        for fut in concurrent.futures.as_completed(futs):
            pid, grp, sc = futs[fut]
            pred = fut.result()
            for ename, mid_bp in SLC5A5_ELEMENTS:
                feats, tf_vec, tf_names = _extract_region_multiomic(pred, iv_slc, mid_bp, half_win_bp=256, strand="+")
                tf_map = dict(zip(tf_names, tf_vec))
                feats["tf_CBX2"] = float(tf_map.get("CBX2", np.nan))
                slc_rows.append({
                    "patient_id": pid, "group": grp, "stage_code": sc,
                    "element": ename, "mid_bp": mid_bp, "rel_to_slc5a5_tss": mid_bp - 17871939,
                    "strictly_masked_13genes": True, **feats,
                })
    print(f"  SLC5A5 5-element neighborhood (31 states) done in {time.time()-tl:.1f}s", flush=True)
    slc_df = pd.DataFrame(slc_rows)
    slc_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_slc5a5_rpl18a_hnue_audit.csv", index=False)

    # Build clean summary printouts + JSON
    order8 = ["Normal", "PTC", "ATC", "Ext_ATC", "Fibroblast", "T_cell", "Myeloid", "Endothelial"]
    print("\n=== SUMMARY A: 8-COMPARTMENT CAR-T SURFACEOME H3K27ac / H3K27me3 ===")
    surf_sum = {}
    for el in ["CD276_promoter", "PLAUR_promoter", "GPNMB_promoter", "ICAM1_promoter", "CD44_promoter"]:
        sub = surf8_df[surf8_df["element"] == el]
        tbl = sub.groupby("group")[["hist_H3K27ac", "hist_H3K27me3", "tf_EZH2", "meth_WGBS"]].mean().reindex(order8)
        print(f"\n--- {el} ---")
        print(tbl.round(3).to_string())
        atc_ac = float(sub[sub["group"].isin(["ATC", "Ext_ATC"])]["hist_H3K27ac"].mean())
        surf_sum[el] = {
            g: {
                "H3K27ac": round(float(tbl.loc[g, "hist_H3K27ac"]), 2),
                "H3K27me3": round(float(tbl.loc[g, "hist_H3K27me3"]), 2),
                "WGBS": round(float(tbl.loc[g, "meth_WGBS"]), 5),
            }
            for g in order8 if g in tbl.index and pd.notna(tbl.loc[g, "hist_H3K27ac"])
        }
        surf_sum[el]["ATC13_H3K27ac"] = round(atc_ac, 2)

    print("\n=== SUMMARY B: TG, TPO, TSHR EPIGENETIC LOCK (13 ATC vs 5 Normal) ===")
    tds_sum = {}
    for el in ["TG_promoter", "TPO_promoter", "TSHR_promoter"]:
        sub = tds_df[tds_df["element"] == el]
        nm = sub[sub["group"] == "Normal"]
        at = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        rec = {}
        for col in ["hist_H3K27ac", "hist_H3K4me3", "hist_H3K27me3", "tf_EZH2", "tf_CBX2", "meth_WGBS", "sc_atac"]:
            _, p = mannwhitneyu(at[col], nm[col], alternative="two-sided")
            rec[col] = {"norm": round(float(nm[col].mean()), 4), "atc13": round(float(at[col].mean()), 4), "mw_p": float(p)}
        tds_sum[el] = rec
        print(
            f"  {el:14s}: H3K27ac {rec['hist_H3K27ac']['norm']:.1f}->{rec['hist_H3K27ac']['atc13']:.1f} (p={rec['hist_H3K27ac']['mw_p']:.3g}) | "
            f"H3K27me3 {rec['hist_H3K27me3']['norm']:.1f}->{rec['hist_H3K27me3']['atc13']:.1f} (p={rec['hist_H3K27me3']['mw_p']:.3g}) | "
            f"CBX2 {rec['tf_CBX2']['norm']:.1f}->{rec['tf_CBX2']['atc13']:.1f} | "
            f"WGBS {rec['meth_WGBS']['norm']:.4f}->{rec['meth_WGBS']['atc13']:.4f} (p={rec['meth_WGBS']['mw_p']:.3g})"
        )

    print("\n=== SUMMARY C: SLC5A5 vs RPL18A TSS vs INTERGENIC vs hNUE ===")
    slc_sum = {}
    for ename, _ in SLC5A5_ELEMENTS:
        sub = slc_df[slc_df["element"] == ename]
        nm = sub[sub["group"] == "Normal"]
        at = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        prog = sub[sub["stage_code"].isin([0, 1, 2])]
        rho_atac, _ = spearmanr(prog["stage_code"], prog["sc_atac"])
        rho_ac, _ = spearmanr(prog["stage_code"], prog["hist_H3K27ac"])
        slc_sum[ename] = {
            "norm_H3K4me3": round(float(nm["hist_H3K4me3"].mean()), 1),
            "norm_H3K27ac": round(float(nm["hist_H3K27ac"].mean()), 1),
            "atc13_H3K27ac": round(float(at["hist_H3K27ac"].mean()), 1),
            "norm_H3K4me1": round(float(nm["hist_H3K4me1"].mean()), 1),
            "atc13_H3K4me1": round(float(at["hist_H3K4me1"].mean()), 1),
            "norm_sc_atac": round(float(nm["sc_atac"].mean()), 4),
            "atc13_sc_atac": round(float(at["sc_atac"].mean()), 4),
            "stage19_sc_atac_rho": round(float(rho_atac), 3),
            "stage19_H3K27ac_rho": round(float(rho_ac), 3),
        }
        print(f"  {ename:30s}: {slc_sum[ename]}")

    out_json = {
        "status": "EXPLORATORY_STUDY3C_AG2_BLINDSPOT_AUDIT",
        "ml_models_trained_on_ag2": 0,
        "strictly_masked_13genes": True,
        "n_states_total": len(states37),
        "elapsed_s": round(time.time() - t0, 1),
        "surfaceome_8compartments": surf_sum,
        "tg_tpo_tshr_lock": tds_sum,
        "slc5a5_neighborhood_audit": slc_sum,
    }
    (OUT_DIR / "EXPLORATORY_study3c_ag2_blindspot_summary.json").write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    print(f"\n[DONE] Study #3C AG2 blind-spot audit finished in {time.time()-t0:.1f}s -> {OUT_DIR}")


if __name__ == "__main__":
    main()
