#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3A: Full-Scope AlphaGenome 2 Multi-Omic Epigenetics, 911-TF
Binding, 3D Chromatin Looping, and CD44v6 Alternative Splicing Across 31 Real
Human Thyroid Tumor & Microenvironment States (2 Independent Hospitals).

STRICTLY EXPLORATORY ($0.00 CPU-only; zero Study #1 or Study #2 frozen/prereg
files modified; 0 ML models trained on AlphaGenome outputs; strict target-gene
masking on every cell_conditioning= call; non-clinical research only).

Unlocks ALL 5 previously untapped patient-conditioned AlphaGenome 2 modalities:
  1. CHIP_HISTONE (32 histone marks / 43 tracks: H3K27ac, H3K4me3, H3K4me1,
     H3K27me3 [EZH2/Polycomb!], H3K9me3 [heterochromatin!], H3K36me3) ->
     identifies which exact epigenetic lock shuts down PAX8, FOXE1, B2M, and
     the newly discovered -12.1 kb SLC5A5 (NIS) radioiodine enhancer in ATC!
  2. METHYLATION (WGBS + snmC-seq3 at 1-bp resolution) -> tests CpG DNA
     hypermethylation vs hypomethylation across Normal -> PTC -> ATC -> Ext_ATC.
  3. CHIP_TF (911 live human transcription factor tracks!) -> ranks which exact
     TFs (PAX8, GABPA, GABPB1, ELF1, ETS1, EZH2, SUZ12, CTCF, IRF1, RELA, MYC,
     EP300, TEAD1/4, FOSL1, JUN/JUNB...) leave differentiation enhancers, bind
     CD276/PLAUR/GPNMB, AND drive ATC-amplified TERT C228T activation!
  4. CONTACT_MAPS (3D intact Hi-C looping at 2,048 bp bins) -> tests whether the
     physical 3D enhancer-promoter loop connecting SLC5A5 (-12.1 kb NUE <-> TSS)
     and PAX8 (-26.7 kb enhancer <-> TSS) collapses in lethal human ATC!
  5. SPLICE_SITE_USAGE & SPLICE_SITES (1-bp resolution) -> tests cancer-specific
     CD44v6 (and v2-v10) alternative exon inclusion in 13 human ATC tumors vs
     human T cells (CD44s), directly testing whether CD44v6 escapes the T-cell
     fratricide trap uncovered in Study #2B!
"""

from __future__ import annotations

import argparse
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
from alphagenome.models.v2 import dna_client, dna_output, variant_scorers

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import (
    EXTERNAL_ATC_FILES,
    EXTRA_TME_CONTROLS,
    load_all_cohorts_and_71k_surfaceome,
    mask_arbitrary_ensgs,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import (
    FIBROBLAST_CONTROLS,
    PRIMARY_COHORT,
    api_call_with_retry,
    load_gene_metadata,
)

OUT_DIR = Path("results/EXPLORATORY_study3_full_scope_multiomic")

# 8 core multi-omic loci + TERT (all < 100 kb -> SEQUENCE_LENGTH_100KB = 131,072 bp)
# All GRCh38 coordinates verified via Ensembl REST API.
MULTIOMIC_LOCI: list[dict[str, Any]] = [
    {"gene": "PAX8", "role": "TDS_TF", "ensembl_id": "ENSG00000125618", "chrom": "chr2", "start": 113215997, "end": 113279001, "strand": "-", "tss": 113279001, "enh_mid": 113305739, "enh_label": "PAX8_enh_-26.7kb"},
    {"gene": "FOXE1", "role": "TDS_TF", "ensembl_id": "ENSG00000178919", "chrom": "chr9", "start": 97853226, "end": 97856717, "strand": "+", "tss": 97853226, "enh_mid": None, "enh_label": None},
    {"gene": "SLC5A5", "role": "NIS_radioiodine", "ensembl_id": "ENSG00000105641", "chrom": "chr19", "start": 17871939, "end": 17895174, "strand": "+", "tss": 17871939, "enh_mid": 17859877, "enh_label": "SLC5A5_NUE_-12.1kb"},
    {"gene": "B2M", "role": "MHC_I", "ensembl_id": "ENSG00000166710", "chrom": "chr15", "start": 44711253, "end": 44718851, "strand": "+", "tss": 44711253, "enh_mid": None, "enh_label": None},
    {"gene": "CD276", "role": "CAR_T_target", "ensembl_id": "ENSG00000103855", "chrom": "chr15", "start": 73683966, "end": 73714518, "strand": "+", "tss": 73683966, "enh_mid": None, "enh_label": None},
    {"gene": "PLAUR", "role": "CAR_T_target", "ensembl_id": "ENSG00000011422", "chrom": "chr19", "start": 43646095, "end": 43670547, "strand": "-", "tss": 43670547, "enh_mid": None, "enh_label": None},
    {"gene": "GPNMB", "role": "CAR_T_target", "ensembl_id": "ENSG00000136235", "chrom": "chr7", "start": 23235967, "end": 23275111, "strand": "+", "tss": 23235967, "enh_mid": None, "enh_label": None},
    {"gene": "CD44", "role": "CAR_T_splicing", "ensembl_id": "ENSG00000026508", "chrom": "chr11", "start": 35138721, "end": 35232402, "strand": "+", "tss": 35138721, "enh_mid": None, "enh_label": None},
]
TERT_ENSG = "ENSG00000164362"
MASK9_ENSGS = {l["ensembl_id"] for l in MULTIOMIC_LOCI} | {TERT_ENSG}

# Key histone marks for druggable epigenetic lock classification
KEY_HISTONES = ["H3K27ac", "H3K4me3", "H3K4me1", "H3K27me3", "H3K9me3", "H3K36me3"]

# Key transcription factors of biological interest (all verified in AG2's 911 CHIP_TF tracks;
# we ALSO save the top-10 unbiased differential TFs across ALL 911 TFs per locus!)
KEY_TFS = [
    "PAX8", "GABPA", "GABPB1", "ELF1", "ETS1", "EZH2", "SUZ12", "CTCF",
    "IRF1", "RELA", "MYC", "EP300", "TEAD1", "TEAD4", "FOSL1", "JUN", "JUNB",
]

# Verified GRCh38 CD44 exons (ENST00000428726, + strand) for CD44v6 vs CD44s splicing audit
CD44_EXONS = [
    ("const_ex05", 35189835, 35190065),
    ("var_v2", 35196746, 35196874),
    ("var_v3", 35198121, 35198246),
    ("var_v4", 35201082, 35201195),
    ("var_v5", 35201671, 35201787),
    ("var_v6", 35204512, 35204640),
    ("var_v7", 35206112, 35206243),
    ("var_v8", 35208105, 35208206),
    ("var_v9", 35209965, 35210054),
    ("var_v10", 35211246, 35211449),
    ("const_ex15", 35214852, 35214914),
]


def _extract_region_multiomic(
    pred,
    iv: genome.Interval,
    center_bp: int,
    half_win_bp: int = 512,
    strand: str = "+",
) -> tuple[dict[str, float], np.ndarray, list[str]]:
    """Extracts Histone marks, DNA methylation, SC_ATAC, and ALL 911 TFs around center_bp."""
    lo_1 = max(0, (center_bp - half_win_bp) - iv.start)
    hi_1 = min(iv.width, (center_bp + half_win_bp) - iv.start)
    lo_128 = max(0, lo_1 // 128)
    hi_128 = min(pred.chip_histone.values.shape[0], max(lo_128 + 1, (hi_1 + 127) // 128))

    out: dict[str, float] = {}
    out["sc_atac"] = float(pred.sc_atac.values[lo_1:hi_1, :].mean())

    # DNA Methylation (WGBS = col 0, snmC-seq3 = col 1; values in [0, 1] fraction methylated or NaN at non-CpGs -> nanmean!)
    meth_vals = pred.methylation.values[lo_1:hi_1, :]
    m_meta = pred.methylation.metadata["Assay title"].astype(str).values
    for mi, mname in enumerate(m_meta):
        col_v = meth_vals[:, mi]
        fin = col_v[np.isfinite(col_v)]
        out[f"meth_{mname}"] = float(np.mean(fin)) if len(fin) else float("nan")

    # Histone marks (mean across matching tracks per mark)
    h_vals = pred.chip_histone.values[lo_128:hi_128, :].mean(axis=0)  # shape (43,)
    h_marks = pred.chip_histone.metadata["histone_mark"].astype(str).values
    for hm in KEY_HISTONES:
        mask = h_marks == hm
        out[f"hist_{hm}"] = float(h_vals[mask].mean()) if mask.any() else float("nan")

    # ALL 911 TFs (collapse paired/single tracks per unique TF symbol)
    tf_raw = pred.chip_tf.values[lo_128:hi_128, :].mean(axis=0)  # shape (911,)
    tf_names = pred.chip_tf.metadata["transcription_factor"].astype(str).values
    uniq_tfs = sorted(set(tf_names))
    tf_vec = np.empty(len(uniq_tfs), dtype=np.float32)
    for ti, tname in enumerate(uniq_tfs):
        tf_vec[ti] = float(tf_raw[tf_names == tname].mean())
    tf_lookup = dict(zip(uniq_tfs, tf_vec))
    for kt in KEY_TFS:
        out[f"tf_{kt}"] = float(tf_lookup.get(kt, np.nan))

    return out, tf_vec, uniq_tfs


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Study #3A: Full-Scope AlphaGenome 2 Multi-Omic Epigenetics, 911 TFs, 3D Loops & CD44v6 Splicing")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY is not set.")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    _, sym_to_col, ensg_names, sym_names = load_gene_metadata()
    data = load_all_cohorts_and_71k_surfaceome(sym_to_col, ensg_names, sym_names)

    # Verify all 9 masked Ensembl IDs exist in var_names
    var_set = set(ensg_names)
    assert MASK9_ENSGS.issubset(var_set), f"Missing masked ENSGs: {MASK9_ENSGS - var_set}"

    # Build 31 strictly 9-gene-masked human states:
    # 5 Normal + 6 PTC + 8 GSE193581 ATC + 5 External MD Anderson ATC + 4 Fibroblasts + 3 T cells
    tcell_specs = [sp for sp in EXTRA_TME_CONTROLS if sp["group"] == "T_cell"]
    states: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        states.append((pid, sp["group"], int(sp["stage_code"]), mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK9_ENSGS)))
    for eid, _ in EXTERNAL_ATC_FILES:
        states.append((eid, "Ext_ATC", 3, mask_arbitrary_ensgs(data["ext_cond_raw_adatas"][eid], MASK9_ENSGS)))
    for sp in FIBROBLAST_CONTROLS:
        pid = sp["patient_id"]
        states.append((pid, "Fibroblast", -1, mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK9_ENSGS)))
    for sp in tcell_specs:
        pid = sp["patient_id"]
        states.append((pid, "T_cell", -2, mask_arbitrary_ensgs(data["gse19_raw_adatas"][pid], MASK9_ENSGS)))

    print(f"\n=== STUDY #3A: Running Full-Scope Multi-Omic AG2 Across {len(states)} Real Human States (9 genes strictly masked) ===", flush=True)
    client = dna_client.create(api_key)

    epi_csv = args.out_dir / "EXPLORATORY_study3a_epigenetic_histone_meth_tf.csv"
    tf911_csv = args.out_dir / "EXPLORATORY_study3a_unbiased_top_tfs_per_element.csv"
    loop_csv = args.out_dir / "EXPLORATORY_study3a_3d_contact_loops.csv"
    cd44_csv = args.out_dir / "EXPLORATORY_study3a_cd44v6_splicing.csv"
    tert_tf_csv = args.out_dir / "EXPLORATORY_study3a_tert_c228t_tf_histone_meth.csv"

    # ------------------------------------------------------------------
    # MODULE A+B+C: Histones + Methylation + ALL 911 TFs + 3D Loops + CD44v6 Splicing
    # ------------------------------------------------------------------
    if epi_csv.exists() and tf911_csv.exists() and loop_csv.exists() and cd44_csv.exists() and not args.force:
        print("  Reusing cached Study #3A interval CSVs.", flush=True)
        epi_df = pd.read_csv(epi_csv)
        tf911_df = pd.read_csv(tf911_csv)
        loop_df = pd.read_csv(loop_csv)
        cd44_df = pd.read_csv(cd44_csv)
    else:
        epi_rows = []
        loop_rows = []
        cd44_rows = []
        # Store full TF matrices per element: elem_name -> {pid: tf_vec}
        tf_mats: dict[str, dict[str, np.ndarray]] = {}
        tf_names_ref: list[str] = []

        for lidx, loc in enumerate(MULTIOMIC_LOCI, 1):
            t_loc = time.time()
            iv = genome.Interval(loc["chrom"], loc["start"], loc["end"]).resize(dna_client.SEQUENCE_LENGTH_100KB)
            want_outs = [
                dna_output.OutputType.SC_ATAC,
                dna_output.OutputType.CHIP_HISTONE,
                dna_output.OutputType.CHIP_TF,
                dna_output.OutputType.METHYLATION,
            ]
            if loc["enh_mid"] is not None:
                want_outs.append(dna_output.OutputType.CONTACT_MAPS)
            if loc["gene"] == "CD44":
                want_outs.extend([dna_output.OutputType.SPLICE_SITE_USAGE, dna_output.OutputType.SPLICE_SITES])

            print(f"  [Locus {lidx}/{len(MULTIOMIC_LOCI)}] {loc['gene']:7s} ({len(want_outs)} modalities x {len(states)} states)...", flush=True)

            def _run_one(st):
                pid, grp, sc, adm = st
                pred = api_call_with_retry(
                    client.predict_interval,
                    interval=iv,
                    requested_outputs=want_outs,
                    cell_conditioning=adm,
                    cell_condition_name=f"{pid}_s3a",
                    sleep_after=0.04,
                )
                res_elems = []
                # 1. Core promoter TSS +/- 512 bp
                d_prom, tf_v, tf_ns = _extract_region_multiomic(pred, iv, loc["tss"], half_win_bp=512, strand=loc["strand"])
                res_elems.append((f"{loc['gene']}_promoter", loc["tss"], d_prom, tf_v, tf_ns))

                # 2. Distal enhancer (SLC5A5 -12.1 kb NUE and PAX8 -26.7 kb enhancer) + 3D Hi-C contact!
                loop_rec = None
                if loc["enh_mid"] is not None:
                    d_enh, tf_ve, _ = _extract_region_multiomic(pred, iv, loc["enh_mid"], half_win_bp=512, strand=loc["strand"])
                    res_elems.append((loc["enh_label"], loc["enh_mid"], d_enh, tf_ve, tf_ns))
                    # 3D Hi-C contact map (64 x 64, 2048 bp bins)
                    cm = pred.contact_maps.values[:, :, 0]
                    b_tss = min(cm.shape[0] - 1, max(0, (loc["tss"] - iv.start) // 2048))
                    b_enh = min(cm.shape[0] - 1, max(0, (loc["enh_mid"] - iv.start) // 2048))
                    # 3x3 local patch mean around (b_enh, b_tss) vs exact pixel & distance-matched expected background
                    r0, r1 = max(0, b_enh - 1), min(cm.shape[0], b_enh + 2)
                    c0, c1 = max(0, b_tss - 1), min(cm.shape[1], b_tss + 2)
                    dist_bins = abs(b_tss - b_enh)
                    diag_vals = np.diagonal(cm, offset=dist_bins)
                    diag_bg = float(np.nanmean(diag_vals)) if len(diag_vals) else float("nan")
                    loop_rec = {
                        "patient_id": pid,
                        "group": grp,
                        "stage_code": sc,
                        "gene": loc["gene"],
                        "enh_label": loc["enh_label"],
                        "bin_enh": int(b_enh),
                        "bin_tss": int(b_tss),
                        "dist_bins_2kb": int(dist_bins),
                        "hic_pixel": float(cm[b_enh, b_tss]),
                        "hic_3x3_mean": float(cm[r0:r1, c0:c1].mean()),
                        "hic_dist_expected": diag_bg,
                        "hic_oe_diff": float(cm[b_enh, b_tss] - diag_bg),
                        "hic_3x3_oe_diff": float(cm[r0:r1, c0:c1].mean() - diag_bg),
                    }

                # 3. CD44v6 vs CD44s alternative exon splicing (1-bp splice_site_usage & splice_sites!)
                cd44_recs = []
                if loc["gene"] == "CD44":
                    # Plus-strand splice site usage tracks (cols where strand == '+')
                    ssu_meta = pred.splice_site_usage.metadata
                    ssu_plus = (ssu_meta["strand"] == "+").values
                    ssu = pred.splice_site_usage.values[:, ssu_plus].mean(axis=1)  # shape (131072,)
                    ss_meta = pred.splice_sites.metadata
                    acc_mask = (ss_meta["strand"] == "+") & (ss_meta["splice_site_type"] == "acceptor")
                    don_mask = (ss_meta["strand"] == "+") & (ss_meta["splice_site_type"] == "donor")
                    ss_acc = pred.splice_sites.values[:, acc_mask.values].mean(axis=1)
                    ss_don = pred.splice_sites.values[:, don_mask.values].mean(axis=1)
                    for ex_name, ex_s, ex_e in CD44_EXONS:
                        # Acceptor sits right near ex_s (+/- 5 bp), donor sits right near ex_e (+/- 5 bp)
                        i_s = ex_s - iv.start
                        i_e = ex_e - iv.start
                        acc_u = float(ssu[max(0, i_s - 5) : min(iv.width, i_s + 6)].max())
                        don_u = float(ssu[max(0, i_e - 5) : min(iv.width, i_e + 6)].max())
                        acc_p = float(ss_acc[max(0, i_s - 5) : min(iv.width, i_s + 6)].max())
                        don_p = float(ss_don[max(0, i_e - 5) : min(iv.width, i_e + 6)].max())
                        cd44_recs.append(
                            {
                                "patient_id": pid,
                                "group": grp,
                                "stage_code": sc,
                                "exon": ex_name,
                                "exon_start": ex_s,
                                "exon_end": ex_e,
                                "usage_acceptor_max": acc_u,
                                "usage_donor_max": don_u,
                                "usage_mean": 0.5 * (acc_u + don_u),
                                "prob_acceptor_max": acc_p,
                                "prob_donor_max": don_p,
                                "prob_mean": 0.5 * (acc_p + don_p),
                            }
                        )
                return pid, grp, sc, res_elems, loop_rec, cd44_recs

            with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_workers) as pool:
                futs = [pool.submit(_run_one, st) for st in states]
                for fut in concurrent.futures.as_completed(futs):
                    pid, grp, sc, res_elems, loop_rec, cd44_recs = fut.result()
                    for elem_name, center_bp, d_metrics, tf_v, tf_ns in res_elems:
                        if not tf_names_ref:
                            tf_names_ref = tf_ns
                        tf_mats.setdefault(elem_name, {})[pid] = tf_v
                        epi_rows.append(
                            {
                                "patient_id": pid,
                                "group": grp,
                                "stage_code": sc,
                                "gene": loc["gene"],
                                "role": loc["role"],
                                "element": elem_name,
                                "center_bp": center_bp,
                                "strictly_masked_9genes": True,
                                **d_metrics,
                            }
                        )
                    if loop_rec is not None:
                        loop_rows.append(loop_rec)
                    cd44_rows.extend(cd44_recs)
            print(f"    -> {loc['gene']} done in {time.time()-t_loc:.1f}s", flush=True)

        epi_df = pd.DataFrame(epi_rows).sort_values(["element", "stage_code", "patient_id"])
        epi_df.to_csv(epi_csv, index=False)
        loop_df = pd.DataFrame(loop_rows).sort_values(["enh_label", "stage_code", "patient_id"])
        loop_df.to_csv(loop_csv, index=False)
        cd44_df = pd.DataFrame(cd44_rows).sort_values(["exon", "stage_code", "patient_id"])
        cd44_df.to_csv(cd44_csv, index=False)

        # Unbiased scan across ALL unique TFs (~500+ unique TFs from 911 tracks) per regulatory element!
        norm_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "Normal"]
        ptc_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "PTC"]
        atc_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "ATC"]
        ext_pids = [eid for eid, _ in EXTERNAL_ATC_FILES]
        all13_atc = atc_pids + ext_pids
        prim_pids = norm_pids + ptc_pids + atc_pids
        prim_stages = np.array([0] * len(norm_pids) + [1] * len(ptc_pids) + [2] * len(atc_pids))

        tf_top_rows = []
        for elem_name, pdict in tf_mats.items():
            M_norm = np.log2(np.vstack([pdict[p] for p in norm_pids]).clip(min=0.0) + 1e-4)
            M_atc = np.log2(np.vstack([pdict[p] for p in atc_pids]).clip(min=0.0) + 1e-4)
            M_ext = np.log2(np.vstack([pdict[p] for p in ext_pids]).clip(min=0.0) + 1e-4)
            M_13 = np.vstack([M_atc, M_ext])
            M_prim = np.log2(np.vstack([pdict[p] for p in prim_pids]).clip(min=0.0) + 1e-4)

            d_atc = M_atc.mean(axis=0) - M_norm.mean(axis=0)
            d_ext = M_ext.mean(axis=0) - M_norm.mean(axis=0)
            d_13 = M_13.mean(axis=0) - M_norm.mean(axis=0)
            # Rank top 10 lost TFs (most negative d_13) & top 10 gained TFs (most positive d_13)
            order_lost = np.argsort(d_13)[:10]
            order_gain = np.argsort(d_13)[::-1][:10]
            for direction, idxs in [("LOST_in_ATC", order_lost), ("GAINED_in_ATC", order_gain)]:
                for rank_i, ti in enumerate(idxs, 1):
                    rho_s, p_s = spearmanr(prim_stages, M_prim[:, ti])
                    mw = mannwhitneyu(M_13[:, ti], M_norm[:, ti], alternative="two-sided")
                    tf_top_rows.append(
                        {
                            "element": elem_name,
                            "direction": direction,
                            "rank": rank_i,
                            "transcription_factor": tf_names_ref[ti],
                            "normal_mean_log2": float(M_norm[:, ti].mean()),
                            "gse19_atc_mean_log2": float(M_atc[:, ti].mean()),
                            "ext_atc_mean_log2": float(M_ext[:, ti].mean()),
                            "delta_gse19_atc_minus_norm": float(d_atc[ti]),
                            "delta_ext_atc_minus_norm": float(d_ext[ti]),
                            "delta_all13atc_minus_norm": float(d_13[ti]),
                            "stage19_spearman_rho": float(rho_s),
                            "mw_13atc_vs_norm_p": float(mw.pvalue),
                        }
                    )
        tf911_df = pd.DataFrame(tf_top_rows)
        tf911_df.to_csv(tf911_csv, index=False)

    # ------------------------------------------------------------------
    # MODULE D: TERT C228T Mechanistic Decomposition (911 TFs + 43 Histones + Methylation!)
    # ------------------------------------------------------------------
    if tert_tf_csv.exists() and not args.force:
        print("  Reusing cached TERT C228T multi-omic CSV.", flush=True)
        tert_df = pd.read_csv(tert_tf_csv)
    else:
        print("\n=== MODULE D: TERT C228T Multi-Omic Mechanism (911 TFs + 43 Histones + Methylation across 28 human states) ===", flush=True)
        tert_states = [st for st in states if st[1] != "T_cell"]  # 28 states (5 Norm, 6 PTC, 8 ATC, 5 ExtATC, 4 Fib)
        tvar = genome.Variant("chr5", 1295113, "G", "A")
        tiv = tvar.reference_interval.resize(dna_client.SEQUENCE_LENGTH_100KB)
        vsc = [
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["CHIP_TF"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["CHIP_HISTONE"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["METHYLATION"],
        ]

        def _score_tert(st):
            pid, grp, sc, adm = st
            vout = api_call_with_retry(
                client.score_variant,
                interval=tiv,
                variant=tvar,
                variant_scorers=vsc,
                cell_conditioning=adm,
                cell_condition_name=f"{pid}_s3a_tert",
                sleep_after=0.05,
            )
            tidy = variant_scorers.tidy_scores(vout)
            rec = {"patient_id": pid, "group": grp, "stage_code": sc, "strictly_masked_9genes": True}
            # Key TFs at TERT C228T
            tf_sub = tidy[tidy["output_type"] == "CHIP_TF"]
            for tf in ["GABPA", "GABPB1", "ELF1", "ETS1", "ETV4", "ETV5", "ELK1", "ELK4", "MYC", "EP300", "EZH2", "CTCF", "FOSL1", "TEAD4"]:
                s = tf_sub[tf_sub["transcription_factor"] == tf]["raw_score"]
                rec[f"C228T_TF_{tf}"] = float(s.mean()) if len(s) else float("nan")
            # Top single TF in this patient
            tf_by_sym = tf_sub.groupby("transcription_factor")["raw_score"].mean()
            rec["top_tf_name"] = str(tf_by_sym.idxmax())
            rec["top_tf_score"] = float(tf_by_sym.max())
            # Key Histones at TERT C228T
            h_sub = tidy[tidy["output_type"] == "CHIP_HISTONE"]
            for hm in KEY_HISTONES:
                s = h_sub[h_sub["histone_mark"] == hm]["raw_score"]
                rec[f"C228T_HIST_{hm}"] = float(s.mean()) if len(s) else float("nan")
            # Methylation max-abs and mean at TERT C228T
            m_sub = tidy[tidy["output_type"] == "METHYLATION"]
            rec["C228T_METH_mean"] = float(m_sub["raw_score"].mean()) if len(m_sub) else float("nan")
            rec["C228T_METH_max_pos"] = float(m_sub["raw_score"].max()) if len(m_sub) else float("nan")
            rec["C228T_METH_min_neg"] = float(m_sub["raw_score"].min()) if len(m_sub) else float("nan")
            return rec

        trows = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_workers) as pool:
            futs = [pool.submit(_score_tert, st) for st in tert_states]
            for fut in concurrent.futures.as_completed(futs):
                trows.append(fut.result())
        tert_df = pd.DataFrame(trows).sort_values(["stage_code", "patient_id"])
        tert_df.to_csv(tert_tf_csv, index=False)

    # ------------------------------------------------------------------
    # Statistical Summary Prints & JSON Export
    # ------------------------------------------------------------------
    print("\n=== SUMMARY 1: Druggable Epigenetic Lock Across Elements (All 13 ATC vs 5 Normal) ===", flush=True)
    epi_summary = []
    for elem in epi_df["element"].unique():
        sub = epi_df[epi_df["element"] == elem]
        sn = sub[sub["group"] == "Normal"]
        sp = sub[sub["group"] == "PTC"]
        sa = sub[sub["group"] == "ATC"]
        se = sub[sub["group"] == "Ext_ATC"]
        s13 = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        s19 = sub[sub["stage_code"].isin([0, 1, 2])]

        rec = {"element": elem}
        for col in ["sc_atac", "hist_H3K27ac", "hist_H3K4me3", "hist_H3K4me1", "hist_H3K27me3", "hist_H3K9me3", "meth_WGBS", "meth_snmC-seq3", "tf_PAX8", "tf_EZH2", "tf_EP300", "tf_FOSL1", "tf_TEAD4", "tf_RELA", "tf_IRF1"]:
            if col not in sub.columns:
                continue
            if col.startswith("meth_"):
                # Methylation is a probability [0, 1] -> raw delta (ATC - Normal)
                dn = float(sn[col].mean())
                da = float(sa[col].mean())
                de = float(se[col].mean())
                d13 = float(s13[col].mean()) - dn
                mw = mannwhitneyu(s13[col].dropna(), sn[col].dropna(), alternative="two-sided") if len(s13[col].dropna()) and len(sn[col].dropna()) else None
                rho_s, _ = spearmanr(s19["stage_code"], s19[col])
            else:
                ln = np.log2(sn[col].clip(lower=0.0) + 1e-4)
                la = np.log2(sa[col].clip(lower=0.0) + 1e-4)
                le = np.log2(se[col].clip(lower=0.0) + 1e-4)
                l13 = np.log2(s13[col].clip(lower=0.0) + 1e-4)
                l19 = np.log2(s19[col].clip(lower=0.0) + 1e-4)
                dn, da, de = float(ln.mean()), float(la.mean()), float(le.mean())
                d13 = float(l13.mean() - ln.mean())
                mw = mannwhitneyu(l13, ln, alternative="two-sided")
                rho_s, _ = spearmanr(s19["stage_code"], l19)
            rec[f"{col}__norm"] = dn
            rec[f"{col}__atc13_delta"] = d13
            rec[f"{col}__ext_delta"] = de - dn
            rec[f"{col}__stage19_rho"] = float(rho_s)
            rec[f"{col}__mw_p"] = float(mw.pvalue) if mw is not None else float("nan")
        epi_summary.append(rec)
        print(
            f"  {elem:22s}: H3K27ac Δ={rec['hist_H3K27ac__atc13_delta']:+.2f} (p={rec['hist_H3K27ac__mw_p']:.3g}) | "
            f"H3K27me3 Δ={rec['hist_H3K27me3__atc13_delta']:+.2f} (p={rec['hist_H3K27me3__mw_p']:.3g}) | "
            f"H3K9me3 Δ={rec['hist_H3K9me3__atc13_delta']:+.2f} | "
            f"WGBS Δ={rec['meth_WGBS__atc13_delta']:+.3f} (p={rec['meth_WGBS__mw_p']:.3g}) | "
            f"PAX8 Δ={rec['tf_PAX8__atc13_delta']:+.2f} | EZH2 Δ={rec['tf_EZH2__atc13_delta']:+.2f}",
            flush=True,
        )

    print("\n=== SUMMARY 2: 3D Chromatin Loops (CONTACT_MAPS, 2048 bp bins) ===", flush=True)
    loop_summary = []
    for enh_lab in loop_df["enh_label"].unique():
        sub = loop_df[loop_df["enh_label"] == enh_lab]
        sn = sub[sub["group"] == "Normal"]["hic_3x3_mean"].values
        sp = sub[sub["group"] == "PTC"]["hic_3x3_mean"].values
        sa = sub[sub["group"] == "ATC"]["hic_3x3_mean"].values
        se = sub[sub["group"] == "Ext_ATC"]["hic_3x3_mean"].values
        sf = sub[sub["group"] == "Fibroblast"]["hic_3x3_mean"].values
        s13 = np.concatenate([sa, se])
        mw = mannwhitneyu(s13, sn, alternative="less")
        s19 = sub[sub["stage_code"].isin([0, 1, 2])]
        rho_l, p_l = spearmanr(s19["stage_code"], s19["hic_3x3_mean"])
        lrec = {
            "enh_label": enh_lab,
            "normal_mean": float(sn.mean()),
            "ptc_mean": float(sp.mean()),
            "gse19_atc_mean": float(sa.mean()),
            "ext_atc_mean": float(se.mean()),
            "fib_mean": float(sf.mean()),
            "delta_13atc_minus_norm": float(s13.mean() - sn.mean()),
            "stage19_rho": float(rho_l),
            "stage19_p": float(p_l),
            "mw_13atc_lt_norm_p": float(mw.pvalue),
        }
        loop_summary.append(lrec)
        print(f"  {enh_lab:22s}: Norm={sn.mean():.3f} -> PTC={sp.mean():.3f} -> ATC={sa.mean():.3f} / ExtATC={se.mean():.3f} (Fib={sf.mean():.3f}) | stage ρ={rho_l:+.3f}, MW 13ATC<Norm p={mw.pvalue:.4g}", flush=True)

    print("\n=== SUMMARY 3: CD44 Alternative Splicing (CD44v6 & v2-v10 in 13 Human ATC vs T cells & Normal!) ===", flush=True)
    cd44_summary = []
    for ex_name, _, _ in CD44_EXONS:
        sub = cd44_df[cd44_df["exon"] == ex_name]
        v_norm = sub[sub["group"] == "Normal"]["usage_mean"].values
        v_ptc = sub[sub["group"] == "PTC"]["usage_mean"].values
        v_atc = sub[sub["group"] == "ATC"]["usage_mean"].values
        v_ext = sub[sub["group"] == "Ext_ATC"]["usage_mean"].values
        v_fib = sub[sub["group"] == "Fibroblast"]["usage_mean"].values
        v_tc = sub[sub["group"] == "T_cell"]["usage_mean"].values
        v13 = np.concatenate([v_atc, v_ext])
        mw_t = mannwhitneyu(v13, v_tc, alternative="greater")
        mw_n = mannwhitneyu(v13, v_norm, alternative="two-sided")
        crec = {
            "exon": ex_name,
            "normal_usage": float(v_norm.mean()),
            "ptc_usage": float(v_ptc.mean()),
            "gse19_atc_usage": float(v_atc.mean()),
            "ext_atc_usage": float(v_ext.mean()),
            "fib_usage": float(v_fib.mean()),
            "tcell_usage": float(v_tc.mean()),
            "ratio_13atc_over_tcell": float((v13.mean() + 1e-5) / (v_tc.mean() + 1e-5)),
            "mw_13atc_gt_tcell_p": float(mw_t.pvalue),
            "mw_13atc_vs_norm_p": float(mw_n.pvalue),
        }
        cd44_summary.append(crec)
        print(f"  {ex_name:12s}: Norm={v_norm.mean():.4f} PTC={v_ptc.mean():.4f} ATC={v_atc.mean():.4f} ExtATC={v_ext.mean():.4f} Fib={v_fib.mean():.4f} vs T_cell={v_tc.mean():.4f} | 13ATC/T={crec['ratio_13atc_over_tcell']:.2f}x (p={mw_t.pvalue:.4g})", flush=True)

    print("\n=== SUMMARY 4: TERT C228T Molecular Mechanism Across Progression ===", flush=True)
    tert_summary = {}
    t19 = tert_df[tert_df["stage_code"].isin([0, 1, 2])]
    tn = tert_df[tert_df["group"] == "Normal"]
    t13 = tert_df[tert_df["group"].isin(["ATC", "Ext_ATC"])]
    for col in ["C228T_TF_GABPA", "C228T_TF_GABPB1", "C228T_TF_ELF1", "C228T_TF_ETS1", "C228T_TF_MYC", "C228T_TF_EP300", "C228T_HIST_H3K27ac", "C228T_HIST_H3K4me3", "C228T_HIST_H3K27me3", "C228T_METH_max_pos", "C228T_METH_min_neg"]:
        if col not in tert_df.columns or tert_df[col].isna().all():
            continue
        rho_t, p_t = spearmanr(t19["stage_code"], t19[col])
        mw_t = mannwhitneyu(t13[col].dropna(), tn[col].dropna(), alternative="two-sided")
        tert_summary[col] = {
            "normal_mean": float(tn[col].mean()),
            "ptc_mean": float(tert_df[tert_df["group"] == "PTC"][col].mean()),
            "gse19_atc_mean": float(tert_df[tert_df["group"] == "ATC"][col].mean()),
            "ext_atc_mean": float(tert_df[tert_df["group"] == "Ext_ATC"][col].mean()),
            "stage19_rho": float(rho_t),
            "stage19_p": float(p_t),
            "mw_13atc_vs_norm_p": float(mw_t.pvalue),
        }
        print(f"  {col:22s}: Norm={tn[col].mean():+.3f} -> ATC13={t13[col].mean():+.3f} | stage19 ρ={rho_t:+.3f} (p={p_t:.3g}), MW 13ATC vs Norm p={mw_t.pvalue:.3g}", flush=True)

    summary = {
        "status": "EXPLORATORY_STUDY3A_ONLY",
        "alphagenome_version": "2.1.0",
        "ml_models_trained_on_ag2": 0,
        "strictly_masked_9genes": True,
        "n_human_states": len(states),
        "elapsed_seconds": round(time.time() - t0, 1),
        "epigenetic_lock_summary": epi_summary,
        "contact_loop_summary": loop_summary,
        "cd44_splicing_summary": cd44_summary,
        "tert_c228t_mechanism_summary": tert_summary,
        "unbiased_top_tfs_sample": tf911_df[tf911_df["rank"] <= 3].to_dict("records"),
    }
    with open(args.out_dir / "EXPLORATORY_study3a_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] Study #3A finished cleanly in {summary['elapsed_seconds']}s -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
