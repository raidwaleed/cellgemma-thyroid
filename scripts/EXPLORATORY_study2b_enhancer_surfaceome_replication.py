#!/usr/bin/env python3
"""
EXPLORATORY STUDY #2B: Three-Part Mechanistic & Translational Follow-Up to Study #2
===================================================================================
STRICTLY EXPLORATORY (zero Study #1 or Study #2 frozen/prereg files modified;
$0.00 CPU-only; 0 ML models trained on AlphaGenome outputs; strictly masked-gene
ablation on every AlphaGenome 2 cell_conditioning= call; non-clinical research only).

Part 1 — Independent External Human ATC Cohort Replication (GSE148673, MD Anderson,
         Gao et al. Nature Biotechnology 2021, 5 independent ATC patients ATC1-ATC5):
         Tests out-of-cohort replication of Study #2's pre-registered findings using
         Study #2's ALREADY-LOCKED GSE193581 standardization (zero refitting!):
         embedding placement vs GSE193581 Normal/ATC & DepMap Bulk ATC, masked TDS
         promoter chromatin shutdown, B2M/GPNMB/ICAM1 chromatin, and TERT C228T
         amplification in lethal ATC.

Part 2 — 1-bp Distal Enhancer Discovery on SLC5A5 (NIS) & PAX8 (+/-65 kb Tiled Scan):
         Directly solves Study #2's SLC5A5 core-promoter inversion mystery by tiling
         the full 131,072 bp SC_ATAC landscape into 512 x 256 bp bins across all 28
         human groups (19 GSE193581 + 4 Fibroblasts + 5 external MD Anderson ATC),
         testing whether distal regulatory elements (specifically the human -9.5 kb
         NIS Upstream Enhancer NUE) capture Normal -> PTC -> ATC chromatin shutdown,
         followed by an AlphaGenome Atlas thyroid saturation scan over the top peak
         and canonical NUE region.

Part 3 — 71,831-Cell Microenvironment-Wide CAR-T & ADC Surfaceome Therapeutic-Index
         Discovery (GSE193581 x External GSE148673 x 142-Drug Thyroid CellGemma x
         45-Line Tahoe-100M x Strictly Masked AlphaGenome 2 Chromatin Verification):
         Solves Study #2's stromal safety catch (high GPNMB/ICAM1 in thyroid
         fibroblasts) by screening 48 clinical CAR-T/ADC surface antigens + 8 MHC-I /
         checkpoint genes across ALL 9 human tumor-microenvironment compartments
         (Normal Epi, PTC, ATC, Fibroblast, Endothelial, T cell, NK, B cell, Myeloid)
         + 5 external MD Anderson ATC tumors, cross-joining with Study #1's 5,694
         CellGemma generations & 45-line Tahoe-100M, and running strictly masked
         AlphaGenome 2 chromatin verification on the top 5 cleanest ATC-selective
         targets across tumors AND Fibroblast / Endothelial / Myeloid / T-cell stroma!
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import json
import os
import re
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import mannwhitneyu, pearsonr, spearmanr, wilcoxon

from alphagenome.atlas import atlas
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, dna_output, variant_scorers

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.STUDY2_alphagenome2_thyroid_patients import (
    ALL_PANEL_ENSGS,
    ALL_PANEL_GENES,
    FIBROBLAST_CONTROLS,
    GENE_META_PATH,
    LOCKED_LOCI,
    PRIMARY_COHORT,
    SCRATCH_GEO,
    TDS_GENES,
    api_call_with_retry,
    centroid_permutation_test,
    cosine_sim,
    holm_bonferroni,
    load_gene_metadata,
    mask_panel_genes,
    subsample_adata,
)

# ---------------------------------------------------------------------------
# Paths & Curated Panels (Locked Before Screening)
# ---------------------------------------------------------------------------

SCRATCH_EXT = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study3_external_atc"
)
TAHOE_NPZ = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/tahoe_gdsc2_cache/tahoe_gdsc2_matrices.npz"
)
STUDY2_DIR = Path("results/STUDY2_alphagenome2_thyroid_patients")
OUT_DIR = Path("results/EXPLORATORY_study2b_enhancer_surfaceome_replication")

EXTERNAL_ATC_FILES = [
    ("Ext_ATC1", "GSM4476491_combined_UMIcount_CellTypes_ATC1.txt.gz"),
    ("Ext_ATC2", "GSM4476492_combined_UMIcount_CellTypes_ATC2.txt.gz"),
    ("Ext_ATC3", "GSM4476493_combined_UMIcount_CellTypes_ATC3.txt.gz"),
    ("Ext_ATC4", "GSM4476494_combined_UMIcount_CellTypes_ATC4.txt.gz"),
    ("Ext_ATC5", "GSM4476495_combined_UMIcount_CellTypes_ATC5.txt.gz"),
]

# Extra microenvironment negative controls from GSE193581 (top 3 patients per compartment)
EXTRA_TME_CONTROLS = [
    {"patient_id": "PTC01_Endo", "source_sample": "PTC01", "group": "Endothelial", "target_celltype": "Endothelial cell", "umi_file": "GSM5814574_PTC01_UMI.txt.gz"},
    {"patient_id": "PTC07_Endo", "source_sample": "PTC07", "group": "Endothelial", "target_celltype": "Endothelial cell", "umi_file": "GSM5814581_PTC07_UMI.txt.gz"},
    {"patient_id": "PTC04_Endo", "source_sample": "PTC04", "group": "Endothelial", "target_celltype": "Endothelial cell", "umi_file": "GSM5814578_PTC04_UMI.txt.gz"},
    {"patient_id": "PTC07_Myel", "source_sample": "PTC07", "group": "Myeloid", "target_celltype": "Myeloid cell", "umi_file": "GSM5814581_PTC07_UMI.txt.gz"},
    {"patient_id": "ATC14_Myel", "source_sample": "ATC14", "group": "Myeloid", "target_celltype": "Myeloid cell", "umi_file": "GSM5814589_ATC14_UMI.txt.gz"},
    {"patient_id": "PTC06_Myel", "source_sample": "PTC06", "group": "Myeloid", "target_celltype": "Myeloid cell", "umi_file": "GSM5814580_PTC06_UMI.txt.gz"},
    {"patient_id": "ATC08_Tcell", "source_sample": "ATC08", "group": "T_cell", "target_celltype": "T cell", "umi_file": "GSM5814583_ATC08_UMI.txt.gz"},
    {"patient_id": "ATC10_Tcell", "source_sample": "ATC10", "group": "T_cell", "target_celltype": "T cell", "umi_file": "GSM5814585_ATC10_UMI.txt.gz"},
    {"patient_id": "ATC11_Tcell", "source_sample": "ATC11", "group": "T_cell", "target_celltype": "T cell", "umi_file": "GSM5814586_ATC11_UMI.txt.gz"},
]

SURFACE_CAR_T_GENES = [
    "GPNMB", "ICAM1", "TSHR", "SLC5A5", "CD276", "MSLN", "EGFR", "MET", "ERBB2", "ERBB3",
    "TACSTD2", "EPCAM", "CEACAM5", "CEACAM6", "MUC1", "MUC16", "AXL", "ROR1", "NECTIN4", "CD70",
    "CD44", "CD24", "FAP", "LRRC15", "PLAUR", "ITGB6", "ITGAV", "TNFRSF12A", "TNFRSF10B", "EPHA2",
    "CLDN4", "CLDN6", "CLDN18", "F3", "TFRC", "SLC3A2", "SLC7A5", "LY6E", "EMP2", "PROCR",
    "IL13RA2", "GPC3", "DLL3", "PSCA", "CDH17", "ALCAM", "PROM1", "PTK7",
]
IMMUNE_MOD_GENES = ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "CD274", "CD47", "PVR"]
PANEL56 = SURFACE_CAR_T_GENES + IMMUNE_MOD_GENES

TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9_.-]+)")
POL2_SHUTDOWN_DRUGS = {"Epirubicin", "Dinaciclib"}


def mask_arbitrary_ensgs(adata: ad.AnnData, ensgs_to_mask: set[str]) -> ad.AnnData:
    """Strictly zeros out all specified Ensembl IDs in adata.X and asserts sum == 0."""
    masked = adata.copy()
    tmask = np.array([eid in ensgs_to_mask for eid in masked.var_names], dtype=bool)
    assert int(tmask.sum()) == len(ensgs_to_mask), f"Mask mismatch: {tmask.sum()} vs {len(ensgs_to_mask)}"
    if sparse.issparse(masked.X):
        X_csc = masked.X.tocsc(copy=True)
        for col_idx in np.where(tmask)[0]:
            X_csc.data[X_csc.indptr[col_idx] : X_csc.indptr[col_idx + 1]] = 0
        X_csc.eliminate_zeros()
        masked.X = X_csc.tocsr()
        rem = float(masked.X[:, tmask].sum())
    else:
        masked.X[:, tmask] = 0
        rem = float(masked.X[:, tmask].sum())
    assert rem == 0.0, f"Leakage assertion failed: remaining UMI sum = {rem}"
    return masked


def fetch_ensembl_loci(genes: list[str]) -> list[dict[str, Any]]:
    """Fetches verified GRCh38 coordinates from Ensembl REST API."""
    req = urllib.request.Request(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens?content-type=application/json",
        data=json.dumps({"symbols": genes}).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        res = json.loads(r.read().decode())
    out = []
    for g in genes:
        d = res[g]
        st = "+" if d["strand"] == 1 else "-"
        tss = int(d["start"]) if d["strand"] == 1 else int(d["end"])
        length = int(d["end"]) - int(d["start"]) + 1
        out.append(
            {
                "gene": g,
                "ensembl_id": d["id"],
                "chrom": f"chr{d['seq_region_name']}",
                "start": int(d["start"]),
                "end": int(d["end"]),
                "strand": st,
                "tss": tss,
                "length_bp": length,
                "seq_len_key": "SEQUENCE_LENGTH_500KB" if length > 100000 else "SEQUENCE_LENGTH_100KB",
            }
        )
    return out


# ---------------------------------------------------------------------------
# Unified Single-Pass Loaders (GSE193581 ALL 71,831 cells + GSE148673 External ATC)
# ---------------------------------------------------------------------------

def load_all_cohorts_and_71k_surfaceome(
    sym_to_col: dict[str, int],
    ensg_names: np.ndarray,
    sym_names: np.ndarray,
) -> dict[str, Any]:
    """
    Single memory-safe streaming pass over:
      1. ALL 23 GSE193581 UMI files (71,831 annotated cells across 9 compartments)
         -> full 56-gene TME expression table + conditioning AnnDatas for all 19 primary,
            4 Fibroblast, and 9 extra Endothelial/Myeloid/T-cell controls.
      2. ALL 5 GSE148673 MD Anderson external ATC files (19,568 cells)
         -> full 56-gene + 13 Study #2 gene empirical RNA + encode (<=128) & cond (<=64)
            AnnDatas for consensus malignant cells (copykat=='T' & cluster=='T').
    """
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    n_genes = len(ensg_names)
    track_genes = sorted(set(PANEL56) | set(ALL_PANEL_GENES))

    # Build lookup of conditioning AnnDatas to collect from GSE193581
    cond_specs = PRIMARY_COHORT + FIBROBLAST_CONTROLS + EXTRA_TME_CONTROLS
    by_umi: dict[str, list[dict[str, Any]]] = {}
    for sp in cond_specs:
        by_umi.setdefault(sp["umi_file"], []).append(sp)

    # Global 9-compartment accumulators across ALL 71,831 cells
    compartments = [
        "Normal_Epi", "PTC_Malignant", "ATC_Malignant",
        "Fibroblast", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid",
    ]
    comp_umi_tot = {c: 0 for c in compartments}
    comp_ncells = {c: 0 for c in compartments}
    comp_gene_umi = {c: {g: 0 for g in track_genes} for c in compartments}
    comp_gene_det = {c: {g: 0 for g in track_genes} for c in compartments}

    # Per-patient accumulators for the 19 primary patients (for exact patient-level stats)
    prim_ids = {sp["patient_id"]: sp["group"] for sp in PRIMARY_COHORT}
    pat_umi_tot: dict[str, int] = {}
    pat_ncells: dict[str, int] = {}
    pat_gene_umi: dict[str, dict[str, int]] = {}
    pat_gene_det: dict[str, dict[str, int]] = {}

    gse19_raw_adatas: dict[str, ad.AnnData] = {}  # <= 64 cells unmasked (will mask dynamically per locus set!)

    print("=== Streaming ALL 23 GSE193581 UMI files (71,831 human cells, 9 compartments) ===", flush=True)
    all_raw_files = sorted((SCRATCH_GEO / "raw").glob("*.txt.gz"))
    for fidx, fpath in enumerate(all_raw_files, 1):
        t0 = time.time()
        fname = fpath.name
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")
            is_atc18 = "ATC18_UMI" in fname
            mapped_bcs = [b.replace("ATC18_", "ATC18T_", 1) for b in raw_bcs] if is_atc18 else raw_bcs

            # Map each barcode to its compartment
            bc_sample = ann["sample ID"].reindex(mapped_bcs).values
            bc_ct = ann["celltype"].reindex(mapped_bcs).values

            comp_cols: dict[str, np.ndarray] = {}
            for ci, (sid, ct) in enumerate(zip(bc_sample, bc_ct)):
                if pd.isna(sid) or pd.isna(ct):
                    continue
                if ct == "Epithelial cell" and str(sid).startswith("NORM"):
                    cname = "Normal_Epi"
                elif ct == "Malignant cell" and str(sid).startswith("PTC"):
                    cname = "PTC_Malignant"
                elif ct == "Malignant cell" and str(sid).startswith("ATC"):
                    cname = "ATC_Malignant"
                elif ct == "Fibroblast":
                    cname = "Fibroblast"
                elif ct == "Endothelial cell":
                    cname = "Endothelial"
                elif ct == "T cell":
                    cname = "T_cell"
                elif ct == "NK cell":
                    cname = "NK_cell"
                elif ct == "B cell":
                    cname = "B_cell"
                elif ct == "Myeloid cell":
                    cname = "Myeloid"
                else:
                    continue
                comp_cols.setdefault(cname, []).append(ci)
            comp_cols = {k: np.array(v, dtype=np.int32) for k, v in comp_cols.items()}
            for k, arr in comp_cols.items():
                comp_ncells[k] += len(arr)

            # Patient-level primary tracking (exact locked 19 patients)
            pat_cols_local: dict[str, np.ndarray] = {}
            spec_collect = {}
            for sp in by_umi.get(fname, []):
                pid = sp["patient_id"]
                src = sp.get("source_sample", pid)
                tct = sp["target_celltype"]
                idxs = np.array([i for i, (s, c) in enumerate(zip(bc_sample, bc_ct)) if s == src and c == tct], dtype=np.int32)
                if pid in prim_ids:
                    pat_cols_local[pid] = idxs
                    pat_ncells[pid] = len(idxs)
                    pat_umi_tot[pid] = 0
                    pat_gene_umi[pid] = {g: 0 for g in track_genes}
                    pat_gene_det[pid] = {g: 0 for g in track_genes}
                # Deterministic <= 64 cell subsample (matches Study #2 exact nested subsample: 128 then 64 with seed=42!)
                rng1 = np.random.default_rng(42)
                n_all = len(idxs)
                enc_loc = np.sort(rng1.choice(n_all, size=min(128, n_all), replace=False))
                if len(enc_loc) > 64:
                    rng2 = np.random.default_rng(42)
                    c_loc = enc_loc[np.sort(rng2.choice(len(enc_loc), size=64, replace=False))]
                else:
                    c_loc = enc_loc
                cond_file_cols = idxs[c_loc]
                spec_collect[pid] = {
                    "spec": sp,
                    "cols": cond_file_cols,
                    "bcs": [mapped_bcs[i] for i in cond_file_cols],
                    "rows": [],
                    "gcols": [],
                    "vals": [],
                }

            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab]
                g_col = sym_to_col.get(gsym)
                if g_col is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                for cname, cols in comp_cols.items():
                    sub = vals[cols]
                    s = int(sub.sum())
                    comp_umi_tot[cname] += s
                    if gsym in comp_gene_umi[cname]:
                        comp_gene_umi[cname][gsym] += s
                        comp_gene_det[cname][gsym] += int((sub > 0).sum())
                for pid, cols in pat_cols_local.items():
                    sub = vals[cols]
                    s = int(sub.sum())
                    pat_umi_tot[pid] += s
                    if gsym in pat_gene_umi[pid]:
                        pat_gene_umi[pid][gsym] += s
                        pat_gene_det[pid][gsym] += int((sub > 0).sum())
                for pid, st in spec_collect.items():
                    sub = vals[st["cols"]]
                    nz = np.nonzero(sub)[0]
                    if len(nz):
                        st["rows"].extend(nz.tolist())
                        st["gcols"].extend([g_col] * len(nz))
                        st["vals"].extend(sub[nz].tolist())

        for pid, st in spec_collect.items():
            sp = st["spec"]
            X = sparse.csr_matrix(
                (np.array(st["vals"], dtype=np.int32), (st["rows"], st["gcols"])),
                shape=(len(st["cols"]), n_genes),
            )
            var_df = pd.DataFrame({"gene_symbol": sym_names}, index=pd.Index(ensg_names, name="ensembl_id"))
            obs_df = pd.DataFrame({"patient_id": pid, "group": sp["group"]}, index=pd.Index(st["bcs"], name="barcode"))
            gse19_raw_adatas[pid] = ad.AnnData(X=X, obs=obs_df, var=var_df)
        if fidx % 5 == 0 or fidx == len(all_raw_files):
            print(f"  [{fidx:02d}/{len(all_raw_files)}] Streamed {fname} ({time.time()-t0:.1f}s)", flush=True)

    # --- Stream External MD Anderson GSE148673 (5 independent ATC patients) ---
    print("\n=== Streaming External MD Anderson GSE148673 (5 independent human ATC patients) ===", flush=True)
    ext_enc_adatas: dict[str, ad.AnnData] = {}
    ext_cond_raw_adatas: dict[str, ad.AnnData] = {}
    ext_inv_rows = []
    ext_emp_rows = []
    ext_tme_umi_tot = 0
    ext_tme_ncells = 0
    ext_tme_gene_umi = {g: 0 for g in track_genes}
    ext_tme_gene_det = {g: 0 for g in track_genes}

    for eid, fname in EXTERNAL_ATC_FILES:
        t0 = time.time()
        fpath = SCRATCH_EXT / fname
        with gzip.open(fpath, "rt") as f:
            bcs = f.readline().rstrip("\n").split("\t")
            r_ck = f.readline().rstrip("\n").split("\t")[1:]
            r_cl = f.readline().rstrip("\n").split("\t")[1:]
            assert len(bcs) == len(r_ck) == len(r_cl)

            # High-confidence consensus Tumor ('T' in BOTH CopyKAT and cluster) vs consensus Diploid TME ('N' in BOTH)
            t_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "T" and b == "T"], dtype=np.int32)
            n_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "N" and b == "N"], dtype=np.int32)
            assert len(t_idx) >= 50, f"Low consensus tumor cells in {eid}: {len(t_idx)}"

            rng1 = np.random.default_rng(42)
            enc_loc = np.sort(rng1.choice(len(t_idx), size=min(128, len(t_idx)), replace=False))
            enc_cols = t_idx[enc_loc]

            t_tot_umi = np.zeros(len(t_idx), dtype=np.int64)
            t_gene_umi = {g: 0 for g in track_genes}
            t_gene_det = {g: 0 for g in track_genes}
            ext_tme_ncells += len(n_idx)

            erows, ecols, evals = [], [], []
            genes_mapped = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab]
                g_col = sym_to_col.get(gsym)
                if g_col is None:
                    continue
                genes_mapped += 1
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                sub_t = vals[t_idx]
                t_tot_umi += sub_t
                if gsym in t_gene_umi:
                    t_gene_umi[gsym] += int(sub_t.sum())
                    t_gene_det[gsym] += int((sub_t > 0).sum())
                sub_n = vals[n_idx]
                ext_tme_umi_tot += int(sub_n.sum())
                if gsym in ext_tme_gene_umi:
                    ext_tme_gene_umi[gsym] += int(sub_n.sum())
                    ext_tme_gene_det[gsym] += int((sub_n > 0).sum())
                sub_e = vals[enc_cols]
                nz = np.nonzero(sub_e)[0]
                if len(nz):
                    erows.extend(nz.tolist())
                    ecols.extend([g_col] * len(nz))
                    evals.extend(sub_e[nz].tolist())

        X_enc = sparse.csr_matrix((np.array(evals, dtype=np.int32), (erows, ecols)), shape=(len(enc_cols), n_genes))
        var_df = pd.DataFrame({"gene_symbol": sym_names}, index=pd.Index(ensg_names, name="ensembl_id"))
        obs_df = pd.DataFrame({"patient_id": eid, "group": "Ext_ATC"}, index=pd.Index([f"{eid}_{bcs[i]}" for i in enc_cols]))
        ad_enc = ad.AnnData(X=X_enc, obs=obs_df, var=var_df)
        ext_enc_adatas[eid] = ad_enc
        ext_cond_raw_adatas[eid] = subsample_adata(ad_enc, max_cells=64, seed=42)

        t_sum = int(t_tot_umi.sum())
        ext_inv_rows.append(
            {
                "patient_id": eid,
                "source_file": fname,
                "n_consensus_tumor_cells": int(len(t_idx)),
                "n_consensus_diploid_tme_cells": int(len(n_idx)),
                "n_cells_encode": int(ad_enc.n_obs),
                "n_cells_cond": int(ext_cond_raw_adatas[eid].n_obs),
                "genes_mapped_ensg": int(genes_mapped),
                "median_umi_tumor": float(np.median(t_tot_umi)),
                "total_umi_tumor": t_sum,
            }
        )
        for g in track_genes:
            cpm = float(t_gene_umi[g] * 1e6 / t_sum) if t_sum > 0 else 0.0
            ext_emp_rows.append(
                {
                    "patient_id": eid,
                    "group": "Ext_ATC",
                    "gene": g,
                    "n_cells": int(len(t_idx)),
                    "umi_sum": int(t_gene_umi[g]),
                    "frac_cells_detected": float(t_gene_det[g] / len(t_idx)),
                    "cpm": cpm,
                    "log2_cpm1": float(np.log2(cpm + 1.0)),
                }
            )
        print(f"  Loaded {eid}: {len(t_idx)} consensus Tumor + {len(n_idx)} Diploid TME ({time.time()-t0:.1f}s)", flush=True)

    # Assemble 9-compartment + external-ATC surfaceome expression tables
    comp_rows = []
    for c in compartments:
        for g in track_genes:
            cpm = float(comp_gene_umi[c][g] * 1e6 / comp_umi_tot[c]) if comp_umi_tot[c] > 0 else 0.0
            comp_rows.append(
                {
                    "compartment": c,
                    "n_cells": int(comp_ncells[c]),
                    "gene": g,
                    "cpm": cpm,
                    "log2_cpm1": float(np.log2(cpm + 1.0)),
                    "frac_detected": float(comp_gene_det[c][g] / comp_ncells[c]) if comp_ncells[c] > 0 else 0.0,
                }
            )
    for g in track_genes:
        cpm = float(ext_tme_gene_umi[g] * 1e6 / ext_tme_umi_tot) if ext_tme_umi_tot > 0 else 0.0
        comp_rows.append(
            {
                "compartment": "Ext_Diploid_TME",
                "n_cells": int(ext_tme_ncells),
                "gene": g,
                "cpm": cpm,
                "log2_cpm1": float(np.log2(cpm + 1.0)),
                "frac_detected": float(ext_tme_gene_det[g] / ext_tme_ncells) if ext_tme_ncells > 0 else 0.0,
            }
        )

    pat_rows = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        tot = pat_umi_tot[pid]
        nc = pat_ncells[pid]
        for g in track_genes:
            cpm = float(pat_gene_umi[pid][g] * 1e6 / tot) if tot > 0 else 0.0
            pat_rows.append(
                {
                    "patient_id": pid,
                    "group": sp["group"],
                    "stage_code": sp["stage_code"],
                    "gene": g,
                    "n_cells": int(nc),
                    "cpm": cpm,
                    "log2_cpm1": float(np.log2(cpm + 1.0)),
                    "frac_detected": float(pat_gene_det[pid][g] / nc) if nc > 0 else 0.0,
                }
            )

    return {
        "gse19_raw_adatas": gse19_raw_adatas,
        "ext_enc_adatas": ext_enc_adatas,
        "ext_cond_raw_adatas": ext_cond_raw_adatas,
        "ext_inv_df": pd.DataFrame(ext_inv_rows),
        "ext_emp_df": pd.DataFrame(ext_emp_rows),
        "comp_df": pd.DataFrame(comp_rows),
        "pat19_emp_df": pd.DataFrame(pat_rows),
    }


# ---------------------------------------------------------------------------
# PART 1: External Independent Cohort Replication (GSE148673 MD Anderson ATC1-5)
# ---------------------------------------------------------------------------

def run_part1_external_replication(
    client: dna_client.DnaClient,
    ext_enc_adatas: dict[str, ad.AnnData],
    ext_cond_raw_adatas: dict[str, ad.AnnData],
    ext_emp_df: pd.DataFrame,
    out_dir: Path,
    max_workers: int = 4,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== PART 1: External MD Anderson Human ATC Cohort Replication (GSE148673, n=5) ===", flush=True)
    ext_emb_npz = SCRATCH_EXT / "ext_atc5_embeddings.npz"
    ext_loci_csv = out_dir / "EXPLORATORY_study2b_ext_atc5_13loci.csv"
    ext_tert_csv = out_dir / "EXPLORATORY_study2b_ext_atc5_tert_c228t.csv"
    ext_tds_csv = out_dir / "EXPLORATORY_study2b_ext_atc5_tds_replication.csv"

    ext_ids = [x[0] for x in EXTERNAL_ATC_FILES]

    # 1A. Embeddings vs Study #2 GSE193581 + DepMap Bulk ATC
    ext_embs: dict[str, np.ndarray] = {}
    if ext_emb_npz.exists() and not force:
        loaded = np.load(ext_emb_npz)
        for eid in ext_ids:
            ext_embs[eid] = loaded[eid]
    else:
        for i, eid in enumerate(ext_ids, 1):
            print(f"  [ExtEmb {i}/5] encode_cells {eid} (n={ext_enc_adatas[eid].n_obs})", flush=True)
            e = api_call_with_retry(client.encode_cells, ext_enc_adatas[eid], progress_bar=False, max_workers=4, sleep_after=0.05)
            ext_embs[eid] = np.asarray(e, dtype=np.float32)
        np.savez_compressed(ext_emb_npz, **ext_embs)

    s2_embs = np.load(SCRATCH_GEO / "study2_aim1_embeddings.npz")
    s2_pca = pd.read_csv(STUDY2_DIR / "STUDY2_aim1_patient_pca.csv")
    c_ext = np.vstack([ext_embs[eid].mean(axis=0) for eid in ext_ids])

    def _grp_centroids(grp: str) -> np.ndarray:
        pids = s2_pca[s2_pca["group"] == grp]["patient_id"].tolist()
        return np.vstack([s2_embs[p].mean(axis=0) for p in pids])

    c_norm = _grp_centroids("Normal")
    c_ptc = _grp_centroids("PTC")
    c_atc = _grp_centroids("ATC")
    c_fib = _grp_centroids("Fibroblast")
    c_b2k = _grp_centroids("Bulk_ATC_2k")
    c_b50k = _grp_centroids("Bulk_ATC_50k")

    emb_cmp = {}
    for name, ref_mat in [
        ("ExtATC_vs_GSE193581_ATC", c_atc),
        ("ExtATC_vs_GSE193581_PTC", c_ptc),
        ("ExtATC_vs_GSE193581_Normal", c_norm),
        ("ExtATC_vs_GSE193581_Fibroblast", c_fib),
        ("ExtATC_vs_DepMap_Bulk2k", c_b2k),
        ("ExtATC_vs_DepMap_Bulk50k", c_b50k),
    ]:
        emb_cmp[name] = centroid_permutation_test(c_ext, ref_mat, n_perm=10000, seed=42)
    print("  External ATC5 embedding distances:", flush=True)
    for k, v in emb_cmp.items():
        print(f"    {k:32s}: euc={v['centroid_euclidean']:.4f}, cos={v['centroid_cosine']:.3f}, LOO={v['loo_patient_bal_acc']:.3f}, p={v['perm_p_10000']:.4g}", flush=True)

    # Strictly 13-gene-masked conditioning objects for External ATC1-5
    ext_masked13 = {eid: mask_panel_genes(ext_cond_raw_adatas[eid])[0] for eid in ext_ids}

    # 1B. All 13 Study #2 loci on External ATC1-5 (65 calls)
    if ext_loci_csv.exists() and not force:
        ext_loci_df = pd.read_csv(ext_loci_csv)
    else:
        def _pred_one(loc: dict[str, Any], eid: str) -> dict[str, Any]:
            seq_len = getattr(dna_client, loc["seq_len_key"])
            iv = genome.Interval(loc["chrom"], loc["start"], loc["end"]).resize(seq_len)
            tss_rel = loc["tss"] - iv.start
            prom_lo, prom_hi = max(0, tss_rel - 500), min(iv.width, tss_rel + 500)
            pred = api_call_with_retry(
                client.predict_interval,
                interval=iv,
                requested_outputs=[
                    dna_output.OutputType.SC_GENE_EXPRESSION_DENOISED,
                    dna_output.OutputType.SC_ATAC,
                    dna_output.OutputType.ATAC,
                ],
                cell_conditioning=ext_masked13[eid],
                cell_condition_name=f"{eid}_masked13",
                sleep_after=0.04,
            )
            ged = pred.sc_gene_expression_denoised.to_anndata()
            gm = ged.obs["gene_name"] == loc["gene"]
            sm = ged.var["strand"] == loc["strand"]
            sc_expr = float(ged.X[gm.values][:, sm.values].mean()) if (gm.any() and sm.any()) else float("nan")
            sc_atac = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean())
            atac = float(pred.atac.values[prom_lo:prom_hi, :].mean())
            return {
                "patient_id": eid,
                "group": "Ext_ATC",
                "gene": loc["gene"],
                "panel": loc["panel"],
                "seq_len_key": loc["seq_len_key"],
                "n_cells_cond": int(ext_masked13[eid].n_obs),
                "strictly_masked_13genes": True,
                "ag2_sc_atac_prom_mean": sc_atac,
                "ag2_atac_prom_mean": atac,
                "ag2_sc_expr_denoised": sc_expr,
                "log2_sc_atac_prom": float(np.log2(max(0.0, sc_atac) + 1e-4)),
                "log2_sc_expr_denoised": float(np.log2(max(0.0, sc_expr) + 1e-4)),
            }

        rows = []
        print("  Running 65 strictly-masked predict_interval calls across External ATC1-5 x 13 locked Study #2 loci...", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_pred_one, loc, eid) for loc in LOCKED_LOCI for eid in ext_ids]
            for fut in concurrent.futures.as_completed(futs):
                rows.append(fut.result())
        ext_loci_df = pd.DataFrame(rows).merge(
            ext_emp_df[["patient_id", "gene", "cpm", "log2_cpm1", "frac_cells_detected"]],
            on=["patient_id", "gene"],
            how="left",
        ).sort_values(["panel", "gene", "patient_id"])
        ext_loci_df.to_csv(ext_loci_csv, index=False)

    # Project External ATC1-5 onto Study #2's ALREADY-LOCKED GSE193581 19-patient TDS mean/SD (ZERO refitting!)
    s2_loci = pd.read_csv(STUDY2_DIR / "STUDY2_aim2_loci_predictions.csv")
    s2_prim_tds = s2_loci[(s2_loci["stage_code"] >= 0) & (s2_loci["gene"].isin(TDS_GENES))]
    g_stats_atac = s2_prim_tds.groupby("gene")["log2_sc_atac_prom"].agg(["mean", "std"])
    g_stats_expr = s2_prim_tds.groupby("gene")["log2_sc_expr_denoised"].agg(["mean", "std"])
    g_stats_rna = s2_prim_tds.groupby("gene")["log2_cpm1"].agg(["mean", "std"])

    ext_tds_sub = ext_loci_df[ext_loci_df["gene"].isin(TDS_GENES)].copy()
    ext_tds_sub["z_sc_atac"] = ext_tds_sub.apply(lambda r: (r["log2_sc_atac_prom"] - g_stats_atac.loc[r["gene"], "mean"]) / g_stats_atac.loc[r["gene"], "std"], axis=1)
    ext_tds_sub["z_sc_expr"] = ext_tds_sub.apply(lambda r: (r["log2_sc_expr_denoised"] - g_stats_expr.loc[r["gene"], "mean"]) / g_stats_expr.loc[r["gene"], "std"], axis=1)
    ext_tds_sub["z_emp_rna"] = ext_tds_sub.apply(lambda r: (r["log2_cpm1"] - g_stats_rna.loc[r["gene"], "mean"]) / g_stats_rna.loc[r["gene"], "std"], axis=1)

    ext_tds_comp = ext_tds_sub.groupby("patient_id", as_index=False).agg(
        TDS_SC_ATAC_Z=("z_sc_atac", "mean"),
        TDS_SC_EXPR_Z=("z_sc_expr", "mean"),
        TDS_EMP_RNA_Z=("z_emp_rna", "mean"),
    )
    ext_tds_comp.to_csv(ext_tds_csv, index=False)

    s2_tds = pd.read_csv(STUDY2_DIR / "STUDY2_aim2_patient_tds_composite.csv")
    s2_norm_tds = s2_tds[s2_tds["group"] == "Normal"]["TDS_SC_ATAC_Z"].values
    s2_atc_tds = s2_tds[s2_tds["group"] == "ATC"]["TDS_SC_ATAC_Z"].values
    ext_atc_tds = ext_tds_comp["TDS_SC_ATAC_Z"].values
    mw_ext_vs_norm = mannwhitneyu(ext_atc_tds, s2_norm_tds, alternative="less")
    mw_ext_vs_s2atc = mannwhitneyu(ext_atc_tds, s2_atc_tds, alternative="two-sided")

    # Per-gene replication vs GSE193581 Normal
    rep_gene_stats = []
    for loc in LOCKED_LOCI:
        g = loc["gene"]
        v_norm = s2_loci[(s2_loci["group"] == "Normal") & (s2_loci["gene"] == g)]["log2_sc_atac_prom"].values
        v_s2atc = s2_loci[(s2_loci["group"] == "ATC") & (s2_loci["gene"] == g)]["log2_sc_atac_prom"].values
        v_ext = ext_loci_df[ext_loci_df["gene"] == g]["log2_sc_atac_prom"].values
        e_ext = ext_loci_df[ext_loci_df["gene"] == g]["log2_cpm1"].values
        mw = mannwhitneyu(v_ext, v_norm, alternative="two-sided")
        rep_gene_stats.append(
            {
                "panel": loc["panel"],
                "gene": g,
                "gse19_normal_atac": float(np.mean(v_norm)),
                "gse19_atc_atac": float(np.mean(v_s2atc)),
                "ext_atc5_atac": float(np.mean(v_ext)),
                "delta_ext_vs_norm_atac": float(np.mean(v_ext) - np.mean(v_norm)),
                "delta_gse19_atc_vs_norm_atac": float(np.mean(v_s2atc) - np.mean(v_norm)),
                "same_direction": bool(np.sign(np.mean(v_ext) - np.mean(v_norm)) == np.sign(np.mean(v_s2atc) - np.mean(v_norm))),
                "mw_ext_vs_norm_p_two": float(mw.pvalue),
                "ext_atc5_emp_rna_log2cpm1": float(np.mean(e_ext)),
            }
        )

    # 1C. TERT C228T Replication across External ATC1-5
    if ext_tert_csv.exists() and not force:
        ext_tert_df = pd.read_csv(ext_tert_csv)
    else:
        tert_var = genome.Variant("chr5", 1295113, "G", "A")
        tert_iv = tert_var.reference_interval.resize(dna_client.SEQUENCE_LENGTH_100KB)
        vsc = [
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_GENE_EXPRESSION_DENOISED"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_ATAC"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["ATAC"],
        ]
        trows = []
        for eid in ext_ids:
            v_out = api_call_with_retry(
                client.score_variant,
                interval=tert_iv,
                variant=tert_var,
                variant_scorers=vsc,
                cell_conditioning=ext_masked13[eid],
                cell_condition_name=f"{eid}_masked13",
                sleep_after=0.05,
            )
            tidy = variant_scorers.tidy_scores(v_out)
            rec = {"patient_id": eid, "group": "Ext_ATC", "strictly_masked_13genes": True}
            for ot, tg in [("SC_GENE_EXPRESSION_DENOISED", "TERT"), ("RNA_SEQ", "TERT"), ("SC_ATAC", None), ("ATAC", None)]:
                sub = tidy[tidy["output_type"] == ot] if tg is None else tidy[(tidy["output_type"] == ot) & (tidy["gene_name"] == tg)]
                pref = ot if tg is None else f"{tg}_{ot}"
                rec[f"{pref}_mean"] = float(sub["raw_score"].mean()) if len(sub) else float("nan")
            trows.append(rec)
        ext_tert_df = pd.DataFrame(trows)
        ext_tert_df.to_csv(ext_tert_csv, index=False)

    s2_tert = pd.read_csv(STUDY2_DIR / "STUDY2_aim3a_tert_c228t_patients.csv")
    norm_c228 = s2_tert[s2_tert["group"] == "Normal"]["SC_ATAC_mean"].values
    atc_c228 = s2_tert[s2_tert["group"] == "ATC"]["SC_ATAC_mean"].values
    ext_c228 = ext_tert_df["SC_ATAC_mean"].values
    mw_tert_ext_norm = mannwhitneyu(ext_c228, norm_c228, alternative="greater")

    print(f"  External ATC5 TDS_SC_ATAC_Z (frozen GSE193581 scale): mean={np.mean(ext_atc_tds):+.3f} (GSE193581 ATC={np.mean(s2_atc_tds):+.3f}, Norm={np.mean(s2_norm_tds):+.3f}) | MW Ext<Norm p={mw_ext_vs_norm.pvalue:.4g}", flush=True)
    print(f"  External ATC5 TERT C228T SC_ATAC: pos={(ext_c228>0).sum()}/5, mean={np.mean(ext_c228):+.3f} (GSE193581 ATC={np.mean(atc_c228):+.3f}, Norm={np.mean(norm_c228):+.3f}) | MW Ext>Norm p={mw_tert_ext_norm.pvalue:.4g}", flush=True)
    print(ext_tds_comp.to_string(index=False), flush=True)

    return {
        "embedding_comparisons": emb_cmp,
        "ext_atc5_tds_sc_atac_z_mean": float(np.mean(ext_atc_tds)),
        "ext_atc5_tds_sc_atac_z_values": [float(x) for x in ext_atc_tds],
        "gse19_normal_tds_mean": float(np.mean(s2_norm_tds)),
        "gse19_atc_tds_mean": float(np.mean(s2_atc_tds)),
        "mw_ext_atc_lt_normal_tds_p": float(mw_ext_vs_norm.pvalue),
        "mw_ext_atc_vs_gse19_atc_tds_p": float(mw_ext_vs_s2atc.pvalue),
        "ext_tert_c228t_positive": int((ext_c228 > 0).sum()),
        "ext_tert_c228t_sc_atac_mean": float(np.mean(ext_c228)),
        "ext_tert_c228t_sc_expr_mean": float(ext_tert_df["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].mean()),
        "mw_ext_tert_c228t_gt_normal_p": float(mw_tert_ext_norm.pvalue),
        "per_gene_replication": rep_gene_stats,
    }


# ---------------------------------------------------------------------------
# PART 2: 1-bp Distal Enhancer Landscape Scan on SLC5A5 (NIS) & PAX8 (+/-65 kb)
# ---------------------------------------------------------------------------

def run_part2_slc5a5_enhancer_scan(
    client: dna_client.DnaClient,
    api_key: str,
    gse19_raw_adatas: dict[str, ad.AnnData],
    ext_cond_raw_adatas: dict[str, ad.AnnData],
    pat19_emp_df: pd.DataFrame,
    out_dir: Path,
    max_workers: int = 4,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== PART 2: 1-bp Distal Enhancer Discovery on SLC5A5 (NIS) & PAX8 (512 x 256 bp tiles) ===", flush=True)
    slc_tiles_csv = out_dir / "EXPLORATORY_study2b_slc5a5_enhancer_tiles_512.csv"
    pax_tiles_csv = out_dir / "EXPLORATORY_study2b_pax8_enhancer_tiles_512.csv"
    atlas_nue_csv = out_dir / "EXPLORATORY_study2b_atlas_slc5a5_enhancer_saturation.csv"

    loc_map = {l["gene"]: l for l in LOCKED_LOCI}
    all_groups = (
        [(sp["patient_id"], sp["group"], sp["stage_code"], mask_panel_genes(gse19_raw_adatas[sp["patient_id"]])[0]) for sp in PRIMARY_COHORT]
        + [(sp["patient_id"], "Fibroblast", -1, mask_panel_genes(gse19_raw_adatas[sp["patient_id"]])[0]) for sp in FIBROBLAST_CONTROLS]
        + [(eid, "Ext_ATC", 3, mask_panel_genes(ext_cond_raw_adatas[eid])[0]) for eid, _ in EXTERNAL_ATC_FILES]
    )

    tile_summary: dict[str, Any] = {}
    for gene, out_csv in [("SLC5A5", slc_tiles_csv), ("PAX8", pax_tiles_csv)]:
        loc = loc_map[gene]
        iv = genome.Interval(loc["chrom"], loc["start"], loc["end"]).resize(dna_client.SEQUENCE_LENGTH_100KB)
        n_bins = 512
        bin_w = iv.width // n_bins  # 131072 / 512 = 256 bp!
        assert bin_w == 256

        if out_csv.exists() and not force:
            tdf = pd.read_csv(out_csv)
        else:
            print(f"  Scanning {gene} full 131,072 bp window ({iv}, 512 x 256 bp bins) across 28 human groups...", flush=True)
            def _scan_one(item):
                pid, grp, sc, adm = item
                pred = api_call_with_retry(
                    client.predict_interval,
                    interval=iv,
                    requested_outputs=[dna_output.OutputType.SC_ATAC],
                    cell_conditioning=adm,
                    cell_condition_name=f"{pid}_tile",
                    sleep_after=0.04,
                )
                # Mean across 5 SC_ATAC tracks -> shape (131072,) -> reshape (512, 256) -> mean
                arr = pred.sc_atac.values.mean(axis=1).reshape(n_bins, bin_w).mean(axis=1)
                return pid, grp, sc, arr

            mat_by_pid = {}
            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                futs = [pool.submit(_scan_one, it) for it in all_groups]
                for fut in concurrent.futures.as_completed(futs):
                    pid, grp, sc, arr = fut.result()
                    mat_by_pid[pid] = (grp, sc, arr)

            # Build per-bin statistics
            emp_g = pat19_emp_df[pat19_emp_df["gene"] == gene].set_index("patient_id")["log2_cpm1"]
            norm_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "Normal"]
            ptc_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "PTC"]
            atc_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "ATC"]
            prim_pids = norm_pids + ptc_pids + atc_pids
            prim_stages = np.array([0] * len(norm_pids) + [1] * len(ptc_pids) + [2] * len(atc_pids))
            prim_rna = np.array([float(emp_g.loc[p]) for p in prim_pids])
            fib_pids = [sp["patient_id"] for sp in FIBROBLAST_CONTROLS]
            ext_pids = [eid for eid, _ in EXTERNAL_ATC_FILES]

            M_norm = np.log2(np.vstack([mat_by_pid[p][2] for p in norm_pids]).clip(min=0.0) + 1e-4)
            M_ptc = np.log2(np.vstack([mat_by_pid[p][2] for p in ptc_pids]).clip(min=0.0) + 1e-4)
            M_atc = np.log2(np.vstack([mat_by_pid[p][2] for p in atc_pids]).clip(min=0.0) + 1e-4)
            M_prim = np.vstack([M_norm, M_ptc, M_atc])
            M_fib = np.log2(np.vstack([mat_by_pid[p][2] for p in fib_pids]).clip(min=0.0) + 1e-4)
            M_ext = np.log2(np.vstack([mat_by_pid[p][2] for p in ext_pids]).clip(min=0.0) + 1e-4)

            brows = []
            for b in range(n_bins):
                b_start = iv.start + b * bin_w
                b_end = b_start + bin_w
                b_mid = (b_start + b_end) // 2
                dist_tss = (b_mid - loc["tss"]) * (1 if loc["strand"] == "+" else -1)
                rho_st, p_st = spearmanr(prim_stages, M_prim[:, b])
                rho_rna, p_rna = spearmanr(M_prim[:, b], prim_rna)
                mw_atc = mannwhitneyu(M_atc[:, b], M_norm[:, b], alternative="less")
                mw_ext = mannwhitneyu(M_ext[:, b], M_norm[:, b], alternative="less")
                mw_fib = mannwhitneyu(M_norm[:, b], M_fib[:, b], alternative="greater")
                brows.append(
                    {
                        "gene": gene,
                        "bin_idx": b,
                        "chrom": loc["chrom"],
                        "start": b_start,
                        "end": b_end,
                        "mid": b_mid,
                        "dist_to_tss": int(dist_tss),
                        "normal_mean_log2": float(M_norm[:, b].mean()),
                        "ptc_mean_log2": float(M_ptc[:, b].mean()),
                        "atc_mean_log2": float(M_atc[:, b].mean()),
                        "ext_atc_mean_log2": float(M_ext[:, b].mean()),
                        "fib_mean_log2": float(M_fib[:, b].mean()),
                        "delta_atc_minus_norm": float(M_atc[:, b].mean() - M_norm[:, b].mean()),
                        "delta_ext_minus_norm": float(M_ext[:, b].mean() - M_norm[:, b].mean()),
                        "delta_norm_minus_fib": float(M_norm[:, b].mean() - M_fib[:, b].mean()),
                        "spearman_stage_rho": float(rho_st),
                        "spearman_stage_p": float(p_st),
                        "spearman_emp_rna_rho": float(rho_rna),
                        "spearman_emp_rna_p": float(p_rna),
                        "mw_atc_lt_norm_p": float(mw_atc.pvalue),
                        "mw_ext_lt_norm_p": float(mw_ext.pvalue),
                        "mw_norm_gt_fib_p": float(mw_fib.pvalue),
                    }
                )
            tdf = pd.DataFrame(brows)
            tdf.to_csv(out_csv, index=False)

        # Find strongest closing enhancers (highest empirical RNA rho AND negative ATC-Normal delta & open in Normal!)
        closing = tdf[(tdf["delta_atc_minus_norm"] < -0.25) & (tdf["normal_mean_log2"] > -5.5)].sort_values(
            ["delta_atc_minus_norm", "spearman_emp_rna_rho"], ascending=[True, False]
        )
        top_rna = tdf.sort_values("spearman_emp_rna_rho", ascending=False).head(5)
        nue_zone = tdf[(tdf["dist_to_tss"] >= -12000) & (tdf["dist_to_tss"] <= -7000)]
        print(f"\n  {gene} 512-tile scan: {len(closing)} bins with delta<-0.25 & open in Normal; top 5 by unseen RNA correlation:", flush=True)
        print(top_rna[["dist_to_tss", "start", "normal_mean_log2", "atc_mean_log2", "ext_atc_mean_log2", "delta_atc_minus_norm", "spearman_stage_rho", "spearman_emp_rna_rho"]].to_string(index=False), flush=True)
        if gene == "SLC5A5" and len(nue_zone):
            best_nue = nue_zone.sort_values("delta_atc_minus_norm").iloc[0]
            print(f"  SLC5A5 canonical NUE window (-12..-7 kb) strongest closing bin: dist={best_nue['dist_to_tss']}bp, delta_ATC={best_nue['delta_atc_minus_norm']:+.3f}, delta_ExtATC={best_nue['delta_ext_minus_norm']:+.3f}, stage_rho={best_nue['spearman_stage_rho']:+.3f}, RNA_rho={best_nue['spearman_emp_rna_rho']:+.3f}", flush=True)

        tile_summary[gene] = {
            "n_closing_open_bins": int(len(closing)),
            "top5_by_emp_rna": top_rna[["dist_to_tss", "start", "end", "normal_mean_log2", "atc_mean_log2", "ext_atc_mean_log2", "fib_mean_log2", "delta_atc_minus_norm", "delta_ext_minus_norm", "spearman_stage_rho", "spearman_emp_rna_rho", "mw_atc_lt_norm_p", "mw_ext_lt_norm_p"]].to_dict("records"),
            "top5_by_atc_closing": tdf.sort_values("delta_atc_minus_norm").head(5)[["dist_to_tss", "start", "end", "normal_mean_log2", "atc_mean_log2", "ext_atc_mean_log2", "fib_mean_log2", "delta_atc_minus_norm", "delta_ext_minus_norm", "spearman_stage_rho", "spearman_emp_rna_rho"]].to_dict("records"),
        }

    # AlphaGenome Atlas saturation scan over the TOP discovered SLC5A5 closing enhancer (plus canonical NUE -9.5 kb if distinct)
    slc_df = pd.read_csv(slc_tiles_csv)
    best_enh = slc_df[slc_df["dist_to_tss"].abs() > 500].sort_values("delta_atc_minus_norm").iloc[0]
    best_mid = int(best_enh["mid"])
    if atlas_nue_csv.exists() and not force:
        adf = pd.read_csv(atlas_nue_csv)
    else:
        ac = atlas.create(api_key)
        iv_enh = genome.Interval("chr19", best_mid - 200, best_mid + 201)
        print(f"  Querying AlphaGenome Atlas over top SLC5A5 distal closing enhancer ({iv_enh}, dist={int(best_enh['dist_to_tss'])}bp)...", flush=True)
        r_ch = api_call_with_retry(ac.query_interval, iv_enh, requested_scorers=["ATAC", "DNASE", "AVI_SCORE"], ontology_terms=["UBERON:0002046"], progress_bar=False, max_workers=4)
        r_rn = api_call_with_retry(ac.query_interval, iv_enh, requested_scorers=["RNA_SEQ"], ontology_terms=["UBERON:0002046"], gene_names=["SLC5A5"], progress_bar=False, max_workers=4)
        at = r_ch["ATAC"]
        adf = pd.DataFrame({"variant": at.obs["variant"].astype(str).values})
        adf["pos"] = adf["variant"].str.split(":").str[1].astype(int)
        adf["dist_to_tss"] = adf["pos"] - 17871939
        adf["thyroid_ATAC"] = np.asarray(at.X, dtype=np.float64).mean(axis=1)
        if "DNASE" in r_ch:
            dmap = dict(zip(r_ch["DNASE"].obs["variant"].astype(str), np.asarray(r_ch["DNASE"].X, dtype=np.float64).mean(axis=1)))
            adf["thyroid_DNASE"] = adf["variant"].map(dmap)
        if "AVI_SCORE" in r_ch:
            amap = dict(zip(r_ch["AVI_SCORE"].obs["variant"].astype(str), np.asarray(r_ch["AVI_SCORE"].X, dtype=np.float64).mean(axis=1)))
            adf["AVI_SCORE"] = adf["variant"].map(amap)
        if "RNA_SEQ" in r_rn and r_rn["RNA_SEQ"].n_obs > 0:
            rdf = pd.DataFrame({"variant": r_rn["RNA_SEQ"].obs["variant"].astype(str).values, "rna": np.asarray(r_rn["RNA_SEQ"].X, dtype=np.float64).mean(axis=1)})
            adf["thyroid_SLC5A5_RNA_SEQ"] = adf["variant"].map(rdf.groupby("variant")["rna"].mean().to_dict())
        else:
            adf["thyroid_SLC5A5_RNA_SEQ"] = np.nan
        adf.to_csv(atlas_nue_csv, index=False)

    top_enh_snvs = adf.reindex(adf["thyroid_ATAC"].abs().sort_values(ascending=False).index).head(5)
    print("  Top 5 Atlas thyroid variants in top SLC5A5 distal enhancer:", flush=True)
    print(top_enh_snvs[["variant", "dist_to_tss", "thyroid_ATAC", "thyroid_SLC5A5_RNA_SEQ", "AVI_SCORE"]].to_string(index=False), flush=True)

    tile_summary["slc5a5_top_distal_enhancer_atlas"] = {
        "enhancer_mid_chr19": best_mid,
        "enhancer_dist_to_tss": int(best_enh["dist_to_tss"]),
        "delta_atc_minus_norm": float(best_enh["delta_atc_minus_norm"]),
        "delta_ext_minus_norm": float(best_enh["delta_ext_minus_norm"]),
        "spearman_stage_rho": float(best_enh["spearman_stage_rho"]),
        "spearman_emp_rna_rho": float(best_enh["spearman_emp_rna_rho"]),
        "top5_atlas_snvs": top_enh_snvs.to_dict("records"),
    }
    return tile_summary


# ---------------------------------------------------------------------------
# PART 3: 71,831-Cell TME Surfaceome TI Screen x CellGemma x Tahoe x AG2 Chromatin
# ---------------------------------------------------------------------------

def run_part3_tme_surfaceome_and_ag2(
    client: dna_client.DnaClient,
    comp_df: pd.DataFrame,
    pat19_emp_df: pd.DataFrame,
    ext_emp_df: pd.DataFrame,
    gse19_raw_adatas: dict[str, ad.AnnData],
    ext_cond_raw_adatas: dict[str, ad.AnnData],
    out_dir: Path,
    max_workers: int = 4,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== PART 3: 71,831-Cell Microenvironment CAR-T Surfaceome TI x CellGemma x Tahoe x AG2 ===", flush=True)
    ti_csv = out_dir / "EXPLORATORY_study2b_surfaceome56_tme_ti.csv"
    cg_tahoe_csv = out_dir / "EXPLORATORY_study2b_surfaceome56_cellgemma_tahoe_drugs.csv"
    ag2_top5_csv = out_dir / "EXPLORATORY_study2b_top5_cart_ag2_chromatin.csv"

    # 3A. Build Therapeutic Index (TI) table across ALL 9 human compartments + 5 external ATC patients
    piv = comp_df.pivot(index="gene", columns="compartment", values="log2_cpm1")
    piv_det = comp_df.pivot(index="gene", columns="compartment", values="frac_detected")

    off_target_all7 = ["Normal_Epi", "Fibroblast", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]
    off_target_no_fib = ["Normal_Epi", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]

    ti_rows = []
    for g in PANEL56:
        role = "CAR_T_ADC_surface" if g in SURFACE_CAR_T_GENES else "MHC_I_or_Checkpoint"
        p_norm = pat19_emp_df[(pat19_emp_df["gene"] == g) & (pat19_emp_df["group"] == "Normal")]["log2_cpm1"].values
        p_ptc = pat19_emp_df[(pat19_emp_df["gene"] == g) & (pat19_emp_df["group"] == "PTC")]["log2_cpm1"].values
        p_atc = pat19_emp_df[(pat19_emp_df["gene"] == g) & (pat19_emp_df["group"] == "ATC")]["log2_cpm1"].values
        p_ext = ext_emp_df[ext_emp_df["gene"] == g]["log2_cpm1"].values

        atc_mean = float(np.mean(p_atc))
        ext_mean = float(np.mean(p_ext))
        norm_mean = float(np.mean(p_norm))
        ptc_mean = float(np.mean(p_ptc))
        mw_atc_norm = mannwhitneyu(p_atc, p_norm, alternative="two-sided")

        off_vals = {c: float(piv.loc[g, c]) for c in off_target_all7}
        worst_comp = max(off_vals, key=off_vals.get)
        worst_val = off_vals[worst_comp]
        worst_nofib_comp = max(off_target_no_fib, key=lambda c: off_vals[c])
        worst_nofib_val = off_vals[worst_nofib_comp]

        ti_rows.append(
            {
                "gene": g,
                "role": role,
                "gse19_normal_pat_mean": norm_mean,
                "gse19_ptc_pat_mean": ptc_mean,
                "gse19_atc_pat_mean": atc_mean,
                "gse19_atc_pooled": float(piv.loc[g, "ATC_Malignant"]),
                "gse19_atc_frac_det": float(piv_det.loc[g, "ATC_Malignant"]),
                "gse19_atc_n_ge4_of8": int((p_atc >= 4.0).sum()),
                "ext_atc5_pat_mean": ext_mean,
                "ext_atc5_n_ge4_of5": int((p_ext >= 4.0).sum()),
                "ext_diploid_tme": float(piv.loc[g, "Ext_Diploid_TME"]),
                "delta_ext_tumor_vs_tme": float(ext_mean - float(piv.loc[g, "Ext_Diploid_TME"])),
                "Fibroblast": off_vals["Fibroblast"],
                "Endothelial": off_vals["Endothelial"],
                "T_cell": off_vals["T_cell"],
                "NK_cell": off_vals["NK_cell"],
                "B_cell": off_vals["B_cell"],
                "Myeloid": off_vals["Myeloid"],
                "delta_atc_vs_normal": float(atc_mean - norm_mean),
                "mw_atc_vs_normal_p": float(mw_atc_norm.pvalue),
                "worst_offtarget_comp": worst_comp,
                "worst_offtarget_log2": float(worst_val),
                "TI_vs_MaxOffTarget": float(atc_mean - worst_val),
                "worst_nofib_comp": worst_nofib_comp,
                "TI_vs_MaxNoFib": float(atc_mean - worst_nofib_val),
            }
        )
    ti_df = pd.DataFrame(ti_rows).sort_values("TI_vs_MaxOffTarget", ascending=False).reset_index(drop=True)
    ti_df.to_csv(ti_csv, index=False)

    # Dual-cohort external replication across all 56 genes (GSE193581 ATC mean vs MD Anderson External ATC mean!)
    r_dual, p_dual = pearsonr(ti_df["gse19_atc_pat_mean"], ti_df["ext_atc5_pat_mean"])
    rho_dual, prho_dual = spearmanr(ti_df["gse19_atc_pat_mean"], ti_df["ext_atc5_pat_mean"])

    surf_only = ti_df[ti_df["role"] == "CAR_T_ADC_surface"]
    print(f"  Dual-cohort ATC expression concordance across 56 genes (GSE193581 n=8 vs MD Anderson n=5): r={r_dual:+.3f} (p={p_dual:.3e}), rho={rho_dual:+.3f}", flush=True)
    print("\n  Top 15 CAR-T/ADC Surface Targets Ranked by Strict Therapeutic Index (ATC minus WORST of all 7 healthy/stroma/immune compartments):", flush=True)
    cols_ti = ["gene", "gse19_atc_pat_mean", "ext_atc5_pat_mean", "gse19_normal_pat_mean", "Fibroblast", "Endothelial", "Myeloid", "T_cell", "worst_offtarget_comp", "TI_vs_MaxOffTarget", "TI_vs_MaxNoFib"]
    print(surf_only[cols_ti].head(15).to_string(index=False), flush=True)
    print("\n  Benchmark comparison (GPNMB, ICAM1, TSHR, SLC5A5, CD276, MSLN, TACSTD2, EPCAM, MUC1):", flush=True)
    print(surf_only[surf_only["gene"].isin(["GPNMB", "ICAM1", "TSHR", "SLC5A5", "CD276", "MSLN", "TACSTD2", "EPCAM", "MUC1", "TNFRSF12A", "PLAUR", "ITGB6"])][cols_ti].to_string(index=False), flush=True)

    # 3B. Cross-join ALL 56 genes with Study #1 142-drug Thyroid CellGemma + Real 45-Line Tahoe-100M!
    raw_dfs = [
        pd.read_csv("results/tierA_runpod/cellgemma_raw_outputs.csv", usecols=["cell_line", "drug_id", "drug_name", "rep", "raw_text"]),
        pd.read_csv("results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv", usecols=["cell_line", "drug_id", "drug_name", "rep", "raw_text"]),
    ]
    raw = pd.concat(raw_dfs, ignore_index=True)
    raw = raw[~raw["drug_name"].astype(str).str.upper().str.contains("DMSO")].copy()
    raw["drug_id_str"] = raw["drug_id"].astype(str)

    p56_set = set(PANEL56)
    counts_up = {}
    counts_dn = {}
    counts_tot = {}
    for did, dname, txt in zip(raw["drug_id_str"].values, raw["drug_name"].values, raw["raw_text"].values):
        key = (did, dname)
        counts_tot[key] = counts_tot.get(key, 0) + 1
        seen_u, seen_d = set(), set()
        for sign, g in TOKEN_RE.findall(str(txt)):
            if g in p56_set:
                if sign == "+" and g not in seen_u:
                    seen_u.add(g)
                    counts_up[(key, g)] = counts_up.get((key, g), 0) + 1
                elif sign == "-" and g not in seen_d:
                    seen_d.add(g)
                    counts_dn[(key, g)] = counts_dn.get((key, g), 0) + 1

    cg_rows = []
    for key, n_gen in counts_tot.items():
        did, dname = key
        for g in PANEL56:
            nu = counts_up.get((key, g), 0)
            nd = counts_dn.get((key, g), 0)
            cg_rows.append(
                {"gdsc_drug_id_str": did, "drug_name": dname, "gene": g, "n_gens": n_gen, "n_up": nu, "n_down": nd, "net_rate": (nu - nd) / n_gen}
            )
    cg_df = pd.DataFrame(cg_rows)

    # Load 45-line Tahoe-100M for exact cross-validation on overlapping drugs
    npz = np.load(TAHOE_NPZ, allow_pickle=True)
    t_genes = list(npz["genes"])
    jid_to_row = {int(j): i for i, j in enumerate(npz["job_id"])}
    lfc_mat = npz["lfc"]
    m5 = pd.read_csv("results/EXPLORATORY_tahoe_gdsc2_ceiling/EXPLORATORY_tahoe_gdsc2_measured_scores.csv")
    m5 = m5[m5["is_5uM_cohort"] == True].copy()
    m5["gdsc_drug_id_str"] = m5["gdsc_drug_id"].astype(str)

    tahoe_rows = []
    for g in PANEL56:
        if g not in t_genes:
            continue
        gi = t_genes.index(g)
        vals = np.array([float(lfc_mat[jid_to_row[int(j)], gi]) for j in m5["job_id"]], dtype=np.float64)
        tmp = m5[["gdsc_drug_id_str", "gdsc_drug_name"]].copy()
        tmp["lfc"] = vals
        for did, grp in tmp.groupby("gdsc_drug_id_str"):
            tahoe_rows.append({"gdsc_drug_id_str": did, "gene": g, "tahoe45_mean_lfc": float(grp["lfc"].mean()), "tahoe45_frac_pos": float((grp["lfc"] > 0).mean())})
    tahoe_df = pd.DataFrame(tahoe_rows)
    cg_t = cg_df.merge(tahoe_df, on=["gdsc_drug_id_str", "gene"], how="left")

    # Summarize per-gene best drug + Tahoe-45 validation correlation
    drug_summary_rows = []
    for g in PANEL56:
        sub_all = cg_df[cg_df["gene"] == g].sort_values(["net_rate", "n_up"], ascending=False)
        top3 = sub_all.head(3)
        top_str = "; ".join(f"{r.drug_name} ({r.n_up}/{r.n_gens})" for _, r in top3.iterrows() if r.n_up > 0)
        sub_ov = cg_t[(cg_t["gene"] == g) & cg_t["tahoe45_mean_lfc"].notna() & (~cg_t["drug_name"].isin(POL2_SHUTDOWN_DRUGS))]
        if len(sub_ov) >= 10 and sub_ov["net_rate"].std() > 0:
            rho_t, p_t = spearmanr(sub_ov["net_rate"], sub_ov["tahoe45_mean_lfc"])
        else:
            rho_t, p_t = float("nan"), float("nan")
        palbo_row = sub_all[sub_all["drug_name"] == "Palbociclib"]
        palbo_up = int(palbo_row["n_up"].iloc[0]) if len(palbo_row) else 0
        palbo_tahoe = cg_t[(cg_t["gene"] == g) & (cg_t["drug_name"] == "Palbociclib")]["tahoe45_mean_lfc"]
        drug_summary_rows.append(
            {
                "gene": g,
                "max_drug_name": str(top3.iloc[0]["drug_name"]) if len(top3) else "",
                "max_drug_n_up": int(top3.iloc[0]["n_up"]) if len(top3) else 0,
                "max_drug_net_rate": float(top3.iloc[0]["net_rate"]) if len(top3) else 0.0,
                "top3_cellgemma_drugs": top_str,
                "palbociclib_n_up_of39": palbo_up,
                "palbociclib_tahoe45_lfc": float(palbo_tahoe.iloc[0]) if len(palbo_tahoe) and pd.notna(palbo_tahoe.iloc[0]) else float("nan"),
                "tahoe45_crossval_rho_nopol2": float(rho_t),
                "tahoe45_crossval_p_nopol2": float(p_t),
            }
        )
    drug_summ_df = pd.DataFrame(drug_summary_rows)
    ti_drug_df = ti_df.merge(drug_summ_df, on="gene", how="left")
    ti_drug_df.to_csv(cg_tahoe_csv, index=False)

    # 3C. Strictly Masked AlphaGenome 2 Chromatin Verification on Top 5 Cleanest ATC-Selective CAR-T Targets!
    # Selection rule (transparent, algorithmic): top 5 CAR-T/ADC surface targets with gse19_atc_pat_mean >= 4.0
    # AND ext_atc5_pat_mean >= 4.0 AND delta_atc_vs_normal > 0.5, ranked by TI_vs_MaxOffTarget!
    cand_pool = surf_only[
        (surf_only["gse19_atc_pat_mean"] >= 4.0)
        & (surf_only["ext_atc5_pat_mean"] >= 4.0)
        & (surf_only["delta_atc_vs_normal"] > 0.5)
    ].sort_values("TI_vs_MaxOffTarget", ascending=False)
    top5_genes = cand_pool["gene"].head(5).tolist()
    print(f"\n  Algorithmically selected Top 5 ATC-selective CAR-T targets for strictly-masked AG2 chromatin check: {top5_genes}", flush=True)

    top5_loci = fetch_ensembl_loci(top5_genes)
    top5_ensgs = {l["ensembl_id"] for l in top5_loci}

    # Build 37 strictly-masked conditioning objects (19 primary + 5 Ext ATC + 4 Fib + 3 Endo + 3 Myel + 3 Tcell)
    ag2_groups = (
        [(sp["patient_id"], sp["group"], sp["stage_code"], mask_arbitrary_ensgs(gse19_raw_adatas[sp["patient_id"]], top5_ensgs)) for sp in PRIMARY_COHORT]
        + [(eid, "Ext_ATC", 3, mask_arbitrary_ensgs(ext_cond_raw_adatas[eid], top5_ensgs)) for eid, _ in EXTERNAL_ATC_FILES]
        + [(sp["patient_id"], "Fibroblast", -1, mask_arbitrary_ensgs(gse19_raw_adatas[sp["patient_id"]], top5_ensgs)) for sp in FIBROBLAST_CONTROLS]
        + [(sp["patient_id"], sp["group"], -2, mask_arbitrary_ensgs(gse19_raw_adatas[sp["patient_id"]], top5_ensgs)) for sp in EXTRA_TME_CONTROLS]
    )

    if ag2_top5_csv.exists() and not force:
        ag2_df = pd.read_csv(ag2_top5_csv)
    else:
        print(f"  Running {len(ag2_groups) * len(top5_loci)} strictly-masked AG2 predict_interval calls across 37 human tumor & TME states...", flush=True)
        def _pred_cart(loc, item):
            pid, grp, sc, adm = item
            seq_len = getattr(dna_client, loc["seq_len_key"])
            iv = genome.Interval(loc["chrom"], loc["start"], loc["end"]).resize(seq_len)
            tss_rel = loc["tss"] - iv.start
            prom_lo, prom_hi = max(0, tss_rel - 500), min(iv.width, tss_rel + 500)
            pred = api_call_with_retry(
                client.predict_interval,
                interval=iv,
                requested_outputs=[dna_output.OutputType.SC_GENE_EXPRESSION_DENOISED, dna_output.OutputType.SC_ATAC],
                cell_conditioning=adm,
                cell_condition_name=f"{pid}_mask5",
                sleep_after=0.04,
            )
            ged = pred.sc_gene_expression_denoised.to_anndata()
            gm = ged.obs["gene_name"] == loc["gene"]
            sm = ged.var["strand"] == loc["strand"]
            sc_expr = float(ged.X[gm.values][:, sm.values].mean()) if (gm.any() and sm.any()) else float("nan")
            sc_atac = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean())
            return {
                "patient_id": pid,
                "group": grp,
                "stage_code": int(sc),
                "gene": loc["gene"],
                "ensembl_id": loc["ensembl_id"],
                "strictly_masked_top5": True,
                "ag2_sc_atac_prom_mean": sc_atac,
                "log2_sc_atac_prom": float(np.log2(max(0.0, sc_atac) + 1e-4)),
                "ag2_sc_expr_denoised": sc_expr,
                "log2_sc_expr_denoised": float(np.log2(max(0.0, sc_expr) + 1e-4)),
            }

        arows = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_pred_cart, loc, it) for loc in top5_loci for it in ag2_groups]
            for fut in concurrent.futures.as_completed(futs):
                arows.append(fut.result())
        ag2_df = pd.DataFrame(arows).sort_values(["gene", "stage_code", "patient_id"])
        ag2_df.to_csv(ag2_top5_csv, index=False)

    # Summarize AG2 chromatin specificity for Top 5 CAR-T targets
    top5_ag2_stats = []
    for g in top5_genes:
        sub = ag2_df[ag2_df["gene"] == g]
        g_means = sub.groupby("group")["log2_sc_atac_prom"].mean().to_dict()
        v_norm = sub[sub["group"] == "Normal"]["log2_sc_atac_prom"].values
        v_atc = sub[sub["group"] == "ATC"]["log2_sc_atac_prom"].values
        v_ext = sub[sub["group"] == "Ext_ATC"]["log2_sc_atac_prom"].values
        v_tme = sub[sub["group"].isin(["Normal", "Fibroblast", "Endothelial", "Myeloid", "T_cell"])]["log2_sc_atac_prom"].values
        mw_atc_norm = mannwhitneyu(v_atc, v_norm, alternative="greater")
        mw_ext_norm = mannwhitneyu(v_ext, v_norm, alternative="greater")
        mw_atc_tme = mannwhitneyu(np.concatenate([v_atc, v_ext]), v_tme, alternative="greater")
        # Zero-shot validation against unseen empirical RNA across 19 GSE193581 + 5 Ext ATC = 24 patients!
        emp_comb = pd.concat(
            [
                pat19_emp_df[pat19_emp_df["gene"] == g][["patient_id", "log2_cpm1"]],
                ext_emp_df[ext_emp_df["gene"] == g][["patient_id", "log2_cpm1"]],
            ],
            ignore_index=True,
        )
        m24 = sub[sub["group"].isin(["Normal", "PTC", "ATC", "Ext_ATC"])].merge(emp_comb, on="patient_id", how="inner")
        rho_val_a, p_val_a = spearmanr(m24["log2_sc_atac_prom"], m24["log2_cpm1"])
        rho_val_e, p_val_e = spearmanr(m24["log2_sc_expr_denoised"], m24["log2_cpm1"])
        top5_ag2_stats.append(
            {
                "gene": g,
                "group_mean_log2_sc_atac": {k: float(v) for k, v in g_means.items()},
                "delta_atc_vs_normal_atac": float(g_means["ATC"] - g_means["Normal"]),
                "delta_ext_vs_normal_atac": float(g_means["Ext_ATC"] - g_means["Normal"]),
                "mw_atc_gt_norm_p": float(mw_atc_norm.pvalue),
                "mw_ext_gt_norm_p": float(mw_ext_norm.pvalue),
                "mw_all13atc_gt_all_tme_p": float(mw_atc_tme.pvalue),
                "val24_masked_atac_vs_rna_rho": float(rho_val_a),
                "val24_masked_atac_vs_rna_p": float(p_val_a),
                "val24_masked_expr_vs_rna_rho": float(rho_val_e),
                "val24_masked_expr_vs_rna_p": float(p_val_e),
            }
        )
    print("\n  Strictly-Masked AG2 Chromatin Verification of Top 5 ATC-Selective CAR-T Targets (13 ATC vs Normal/Fib/Endo/Myel/Tcell):", flush=True)
    for st in top5_ag2_stats:
        gm = st["group_mean_log2_sc_atac"]
        print(
            f"    {st['gene']:10s}: ATC={gm['ATC']:+.2f}, ExtATC={gm['Ext_ATC']:+.2f} vs Norm={gm['Normal']:+.2f}, Fib={gm['Fibroblast']:+.2f}, Endo={gm['Endothelial']:+.2f}, Myel={gm['Myeloid']:+.2f}, T={gm['T_cell']:+.2f} "
            f"| 13ATC>TME p={st['mw_all13atc_gt_all_tme_p']:.4g} | Val24 ATAC ρ={st['val24_masked_atac_vs_rna_rho']:+.2f} (EXPR ρ={st['val24_masked_expr_vs_rna_rho']:+.2f})",
            flush=True,
        )

    return {
        "dual_cohort_56gene_pearson_r": float(r_dual),
        "dual_cohort_56gene_pearson_p": float(p_dual),
        "dual_cohort_56gene_spearman_rho": float(rho_dual),
        "top5_selected_cart_targets": top5_genes,
        "top10_surface_targets_by_TI": ti_drug_df[ti_drug_df["role"] == "CAR_T_ADC_surface"].head(10).to_dict("records"),
        "top5_ag2_chromatin_verification": top5_ag2_stats,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Study #2B: External ATC Replication + SLC5A5 Enhancer Scan + 71k-Cell CAR-T TI Discovery")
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
    data["ext_inv_df"].to_csv(args.out_dir / "EXPLORATORY_study2b_ext_atc5_inventory.csv", index=False)
    data["comp_df"].to_csv(args.out_dir / "EXPLORATORY_study2b_tme9_compartment_expression.csv", index=False)

    client = dna_client.create(api_key)
    p1 = run_part1_external_replication(
        client, data["ext_enc_adatas"], data["ext_cond_raw_adatas"], data["ext_emp_df"], args.out_dir, max_workers=args.max_workers, force=args.force
    )
    p2 = run_part2_slc5a5_enhancer_scan(
        client, api_key, data["gse19_raw_adatas"], data["ext_cond_raw_adatas"], data["pat19_emp_df"], args.out_dir, max_workers=args.max_workers, force=args.force
    )
    p3 = run_part3_tme_surfaceome_and_ag2(
        client, data["comp_df"], data["pat19_emp_df"], data["ext_emp_df"], data["gse19_raw_adatas"], data["ext_cond_raw_adatas"], args.out_dir, max_workers=args.max_workers, force=args.force
    )

    summary = {
        "status": "EXPLORATORY_STUDY2B_ONLY",
        "alphagenome_version": "2.1.0",
        "ml_models_trained_on_ag2": 0,
        "elapsed_seconds": round(time.time() - t0, 1),
        "part1_external_atc5_replication": p1,
        "part2_slc5a5_and_pax8_enhancer_scan": p2,
        "part3_71k_tme_surfaceome_and_ag2": p3,
    }
    with open(args.out_dir / "EXPLORATORY_study2b_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] EXPLORATORY Study #2B finished cleanly in {summary['elapsed_seconds']}s -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
