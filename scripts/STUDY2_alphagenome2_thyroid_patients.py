#!/usr/bin/env python3
"""
STUDY #2 (PRE-REGISTERED): Zero-Shot Chromatin & Regulatory Modeling of Primary
Human Thyroid Cancer Dedifferentiation (GSE193581) with Google DeepMind
AlphaGenome 2 (v2.1.0) & AlphaGenome Atlas.

Locked pre-registration: notes/PREREG_ALPHAGENOME2.md
Pre-registration SHA-256: notes/STUDY2_PREREG_SHA256.txt
Study #1 frozen files (FROZEN_SHA256SUMS.txt): 100% untouched.

Compliance & rigor:
  - $0.00 CPU-only via free non-commercial AlphaGenome 2 & Atlas APIs + NCBI GEO.
  - ZERO ML models trained on AlphaGenome outputs (parameter-free geometry & stats).
  - STRICT MASKED-GENE ABLATION in Aims 2 & 3: all 13 target panel genes are
    strictly zeroed out in adata.X (assert masked_umi_sum == 0) before every
    cell_conditioning= API call, guaranteeing zero target-gene input leakage.
  - Strictly basic computational biology research; zero clinical/treatment claims.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
import time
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

# ---------------------------------------------------------------------------
# Locked Study #2 Cohort & Genomic Definitions (notes/PREREG_ALPHAGENOME2.md)
# ---------------------------------------------------------------------------

SCRATCH_GEO = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study2_thyroid_sc"
)
GENE_META_PATH = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/ag2_gate0_cache/gene_metadata.parquet"
)
DEFAULT_OUT_DIR = Path("results/STUDY2_alphagenome2_thyroid_patients")

# Locked primary patient cohort (N = 19 independent human patients with n >= 20 target cells)
PRIMARY_COHORT: list[dict[str, Any]] = [
    # Normal Thyroid Follicular (stage_code = 0, n = 5)
    {"patient_id": "NORM03", "group": "Normal", "stage_code": 0, "target_celltype": "Epithelial cell", "umi_file": "GSM5814577_NORM03_UMI.txt.gz", "pair_id": "PAIR_03"},
    {"patient_id": "NORM07", "group": "Normal", "stage_code": 0, "target_celltype": "Epithelial cell", "umi_file": "GSM5814582_NORM07_UMI.txt.gz", "pair_id": "PAIR_07"},
    {"patient_id": "NORM18", "group": "Normal", "stage_code": 0, "target_celltype": "Epithelial cell", "umi_file": "GSM5814593_NORM18_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "NORM19", "group": "Normal", "stage_code": 0, "target_celltype": "Epithelial cell", "umi_file": "GSM5814594_NORM19_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "NORM20", "group": "Normal", "stage_code": 0, "target_celltype": "Epithelial cell", "umi_file": "GSM5814595_NORM20_UMI.txt.gz", "pair_id": ""},
    # Papillary Thyroid Carcinoma (stage_code = 1, n = 6)
    {"patient_id": "PTC01", "group": "PTC", "stage_code": 1, "target_celltype": "Malignant cell", "umi_file": "GSM5814574_PTC01_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "PTC03", "group": "PTC", "stage_code": 1, "target_celltype": "Malignant cell", "umi_file": "GSM5814576_PTC03_UMI.txt.gz", "pair_id": "PAIR_03"},
    {"patient_id": "PTC04", "group": "PTC", "stage_code": 1, "target_celltype": "Malignant cell", "umi_file": "GSM5814578_PTC04_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "PTC05", "group": "PTC", "stage_code": 1, "target_celltype": "Malignant cell", "umi_file": "GSM5814579_PTC05_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "PTC06", "group": "PTC", "stage_code": 1, "target_celltype": "Malignant cell", "umi_file": "GSM5814580_PTC06_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "PTC07", "group": "PTC", "stage_code": 1, "target_celltype": "Malignant cell", "umi_file": "GSM5814581_PTC07_UMI.txt.gz", "pair_id": "PAIR_07"},
    # Anaplastic Thyroid Carcinoma (stage_code = 2, n = 8)
    {"patient_id": "ATC08", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814583_ATC08_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC09", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814584_ATC09_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC10", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814585_ATC10_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC11", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814586_ATC11_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC12", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814587_ATC12_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC13", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814588_ATC13_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC14", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814589_ATC14_UMI.txt.gz", "pair_id": ""},
    {"patient_id": "ATC15", "group": "ATC", "stage_code": 2, "target_celltype": "Malignant cell", "umi_file": "GSM5814590_ATC15_UMI.txt.gz", "pair_id": ""},
]

# Same-organ stromal negative controls (n = 4 patients with >= 100 Fibroblast cells)
FIBROBLAST_CONTROLS: list[dict[str, Any]] = [
    {"patient_id": "ATC09_Fib", "source_sample": "ATC09", "group": "Fibroblast", "stage_code": -1, "target_celltype": "Fibroblast", "umi_file": "GSM5814584_ATC09_UMI.txt.gz", "pair_id": "", "bc_prefix_fix": None},
    {"patient_id": "ATC13_Fib", "source_sample": "ATC13", "group": "Fibroblast", "stage_code": -1, "target_celltype": "Fibroblast", "umi_file": "GSM5814588_ATC13_UMI.txt.gz", "pair_id": "", "bc_prefix_fix": None},
    {"patient_id": "PTC01_Fib", "source_sample": "PTC01", "group": "Fibroblast", "stage_code": -1, "target_celltype": "Fibroblast", "umi_file": "GSM5814574_PTC01_UMI.txt.gz", "pair_id": "", "bc_prefix_fix": None},
    {"patient_id": "ATC18T_Fib", "source_sample": "ATC18T", "group": "Fibroblast", "stage_code": -1, "target_celltype": "Fibroblast", "umi_file": "GSM5814592_ATC18_UMI.txt.gz", "pair_id": "", "bc_prefix_fix": ("ATC18_", "ATC18T_")},
]

BULK_ATC_LINES = ["8505C", "8305C", "BHT-101", "CAL-62"]

# Locked 13 Ensembl-GRCh38-verified genomic loci (PREREG_ALPHAGENOME2.md Section 3)
LOCKED_LOCI: list[dict[str, Any]] = [
    # 7 Canonical Thyroid Differentiation Score (TDS) Loci — H2a
    {"gene": "SLC5A5", "panel": "H2a_TDS", "ensembl_id": "ENSG00000105641", "chrom": "chr19", "start": 17871939, "end": 17895174, "strand": "+", "tss": 17871939, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "TG", "panel": "H2a_TDS", "ensembl_id": "ENSG00000042832", "chrom": "chr8", "start": 132866953, "end": 133134903, "strand": "+", "tss": 132866953, "seq_len_key": "SEQUENCE_LENGTH_500KB"},
    {"gene": "TPO", "panel": "H2a_TDS", "ensembl_id": "ENSG00000115705", "chrom": "chr2", "start": 1373933, "end": 1543711, "strand": "+", "tss": 1373933, "seq_len_key": "SEQUENCE_LENGTH_500KB"},
    {"gene": "TSHR", "panel": "H2a_TDS", "ensembl_id": "ENSG00000165409", "chrom": "chr14", "start": 80954989, "end": 81146306, "strand": "+", "tss": 80954989, "seq_len_key": "SEQUENCE_LENGTH_500KB"},
    {"gene": "FOXE1", "panel": "H2a_TDS", "ensembl_id": "ENSG00000178919", "chrom": "chr9", "start": 97853226, "end": 97856717, "strand": "+", "tss": 97853226, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "NKX2-1", "panel": "H2a_TDS", "ensembl_id": "ENSG00000136352", "chrom": "chr14", "start": 36516392, "end": 36521149, "strand": "-", "tss": 36521149, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "PAX8", "panel": "H2a_TDS", "ensembl_id": "ENSG00000125618", "chrom": "chr2", "start": 113215997, "end": 113279001, "strand": "-", "tss": 113279001, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    # 5 CAR-T Surfaceome & Antigen Presentation Loci — H2b
    {"gene": "GPNMB", "panel": "H2b_Immune", "ensembl_id": "ENSG00000136235", "chrom": "chr7", "start": 23235967, "end": 23275111, "strand": "+", "tss": 23235967, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "ICAM1", "panel": "H2b_Immune", "ensembl_id": "ENSG00000090339", "chrom": "chr19", "start": 10271093, "end": 10286617, "strand": "+", "tss": 10271093, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "HLA-A", "panel": "H2b_Immune", "ensembl_id": "ENSG00000206503", "chrom": "chr6", "start": 29941260, "end": 29949606, "strand": "+", "tss": 29941260, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "B2M", "panel": "H2b_Immune", "ensembl_id": "ENSG00000166710", "chrom": "chr15", "start": 44711253, "end": 44718851, "strand": "+", "tss": 44711253, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    {"gene": "CD274", "panel": "H2b_Immune", "ensembl_id": "ENSG00000120217", "chrom": "chr9", "start": 5450503, "end": 5470566, "strand": "+", "tss": 5450503, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
    # 1 Telomerase Somatic Driver Locus — H3
    {"gene": "TERT", "panel": "H3_TERT", "ensembl_id": "ENSG00000164362", "chrom": "chr5", "start": 1253147, "end": 1295086, "strand": "-", "tss": 1295086, "seq_len_key": "SEQUENCE_LENGTH_100KB"},
]

TDS_GENES = [l["gene"] for l in LOCKED_LOCI if l["panel"] == "H2a_TDS"]
IMMUNE_GENES = [l["gene"] for l in LOCKED_LOCI if l["panel"] == "H2b_Immune"]
ALL_PANEL_GENES = [l["gene"] for l in LOCKED_LOCI]
ALL_PANEL_ENSGS = {l["ensembl_id"] for l in LOCKED_LOCI}

ATLAS_SCAN_GENES = ["TERT", "SLC5A5", "FOXE1", "GPNMB"]


# ---------------------------------------------------------------------------
# Helpers: Retry, Stats, Masking, Data Loading
# ---------------------------------------------------------------------------

def api_call_with_retry(fn, *args, max_retries: int = 6, sleep_after: float = 0.05, **kwargs):
    delay = 1.5
    for attempt in range(1, max_retries + 1):
        try:
            res = fn(*args, **kwargs)
            if sleep_after > 0:
                time.sleep(sleep_after)
            return res
        except Exception as e:
            if attempt == max_retries:
                raise
            print(f"    [retry {attempt}/{max_retries}] {type(e).__name__}: {str(e)[:140]} — sleeping {delay:.1f}s", flush=True)
            time.sleep(delay)
            delay = min(delay * 2.0, 20.0)


def holm_bonferroni(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=np.float64)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, float(pvals[idx]) * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return [float(x) for x in adj]


def cosine_sim(a: np.ndarray, b: np.ndarray) -> float:
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na == 0.0 or nb == 0.0:
        return float("nan")
    return float(np.dot(a, b) / (na * nb))


def centroid_permutation_test(A: np.ndarray, B: np.ndarray, n_perm: int = 10000, seed: int = 42) -> dict[str, float]:
    """Patient-level permutation test on Euclidean centroid distance + LOO nearest-centroid bal acc."""
    ca = A.mean(axis=0)
    cb = B.mean(axis=0)
    obs_euc = float(np.linalg.norm(ca - cb))
    obs_cos = cosine_sim(ca, cb)

    X = np.vstack([A, B])
    na, nb = len(A), len(B)
    n_tot = na + nb
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(n_tot)
        d = float(np.linalg.norm(X[perm[:na]].mean(axis=0) - X[perm[na:]].mean(axis=0)))
        if d >= obs_euc - 1e-12:
            ge += 1
    perm_p = float((ge + 1) / (n_perm + 1))

    # Leave-one-patient-out nearest-centroid balanced accuracy
    y = np.array([0] * na + [1] * nb)
    correct_a = 0
    correct_b = 0
    for i in range(n_tot):
        mask = np.ones(n_tot, dtype=bool)
        mask[i] = False
        ca_loo = X[mask & (y == 0)].mean(axis=0)
        cb_loo = X[mask & (y == 1)].mean(axis=0)
        pred = 0 if np.linalg.norm(X[i] - ca_loo) <= np.linalg.norm(X[i] - cb_loo) else 1
        if y[i] == 0 and pred == 0:
            correct_a += 1
        elif y[i] == 1 and pred == 1:
            correct_b += 1
    bal_acc = 0.5 * (correct_a / na + correct_b / nb)
    return {
        "n_a": int(na),
        "n_b": int(nb),
        "centroid_euclidean": obs_euc,
        "centroid_cosine": obs_cos,
        "loo_patient_bal_acc": float(bal_acc),
        "perm_p_10000": perm_p,
    }


def subsample_adata(adata: ad.AnnData, max_cells: int, seed: int = 42) -> ad.AnnData:
    if adata.n_obs <= max_cells:
        return adata.copy()
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(adata.n_obs, size=max_cells, replace=False))
    return adata[idx].copy()


def mask_panel_genes(adata: ad.AnnData) -> tuple[ad.AnnData, int]:
    """Strictly zero out ALL 13 Study #2 target panel genes in adata.X."""
    masked = adata.copy()
    tmask = np.array([eid in ALL_PANEL_ENSGS for eid in masked.var_names], dtype=bool)
    n_masked_cols = int(tmask.sum())
    assert n_masked_cols == len(LOCKED_LOCI), f"Expected 13 masked panel columns, got {n_masked_cols}"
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
    assert rem == 0.0, f"Leakage check failed! Masked UMI sum = {rem}"
    return masked, n_masked_cols


def load_gene_metadata() -> tuple[pd.DataFrame, dict[str, int], np.ndarray, np.ndarray]:
    gm = pd.read_parquet(GENE_META_PATH)
    gm_valid = gm[gm["ensembl_id"].astype(str).str.startswith("ENSG")].drop_duplicates("gene_symbol").reset_index(drop=True)
    ensg_names = gm_valid["ensembl_id"].astype(str).values
    sym_names = gm_valid["gene_symbol"].astype(str).values
    sym_to_col = {s: i for i, s in enumerate(sym_names)}
    # Verify all 13 locked panel genes are present with exact Ensembl IDs
    for loc in LOCKED_LOCI:
        c = sym_to_col.get(loc["gene"])
        assert c is not None and ensg_names[c] == loc["ensembl_id"], f"Gene map mismatch for {loc['gene']}"
    return gm_valid, sym_to_col, ensg_names, sym_names


def load_gse193581_cohorts(
    sym_to_col: dict[str, int],
    ensg_names: np.ndarray,
    sym_names: np.ndarray,
    max_encode_cells: int = 128,
    max_cond_cells: int = 64,
) -> tuple[dict[str, ad.AnnData], dict[str, ad.AnnData], pd.DataFrame, pd.DataFrame]:
    """
    Memory-safe single-pass streaming loader for all 23 locked GSE193581 groups
    (19 primary patients + 4 Fibroblast controls).
    Computes:
      - Full-patient empirical pseudobulk RNA across 100% of annotated target cells
      - encode_adatas (<= 128 cells, unmasked, seed=42)
      - cond_masked_adatas (<= 64 cells, STRICTLY 13-gene-masked, seed=42)
    """
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    all_specs = PRIMARY_COHORT + FIBROBLAST_CONTROLS

    # Group specs by umi_file so files like PTC01/ATC09/ATC13 (used for both Malignant and Fibroblast) are read only ONCE!
    by_file: dict[str, list[dict[str, Any]]] = {}
    for sp in all_specs:
        by_file.setdefault(sp["umi_file"], []).append(sp)

    n_genes = len(ensg_names)
    panel_cols = {loc["gene"]: sym_to_col[loc["gene"]] for loc in LOCKED_LOCI}

    encode_adatas: dict[str, ad.AnnData] = {}
    cond_masked_adatas: dict[str, ad.AnnData] = {}
    inv_rows: list[dict[str, Any]] = []
    emp_rows: list[dict[str, Any]] = []

    print(f"=== Loading GSE193581 ({len(all_specs)} cohort groups from {len(by_file)} UMI files) ===", flush=True)
    for fidx, (umi_file, specs) in enumerate(sorted(by_file.items()), 1):
        fpath = SCRATCH_GEO / "raw" / umi_file
        t0 = time.time()
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")

            # Prepare target column indices for each spec sharing this file
            spec_state = {}
            for sp in specs:
                pid = sp["patient_id"]
                src_sample = sp.get("source_sample", pid)
                pfx = sp.get("bc_prefix_fix")
                mapped_bcs = [b.replace(pfx[0], pfx[1], 1) for b in raw_bcs] if pfx else raw_bcs
                target_set = set(ann[(ann["sample ID"] == src_sample) & (ann["celltype"] == sp["target_celltype"])].index)
                col_indices = np.array([i for i, b in enumerate(mapped_bcs) if b in target_set], dtype=np.int32)
                assert len(col_indices) >= 20, f"Too few cells for {pid}: {len(col_indices)}"

                # Deterministic subsample indices (within col_indices) for encode (<=128) & cond (<=64)
                rng_enc = np.random.default_rng(42)
                n_all = len(col_indices)
                enc_local = np.sort(rng_enc.choice(n_all, size=min(max_encode_cells, n_all), replace=False))
                enc_file_cols = col_indices[enc_local]

                spec_state[pid] = {
                    "spec": sp,
                    "all_file_cols": col_indices,
                    "enc_file_cols": enc_file_cols,
                    "enc_bcs": [mapped_bcs[i] for i in enc_file_cols],
                    "n_all": n_all,
                    "total_umi_all": np.zeros(n_all, dtype=np.int64),
                    "panel_umi_all": {g: np.zeros(n_all, dtype=np.int64) for g in ALL_PANEL_GENES},
                    "enc_rows": [],
                    "enc_cols": [],
                    "enc_vals": [],
                    "genes_mapped": 0,
                }

            # Stream gene rows once!
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gene_sym = line[:tab]
                g_col = sym_to_col.get(gene_sym)
                if g_col is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                for pid, st in spec_state.items():
                    st["genes_mapped"] += 1
                    sub_all = vals[st["all_file_cols"]]
                    st["total_umi_all"] += sub_all
                    if gene_sym in panel_cols:
                        st["panel_umi_all"][gene_sym] += sub_all
                    sub_enc = vals[st["enc_file_cols"]]
                    nz = np.nonzero(sub_enc)[0]
                    if len(nz):
                        st["enc_rows"].extend(nz.tolist())
                        st["enc_cols"].extend([g_col] * len(nz))
                        st["enc_vals"].extend(sub_enc[nz].tolist())

        # Finalize AnnData & empirical pseudobulk for each spec in this file
        for pid, st in spec_state.items():
            sp = st["spec"]
            n_enc = len(st["enc_file_cols"])
            X_enc = sparse.csr_matrix(
                (np.array(st["enc_vals"], dtype=np.int32), (st["enc_rows"], st["enc_cols"])),
                shape=(n_enc, n_genes),
            )
            var_df = pd.DataFrame({"gene_symbol": sym_names}, index=pd.Index(ensg_names, name="ensembl_id"))
            obs_df = pd.DataFrame(
                {"patient_id": pid, "group": sp["group"], "stage_code": sp["stage_code"], "celltype": sp["target_celltype"]},
                index=pd.Index(st["enc_bcs"], name="barcode"),
            )
            ad_enc = ad.AnnData(X=X_enc, obs=obs_df, var=var_df)
            encode_adatas[pid] = ad_enc

            # Conditioned AnnData: subsample <= 64 cells from encode_adata (deterministic seed=42) & STRICTLY MASK 13 genes!
            ad_cond_raw = subsample_adata(ad_enc, max_cells=max_cond_cells, seed=42)
            ad_cond_masked, n_masked = mask_panel_genes(ad_cond_raw)
            cond_masked_adatas[pid] = ad_cond_masked

            total_umis = st["total_umi_all"]
            tot_umi_sum = int(total_umis.sum())
            enc_umis = np.asarray(X_enc.sum(axis=1)).ravel()
            inv_rows.append(
                {
                    "patient_id": pid,
                    "group": sp["group"],
                    "stage_code": sp["stage_code"],
                    "pair_id": sp["pair_id"],
                    "target_celltype": sp["target_celltype"],
                    "n_cells_total": int(st["n_all"]),
                    "n_cells_encode": int(ad_enc.n_obs),
                    "n_cells_cond_masked": int(ad_cond_masked.n_obs),
                    "n_panel_genes_masked": int(n_masked),
                    "genes_mapped_ensg": int(st["genes_mapped"]),
                    "median_umi_all_cells": float(np.median(total_umis)),
                    "median_umi_encode_cells": float(np.median(enc_umis)),
                    "total_umi_pseudobulk": tot_umi_sum,
                }
            )
            for loc in LOCKED_LOCI:
                g = loc["gene"]
                g_vec = st["panel_umi_all"][g]
                g_sum = int(g_vec.sum())
                cpm = float(g_sum * 1e6 / tot_umi_sum) if tot_umi_sum > 0 else 0.0
                emp_rows.append(
                    {
                        "patient_id": pid,
                        "group": sp["group"],
                        "stage_code": sp["stage_code"],
                        "gene": g,
                        "panel": loc["panel"],
                        "n_cells_total": int(st["n_all"]),
                        "umi_sum": g_sum,
                        "frac_cells_detected": float((g_vec > 0).mean()),
                        "cpm": cpm,
                        "log2_cpm1": float(np.log2(cpm + 1.0)),
                    }
                )
        print(f"  [{fidx:02d}/{len(by_file)}] Loaded {umi_file} ({time.time()-t0:.1f}s) -> {[s['patient_id'] for s in specs]}", flush=True)

    inv_df = pd.DataFrame(inv_rows)
    emp_df = pd.DataFrame(emp_rows)
    return encode_adatas, cond_masked_adatas, inv_df, emp_df


def build_bulk_atc_pseudocells(
    ensg_names: np.ndarray,
    sym_names: np.ndarray,
    n_cells: int = 32,
    depths: tuple[int, ...] = (2000, 50000),
    seed: int = 42,
) -> dict[str, ad.AnnData]:
    sym_to_col = {str(s): i for i, s in enumerate(sym_names)}
    thy_df = pd.read_csv("data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv", index_col=0)
    rng = np.random.default_rng(seed)
    out: dict[str, ad.AnnData] = {}
    for line_name in BULK_ATC_LINES:
        sub = thy_df[thy_df["CellLineName"] == line_name]
        assert len(sub) > 0, f"Missing {line_name} in depmap_26q3_thyroid_expression_log2tpm1.csv"
        r = sub.iloc[0]
        v = np.zeros(len(ensg_names), dtype=np.float64)
        for col in thy_df.columns[4:]:
            idx = sym_to_col.get(col)
            if idx is not None:
                val = float(r[col])
                if np.isfinite(val) and val > 0:
                    v[idx] = max(0.0, (2.0 ** val) - 1.0)
        probs = v / v.sum()
        for depth in depths:
            tag = f"{line_name}__Bulk_{depth // 1000}k"
            counts = rng.multinomial(depth, probs, size=n_cells).astype(np.int32)
            X = sparse.csr_matrix(counts)
            var_df = pd.DataFrame({"gene_symbol": sym_names}, index=pd.Index(ensg_names, name="ensembl_id"))
            obs_df = pd.DataFrame(
                {"patient_id": tag, "group": f"Bulk_ATC_{depth // 1000}k", "stage_code": -2},
                index=pd.Index([f"{tag}_{i}" for i in range(n_cells)]),
            )
            out[tag] = ad.AnnData(X=X, obs=obs_df, var=var_df)
    return out


# ---------------------------------------------------------------------------
# AIM 1: client.encode_cells Geometry & Primary-Tumor Modality Cliff (H1)
# ---------------------------------------------------------------------------

def run_aim1_embeddings(
    client: dna_client.DnaClient,
    encode_adatas: dict[str, ad.AnnData],
    bulk_adatas: dict[str, ad.AnnData],
    out_dir: Path,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== AIM 1 (H1): client.encode_cells Patient Geometry & Bulk Modality Cliff ===", flush=True)
    emb_npz = SCRATCH_GEO / "study2_aim1_embeddings.npz"
    pca_csv = out_dir / "STUDY2_aim1_patient_pca.csv"
    dist_csv = out_dir / "STUDY2_aim1_group_distances.csv"

    ordered: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        ordered.append((pid, sp["group"], sp["stage_code"], encode_adatas[pid]))
    for sp in FIBROBLAST_CONTROLS:
        pid = sp["patient_id"]
        ordered.append((pid, sp["group"], sp["stage_code"], encode_adatas[pid]))
    for tag, ad_b in bulk_adatas.items():
        grp = "Bulk_ATC_2k" if tag.endswith("_2k") else "Bulk_ATC_50k"
        ordered.append((tag, grp, -2, ad_b))

    embs: dict[str, np.ndarray] = {}
    if emb_npz.exists() and not force:
        print(f"  Reusing cached Aim 1 embeddings from {emb_npz.name}.", flush=True)
        loaded = np.load(emb_npz)
        for pid, _, _, _ in ordered:
            embs[pid] = loaded[pid]
    else:
        for idx, (pid, grp, _, adata) in enumerate(ordered, 1):
            print(f"  [Aim1 {idx:02d}/{len(ordered)}] encode_cells {pid:18s} ({grp:12s}, n={adata.n_obs})", flush=True)
            e = api_call_with_retry(client.encode_cells, adata, progress_bar=False, max_workers=4, sleep_after=0.05)
            embs[pid] = np.asarray(e, dtype=np.float32)
        np.savez_compressed(emb_npz, **embs)

    # Patient centroids (1 vector per patient/control — zero pseudoreplication!)
    centroids = np.vstack([embs[pid].mean(axis=0) for pid, _, _, _ in ordered])
    meta_df = pd.DataFrame(
        [{"patient_id": pid, "group": grp, "stage_code": sc, "n_cells_encoded": len(embs[pid])} for pid, grp, sc, _ in ordered]
    )

    # Unsupervised SVD PCA on ALL 31 centroids + primary-only 19 centroids
    Xc = centroids - centroids.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(Xc, full_matrices=False)
    var_all = (S ** 2) / np.sum(S ** 2)
    meta_df["PC1_all31"] = U[:, 0] * S[0]
    meta_df["PC2_all31"] = U[:, 1] * S[1]
    meta_df["PC3_all31"] = U[:, 2] * S[2]

    # Also compute primary-tumor-only (19 patients + 4 Fibroblasts = 23 real human groups) PCA
    real_mask = meta_df["group"].isin(["Normal", "PTC", "ATC", "Fibroblast"]).values
    Xr = centroids[real_mask]
    Xrc = Xr - Xr.mean(axis=0, keepdims=True)
    Ur, Sr, _ = np.linalg.svd(Xrc, full_matrices=False)
    var_real = (Sr ** 2) / np.sum(Sr ** 2)
    meta_df["PC1_human23"] = np.nan
    meta_df["PC2_human23"] = np.nan
    meta_df.loc[real_mask, "PC1_human23"] = Ur[:, 0] * Sr[0]
    meta_df.loc[real_mask, "PC2_human23"] = Ur[:, 1] * Sr[1]

    # Define parameter-free Normal->ATC unit axis in full embedding space (leave-one-out projected for primary patients)
    idx_norm = meta_df.index[meta_df["group"] == "Normal"].values
    idx_ptc = meta_df.index[meta_df["group"] == "PTC"].values
    idx_atc = meta_df.index[meta_df["group"] == "ATC"].values
    idx_epi = meta_df.index[meta_df["group"].isin(["Normal", "PTC", "ATC"])].values
    idx_fib = meta_df.index[meta_df["group"] == "Fibroblast"].values
    idx_b2k = meta_df.index[meta_df["group"] == "Bulk_ATC_2k"].values
    idx_b50k = meta_df.index[meta_df["group"] == "Bulk_ATC_50k"].values
    idx_ball = meta_df.index[meta_df["group"].isin(["Bulk_ATC_2k", "Bulk_ATC_50k"])].values

    # LOO Normal->ATC projection (zero leakage!)
    loo_axis = np.full(len(meta_df), np.nan)
    for i in idx_epi:
        in_norm = [j for j in idx_norm if j != i]
        in_atc = [j for j in idx_atc if j != i]
        cn = centroids[in_norm].mean(axis=0)
        ca = centroids[in_atc].mean(axis=0)
        v = ca - cn
        v_u = v / np.linalg.norm(v)
        loo_axis[i] = float(np.dot(centroids[i] - 0.5 * (cn + ca), v_u))
    meta_df["loo_normal_to_atc_axis"] = loo_axis
    meta_df.to_csv(pca_csv, index=False)

    # Pre-registered H1 pairwise group centroid tests (10,000 permutations)
    pairs = [
        ("H1a_EpithelialMalignant_vs_Fibroblast", "Epithelial_Malignant", "Fibroblast", centroids[idx_epi], centroids[idx_fib]),
        ("H1a_Normal_vs_Fibroblast", "Normal", "Fibroblast", centroids[idx_norm], centroids[idx_fib]),
        ("H1a_ATC_vs_Fibroblast", "ATC", "Fibroblast", centroids[idx_atc], centroids[idx_fib]),
        ("H1b_ATC_vs_Normal", "ATC", "Normal", centroids[idx_atc], centroids[idx_norm]),
        ("H1b_PTC_vs_Normal", "PTC", "Normal", centroids[idx_ptc], centroids[idx_norm]),
        ("H1b_ATC_vs_PTC", "ATC", "PTC", centroids[idx_atc], centroids[idx_ptc]),
        ("H1c_BulkATC2k_vs_PatientATC", "Bulk_ATC_2k", "Patient_ATC", centroids[idx_b2k], centroids[idx_atc]),
        ("H1c_BulkATC50k_vs_PatientATC", "Bulk_ATC_50k", "Patient_ATC", centroids[idx_b50k], centroids[idx_atc]),
        ("H1c_BulkATCAll_vs_PatientATC", "Bulk_ATC_All", "Patient_ATC", centroids[idx_ball], centroids[idx_atc]),
        ("H1c_BulkATC2k_vs_BulkATC50k", "Bulk_ATC_2k", "Bulk_ATC_50k", centroids[idx_b2k], centroids[idx_b50k]),
    ]
    drows = []
    for label, ga, gb, A, B in pairs:
        res = centroid_permutation_test(A, B, n_perm=10000, seed=42)
        drows.append({"comparison": label, "group_a": ga, "group_b": gb, **res})
    dist_df = pd.DataFrame(drows)
    dist_df.to_csv(dist_csv, index=False)

    # Also compute mean pairwise patient-to-bulk vs patient-to-patient Euclidean distances
    d_norm_atc = float(dist_df.loc[dist_df["comparison"] == "H1b_ATC_vs_Normal", "centroid_euclidean"].iloc[0])
    d_bulk2k_atc = float(dist_df.loc[dist_df["comparison"] == "H1c_BulkATC2k_vs_PatientATC", "centroid_euclidean"].iloc[0])
    d_bulk50k_atc = float(dist_df.loc[dist_df["comparison"] == "H1c_BulkATC50k_vs_PatientATC", "centroid_euclidean"].iloc[0])
    d_bulkall_atc = float(dist_df.loc[dist_df["comparison"] == "H1c_BulkATCAll_vs_PatientATC", "centroid_euclidean"].iloc[0])

    # Monotonicity of LOO Normal->ATC axis across stage_code 0, 1, 2
    prim = meta_df.iloc[idx_epi]
    rho_axis, p_axis = spearmanr(prim["stage_code"].values, prim["loo_normal_to_atc_axis"].values)

    h1a_p = float(dist_df.loc[dist_df["comparison"] == "H1a_EpithelialMalignant_vs_Fibroblast", "perm_p_10000"].iloc[0])
    h1b_p = float(dist_df.loc[dist_df["comparison"] == "H1b_ATC_vs_Normal", "perm_p_10000"].iloc[0])
    h1c_pass = bool(d_bulk2k_atc > d_norm_atc and d_bulk50k_atc > d_norm_atc)

    print(dist_df[["comparison", "n_a", "n_b", "centroid_euclidean", "centroid_cosine", "loo_patient_bal_acc", "perm_p_10000"]].to_string(index=False), flush=True)
    print(f"  H1 verdicts: H1a_pass={h1a_p < 0.01} (p={h1a_p:.4g}) | H1b_pass={h1b_p < 0.05} (p={h1b_p:.4g}, LOO_axis rho={rho_axis:+.3f} p={p_axis:.4g}) | H1c_pass={h1c_pass} (Bulk2k/Bio={d_bulk2k_atc/d_norm_atc:.2f}x, Bulk50k/Bio={d_bulk50k_atc/d_norm_atc:.2f}x)", flush=True)

    return {
        "embedding_dim": int(centroids.shape[1]),
        "pca_all31_var_top3": [float(var_all[0]), float(var_all[1]), float(var_all[2])],
        "pca_human23_var_top2": [float(var_real[0]), float(var_real[1])],
        "h1a_lineage_p": h1a_p,
        "h1a_pass": bool(h1a_p < 0.01),
        "h1b_atc_vs_normal_p": h1b_p,
        "h1b_pass": bool(h1b_p < 0.05),
        "h1b_loo_axis_spearman_rho": float(rho_axis),
        "h1b_loo_axis_spearman_p": float(p_axis),
        "d_patient_normal_vs_atc": d_norm_atc,
        "d_bulk2k_vs_patient_atc": d_bulk2k_atc,
        "d_bulk50k_vs_patient_atc": d_bulk50k_atc,
        "d_bulkall_vs_patient_atc": d_bulkall_atc,
        "ratio_bulk2k_over_normal_atc": float(d_bulk2k_atc / d_norm_atc),
        "ratio_bulk50k_over_normal_atc": float(d_bulk50k_atc / d_norm_atc),
        "h1c_pass": h1c_pass,
    }


# ---------------------------------------------------------------------------
# AIM 2 (H2a & H2b): Strictly Masked 13-Locus Chromatin & Expression Prediction
# ---------------------------------------------------------------------------

def _predict_single_locus_patient(
    client: dna_client.DnaClient,
    locus: dict[str, Any],
    spec: dict[str, Any],
    adata_masked: ad.AnnData,
) -> dict[str, Any]:
    seq_len = getattr(dna_client, locus["seq_len_key"])
    iv = genome.Interval(locus["chrom"], locus["start"], locus["end"]).resize(seq_len)
    tss_rel = locus["tss"] - iv.start
    prom_lo = max(0, tss_rel - 500)
    prom_hi = min(iv.width, tss_rel + 500)
    gene_lo = max(0, locus["start"] - iv.start)
    gene_hi = min(iv.width, locus["end"] - iv.start)

    pid = spec["patient_id"]
    pred = api_call_with_retry(
        client.predict_interval,
        interval=iv,
        requested_outputs=[
            dna_output.OutputType.SC_GENE_EXPRESSION_DENOISED,
            dna_output.OutputType.SC_ATAC,
            dna_output.OutputType.ATAC,
            dna_output.OutputType.RNA_SEQ,
        ],
        cell_conditioning=adata_masked,
        cell_condition_name=f"{pid}_masked13",
        sleep_after=0.04,
    )

    ged_ad = pred.sc_gene_expression_denoised.to_anndata()
    gmask = ged_ad.obs["gene_name"] == locus["gene"]
    if not gmask.any() and "gene_id" in ged_ad.obs.columns:
        gmask = ged_ad.obs["gene_id"].astype(str).str.startswith(locus["ensembl_id"])
    smask = ged_ad.var["strand"] == locus["strand"]
    if gmask.any() and smask.any():
        sc_expr_val = float(ged_ad.X[gmask.values][:, smask.values].mean())
    elif gmask.any():
        sc_expr_val = float(ged_ad.X[gmask.values].mean())
    else:
        sc_expr_val = float("nan")

    sc_atac_prom = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean())
    sc_atac_prom_peak = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean(axis=1).max())
    atac_prom = float(pred.atac.values[prom_lo:prom_hi, :].mean())

    rna_meta = pred.rna_seq.metadata
    rna_smask = (rna_meta["strand"] == locus["strand"]).values
    if rna_smask.any():
        rna_body = float(pred.rna_seq.values[gene_lo:gene_hi, rna_smask].mean())
    else:
        rna_body = float(pred.rna_seq.values[gene_lo:gene_hi, :].mean())

    return {
        "patient_id": pid,
        "group": spec["group"],
        "stage_code": int(spec["stage_code"]),
        "pair_id": spec["pair_id"],
        "gene": locus["gene"],
        "panel": locus["panel"],
        "ensembl_id": locus["ensembl_id"],
        "seq_len_key": locus["seq_len_key"],
        "n_cells_cond": int(adata_masked.n_obs),
        "strictly_masked_13genes": True,
        "ag2_sc_atac_prom_mean": sc_atac_prom,
        "ag2_sc_atac_prom_peak": sc_atac_prom_peak,
        "ag2_atac_prom_mean": atac_prom,
        "ag2_sc_expr_denoised": sc_expr_val,
        "ag2_rna_seq_body": rna_body,
    }


def run_aim2_loci_and_stats(
    client: dna_client.DnaClient,
    cond_masked_adatas: dict[str, ad.AnnData],
    emp_df: pd.DataFrame,
    out_dir: Path,
    max_workers: int = 4,
    force: bool = False,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    print("\n=== AIM 2 (H2a & H2b): Strictly 13-Gene-Masked Zero-Shot Chromatin Across 23 Human Groups ===", flush=True)
    loci_csv = out_dir / "STUDY2_aim2_loci_predictions.csv"
    tds_csv = out_dir / "STUDY2_aim2_patient_tds_composite.csv"
    stats_csv = out_dir / "STUDY2_aim2_gene_level_stats.csv"

    all_specs = PRIMARY_COHORT + FIBROBLAST_CONTROLS
    expected_rows = len(all_specs) * len(LOCKED_LOCI)

    existing_df = pd.DataFrame()
    done_keys: set[tuple[str, str]] = set()
    if loci_csv.exists() and not force:
        existing_df = pd.read_csv(loci_csv)
        done_keys = set(zip(existing_df["patient_id"], existing_df["gene"]))
        print(f"  Resuming Aim 2: {len(done_keys)}/{expected_rows} (patient x locus) rows cached.", flush=True)

    rows = existing_df.to_dict("records") if len(existing_df) else []

    for lidx, locus in enumerate(LOCKED_LOCI, 1):
        pending_specs = [sp for sp in all_specs if (sp["patient_id"], locus["gene"]) not in done_keys]
        if not pending_specs:
            continue
        t0 = time.time()
        print(f"  [Locus {lidx:02d}/{len(LOCKED_LOCI)}] {locus['gene']:8s} ({locus['seq_len_key']}, {len(pending_specs)} patients)...", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [
                pool.submit(_predict_single_locus_patient, client, locus, sp, cond_masked_adatas[sp["patient_id"]])
                for sp in pending_specs
            ]
            for fut in concurrent.futures.as_completed(futs):
                rows.append(fut.result())
        # Checkpoint after every locus!
        pd.DataFrame(rows).sort_values(["panel", "gene", "stage_code", "patient_id"]).to_csv(loci_csv, index=False)
        print(f"    -> {locus['gene']} complete in {time.time()-t0:.1f}s ({len(rows)}/{expected_rows})", flush=True)

    loci_df = pd.DataFrame(rows).sort_values(["panel", "gene", "stage_code", "patient_id"]).reset_index(drop=True)
    loci_df = loci_df.merge(
        emp_df[["patient_id", "gene", "n_cells_total", "umi_sum", "frac_cells_detected", "cpm", "log2_cpm1"]],
        on=["patient_id", "gene"],
        how="left",
    )
    loci_df["log2_sc_atac_prom"] = np.log2(loci_df["ag2_sc_atac_prom_mean"].clip(lower=0.0) + 1e-4)
    loci_df["log2_sc_expr_denoised"] = np.log2(loci_df["ag2_sc_expr_denoised"].clip(lower=0.0) + 1e-4)
    loci_df.to_csv(loci_csv, index=False)

    # --- Compute PRIMARY CONFIRMATORY SCORE: Masked TDS Promoter Chromatin Score (TDS_SC_ATAC_Z) ---
    # Standardized strictly using the N = 19 primary patients' mean and SD (per PREREG Section 4).
    prim_tds = loci_df[(loci_df["stage_code"] >= 0) & (loci_df["gene"].isin(TDS_GENES))].copy()
    all_tds = loci_df[loci_df["gene"].isin(TDS_GENES)].copy()

    gene_mu_sd = {}
    for metric_col, out_col in [
        ("log2_sc_atac_prom", "z_sc_atac"),
        ("log2_sc_expr_denoised", "z_sc_expr"),
        ("log2_cpm1", "z_emp_rna"),
    ]:
        g_stats = prim_tds.groupby("gene")[metric_col].agg(["mean", "std"])
        gene_mu_sd[metric_col] = g_stats
        all_tds[out_col] = all_tds.apply(
            lambda r: (r[metric_col] - g_stats.loc[r["gene"], "mean"]) / (g_stats.loc[r["gene"], "std"] if g_stats.loc[r["gene"], "std"] > 0 else 1.0),
            axis=1,
        )

    tds_comp = (
        all_tds.groupby(["patient_id", "group", "stage_code", "pair_id"], as_index=False)
        .agg(
            TDS_SC_ATAC_Z=("z_sc_atac", "mean"),
            TDS_SC_EXPR_Z=("z_sc_expr", "mean"),
            TDS_EMP_RNA_Z=("z_emp_rna", "mean"),
            n_tds_loci=("gene", "count"),
        )
        .sort_values(["stage_code", "patient_id"])
    )
    tds_comp.to_csv(tds_csv, index=False)

    # Primary confirmatory tests on N = 19 primary patients
    prim_comp = tds_comp[tds_comp["stage_code"] >= 0]
    norm_vals = prim_comp[prim_comp["group"] == "Normal"]["TDS_SC_ATAC_Z"].values
    ptc_vals = prim_comp[prim_comp["group"] == "PTC"]["TDS_SC_ATAC_Z"].values
    atc_vals = prim_comp[prim_comp["group"] == "ATC"]["TDS_SC_ATAC_Z"].values
    fib_vals = tds_comp[tds_comp["group"] == "Fibroblast"]["TDS_SC_ATAC_Z"].values

    sp_rho, sp_p_two = spearmanr(prim_comp["stage_code"].values, prim_comp["TDS_SC_ATAC_Z"].values)
    # One-sided p-value for H1: rho < 0
    sp_p_one = float(sp_p_two / 2.0) if sp_rho < 0 else float(1.0 - sp_p_two / 2.0)
    mw_atc_norm = mannwhitneyu(atc_vals, norm_vals, alternative="less")
    mw_norm_fib = mannwhitneyu(norm_vals, fib_vals, alternative="greater")

    # Cross-modality validation of composite TDS: masked AG2 vs unseen empirical RNA across 19 patients
    r_tds_atac_emp, p_tds_atac_emp = pearsonr(prim_comp["TDS_SC_ATAC_Z"].values, prim_comp["TDS_EMP_RNA_Z"].values)
    rho_tds_atac_emp, prho_tds_atac_emp = spearmanr(prim_comp["TDS_SC_ATAC_Z"].values, prim_comp["TDS_EMP_RNA_Z"].values)
    r_tds_expr_emp, p_tds_expr_emp = pearsonr(prim_comp["TDS_SC_EXPR_Z"].values, prim_comp["TDS_EMP_RNA_Z"].values)
    rho_tds_expr_emp, prho_tds_expr_emp = spearmanr(prim_comp["TDS_SC_EXPR_Z"].values, prim_comp["TDS_EMP_RNA_Z"].values)

    h2a_pass = bool((sp_rho < 0.0) and (sp_p_one < 0.05) and (mw_atc_norm.pvalue < 0.05))

    # Paired normal -> PTC checks
    pair_checks = []
    for pair_id in ["PAIR_03", "PAIR_07"]:
        sub_p = tds_comp[tds_comp["pair_id"] == pair_id].set_index("group")
        pair_checks.append(
            {
                "pair_id": pair_id,
                "normal_TDS_SC_ATAC_Z": float(sub_p.loc["Normal", "TDS_SC_ATAC_Z"]),
                "ptc_TDS_SC_ATAC_Z": float(sub_p.loc["PTC", "TDS_SC_ATAC_Z"]),
                "delta_ptc_minus_normal_ATAC_Z": float(sub_p.loc["PTC", "TDS_SC_ATAC_Z"] - sub_p.loc["Normal", "TDS_SC_ATAC_Z"]),
                "normal_TDS_EMP_RNA_Z": float(sub_p.loc["Normal", "TDS_EMP_RNA_Z"]),
                "ptc_TDS_EMP_RNA_Z": float(sub_p.loc["PTC", "TDS_EMP_RNA_Z"]),
            }
        )

    # Per-gene statistics across all 13 loci
    grows = []
    for loc in LOCKED_LOCI:
        g = loc["gene"]
        sub_all = loci_df[loci_df["gene"] == g]
        sub_p = sub_all[sub_all["stage_code"] >= 0]
        v_norm = sub_p[sub_p["group"] == "Normal"]["log2_sc_atac_prom"].values
        v_ptc = sub_p[sub_p["group"] == "PTC"]["log2_sc_atac_prom"].values
        v_atc = sub_p[sub_p["group"] == "ATC"]["log2_sc_atac_prom"].values
        v_fib = sub_all[sub_all["group"] == "Fibroblast"]["log2_sc_atac_prom"].values

        e_norm = sub_p[sub_p["group"] == "Normal"]["log2_cpm1"].values
        e_ptc = sub_p[sub_p["group"] == "PTC"]["log2_cpm1"].values
        e_atc = sub_p[sub_p["group"] == "ATC"]["log2_cpm1"].values
        e_fib = sub_all[sub_all["group"] == "Fibroblast"]["log2_cpm1"].values

        # Spearman vs stage_code
        rho_st, p_st_two = spearmanr(sub_p["stage_code"].values, sub_p["log2_sc_atac_prom"].values)
        p_st_less = float(p_st_two / 2.0) if rho_st < 0 else float(1.0 - p_st_two / 2.0)

        rho_ex_st, p_ex_st_two = spearmanr(sub_p["stage_code"].values, sub_p["log2_sc_expr_denoised"].values)
        rho_emp_st, p_emp_st_two = spearmanr(sub_p["stage_code"].values, sub_p["log2_cpm1"].values)

        mw_less = mannwhitneyu(v_atc, v_norm, alternative="less")
        mw_two = mannwhitneyu(v_atc, v_norm, alternative="two-sided")
        mw_atc_fib = mannwhitneyu(v_atc, v_fib, alternative="two-sided")
        mw_norm_fib_g = mannwhitneyu(v_norm, v_fib, alternative="greater")

        mw_emp_two = mannwhitneyu(e_atc, e_norm, alternative="two-sided")

        # Zero-shot validation vs unseen empirical full-patient RNA (N = 19)
        if np.std(sub_p["log2_cpm1"].values) > 0:
            rho_val_atac, p_val_atac = spearmanr(sub_p["log2_sc_atac_prom"].values, sub_p["log2_cpm1"].values)
            rho_val_expr, p_val_expr = spearmanr(sub_p["log2_sc_expr_denoised"].values, sub_p["log2_cpm1"].values)
        else:
            rho_val_atac, p_val_atac = float("nan"), float("nan")
            rho_val_expr, p_val_expr = float("nan"), float("nan")

        grows.append(
            {
                "panel": loc["panel"],
                "gene": g,
                "seq_len_key": loc["seq_len_key"],
                "normal_mean_log2_atac": float(np.mean(v_norm)),
                "ptc_mean_log2_atac": float(np.mean(v_ptc)),
                "atc_mean_log2_atac": float(np.mean(v_atc)),
                "fib_mean_log2_atac": float(np.mean(v_fib)),
                "delta_atc_minus_normal_log2_atac": float(np.mean(v_atc) - np.mean(v_norm)),
                "delta_atc_minus_fib_log2_atac": float(np.mean(v_atc) - np.mean(v_fib)),
                "atc_sd_log2_atac": float(np.std(v_atc, ddof=1)),
                "spearman_stage_atac_rho": float(rho_st),
                "spearman_stage_atac_p_two": float(p_st_two),
                "spearman_stage_atac_p_less": float(p_st_less),
                "mw_atc_lt_normal_atac_p": float(mw_less.pvalue),
                "mw_atc_vs_normal_atac_p_two": float(mw_two.pvalue),
                "mw_atc_vs_fib_atac_p_two": float(mw_atc_fib.pvalue),
                "mw_normal_gt_fib_atac_p": float(mw_norm_fib_g.pvalue),
                "spearman_stage_sc_expr_rho": float(rho_ex_st),
                "spearman_stage_sc_expr_p_two": float(p_ex_st_two),
                "normal_mean_log2_cpm1": float(np.mean(e_norm)),
                "ptc_mean_log2_cpm1": float(np.mean(e_ptc)),
                "atc_mean_log2_cpm1": float(np.mean(e_atc)),
                "fib_mean_log2_cpm1": float(np.mean(e_fib)),
                "spearman_stage_emp_rna_rho": float(rho_emp_st),
                "mw_atc_vs_normal_emp_rna_p_two": float(mw_emp_two.pvalue),
                "val_masked_atac_vs_emp_rna_rho": float(rho_val_atac),
                "val_masked_atac_vs_emp_rna_p": float(p_val_atac),
                "val_masked_expr_vs_emp_rna_rho": float(rho_val_expr),
                "val_masked_expr_vs_emp_rna_p": float(p_val_expr),
            }
        )
    stats_df = pd.DataFrame(grows)

    # Apply pre-registered Holm-Bonferroni corrections separately within H2a (7 TDS) and H2b (5 Immune)
    stats_df["holm_p_primary_family"] = np.nan
    stats_df["holm_p_atc_vs_normal"] = np.nan
    stats_df["holm_p_atc_vs_fib"] = np.nan

    tds_idx = stats_df.index[stats_df["panel"] == "H2a_TDS"].tolist()
    stats_df.loc[tds_idx, "holm_p_primary_family"] = holm_bonferroni(stats_df.loc[tds_idx, "spearman_stage_atac_p_less"].tolist())
    stats_df.loc[tds_idx, "holm_p_atc_vs_normal"] = holm_bonferroni(stats_df.loc[tds_idx, "mw_atc_lt_normal_atac_p"].tolist())

    imm_idx = stats_df.index[stats_df["panel"] == "H2b_Immune"].tolist()
    stats_df.loc[imm_idx, "holm_p_primary_family"] = holm_bonferroni(stats_df.loc[imm_idx, "spearman_stage_atac_p_two"].tolist())
    stats_df.loc[imm_idx, "holm_p_atc_vs_normal"] = holm_bonferroni(stats_df.loc[imm_idx, "mw_atc_vs_normal_atac_p_two"].tolist())
    stats_df.loc[imm_idx, "holm_p_atc_vs_fib"] = holm_bonferroni(stats_df.loc[imm_idx, "mw_atc_vs_fib_atac_p_two"].tolist())

    stats_df.to_csv(stats_csv, index=False)

    print("\n  === PRIMARY ENDPOINT H2a (Masked TDS Promoter Chromatin Score) ===", flush=True)
    print(f"    Normal mean={np.mean(norm_vals):+.3f} (n=5) | PTC mean={np.mean(ptc_vals):+.3f} (n=6) | ATC mean={np.mean(atc_vals):+.3f} (n=8) | Fibroblast mean={np.mean(fib_vals):+.3f} (n=4)", flush=True)
    print(f"    Spearman vs stage (N=19): rho={sp_rho:+.3f}, one-sided p={sp_p_one:.4g} | MW ATC<Normal p={mw_atc_norm.pvalue:.4g} | MW Normal>Fib p={mw_norm_fib.pvalue:.4g}", flush=True)
    print(f"    Zero-shot Masked AG2 vs Unseen Full-Patient Empirical TDS RNA (N=19): SC_ATAC rho={rho_tds_atac_emp:+.3f} (p={prho_tds_atac_emp:.4g}), SC_EXPR rho={rho_tds_expr_emp:+.3f} (p={prho_tds_expr_emp:.4g})", flush=True)
    print(f"    >>> H2a PRE-REGISTERED VERDICT: {'PASS' if h2a_pass else 'FAIL'} <<<", flush=True)
    print("\n  Per-gene summary:", flush=True)
    cols_show = ["panel", "gene", "delta_atc_minus_normal_log2_atac", "spearman_stage_atac_rho", "holm_p_atc_vs_normal", "val_masked_atac_vs_emp_rna_rho", "val_masked_expr_vs_emp_rna_rho"]
    print(stats_df[cols_show].to_string(index=False), flush=True)

    return loci_df, {
        "h2a_primary": {
            "pass": h2a_pass,
            "normal_mean_tds_sc_atac_z": float(np.mean(norm_vals)),
            "ptc_mean_tds_sc_atac_z": float(np.mean(ptc_vals)),
            "atc_mean_tds_sc_atac_z": float(np.mean(atc_vals)),
            "fibroblast_mean_tds_sc_atac_z": float(np.mean(fib_vals)),
            "spearman_stage_rho": float(sp_rho),
            "spearman_stage_p_onesided": float(sp_p_one),
            "spearman_stage_p_twosided": float(sp_p_two),
            "mw_atc_lt_normal_p_onesided": float(mw_atc_norm.pvalue),
            "mw_normal_gt_fib_p_onesided": float(mw_norm_fib.pvalue),
            "val_composite_sc_atac_vs_emp_rna_r": float(r_tds_atac_emp),
            "val_composite_sc_atac_vs_emp_rna_rho": float(rho_tds_atac_emp),
            "val_composite_sc_atac_vs_emp_rna_p": float(prho_tds_atac_emp),
            "val_composite_sc_expr_vs_emp_rna_r": float(r_tds_expr_emp),
            "val_composite_sc_expr_vs_emp_rna_rho": float(rho_tds_expr_emp),
            "val_composite_sc_expr_vs_emp_rna_p": float(prho_tds_expr_emp),
            "paired_normal_ptc_checks": pair_checks,
        },
        "gene_level_records": stats_df.to_dict("records"),
    }


# ---------------------------------------------------------------------------
# AIM 3 (H3a & H3b): Patient-Conditioned TERT C228T + AlphaGenome Atlas Scan
# ---------------------------------------------------------------------------

def run_aim3a_tert_c228t(
    client: dna_client.DnaClient,
    cond_masked_adatas: dict[str, ad.AnnData],
    loci_df: pd.DataFrame,
    out_dir: Path,
    max_workers: int = 4,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== AIM 3A (H3a): Patient-Conditioned TERT C228T (chr5:1295113:G>A) Across 23 Human Groups ===", flush=True)
    tert_csv = out_dir / "STUDY2_aim3a_tert_c228t_patients.csv"
    all_specs = PRIMARY_COHORT + FIBROBLAST_CONTROLS

    if tert_csv.exists() and not force:
        print("  Reusing cached Aim 3A TERT C228T CSV.", flush=True)
        tert_df = pd.read_csv(tert_csv)
    else:
        tert_var = genome.Variant("chr5", 1295113, "G", "A")
        tert_iv = tert_var.reference_interval.resize(dna_client.SEQUENCE_LENGTH_100KB)
        vsc = [
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_GENE_EXPRESSION_DENOISED"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_ATAC"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["ATAC"],
        ]

        def _score_one(sp: dict[str, Any]) -> dict[str, Any]:
            pid = sp["patient_id"]
            ad_m = cond_masked_adatas[pid]
            v_out = api_call_with_retry(
                client.score_variant,
                interval=tert_iv,
                variant=tert_var,
                variant_scorers=vsc,
                cell_conditioning=ad_m,
                cell_condition_name=f"{pid}_masked13",
                sleep_after=0.05,
            )
            tidy = variant_scorers.tidy_scores(v_out)
            rec = {
                "patient_id": pid,
                "group": sp["group"],
                "stage_code": int(sp["stage_code"]),
                "n_cells_cond": int(ad_m.n_obs),
                "strictly_masked_13genes": True,
            }
            for ot, tg in [
                ("SC_GENE_EXPRESSION_DENOISED", "TERT"),
                ("RNA_SEQ", "TERT"),
                ("SC_GENE_EXPRESSION_DENOISED", "CLPTM1L"),
                ("SC_ATAC", None),
                ("ATAC", None),
            ]:
                if tg is None:
                    sub = tidy[tidy["output_type"] == ot]
                    prefix = ot
                else:
                    sub = tidy[(tidy["output_type"] == ot) & (tidy["gene_name"] == tg)]
                    prefix = f"{tg}_{ot}"
                rec[f"{prefix}_mean"] = float(sub["raw_score"].mean()) if len(sub) else float("nan")
                rec[f"{prefix}_max_abs"] = float(sub.loc[sub["raw_score"].abs().idxmax(), "raw_score"]) if len(sub) else float("nan")
            return rec

        trows = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_score_one, sp) for sp in all_specs]
            for fut in concurrent.futures.as_completed(futs):
                trows.append(fut.result())
        tert_df = pd.DataFrame(trows).sort_values(["stage_code", "patient_id"]).reset_index(drop=True)

        # Merge WT TERT promoter chromatin + empirical RNA from Aim 2
        wt_tert = loci_df[loci_df["gene"] == "TERT"][
            ["patient_id", "ag2_sc_atac_prom_mean", "log2_sc_atac_prom", "ag2_sc_expr_denoised", "cpm", "log2_cpm1"]
        ].rename(
            columns={
                "ag2_sc_atac_prom_mean": "wt_tert_sc_atac_prom",
                "log2_sc_atac_prom": "wt_tert_log2_sc_atac_prom",
                "ag2_sc_expr_denoised": "wt_tert_sc_expr_denoised",
                "cpm": "emp_tert_cpm",
                "log2_cpm1": "emp_tert_log2_cpm1",
            }
        )
        tert_df = tert_df.merge(wt_tert, on="patient_id", how="left")
        tert_df.to_csv(tert_csv, index=False)

    prim = tert_df[tert_df["stage_code"] >= 0]
    fib = tert_df[tert_df["group"] == "Fibroblast"]

    # H3a-1: One-sided Wilcoxon > 0 across N=19 primary patients
    w_sc_atac = wilcoxon(prim["SC_ATAC_mean"].values, alternative="greater")
    w_sc_expr = wilcoxon(prim["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].values, alternative="greater")

    # H3a-2: Progression & lineage modulation
    rho_atac, p_atac = spearmanr(prim["stage_code"].values, prim["SC_ATAC_mean"].values)
    rho_expr, p_expr = spearmanr(prim["stage_code"].values, prim["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].values)
    mw_atc_norm_atac = mannwhitneyu(
        prim[prim["group"] == "ATC"]["SC_ATAC_mean"].values,
        prim[prim["group"] == "Normal"]["SC_ATAC_mean"].values,
        alternative="two-sided",
    )
    mw_atc_norm_expr = mannwhitneyu(
        prim[prim["group"] == "ATC"]["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].values,
        prim[prim["group"] == "Normal"]["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].values,
        alternative="two-sided",
    )
    mw_epi_fib_atac = mannwhitneyu(prim["SC_ATAC_mean"].values, fib["SC_ATAC_mean"].values, alternative="two-sided")
    mw_epi_fib_expr = mannwhitneyu(
        prim["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].values,
        fib["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].values,
        alternative="two-sided",
    )

    print(tert_df[["patient_id", "group", "SC_ATAC_mean", "ATAC_mean", "TERT_SC_GENE_EXPRESSION_DENOISED_mean", "wt_tert_sc_atac_prom"]].to_string(index=False), flush=True)
    print(
        f"  H3a-1 (C228T > 0, N=19): SC_ATAC pos={(prim['SC_ATAC_mean']>0).sum()}/19 (Wilcoxon p={w_sc_atac.pvalue:.4g}) | "
        f"TERT_EXPR pos={(prim['TERT_SC_GENE_EXPRESSION_DENOISED_mean']>0).sum()}/19 (Wilcoxon p={w_sc_expr.pvalue:.4g})",
        flush=True,
    )
    print(
        f"  H3a-2 (Stage/Lineage): SC_ATAC stage rho={rho_atac:+.3f} (p={p_atac:.4g}), ATC vs Norm p={mw_atc_norm_atac.pvalue:.4g}, Epi vs Fib p={mw_epi_fib_atac.pvalue:.4g}",
        flush=True,
    )

    return {
        "n_primary_sc_atac_positive": int((prim["SC_ATAC_mean"] > 0).sum()),
        "n_primary_sc_expr_positive": int((prim["TERT_SC_GENE_EXPRESSION_DENOISED_mean"] > 0).sum()),
        "h3a1_wilcoxon_sc_atac_gt0_p": float(w_sc_atac.pvalue),
        "h3a1_wilcoxon_sc_expr_gt0_p": float(w_sc_expr.pvalue),
        "h3a1_pass": bool(w_sc_atac.pvalue < 0.05),
        "group_means_sc_atac": {g: float(tert_df[tert_df["group"] == g]["SC_ATAC_mean"].mean()) for g in ["Normal", "PTC", "ATC", "Fibroblast"]},
        "group_means_tert_sc_expr": {g: float(tert_df[tert_df["group"] == g]["TERT_SC_GENE_EXPRESSION_DENOISED_mean"].mean()) for g in ["Normal", "PTC", "ATC", "Fibroblast"]},
        "stage_spearman_sc_atac_rho": float(rho_atac),
        "stage_spearman_sc_atac_p": float(p_atac),
        "stage_spearman_sc_expr_rho": float(rho_expr),
        "stage_spearman_sc_expr_p": float(p_expr),
        "mw_atc_vs_normal_sc_atac_p": float(mw_atc_norm_atac.pvalue),
        "mw_atc_vs_normal_sc_expr_p": float(mw_atc_norm_expr.pvalue),
        "mw_epi_vs_fib_sc_atac_p": float(mw_epi_fib_atac.pvalue),
        "mw_epi_vs_fib_sc_expr_p": float(mw_epi_fib_expr.pvalue),
    }


def run_aim3b_atlas_saturation(api_key: str, out_dir: Path, force: bool = False) -> dict[str, Any]:
    print("\n=== AIM 3B (H3b): AlphaGenome Atlas Unbiased Promoter Saturation Scan (Thyroid UBERON:0002046) ===", flush=True)
    tert_sat_csv = out_dir / "STUDY2_aim3b_atlas_tert_saturation.csv"
    top_hits_csv = out_dir / "STUDY2_aim3b_atlas_top_promoter_hits.csv"

    if tert_sat_csv.exists() and top_hits_csv.exists() and not force:
        print("  Reusing cached Aim 3B Atlas CSVs.", flush=True)
        tert_df = pd.read_csv(tert_sat_csv)
        top_df = pd.read_csv(top_hits_csv)
    else:
        ac = atlas.create(api_key)
        loc_by_gene = {l["gene"]: l for l in LOCKED_LOCI}
        top_rows = []
        tert_df = pd.DataFrame()

        for gene in ATLAS_SCAN_GENES:
            loc = loc_by_gene[gene]
            tss = loc["tss"]
            iv = genome.Interval(loc["chrom"], tss - 250, tss + 251)
            print(f"  Querying Atlas TSS+/-250bp for {gene} ({iv})...", flush=True)

            res_chrom = api_call_with_retry(
                ac.query_interval,
                iv,
                requested_scorers=["ATAC", "CHIP_HISTONE", "DNASE", "AVI_SCORE"],
                ontology_terms=["UBERON:0002046"],
                progress_bar=False,
                max_workers=4,
            )
            res_rna = api_call_with_retry(
                ac.query_interval,
                iv,
                requested_scorers=["RNA_SEQ"],
                ontology_terms=["UBERON:0002046"],
                gene_names=[gene],
                progress_bar=False,
                max_workers=4,
            )

            # Build unified per-variant table
            atac_ad = res_chrom["ATAC"]
            df = pd.DataFrame({"variant": atac_ad.obs["variant"].astype(str).values})
            df["gene"] = gene
            df["chrom"] = loc["chrom"]
            df["pos"] = df["variant"].str.split(":").str[1].astype(int)
            df["dist_to_tss"] = (df["pos"] - tss) * (1 if loc["strand"] == "+" else -1)
            df["thyroid_ATAC"] = np.asarray(atac_ad.X, dtype=np.float64).mean(axis=1)

            for sc_key, col_name in [
                ("CHIP_HISTONE", "thyroid_CHIP_HISTONE_mean"),
                ("DNASE", "thyroid_DNASE_mean"),
                ("AVI_SCORE", "AVI_SCORE"),
            ]:
                if sc_key in res_chrom and res_chrom[sc_key].n_obs > 0:
                    ad_s = res_chrom[sc_key]
                    vals = np.asarray(ad_s.X, dtype=np.float64)
                    # For multi-track CHIP_HISTONE, record mean abs and signed mean
                    if sc_key == "CHIP_HISTONE":
                        s_map_abs = dict(zip(ad_s.obs["variant"].astype(str), np.abs(vals).mean(axis=1)))
                        s_map_signed = dict(zip(ad_s.obs["variant"].astype(str), vals.mean(axis=1)))
                        df["thyroid_CHIP_HISTONE_mean_abs"] = df["variant"].map(s_map_abs)
                        df[col_name] = df["variant"].map(s_map_signed)
                    else:
                        s_map = dict(zip(ad_s.obs["variant"].astype(str), vals.mean(axis=1)))
                        df[col_name] = df["variant"].map(s_map)

            if "RNA_SEQ" in res_rna and res_rna["RNA_SEQ"].n_obs > 0:
                ad_r = res_rna["RNA_SEQ"]
                r_vals = np.asarray(ad_r.X, dtype=np.float64).mean(axis=1)
                r_df = pd.DataFrame({"variant": ad_r.obs["variant"].astype(str).values, "thyroid_RNA_SEQ": r_vals})
                r_map = r_df.groupby("variant")["thyroid_RNA_SEQ"].mean().to_dict()
                df["thyroid_RNA_SEQ"] = df["variant"].map(r_map)
            else:
                df["thyroid_RNA_SEQ"] = np.nan

            # Compute exact percentile ranks (signed positive activation & absolute impact)
            n_snv = len(df)
            df["pct_rank_ATAC_signed"] = 100.0 * df["thyroid_ATAC"].rank(method="average") / n_snv
            df["pct_rank_ATAC_abs"] = 100.0 * df["thyroid_ATAC"].abs().rank(method="average") / n_snv
            if df["thyroid_RNA_SEQ"].notna().any():
                df["pct_rank_RNA_SEQ_signed"] = 100.0 * df["thyroid_RNA_SEQ"].rank(method="average") / n_snv
                df["pct_rank_RNA_SEQ_abs"] = 100.0 * df["thyroid_RNA_SEQ"].abs().rank(method="average") / n_snv
            else:
                df["pct_rank_RNA_SEQ_signed"] = np.nan
                df["pct_rank_RNA_SEQ_abs"] = np.nan

            if gene == "TERT":
                tert_df = df.copy()
                tert_df.to_csv(tert_sat_csv, index=False)

            # Save top 10 by |thyroid_ATAC| for every scanned promoter
            top10 = df.reindex(df["thyroid_ATAC"].abs().sort_values(ascending=False).index).head(10).copy()
            top10["rank_abs_ATAC"] = np.arange(1, len(top10) + 1)
            top_rows.append(top10)

        top_df = pd.concat(top_rows, ignore_index=True)
        top_df.to_csv(top_hits_csv, index=False)

    # Evaluate pre-registered H3b benchmark on TERT C228T & TERT C250T
    c228t = tert_df[tert_df["variant"] == "chr5:1295113:G>A"].iloc[0]
    c250t = tert_df[tert_df["variant"] == "chr5:1295135:G>A"].iloc[0]
    n_tert = len(tert_df)
    rank_c228_pos = int((tert_df["thyroid_ATAC"] > c228t["thyroid_ATAC"]).sum()) + 1
    rank_c250_pos = int((tert_df["thyroid_ATAC"] > c250t["thyroid_ATAC"]).sum()) + 1
    rank_c228_rna = int((tert_df["thyroid_RNA_SEQ"] > c228t["thyroid_RNA_SEQ"]).sum()) + 1
    rank_c250_rna = int((tert_df["thyroid_RNA_SEQ"] > c250t["thyroid_RNA_SEQ"]).sum()) + 1

    h3b_pass = bool(float(c228t["pct_rank_ATAC_signed"]) >= 99.0 and float(c250t["pct_rank_ATAC_signed"]) >= 99.0)

    print(f"  Atlas TERT core promoter saturation (N={n_tert} SNVs, UBERON:0002046):", flush=True)
    print(f"    TERT C228T (chr5:1295113:G>A): ATAC={c228t['thyroid_ATAC']:+.4f} (rank #{rank_c228_pos}/{n_tert}, {c228t['pct_rank_ATAC_signed']:.2f}%ile) | RNA_SEQ={c228t['thyroid_RNA_SEQ']:+.4f} (rank #{rank_c228_rna}/{n_tert}, {c228t['pct_rank_RNA_SEQ_signed']:.2f}%ile) | AVI={c228t['AVI_SCORE']:.3f}", flush=True)
    print(f"    TERT C250T (chr5:1295135:G>A): ATAC={c250t['thyroid_ATAC']:+.4f} (rank #{rank_c250_pos}/{n_tert}, {c250t['pct_rank_ATAC_signed']:.2f}%ile) | RNA_SEQ={c250t['thyroid_RNA_SEQ']:+.4f} (rank #{rank_c250_rna}/{n_tert}, {c250t['pct_rank_RNA_SEQ_signed']:.2f}%ile) | AVI={c250t['AVI_SCORE']:.3f}", flush=True)
    print(f"    >>> H3b PRE-REGISTERED ATLAS BENCHMARK VERDICT: {'PASS' if h3b_pass else 'FAIL'} <<<", flush=True)

    return {
        "n_tert_promoter_snvs": int(n_tert),
        "h3b_pass": h3b_pass,
        "TERT_C228T": {
            "variant": "chr5:1295113:G>A",
            "thyroid_ATAC": float(c228t["thyroid_ATAC"]),
            "rank_ATAC_pos": rank_c228_pos,
            "pct_rank_ATAC_signed": float(c228t["pct_rank_ATAC_signed"]),
            "thyroid_RNA_SEQ": float(c228t["thyroid_RNA_SEQ"]),
            "rank_RNA_SEQ_pos": rank_c228_rna,
            "pct_rank_RNA_SEQ_signed": float(c228t["pct_rank_RNA_SEQ_signed"]),
            "AVI_SCORE": float(c228t["AVI_SCORE"]),
        },
        "TERT_C250T": {
            "variant": "chr5:1295135:G>A",
            "thyroid_ATAC": float(c250t["thyroid_ATAC"]),
            "rank_ATAC_pos": rank_c250_pos,
            "pct_rank_ATAC_signed": float(c250t["pct_rank_ATAC_signed"]),
            "thyroid_RNA_SEQ": float(c250t["thyroid_RNA_SEQ"]),
            "rank_RNA_SEQ_pos": rank_c250_rna,
            "pct_rank_RNA_SEQ_signed": float(c250t["pct_rank_RNA_SEQ_signed"]),
            "AVI_SCORE": float(c250t["AVI_SCORE"]),
        },
        "top_promoter_hits_summary": top_df[top_df["rank_abs_ATAC"] <= 3][
            ["gene", "rank_abs_ATAC", "variant", "dist_to_tss", "thyroid_ATAC", "thyroid_RNA_SEQ", "AVI_SCORE"]
        ].to_dict("records"),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Study #2 (Pre-registered): GSE193581 Primary Thyroid Cancer x AlphaGenome 2 + Atlas")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY environment variable is not set.")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # Verify Study #2 prereg hash before running
    prereg_sha = hashlib.sha256(Path("notes/PREREG_ALPHAGENOME2.md").read_bytes()).hexdigest()
    locked_sha = Path("notes/STUDY2_PREREG_SHA256.txt").read_text().split()[0]
    assert prereg_sha == locked_sha, f"Pre-registration hash mismatch! {prereg_sha} != {locked_sha}"

    _, sym_to_col, ensg_names, sym_names = load_gene_metadata()
    encode_adatas, cond_masked_adatas, inv_df, emp_df = load_gse193581_cohorts(sym_to_col, ensg_names, sym_names)
    inv_df.to_csv(args.out_dir / "STUDY2_cohort_inventory.csv", index=False)
    emp_df.to_csv(args.out_dir / "STUDY2_aim2_empirical_pseudobulk.csv", index=False)

    bulk_adatas = build_bulk_atc_pseudocells(ensg_names, sym_names, n_cells=32, depths=(2000, 50000), seed=42)

    client = dna_client.create(api_key)
    s1 = run_aim1_embeddings(client, encode_adatas, bulk_adatas, args.out_dir, force=args.force)
    loci_df, s2 = run_aim2_loci_and_stats(client, cond_masked_adatas, emp_df, args.out_dir, max_workers=args.max_workers, force=args.force)
    s3a = run_aim3a_tert_c228t(client, cond_masked_adatas, loci_df, args.out_dir, max_workers=args.max_workers, force=args.force)
    s3b = run_aim3b_atlas_saturation(api_key, args.out_dir, force=args.force)

    summary = {
        "study": "STUDY2_PREREGISTERED_GSE193581_ALPHAGENOME2_ATLAS",
        "prereg_path": "notes/PREREG_ALPHAGENOME2.md",
        "prereg_sha256": prereg_sha,
        "alphagenome_version": "2.1.0",
        "strictly_masked_13genes": True,
        "ml_models_trained_on_ag2": 0,
        "elapsed_seconds": round(time.time() - t0, 1),
        "n_primary_patients": len(PRIMARY_COHORT),
        "n_fibroblast_controls": len(FIBROBLAST_CONTROLS),
        "n_bulk_atc_controls": len(bulk_adatas),
        "aim1_H1": s1,
        "aim2_H2": s2,
        "aim3a_H3a": s3a,
        "aim3b_H3b": s3b,
    }
    with open(args.out_dir / "STUDY2_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] Study #2 finished cleanly in {summary['elapsed_seconds']}s -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
