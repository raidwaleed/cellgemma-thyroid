#!/usr/bin/env python3
"""
EXPLORATORY / GATE-0 FEASIBILITY AUDIT — Google DeepMind AlphaGenome 2 (v2.1.0)
==============================================================================
STRICTLY EXPLORATORY (pre-preregistration Gate-0 audit; zero frozen files touched;
$0.00 CPU-only via free non-commercial AlphaGenome API; no ML models trained on
AlphaGenome outputs).

Connects Study #1 (CellGemma + Tahoe-100M + DepMap 26Q3 bulk) to Study #2
(AlphaGenome 2 DNA regulatory modeling in thyroid cancer) across three gates:

  Gate-0.1: Thyroid Reference Catalog & Variant Cell-Type Specificity
    - Audits all AlphaGenome 2 human conditions (2,799 total), exports the 9
      thyroid conditions, verifies 0/13 Study #1 thyroid lines in AG2 catalog.
    - Scores 7 Ensembl-GRCh38-verified thyroid regulatory variants (TERT C228T,
      TERT C250T, FOXE1 rs1867277, FOXE1 rs965513, PTCSC3/NKX2-1 rs944289,
      NRG1 rs2439302, DIRC3 rs966423) across 5 reference conditions:
      bulk thyroid gland, thyroid follicular cell, thyroid fibroblast,
      A549, and HT-29 at 1 Mb sequence context.

  Gate-0.2: Single-Cell Encoder (client.encode_cells) State vs Noise vs Bulk Shift
    - Encodes real Tahoe-100M plate3 raw-UMI single cells (same plate = zero
      plate batch confounding!) for A549 (KRAS G12S), HT-29 (BRAF V600E), and
      LOX-IMVI (BRAF V600E + TERT C228T) across 5 conditions:
      DMSO_w1 (smp_1781), DMSO_w2 (smp_1782), Trametinib 5 uM (smp_1721),
      Dabrafenib 5 uM (smp_1717), Palbociclib 5 uM (smp_1698).
    - Also encodes multinomial-sampled DepMap 26Q3 bulk TPM pseudocells at
      2,000 UMIs (Tahoe depth) and 50,000 UMIs (deep bulk-like) for A549,
      8505C (ATC), and B-CPAP (PTC).
    - Quantifies embedding geometry using purely parameter-free metrics
      (centroid Euclidean & cosine distances, energy distance, silhouette,
      nearest-centroid accuracy, and 1,000-permutation p-values) comparing:
        (a) DMSO_w1 vs DMSO_w2 same-plate well-replicate noise,
        (b) Drug vs DMSO perturbation shift, and
        (c) DepMap bulk TPM vs real Tahoe scRNA-seq input shift.

  Gate-0.3: Direct Drug x DNA Conditioning Bridge (cell_conditioning=)
    - Gate-0.3A: score_variant on TERT C228T (chr5:1295113:G>A, 100 KB) across
      14 cell-conditioned states (LOX-IMVI x 5, A549 x 5, A549 bulk 2k/50k,
      8505C bulk 2k, B-CPAP bulk 2k) to test whether MAPK/CDK4/6 drug states
      shift predicted TERT C228T activation beyond DMSO well-replicate noise.
    - Gate-0.3B: predict_interval (100 KB) on 4 drug-response loci (DUSP6,
      ETV5, RRM2, TERT) across 12 conditions (LOX-IMVI x 5, A549 x 5, A549
      bulk 2k/50k), comparing AlphaGenome 2's predicted drug-vs-DMSO shifts in
      SC_GENE_EXPRESSION_DENOISED and TSS +/-500 bp SC_ATAC / ATAC directly
      against real measured Tahoe-100M plate3 pseudobulk log2FC of the exact
      same cells.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import time
import urllib.request
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import cdist
from scipy.stats import pearsonr, spearmanr

from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, dna_output, variant_scorers

# ---------------------------------------------------------------------------
# Constants & verified GRCh38 genomic definitions (Ensembl REST verified)
# ---------------------------------------------------------------------------

DEFAULT_CACHE_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/ag2_gate0_cache"
)
DEFAULT_OUT_DIR = Path("results/EXPLORATORY_alphagenome2_gate0")

TAHOE_HF_BASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main"
PLATE3_SHARDS = list(range(3250, 3260))  # 10 shards on plate3 -> >=50-300 cells/cond

TARGET_CELL_LINES = {
    "CVCL_0023": {"name": "A549", "genotype": "KRAS_G12S"},
    "CVCL_0320": {"name": "HT-29", "genotype": "BRAF_V600E"},
    "CVCL_1381": {"name": "LOX-IMVI", "genotype": "BRAF_V600E+TERT_C228T"},
}

TARGET_SAMPLES = {
    "smp_1781": "DMSO_w1",
    "smp_1782": "DMSO_w2",
    "smp_1721": "Trametinib",
    "smp_1717": "Dabrafenib",
    "smp_1698": "Palbociclib",
}

GATE0_1_CONDITIONS = [
    ("UBERON:0002046", "thyroid_gland_bulk"),
    ("UBERON:0002046_CL:0002258", "thyroid_follicular_cell"),
    ("UBERON:0002046_CL:0000057", "thyroid_fibroblast"),
    ("EFO:0001086", "A549_catalog"),
    ("EFO:0001193", "HT29_catalog"),
]

# All GRCh38 REF bases verified via Ensembl REST API (4 Dec 2026).
# Note: For rs1867277 and rs965513, the GRCh38 reference base (A) is the
# thyroid cancer risk allele; Variant(REF=A, ALT=G) scores protective - risk,
# so risk_sign = -1 converts raw_score into (risk - protective).
GATE0_1_VARIANTS = [
    {
        "variant_label": "TERT_C228T",
        "chrom": "chr5",
        "pos": 1295113,
        "ref": "G",
        "alt": "A",
        "category": "somatic_promoter_driver",
        "target_genes": ["TERT", "CLPTM1L"],
        "risk_allele": "A",
        "risk_sign": 1,
        "note": "c.-124C>T (GRCh38 - strand G>A); creates de novo ETS/GABP binding site",
    },
    {
        "variant_label": "TERT_C250T",
        "chrom": "chr5",
        "pos": 1295135,
        "ref": "G",
        "alt": "A",
        "category": "somatic_promoter_driver",
        "target_genes": ["TERT", "CLPTM1L"],
        "risk_allele": "A",
        "risk_sign": 1,
        "note": "c.-146C>T (GRCh38 - strand G>A); creates de novo ETS/GABP binding site",
    },
    {
        "variant_label": "FOXE1_rs1867277",
        "chrom": "chr9",
        "pos": 97853632,
        "ref": "A",
        "alt": "G",
        "category": "gwas_promoter_5utr",
        "target_genes": ["FOXE1"],
        "risk_allele": "A",
        "risk_sign": -1,
        "note": "5' UTR c.-283G>A; GRCh38 REF=A is risk allele -> risk_minus_prot = -raw_score",
    },
    {
        "variant_label": "FOXE1_rs965513",
        "chrom": "chr9",
        "pos": 97793827,
        "ref": "A",
        "alt": "G",
        "category": "gwas_distal_enhancer",
        "target_genes": ["FOXE1", "PTCSC2"],
        "risk_allele": "A",
        "risk_sign": -1,
        "note": "~59 kb upstream of FOXE1; GRCh38 REF=A is risk allele -> risk_minus_prot = -raw_score",
    },
    {
        "variant_label": "PTCSC3_NKX2-1_rs944289",
        "chrom": "chr14",
        "pos": 36180040,
        "ref": "C",
        "alt": "T",
        "category": "gwas_14q13",
        "target_genes": ["PTCSC3", "NKX2-1", "MBIP"],
        "risk_allele": "T",
        "risk_sign": 1,
        "note": "14q13.3 thyroid cancer GWAS; ~3.2 kb from PTCSC3, ~337 kb from NKX2-1",
    },
    {
        "variant_label": "NRG1_rs2439302",
        "chrom": "chr8",
        "pos": 32574851,
        "ref": "G",
        "alt": "C",
        "category": "gwas_8p12",
        "target_genes": ["NRG1"],
        "risk_allele": "G",
        "risk_sign": -1,
        "note": "8p12 NRG1 intron 1 thyroid cancer GWAS; GRCh38 REF=G is risk allele -> risk_minus_prot = -raw_score",
    },
    {
        "variant_label": "DIRC3_rs966423",
        "chrom": "chr2",
        "pos": 217445617,
        "ref": "C",
        "alt": "T",
        "category": "gwas_2q35",
        "target_genes": ["DIRC3", "IGFBP5", "TNS1"],
        "risk_allele": "C",
        "risk_sign": -1,
        "note": "2q35 DIRC3 thyroid cancer GWAS; GRCh38 REF=C is risk allele -> risk_minus_prot = -raw_score",
    },
]

# Gate-0.3B drug-response test loci (Ensembl GRCh38 verified)
GATE0_3B_LOCI = [
    {
        "gene": "DUSP6",
        "ensembl_id": "ENSG00000139318",
        "chrom": "chr12",
        "start": 89347235,
        "end": 89352507,
        "strand": "-",
        "tss": 89352507,
        "pathway": "MAPK_direct_readout",
    },
    {
        "gene": "ETV5",
        "ensembl_id": "ENSG00000244405",
        "chrom": "chr3",
        "start": 186045536,
        "end": 186110318,
        "strand": "-",
        "tss": 186110318,
        "pathway": "MAPK_ETS_TF_TERT_driver",
    },
    {
        "gene": "RRM2",
        "ensembl_id": "ENSG00000171848",
        "chrom": "chr2",
        "start": 10120698,
        "end": 10213114,
        "strand": "+",
        "tss": 10120698,
        "pathway": "CDK4_6_E2F_Sphase",
    },
    {
        "gene": "TERT",
        "ensembl_id": "ENSG00000164362",
        "chrom": "chr5",
        "start": 1253147,
        "end": 1295086,
        "strand": "-",
        "tss": 1295086,
        "pathway": "Telomerase_promoter_ref",
    },
]

STUDY1_THYROID_LINES = [
    "8305C", "8505C", "B-CPAP", "BHT-101", "CAL-62", "FTC-133", "FTC-238",
    "HTC-C3", "IHH-4", "ML-1", "RO82-W-1", "TT", "TT2609-C02",
]


# ---------------------------------------------------------------------------
# Helpers: polite download, API retry, geometry metrics
# ---------------------------------------------------------------------------

def download_if_missing(url: str, dest: Path, max_retries: int = 4) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, max_retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "cellgemma-thyroid-gate0/1.0"})
            with urllib.request.urlopen(req, timeout=90) as resp, open(tmp, "wb") as f:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    f.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            if tmp.exists():
                tmp.unlink()
            if attempt == max_retries:
                raise RuntimeError(f"Failed downloading {url}: {exc}") from exc
            time.sleep(2.0 * attempt)
    return dest


def api_call_with_retry(fn, *args, max_retries: int = 4, sleep_after: float = 0.15, **kwargs):
    for attempt in range(1, max_retries + 1):
        try:
            res = fn(*args, **kwargs)
            if sleep_after > 0:
                time.sleep(sleep_after)
            return res
        except Exception as exc:
            if attempt == max_retries:
                raise
            wait = 2.0 * (2 ** (attempt - 1))
            print(f"  [retry {attempt}/{max_retries}] transient API error ({type(exc).__name__}: {exc}); sleeping {wait:.1f}s", flush=True)
            time.sleep(wait)


def cosine_sim(a: np.ndarray, b: np.ndarray) -> float:
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na == 0.0 or nb == 0.0:
        return float("nan")
    return float(np.dot(a, b) / (na * nb))


def energy_distance(X: np.ndarray, Y: np.ndarray) -> float:
    """Parameter-free energy distance E(X, Y) >= 0 (0 iff identical distributions)."""
    d_xy = cdist(X, Y, metric="euclidean").mean()
    d_xx = cdist(X, X, metric="euclidean").mean()
    d_yy = cdist(Y, Y, metric="euclidean").mean()
    return float(max(0.0, 2.0 * d_xy - d_xx - d_yy))


def pair_geometry_metrics(
    X: np.ndarray,
    Y: np.ndarray,
    n_perm: int = 1000,
    seed: int = 42,
) -> dict[str, float]:
    """Purely parameter-free geometric separation between two cell-embedding clouds."""
    rng = np.random.default_rng(seed)
    c_x = X.mean(axis=0)
    c_y = Y.mean(axis=0)
    cent_euc = float(np.linalg.norm(c_x - c_y))
    cent_cos = cosine_sim(c_x, c_y)
    ed = energy_distance(X, Y)

    # Leave-one-out nearest-centroid accuracy (0 fitted parameters!)
    nx, ny = len(X), len(Y)
    sum_x = X.sum(axis=0)
    sum_y = Y.sum(axis=0)
    correct = 0
    for i in range(nx):
        cx_loo = (sum_x - X[i]) / max(1, nx - 1)
        if np.linalg.norm(X[i] - cx_loo) < np.linalg.norm(X[i] - c_y):
            correct += 1
    for j in range(ny):
        cy_loo = (sum_y - Y[j]) / max(1, ny - 1)
        if np.linalg.norm(Y[j] - cy_loo) < np.linalg.norm(Y[j] - c_x):
            correct += 1
    nc_acc = float(correct / (nx + ny))

    # Balanced nearest-centroid accuracy (handles unequal group sizes like 128 vs 32)
    corr_x = sum(
        1 for i in range(nx)
        if np.linalg.norm(X[i] - (sum_x - X[i]) / max(1, nx - 1)) < np.linalg.norm(X[i] - c_y)
    ) / nx
    corr_y = sum(
        1 for j in range(ny)
        if np.linalg.norm(Y[j] - (sum_y - Y[j]) / max(1, ny - 1)) < np.linalg.norm(Y[j] - c_x)
    ) / ny
    nc_bal_acc = float(0.5 * (corr_x + corr_y))

    # Mean silhouette score (Euclidean)
    Z = np.vstack([X, Y])
    D = cdist(Z, Z, metric="euclidean")
    sils = []
    for i in range(nx):
        a = D[i, :nx].sum() / max(1, nx - 1)
        b = D[i, nx:].mean()
        sils.append((b - a) / max(a, b, 1e-12))
    for j in range(ny):
        idx = nx + j
        a = D[idx, nx:].sum() / max(1, ny - 1)
        b = D[idx, :nx].mean()
        sils.append((b - a) / max(a, b, 1e-12))
    sil = float(np.mean(sils))

    # Permutation p-value for centroid Euclidean distance
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(nx + ny)
        px = Z[perm[:nx]]
        py = Z[perm[nx:]]
        if float(np.linalg.norm(px.mean(axis=0) - py.mean(axis=0))) >= cent_euc:
            ge += 1
    p_perm = float((ge + 1) / (n_perm + 1))

    return {
        "n_a": int(nx),
        "n_b": int(ny),
        "centroid_euclidean": cent_euc,
        "centroid_cosine": cent_cos,
        "energy_distance": ed,
        "silhouette_euclidean": sil,
        "nearest_centroid_loo_acc": nc_acc,
        "nearest_centroid_loo_bal_acc": nc_bal_acc,
        "perm_p_centroid_euc": p_perm,
    }


# ---------------------------------------------------------------------------
# Data loading: Tahoe-100M plate3 raw UMI cells + DepMap 26Q3 bulk pseudocells
# ---------------------------------------------------------------------------

def load_tahoe_metadata_and_shards(cache_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[tuple[str, str], ad.AnnData], pd.DataFrame]:
    """Downloads (if not cached) metadata + plate3 shards 3250..3259 and builds raw-UMI AnnData."""
    print("[Data] Ensuring Tahoe-100M metadata & plate3 shards (3250..3259) in cache...", flush=True)
    gm_path = download_if_missing(f"{TAHOE_HF_BASE}/metadata/gene_metadata.parquet", cache_dir / "gene_metadata.parquet")
    sm_path = download_if_missing(f"{TAHOE_HF_BASE}/metadata/sample_metadata.parquet", cache_dir / "sample_metadata.parquet")

    gm = pd.read_parquet(gm_path)
    sm = pd.read_parquet(sm_path)
    sm_target = sm[sm["sample"].isin(TARGET_SAMPLES.keys())].copy()
    print("  Verified plate3 sample_metadata:", flush=True)
    for _, r in sm_target.iterrows():
        print(f"    {r['sample']} ({TARGET_SAMPLES[r['sample']]}): plate={r['plate']} drug={r['drug']} drugname_drugconc={r['drugname_drugconc']}", flush=True)

    # Download plate3 shards politely (max 4 workers)
    shard_paths = []
    jobs = []
    for s in PLATE3_SHARDS:
        dest = cache_dir / f"train-{s:05d}.parquet"
        url = f"{TAHOE_HF_BASE}/data/train-{s:05d}-of-03388.parquet"
        shard_paths.append(dest)
        if not (dest.exists() and dest.stat().st_size > 1000):
            jobs.append((url, dest))

    if jobs:
        print(f"  Downloading {len(jobs)} plate3 shards (max_workers=4)...", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(download_if_missing, u, d) for u, d in jobs]
            for fut in concurrent.futures.as_completed(futs):
                p = fut.result()
                print(f"    cached {p.name} ({p.stat().st_size / 1e6:.1f} MB)", flush=True)
    else:
        print(f"  All {len(shard_paths)} plate3 shards already cached.", flush=True)

    # Build clean Ensembl vocabulary
    gm_valid = (
        gm[gm["ensembl_id"].astype(str).str.startswith("ENSG")]
        .drop_duplicates(subset=["token_id"])
        .drop_duplicates(subset=["ensembl_id"])
        .reset_index(drop=True)
    )
    tok_to_col = {int(t): i for i, t in enumerate(gm_valid["token_id"].values)}
    ensg_names = gm_valid["ensembl_id"].values
    sym_names = gm_valid["gene_symbol"].values

    # Collect target cells across all 10 shards
    target_cl_set = set(TARGET_CELL_LINES.keys())
    target_smp_set = set(TARGET_SAMPLES.keys())
    buckets: dict[tuple[str, str], list[tuple[np.ndarray, np.ndarray]]] = {
        (cl_id, smp): [] for cl_id in TARGET_CELL_LINES for smp in TARGET_SAMPLES
    }

    for sp in shard_paths:
        df = pd.read_parquet(sp, columns=["genes", "expressions", "sample", "cell_line_id"])
        mask = df["cell_line_id"].isin(target_cl_set) & df["sample"].isin(target_smp_set)
        sub = df.loc[mask]
        for cl_id, smp, g_arr, e_arr in zip(
            sub["cell_line_id"].values,
            sub["sample"].values,
            sub["genes"].values,
            sub["expressions"].values,
        ):
            buckets[(cl_id, smp)].append((g_arr, e_arr))

    # Build sparse raw-integer UMI AnnData per (cell_line_name, cond_name)
    adatas: dict[tuple[str, str], ad.AnnData] = {}
    summary_rows = []
    for cl_id, cl_info in TARGET_CELL_LINES.items():
        cl_name = cl_info["name"]
        for smp, cond_name in TARGET_SAMPLES.items():
            cells = buckets[(cl_id, smp)]
            rows, cols, vals = [], [], []
            for r_idx, (g_arr, e_arr) in enumerate(cells):
                for g, e in zip(g_arr, e_arr):
                    if e > 0:
                        col = tok_to_col.get(int(g))
                        if col is not None:
                            rows.append(r_idx)
                            cols.append(col)
                            vals.append(int(round(float(e))))
            X = sparse.csr_matrix(
                (np.array(vals, dtype=np.int32), (rows, cols)),
                shape=(len(cells), len(ensg_names)),
            )
            var_df = pd.DataFrame({"gene_symbol": sym_names}, index=pd.Index(ensg_names, name="ensembl_id"))
            obs_df = pd.DataFrame(
                {
                    "cell_line": cl_name,
                    "cell_line_id": cl_id,
                    "sample": smp,
                    "condition": cond_name,
                },
                index=pd.Index([f"{cl_name}_{cond_name}_{i}" for i in range(len(cells))]),
            )
            adata = ad.AnnData(X=X, obs=obs_df, var=var_df)
            umis = np.asarray(X.sum(axis=1)).ravel()
            ngenes = np.asarray((X > 0).sum(axis=1)).ravel()
            adatas[(cl_name, cond_name)] = adata
            summary_rows.append(
                {
                    "cell_line": cl_name,
                    "cell_line_id": cl_id,
                    "genotype": cl_info["genotype"],
                    "sample": smp,
                    "condition": cond_name,
                    "n_cells_collected": len(cells),
                    "median_umi": float(np.median(umis)) if len(umis) else 0.0,
                    "mean_umi": float(np.mean(umis)) if len(umis) else 0.0,
                    "median_genes_detected": float(np.median(ngenes)) if len(ngenes) else 0.0,
                }
            )
    summary_df = pd.DataFrame(summary_rows)
    print("  Collected Tahoe plate3 raw-UMI cell counts:", flush=True)
    print(summary_df[["cell_line", "condition", "n_cells_collected", "median_umi", "median_genes_detected"]].to_string(index=False), flush=True)
    return gm_valid, sm_target, adatas, summary_df


def build_depmap_bulk_pseudocells(
    gm_valid: pd.DataFrame,
    n_cells: int = 32,
    depths: tuple[int, ...] = (2000, 50000),
    seed: int = 42,
) -> dict[tuple[str, str], ad.AnnData]:
    """Builds multinomial-sampled integer UMI pseudocells from DepMap 26Q3 bulk TPM."""
    ensg_names = gm_valid["ensembl_id"].values
    sym_names = gm_valid["gene_symbol"].values
    sym_to_col = {str(s): i for i, s in enumerate(sym_names)}

    profiles: dict[str, np.ndarray] = {}

    # 1. A549 bulk DepMap 26Q3
    a549_df = pd.read_csv("data/depmap_26q3/A549_26Q3.csv")
    vec = np.zeros(len(ensg_names), dtype=np.float64)
    row0 = a549_df.iloc[0]
    for col in a549_df.columns[6:]:
        sym = col.split(" (")[0]
        idx = sym_to_col.get(sym)
        if idx is not None:
            log2tpm1 = float(row0[col])
            if np.isfinite(log2tpm1) and log2tpm1 > 0:
                vec[idx] = max(0.0, (2.0 ** log2tpm1) - 1.0)
    profiles["A549"] = vec

    # 2. 8505C (ATC) and B-CPAP (PTC) from DepMap 26Q3 thyroid expression file
    thy_df = pd.read_csv("data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv", index_col=0)
    for line_name in ["8505C", "B-CPAP"]:
        sub = thy_df[thy_df["CellLineName"] == line_name]
        if len(sub) == 0:
            raise ValueError(f"Missing {line_name} in depmap_26q3_thyroid_expression_log2tpm1.csv")
        r = sub.iloc[0]
        v = np.zeros(len(ensg_names), dtype=np.float64)
        for col in thy_df.columns[4:]:
            idx = sym_to_col.get(col)
            if idx is not None:
                log2tpm1 = float(r[col])
                if np.isfinite(log2tpm1) and log2tpm1 > 0:
                    v[idx] = max(0.0, (2.0 ** log2tpm1) - 1.0)
        profiles[line_name] = v

    rng = np.random.default_rng(seed)
    out: dict[tuple[str, str], ad.AnnData] = {}
    for line_name, tpm in profiles.items():
        probs = tpm / tpm.sum()
        for depth in depths:
            tag = f"Bulk_{depth // 1000}k"
            counts = rng.multinomial(depth, probs, size=n_cells).astype(np.int32)
            X = sparse.csr_matrix(counts)
            var_df = pd.DataFrame({"gene_symbol": sym_names}, index=pd.Index(ensg_names, name="ensembl_id"))
            obs_df = pd.DataFrame(
                {"cell_line": line_name, "condition": tag, "umi_depth": depth},
                index=pd.Index([f"{line_name}_{tag}_{i}" for i in range(n_cells)]),
            )
            out[(line_name, tag)] = ad.AnnData(X=X, obs=obs_df, var=var_df)
    return out


def subsample_adata(adata: ad.AnnData, max_cells: int, seed: int = 42) -> ad.AnnData:
    if adata.n_obs <= max_cells:
        return adata.copy()
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(adata.n_obs, size=max_cells, replace=False))
    return adata[idx].copy()


def compute_empirical_plate3_pseudobulk(
    adatas: dict[tuple[str, str], ad.AnnData],
    genes: list[str],
) -> pd.DataFrame:
    """Computes exact CPM & log2FC (vs DMSO_w1 and DMSO_w2) from the exact plate3 cells."""
    rows = []
    for cl_name in ["LOX-IMVI", "A549", "HT-29"]:
        cpm_by_cond: dict[str, dict[str, float]] = {}
        det_by_cond: dict[str, dict[str, float]] = {}
        for cond_name in TARGET_SAMPLES.values():
            a = adatas[(cl_name, cond_name)]
            sym_arr = a.var["gene_symbol"].values
            tot_umi = float(a.X.sum())
            cpm_by_cond[cond_name] = {}
            det_by_cond[cond_name] = {}
            for g in genes:
                matches = np.where(sym_arr == g)[0]
                if len(matches) == 0:
                    cpm_by_cond[cond_name][g] = float("nan")
                    det_by_cond[cond_name][g] = float("nan")
                else:
                    col = np.asarray(a.X[:, matches[0]].toarray()).ravel()
                    cpm_by_cond[cond_name][g] = float(col.sum() * 1e6 / max(tot_umi, 1.0))
                    det_by_cond[cond_name][g] = float((col > 0).mean())
        for cond_name in TARGET_SAMPLES.values():
            for g in genes:
                c = cpm_by_cond[cond_name][g]
                c_w1 = cpm_by_cond["DMSO_w1"][g]
                c_w2 = cpm_by_cond["DMSO_w2"][g]
                c_dmso_mean = 0.5 * (c_w1 + c_w2)
                rows.append(
                    {
                        "cell_line": cl_name,
                        "condition": cond_name,
                        "n_cells": adatas[(cl_name, cond_name)].n_obs,
                        "gene": g,
                        "cpm": c,
                        "frac_cells_detected": det_by_cond[cond_name][g],
                        "log2fc_vs_DMSO_w1": float(np.log2((c + 1.0) / (c_w1 + 1.0))),
                        "log2fc_vs_DMSO_w2": float(np.log2((c + 1.0) / (c_w2 + 1.0))),
                        "log2fc_vs_DMSO_mean": float(np.log2((c + 1.0) / (c_dmso_mean + 1.0))),
                    }
                )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Gate-0.1: Thyroid Reference Catalog & Variant Cell-Type Specificity
# ---------------------------------------------------------------------------

def run_gate0_1(client: dna_client.DnaClient, out_dir: Path, force: bool = False) -> dict[str, Any]:
    print("\n=== GATE-0.1: Thyroid Catalog & 7-Variant Cell-Type Specificity ===", flush=True)
    cat_csv = out_dir / "EXPLORATORY_ag2_thyroid_catalog.csv"
    full_csv = out_dir / "EXPLORATORY_gate0_1_variant_scores_full.csv"
    summ_csv = out_dir / "EXPLORATORY_gate0_1_variant_summary.csv"

    all_cat = api_call_with_retry(client.supported_conditions, sleep_after=0.0).copy()
    all_cat["condition"] = all_cat["condition"].astype(str)
    all_cat["biosample_name"] = all_cat["biosample_name"].astype(str)
    all_cat["biosample_type"] = all_cat["biosample_type"].astype(str)
    thy_cat = all_cat[
        all_cat["biosample_name"].str.lower().str.contains("thyroid")
        | all_cat["condition"].str.contains("UBERON:0002046")
    ].copy().sort_values("condition")
    thy_cat.to_csv(cat_csv, index=False)

    # Exact verification of Study #1's 13 thyroid cancer cell lines in AG2's 265 cell lines
    cell_lines_cat = all_cat[all_cat["biosample_type"] == "cell_line"]
    cl_names_lower = set(cell_lines_cat["biosample_name"].str.strip().str.lower())
    matched_study1 = [
        x for x in STUDY1_THYROID_LINES
        if x.lower() in cl_names_lower or x.replace("-", "").lower() in cl_names_lower
    ]
    print(f"  Total AG2 human conditions: {len(all_cat)} (cell_lines={len(cell_lines_cat)}, thyroid={len(thy_cat)})", flush=True)
    print(f"  Study #1 13 thyroid lines present in AG2 catalog: {len(matched_study1)}/13 ({matched_study1})", flush=True)

    if full_csv.exists() and summ_csv.exists() and not force:
        print("  Gate-0.1 variant CSVs already exist; reusing (--force to rerun).", flush=True)
        full_df = pd.read_csv(full_csv)
        summ_df = pd.read_csv(summ_csv)
    else:
        vscorers = [
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["ATAC"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_GENE_EXPRESSION"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_ATAC"],
        ]
        all_dfs = []
        total_calls = len(GATE0_1_VARIANTS) * len(GATE0_1_CONDITIONS)
        call_i = 0
        for vinfo in GATE0_1_VARIANTS:
            var = genome.Variant(vinfo["chrom"], vinfo["pos"], vinfo["ref"], vinfo["alt"])
            iv = var.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
            for curie, cond_label in GATE0_1_CONDITIONS:
                call_i += 1
                print(f"  [{call_i:02d}/{total_calls}] {vinfo['variant_label']} x {cond_label} ({curie})", flush=True)
                out = api_call_with_retry(
                    client.score_variant,
                    interval=iv,
                    variant=var,
                    condition=curie,
                    variant_scorers=vscorers,
                    sleep_after=0.12,
                )
                tidy = variant_scorers.tidy_scores(out)
                tidy["variant_label"] = vinfo["variant_label"]
                tidy["category"] = vinfo["category"]
                tidy["condition_curie"] = curie
                tidy["condition_label"] = cond_label
                tidy["risk_allele"] = vinfo["risk_allele"]
                tidy["risk_sign"] = vinfo["risk_sign"]
                tidy["risk_oriented_score"] = tidy["raw_score"] * vinfo["risk_sign"]
                # Keep target genes + chromatin (gene_name is NA for ATAC/SC_ATAC) + top +/-3 genes by |raw_score|
                target_set = set(vinfo["target_genes"])
                keep_mask = tidy["gene_name"].isin(target_set) | tidy["gene_name"].isna()
                # Also record the single top-magnitude gene per (output_type) for unbiased discovery
                for ot, grp in tidy[tidy["gene_name"].notna()].groupby("output_type"):
                    top_genes = grp.reindex(grp["raw_score"].abs().sort_values(ascending=False).index)["gene_name"].dropna().unique()[:3]
                    keep_mask |= (tidy["output_type"] == ot) & tidy["gene_name"].isin(top_genes)
                all_dfs.append(tidy.loc[keep_mask].copy())

        full_df = pd.concat(all_dfs, ignore_index=True)
        full_df.to_csv(full_csv, index=False)

        # Build clean per-(variant, condition, target_gene_or_ATAC, output_type) summary
        srows = []
        for vinfo in GATE0_1_VARIANTS:
            vlab = vinfo["variant_label"]
            primary_gene = vinfo["target_genes"][0]
            sub_v = full_df[full_df["variant_label"] == vlab]
            for curie, cond_label in GATE0_1_CONDITIONS:
                sub_vc = sub_v[sub_v["condition_label"] == cond_label]
                # Chromatin outputs (gene_name is NaN)
                for ot in ["ATAC", "SC_ATAC"]:
                    g = sub_vc[sub_vc["output_type"] == ot]
                    if len(g):
                        srows.append(
                            {
                                "variant_label": vlab,
                                "category": vinfo["category"],
                                "condition_label": cond_label,
                                "condition_curie": curie,
                                "target_gene": "(local_chromatin)",
                                "output_type": ot,
                                "imputation_modes": ",".join(sorted(g["imputation_mode"].astype(str).unique())),
                                "n_tracks": int(len(g)),
                                "mean_raw_score": float(g["raw_score"].mean()),
                                "max_abs_raw_score": float(g.loc[g["raw_score"].abs().idxmax(), "raw_score"]),
                                "mean_risk_score": float(g["risk_oriented_score"].mean()),
                                "max_abs_risk_score": float(g.loc[g["risk_oriented_score"].abs().idxmax(), "risk_oriented_score"]),
                                "risk_sign": vinfo["risk_sign"],
                            }
                        )
                # Expression outputs for each canonical target gene AND top hit gene
                for ot in ["RNA_SEQ", "SC_GENE_EXPRESSION"]:
                    g_ot = sub_vc[sub_vc["output_type"] == ot]
                    if len(g_ot) == 0:
                        continue
                    genes_to_report = list(vinfo["target_genes"])
                    # Also find strongest gene in the 1 Mb window
                    top_idx = g_ot["raw_score"].abs().idxmax()
                    top_gene = str(g_ot.loc[top_idx, "gene_name"])
                    if top_gene not in genes_to_report:
                        genes_to_report.append(top_gene)
                    for tg in genes_to_report:
                        g = g_ot[g_ot["gene_name"] == tg]
                        if len(g):
                            srows.append(
                                {
                                    "variant_label": vlab,
                                    "category": vinfo["category"],
                                    "condition_label": cond_label,
                                    "condition_curie": curie,
                                    "target_gene": tg if tg in vinfo["target_genes"] else f"{tg} (top_1Mb_hit)",
                                    "output_type": ot,
                                    "imputation_modes": ",".join(sorted(g["imputation_mode"].astype(str).unique())),
                                    "n_tracks": int(len(g)),
                                    "mean_raw_score": float(g["raw_score"].mean()),
                                    "max_abs_raw_score": float(g.loc[g["raw_score"].abs().idxmax(), "raw_score"]),
                                    "mean_risk_score": float(g["risk_oriented_score"].mean()),
                                    "max_abs_risk_score": float(g.loc[g["risk_oriented_score"].abs().idxmax(), "risk_oriented_score"]),
                                    "risk_sign": vinfo["risk_sign"],
                                }
                            )
        summ_df = pd.DataFrame(srows)
        summ_df.to_csv(summ_csv, index=False)

    return {
        "n_total_ag2_conditions": int(len(all_cat)),
        "n_ag2_cell_lines": int(len(cell_lines_cat)),
        "n_thyroid_conditions": int(len(thy_cat)),
        "study1_thyroid_lines_in_ag2": matched_study1,
        "n_variant_score_rows": int(len(full_df)),
        "n_summary_rows": int(len(summ_df)),
    }


# ---------------------------------------------------------------------------
# Gate-0.2: Single-Cell Encoder (client.encode_cells) Stress Test
# ---------------------------------------------------------------------------

def run_gate0_2(
    client: dna_client.DnaClient,
    tahoe_adatas: dict[tuple[str, str], ad.AnnData],
    bulk_adatas: dict[tuple[str, str], ad.AnnData],
    out_dir: Path,
    cache_dir: Path,
    max_encode_cells: int = 128,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== GATE-0.2: client.encode_cells State vs Well Noise vs Bulk Shift ===", flush=True)
    emb_npz = cache_dir / "gate0_2_embeddings.npz"
    cos_csv = out_dir / "EXPLORATORY_gate0_2_centroid_cosine.csv"
    euc_csv = out_dir / "EXPLORATORY_gate0_2_centroid_euclidean.csv"
    pair_csv = out_dir / "EXPLORATORY_gate0_2_pairwise_metrics.csv"
    pca_csv = out_dir / "EXPLORATORY_gate0_2_pca_coords.csv"

    ordered_keys: list[tuple[str, str, str]] = []  # (label, source, key_tuple)
    for cl in ["LOX-IMVI", "A549", "HT-29"]:
        for cond in ["DMSO_w1", "DMSO_w2", "Trametinib", "Dabrafenib", "Palbociclib"]:
            ordered_keys.append((f"{cl}__{cond}", "tahoe_plate3", (cl, cond)))
    for cl in ["A549", "8505C", "B-CPAP"]:
        for tag in ["Bulk_2k", "Bulk_50k"]:
            ordered_keys.append((f"{cl}__{tag}", "depmap_bulk", (cl, tag)))

    embs: dict[str, np.ndarray] = {}
    if emb_npz.exists() and not force:
        print(f"  Reusing cached embeddings from {emb_npz.name} (--force to rerun).", flush=True)
        loaded = np.load(emb_npz)
        for lab, _, _ in ordered_keys:
            embs[lab] = loaded[lab]
    else:
        for i, (lab, src, key) in enumerate(ordered_keys, 1):
            a = tahoe_adatas[key] if src == "tahoe_plate3" else bulk_adatas[key]
            a_sub = subsample_adata(a, max_cells=max_encode_cells, seed=42)
            print(f"  [{i:02d}/{len(ordered_keys)}] encode_cells {lab} (n={a_sub.n_obs})", flush=True)
            e = api_call_with_retry(client.encode_cells, a_sub, progress_bar=False, max_workers=4, sleep_after=0.1)
            embs[lab] = np.asarray(e, dtype=np.float32)
        np.savez_compressed(emb_npz, **embs)

    labels = [x[0] for x in ordered_keys]
    centroids = np.vstack([embs[lab].mean(axis=0) for lab in labels])
    n_k = len(labels)
    cos_mat = np.zeros((n_k, n_k), dtype=np.float64)
    euc_mat = np.zeros((n_k, n_k), dtype=np.float64)
    for i in range(n_k):
        for j in range(n_k):
            cos_mat[i, j] = cosine_sim(centroids[i], centroids[j])
            euc_mat[i, j] = float(np.linalg.norm(centroids[i] - centroids[j]))

    pd.DataFrame(cos_mat, index=labels, columns=labels).to_csv(cos_csv)
    pd.DataFrame(euc_mat, index=labels, columns=labels).to_csv(euc_csv)

    # Focused biological & technical comparisons
    comparisons = []
    for cl in ["LOX-IMVI", "A549", "HT-29"]:
        comparisons.append((cl, "well_replicate_noise", f"{cl}__DMSO_w1", f"{cl}__DMSO_w2"))
        for drug in ["Trametinib", "Dabrafenib", "Palbociclib"]:
            comparisons.append((cl, "drug_vs_DMSO_w1", f"{cl}__{drug}", f"{cl}__DMSO_w1"))
            comparisons.append((cl, "drug_vs_DMSO_w2", f"{cl}__{drug}", f"{cl}__DMSO_w2"))
    # Bulk-to-single-cell input-shift checks (exact analog of Study #1!)
    comparisons.extend([
        ("A549", "bulk_vs_scRNA_same_line", "A549__Bulk_2k", "A549__DMSO_w1"),
        ("A549", "bulk_vs_scRNA_same_line", "A549__Bulk_50k", "A549__DMSO_w1"),
        ("A549", "bulk_depth_shift", "A549__Bulk_2k", "A549__Bulk_50k"),
        ("cross_line", "scRNA_different_lines", "A549__DMSO_w1", "LOX-IMVI__DMSO_w1"),
        ("cross_line", "scRNA_different_lines", "A549__DMSO_w1", "HT-29__DMSO_w1"),
        ("cross_line", "scRNA_different_lines", "LOX-IMVI__DMSO_w1", "HT-29__DMSO_w1"),
        ("thyroid_bulk", "bulk_vs_scRNA_cross_line", "8505C__Bulk_2k", "LOX-IMVI__DMSO_w1"),
        ("thyroid_bulk", "bulk_vs_scRNA_cross_line", "B-CPAP__Bulk_2k", "LOX-IMVI__DMSO_w1"),
        ("thyroid_bulk", "bulk_vs_bulk_thyroid_vs_A549", "8505C__Bulk_2k", "A549__Bulk_2k"),
        ("thyroid_bulk", "bulk_vs_bulk_thyroid_vs_A549", "B-CPAP__Bulk_2k", "A549__Bulk_2k"),
        ("thyroid_bulk", "bulk_vs_bulk_ATC_vs_PTC", "8505C__Bulk_2k", "B-CPAP__Bulk_2k"),
        ("thyroid_bulk", "bulk_vs_bulk_ATC_vs_PTC_50k", "8505C__Bulk_50k", "B-CPAP__Bulk_50k"),
    ])

    pair_rows = []
    for group_name, comp_type, la, lb in comparisons:
        m = pair_geometry_metrics(embs[la], embs[lb], n_perm=1000, seed=42)
        pair_rows.append({"group": group_name, "comparison_type": comp_type, "group_a": la, "group_b": lb, **m})
    pair_df = pd.DataFrame(pair_rows)

    # Add explicit signal-to-well-noise ratio per cell line
    noise_euc = {
        r["group"]: r["centroid_euclidean"]
        for _, r in pair_df[pair_df["comparison_type"] == "well_replicate_noise"].iterrows()
    }
    pair_df["ratio_to_own_line_well_noise"] = pair_df.apply(
        lambda r: (r["centroid_euclidean"] / noise_euc[r["group"]]) if r["group"] in noise_euc and noise_euc[r["group"]] > 0 else np.nan,
        axis=1,
    )
    pair_df.to_csv(pair_csv, index=False)

    # Save 2D PCA coordinates (SVD on centered matrix — purely unsupervised visualization!)
    all_X = np.vstack([embs[lab] for lab in labels])
    all_meta = []
    for lab, src, (cl, cond) in ordered_keys:
        for i in range(len(embs[lab])):
            all_meta.append({"label": lab, "source": src, "cell_line": cl, "condition": cond, "cell_idx": i})
    Xc = all_X - all_X.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(Xc, full_matrices=False)
    var_exp = (S ** 2) / np.sum(S ** 2)
    pca_df = pd.DataFrame(all_meta)
    pca_df["PC1"] = U[:, 0] * S[0]
    pca_df["PC2"] = U[:, 1] * S[1]
    pca_df["PC3"] = U[:, 2] * S[2]
    pca_df.to_csv(pca_csv, index=False)

    print("  Gate-0.2 key geometric separations:", flush=True)
    cols_show = ["group", "comparison_type", "group_a", "group_b", "centroid_euclidean", "ratio_to_own_line_well_noise", "nearest_centroid_loo_bal_acc", "perm_p_centroid_euc"]
    print(pair_df[cols_show].to_string(index=False), flush=True)

    return {
        "n_conditions_encoded": len(ordered_keys),
        "embedding_dim": int(all_X.shape[1]),
        "pca_var_explained_top3": [float(var_exp[0]), float(var_exp[1]), float(var_exp[2])],
        "well_noise_centroid_euc": {k: float(v) for k, v in noise_euc.items()},
    }


# ---------------------------------------------------------------------------
# Gate-0.3: Direct Drug x DNA Conditioning Bridge (cell_conditioning=)
# ---------------------------------------------------------------------------

def run_gate0_3(
    client: dna_client.DnaClient,
    tahoe_adatas: dict[tuple[str, str], ad.AnnData],
    bulk_adatas: dict[tuple[str, str], ad.AnnData],
    empirical_df: pd.DataFrame,
    out_dir: Path,
    max_cond_cells: int = 64,
    force: bool = False,
) -> dict[str, Any]:
    print("\n=== GATE-0.3: Direct Drug x DNA Bridge (cell_conditioning=) ===", flush=True)
    tert_csv = out_dir / "EXPLORATORY_gate0_3A_tert_c228t_conditioned.csv"
    loci_csv = out_dir / "EXPLORATORY_gate0_3B_loci_conditioned.csv"
    loci_cmp_csv = out_dir / "EXPLORATORY_gate0_3B_vs_measured_tahoe.csv"

    # Build conditioning set (exact uniform cap = 64 real cells, 32 bulk pseudocells)
    cond_specs: list[tuple[str, str, str, ad.AnnData]] = []  # (cond_id, cell_line, cond_name, adata)
    for cl in ["LOX-IMVI", "A549"]:
        for cond in ["DMSO_w1", "DMSO_w2", "Trametinib", "Dabrafenib", "Palbociclib"]:
            a_sub = subsample_adata(tahoe_adatas[(cl, cond)], max_cells=max_cond_cells, seed=42)
            cond_specs.append((f"{cl}__{cond}", cl, cond, a_sub))
    for cl, tag in [("A549", "Bulk_2k"), ("A549", "Bulk_50k"), ("8505C", "Bulk_2k"), ("B-CPAP", "Bulk_2k")]:
        cond_specs.append((f"{cl}__{tag}", cl, tag, bulk_adatas[(cl, tag)]))

    # --- Gate-0.3A: score_variant on TERT C228T across all 14 cell-conditioned states ---
    if tert_csv.exists() and not force:
        print("  Gate-0.3A CSV exists; reusing (--force to rerun).", flush=True)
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
        trows = []
        for idx, (cid, cl, cond, adata) in enumerate(cond_specs, 1):
            print(f"  [3A {idx:02d}/{len(cond_specs)}] score_variant TERT_C228T | {cid} (n={adata.n_obs})", flush=True)
            v_out = api_call_with_retry(
                client.score_variant,
                interval=tert_iv,
                variant=tert_var,
                variant_scorers=vsc,
                cell_conditioning=adata,
                cell_condition_name=cid,
                sleep_after=0.12,
            )
            tidy = variant_scorers.tidy_scores(v_out)
            rec = {"condition_id": cid, "cell_line": cl, "condition": cond, "n_cells": int(adata.n_obs)}
            for ot, target_gene in [
                ("SC_GENE_EXPRESSION_DENOISED", "TERT"),
                ("RNA_SEQ", "TERT"),
                ("SC_GENE_EXPRESSION_DENOISED", "CLPTM1L"),
                ("SC_ATAC", None),
                ("ATAC", None),
            ]:
                if target_gene is None:
                    sub = tidy[tidy["output_type"] == ot]
                    col_prefix = ot
                else:
                    sub = tidy[(tidy["output_type"] == ot) & (tidy["gene_name"] == target_gene)]
                    col_prefix = f"{target_gene}_{ot}"
                rec[f"{col_prefix}_mean"] = float(sub["raw_score"].mean()) if len(sub) else float("nan")
                rec[f"{col_prefix}_max_abs"] = (
                    float(sub.loc[sub["raw_score"].abs().idxmax(), "raw_score"]) if len(sub) else float("nan")
                )
            trows.append(rec)
        tert_df = pd.DataFrame(trows)
        # Add delta vs own-line DMSO_w1 for LOX-IMVI & A549
        dmso_ref = tert_df[tert_df["condition"] == "DMSO_w1"].set_index("cell_line")
        for col in ["TERT_SC_GENE_EXPRESSION_DENOISED_mean", "TERT_RNA_SEQ_mean", "SC_ATAC_mean", "ATAC_mean"]:
            tert_df[f"delta_vs_DMSO_w1__{col}"] = tert_df.apply(
                lambda r: (r[col] - dmso_ref.loc[r["cell_line"], col]) if r["cell_line"] in dmso_ref.index else np.nan,
                axis=1,
            )
        tert_df.to_csv(tert_csv, index=False)

    print("  Gate-0.3A TERT C228T conditioned scores:", flush=True)
    print(
        tert_df[
            [
                "condition_id",
                "n_cells",
                "TERT_SC_GENE_EXPRESSION_DENOISED_mean",
                "TERT_RNA_SEQ_mean",
                "SC_ATAC_mean",
                "ATAC_mean",
            ]
        ].to_string(index=False),
        flush=True,
    )

    # --- Gate-0.3B: predict_interval on DUSP6, ETV5, RRM2, TERT across 12 conditions ---
    cond_specs_3b = [x for x in cond_specs if x[1] in ("LOX-IMVI", "A549")]
    if loci_csv.exists() and not force:
        print("  Gate-0.3B CSV exists; reusing (--force to rerun).", flush=True)
        loci_df = pd.read_csv(loci_csv)
    else:
        lrows = []
        total_3b = len(cond_specs_3b) * len(GATE0_3B_LOCI)
        k = 0
        for locus in GATE0_3B_LOCI:
            iv = genome.Interval(locus["chrom"], locus["start"], locus["end"]).resize(dna_client.SEQUENCE_LENGTH_100KB)
            tss_rel = locus["tss"] - iv.start
            prom_lo = max(0, tss_rel - 500)
            prom_hi = min(iv.width, tss_rel + 500)
            gene_lo = max(0, locus["start"] - iv.start)
            gene_hi = min(iv.width, locus["end"] - iv.start)
            for cid, cl, cond, adata in cond_specs_3b:
                k += 1
                print(f"  [3B {k:02d}/{total_3b}] predict_interval {locus['gene']} | {cid}", flush=True)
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
                    sleep_after=0.12,
                )
                # 1. Strand-matched SC_GENE_EXPRESSION_DENOISED
                ged_ad = pred.sc_gene_expression_denoised.to_anndata()
                gmask = ged_ad.obs["gene_name"] == locus["gene"]
                smask = ged_ad.var["strand"] == locus["strand"]
                if gmask.any() and smask.any():
                    sc_expr_val = float(ged_ad.X[gmask.values][:, smask.values].mean())
                else:
                    sc_expr_val = float("nan")

                # 2. Promoter TSS +/- 500 bp SC_ATAC & ATAC (1 bp resolution)
                sc_atac_prom = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean())
                sc_atac_prom_max = float(pred.sc_atac.values[prom_lo:prom_hi, :].mean(axis=1).max())
                atac_prom = float(pred.atac.values[prom_lo:prom_hi, :].mean())
                atac_prom_max = float(pred.atac.values[prom_lo:prom_hi, :].mean(axis=1).max())

                # 3. Strand-matched gene-body RNA_SEQ (1 bp resolution, mean over strand-matched tracks)
                rna_meta = pred.rna_seq.metadata
                rna_smask = (rna_meta["strand"] == locus["strand"]).values
                if rna_smask.any():
                    rna_body = float(pred.rna_seq.values[gene_lo:gene_hi, rna_smask].mean())
                else:
                    rna_body = float(pred.rna_seq.values[gene_lo:gene_hi, :].mean())

                lrows.append(
                    {
                        "gene": locus["gene"],
                        "pathway": locus["pathway"],
                        "strand": locus["strand"],
                        "condition_id": cid,
                        "cell_line": cl,
                        "condition": cond,
                        "n_cells": int(adata.n_obs),
                        "ag2_sc_expr_denoised": sc_expr_val,
                        "ag2_rna_seq_body": rna_body,
                        "ag2_sc_atac_prom_mean": sc_atac_prom,
                        "ag2_sc_atac_prom_peak": sc_atac_prom_max,
                        "ag2_atac_prom_mean": atac_prom,
                        "ag2_atac_prom_peak": atac_prom_max,
                    }
                )
        loci_df = pd.DataFrame(lrows)
        loci_df.to_csv(loci_csv, index=False)

    # Compute predicted log2FC vs DMSO_w1 & DMSO_mean, merge with empirical Tahoe plate3 log2FC
    eps = 1e-4
    ref_w1 = loci_df[loci_df["condition"] == "DMSO_w1"].set_index(["cell_line", "gene"])
    ref_w2 = loci_df[loci_df["condition"] == "DMSO_w2"].set_index(["cell_line", "gene"])
    cmp_rows = []
    for _, r in loci_df.iterrows():
        key = (r["cell_line"], r["gene"])
        w1 = ref_w1.loc[key]
        w2 = ref_w2.loc[key]
        rec = dict(r)
        for mcol in [
            "ag2_sc_expr_denoised",
            "ag2_rna_seq_body",
            "ag2_sc_atac_prom_mean",
            "ag2_atac_prom_mean",
        ]:
            v = float(r[mcol])
            v1 = float(w1[mcol])
            v2 = float(w2[mcol])
            vm = 0.5 * (v1 + v2)
            rec[f"pred_log2fc_w1__{mcol}"] = float(np.log2((v + eps) / (v1 + eps)))
            rec[f"pred_log2fc_dmean__{mcol}"] = float(np.log2((v + eps) / (vm + eps)))
        cmp_rows.append(rec)
    cmp_df = pd.DataFrame(cmp_rows)
    cmp_df = cmp_df.merge(
        empirical_df[["cell_line", "condition", "gene", "cpm", "frac_cells_detected", "log2fc_vs_DMSO_w1", "log2fc_vs_DMSO_mean"]],
        on=["cell_line", "condition", "gene"],
        how="left",
    )
    cmp_df.to_csv(loci_cmp_csv, index=False)

    # Correlate AlphaGenome 2 predicted drug log2FC vs real measured Tahoe plate3 log2FC
    # across the 24 real drug x cell_line x locus points (2 lines x 3 drugs x 4 loci)
    drug_sub = cmp_df[cmp_df["condition"].isin(["Trametinib", "Dabrafenib", "Palbociclib"])].dropna(
        subset=["log2fc_vs_DMSO_mean", "pred_log2fc_dmean__ag2_sc_expr_denoised"]
    )
    corrs = {}
    for mcol in ["ag2_sc_expr_denoised", "ag2_rna_seq_body", "ag2_sc_atac_prom_mean", "ag2_atac_prom_mean"]:
        x = drug_sub["log2fc_vs_DMSO_mean"].values
        y = drug_sub[f"pred_log2fc_dmean__{mcol}"].values
        pr, pp = pearsonr(x, y)
        sr, sp = spearmanr(x, y)
        corrs[mcol] = {
            "n_points": int(len(x)),
            "pearson_r": float(pr),
            "pearson_p": float(pp),
            "spearman_rho": float(sr),
            "spearman_p": float(sp),
        }

    print("  Gate-0.3B Predicted vs Measured Tahoe plate3 log2FC (24 drug x line x locus points):", flush=True)
    for kname, cdict in corrs.items():
        print(f"    {kname:24s}: r={cdict['pearson_r']:+.3f} (p={cdict['pearson_p']:.4g}), rho={cdict['spearman_rho']:+.3f} (p={cdict['spearman_p']:.4g})", flush=True)

    return {
        "n_tert_conditions": int(len(tert_df)),
        "n_loci_predictions": int(len(loci_df)),
        "drug_pred_vs_measured_correlations": corrs,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Gate-0 Feasibility Audit of AlphaGenome 2")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--max-encode-cells", type=int, default=128)
    parser.add_argument("--max-cond-cells", type=int, default=64)
    parser.add_argument("--force", action="store_true", help="Re-run API calls even if output CSVs exist")
    args = parser.parse_args()

    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY environment variable is not set.")

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    client = dna_client.create(api_key)

    gm_valid, sm_target, tahoe_adatas, cell_summary = load_tahoe_metadata_and_shards(args.cache_dir)
    cell_summary.to_csv(args.out_dir / "EXPLORATORY_plate3_cell_inventory.csv", index=False)

    emp_genes = ["DUSP6", "ETV5", "RRM2", "TERT", "ETV4", "MKI67", "TOP2A", "SPRY2"]
    empirical_df = compute_empirical_plate3_pseudobulk(tahoe_adatas, emp_genes)
    empirical_df.to_csv(args.out_dir / "EXPLORATORY_plate3_empirical_log2fc.csv", index=False)

    bulk_adatas = build_depmap_bulk_pseudocells(gm_valid, n_cells=32, depths=(2000, 50000), seed=42)

    s1 = run_gate0_1(client, args.out_dir, force=args.force)
    s2 = run_gate0_2(client, tahoe_adatas, bulk_adatas, args.out_dir, args.cache_dir, max_encode_cells=args.max_encode_cells, force=args.force)
    s3 = run_gate0_3(client, tahoe_adatas, bulk_adatas, empirical_df, args.out_dir, max_cond_cells=args.max_cond_cells, force=args.force)

    summary = {
        "status": "EXPLORATORY_GATE0_ONLY",
        "alphagenome_version": "2.1.0",
        "elapsed_seconds": round(time.time() - t0, 1),
        "plate3_shards_used": PLATE3_SHARDS,
        "plate3_samples_verified": sm_target[["sample", "plate", "drug", "drugname_drugconc"]].to_dict("records"),
        "gate0_1": s1,
        "gate0_2": s2,
        "gate0_3": s3,
    }
    with open(args.out_dir / "EXPLORATORY_gate0_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[DONE] Gate-0 audit finished in {summary['elapsed_seconds']}s -> {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
