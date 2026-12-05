#!/usr/bin/env python3
"""
EXPLORATORY STUDY #4A ($0.00 CPU-only):
Unbiased Genome-Wide Human Surfaceome & Single-Cell 2-Antigen Logic-Gate Discovery
for Lethal Anaplastic Thyroid Carcinoma (ATC).

STRICTLY EXPLORATORY:
  - $0.00 CPU-only (zero Runpod pods, zero paid APIs)
  - Zero Study #1 or Study #2 frozen/prereg files modified
  - 0 ML models trained on AlphaGenome outputs
  - Strict target-gene masking (assert masked_umi_sum == 0) on every AG2 call
  - Strictly non-clinical computational biology research

Modules:
  1. Download & parse ALL ~2,829 reviewed UniProt human plasma-membrane TM/GPI
     surface proteins + Human Protein Atlas (HPA) 50-organ normal tissue consensus
     safety filter (8 critical vital organs + 41 non-reproductive normal tissues).
  2. Single-pass 91,399-cell dual-hospital unbiased surfaceome scan across ALL
     23 GSE193581 files (71,831 cells, 9 compartments, 19 patients) + ALL 5 MD
     Anderson GSE148673 files (19,568 cells, 5 external ATCs + diploid TME).
  3. Exhaustive single-cell 2-antigen CAR-T logic-gate scan (GeneA AND GeneB;
     GeneA AND NOT GeneB) across all 71,831 GSE193581 cells + MD Anderson external
     replication to test whether a 2-antigen logic gate beats single-antigen CD276.
  4. Top-35 unbiased surfaceome 5-hospital clinical, epigenetic, genetic & novelty
     audit: Brussels GSE33630, Mayo GSE65144, MSKCC GSE76039 (+ within-PDTC OS),
     GATCI 2024 (n=190 real ATCs GISTIC DNA amplification & OS), TCGA-THCA (n=501
     450K DNA methylation & DFS), NCBI PubMed ATC/CAR-T novelty, ClinicalTrials.gov
     v2 CAR-T/ADC trial audit, and CellGemma 142-drug + Study #3B drug inducibility.
  5. Strictly target-masked AlphaGenome 2 8-compartment (37 real human states)
     multi-omic chromatin/methylation/911-TF verification on the Top 6 genuinely
     novel, vital-organ-safe, 5-hospital-replicated ATC surfaceome winners head-to-
     head against CD276.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import json
import math
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import mannwhitneyu, spearmanr

from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, dna_output

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import (
    EXTERNAL_ATC_FILES,
    EXTRA_TME_CONTROLS,
    SCRATCH_EXT,
    SURFACE_CAR_T_GENES,
    fetch_ensembl_loci,
    mask_arbitrary_ensgs,
)
from scripts.EXPLORATORY_study3a_ag2_multiomic_epigenetics import (
    _extract_region_multiomic,
)
from scripts.EXPLORATORY_study3c_wetlab_validation import (
    SCRATCH_VAL,
    download_cached,
    fetch_json,
    logrank_test,
    parse_geo_gpl570_matrix,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import (
    FIBROBLAST_CONTROLS,
    PRIMARY_COHORT,
    SCRATCH_GEO,
    api_call_with_retry,
    load_gene_metadata,
    subsample_adata,
)

SCRATCH_S4 = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study4_bluesky_cache"
)
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study4_bluesky_discovery"

UNIPROT_SURFACE_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?format=tsv"
    "&fields=accession,gene_primary,protein_name"
    "&query=(organism_id:9606)+AND+(reviewed:true)+AND+(cc_scl_term:SL-0039)"
    "+AND+(ft_transmem:*+OR+keyword:KW-0336)"
)
HPA_CONSENSUS_URL = "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"

CORE8_VITAL_ORGANS = [
    "heart muscle",
    "cerebral cortex",
    "lung",
    "liver",
    "kidney",
    "bone marrow",
    "colon",
    "pancreas",
]
REPRO_AND_THYROID_TISSUES = {
    "thyroid gland",
    "testis",
    "placenta",
    "ovary",
    "endometrium",
    "fallopian tube",
    "epididymis",
    "seminal vesicle",
    "prostate",
    "cervix",
    "vagina",
    "breast",
}
COMPARTMENTS = [
    "Normal_Epi",
    "PTC_Malignant",
    "ATC_Malignant",
    "Fibroblast",
    "Endothelial",
    "T_cell",
    "NK_cell",
    "B_cell",
    "Myeloid",
]
BENCHMARK_CAR_T = {"CD276", "PLAUR", "GPNMB", "ICAM1", "CD44"}
PRIOR_PANEL48 = set(SURFACE_CAR_T_GENES)
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9_.-]+)")


def http_get_text(url: str, timeout: int = 45, retries: int = 4, sleep_base: float = 1.0) -> str:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "CellGemmaThyroidResearch/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception as e:
            last_err = e
            time.sleep(sleep_base * (2 ** attempt))
    raise RuntimeError(f"GET failed for {url}: {last_err}")


# ---------------------------------------------------------------------------
# Module 1: UniProt Reviewed Human Surfaceome + HPA 50-Organ Normal Tissue Atlas
# ---------------------------------------------------------------------------
def load_uniprot_surfaceome_and_hpa() -> tuple[pd.DataFrame, dict[str, dict[str, Any]]]:
    SCRATCH_S4.mkdir(parents=True, exist_ok=True)
    uni_path = SCRATCH_S4 / "uniprot_human_surfaceome.tsv"
    if not uni_path.exists() or uni_path.stat().st_size < 50_000:
        print("  Downloading reviewed UniProt human plasma-membrane surfaceome...", flush=True)
        txt = http_get_text(UNIPROT_SURFACE_URL, timeout=90)
        uni_path.write_text(txt, encoding="utf-8")
    uni_df = pd.read_csv(uni_path, sep="\t")
    uni_df = uni_df.rename(
        columns={
            "Entry": "uniprot_acc",
            "Gene Names (primary)": "gene",
            "Protein names": "protein_name",
        }
    )
    uni_df["gene"] = uni_df["gene"].astype(str).str.strip().str.split().str[0]
    uni_df = uni_df[uni_df["gene"].notna() & (uni_df["gene"] != "") & (uni_df["gene"] != "nan")]
    uni_df = uni_df.drop_duplicates(subset=["gene"], keep="first").reset_index(drop=True)
    print(f"  UniProt reviewed human plasma-membrane TM/GPI genes: {len(uni_df)}", flush=True)

    # HPA 50-organ normal tissue consensus (GTEx + HPA nTPM)
    hpa_zip = download_cached(HPA_CONSENSUS_URL, SCRATCH_S4 / "hpa_rna_tissue_consensus.tsv.zip")
    with zipfile.ZipFile(hpa_zip) as zf:
        inner = zf.namelist()[0]
        hpa = pd.read_csv(zf.open(inner), sep="\t")
    hpa["Tissue_lc"] = hpa["Tissue"].astype(str).str.lower().str.strip()
    hpa_sub = hpa[hpa["Gene name"].isin(set(uni_df["gene"]) | BENCHMARK_CAR_T | PRIOR_PANEL48)].copy()

    hpa_map: dict[str, dict[str, Any]] = {}
    for g, gdf in hpa_sub.groupby("Gene name"):
        t_to_val = dict(zip(gdf["Tissue_lc"], gdf["nTPM"].astype(float)))
        core8 = {t: t_to_val.get(t, np.nan) for t in CORE8_VITAL_ORGANS}
        core8_valid = {t: v for t, v in core8.items() if np.isfinite(v)}
        if core8_valid:
            v_organ = max(core8_valid, key=core8_valid.get)
            v_max = float(core8_valid[v_organ])
        else:
            v_organ, v_max = "NA", float("nan")
        nonrepro = {t: v for t, v in t_to_val.items() if t not in REPRO_AND_THYROID_TISSUES and np.isfinite(v)}
        if nonrepro:
            nr_organ = max(nonrepro, key=nonrepro.get)
            nr_max = float(nonrepro[nr_organ])
        else:
            nr_organ, nr_max = "NA", float("nan")
        all_valid = {t: v for t, v in t_to_val.items() if np.isfinite(v)}
        if all_valid:
            all_organ = max(all_valid, key=all_valid.get)
            all_max = float(all_valid[all_organ])
        else:
            all_organ, all_max = "NA", float("nan")
        hpa_map[str(g)] = {
            "hpa_vital8_max_ntpm": round(v_max, 2) if np.isfinite(v_max) else np.nan,
            "hpa_vital8_max_organ": v_organ,
            "hpa_nonrepro39_max_ntpm": round(nr_max, 2) if np.isfinite(nr_max) else np.nan,
            "hpa_nonrepro39_max_organ": nr_organ,
            "hpa_all50_max_ntpm": round(all_max, 2) if np.isfinite(all_max) else np.nan,
            "hpa_all50_max_organ": all_organ,
            "hpa_heart_ntpm": round(float(t_to_val.get("heart muscle", np.nan)), 2),
            "hpa_brain_ntpm": round(float(t_to_val.get("cerebral cortex", np.nan)), 2),
            "hpa_lung_ntpm": round(float(t_to_val.get("lung", np.nan)), 2),
            "hpa_liver_ntpm": round(float(t_to_val.get("liver", np.nan)), 2),
            "hpa_kidney_ntpm": round(float(t_to_val.get("kidney", np.nan)), 2),
            "hpa_bonemarrow_ntpm": round(float(t_to_val.get("bone marrow", np.nan)), 2),
            "hpa_thyroid_ntpm": round(float(t_to_val.get("thyroid gland", np.nan)), 2),
        }
    print(f"  Mapped HPA 50-organ consensus nTPM for {len(hpa_map)} surfaceome genes.", flush=True)
    return uni_df, hpa_map


# ---------------------------------------------------------------------------
# Module 2: Full 91,399-Cell Unbiased Surfaceome Scan (2 Hospitals, 9 Compartments)
# ---------------------------------------------------------------------------
def stream_91k_full_surfaceome(
    uni_df: pd.DataFrame,
    hpa_map: dict[str, dict[str, Any]],
    sym_to_col: dict[str, int],
    ensg_names: np.ndarray,
    sym_names: np.ndarray,
) -> tuple[pd.DataFrame, dict[str, ad.AnnData], dict[str, ad.AnnData]]:
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    n_genes = len(ensg_names)

    surf_set = (set(uni_df["gene"]) | BENCHMARK_CAR_T | PRIOR_PANEL48) & set(sym_to_col.keys())
    surf_list = sorted(surf_set)
    surf_idx = {g: i for i, g in enumerate(surf_list)}
    n_surf = len(surf_list)
    print(f"\n=== MODULE 2: Streaming 91,399 Cells Across ALL {n_surf} UniProt Human Surfaceome Genes ===", flush=True)

    cond_specs = PRIMARY_COHORT + FIBROBLAST_CONTROLS + EXTRA_TME_CONTROLS
    by_umi: dict[str, list[dict[str, Any]]] = {}
    for sp in cond_specs:
        by_umi.setdefault(sp["umi_file"], []).append(sp)

    prim_ids = {sp["patient_id"]: sp["group"] for sp in PRIMARY_COHORT}
    comp_umi_tot = {c: 0 for c in COMPARTMENTS}
    comp_ncells = {c: 0 for c in COMPARTMENTS}
    comp_gene_umi = {c: np.zeros(n_surf, dtype=np.int64) for c in COMPARTMENTS}
    comp_gene_det = {c: np.zeros(n_surf, dtype=np.int64) for c in COMPARTMENTS}

    pat_umi_tot: dict[str, int] = {}
    pat_ncells: dict[str, int] = {}
    pat_gene_umi: dict[str, np.ndarray] = {}
    pat_gene_det: dict[str, np.ndarray] = {}

    gse19_raw_adatas: dict[str, ad.AnnData] = {}
    all_raw_files = sorted((SCRATCH_GEO / "raw").glob("*.txt.gz"))
    t_stream = time.time()
    for fidx, fpath in enumerate(all_raw_files, 1):
        fname = fpath.name
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")
            is_atc18 = "ATC18_UMI" in fname
            mapped_bcs = [b.replace("ATC18_", "ATC18T_", 1) for b in raw_bcs] if is_atc18 else raw_bcs

            bc_sample = ann["sample ID"].reindex(mapped_bcs).values
            bc_ct = ann["celltype"].reindex(mapped_bcs).values

            comp_cols: dict[str, list[int]] = {}
            for ci, (sid, ct) in enumerate(zip(bc_sample, bc_ct)):
                if pd.isna(sid) or pd.isna(ct):
                    continue
                s_str = str(sid)
                if ct == "Epithelial cell" and s_str.startswith("NORM"):
                    cname = "Normal_Epi"
                elif ct == "Malignant cell" and s_str.startswith("PTC"):
                    cname = "PTC_Malignant"
                elif ct == "Malignant cell" and s_str.startswith("ATC"):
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
            comp_arrs = {k: np.array(v, dtype=np.int32) for k, v in comp_cols.items()}
            for k, arr in comp_arrs.items():
                comp_ncells[k] += len(arr)

            pat_cols_local: dict[str, np.ndarray] = {}
            spec_collect: dict[str, dict[str, Any]] = {}
            for sp in by_umi.get(fname, []):
                pid = sp["patient_id"]
                src = sp.get("source_sample", pid)
                tct = sp["target_celltype"]
                idxs = np.array(
                    [i for i, (s, c) in enumerate(zip(bc_sample, bc_ct)) if s == src and c == tct],
                    dtype=np.int32,
                )
                if pid in prim_ids:
                    pat_cols_local[pid] = idxs
                    pat_ncells[pid] = len(idxs)
                    pat_umi_tot[pid] = 0
                    pat_gene_umi[pid] = np.zeros(n_surf, dtype=np.int64)
                    pat_gene_det[pid] = np.zeros(n_surf, dtype=np.int64)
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
                s_i = surf_idx.get(gsym)
                for cname, cols in comp_arrs.items():
                    sub = vals[cols]
                    s = int(sub.sum())
                    comp_umi_tot[cname] += s
                    if s_i is not None:
                        comp_gene_umi[cname][s_i] += s
                        comp_gene_det[cname][s_i] += int((sub > 0).sum())
                for pid, cols in pat_cols_local.items():
                    sub = vals[cols]
                    s = int(sub.sum())
                    pat_umi_tot[pid] += s
                    if s_i is not None:
                        pat_gene_umi[pid][s_i] += s
                        pat_gene_det[pid][s_i] += int((sub > 0).sum())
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
        if fidx % 6 == 0 or fidx == len(all_raw_files):
            print(f"  [GSE193581 {fidx:02d}/{len(all_raw_files)}] elapsed {time.time() - t_stream:.1f}s", flush=True)

    # Stream MD Anderson GSE148673 (5 external ATC tumors + diploid TME)
    ext_cond_raw_adatas: dict[str, ad.AnnData] = {}
    ext_tum_umi_tot = 0
    ext_tum_ncells = 0
    ext_tum_gene_umi = np.zeros(n_surf, dtype=np.int64)
    ext_tum_gene_det = np.zeros(n_surf, dtype=np.int64)
    ext_tme_umi_tot = 0
    ext_tme_ncells = 0
    ext_tme_gene_umi = np.zeros(n_surf, dtype=np.int64)
    ext_tme_gene_det = np.zeros(n_surf, dtype=np.int64)

    for eid, fname in EXTERNAL_ATC_FILES:
        fpath = SCRATCH_EXT / fname
        with gzip.open(fpath, "rt") as f:
            bcs = f.readline().rstrip("\n").split("\t")
            r_ck = f.readline().rstrip("\n").split("\t")[1:]
            r_cl = f.readline().rstrip("\n").split("\t")[1:]
            t_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "T" and b == "T"], dtype=np.int32)
            n_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "N" and b == "N"], dtype=np.int32)
            rng1 = np.random.default_rng(42)
            enc_loc = np.sort(rng1.choice(len(t_idx), size=min(128, len(t_idx)), replace=False))
            enc_cols = t_idx[enc_loc]

            pat_ncells[eid] = len(t_idx)
            pat_umi_tot[eid] = 0
            pat_gene_umi[eid] = np.zeros(n_surf, dtype=np.int64)
            pat_gene_det[eid] = np.zeros(n_surf, dtype=np.int64)
            ext_tum_ncells += len(t_idx)
            ext_tme_ncells += len(n_idx)

            erows, ecols, evals = [], [], []
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab]
                g_col = sym_to_col.get(gsym)
                if g_col is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                s_i = surf_idx.get(gsym)
                sub_t = vals[t_idx]
                st_sum = int(sub_t.sum())
                pat_umi_tot[eid] += st_sum
                ext_tum_umi_tot += st_sum
                if s_i is not None:
                    d_t = int((sub_t > 0).sum())
                    pat_gene_umi[eid][s_i] += st_sum
                    pat_gene_det[eid][s_i] += d_t
                    ext_tum_gene_umi[s_i] += st_sum
                    ext_tum_gene_det[s_i] += d_t
                sub_n = vals[n_idx]
                sn_sum = int(sub_n.sum())
                ext_tme_umi_tot += sn_sum
                if s_i is not None:
                    ext_tme_gene_umi[s_i] += sn_sum
                    ext_tme_gene_det[s_i] += int((sub_n > 0).sum())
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
        ext_cond_raw_adatas[eid] = subsample_adata(ad_enc, max_cells=64, seed=42)

    print(
        f"  Streamed {sum(comp_ncells.values()):,} GSE193581 cells + {ext_tum_ncells + ext_tme_ncells:,} MD Anderson consensus cells "
        f"in {time.time() - t_stream:.1f}s!",
        flush=True,
    )

    # Assemble complete ~2,500-gene surfaceome table
    uni_meta = uni_df.set_index("gene").to_dict(orient="index")
    atc13_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "ATC"] + [e for e, _ in EXTERNAL_ATC_FILES]
    norm5_pids = [sp["patient_id"] for sp in PRIMARY_COHORT if sp["group"] == "Normal"]

    pat_cpm_mat = {pid: pat_gene_umi[pid] * (1e6 / max(1, pat_umi_tot[pid])) for pid in atc13_pids + norm5_pids}
    pat_pct_mat = {pid: pat_gene_det[pid] * (100.0 / max(1, pat_ncells[pid])) for pid in atc13_pids + norm5_pids}

    rows = []
    off_all = ["Normal_Epi", "Fibroblast", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]
    off_post_thy = ["Fibroblast", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]
    off_no_fib = ["Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]

    for i, g in enumerate(surf_list):
        c_cpm = {c: float(comp_gene_umi[c][i] * 1e6 / max(1, comp_umi_tot[c])) for c in COMPARTMENTS}
        c_pct = {c: float(comp_gene_det[c][i] * 100.0 / max(1, comp_ncells[c])) for c in COMPARTMENTS}
        ext_atc_cpm = float(ext_tum_gene_umi[i] * 1e6 / max(1, ext_tum_umi_tot))
        ext_atc_pct = float(ext_tum_gene_det[i] * 100.0 / max(1, ext_tum_ncells))
        ext_tme_cpm = float(ext_tme_gene_umi[i] * 1e6 / max(1, ext_tme_umi_tot))
        ext_tme_pct = float(ext_tme_gene_det[i] * 100.0 / max(1, ext_tme_ncells))

        atc_cpm = c_cpm["ATC_Malignant"]
        dual_geom = float(math.sqrt(max(0.0, atc_cpm) * max(0.0, ext_atc_cpm)))
        dual_min = float(min(atc_cpm, ext_atc_cpm))

        # Patient-level prevalence & Mann-Whitney (13 ATC vs 5 Normal)
        a_vals = np.array([pat_cpm_mat[p][i] for p in atc13_pids], dtype=float)
        a_pcts = np.array([pat_pct_mat[p][i] for p in atc13_pids], dtype=float)
        n_vals = np.array([pat_cpm_mat[p][i] for p in norm5_pids], dtype=float)
        n_ge50 = int((a_vals >= 50.0).sum())
        n_ge20pct = int((a_pcts >= 20.0).sum())
        if a_vals.max() > 0 or n_vals.max() > 0:
            mw_p = float(mannwhitneyu(a_vals, n_vals, alternative="two-sided").pvalue)
        else:
            mw_p = 1.0

        worst_all_comp = max(off_all, key=lambda c: c_cpm[c])
        max_all = c_cpm[worst_all_comp]
        worst_post_comp = max(off_post_thy, key=lambda c: c_cpm[c])
        max_post = c_cpm[worst_post_comp]
        worst_nofib_comp = max(off_no_fib, key=lambda c: c_cpm[c])
        max_nofib = c_cpm[worst_nofib_comp]

        ti_all = (dual_geom + 1.0) / (max_all + 1.0)
        ti_post = (dual_geom + 1.0) / (max_post + 1.0)
        ti_nofib = (dual_geom + 1.0) / (max_nofib + 1.0)
        fc_norm = (dual_geom + 1.0) / (c_cpm["Normal_Epi"] + 1.0)
        fc_ext = (ext_atc_cpm + 1.0) / (ext_tme_cpm + 1.0)

        h = hpa_map.get(g, {})
        um = uni_meta.get(g, {})
        rec = {
            "gene": g,
            "uniprot_acc": um.get("uniprot_acc", ""),
            "protein_name": str(um.get("protein_name", ""))[:90],
            "in_prior_panel48": g in PRIOR_PANEL48,
            "ATC_cpm": round(atc_cpm, 2),
            "Ext_ATC_cpm": round(ext_atc_cpm, 2),
            "Dual_ATC_geom_cpm": round(dual_geom, 2),
            "Dual_ATC_min_cpm": round(dual_min, 2),
            "ATC_pct_cells": round(c_pct["ATC_Malignant"], 2),
            "Ext_ATC_pct_cells": round(ext_atc_pct, 2),
            "n_atc13_ge50cpm": n_ge50,
            "n_atc13_ge20pct": n_ge20pct,
            "Normal_Epi_cpm": round(c_cpm["Normal_Epi"], 2),
            "Normal_Epi_pct": round(c_pct["Normal_Epi"], 2),
            "PTC_Malignant_cpm": round(c_cpm["PTC_Malignant"], 2),
            "Fibroblast_cpm": round(c_cpm["Fibroblast"], 2),
            "Fibroblast_pct": round(c_pct["Fibroblast"], 2),
            "Endothelial_cpm": round(c_cpm["Endothelial"], 2),
            "T_cell_cpm": round(c_cpm["T_cell"], 2),
            "NK_cell_cpm": round(c_cpm["NK_cell"], 2),
            "B_cell_cpm": round(c_cpm["B_cell"], 2),
            "Myeloid_cpm": round(c_cpm["Myeloid"], 2),
            "Myeloid_pct": round(c_pct["Myeloid"], 2),
            "Ext_TME_cpm": round(ext_tme_cpm, 2),
            "max_tme_all_cpm": round(max_all, 2),
            "worst_tme_all_comp": worst_all_comp,
            "max_tme_post_thy_cpm": round(max_post, 2),
            "worst_tme_post_thy_comp": worst_post_comp,
            "max_tme_no_fib_cpm": round(max_nofib, 2),
            "worst_tme_no_fib_comp": worst_nofib_comp,
            "TI_all": round(ti_all, 3),
            "TI_post_thyroidectomy": round(ti_post, 3),
            "TI_no_fib": round(ti_nofib, 3),
            "FC_ATC_vs_Normal": round(fc_norm, 3),
            "FC_ExtATC_vs_ExtTME": round(fc_ext, 3),
            "mw_13atc_vs_5norm_p": mw_p,
        }
        rec.update(h)
        rows.append(rec)

    surf_df = pd.DataFrame(rows)
    surf_df = surf_df.sort_values(["TI_post_thyroidectomy", "Dual_ATC_geom_cpm"], ascending=[False, False]).reset_index(drop=True)
    surf_df.to_csv(OUT_DIR / "EXPLORATORY_study4a_unbiased_surfaceome_all.csv", index=False)
    print(f"  Saved complete unbiased surfaceome table ({len(surf_df)} genes) -> EXPLORATORY_study4a_unbiased_surfaceome_all.csv", flush=True)
    return surf_df, gse19_raw_adatas, ext_cond_raw_adatas


# ---------------------------------------------------------------------------
# Module 3: Single-Cell 2-Antigen AND / NOT CAR-T Logic-Gate Scan (91,399 Cells)
# ---------------------------------------------------------------------------
def run_single_cell_logic_gates(surf_df: pd.DataFrame) -> pd.DataFrame:
    print("\n=== MODULE 3: Exhaustive Single-Cell 2-Antigen AND / NOT CAR-T Logic-Gate Scan ===", flush=True)
    # Pick top 45 ATC-enriched surface antigens (high coverage + tumor selectivity) + benchmarks
    elig = surf_df[
        (surf_df["Dual_ATC_min_cpm"] >= 40.0)
        & (surf_df["ATC_pct_cells"] >= 18.0)
        & (surf_df["Ext_ATC_pct_cells"] >= 18.0)
        & (surf_df["FC_ATC_vs_Normal"] >= 2.0)
        & (surf_df["FC_ExtATC_vs_ExtTME"] >= 1.2)
    ].copy()
    elig["logic_rank_score"] = (
        np.log2(elig["TI_post_thyroidectomy"] + 1.0)
        + 0.7 * np.log2(elig["TI_no_fib"] + 1.0)
        + 0.5 * np.log2(elig["FC_ATC_vs_Normal"] + 1.0)
        + 0.3 * np.log2(elig["ATC_pct_cells"] + 1.0)
        - 0.35 * np.log2(elig["hpa_vital8_max_ntpm"].fillna(50.0) + 1.0)
    )
    elig = elig.sort_values("logic_rank_score", ascending=False)
    pos_genes = list(dict.fromkeys(list(BENCHMARK_CAR_T) + elig["gene"].head(45).tolist()))[:50]

    # Also pick top 15 TME-protective NOT-gate antigens (very low in ATC [<5%], high in Normal/Fibro/Myeloid/Endo/T)
    not_elig = surf_df[
        (surf_df["ATC_pct_cells"] < 5.0)
        & (surf_df["Ext_ATC_pct_cells"] < 5.0)
        & (surf_df["max_tme_all_cpm"] >= 250.0)
    ].sort_values("max_tme_all_cpm", ascending=False)
    # Take up to 3 per worst compartment so every off-target compartment has NOT-gate shields!
    not_genes: list[str] = []
    for comp in ["Normal_Epi", "Fibroblast", "Endothelial", "Myeloid", "T_cell"]:
        sub = not_elig[not_elig["worst_tme_all_comp"] == comp]["gene"].head(3).tolist()
        not_genes.extend(sub)
    not_genes = list(dict.fromkeys(not_genes))
    all_gate_genes = list(dict.fromkeys(pos_genes + not_genes))
    g2i = {g: i for i, g in enumerate(all_gate_genes)}
    print(f"  Tracking {len(pos_genes)} ATC-positive antigens + {len(not_genes)} TME-protective NOT-gate shields ({len(all_gate_genes)} total).", flush=True)

    # Fast focused pass over GSE193581 (only parses lines in all_gate_genes!)
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    comp_mats: dict[str, list[np.ndarray]] = {c: [] for c in COMPARTMENTS}
    t0 = time.time()
    for fpath in sorted((SCRATCH_GEO / "raw").glob("*.txt.gz")):
        fname = fpath.name
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")
            mapped_bcs = [b.replace("ATC18_", "ATC18T_", 1) for b in raw_bcs] if "ATC18_UMI" in fname else raw_bcs
            bc_sample = ann["sample ID"].reindex(mapped_bcs).values
            bc_ct = ann["celltype"].reindex(mapped_bcs).values
            comp_cols: dict[str, list[int]] = {}
            for ci, (sid, ct) in enumerate(zip(bc_sample, bc_ct)):
                if pd.isna(sid) or pd.isna(ct):
                    continue
                s_str = str(sid)
                if ct == "Epithelial cell" and s_str.startswith("NORM"):
                    cname = "Normal_Epi"
                elif ct == "Malignant cell" and s_str.startswith("PTC"):
                    cname = "PTC_Malignant"
                elif ct == "Malignant cell" and s_str.startswith("ATC"):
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
            comp_arrs = {k: np.array(v, dtype=np.int32) for k, v in comp_cols.items()}
            local_bin = {k: np.zeros((len(v), len(all_gate_genes)), dtype=np.bool_) for k, v in comp_arrs.items()}
            found = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab]
                gi = g2i.get(gsym)
                if gi is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                for cname, cols in comp_arrs.items():
                    local_bin[cname][:, gi] = vals[cols] > 0
                found += 1
                if found == len(all_gate_genes):
                    break
            for cname, mat in local_bin.items():
                comp_mats[cname].append(mat)

    B = {c: np.vstack(mats) for c, mats in comp_mats.items() if mats}

    # Fast focused pass over MD Anderson GSE148673
    ext_tum_mats, ext_tme_mats = [], []
    for _, fname in EXTERNAL_ATC_FILES:
        with gzip.open(SCRATCH_EXT / fname, "rt") as f:
            _ = f.readline()
            r_ck = f.readline().rstrip("\n").split("\t")[1:]
            r_cl = f.readline().rstrip("\n").split("\t")[1:]
            t_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "T" and b == "T"], dtype=np.int32)
            n_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "N" and b == "N"], dtype=np.int32)
            bt = np.zeros((len(t_idx), len(all_gate_genes)), dtype=np.bool_)
            bn = np.zeros((len(n_idx), len(all_gate_genes)), dtype=np.bool_)
            found = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab]
                gi = g2i.get(gsym)
                if gi is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                bt[:, gi] = vals[t_idx] > 0
                bn[:, gi] = vals[n_idx] > 0
                found += 1
                if found == len(all_gate_genes):
                    break
            ext_tum_mats.append(bt)
            ext_tme_mats.append(bn)
    B_ext_tum = np.vstack(ext_tum_mats)
    B_ext_tme = np.vstack(ext_tme_mats)
    print(f"  Built exact binary cell matrices in {time.time() - t0:.1f}s ({B['ATC_Malignant'].shape[0]} GSE19 ATC + {B_ext_tum.shape[0]} Ext ATC).", flush=True)

    # Precompute single-antigen baselines for synergy comparison
    off_all = ["Normal_Epi", "Fibroblast", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]
    off_post = ["Fibroblast", "Endothelial", "T_cell", "NK_cell", "B_cell", "Myeloid"]

    def _eval_mask_dict(idx_a: int, idx_b: int | None, gate_type: str) -> dict[str, Any]:
        ga = all_gate_genes[idx_a]
        gb = all_gate_genes[idx_b] if idx_b is not None else "NONE"
        comp_pcts = {}
        for c in COMPARTMENTS:
            m = B[c]
            if gate_type == "SINGLE":
                v = m[:, idx_a]
            elif gate_type == "AND":
                v = m[:, idx_a] & m[:, idx_b]
            else:
                v = m[:, idx_a] & (~m[:, idx_b])
            comp_pcts[c] = float(v.mean() * 100.0)
        if gate_type == "SINGLE":
            ext_t = float(B_ext_tum[:, idx_a].mean() * 100.0)
            ext_n = float(B_ext_tme[:, idx_a].mean() * 100.0)
        elif gate_type == "AND":
            ext_t = float((B_ext_tum[:, idx_a] & B_ext_tum[:, idx_b]).mean() * 100.0)
            ext_n = float((B_ext_tme[:, idx_a] & B_ext_tme[:, idx_b]).mean() * 100.0)
        else:
            ext_t = float((B_ext_tum[:, idx_a] & (~B_ext_tum[:, idx_b])).mean() * 100.0)
            ext_n = float((B_ext_tme[:, idx_a] & (~B_ext_tme[:, idx_b])).mean() * 100.0)

        w_all_c = max(off_all, key=lambda c: comp_pcts[c])
        w_all = comp_pcts[w_all_c]
        w_post_c = max(off_post, key=lambda c: comp_pcts[c])
        w_post = comp_pcts[w_post_c]
        dual_atc = math.sqrt(max(0.0, comp_pcts["ATC_Malignant"]) * max(0.0, ext_t))
        sel_all = dual_atc / (w_all + 0.5)
        sel_post = dual_atc / (w_post + 0.5)
        return {
            "gate_type": gate_type,
            "gene_a": ga,
            "gene_b": gb,
            "ATC_pct": round(comp_pcts["ATC_Malignant"], 2),
            "Ext_ATC_pct": round(ext_t, 2),
            "Dual_ATC_geom_pct": round(dual_atc, 2),
            "Normal_Epi_pct": round(comp_pcts["Normal_Epi"], 2),
            "Fibroblast_pct": round(comp_pcts["Fibroblast"], 2),
            "Endothelial_pct": round(comp_pcts["Endothelial"], 2),
            "Myeloid_pct": round(comp_pcts["Myeloid"], 2),
            "T_cell_pct": round(comp_pcts["T_cell"], 2),
            "NK_cell_pct": round(comp_pcts["NK_cell"], 2),
            "B_cell_pct": round(comp_pcts["B_cell"], 2),
            "Ext_TME_pct": round(ext_n, 2),
            "max_offtarget_all_pct": round(w_all, 2),
            "worst_offtarget_all": w_all_c,
            "max_offtarget_post_thy_pct": round(w_post, 2),
            "worst_offtarget_post_thy": w_post_c,
            "selectivity_all": round(sel_all, 3),
            "selectivity_post_thy": round(sel_post, 3),
        }

    gate_rows = []
    single_sel_post: dict[str, float] = {}
    for ga in pos_genes:
        rec = _eval_mask_dict(g2i[ga], None, "SINGLE")
        single_sel_post[ga] = rec["selectivity_post_thy"]
        rec["synergy_vs_best_single_post"] = 1.0
        gate_rows.append(rec)

    for i in range(len(pos_genes)):
        for j in range(i + 1, len(pos_genes)):
            ga, gb = pos_genes[i], pos_genes[j]
            rec = _eval_mask_dict(g2i[ga], g2i[gb], "AND")
            best_s = max(single_sel_post[ga], single_sel_post[gb], 1e-6)
            rec["synergy_vs_best_single_post"] = round(rec["selectivity_post_thy"] / best_s, 3)
            gate_rows.append(rec)

    # Also test NOT gates for top 15 ATC antigens x all NOT-gate shields
    for ga in pos_genes[:15]:
        for gb in not_genes:
            if ga == gb:
                continue
            rec = _eval_mask_dict(g2i[ga], g2i[gb], "AND_NOT")
            rec["synergy_vs_best_single_post"] = round(rec["selectivity_post_thy"] / max(single_sel_post[ga], 1e-6), 3)
            gate_rows.append(rec)

    gate_df = pd.DataFrame(gate_rows)
    # Keep all singles + top AND/AND_NOT gates with Dual_ATC >= 15%
    gate_df = gate_df.sort_values(["selectivity_post_thy", "Dual_ATC_geom_pct"], ascending=[False, False]).reset_index(drop=True)
    gate_df.to_csv(OUT_DIR / "EXPLORATORY_study4a_logic_gate_and_pairs.csv", index=False)

    good_and = gate_df[(gate_df["gate_type"] == "AND") & (gate_df["Dual_ATC_geom_pct"] >= 20.0)].head(10)
    print("  --- TOP 10 2-ANTIGEN 'AND' CAR-T LOGIC GATES (Dual ATC >= 20% cells) ---")
    print(
        good_and[
            ["gene_a", "gene_b", "ATC_pct", "Ext_ATC_pct", "Fibroblast_pct", "Myeloid_pct", "Normal_Epi_pct", "max_offtarget_post_thy_pct", "selectivity_post_thy", "synergy_vs_best_single_post"]
        ].to_string(index=False),
        flush=True,
    )
    return gate_df


# ---------------------------------------------------------------------------
# Module 4: Top-35 5-Hospital + GATCI 2024 + TCGA 450K + PubMed + ClinicalTrials + CellGemma
# ---------------------------------------------------------------------------
def resolve_mygene_info(genes: list[str]) -> dict[str, dict[str, Any]]:
    cache_p = SCRATCH_S4 / "mygene_top35_cache.json"
    cached: dict[str, dict[str, Any]] = json.loads(cache_p.read_text()) if cache_p.exists() else {}
    missing = [g for g in genes if g not in cached]
    if missing:
        req = urllib.request.Request(
            "https://mygene.info/v3/query",
            data=urllib.parse.urlencode(
                {
                    "q": ",".join(missing),
                    "scopes": "symbol",
                    "species": "human",
                    "fields": "symbol,entrezgene,ensembl.gene,reporter.HG-U133_Plus_2",
                }
            ).encode(),
            headers={"User-Agent": "CellGemmaThyroidResearch/1.0"},
        )
        res = json.loads(urllib.request.urlopen(req, timeout=30).read())
        for r in res:
            q = r.get("query")
            if not q or r.get("notfound"):
                continue
            if q in cached and cached[q].get("entrez"):
                continue
            ent = r.get("entrezgene")
            ps = r.get("reporter", {}).get("HG-U133_Plus_2", [])
            if isinstance(ps, str):
                ps = [ps]
            ens = r.get("ensembl", {})
            if isinstance(ens, list):
                ens_id = ens[0].get("gene", "")
            elif isinstance(ens, dict):
                ens_id = ens.get("gene", "")
            else:
                ens_id = ""
            cached[q] = {
                "symbol": r.get("symbol", q),
                "entrez": int(ent) if ent is not None else None,
                "ensembl": ens_id,
                "gpl570_probes": ps,
            }
        cache_p.write_text(json.dumps(cached, indent=2), encoding="utf-8")
    return cached


def pubmed_count(query: str) -> int:
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=0&term="
        + urllib.parse.quote(query)
    )
    time.sleep(0.45)
    raw = json.loads(http_get_text(url, timeout=25, retries=4, sleep_base=1.2))
    return int(raw.get("esearchresult", {}).get("count", 0))


def clinicaltrials_count(query: str) -> int:
    url = (
        "https://clinicaltrials.gov/api/v2/studies?countTotal=true&pageSize=1&query.term="
        + urllib.parse.quote(query)
    )
    time.sleep(0.20)
    raw = json.loads(http_get_text(url, timeout=25, retries=3, sleep_base=1.0))
    return int(raw.get("totalCount", 0))


def scan_cellgemma_drug_inducibility(target_genes: list[str]) -> dict[str, dict[str, Any]]:
    tset = set(target_genes)
    # 1. Study #1 142-drug thyroid CellGemma (tierA + rest_gdsc2)
    dfs = []
    for p in [
        REPO_ROOT / "results" / "tierA_runpod" / "cellgemma_raw_outputs.csv",
        REPO_ROOT / "results" / "rest_gdsc2_runpod" / "cellgemma_raw_outputs.csv",
    ]:
        if p.exists():
            dfs.append(pd.read_csv(p, usecols=["drug_name", "cell_line", "raw_text"]))
    df1 = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
    # Count +gene and -gene per drug
    drug_up: dict[str, dict[str, int]] = {g: {} for g in target_genes}
    drug_dn: dict[str, dict[str, int]] = {g: {} for g in target_genes}
    drug_tot: dict[str, int] = {}
    if len(df1):
        for drug, txt in zip(df1["drug_name"].astype(str), df1["raw_text"].astype(str)):
            drug_tot[drug] = drug_tot.get(drug, 0) + 1
            seen_u, seen_d = set(), set()
            for sign, sym in TOKEN_RE.findall(txt):
                if sym in tset:
                    if sign == "+" and sym not in seen_u:
                        drug_up[sym][drug] = drug_up[sym].get(drug, 0) + 1
                        seen_u.add(sym)
                    elif sign == "-" and sym not in seen_d:
                        drug_dn[sym][drug] = drug_dn[sym].get(drug, 0) + 1
                        seen_d.add(sym)

    # 2. Study #3B real-ATC patient perturbations
    p3b = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic" / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv"
    s3b_up: dict[str, dict[str, int]] = {g: {} for g in target_genes}
    s3b_tot: dict[str, int] = {}
    if p3b.exists():
        df3 = pd.read_csv(p3b, usecols=["cond_id", "raw_text"])
        for cid, txt in zip(df3["cond_id"].astype(str), df3["raw_text"].astype(str)):
            s3b_tot[cid] = s3b_tot.get(cid, 0) + 1
            seen = set()
            for sign, sym in TOKEN_RE.findall(txt):
                if sign == "+" and sym in tset and sym not in seen:
                    s3b_up[sym][cid] = s3b_up[sym].get(cid, 0) + 1
                    seen.add(sym)

    out: dict[str, dict[str, Any]] = {}
    for g in target_genes:
        rates_up = [(cnt / max(1, drug_tot[d]), d, cnt) for d, cnt in drug_up[g].items() if drug_tot[d] >= 10]
        rates_up.sort(reverse=True)
        rates_dn = [(cnt / max(1, drug_tot[d]), d, cnt) for d, cnt in drug_dn[g].items() if drug_tot[d] >= 10]
        rates_dn.sort(reverse=True)
        s3_rates = [(cnt / max(1, s3b_tot[c]), c, cnt) for c, cnt in s3b_up[g].items() if s3b_tot[c] >= 5]
        s3_rates.sort(reverse=True)
        out[g] = {
            "cg142_top_inducer": f"{rates_up[0][1]} ({rates_up[0][0]*100:.0f}%)" if rates_up else "none",
            "cg142_top_inducer_pct": round(rates_up[0][0] * 100.0, 1) if rates_up else 0.0,
            "cg142_top_repressor": f"{rates_dn[0][1]} ({rates_dn[0][0]*100:.0f}%)" if rates_dn else "none",
            "s3b_real_atc_top_inducer": f"{s3_rates[0][1]} ({s3_rates[0][0]*100:.0f}%)" if s3_rates else "none",
        }
    return out


def run_top35_5hospital_novelty_audit(surf_df: pd.DataFrame) -> pd.DataFrame:
    print("\n=== MODULE 4: Top-35 Unbiased Surfaceome 5-Hospital + GATCI + TCGA + PubMed/Trials + CellGemma Audit ===", flush=True)
    # Selection criteria (pre-specified, clean, transparent):
    #   Dual-hospital expression: Dual_ATC_min_cpm >= 40, ATC_pct >= 15%, Ext_ATC_pct >= 15%
    #   Tumor enrichment: FC_ATC_vs_Normal >= 2.0, FC_ExtATC_vs_ExtTME >= 1.2
    #   Vital-organ safety weighted composite: prioritizes TI_post_thyroidectomy, TI_all, HPA vital8 cleanliness!
    pool = surf_df[
        (surf_df["Dual_ATC_min_cpm"] >= 40.0)
        & (surf_df["ATC_pct_cells"] >= 15.0)
        & (surf_df["Ext_ATC_pct_cells"] >= 15.0)
        & (surf_df["FC_ATC_vs_Normal"] >= 2.0)
        & (surf_df["FC_ExtATC_vs_ExtTME"] >= 1.2)
    ].copy()
    pool["vital_safe_score"] = (
        1.2 * np.log2(pool["TI_post_thyroidectomy"] + 1.0)
        + 0.8 * np.log2(pool["TI_all"] + 1.0)
        + 0.6 * np.log2(pool["TI_no_fib"] + 1.0)
        + 0.4 * np.log2(pool["FC_ExtATC_vs_ExtTME"] + 1.0)
        - 0.7 * np.log2(pool["hpa_vital8_max_ntpm"].fillna(40.0) + 1.0)
        - 0.3 * np.log2(pool["hpa_nonrepro39_max_ntpm"].fillna(40.0) + 1.0)
    )
    # Pick top 31 novel/unbiased + always ensure CD276, PLAUR, GPNMB, ICAM1 benchmarks are included!
    top_novel = pool[~pool["in_prior_panel48"]].sort_values("vital_safe_score", ascending=False).head(25)["gene"].tolist()
    top_any = pool.sort_values("vital_safe_score", ascending=False).head(15)["gene"].tolist()
    top35_genes = list(dict.fromkeys(["CD276", "PLAUR", "GPNMB", "ICAM1"] + top_novel + top_any))[:35]
    print(f"  Selected {len(top35_genes)} candidates ({sum(g not in PRIOR_PANEL48 for g in top35_genes)} completely outside prior 48-target CAR-T panel).", flush=True)

    mg_map = resolve_mygene_info(top35_genes)
    probe_to_gene: dict[str, str] = {}
    entrez_to_sym: dict[int, str] = {}
    for g in top35_genes:
        info = mg_map.get(g, {})
        if info.get("entrez"):
            entrez_to_sym[int(info["entrez"])] = g
        for p in info.get("gpl570_probes", []):
            probe_to_gene[p] = g

    # --- 4A: 3 Independent Bulk ATC Hospitals (Brussels GSE33630, Mayo GSE65144, MSKCC GSE76039 + within-PDTC OS) ---
    cohorts_cfg = [
        ("GSE33630_Brussels", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33630/matrix/GSE33630_series_matrix.txt.gz"),
        ("GSE65144_Mayo", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65144/matrix/GSE65144_series_matrix.txt.gz"),
        ("GSE76039_MSKCC", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76039/matrix/GSE76039_series_matrix.txt.gz"),
    ]
    bulk_stats: dict[str, dict[str, Any]] = {g: {} for g in top35_genes}
    for cname, url in cohorts_cfg:
        gz = download_cached(url, SCRATCH_VAL / f"{cname}.txt.gz")
        meta, expr = parse_geo_gpl570_matrix(gz, probe_to_gene)
        groups = []
        for _, r in meta.iterrows():
            txt = (r["title"] + " " + r["source"] + " " + r["chars"]).lower()
            if "anaplastic" in txt or r["title"].startswith("ATC") or (cname == "GSE65144_Mayo" and r["title"].startswith("T")):
                groups.append("ATC")
            elif "papillary" in txt or "ptc" in txt:
                groups.append("PTC")
            elif "poorly" in txt or "pdtc" in txt:
                groups.append("PDTC")
            elif "normal" in txt or "non-tumor" in txt or (cname == "GSE65144_Mayo" and r["title"].startswith("N")):
                groups.append("Normal")
            else:
                groups.append("Other")
        meta["group"] = groups

        if cname == "GSE76039_MSKCC":
            msk_samples = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/samples?projection=SUMMARY")
            sid_to_pid = {s["sampleId"]: s["patientId"] for s in msk_samples}
            msk_clin = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/clinical-data?clinicalDataType=PATIENT&pageSize=10000")
            msk_samp = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/clinical-data?clinicalDataType=SAMPLE&pageSize=10000")
            cp_p = pd.DataFrame(msk_clin).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")
            cp_s = pd.DataFrame(msk_samp).pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first")
            m_os_m, m_os_e, m_sub = [], [], []
            for gsm, r in meta.iterrows():
                sid = r["title"].strip()
                pid = sid_to_pid.get(sid)
                if pid and pid in cp_p.index:
                    rp = cp_p.loc[pid]
                    m_os_m.append(float(rp.get("OS_MONTHS", np.nan)) if pd.notna(rp.get("OS_MONTHS")) else np.nan)
                    st = str(rp.get("OS_STATUS", ""))
                    m_os_e.append(1 if (st.startswith("1") or "DECEASED" in st.upper()) else (0 if st else np.nan))
                    lbl = str(cp_s.loc[sid, "CANCER_TYPE_DETAILED"]) if (sid in cp_s.index and "CANCER_TYPE_DETAILED" in cp_s.columns) else ""
                    m_sub.append("ATC" if "anaplastic" in lbl.lower() else ("PDTC" if "poorly" in lbl.lower() else r["group"]))
                else:
                    m_os_m.append(np.nan)
                    m_os_e.append(np.nan)
                    m_sub.append(r["group"])
            meta["OS_MONTHS"] = m_os_m
            meta["OS_EVENT"] = m_os_e
            meta["group"] = m_sub

            # Within-PDTC OS & pooled PDTC+ATC OS
            for slbl, mask in [
                ("mskcc_pooled_os", meta["OS_MONTHS"].notna() & meta["OS_EVENT"].notna()),
                ("mskcc_pdtc_os", (meta["group"] == "PDTC") & meta["OS_MONTHS"].notna() & meta["OS_EVENT"].notna()),
            ]:
                times = meta.loc[mask, "OS_MONTHS"].values
                events = meta.loc[mask, "OS_EVENT"].values
                ex_m = expr.loc[mask]
                for g in top35_genes:
                    if g in ex_m.columns:
                        vals = ex_m[g].values
                        stat, p, oe, _ = logrank_test(times, events, vals > np.nanmedian(vals))
                        bulk_stats[g][f"{slbl}_p"] = round(p, 5)
                        bulk_stats[g][f"{slbl}_dir"] = "HIGH=WORSE" if oe > 0 else "HIGH=BETTER"

        ref_grp = "Normal" if (meta["group"] == "Normal").sum() >= 5 else "PDTC"
        atc_idx = meta.index[meta["group"] == "ATC"]
        ref_idx = meta.index[meta["group"] == ref_grp]
        tag = cname.split("_")[1].lower()
        for g in top35_genes:
            if g in expr.columns:
                va = expr.loc[atc_idx, g].dropna().values
                vr = expr.loc[ref_idx, g].dropna().values
                if len(va) >= 3 and len(vr) >= 3:
                    lfc = float(va.mean() - vr.mean())
                    p = float(mannwhitneyu(va, vr, alternative="two-sided").pvalue)
                    bulk_stats[g][f"{tag}_log2fc"] = round(lfc, 3)
                    bulk_stats[g][f"{tag}_mw_p"] = p

    # --- 4B: GATCI 2024 (n=190 real ATCs, thyroid_gatci_2024_gistic + OS) ---
    print("  Querying GATCI 2024 (n=190 real ATCs) GISTIC DNA copy-number & survival...", flush=True)
    entrez_ids = sorted(entrez_to_sym.keys())
    gatci_samps = fetch_json("https://www.cbioportal.org/api/studies/thyroid_gatci_2024/samples?pageSize=500")
    gatci_sids = [s["sampleId"] for s in gatci_samps]
    gatci_sid_to_pid = {s["sampleId"]: s["patientId"] for s in gatci_samps}
    gatci_gistic = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thyroid_gatci_2024_gistic/molecular-data/fetch",
        data={"sampleIds": gatci_sids, "entrezGeneIds": entrez_ids},
        timeout=45,
    )
    gatci_clin = fetch_json(
        "https://www.cbioportal.org/api/studies/thyroid_gatci_2024/clinical-data?clinicalDataType=PATIENT&pageSize=20000",
        timeout=45,
    )
    gc_piv = pd.DataFrame(gatci_clin).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")
    gg_df = pd.DataFrame(
        [
            {"patientId": gatci_sid_to_pid.get(r["sampleId"], r["patientId"]), "gene": entrez_to_sym[r["entrezGeneId"]], "val": int(r["value"])}
            for r in gatci_gistic
            if r["entrezGeneId"] in entrez_to_sym
        ]
    )
    gg_piv = gg_df.pivot_table(index="patientId", columns="gene", values="val", aggfunc="max") if len(gg_df) else pd.DataFrame()
    gatci_stats: dict[str, dict[str, Any]] = {g: {} for g in top35_genes}
    if len(gg_piv):
        for g in top35_genes:
            if g in gg_piv.columns:
                col = gg_piv[g].dropna()
                amp_pct = float((col == 2).mean() * 100.0)
                gain_pct = float((col >= 1).mean() * 100.0)
                del_pct = float((col <= -1).mean() * 100.0)
                gatci_stats[g] = {
                    "gatci_n": int(len(col)),
                    "gatci_amp_pct": round(amp_pct, 1),
                    "gatci_gain_pct": round(gain_pct, 1),
                    "gatci_del_pct": round(del_pct, 1),
                }
                if "OS_MONTHS" in gc_piv.columns and "OS_STATUS" in gc_piv.columns and (col >= 1).sum() >= 5:
                    common = col.index.intersection(gc_piv.dropna(subset=["OS_MONTHS", "OS_STATUS"]).index)
                    t_v = pd.to_numeric(gc_piv.loc[common, "OS_MONTHS"], errors="coerce").values
                    e_v = gc_piv.loc[common, "OS_STATUS"].astype(str).str.startswith("1").values.astype(int)
                    _, p_os, oe, _ = logrank_test(t_v, e_v, (col.loc[common] >= 1).values)
                    gatci_stats[g]["gatci_gain_os_p"] = round(p_os, 5)
                    gatci_stats[g]["gatci_gain_os_dir"] = "GAIN=WORSE" if oe > 0 else "GAIN=BETTER"

    # --- 4C: TCGA-THCA (n=501) 450K Methylation + RNA + DFS ---
    print("  Querying TCGA-THCA (n=501) 450K methylation, RNA & DFS...", flush=True)
    tcga_samps = fetch_json("https://www.cbioportal.org/api/studies/thca_tcga/samples?pageSize=1000")
    prim_sids = [s["sampleId"] for s in tcga_samps if s["sampleId"].endswith("-01")]
    tds_entrez = {"PAX8": 7849, "FOXE1": 2304, "NKX2-1": 7080, "SLC5A5": 6528, "TG": 7038, "TPO": 7173, "TSHR": 7253}
    all_e = sorted(set(entrez_ids) | set(tds_entrez.values()))
    all_e2s = {**{v: k for k, v in tds_entrez.items()}, **entrez_to_sym}
    rna_raw = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thca_tcga_rna_seq_v2_mrna/molecular-data/fetch",
        data={"sampleIds": prim_sids, "entrezGeneIds": all_e},
        timeout=45,
    )
    meth_raw = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thca_tcga_methylation_hm450/molecular-data/fetch",
        data={"sampleIds": prim_sids, "entrezGeneIds": entrez_ids},
        timeout=45,
    )
    tcga_clin = fetch_json(
        "https://www.cbioportal.org/api/studies/thca_tcga/clinical-data?clinicalDataType=PATIENT&pageSize=20000",
        timeout=45,
    )
    rna_df = pd.DataFrame([{"patientId": r["patientId"], "gene": all_e2s[r["entrezGeneId"]], "val": np.log2(max(0.0, float(r["value"])) + 1.0)} for r in rna_raw if r["entrezGeneId"] in all_e2s])
    rna_piv = rna_df.pivot_table(index="patientId", columns="gene", values="val", aggfunc="mean")
    meth_df = pd.DataFrame([{"patientId": r["patientId"], "gene": entrez_to_sym[r["entrezGeneId"]], "val": float(r["value"])} for r in meth_raw if r["entrezGeneId"] in entrez_to_sym])
    meth_piv = meth_df.pivot_table(index="patientId", columns="gene", values="val", aggfunc="mean")
    c_piv = pd.DataFrame(tcga_clin).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")

    tds_cols = [g for g in tds_entrez if g in rna_piv.columns]
    tds_s = ((rna_piv[tds_cols] - rna_piv[tds_cols].mean()) / (rna_piv[tds_cols].std() + 1e-9)).mean(axis=1)
    q25, q75 = float(tds_s.quantile(0.25)), float(tds_s.quantile(0.75))
    low_tds = tds_s <= q25
    high_tds = tds_s >= q75

    tcga_stats: dict[str, dict[str, Any]] = {g: {} for g in top35_genes}
    dfs_cp = c_piv[["DFS_MONTHS", "DFS_STATUS"]].dropna()
    dfs_cp = dfs_cp.loc[dfs_cp.index.intersection(rna_piv.index)]
    dfs_t = pd.to_numeric(dfs_cp["DFS_MONTHS"], errors="coerce").values
    dfs_e = dfs_cp["DFS_STATUS"].astype(str).str.startswith("1").values.astype(int)

    for g in top35_genes:
        st: dict[str, Any] = {}
        if g in rna_piv.columns:
            rv = rna_piv[g]
            ok = rv.notna() & tds_s.notna()
            rho_rt, _ = spearmanr(rv[ok], tds_s[ok])
            st["tcga_rna_vs_TDS_rho"] = round(float(rho_rt), 3)
            vals = rv.reindex(dfs_cp.index).values
            _, p_dfs, oe, _ = logrank_test(dfs_t, dfs_e, vals > np.nanmedian(vals))
            st["tcga_dfs_p"] = round(p_dfs, 5)
            st["tcga_dfs_dir"] = "HIGH=WORSE" if oe > 0 else "HIGH=BETTER"
        if g in meth_piv.columns:
            common = meth_piv.index.intersection(rna_piv.index)
            mv = meth_piv.loc[common, g]
            rv = rna_piv.loc[common, g] if g in rna_piv.columns else None
            st["tcga_450k_beta_mean"] = round(float(mv.mean()), 3)
            ml = mv[low_tds.reindex(common, fill_value=False)].dropna().values
            mh = mv[high_tds.reindex(common, fill_value=False)].dropna().values
            if len(ml) >= 10 and len(mh) >= 10:
                st["tcga_450k_delta_dediff"] = round(float(ml.mean() - mh.mean()), 4)
                st["tcga_450k_mw_p"] = float(mannwhitneyu(ml, mh, alternative="two-sided").pvalue)
            if rv is not None:
                ok = mv.notna() & rv.notna()
                if ok.sum() >= 20:
                    st["tcga_meth_vs_rna_rho"] = round(float(spearmanr(mv[ok], rv[ok]).statistic), 3)
        tcga_stats[g] = st

    # --- 4D: Free NCBI PubMed + ClinicalTrials.gov v2 Novelty Audit (cached!) ---
    lit_cache = SCRATCH_S4 / "top35_pubmed_ctgov_cache.json"
    lit_map: dict[str, dict[str, int]] = json.loads(lit_cache.read_text()) if lit_cache.exists() else {}
    missing_lit = [g for g in top35_genes if g not in lit_map]
    if missing_lit:
        print(f"  Running NCBI PubMed + ClinicalTrials.gov v2 novelty audit for {len(missing_lit)} targets...", flush=True)
        for idx_g, g in enumerate(missing_lit, 1):
            pm_atc = pubmed_count(f'"{g}"[Title/Abstract] AND "anaplastic thyroid"[Title/Abstract]')
            pm_thy = pubmed_count(f'"{g}"[Title/Abstract] AND ("thyroid cancer"[Title/Abstract] OR "thyroid carcinoma"[Title/Abstract])')
            pm_cart = pubmed_count(f'"{g}"[Title/Abstract] AND ("CAR-T"[Title/Abstract] OR "chimeric antigen receptor"[Title/Abstract] OR "antibody-drug conjugate"[Title/Abstract])')
            ct_cart = clinicaltrials_count(f'"{g}" AND ("CAR-T" OR "chimeric antigen receptor" OR "antibody-drug conjugate")')
            lit_map[g] = {
                "pubmed_atc_papers": pm_atc,
                "pubmed_thyroid_papers": pm_thy,
                "pubmed_cart_adc_papers": pm_cart,
                "ctgov_cart_adc_trials": ct_cart,
            }
            if idx_g % 10 == 0 or idx_g == len(missing_lit):
                lit_cache.write_text(json.dumps(lit_map, indent=2), encoding="utf-8")
                print(f"    Audited {idx_g}/{len(missing_lit)} genes...", flush=True)

    # --- 4E: CellGemma 142-Drug + Study #3B Drug Inducibility ---
    cg_map = scan_cellgemma_drug_inducibility(top35_genes)

    # Combine all 5 hospitals + genetics + methylation + novelty + drug inducibility!
    surf_idx = surf_df.set_index("gene")
    final_rows = []
    for g in top35_genes:
        base = surf_idx.loc[g].to_dict()
        base["gene"] = g
        base.update(bulk_stats.get(g, {}))
        base.update(gatci_stats.get(g, {}))
        base.update(tcga_stats.get(g, {}))
        base.update(lit_map.get(g, {}))
        base.update(cg_map.get(g, {}))

        # Count how many of the 5 independent hospitals replicate strong ATC upregulation!
        # Hospital 1: GSE193581 (FC_ATC_vs_Normal >= 2.0), Hospital 2: MD Anderson (Ext_ATC >= 40 & FC_Ext >= 1.2)
        # Hospital 3: Brussels (log2fc > 0.5 & p < 0.05), Hospital 4: Mayo (log2fc > 0.5 & p < 0.05), Hospital 5: MSKCC (log2fc > 0.3)
        h_hits = 0
        h_avail = 2
        if base["FC_ATC_vs_Normal"] >= 2.0 and base["ATC_cpm"] >= 40.0:
            h_hits += 1
        if base["Ext_ATC_cpm"] >= 40.0 and base["FC_ExtATC_vs_ExtTME"] >= 1.2:
            h_hits += 1
        for tag, thr in [("brussels", 0.5), ("mayo", 0.5), ("mskcc", 0.3)]:
            if f"{tag}_log2fc" in base and np.isfinite(base[f"{tag}_log2fc"]):
                h_avail += 1
                if base[f"{tag}_log2fc"] >= thr and base.get(f"{tag}_mw_p", 1.0) < 0.05:
                    h_hits += 1
        base["hospitals_replicated"] = h_hits
        base["hospitals_evaluable"] = h_avail
        base["is_truly_novel_atc_cart"] = bool(
            (not base["in_prior_panel48"])
            and (base.get("pubmed_atc_papers", 99) <= 2)
            and (base.get("ctgov_cart_adc_trials", 99) == 0)
        )
        final_rows.append(base)

    top35_df = pd.DataFrame(final_rows)
    top35_df = top35_df.sort_values(
        ["hospitals_replicated", "TI_post_thyroidectomy", "hpa_vital8_max_ntpm"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    top35_df.to_csv(OUT_DIR / "EXPLORATORY_study4a_top35_5hospital_novelty.csv", index=False)

    show_cols = [
        "gene", "in_prior_panel48", "Dual_ATC_geom_cpm", "ATC_pct_cells", "Ext_ATC_pct_cells",
        "TI_all", "TI_post_thyroidectomy", "worst_tme_post_thy_comp", "hpa_vital8_max_ntpm", "hpa_vital8_max_organ",
        "brussels_log2fc", "mayo_log2fc", "mskcc_log2fc", "hospitals_replicated",
        "pubmed_atc_papers", "ctgov_cart_adc_trials",
    ]
    show_cols = [c for c in show_cols if c in top35_df.columns]
    print("\n  --- TOP 20 UNBIASED SURFACEOME CANDIDATES (5-HOSPITAL + HPA VITAL-ORGAN + NOVELTY) ---")
    print(top35_df[show_cols].head(20).to_string(index=False), flush=True)
    return top35_df


# ---------------------------------------------------------------------------
# Module 5: Strictly Target-Masked AlphaGenome 2 8-Compartment (37-State) Verification
# ---------------------------------------------------------------------------
def run_ag2_8comp_verification(
    top35_df: pd.DataFrame,
    gse19_raw_adatas: dict[str, ad.AnnData],
    ext_cond_raw_adatas: dict[str, ad.AnnData],
    ensg_names: np.ndarray,
    max_workers: int = 4,
    force: bool = False,
) -> pd.DataFrame:
    ag2_csv = OUT_DIR / "EXPLORATORY_study4a_novel_targets_ag2_8comp.csv"
    if ag2_csv.exists() and not force:
        print("\n=== MODULE 5: Reusing cached Study #4A AG2 8-compartment CSV ===", flush=True)
        return pd.read_csv(ag2_csv)

    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY is not set.")

    # Select Top 6 genuinely NOVEL (not in prior 48-target CAR-T panel), well-replicated (>=4 hospitals),
    # cleanest HPA vital-organ + TI + patient-prevalence winners, PLUS CD276 as direct head-to-head benchmark!
    nov_pool = top35_df[(~top35_df["in_prior_panel48"]) & (top35_df["hospitals_replicated"] >= 4)].copy()
    if len(nov_pool) < 6:
        nov_pool = top35_df[~top35_df["in_prior_panel48"]].copy()
    nov_pool["ag2_pick_score"] = (
        1.2 * np.log2(nov_pool["TI_post_thyroidectomy"] + 1.0)
        + 0.8 * np.log2(nov_pool["TI_all"] + 1.0)
        + 0.65 * np.log2(nov_pool["n_atc13_ge50cpm"].fillna(0) + 1.0)
        + 0.5 * nov_pool["hospitals_replicated"]
        + 0.4 * (nov_pool["pubmed_atc_papers"].fillna(10) <= 2).astype(float)
        - 0.9 * np.log2(nov_pool["hpa_vital8_max_ntpm"].fillna(40.0) + 1.0)
    )
    nov6 = nov_pool.sort_values("ag2_pick_score", ascending=False)["gene"].head(6).tolist()
    ag2_genes = ["CD276"] + nov6
    print(f"\n=== MODULE 5: Strictly Target-Masked AG2 8-Compartment (37-State) Verification on {ag2_genes} ===", flush=True)

    loci = fetch_ensembl_loci(ag2_genes)
    var_set = set(ensg_names)
    loci = [loc for loc in loci if loc["ensembl_id"] in var_set]
    mask_ensgs = {loc["ensembl_id"] for loc in loci}
    print(f"  Resolved & strictly masking {len(mask_ensgs)} Ensembl IDs: {[l['gene'] for l in loci]}", flush=True)

    states37: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        sc = {"Normal": 0, "PTC": 1, "ATC": 2}[sp["group"]]
        states37.append((pid, sp["group"], sc, mask_arbitrary_ensgs(gse19_raw_adatas[pid], mask_ensgs)))
    for eid, _ in EXTERNAL_ATC_FILES:
        states37.append((eid, "Ext_ATC", 3, mask_arbitrary_ensgs(ext_cond_raw_adatas[eid], mask_ensgs)))
    for sp in FIBROBLAST_CONTROLS:
        pid = sp["patient_id"]
        states37.append((pid, "Fibroblast", -1, mask_arbitrary_ensgs(gse19_raw_adatas[pid], mask_ensgs)))
    for sp in EXTRA_TME_CONTROLS:
        pid = sp["patient_id"]
        sc = {"T_cell": -2, "Myeloid": -3, "Endothelial": -4}[sp["group"]]
        states37.append((pid, sp["group"], sc, mask_arbitrary_ensgs(gse19_raw_adatas[pid], mask_ensgs)))

    client = dna_client.create(api_key)
    req_mods = [
        dna_output.OutputType.SC_ATAC,
        dna_output.OutputType.CHIP_HISTONE,
        dna_output.OutputType.METHYLATION,
        dna_output.OutputType.CHIP_TF,
    ]
    SEQ_LEN = dna_client.SEQUENCE_LENGTH_100KB

    rows = []
    for lidx, loc in enumerate(loci, 1):
        t_l = time.time()
        iv = genome.Interval(loc["chrom"], loc["tss"] - 1000, loc["tss"] + 1000).resize(SEQ_LEN)

        def _pred(st):
            pid, grp, sc, adm = st
            pred = api_call_with_retry(
                client.predict_interval,
                interval=iv,
                requested_outputs=req_mods,
                cell_conditioning=adm,
                cell_condition_name=f"{pid}_s4a",
                sleep_after=0.04,
            )
            feats, tf_vec, tf_names = _extract_region_multiomic(pred, iv, loc["tss"], half_win_bp=512, strand=loc["strand"])
            tf_map = dict(zip(tf_names, tf_vec))
            rec = {
                "gene": loc["gene"],
                "ensembl_id": loc["ensembl_id"],
                "chrom": loc["chrom"],
                "tss": loc["tss"],
                "strand": loc["strand"],
                "patient_id": pid,
                "group": grp,
                "stage_code": sc,
                "strictly_masked_all_targets": True,
            }
            rec.update(feats)
            for extra_tf in ["CBX2", "CBX8", "RNF2", "RUNX1", "RUNX2", "STAT3", "CEBPB", "ATF3", "SMAD3", "E2F1"]:
                rec[f"tf_{extra_tf}"] = float(tf_map.get(extra_tf, np.nan))
            return rec

        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_pred, st) for st in states37]
            for fut in concurrent.futures.as_completed(futs):
                rows.append(fut.result())
        print(f"  [{lidx}/{len(loci)}] {loc['gene']:10s} x {len(states37)} human states done in {time.time() - t_l:.1f}s", flush=True)

    ag2_df = pd.DataFrame(rows).sort_values(["gene", "stage_code", "patient_id"]).reset_index(drop=True)
    ag2_df.to_csv(ag2_csv, index=False)

    print("\n  --- STRICTLY MASKED AG2 8-COMPARTMENT EPIGENETIC SUMMARY (H3K27ac & SC_ATAC) ---")
    for g in [l["gene"] for l in loci]:
        sub = ag2_df[ag2_df["gene"] == g]
        grp_k27 = sub.groupby("group")["hist_H3K27ac"].mean()
        grp_atac = sub.groupby("group")["sc_atac"].mean()
        atc13_k27 = sub[sub["group"].isin(["ATC", "Ext_ATC"])]["hist_H3K27ac"].values
        norm5_k27 = sub[sub["group"] == "Normal"]["hist_H3K27ac"].values
        p_k27 = float(mannwhitneyu(atc13_k27, norm5_k27, alternative="two-sided").pvalue)
        tme_max = max(grp_k27.get("Fibroblast", 0), grp_k27.get("Endothelial", 0), grp_k27.get("Myeloid", 0), grp_k27.get("T_cell", 0))
        epi_ti = (atc13_k27.mean() + 1e-4) / (tme_max + 1e-4)
        print(
            f"  {g:10s}: H3K27ac Norm={norm5_k27.mean():.2f} -> ATC13={atc13_k27.mean():.2f} (p={p_k27:.3g}) | "
            f"Fib={grp_k27.get('Fibroblast',0):.2f} Endo={grp_k27.get('Endothelial',0):.2f} "
            f"Myel={grp_k27.get('Myeloid',0):.2f} T={grp_k27.get('T_cell',0):.2f} | Epi-TI={epi_ti:.2f}x | "
            f"SC_ATAC ATC/Norm={grp_atac.get('ATC',0)/(grp_atac.get('Normal',0)+1e-5):.2f}x",
            flush=True,
        )
    return ag2_df


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Study #4A: Unbiased Genome-Wide Surfaceome & Logic-Gate Discovery")
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH_S4.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    import pickle
    from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import load_all_cohorts_and_71k_surfaceome

    _, sym_to_col, ensg_names, sym_names = load_gene_metadata()
    uni_df, hpa_map = load_uniprot_surfaceome_and_hpa()

    surf_csv = OUT_DIR / "EXPLORATORY_study4a_unbiased_surfaceome_all.csv"
    gate_csv = OUT_DIR / "EXPLORATORY_study4a_logic_gate_and_pairs.csv"
    top35_csv = OUT_DIR / "EXPLORATORY_study4a_top35_5hospital_novelty.csv"
    cond_pkl = SCRATCH_S4 / "cond37_raw_adatas.pkl"

    if surf_csv.exists() and gate_csv.exists() and top35_csv.exists() and not args.force:
        print("Reusing cached Modules 2-4 CSVs (surfaceome_all, logic_gates, top35_5hospital_novelty).", flush=True)
        surf_df = pd.read_csv(surf_csv)
        gate_df = pd.read_csv(gate_csv)
        top35_df = pd.read_csv(top35_csv)
        if cond_pkl.exists():
            with open(cond_pkl, "rb") as f:
                gse19_raw_adatas, ext_cond_raw_adatas = pickle.load(f)
            print(f"Loaded cached 37 conditioning AnnDatas from {cond_pkl.name}.", flush=True)
        else:
            d = load_all_cohorts_and_71k_surfaceome(sym_to_col, ensg_names, sym_names)
            gse19_raw_adatas, ext_cond_raw_adatas = d["gse19_raw_adatas"], d["ext_cond_raw_adatas"]
            with open(cond_pkl, "wb") as f:
                pickle.dump((gse19_raw_adatas, ext_cond_raw_adatas), f)
    else:
        surf_df, gse19_raw_adatas, ext_cond_raw_adatas = stream_91k_full_surfaceome(
            uni_df, hpa_map, sym_to_col, ensg_names, sym_names
        )
        with open(cond_pkl, "wb") as f:
            pickle.dump((gse19_raw_adatas, ext_cond_raw_adatas), f)
        gate_df = run_single_cell_logic_gates(surf_df)
        top35_df = run_top35_5hospital_novelty_audit(surf_df)

    ag2_df = run_ag2_8comp_verification(
        top35_df, gse19_raw_adatas, ext_cond_raw_adatas, ensg_names,
        max_workers=args.max_workers, force=args.force,
    )

    cd276_row = top35_df[top35_df["gene"] == "CD276"].iloc[0].to_dict() if "CD276" in top35_df["gene"].values else {}
    novel_winners = top35_df[(~top35_df["in_prior_panel48"]) & (top35_df["hospitals_replicated"] >= 4)].head(10)
    best_and = gate_df[(gate_df["gate_type"] == "AND") & (gate_df["Dual_ATC_geom_pct"] >= 20.0)].head(10)

    summary = {
        "status": "EXPLORATORY_STUDY4A_UNBIASED_SURFACEOME",
        "cost_usd": 0.0,
        "ml_models_trained_on_ag2": 0,
        "strictly_masked_ag2": True,
        "n_uniprot_surface_genes_total": int(len(uni_df)),
        "n_uniprot_surface_genes_scanned_91k": int(len(surf_df)),
        "n_logic_gates_evaluated": int(len(gate_df)),
        "n_top_candidates_5hosp_audited": int(len(top35_df)),
        "ag2_verified_genes": sorted(ag2_df["gene"].unique().tolist()),
        "cd276_benchmark": {
            k: cd276_row.get(k)
            for k in [
                "Dual_ATC_geom_cpm", "ATC_pct_cells", "Ext_ATC_pct_cells",
                "TI_all", "TI_post_thyroidectomy", "TI_no_fib",
                "hpa_vital8_max_ntpm", "hpa_vital8_max_organ",
                "hospitals_replicated", "pubmed_atc_papers", "ctgov_cart_adc_trials",
            ]
        },
        "top_novel_surface_winners": novel_winners[
            [c for c in ["gene", "Dual_ATC_geom_cpm", "ATC_pct_cells", "Ext_ATC_pct_cells", "TI_all", "TI_post_thyroidectomy", "TI_no_fib", "hpa_vital8_max_ntpm", "hpa_vital8_max_organ", "hospitals_replicated", "pubmed_atc_papers", "ctgov_cart_adc_trials"] if c in novel_winners.columns]
        ].to_dict(orient="records"),
        "top_and_logic_gates": best_and[
            ["gene_a", "gene_b", "ATC_pct", "Ext_ATC_pct", "Fibroblast_pct", "Myeloid_pct", "Normal_Epi_pct", "max_offtarget_post_thy_pct", "selectivity_post_thy", "synergy_vs_best_single_post"]
        ].to_dict(orient="records"),
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    (OUT_DIR / "EXPLORATORY_study4a_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[DONE] Study #4A finished cleanly in {summary['elapsed_seconds']}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
