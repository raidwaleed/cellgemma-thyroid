#!/usr/bin/env python3
"""
EXPLORATORY STUDY #5A ($0.00 CPU-only):
Whole-Body Human Protein IHC + 81-Cell-Type Normal Single-Cell Safety Atlas +
6th Independent Hospital 2D Spatial Transcriptomics Validation (GSE250521, 16
Real Human 10x Visium Thyroid Progression Tissue Sections).

STRICTLY EXPLORATORY:
  - $0.00 CPU-only (zero Runpod pods, zero paid APIs)
  - Zero Study #1 or Study #2 frozen/prereg files modified
  - Strictly non-clinical computational biology research

Modules:
  1. Real Measured Human Protein IHC (HPA normal_ihc_data.tsv.zip) + 81-Cell-Type
     Whole-Body Normal Single-Cell Atlas (rna_single_cell_type.tsv.zip) +
     Confocal Subcellular / Secretome Topology (proteinatlas.tsv.zip) across
     TPBG (5T4), LY6K, CDCP1, CD276, PLAUR, GPNMB, ICAM1, IL13RA2, LGR5, PTPRR,
     EPHB2, ART4, CLDN5, LRP1.
  2. 6th Independent Hospital: GSE250521 10x Visium 2D Spatial Transcriptomics
     (4 Normal, 4 PTC, 4 Locally Advanced PTC [LPTC], 4 Lethal ATC = 16 real
     human tissue slices, ~40,000+ spatial tissue spots!) -> spatial progression
     replication, intra-ATC malignant-core vs fibroblast/macrophage/vascular 2D
     spatial co-localization, and spatial verification of single antigens, dual
     OR-gates (TPBG OR CD276), and 2-antigen AND/AND_NOT logic gates!
"""

from __future__ import annotations

import concurrent.futures
import gzip
import json
import sys
import time
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import mannwhitneyu, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study3c_wetlab_validation import download_cached

SCRATCH_S5 = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study5_deep_cache"
)
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study5_deep_validation"

HPA_IHC_URL = "https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip"
HPA_SC81_URL = "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"
HPA_MAIN_URL = "https://www.proteinatlas.org/download/proteinatlas.tsv.zip"

TARGET_PANEL = [
    "TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "ICAM1",
    "IL13RA2", "LGR5", "PTPRR", "EPHB2", "ART4", "CLDN5", "LRP1",
]

# Critical normal human single-cell types across the body to inspect explicitly
KEY_NORMAL_CELLTYPES = [
    "cardiomyocytes", "excitatory neurons", "inhibitory neurons", "astrocytes",
    "oligodendrocytes", "microglial cells", "hepatocytes", "proximal tubular cells",
    "podocytes", "alveolar cells type 1", "alveolar cells type 2", "urothelial cells",
    "squamous epithelial cells", "fibroblasts", "endothelial cells", "macrophages",
    "t-cells", "b-cells", "erythroid cells", "granulocytes", "enterocytes",
    "ductal cells", "thyroid glandular cells",
]

# 16 Real Human 10x Visium Spatial Transcriptomics Samples from GSE250521
VISIUM_SAMPLES: list[tuple[str, str, str, int]] = [
    ("GSM7980860", "N-1", "Normal", 0),
    ("GSM7980861", "N-2", "Normal", 0),
    ("GSM7980862", "N-3", "Normal", 0),
    ("GSM7980863", "N-4", "Normal", 0),
    ("GSM7980864", "PTC-1", "PTC", 1),
    ("GSM7980865", "PTC-2", "PTC", 1),
    ("GSM7980866", "PTC-3", "PTC", 1),
    ("GSM7980867", "PTC-4", "PTC", 1),
    ("GSM7980868", "LPTC-1", "LPTC", 2),
    ("GSM7980869", "LPTC-2", "LPTC", 2),
    ("GSM7980870", "LPTC-3", "LPTC", 2),
    ("GSM7980871", "LPTC-4", "LPTC", 2),
    ("GSM7980872", "ATC-1", "ATC", 3),
    ("GSM7980873", "ATC-2", "ATC", 3),
    ("GSM7980874", "ATC-3", "ATC", 3),
    ("GSM7980875", "ATC-4", "ATC", 3),
]

SPATIAL_TRACK_GENES = sorted(
    set(TARGET_PANEL)
    | {
        "PAX8", "FOXE1", "NKX2-1", "SLC5A5", "TG", "TPO", "TSHR",
        "B2M", "HLA-A", "HLA-B", "HLA-C", "CD274", "IDO1",
        "EZH2", "CBX2", "DNMT1", "FOSL1", "TEAD4", "CD44", "EGFR",
        # Spatial niche signature markers
        "KRT8", "KRT18", "VIM", "MKI67", "TOP2A",
        "COL1A1", "COL1A2", "FAP", "DCN",
        "CD68", "C1QA", "C1QB", "TYROBP",
        "PECAM1", "VWF", "CD3D", "CD3E", "CD8A", "TSPAN8",
    }
)


# ---------------------------------------------------------------------------
# PILLAR 1: HPA Real Normal Protein IHC + 81-Cell-Type Single-Cell Atlas + Topology
# ---------------------------------------------------------------------------
def run_pillar1_hpa_protein_and_81celltypes() -> dict[str, Any]:
    print("=== PILLAR 1: HPA Real Protein IHC + 81-Cell-Type Normal Human Atlas + Topology ===", flush=True)
    ihc_zip = download_cached(HPA_IHC_URL, SCRATCH_S5 / "normal_ihc_data.tsv.zip")
    sc81_zip = download_cached(HPA_SC81_URL, SCRATCH_S5 / "rna_single_cell_type.tsv.zip")
    main_zip = download_cached(HPA_MAIN_URL, SCRATCH_S5 / "proteinatlas.tsv.zip")

    tset = set(TARGET_PANEL)

    with zipfile.ZipFile(ihc_zip) as z:
        ihc = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
    print(f"  Loaded HPA normal_ihc_data: {len(ihc):,} rows, cols={list(ihc.columns)}", flush=True)
    ihc_sub = ihc[ihc["Gene name"].isin(tset)].copy()

    with zipfile.ZipFile(sc81_zip) as z:
        sc81 = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
    print(f"  Loaded HPA 81-cell-type atlas: {len(sc81):,} rows, n_celltypes={sc81['Cell type'].nunique()}", flush=True)
    sc81_sub = sc81[sc81["Gene name"].isin(tset)].copy()
    sc81_sub["ct_lc"] = sc81_sub["Cell type"].astype(str).str.lower().str.strip()

    with zipfile.ZipFile(main_zip) as z:
        hmain = pd.read_csv(z.open(z.namelist()[0]), sep="\t", low_memory=False)
    hmain_sub = hmain[hmain["Gene"].isin(tset)].drop_duplicates("Gene").set_index("Gene")

    # Save full IHC organ detail table for all 14 targets
    ihc_sub.to_csv(OUT_DIR / "EXPLORATORY_study5a_hpa_ihc_organs_detail.csv", index=False)

    repro_organs = {"testis", "placenta", "ovary", "endometrium 1", "endometrium 2", "fallopian tube", "epididymis", "seminal vesicle", "prostate", "cervix", "vagina", "breast", "thyroid gland"}
    rows = []
    for g in TARGET_PANEL:
        # 1. HPA Real Antibody IHC protein staining across normal human organs
        gi = ihc_sub[ihc_sub["Gene name"] == g]
        # Exclude uncertain/missing where Level is NaN
        gi_v = gi[gi["Level"].isin(["High", "Medium", "Low", "Not detected"])]
        gi_nr = gi_v[~gi_v["Tissue"].astype(str).str.lower().isin(repro_organs)]
        n_total_ihc = len(gi_nr)
        n_high_ihc = int((gi_nr["Level"] == "High").sum())
        n_med_ihc = int((gi_nr["Level"] == "Medium").sum())
        n_low_ihc = int((gi_nr["Level"] == "Low").sum())
        n_nd_ihc = int((gi_nr["Level"] == "Not detected").sum())
        high_organs = sorted(set(gi_nr[gi_nr["Level"] == "High"]["Tissue"].astype(str) + ":" + gi_nr[gi_nr["Level"] == "High"]["Cell type"].astype(str)))
        med_organs = sorted(set(gi_nr[gi_nr["Level"] == "Medium"]["Tissue"].astype(str) + ":" + gi_nr[gi_nr["Level"] == "Medium"]["Cell type"].astype(str)))
        rel_str = ",".join(sorted(set(gi_v["Reliability"].dropna().astype(str)))) if "Reliability" in gi_v.columns else ""

        # 2. HPA 155-Cell-Type Normal Human Single-Cell RNA-seq (nCPM)
        gs = sc81_sub[sc81_sub["Gene name"] == g]
        val_col = "nCPM" if "nCPM" in gs.columns else "nTPM"
        ct_map = dict(zip(gs["ct_lc"], gs[val_col].astype(float)))
        # Exclude germ/placental/reproductive single-cell types for non-reproductive safety check
        repro_cts = {"early spermatids", "late spermatids", "spermatocytes", "spermatogonia", "sertoli cells", "leydig cells", "syncytiotrophoblasts", "cytotrophoblasts", "extravillous trophoblasts", "hofbauer cells", "oocytes", "granulosa cells", "endometrial stromal cells", "endometrial ciliated cells", "glandular and luminal cells", "thyroid glandular cells"}
        nr_ct = {k: v for k, v in ct_map.items() if k not in repro_cts and np.isfinite(v)}
        top3_nr = sorted(nr_ct.items(), key=lambda x: -x[1])[:3]
        max_nr_ct = top3_nr[0][0] if top3_nr else "NA"
        max_nr_ntpm = round(top3_nr[0][1], 1) if top3_nr else np.nan
        top3_str = "; ".join(f"{k} ({v:.1f})" for k, v in top3_nr)

        # Critical vital single-cell types
        vital_cts = {
            "sc81_cardiomyocytes": ct_map.get("cardiomyocytes", np.nan),
            "sc81_neurons_max": max(ct_map.get("excitatory neurons", 0.0), ct_map.get("inhibitory neurons", 0.0)),
            "sc81_hepatocytes": ct_map.get("hepatocytes", np.nan),
            "sc81_prox_tubular": ct_map.get("proximal tubular cells", np.nan),
            "sc81_podocytes": ct_map.get("podocytes", np.nan),
            "sc81_alveolar_max": max(ct_map.get("alveolar cells type 1", 0.0), ct_map.get("alveolar cells type 2", 0.0)),
            "sc81_urothelial": ct_map.get("urothelial cells", np.nan),
            "sc81_squamous_epi": ct_map.get("squamous epithelial cells", np.nan),
            "sc81_fibroblasts": ct_map.get("fibroblasts", np.nan),
            "sc81_endothelial": ct_map.get("endothelial cells", np.nan),
            "sc81_macrophages": ct_map.get("macrophages", np.nan),
            "sc81_tcells": ct_map.get("t-cells", np.nan),
            "sc81_erythroid": ct_map.get("erythroid cells", np.nan),
            "sc81_granulocytes": ct_map.get("granulocytes", np.nan),
        }

        # 3. Subcellular / Secretome / Protein class from proteinatlas.tsv.zip
        subcell, secretome, prot_class, ab_str = "", "", "", ""
        if g in hmain_sub.index:
            hm = hmain_sub.loc[g]
            subcell = str(hm.get("Subcellular location", "")) if pd.notna(hm.get("Subcellular location")) else ""
            secretome = str(hm.get("Secretome location", "")) if pd.notna(hm.get("Secretome location")) else ""
            prot_class = str(hm.get("Protein class", ""))[:80] if pd.notna(hm.get("Protein class")) else ""
            ab_str = str(hm.get("Antibody", "")) if pd.notna(hm.get("Antibody")) else ""

        rec = {
            "gene": g,
            "ihc_reliability": rel_str,
            "ihc_nonrepro_evaluated": n_total_ihc,
            "ihc_nonrepro_high": n_high_ihc,
            "ihc_nonrepro_medium": n_med_ihc,
            "ihc_nonrepro_low": n_low_ihc,
            "ihc_nonrepro_not_detected": n_nd_ihc,
            "ihc_high_organs_sample": "; ".join(high_organs[:6]),
            "ihc_medium_organs_sample": "; ".join(med_organs[:6]),
            "sc81_max_nonrepro_celltype": max_nr_ct,
            "sc81_max_nonrepro_ntpm": max_nr_ntpm,
            "sc81_top3_nonrepro": top3_str,
            "subcellular_location": subcell,
            "secretome_location": secretome,
            "hpa_antibodies": ab_str[:60],
        }
        for k, v in vital_cts.items():
            rec[k] = round(float(v), 1) if pd.notna(v) else np.nan
        rows.append(rec)

    df_p1 = pd.DataFrame(rows)
    df_p1.to_csv(OUT_DIR / "EXPLORATORY_study5a_hpa_ihc_81celltype_safety.csv", index=False)
    print("\n  --- HPA REAL PROTEIN IHC + 81-CELL-TYPE NORMAL SINGLE-CELL SAFETY ---")
    cols = ["gene", "ihc_reliability", "ihc_nonrepro_high", "ihc_nonrepro_medium", "ihc_nonrepro_not_detected", "sc81_max_nonrepro_celltype", "sc81_max_nonrepro_ntpm", "sc81_cardiomyocytes", "sc81_urothelial", "sc81_macrophages", "sc81_tcells"]
    print(df_p1[cols].to_string(index=False), flush=True)
    for _, r in df_p1[df_p1["gene"].isin(["TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB"])].iterrows():
        print(f"  IHC Detail {r['gene']:6s} | High: {r['ihc_high_organs_sample'] or 'NONE'} | Med: {r['ihc_medium_organs_sample'] or 'NONE'}", flush=True)
    return {"n_targets": len(df_p1), "ihc_summary": df_p1[cols].to_dict(orient="records")}


# ---------------------------------------------------------------------------
# PILLAR 2: 6th Independent Hospital — GSE250521 16-Slice 2D Spatial Visium
# ---------------------------------------------------------------------------
def _download_visium_sample(item: tuple[str, str, str, int]) -> tuple[str, str, str, int, Path]:
    gsm, sname, stage, scode = item
    sdir = SCRATCH_S5 / "gse250521_visium" / gsm
    sdir.mkdir(parents=True, exist_ok=True)
    prefix = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:7]}nnn/{gsm}/suppl/{gsm}_{sname}_visium_"
    for suffix in ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz", "tissue_positions_list.csv.gz"]:
        dst = sdir / suffix
        if dst.exists() and dst.stat().st_size >= 100:
            continue
        last_err: Exception | None = None
        for attempt in range(5):
            try:
                req = urllib.request.Request(prefix + suffix, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=90) as r, open(dst, "wb") as f:
                    while True:
                        ch = r.read(1 << 18)
                        if not ch:
                            break
                        f.write(ch)
                last_err = None
                break
            except Exception as e:
                last_err = e
                if dst.exists():
                    dst.unlink()
                time.sleep(1.5 * (2 ** attempt))
        if last_err is not None:
            raise RuntimeError(f"Failed downloading {prefix + suffix}: {last_err}")
    return gsm, sname, stage, scode, sdir


def run_pillar2_spatial_visium() -> dict[str, Any]:
    print("\n=== PILLAR 2: 6th Independent Hospital — GSE250521 16-Slice 2D Spatial Transcriptomics ===", flush=True)
    t0 = time.time()
    sample_dirs: list[tuple[str, str, str, int, Path]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_download_visium_sample, it) for it in VISIUM_SAMPLES]
        for fut in concurrent.futures.as_completed(futs):
            sample_dirs.append(fut.result())
    sample_dirs.sort(key=lambda x: (x[3], x[1]))
    print(f"  Downloaded/verified all {len(sample_dirs)} 10x Visium spatial tissue slices in {time.time() - t0:.1f}s.", flush=True)

    track_set = set(SPATIAL_TRACK_GENES)
    prog_rows = []
    atc_spot_dfs = []

    for gsm, sname, stage, scode, sdir in sample_dirs:
        with gzip.open(sdir / "barcodes.tsv.gz", "rt") as f:
            bcs = [l.strip() for l in f if l.strip()]
        with gzip.open(sdir / "features.tsv.gz", "rt") as f:
            feats = [l.rstrip("\n").split("\t")[1] for l in f if l.strip()]
        pos_df = pd.read_csv(
            sdir / "tissue_positions_list.csv.gz",
            header=None,
            names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
        ).set_index("barcode")
        in_t = pos_df.reindex(bcs)["in_tissue"].fillna(0).values == 1

        mat = mmread(sdir / "matrix.mtx.gz").tocsr()  # genes x spots
        # Restrict strictly to in-tissue spots
        spot_idx = np.where(in_t)[0]
        if len(spot_idx) < 50:
            spot_idx = np.arange(len(bcs))
        mat_in = mat[:, spot_idx].tocsr()
        tot_umi = np.asarray(mat_in.sum(axis=0)).ravel().astype(np.float64)
        valid_s = tot_umi >= 500.0
        if valid_s.sum() >= 50:
            spot_idx = spot_idx[valid_s]
            mat_in = mat_in[:, valid_s].tocsr()
            tot_umi = tot_umi[valid_s]
        n_spots = int(len(spot_idx))
        tot_all = float(tot_umi.sum())

        # Extract tracked genes (first matching row per symbol)
        sym_to_r: dict[str, int] = {}
        for ri, sym in enumerate(feats):
            if sym in track_set and sym not in sym_to_r:
                sym_to_r[sym] = ri

        rec: dict[str, Any] = {
            "gsm": gsm,
            "sample": sname,
            "stage": stage,
            "stage_code": scode,
            "n_tissue_spots": n_spots,
            "median_umi_per_spot": round(float(np.median(tot_umi)), 1),
        }
        spot_cpm: dict[str, np.ndarray] = {}
        for g in SPATIAL_TRACK_GENES:
            ri = sym_to_r.get(g)
            if ri is None:
                arr = np.zeros(n_spots, dtype=np.float64)
            else:
                arr = np.asarray(mat_in[ri, :].todense()).ravel().astype(np.float64)
            cpm_spot = arr * (1e4 / np.maximum(tot_umi, 1.0))  # CP10K per spot
            spot_cpm[g] = cpm_spot
            rec[f"{g}_pseudobulk_cpm"] = round(float(arr.sum() * 1e6 / max(tot_all, 1.0)), 2)
            rec[f"{g}_pct_spots"] = round(float((arr > 0).mean() * 100.0), 2)
        prog_rows.append(rec)

        # Save detailed 2D spot table for all 4 lethal ATC tissue sections!
        if stage == "ATC":
            kept_bcs = [bcs[i] for i in spot_idx]
            p_sub = pos_df.reindex(kept_bcs)
            sdf = pd.DataFrame(
                {
                    "sample": sname,
                    "gsm": gsm,
                    "barcode": kept_bcs,
                    "array_row": p_sub["array_row"].values,
                    "array_col": p_sub["array_col"].values,
                    "pxl_row": p_sub["pxl_row"].values,
                    "pxl_col": p_sub["pxl_col"].values,
                    "total_umi": tot_umi,
                }
            )
            for g in SPATIAL_TRACK_GENES:
                sdf[g] = np.log1p(spot_cpm[g])
            # Composite spatial niche scores (mean log1p CP10K)
            sdf["score_thyroid_diff"] = sdf[["PAX8", "FOXE1", "TG", "TPO", "TSHR"]].mean(axis=1)
            sdf["score_malignant_atc"] = sdf[["KRT8", "KRT18", "VIM", "MKI67", "TOP2A"]].mean(axis=1)
            sdf["score_fibroblast"] = sdf[["COL1A1", "COL1A2", "FAP", "DCN"]].mean(axis=1)
            sdf["score_macrophage"] = sdf[["CD68", "C1QA", "C1QB", "TYROBP"]].mean(axis=1)
            sdf["score_endothelial"] = sdf[["PECAM1", "CLDN5", "VWF"]].mean(axis=1)
            sdf["score_tcell"] = sdf[["CD3D", "CD3E", "CD8A"]].mean(axis=1)
            atc_spot_dfs.append(sdf)

    prog_df = pd.DataFrame(prog_rows)
    prog_df.to_csv(OUT_DIR / "EXPLORATORY_study5a_visium16_progression.csv", index=False)

    # Progression summary across Normal -> PTC -> LPTC -> ATC (n=16 slices)
    sum_prog = []
    for g in ["PAX8", "FOXE1", "SLC5A5", "TG", "TPO", "TSHR", "TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "ICAM1", "IL13RA2", "LGR5", "PTPRR", "EPHB2", "EZH2", "CBX2", "FOSL1", "TEAD4", "B2M", "HLA-A"]:
        col = f"{g}_pseudobulk_cpm"
        pcol = f"{g}_pct_spots"
        v_n = prog_df[prog_df["stage"] == "Normal"][col].values
        v_p = prog_df[prog_df["stage"] == "PTC"][col].values
        v_l = prog_df[prog_df["stage"] == "LPTC"][col].values
        v_a = prog_df[prog_df["stage"] == "ATC"][col].values
        rho, p_rho = spearmanr(prog_df["stage_code"].values, prog_df[col].values)
        mw_p = float(mannwhitneyu(v_a, v_n, alternative="two-sided").pvalue)
        lfc = float(np.log2((v_a.mean() + 1.0) / (v_n.mean() + 1.0)))
        sum_prog.append(
            {
                "gene": g,
                "normal_cpm": round(float(v_n.mean()), 2),
                "ptc_cpm": round(float(v_p.mean()), 2),
                "lptc_cpm": round(float(v_l.mean()), 2),
                "atc_cpm": round(float(v_a.mean()), 2),
                "atc_pct_spots": round(float(prog_df[prog_df["stage"] == "ATC"][pcol].mean()), 1),
                "log2fc_atc_vs_norm": round(lfc, 3),
                "stage16_spearman_rho": round(float(rho), 3),
                "stage16_spearman_p": float(p_rho),
                "mw_atc_vs_norm_p": mw_p,
            }
        )
    sum_prog_df = pd.DataFrame(sum_prog)
    sum_prog_df.to_csv(OUT_DIR / "EXPLORATORY_study5a_visium16_progression_summary.csv", index=False)
    print("\n  --- 6th HOSPITAL (GSE250521 16-SLICE 2D SPATIAL VISIUM) PROGRESSION REPLICATION ---")
    print(sum_prog_df.to_string(index=False), flush=True)

    # Intra-ATC 2D Spatial Co-Localization & Spatial Logic-Gate Verification across all 4 ATC slices!
    atc_all = pd.concat(atc_spot_dfs, ignore_index=True)
    atc_all.to_csv(OUT_DIR / "EXPLORATORY_study5a_visium_atc4_spots.csv.gz", index=False, compression="gzip")

    coloc_rows = []
    niches = ["score_malignant_atc", "score_fibroblast", "score_macrophage", "score_endothelial", "score_tcell", "score_thyroid_diff"]
    for g in ["TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "ICAM1", "IL13RA2", "LGR5", "PTPRR", "EPHB2", "LRP1"]:
        rec = {
            "gene": g,
            "n_atc_spots": int(len(atc_all)),
            "pct_atc_spots_pos": round(float((atc_all[g] > 0).mean() * 100.0), 1),
        }
        for ni in niches:
            r_val, _ = spearmanr(atc_all[g].values, atc_all[ni].values)
            rec[f"rho_{ni.replace('score_', '')}"] = round(float(r_val), 3)
        # Also test tumor-enriched vs stroma-enriched spots inside ATC (top quartile malignant & bottom half fibro vs vice versa)
        tum_core = (atc_all["score_malignant_atc"] >= atc_all["score_malignant_atc"].quantile(0.75)) & (atc_all["score_fibroblast"] <= atc_all["score_fibroblast"].median())
        str_zone = (atc_all["score_fibroblast"] >= atc_all["score_fibroblast"].quantile(0.75)) & (atc_all["score_malignant_atc"] <= atc_all["score_malignant_atc"].median())
        mac_zone = (atc_all["score_macrophage"] >= atc_all["score_macrophage"].quantile(0.75)) & (atc_all["score_malignant_atc"] <= atc_all["score_malignant_atc"].median())
        rec["tumor_core_mean"] = round(float(atc_all.loc[tum_core, g].mean()), 3)
        rec["fibro_zone_mean"] = round(float(atc_all.loc[str_zone, g].mean()), 3)
        rec["macro_zone_mean"] = round(float(atc_all.loc[mac_zone, g].mean()), 3)
        rec["tumor_over_fibro_ratio"] = round(float((atc_all.loc[tum_core, g].mean() + 0.01) / (atc_all.loc[str_zone, g].mean() + 0.01)), 2)
        rec["tumor_over_macro_ratio"] = round(float((atc_all.loc[tum_core, g].mean() + 0.01) / (atc_all.loc[mac_zone, g].mean() + 0.01)), 2)
        coloc_rows.append(rec)

    coloc_df = pd.DataFrame(coloc_rows)
    coloc_df.to_csv(OUT_DIR / "EXPLORATORY_study5a_visium_atc_spatial_coloc.csv", index=False)
    print(f"\n  --- INTRA-ATC 2D SPATIAL CO-LOCALIZATION ({len(atc_all):,} spots across 4 real human ATC tissue slices) ---")
    print(coloc_df[["gene", "pct_atc_spots_pos", "rho_malignant_atc", "rho_fibroblast", "rho_macrophage", "rho_endothelial", "tumor_over_fibro_ratio", "tumor_over_macro_ratio"]].to_string(index=False), flush=True)

    # Spatial verification of dual OR-gate (TPBG OR CD276) & AND/NOT logic gates on the 4 ATC slices!
    spatial_gates = []
    for lbl, mask_expr in [
        ("SINGLE: TPBG (5T4)", atc_all["TPBG"] > 0),
        ("SINGLE: CD276 (B7-H3)", atc_all["CD276"] > 0),
        ("SINGLE: LY6K", atc_all["LY6K"] > 0),
        ("SINGLE: CDCP1", atc_all["CDCP1"] > 0),
        ("OR-GATE: TPBG OR CD276", (atc_all["TPBG"] > 0) | (atc_all["CD276"] > 0)),
        ("OR-GATE: TPBG OR LY6K", (atc_all["TPBG"] > 0) | (atc_all["LY6K"] > 0)),
        ("AND-GATE: EPHB2 AND TPBG", (atc_all["EPHB2"] > 0) & (atc_all["TPBG"] > 0)),
        ("AND-GATE: PTPRR AND TPBG", (atc_all["PTPRR"] > 0) & (atc_all["TPBG"] > 0)),
        ("AND-GATE: LY6K AND ART4", (atc_all["LY6K"] > 0) & (atc_all["ART4"] > 0)),
        ("AND_NOT: PTPRR AND NOT CLDN5", (atc_all["PTPRR"] > 0) & (atc_all["CLDN5"] == 0)),
    ]:
        by_s = [float(mask_expr[atc_all["sample"] == s].mean() * 100.0) for s in ["ATC-1", "ATC-2", "ATC-3", "ATC-4"]]
        spatial_gates.append(
            {
                "gate": lbl,
                "all4_atc_spots_pct": round(float(mask_expr.mean() * 100.0), 1),
                "ATC1_pct": round(by_s[0], 1),
                "ATC2_pct": round(by_s[1], 1),
                "ATC3_pct": round(by_s[2], 1),
                "ATC4_pct": round(by_s[3], 1),
            }
        )
    sg_df = pd.DataFrame(spatial_gates)
    sg_df.to_csv(OUT_DIR / "EXPLORATORY_study5a_visium_spatial_gates.csv", index=False)
    print("\n  --- SPATIAL COVERAGE OF SINGLE TARGETS, OR-GATES & LOGIC GATES ACROSS 4 REAL ATC TISSUE SLICES ---")
    print(sg_df.to_string(index=False), flush=True)
    return {
        "n_visium_slices": len(prog_df),
        "n_atc_spatial_spots": int(len(atc_all)),
        "progression_summary": sum_prog_df.to_dict(orient="records"),
        "spatial_gates": spatial_gates,
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH_S5.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    p1 = run_pillar1_hpa_protein_and_81celltypes()
    p2 = run_pillar2_spatial_visium()
    summary = {
        "status": "EXPLORATORY_STUDY5A_SPATIAL_AND_PROTEIN_SAFETY",
        "cost_usd": 0.0,
        "pillar1_hpa_ihc_sc81": p1,
        "pillar2_gse250521_visium": p2,
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    (OUT_DIR / "EXPLORATORY_study5a_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[DONE] Study #5A finished cleanly in {summary['elapsed_seconds']}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
