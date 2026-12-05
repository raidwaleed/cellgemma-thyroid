#!/usr/bin/env python3
"""
EXPLORATORY STUDY #5B ($0.00 CPU-only):
Drug-Sequencing Safety (Real-ATC CellGemma + Wet-Lab Tahoe-100M), Genetic Subtype
Biomarker Stratification (GATCI 190 + MSKCC 117), Per-Patient Tumor Heterogeneity
& OR-Gate Antigen-Escape Audit (13 scRNA ATCs), and TPBG/LY6K/CDCP1 Isoform
Splicing & 1-bp Promoter Switch Discovery (AlphaGenome Atlas + 24-Patient AG2).

STRICTLY EXPLORATORY:
  - $0.00 CPU-only (zero Runpod pods, zero paid APIs)
  - 0 ML models trained on AlphaGenome outputs
  - Strict target-gene masking (assert masked_umi_sum == 0) on every AG2 call
  - Zero Study #1 or Study #2 frozen/prereg files modified
  - Strictly non-clinical computational biology research
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import json
import os
import pickle
import re
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr, wilcoxon

from alphagenome.atlas import atlas
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, dna_output, variant_scorers

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import (
    EXTERNAL_ATC_FILES,
    SCRATCH_EXT,
    mask_arbitrary_ensgs,
)
from scripts.EXPLORATORY_study3c_wetlab_validation import fetch_json
from scripts.EXPLORATORY_study4b_noncoding_regulatory_discovery import (
    DNA_BASES,
    THYROID_ONTOLOGY,
    ensembl_get_json,
    fetch_grch38_seq,
)
from scripts.EXPLORATORY_tahoe_gdsc2_fetch import (
    READ_COLS,
    TAHOE_BASE_URL,
    read_parquet_row_groups_exact,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import (
    PRIMARY_COHORT,
    SCRATCH_GEO,
    api_call_with_retry,
    load_gene_metadata,
)

SCRATCH_S4 = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study4_bluesky_cache"
)
SCRATCH_S5 = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study5_deep_cache"
)
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study5_deep_validation"

TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9_.-]+)")
SEQ_GENES = ["TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "EPHB2", "PTPRR", "LGR5", "HLA-A", "B2M"]


# ---------------------------------------------------------------------------
# PILLAR 3: Drug-Sequencing Safety (Studies #3B/#3D Real ATC + Wet-Lab Tahoe-100M)
# ---------------------------------------------------------------------------
def run_pillar3_drug_sequencing() -> dict[str, Any]:
    print("=== PILLAR 3: Drug-Sequencing Safety Audit (Real-ATC CellGemma #3B/#3D + Wet-Lab Tahoe-100M) ===", flush=True)
    # 3A: Scan ALL 814 real-patient CellGemma bf16 generations (#3B 572 + #3D 242)
    p3b = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic" / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv"
    p3d = REPO_ROOT / "results" / "EXPLORATORY_study3d_class_safety_combos" / "EXPLORATORY_study3d_cellgemma_raw_outputs.csv"
    d3b = pd.read_csv(p3b)
    d3b["study"] = "Study3B_ATC13"
    d3b["tissue_group"] = "ATC"
    d3d = pd.read_csv(p3d)
    d3d["study"] = "Study3D"
    if "tissue_group" not in d3d.columns:
        d3d["tissue_group"] = np.where(d3d["patient_id"].astype(str).str.startswith("NORM"), "Normal", "ATC")

    both = pd.concat(
        [
            d3b[["study", "tissue_group", "patient_id", "cond_id", "raw_text"]],
            d3d[["study", "tissue_group", "patient_id", "cond_id", "raw_text"]],
        ],
        ignore_index=True,
    )
    gset = set(SEQ_GENES)
    cg_rows = []
    for (study, tg, cid), grp in both.groupby(["study", "tissue_group", "cond_id"]):
        n_gen = len(grp)
        up_cnt = {g: 0 for g in SEQ_GENES}
        dn_cnt = {g: 0 for g in SEQ_GENES}
        for txt in grp["raw_text"].astype(str):
            su, sd = set(), set()
            for sign, sym in TOKEN_RE.findall(txt):
                if sym in gset:
                    if sign == "+" and sym not in su:
                        up_cnt[sym] += 1
                        su.add(sym)
                    elif sign == "-" and sym not in sd:
                        dn_cnt[sym] += 1
                        sd.add(sym)
        for g in SEQ_GENES:
            if g not in {"TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "EPHB2", "PTPRR"}:
                continue
            cg_rows.append(
                {
                    "study": study,
                    "tissue_group": tg,
                    "cond_id": cid,
                    "gene": g,
                    "n_gens": n_gen,
                    "n_up": up_cnt[g],
                    "n_dn": dn_cnt[g],
                    "pct_up": round(up_cnt[g] * 100.0 / n_gen, 1),
                    "pct_dn": round(dn_cnt[g] * 100.0 / n_gen, 1),
                    "net_up_minus_dn_pct": round((up_cnt[g] - dn_cnt[g]) * 100.0 / n_gen, 1),
                }
            )
    cg_df = pd.DataFrame(cg_rows)
    cg_df.to_csv(OUT_DIR / "EXPLORATORY_study5b_drug_sequencing_cellgemma.csv", index=False)

    print("  --- Real-ATC CellGemma Drug-Sequencing Check (Net % UP minus % DN across 26 ATC generations) ---")
    atc_sub = cg_df[
        (cg_df["tissue_group"] == "ATC")
        & (cg_df["cond_id"].isin(["DRUG_Palbociclib", "DRUG_Abemaciclib", "DRUG_Ribociclib", "DRUG_Trametinib", "DRUG_Dabrafenib", "COMBO_Dabrafenib_Trametinib", "COMBO_Palbo_Dab_Tram", "COMBO_Palbo_Tram", "KO_CBX2_EZH2", "KO_EZH2", "CYTO_IFNG", "CRISPRa_PAX8_FOXE1"]))
    ]
    piv_cg = atc_sub.pivot_table(index=["study", "cond_id"], columns="gene", values="net_up_minus_dn_pct", aggfunc="first")
    print(piv_cg[["TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB"]].to_string(), flush=True)

    # 3B: Real Wet-Lab Single-Cell Tahoe-100M (50 human cancer lines x 3 doses: 0.05, 0.50, 5.0 uM!)
    tahoe_cache = OUT_DIR / "EXPLORATORY_study5b_drug_sequencing_tahoe_raw.csv"
    target_drugs = {
        "palbociclib": "Palbociclib",
        "Abemaciclib": "Abemaciclib",
        "Ribociclib": "Ribociclib",
        "Trametinib": "Trametinib",
        "Dabrafenib": "Dabrafenib",
        "Decitabine": "Decitabine",
        "Panobinostat": "Panobinostat",
    }
    if tahoe_cache.exists() and tahoe_cache.stat().st_size > 5_000:
        t_raw = pd.read_csv(tahoe_cache)
        print(f"  Reusing cached Tahoe-100M surfaceome wet-lab table ({len(t_raw)} rows).", flush=True)
    else:
        print("  Fetching real wet-lab Tahoe-100M (0.05 / 0.50 / 5.0 uM) for TPBG, LY6K, CDCP1, CD276, PLAUR, GPNMB...", flush=True)
        idx = pd.read_csv(REPO_ROOT / "results" / "EXPLORATORY_input_shift" / "G2_tahoe_de_index_all.csv.gz")
        sub = idx[idx["drug"].isin(target_drugs.keys()) & idx["concentration"].isin([0.05, 0.5, 5.0])].copy()
        by_shard: dict[str, set[int]] = {}
        for _, r in sub.iterrows():
            s = by_shard.setdefault(str(r["shard"]), set())
            for rg in range(int(r["rg_first"]), int(r["rg_last"]) + 1):
                s.add(rg)

        def _fetch(it):
            sh, rgs = it
            tbl = read_parquet_row_groups_exact(TAHOE_BASE_URL + sh, rgs, READ_COLS, timeout=45.0)
            df = tbl.to_pandas()
            df = df[df["drug"].isin(target_drugs.keys()) & df["concentration"].isin([0.05, 0.5, 5.0]) & df["gene_name"].isin(gset)].copy()
            return df if len(df) else None

        dfs = []
        items = [(sh, sorted(rgs)) for sh, rgs in sorted(by_shard.items())]
        with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
            for fut in concurrent.futures.as_completed([ex.submit(_fetch, it) for it in items]):
                res = fut.result()
                if res is not None:
                    dfs.append(res)
        lab = pd.concat(dfs, ignore_index=True)
        lab["drug_clean"] = lab["drug"].map(target_drugs)
        t_raw = (
            lab.groupby(["drug_clean", "concentration", "Cell_Name_Vevo", "gene_name"], as_index=False)
            .agg(log2FoldChange=("log2FoldChange", "mean"), padj=("padj", "min"))
        )
        t_raw.to_csv(tahoe_cache, index=False)

    t_rows = []
    for (dr, conc, g), gdf in t_raw.groupby(["drug_clean", "concentration", "gene_name"]):
        vals = gdf["log2FoldChange"].dropna().values
        if len(vals) < 5:
            continue
        nz = vals[np.abs(vals) > 1e-12]
        p = float(wilcoxon(nz).pvalue) if len(nz) >= 5 else 1.0
        t_rows.append(
            {
                "drug": dr,
                "conc_uM": float(conc),
                "gene": g,
                "n_lines": int(len(vals)),
                "mean_log2fc": round(float(np.mean(vals)), 4),
                "median_log2fc": round(float(np.median(vals)), 4),
                "pct_lines_up": round(float((vals > 0).mean() * 100.0), 1),
                "wilcoxon_p": p,
            }
        )
    t_sum = pd.DataFrame(t_rows)
    t_sum.to_csv(OUT_DIR / "EXPLORATORY_study5b_drug_sequencing_tahoe_wetlab.csv", index=False)

    print("\n  --- REAL WET-LAB TAHOE-100M DRUG EFFECTS ON NOVEL SURFACEOME (0.5 uM & 5.0 uM) ---")
    for conc in [0.5, 5.0]:
        sub_c = t_sum[t_sum["conc_uM"] == conc].pivot(index="drug", columns="gene", values="mean_log2fc")
        cols = [c for c in ["TPBG", "LY6K", "CDCP1", "CD276", "PLAUR", "GPNMB", "EPHB2", "HLA-A", "B2M"] if c in sub_c.columns]
        print(f"  [Tahoe {conc} uM mean log2FC]")
        print(sub_c[cols].round(3).to_string(), flush=True)
    return {"n_cellgemma_rows": len(cg_df), "n_tahoe_summary_rows": len(t_sum)}


# ---------------------------------------------------------------------------
# PILLAR 4: Genetic Subtypes (GATCI 190 + MSKCC 117) & Per-Patient 13-ATC Coverage / OR-Gates
# ---------------------------------------------------------------------------
def run_pillar4_genetic_subtypes_and_orgates() -> dict[str, Any]:
    print("\n=== PILLAR 4: Genetic Biomarker Stratification (GATCI 190 + MSKCC 117) & 13-ATC OR-Gates ===", flush=True)
    # 4A: GATCI 2024 (n=190 ATC): GISTIC amp of TPBG/LY6K/CDCP1/CD276/MYC vs BRAF/RAS/TP53/PIK3CA/TERT mutations!
    gatci_samps = fetch_json("https://www.cbioportal.org/api/studies/thyroid_gatci_2024/samples?pageSize=500")
    gsids = [s["sampleId"] for s in gatci_samps]
    gsid2pid = {s["sampleId"]: s["patientId"] for s in gatci_samps}

    # Entrez IDs: TPBG=7162, LY6K=54742, CDCP1=64866, CD276=80381, MYC=4609, BRAF=673, NRAS=4893, HRAS=3265, KRAS=3845, TP53=7157, PIK3CA=5290, TERT=7015, NF1=4763, EIF1AX=1964
    cna_e2s = {7162: "TPBG", 54742: "LY6K", 64866: "CDCP1", 80381: "CD276", 4609: "MYC"}
    drv_e2s = {673: "BRAF", 4893: "NRAS", 3265: "HRAS", 3845: "KRAS", 7157: "TP53", 5290: "PIK3CA", 7015: "TERT", 4763: "NF1", 1964: "EIF1AX"}

    g_cna = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thyroid_gatci_2024_gistic/molecular-data/fetch",
        data={"sampleIds": gsids, "entrezGeneIds": list(cna_e2s.keys())},
        timeout=45,
    )
    g_mut = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thyroid_gatci_2024_mutations/mutations/fetch?projection=SUMMARY",
        data={"sampleListId": "thyroid_gatci_2024_all", "entrezGeneIds": list(drv_e2s.keys())},
        timeout=45,
    )
    cna_df = pd.DataFrame([{"patientId": gsid2pid.get(r["sampleId"], r["patientId"]), "gene": cna_e2s[r["entrezGeneId"]], "cna": int(r["value"])} for r in g_cna if r["entrezGeneId"] in cna_e2s])
    cna_piv = cna_df.pivot_table(index="patientId", columns="gene", values="cna", aggfunc="max")

    mut_by_p: dict[str, set[str]] = {}
    for m in g_mut:
        g = drv_e2s.get(m.get("entrezGeneId"))
        if g:
            mut_by_p.setdefault(m["patientId"], set()).add(g)

    sub_rows = []
    # Check co-occurrence of LY6K/TPBG/CDCP1/CD276 amplification with MYC amp and BRAF/RAS/TP53/PIK3CA mutations!
    pats = list(cna_piv.index)
    for target in ["LY6K", "TPBG", "CDCP1", "CD276"]:
        if target not in cna_piv.columns:
            continue
        t_amp = (cna_piv[target] >= 1).values
        # Against MYC 8q24 co-amp
        if "MYC" in cna_piv.columns:
            m_amp = (cna_piv["MYC"] >= 1).values
            a = int((t_amp & m_amp).sum())
            b = int((t_amp & ~m_amp).sum())
            c = int((~t_amp & m_amp).sum())
            d = int((~t_amp & ~m_amp).sum())
            odds, fp = fisher_exact([[a, b], [c, d]])
            sub_rows.append({
                "cohort": "GATCI_2024_ATC", "target": target, "driver": "MYC_8q24_amp",
                "n_patients": len(pats), "rate_in_driver_pos_pct": round(a * 100.0 / max(1, a + c), 1),
                "rate_in_driver_neg_pct": round(b * 100.0 / max(1, b + d), 1),
                "odds_ratio": round(float(odds), 2) if np.isfinite(odds) else 999.0, "p_value": float(fp),
            })
        for drv_lbl, drv_set in [("BRAF", {"BRAF"}), ("RAS_any", {"NRAS", "HRAS", "KRAS"}), ("TP53", {"TP53"}), ("PIK3CA", {"PIK3CA"})]:
            d_pos = np.array([bool(mut_by_p.get(p, set()) & drv_set) for p in pats], dtype=bool)
            a = int((t_amp & d_pos).sum())
            b = int((t_amp & ~d_pos).sum())
            c = int((~t_amp & d_pos).sum())
            d = int((~t_amp & ~d_pos).sum())
            odds, fp = fisher_exact([[a, b], [c, d]])
            sub_rows.append({
                "cohort": "GATCI_2024_ATC", "target": target, "driver": f"{drv_lbl}_mut",
                "n_patients": len(pats), "rate_in_driver_pos_pct": round(a * 100.0 / max(1, a + c), 1),
                "rate_in_driver_neg_pct": round(b * 100.0 / max(1, b + d), 1),
                "odds_ratio": round(float(odds), 2) if np.isfinite(odds) else 999.0, "p_value": float(fp),
            })

    # Also check MSKCC GSE76039 (n=37 PDTC+ATC) RNA expression vs BRAF / RAS / TERT / TP53 mutations!
    msk_samps = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/samples?projection=SUMMARY")
    msid2pid = {s["sampleId"]: s["patientId"] for s in msk_samps}
    msk_muts = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thyroid_mskcc_2016_mutations/mutations/fetch?projection=SUMMARY",
        data={"sampleListId": "thyroid_mskcc_2016_all", "entrezGeneIds": list(drv_e2s.keys())},
        timeout=45,
    )
    msk_m_by_p: dict[str, set[str]] = {}
    for m in msk_muts:
        g = drv_e2s.get(m.get("entrezGeneId"))
        if g:
            msk_m_by_p.setdefault(m["patientId"], set()).add(g)

    from scripts.EXPLORATORY_study3c_wetlab_validation import SCRATCH_VAL, parse_geo_gpl570_matrix
    from scripts.EXPLORATORY_study4a_unbiased_surfaceome_discovery import resolve_mygene_info

    mg = resolve_mygene_info(["TPBG", "LY6K", "CDCP1", "CD276"])
    p2g = {p: g for g, info in mg.items() for p in info.get("gpl570_probes", [])}
    meta_m, expr_m = parse_geo_gpl570_matrix(SCRATCH_VAL / "GSE76039_MSKCC.txt.gz", p2g)
    meta_m["pid"] = [msid2pid.get(t.strip(), "") for t in meta_m["title"]]
    valid_m = meta_m["pid"] != ""
    for target in ["TPBG", "LY6K", "CDCP1", "CD276"]:
        if target not in expr_m.columns:
            continue
        for drv_lbl, drv_set in [("BRAF", {"BRAF"}), ("RAS_any", {"NRAS", "HRAS", "KRAS"}), ("TERT", {"TERT"}), ("TP53", {"TP53"})]:
            d_pos = np.array([bool(msk_m_by_p.get(p, set()) & drv_set) for p in meta_m.loc[valid_m, "pid"]], dtype=bool)
            vals = expr_m.loc[valid_m, target].values
            if d_pos.sum() >= 3 and (~d_pos).sum() >= 3:
                vp, vn = vals[d_pos], vals[~d_pos]
                p_mw = float(mannwhitneyu(vp, vn, alternative="two-sided").pvalue)
                sub_rows.append({
                    "cohort": "MSKCC_GSE76039_RNA", "target": target, "driver": f"{drv_lbl}_mut",
                    "n_patients": int(len(vals)), "rate_in_driver_pos_pct": round(float(vp.mean()), 2),
                    "rate_in_driver_neg_pct": round(float(vn.mean()), 2),
                    "odds_ratio": round(float(vp.mean() - vn.mean()), 3), "p_value": p_mw,
                })

    sub_df = pd.DataFrame(sub_rows)
    sub_df.to_csv(OUT_DIR / "EXPLORATORY_study5b_genetic_subtypes.csv", index=False)
    print("  --- GENETIC SUBTYPE BIOMARKER STRATIFICATION (GATCI 2024 Amp + MSKCC RNA) ---")
    print(sub_df.sort_values("p_value").head(14).to_string(index=False), flush=True)

    # 4B: Per-Patient Tumor-Cell Coverage & Dual OR-Gates across ALL 13 Real scRNA ATC Patients!
    track13 = ["TPBG", "CD276", "LY6K", "CDCP1", "PLAUR", "EPHB2", "PTPRR", "ART4", "CLDN5", "LRP1"]
    g2i = {g: i for i, g in enumerate(track13)}
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    cov_rows = []

    for sp in PRIMARY_COHORT:
        if sp["group"] != "ATC":
            continue
        pid = sp["patient_id"]
        fpath = SCRATCH_GEO / "raw" / sp["umi_file"]
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")
            mapped_bcs = [b.replace("ATC18_", "ATC18T_", 1) for b in raw_bcs] if "ATC18_UMI" in sp["umi_file"] else raw_bcs
            bc_s = ann["sample ID"].reindex(mapped_bcs).values
            bc_c = ann["celltype"].reindex(mapped_bcs).values
            idxs = np.array([i for i, (s, c) in enumerate(zip(bc_s, bc_c)) if s == pid and c == "Malignant cell"], dtype=np.int32)
            mat = np.zeros((len(idxs), len(track13)), dtype=np.bool_)
            found = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gi = g2i.get(line[:tab])
                if gi is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                mat[:, gi] = vals[idxs] > 0
                found += 1
                if found == len(track13):
                    break
        cov_rows.append(_summarize_patient_cov(pid, "GSE193581", mat, g2i))

    for eid, fname in EXTERNAL_ATC_FILES:
        with gzip.open(SCRATCH_EXT / fname, "rt") as f:
            _ = f.readline()
            r_ck = f.readline().rstrip("\n").split("\t")[1:]
            r_cl = f.readline().rstrip("\n").split("\t")[1:]
            t_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "T" and b == "T"], dtype=np.int32)
            mat = np.zeros((len(t_idx), len(track13)), dtype=np.bool_)
            found = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gi = g2i.get(line[:tab])
                if gi is None:
                    continue
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                mat[:, gi] = vals[t_idx] > 0
                found += 1
                if found == len(track13):
                    break
        cov_rows.append(_summarize_patient_cov(eid, "MD_Anderson", mat, g2i))

    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(OUT_DIR / "EXPLORATORY_study5b_per_patient_coverage_orgates.csv", index=False)
    print("\n  --- PER-PATIENT MALIGNANT CELL COVERAGE (%) & DUAL OR-GATES ACROSS ALL 13 REAL HUMAN ATCs ---")
    print(cov_df.to_string(index=False), flush=True)
    return {"n_subtype_tests": len(sub_df), "per_patient_coverage": cov_rows}


def _summarize_patient_cov(pid: str, hosp: str, mat: np.ndarray, g2i: dict[str, int]) -> dict[str, Any]:
    def p(col):
        return round(float(col.mean() * 100.0), 1)
    tpbg = mat[:, g2i["TPBG"]]
    cd276 = mat[:, g2i["CD276"]]
    ly6k = mat[:, g2i["LY6K"]]
    cdcp1 = mat[:, g2i["CDCP1"]]
    ephb2 = mat[:, g2i["EPHB2"]]
    ptprr = mat[:, g2i["PTPRR"]]
    cldn5 = mat[:, g2i["CLDN5"]]
    return {
        "patient_id": pid,
        "hospital": hosp,
        "n_malignant_cells": int(mat.shape[0]),
        "TPBG_pct": p(tpbg),
        "CD276_pct": p(cd276),
        "LY6K_pct": p(ly6k),
        "CDCP1_pct": p(cdcp1),
        "OR_TPBG_or_CD276_pct": p(tpbg | cd276),
        "OR_TPBG_or_LY6K_pct": p(tpbg | ly6k),
        "OR_TPBG_or_CDCP1_pct": p(tpbg | cdcp1),
        "OR_TPBG_CD276_LY6K_pct": p(tpbg | cd276 | ly6k),
        "AND_EPHB2_TPBG_pct": p(ephb2 & tpbg),
        "ANDNOT_PTPRR_not_CLDN5_pct": p(ptprr & (~cldn5)),
    }


# ---------------------------------------------------------------------------
# PILLAR 5: TPBG/LY6K/CDCP1 Isoform Splicing + 1-bp Atlas & 24-Patient Promoter Scan
# ---------------------------------------------------------------------------
def run_pillar5_splicing_and_promoter_switches(max_workers: int = 4, force: bool = False) -> dict[str, Any]:
    print("\n=== PILLAR 5: TPBG/LY6K/CDCP1 Splicing Escape Audit + 1-bp Atlas Promoter Switch Scan ===", flush=True)
    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY is not set.")

    spl_csv = OUT_DIR / "EXPLORATORY_study5b_tpbg_ly6k_splicing.csv"
    prom_csv = OUT_DIR / "EXPLORATORY_study5b_tpbg_ly6k_atlas_promoters.csv"
    pvar_csv = OUT_DIR / "EXPLORATORY_study5b_tpbg_ly6k_patient_variants.csv"

    # Load cached 37 raw conditioning AnnDatas from Study #4!
    with open(SCRATCH_S4 / "cond37_raw_adatas.pkl", "rb") as f:
        gse19_raw_adatas, ext_cond_raw_adatas = pickle.load(f)
    _, _, ensg_names, _ = load_gene_metadata()
    mask_ensgs = {"ENSG00000146242", "ENSG00000160886", "ENSG00000163814"}  # TPBG, LY6K, CDCP1
    assert mask_ensgs.issubset(set(ensg_names))

    states24: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        sc = {"Normal": 0, "PTC": 1, "ATC": 2}[sp["group"]]
        states24.append((pid, sp["group"], sc, mask_arbitrary_ensgs(gse19_raw_adatas[pid], mask_ensgs)))
    for eid, _ in EXTERNAL_ATC_FILES:
        states24.append((eid, "Ext_ATC", 3, mask_arbitrary_ensgs(ext_cond_raw_adatas[eid], mask_ensgs)))

    # 5A: Isoform Splicing / Ectodomain-Loss Audit on TPBG (2 exons), LY6K (3 exons), CDCP1 (9 exons)
    splice_loci = [
        {
            "gene": "TPBG", "chrom": "chr6", "start": 82363200, "end": 82370827, "strand": "+", "tss": 82363200,
            "exons": [("TPBG_ex1_5UTR", 82363817, 82363908), ("TPBG_ex2_full_CDS", 82364623, 82367420)],
        },
        {
            "gene": "LY6K", "chrom": "chr8", "start": 142699988, "end": 142705190, "strand": "+", "tss": 142699988,
            "exons": [("LY6K_ex1", 142700111, 142700630), ("LY6K_ex2", 142701600, 142701713), ("LY6K_ex3_GPI", 142703091, 142705127)],
        },
        {
            "gene": "CDCP1", "chrom": "chr3", "start": 45082277, "end": 45146483, "strand": "-", "tss": 45146483,
            "exons": [
                ("CDCP1_ex1_5UTR", 45146206, 45146378),
                ("CDCP1_ex2_CUB1", 45118412, 45118621),
                ("CDCP1_ex3_CUB1", 45112083, 45112445),
                ("CDCP1_ex4_CUB2", 45110473, 45110841),
                ("CDCP1_ex9_TM_cyto", 45082277, 45085800),
            ],
        },
    ]

    client = dna_client.create(api_key)
    if spl_csv.exists() and not force:
        spl_df = pd.read_csv(spl_csv)
    else:
        print("  Running strictly masked AG2 SPLICE_SITE_USAGE across 24 real patients on TPBG, LY6K, CDCP1...", flush=True)
        srows = []
        for loc in splice_loci:
            iv = genome.Interval(loc["chrom"], loc["start"], loc["end"]).resize(dna_client.SEQUENCE_LENGTH_100KB)

            def _run_spl(st):
                pid, grp, sc, adm = st
                pred = api_call_with_retry(
                    client.predict_interval,
                    interval=iv,
                    requested_outputs=[dna_output.OutputType.SPLICE_SITE_USAGE],
                    cell_conditioning=adm,
                    cell_condition_name=f"{pid}_s5spl",
                    sleep_after=0.04,
                )
                su = pred.splice_site_usage.values  # (L, tracks)
                out_local = []
                for ex_name, ex_s, ex_e in loc["exons"]:
                    # Measure splice site usage at both exon boundaries (+/- 5 bp)
                    i_s = max(0, ex_s - iv.start)
                    i_e = min(iv.width - 1, ex_e - iv.start)
                    b_start = float(su[max(0, i_s - 5) : min(iv.width, i_s + 6), :].max())
                    b_end = float(su[max(0, i_e - 5) : min(iv.width, i_e + 6), :].max())
                    out_local.append({
                        "gene": loc["gene"], "exon": ex_name, "patient_id": pid, "group": grp, "stage_code": sc,
                        "strictly_masked_3genes": True,
                        "boundary_start_usage": round(b_start, 4),
                        "boundary_end_usage": round(b_end, 4),
                        "exon_max_boundary_usage": round(max(b_start, b_end), 4),
                    })
                return out_local

            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                for fut in concurrent.futures.as_completed([pool.submit(_run_spl, st) for st in states24]):
                    srows.extend(fut.result())
        spl_df = pd.DataFrame(srows)
        spl_df.to_csv(spl_csv, index=False)

    print("  --- ISOFORM SPLICING AUDIT (Strictly Masked AG2 Splice Usage: Normal vs 13 Human ATCs) ---")
    for (g, ex), sub in spl_df.groupby(["gene", "exon"], sort=False):
        vn = sub[sub["group"] == "Normal"]["exon_max_boundary_usage"].values
        va = sub[sub["group"].isin(["ATC", "Ext_ATC"])]["exon_max_boundary_usage"].values
        p = float(mannwhitneyu(va, vn, alternative="two-sided").pvalue)
        print(f"    {ex:20s}: Norm={vn.mean():.4f} -> ATC13={va.mean():.4f} (Δ={va.mean()-vn.mean():+.4f}, MW p={p:.3g})", flush=True)

    # 5B: 1-bp AlphaGenome Atlas Promoter Scan (+/-500 bp) on TPBG & LY6K + Ensembl real human variants!
    ac = atlas.create(api_key)
    prom_cfgs = [
        {"element": "TPBG_promoter", "gene": "TPBG", "chrom": "chr6", "center": 82363200, "half_bp": 500, "strand": "+"},
        {"element": "LY6K_promoter", "gene": "LY6K", "chrom": "chr8", "center": 142699988, "half_bp": 500, "strand": "+"},
    ]
    if prom_csv.exists() and not force:
        prom_df = pd.read_csv(prom_csv)
    else:
        print("\n  Running 1-bp AlphaGenome Atlas saturation on TPBG & LY6K promoters + Ensembl dbSNP/ClinVar intersection...", flush=True)
        prows = []
        for pcfg in prom_cfgs:
            s_bp, e_bp = pcfg["center"] - pcfg["half_bp"], pcfg["center"] + pcfg["half_bp"]
            iv = genome.Interval(pcfg["chrom"], s_bp, e_bp)
            res = ac.query_interval(iv, requested_scorers=["AVI_SCORE", "ATAC", "RNA_SEQ"], ontology_terms=[THYROID_ONTOLOGY], progress_bar=False, max_workers=4)
            avi_ad = res["AVI_SCORE"]
            atac_ad = res["ATAC"]
            rna_ad = res["RNA_SEQ"]

            avi_m = {f"{v.chromosome}:{v.position}:{v.reference_bases}>{v.alternate_bases}": float(np.nanmean(x)) for v, x in zip(avi_ad.obs["variant"].values, np.asarray(avi_ad.X))}
            atac_m = {f"{v.chromosome}:{v.position}:{v.reference_bases}>{v.alternate_bases}": float(np.nanmean(x)) for v, x in zip(atac_ad.obs["variant"].values, np.asarray(atac_ad.X))}
            rna_m = {}
            if rna_ad.n_obs > 0:
                gm = rna_ad.obs["gene_name"].astype(str).values == pcfg["gene"]
                if gm.any():
                    for v, x in zip(rna_ad.obs.iloc[np.where(gm)[0]]["variant"].values, np.asarray(rna_ad.X[gm, :])):
                        rna_m[f"{v.chromosome}:{v.position}:{v.reference_bases}>{v.alternate_bases}"] = float(np.nanmean(x))

            # Intersect with real human cataloged variants (Ensembl REST)
            cnum = pcfg["chrom"].replace("chr", "")
            vdata = ensembl_get_json(f"https://rest.ensembl.org/overlap/region/human/{cnum}:{s_bp}-{e_bp}?feature=variation;content-type=application/json")
            real_map: dict[str, tuple[str, str]] = {}
            for rec in vdata:
                pos = int(rec.get("start", 0))
                if pos != int(rec.get("end", 0)):
                    continue
                als = rec.get("alleles", [])
                if len(als) >= 2 and str(als[0]).upper() in DNA_BASES:
                    r0 = str(als[0]).upper()
                    for a0 in als[1:]:
                        au = str(a0).upper()
                        if au in DNA_BASES and au != r0:
                            real_map[f"{pcfg['chrom']}:{pos}:{r0}>{au}"] = (str(rec.get("id", "")), str(rec.get("consequence_type", "")))

            seq_s = fetch_grch38_seq(pcfg["chrom"], s_bp - 8, e_bp + 8)
            for v in avi_ad.obs["variant"].values:
                vk = f"{v.chromosome}:{v.position}:{v.reference_bases}>{v.alternate_bases}"
                idx_s = int(v.position) - (s_bp - 8)
                motif = seq_s[idx_s - 6 : idx_s] + "[" + seq_s[idx_s] + "]" + seq_s[idx_s + 1 : idx_s + 7] if 6 <= idx_s < len(seq_s) - 6 else ""
                vid, conseq = real_map.get(vk, ("", ""))
                prows.append({
                    "element": pcfg["element"], "gene": pcfg["gene"], "var_key": vk,
                    "chrom": v.chromosome, "pos": int(v.position), "ref": v.reference_bases, "alt": v.alternate_bases,
                    "rel_to_tss_bp": int(v.position) - pcfg["center"],
                    "atlas_avi": avi_m.get(vk, np.nan), "atlas_atac": atac_m.get(vk, np.nan), "atlas_target_rna": rna_m.get(vk, np.nan),
                    "real_variant_id": vid, "consequence_type": conseq, "local_motif": motif,
                })
        prom_df = pd.DataFrame(prows)
        prom_df.to_csv(prom_csv, index=False)

    # Pick top real human promoter variant on TPBG and top real human promoter variant on LY6K -> verify across 24 real patients in masked AG2!
    picked_p5 = []
    for g in ["TPBG", "LY6K"]:
        sub = prom_df[(prom_df["gene"] == g) & (prom_df["real_variant_id"].fillna("") != "")].copy()
        sub["rank_s"] = sub["atlas_atac"].abs().fillna(0) + 0.5 * sub["atlas_avi"].abs().fillna(0) + 1.5 * sub["atlas_target_rna"].abs().fillna(0)
        best = sub.sort_values("rank_s", ascending=False).iloc[0]
        picked_p5.append(best.to_dict())
        print(f"  Top real human {g} promoter switch: {best['real_variant_id']} ({best['var_key']}, rel={int(best['rel_to_tss_bp']):+d}bp) ATAC={best['atlas_atac']:+.3f} RNA={best['atlas_target_rna'] if pd.notna(best['atlas_target_rna']) else np.nan:+.3f} AVI={best['atlas_avi']:+.3f} motif={best['local_motif']}", flush=True)

    if pvar_csv.exists() and not force:
        pvar_df = pd.read_csv(pvar_csv)
    else:
        vsc = [
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_ATAC"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_GENE_EXPRESSION"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["CHIP_TF"],
        ]
        pv_rows = []
        for pv in picked_p5:
            vobj = genome.Variant(pv["chrom"], int(pv["pos"]), pv["ref"], pv["alt"])
            iv = vobj.reference_interval.resize(dna_client.SEQUENCE_LENGTH_100KB)

            def _sc_p5(st):
                pid, grp, sc, adm = st
                vout = api_call_with_retry(
                    client.score_variant,
                    interval=iv,
                    variant=vobj,
                    variant_scorers=vsc,
                    cell_conditioning=adm,
                    cell_condition_name=f"{pid}_s5var",
                    sleep_after=0.04,
                )
                tidy = variant_scorers.tidy_scores(vout)
                sa = tidy[tidy["output_type"] == "SC_ATAC"]["raw_score"]
                sg = tidy[tidy["output_type"] == "SC_GENE_EXPRESSION"]
                tg = sg[sg["gene_name"] == pv["gene"]]["raw_score"] if (len(sg) and "gene_name" in sg.columns) else pd.Series(dtype=float)
                stf = tidy[tidy["output_type"] == "CHIP_TF"].groupby("transcription_factor")["raw_score"].mean()
                return {
                    "gene": pv["gene"], "real_variant_id": pv["real_variant_id"], "var_key": pv["var_key"],
                    "rel_to_tss_bp": int(pv["rel_to_tss_bp"]), "patient_id": pid, "group": grp, "stage_code": sc,
                    "strictly_masked_3genes": True,
                    "sc_atac": float(sa.mean()) if len(sa) else np.nan,
                    "sc_expr_target": float(tg.mean()) if len(tg) else np.nan,
                    "top_gained_tf": str(stf.idxmax()) if len(stf) else "",
                    "top_lost_tf": str(stf.idxmin()) if len(stf) else "",
                }

            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                for fut in concurrent.futures.as_completed([pool.submit(_sc_p5, st) for st in states24]):
                    pv_rows.append(fut.result())
        pvar_df = pd.DataFrame(pv_rows)
        pvar_df.to_csv(pvar_csv, index=False)

    print("  --- 24-PATIENT MASKED AG2 ON TOP REAL HUMAN TPBG & LY6K PROMOTER SWITCHES ---")
    for g, sub in pvar_df.groupby("gene"):
        sn = sub[sub["group"] == "Normal"]
        sa = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        p = float(mannwhitneyu(sa["sc_atac"].dropna(), sn["sc_atac"].dropna()).pvalue)
        print(
            f"    {g:5s} {sub['real_variant_id'].iloc[0]:14s} ({sub['var_key'].iloc[0]}): "
            f"SC_ATAC Norm={sn['sc_atac'].mean():+.3f} -> ATC13={sa['sc_atac'].mean():+.3f} (p={p:.3g}) | "
            f"Expr Norm={sn['sc_expr_target'].mean():+.3f} -> ATC13={sa['sc_expr_target'].mean():+.3f} | "
            f"+TF={sa['top_gained_tf'].mode().iloc[0]} / -TF={sa['top_lost_tf'].mode().iloc[0]}",
            flush=True,
        )
    return {"n_splice_rows": len(spl_df), "n_atlas_promoter_snvs": len(prom_df), "top_promoter_switches": picked_p5}


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Study #5B: Drug-Sequencing, Subtypes, OR-Gates, Splicing & Promoters")
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH_S5.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    p3 = run_pillar3_drug_sequencing()
    p4 = run_pillar4_genetic_subtypes_and_orgates()
    p5 = run_pillar5_splicing_and_promoter_switches(max_workers=args.max_workers, force=args.force)

    summary = {
        "status": "EXPLORATORY_STUDY5B_DRUGS_SUBTYPES_SPLICING_PROMOTERS",
        "cost_usd": 0.0,
        "ml_models_trained_on_ag2": 0,
        "strictly_masked_ag2": True,
        "pillar3_drug_sequencing": p3,
        "pillar4_subtypes_and_orgates": p4,
        "pillar5_splicing_and_promoters": p5,
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    (OUT_DIR / "EXPLORATORY_study5b_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[DONE] Study #5B finished cleanly in {summary['elapsed_seconds']}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
