#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3C — MODULE 2 ($0.00 CPU-only):
Independent Real Wet-Lab & Multi-Hospital Clinical Validation of Study #3A & #3B:

  Pillar 1 (Real Wet-Lab Single-Cell RNA-seq — Tahoe-100M, ~45-50 Cancer Lines):
    Direct lab measurement of ALL 3 FDA CDK4/6 inhibitors (Palbociclib,
    Abemaciclib, Ribociclib) + Trametinib, Dabrafenib, Decitabine, Panobinostat
    on MHC-I (HLA-A/B/C/B2M/TAP1), Immune Checkpoints (IDO1/CD274/PDCD1LG2/CD47),
    Surfaceome (GPNMB/CD276/PLAUR), and Cell Cycle (MKI67/TOP2A/CDK1).
  Pillar 2 (Real Human Bisulfite DNA Methylation + RNA-seq + Survival — TCGA-THCA, n~500):
    Illumina 450K methylation beta values vs RNA-seq across ~500 real human
    thyroid tumors (testing Study #3A's PAX8/TDS methylation vs unmethylated
    B2M/CD276/PLAUR + clinical DFS/OS survival!).
  Pillar 3 (3 Additional Independent Human ATC Hospital Cohorts — Total 5 Hospitals!):
    - GSE33630 (Brussels: 45 Normal, 49 PTC, 11 ATC = 105 biopsies)
    - GSE65144 (Mayo Clinic: 13 Normal, 12 ATC = 25 biopsies)
    - GSE76039 + cBioPortal thyroid_mskcc_2016 (MSKCC: 17 PDTC, 20 ATC = 37
      lethal tumors WITH real overall survival & TERT mutation status!)
"""

from __future__ import annotations

import gzip
import json
import pathlib
import sys
import time
import urllib.parse
import urllib.request
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import chi2, mannwhitneyu, spearmanr, wilcoxon

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_tahoe_gdsc2_fetch import (
    READ_COLS,
    TAHOE_BASE_URL,
    read_parquet_row_groups_exact,
)

SCRATCH_VAL = (
    pathlib.Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox")
    / "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707"
    / "scratch"
    / "study3c_wetlab_cache"
)
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3c_reviewer_proofing"

TAHOE_GENES = [
    "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "IRF1",
    "IDO1", "CD274", "PDCD1LG2", "CD47", "LGALS9",
    "GPNMB", "CD276", "PLAUR", "CD44", "MKI67", "TOP2A", "CDK1", "CDKN1A",
]

CLIN_GENES_ENTREZ: dict[str, int] = {
    "PAX8": 7849, "FOXE1": 2304, "NKX2-1": 7080, "SLC5A5": 6528,
    "TG": 7038, "TPO": 7173, "TSHR": 7253,
    "B2M": 567, "HLA-A": 3105, "HLA-B": 3106, "HLA-C": 3107,
    "CD276": 80381, "PLAUR": 5329, "GPNMB": 10457, "ICAM1": 3383,
    "CD44": 960, "EGFR": 1956, "TNFRSF12A": 51330, "DLL3": 10683,
    "EZH2": 2146, "CBX2": 84733, "DNMT1": 1786, "TERT": 7015,
}
TDS7 = ["PAX8", "FOXE1", "NKX2-1", "SLC5A5", "TG", "TPO", "TSHR"]


def fetch_json(url: str, data: dict | None = None, timeout: int = 30) -> Any:
    hdrs = {"User-Agent": "Mozilla/5.0"}
    raw = None
    method = "GET"
    if data is not None:
        raw = json.dumps(data).encode("utf-8")
        hdrs["Content-Type"] = "application/json"
        method = "POST"
    req = urllib.request.Request(url, data=raw, method=method, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def download_cached(url: str, dst: pathlib.Path) -> pathlib.Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 100_000:
        return dst
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=90) as r, open(dst, "wb") as f:
        while True:
            ch = r.read(1 << 18)
            if not ch:
                break
            f.write(ch)
    return dst


def logrank_test(times: np.ndarray, events: np.ndarray, group_high: np.ndarray) -> tuple[float, float, float, float]:
    """Exact Mantel-Haenszel two-group log-rank test (returns stat, p, med_high, med_low)."""
    ok = np.isfinite(times) & np.isfinite(events) & (times >= 0)
    t, e, g = times[ok], events[ok].astype(int), group_high[ok].astype(bool)
    uniq_t = np.sort(np.unique(t[e == 1]))
    o1, e1, v1 = 0.0, 0.0, 0.0
    for ut in uniq_t:
        at_risk = t >= ut
        n_all = float(at_risk.sum())
        if n_all <= 1:
            continue
        n1 = float((at_risk & g).sum())
        d_all = float(((t == ut) & (e == 1)).sum())
        d1 = float(((t == ut) & (e == 1) & g).sum())
        exp1 = d_all * (n1 / n_all)
        var1 = d_all * (n1 / n_all) * (1.0 - n1 / n_all) * ((n_all - d_all) / max(n_all - 1.0, 1.0))
        o1 += d1
        e1 += exp1
        v1 += var1
    stat = ((o1 - e1) ** 2) / v1 if v1 > 1e-12 else 0.0
    p = float(chi2.sf(stat, df=1)) if v1 > 1e-12 else 1.0
    # Direction via observed - expected deaths in High group (>0 means High has WORSE survival)
    return float(stat), p, float(o1 - e1), float(np.median(t[g]) if g.any() else np.nan)


# =============================================================================
# PILLAR 1: REAL MEASURED WET-LAB TAHOE-100M (ALL 3 FDA CDK4/6i + BENCHMARKS)
# =============================================================================
def run_pillar1_tahoe_wetlab() -> dict[str, Any]:
    print("\n=== PILLAR 1: Real Wet-Lab Single-Cell Tahoe-100M (Palbo/Abema/Ribo + Benchmarks) ===", flush=True)
    idx = pd.read_csv(REPO_ROOT / "results" / "EXPLORATORY_input_shift" / "G2_tahoe_de_index_all.csv.gz")
    target_drugs = {
        "palbociclib": "Palbociclib",
        "Abemaciclib": "Abemaciclib",
        "Ribociclib": "Ribociclib",
        "Trametinib": "Trametinib",
        "Dabrafenib": "Dabrafenib",
        "Decitabine": "Decitabine",
        "Panobinostat": "Panobinostat",
    }
    raw_cache = OUT_DIR / "EXPLORATORY_study3c_tahoe_wetlab_cdk46_raw.csv"
    if raw_cache.exists() and raw_cache.stat().st_size > 10_000:
        lab_agg = pd.read_csv(raw_cache)
        print(f"  Loaded cached {len(lab_agg)} Tahoe-100M 5.0 uM lab rows from {raw_cache.name}", flush=True)
    else:
        sub = idx[idx["drug"].isin(target_drugs.keys()) & (idx["concentration"] == 5.0)].copy()
        print(f"  Matched {len(sub)} Tahoe-100M 5.0 uM lab (drug x cell_line) profiles across {sub['shard'].nunique()} shard(s)", flush=True)

        by_shard: dict[str, set[int]] = {}
        for _, r in sub.iterrows():
            s = by_shard.setdefault(str(r["shard"]), set())
            for rg in range(int(r["rg_first"]), int(r["rg_last"]) + 1):
                s.add(rg)

        gene_set = set(TAHOE_GENES)
        import concurrent.futures

        def _fetch_shard(item: tuple[str, list[int]]) -> pd.DataFrame | None:
            shard, rgs = item
            tbl = read_parquet_row_groups_exact(TAHOE_BASE_URL + shard, rgs, READ_COLS, timeout=45.0)
            df = tbl.to_pandas()
            df = df[df["drug"].isin(target_drugs.keys()) & (df["concentration"] == 5.0) & df["gene_name"].isin(gene_set)].copy()
            return df if len(df) else None

        kept_dfs = []
        items = [(sh, sorted(rgs)) for sh, rgs in sorted(by_shard.items())]
        with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
            futs = [ex.submit(_fetch_shard, it) for it in items]
            for fi, fut in enumerate(concurrent.futures.as_completed(futs), 1):
                res = fut.result()
                if res is not None:
                    kept_dfs.append(res)
                if fi % 40 == 0 or fi == len(items):
                    print(f"    Fetched {fi}/{len(items)} shards...", flush=True)

        lab_df = pd.concat(kept_dfs, ignore_index=True)
        lab_df["drug_clean"] = lab_df["drug"].map(target_drugs)
        lab_agg = (
            lab_df.groupby(["drug_clean", "concentration", "Cell_Name_Vevo", "gene_name"], as_index=False)
            .agg(log2FoldChange=("log2FoldChange", "mean"), padj=("padj", "min"))
        )
        lab_agg.to_csv(raw_cache, index=False)

    sum_rows = []
    for (drug, conc), gdf in lab_agg.groupby(["drug_clean", "concentration"]):
        for gene in TAHOE_GENES:
            gg = gdf[gdf["gene_name"] == gene].dropna(subset=["log2FoldChange"])
            vals = gg["log2FoldChange"].values
            if len(vals) < 5:
                continue
            padjs = gg["padj"].fillna(1.0).values
            nz = vals[np.abs(vals) > 1e-12]
            p = float(wilcoxon(nz).pvalue) if len(nz) >= 5 else 1.0
            sum_rows.append({
                "drug": drug, "conc_uM": float(conc), "gene": gene,
                "n_lines": int(len(vals)),
                "mean_log2fc": round(float(np.mean(vals)), 4),
                "median_log2fc": round(float(np.median(vals)), 4),
                "pct_lines_pos": round(float(np.mean(vals > 0) * 100.0), 1),
                "pct_sig_up": round(float(np.mean((vals > 0) & (padjs < 0.05)) * 100.0), 1),
                "pct_sig_dn": round(float(np.mean((vals < 0) & (padjs < 0.05)) * 100.0), 1),
                "wilcoxon_p": p,
            })
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_tahoe_wetlab_cdk46_summary.csv", index=False)

    print("\n  --- REAL WET-LAB TAHOE-100M AT 5.0 uM (Mean log2FC across ~45-50 human cancer cell lines) ---")
    piv = sum_df[sum_df["conc_uM"] == 5.0].pivot(index="drug", columns="gene", values="mean_log2fc")
    cols = [c for c in ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "IDO1", "CD274", "CD47", "GPNMB", "PLAUR", "MKI67", "CDK1"] if c in piv.columns]
    print(piv[cols].round(3).to_string())
    return {
        "n_lab_rows": int(len(lab_agg)),
        "cdk46_5uM_mean_lfc": piv[cols].round(4).to_dict(orient="index"),
    }


# =============================================================================
# PILLAR 2: REAL HUMAN BISULFITE DNA METHYLATION + RNA + SURVIVAL (TCGA-THCA)
# =============================================================================
def run_pillar2_tcga_methylation_and_survival() -> dict[str, Any]:
    print("\n=== PILLAR 2: Real Human Bisulfite 450K Methylation + RNA-seq + Survival (TCGA-THCA, n~500) ===", flush=True)
    # 1. Fetch all sample IDs from thca_tcga (Firehose Legacy has both RNA-seq and HM450 gene-level methylation!)
    samps = fetch_json("https://www.cbioportal.org/api/studies/thca_tcga/samples?pageSize=1000")
    # Primary tumor samples end in -01; matched normals (if any) in -11
    prim_sids = [s["sampleId"] for s in samps if s["sampleId"].endswith("-01")]
    entrez_ids = list(CLIN_GENES_ENTREZ.values())
    entrez_to_sym = {v: k for k, v in CLIN_GENES_ENTREZ.items()}

    rna_raw = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thca_tcga_rna_seq_v2_mrna/molecular-data/fetch",
        data={"sampleIds": prim_sids, "entrezGeneIds": entrez_ids},
        timeout=45,
    )
    meth_raw = fetch_json(
        "https://www.cbioportal.org/api/molecular-profiles/thca_tcga_methylation_hm450/molecular-data/fetch",
        data={"sampleIds": prim_sids, "entrezGeneIds": entrez_ids},
        timeout=45,
    )
    clin_raw = fetch_json(
        "https://www.cbioportal.org/api/studies/thca_tcga/clinical-data?clinicalDataType=PATIENT&pageSize=20000",
        timeout=45,
    )

    rna_df = pd.DataFrame([{"patientId": r["patientId"], "gene": entrez_to_sym[r["entrezGeneId"]], "val": np.log2(max(0.0, float(r["value"])) + 1.0)} for r in rna_raw if r["entrezGeneId"] in entrez_to_sym])
    rna_piv = rna_df.pivot_table(index="patientId", columns="gene", values="val", aggfunc="mean")

    meth_df = pd.DataFrame([{"patientId": r["patientId"], "gene": entrez_to_sym[r["entrezGeneId"]], "val": float(r["value"])} for r in meth_raw if r["entrezGeneId"] in entrez_to_sym])
    meth_piv = meth_df.pivot_table(index="patientId", columns="gene", values="val", aggfunc="mean")

    # Compute TCGA Thyroid Differentiation Score (z-score mean across TDS7 genes!)
    common_p = rna_piv.index.intersection(meth_piv.index)
    rna_c = rna_piv.loc[common_p].copy()
    meth_c = meth_piv.loc[common_p].copy()
    tds_present = [g for g in TDS7 if g in rna_c.columns]
    z_tds = (rna_c[tds_present] - rna_c[tds_present].mean()) / (rna_c[tds_present].std() + 1e-9)
    tds_score = z_tds.mean(axis=1)
    # Split into Dedifferentiated Bottom Quartile (Q1, low TDS) vs Well-Differentiated Top Quartile (Q4, high TDS)
    q25, q75 = float(tds_score.quantile(0.25)), float(tds_score.quantile(0.75))
    low_tds = tds_score <= q25
    high_tds = tds_score >= q75

    meth_rows = []
    for g in sorted(CLIN_GENES_ENTREZ.keys()):
        if g not in meth_c.columns or g not in rna_c.columns:
            continue
        m_v = meth_c[g]
        r_v = rna_c[g]
        ok = m_v.notna() & r_v.notna()
        rho_self, p_self = spearmanr(m_v[ok], r_v[ok])
        rho_tds, p_tds = spearmanr(m_v[ok], tds_score[ok])
        ml = m_v[low_tds & m_v.notna()].values
        mh = m_v[high_tds & m_v.notna()].values
        _, p_q = mannwhitneyu(ml, mh, alternative="two-sided")
        meth_rows.append({
            "gene": g, "n_patients": int(ok.sum()),
            "mean_beta_all": round(float(m_v.mean()), 4),
            "beta_high_TDS_Q4": round(float(mh.mean()), 4),
            "beta_low_TDS_Q1_dediff": round(float(ml.mean()), 4),
            "delta_dediff_minus_diff": round(float(ml.mean() - mh.mean()), 4),
            "mw_p_dediff_vs_diff": float(p_q),
            "rho_meth_vs_own_rna": round(float(rho_self), 4),
            "p_meth_vs_own_rna": float(p_self),
            "rho_meth_vs_TDS": round(float(rho_tds), 4),
            "p_meth_vs_TDS": float(p_tds),
        })
    meth_res = pd.DataFrame(meth_rows)
    meth_res.to_csv(OUT_DIR / "EXPLORATORY_study3c_tcga_thca_450k_methylation.csv", index=False)

    # Parse clinical DFS & OS survival
    c_piv = pd.DataFrame(clin_raw).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")
    surv_rows = []
    for endpoint, tcol, scol in [("DFS", "DFS_MONTHS", "DFS_STATUS"), ("OS", "OS_MONTHS", "OS_STATUS")]:
        if tcol not in c_piv.columns or scol not in c_piv.columns:
            continue
        cp = c_piv[[tcol, scol]].dropna()
        cp = cp.loc[cp.index.intersection(rna_c.index)]
        times = pd.to_numeric(cp[tcol], errors="coerce").values
        events = cp[scol].astype(str).str.startswith("1").values.astype(int)
        for feat_name, series in [("TDS_7gene", tds_score)] + [(g, rna_c[g]) for g in ["PAX8", "FOXE1", "SLC5A5", "B2M", "CD276", "PLAUR", "GPNMB", "EZH2", "CBX2"] if g in rna_c.columns]:
            vals = series.loc[cp.index].values
            med = np.nanmedian(vals)
            stat, p, o_minus_e, _ = logrank_test(times, events, vals > med)
            surv_rows.append({
                "cohort": "TCGA-THCA", "endpoint": endpoint, "feature": feat_name,
                "n_patients": int(np.isfinite(times).sum()), "n_events": int(events.sum()),
                "logrank_stat": round(stat, 3), "logrank_p": float(p),
                "high_expr_excess_events": round(o_minus_e, 2),
                "direction": "HIGH=WORSE" if o_minus_e > 0 else "HIGH=BETTER",
            })

    print(f"  Matched n={len(common_p)} real TCGA-THCA human patients with 450K methylation + RNA-seq!")
    print(meth_res[meth_res["gene"].isin(["PAX8","FOXE1","SLC5A5","TG","TPO","TSHR","B2M","CD276","PLAUR","GPNMB","CD44","TERT"])][["gene","beta_high_TDS_Q4","beta_low_TDS_Q1_dediff","delta_dediff_minus_diff","mw_p_dediff_vs_diff","rho_meth_vs_own_rna","rho_meth_vs_TDS"]].to_string(index=False))
    return {"n_tcga_matched": int(len(common_p)), "surv_rows_tcga": surv_rows}


# =============================================================================
# PILLAR 3: 3 MORE INDEPENDENT REAL HUMAN ATC HOSPITALS (GSE33630, GSE65144, GSE76039+MSKCC)
# =============================================================================
def parse_geo_gpl570_matrix(gz_path: pathlib.Path, probe_to_gene: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parses a GEO GPL570 series matrix -> (sample_meta_df, gene_expr_df [samples x genes])."""
    sample_ids: list[str] = []
    titles: list[str] = []
    sources: list[str] = []
    chars_list: list[list[str]] = []
    probe_rows: list[tuple[str, str, np.ndarray]] = []
    in_table = False

    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                sources = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars_list.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = f.readline()  # ID_REF + GSMs
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\n").split("\t")
                pid = parts[0].strip('"')
                if pid in probe_to_gene:
                    vals = np.array([float(x) if x not in ("", "null", "NA") else np.nan for x in parts[1:]], dtype=np.float64)
                    probe_rows.append((pid, probe_to_gene[pid], vals))

    # Build metadata
    meta_records = []
    for i, gsm in enumerate(sample_ids):
        rec = {
            "gsm": gsm,
            "title": titles[i] if i < len(titles) else "",
            "source": sources[i] if i < len(sources) else "",
        }
        rec["chars"] = " | ".join(cl[i] for cl in chars_list if i < len(cl))
        meta_records.append(rec)
    meta_df = pd.DataFrame(meta_records).set_index("gsm")

    # Collapse multiple probes per gene by highest interquartile variance (standard Affymetrix convention)
    by_gene: dict[str, list[tuple[float, np.ndarray]]] = {}
    for pid, g, vals in probe_rows:
        v = float(np.nanvar(vals))
        by_gene.setdefault(g, []).append((v, vals))
    gene_mat = {}
    for g, lst in by_gene.items():
        lst.sort(key=lambda x: -x[0])
        arr = lst[0][1]
        # Log2-transform if raw linear intensities (e.g. GSE65144 has values ~100-10000!)
        if np.nanpercentile(arr, 95) > 50.0:
            arr = np.log2(np.maximum(arr, 1.0))
        gene_mat[g] = arr
    expr_df = pd.DataFrame(gene_mat, index=sample_ids)
    return meta_df, expr_df


def run_pillar3_three_hospitals_and_mskcc_survival(surv_rows_tcga: list[dict[str, Any]]) -> dict[str, Any]:
    print("\n=== PILLAR 3: 3 Independent Real Human ATC Hospital Cohorts (Brussels, Mayo, MSKCC + Survival) ===", flush=True)
    # Resolve GPL570 probe -> gene mapping via mygene.info
    req = urllib.request.Request(
        "https://mygene.info/v3/query",
        data=urllib.parse.urlencode({
            "q": ",".join(CLIN_GENES_ENTREZ.keys()),
            "scopes": "symbol", "species": "human",
            "fields": "symbol,reporter.HG-U133_Plus_2",
        }).encode(),
        headers={"User-Agent": "Mozilla/5.0"},
    )
    mg = json.loads(urllib.request.urlopen(req, timeout=20).read())
    probe_to_gene: dict[str, str] = {}
    for r in mg:
        if r.get("notfound"):
            continue
        sym = r.get("symbol")
        ps = r.get("reporter", {}).get("HG-U133_Plus_2", [])
        if isinstance(ps, str):
            ps = [ps]
        for p in ps:
            probe_to_gene[p] = sym
    print(f"  Mapped {len(probe_to_gene)} GPL570 probes across {len(set(probe_to_gene.values()))} target genes.", flush=True)

    cohorts_cfg = [
        ("GSE33630_Brussels", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33630/matrix/GSE33630_series_matrix.txt.gz"),
        ("GSE65144_Mayo", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65144/matrix/GSE65144_series_matrix.txt.gz"),
        ("GSE76039_MSKCC", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76039/matrix/GSE76039_series_matrix.txt.gz"),
    ]

    rep_rows = []
    mskcc_surv_rows = list(surv_rows_tcga)

    for cname, url in cohorts_cfg:
        gz = download_cached(url, SCRATCH_VAL / f"{cname}.txt.gz")
        meta, expr = parse_geo_gpl570_matrix(gz, probe_to_gene)
        # Classify groups strictly from GEO metadata (title + source_name + characteristics)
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

        # For MSKCC GSE76039, link directly to cBioPortal thyroid_mskcc_2016 via exact sampleId -> patientId!
        if cname == "GSE76039_MSKCC":
            msk_samples = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/samples?projection=SUMMARY")
            sid_to_pid = {s["sampleId"]: s["patientId"] for s in msk_samples}
            msk_clin = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/clinical-data?clinicalDataType=PATIENT&pageSize=10000")
            msk_samp = fetch_json("https://www.cbioportal.org/api/studies/thyroid_mskcc_2016/clinical-data?clinicalDataType=SAMPLE&pageSize=10000")
            cp_p = pd.DataFrame(msk_clin).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")
            cp_s = pd.DataFrame(msk_samp).pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first")
            matched_p, matched_os_m, matched_os_e, matched_sub = [], [], [], []
            for gsm, r in meta.iterrows():
                sid = r["title"].strip()
                found_p = sid_to_pid.get(sid)
                matched_p.append(found_p)
                if found_p and found_p in cp_p.index:
                    row_p = cp_p.loc[found_p]
                    matched_os_m.append(float(row_p.get("OS_MONTHS", np.nan)) if pd.notna(row_p.get("OS_MONTHS")) else np.nan)
                    st_str = str(row_p.get("OS_STATUS", ""))
                    matched_os_e.append(1 if (st_str.startswith("1") or "DECEASED" in st_str.upper()) else (0 if st_str else np.nan))
                    st_lbl = str(cp_s.loc[sid, "CANCER_TYPE_DETAILED"]) if (sid in cp_s.index and "CANCER_TYPE_DETAILED" in cp_s.columns) else ""
                    if "anaplastic" in st_lbl.lower():
                        matched_sub.append("ATC")
                    elif "poorly" in st_lbl.lower():
                        matched_sub.append("PDTC")
                    else:
                        matched_sub.append(r["group"])
                else:
                    matched_os_m.append(np.nan)
                    matched_os_e.append(np.nan)
                    matched_sub.append(r["group"])
            meta["msk_patient"] = matched_p
            meta["OS_MONTHS"] = matched_os_m
            meta["OS_EVENT"] = matched_os_e
            meta["group"] = matched_sub
            print(f"  Linked MSKCC GSE76039 -> cBioPortal survival: {meta['group'].value_counts().to_dict()} (OS valid={meta['OS_MONTHS'].notna().sum()})", flush=True)

            # Survival log-rank tests in MSKCC lethal PDTC+ATC cohort (pooled + histology-stratified!)
            for sub_label, sub_mask in [
                ("MSKCC_GSE76039_PDTC_ATC", meta["OS_MONTHS"].notna() & meta["OS_EVENT"].notna()),
                ("MSKCC_GSE76039_PDTC_ONLY", (meta["group"] == "PDTC") & meta["OS_MONTHS"].notna() & meta["OS_EVENT"].notna()),
                ("MSKCC_GSE76039_ATC_ONLY", (meta["group"] == "ATC") & meta["OS_MONTHS"].notna() & meta["OS_EVENT"].notna()),
            ]:
                times = meta.loc[sub_mask, "OS_MONTHS"].values
                events = meta.loc[sub_mask, "OS_EVENT"].values
                if len(times) < 10:
                    continue
                ex_m = expr.loc[sub_mask]
                tds_c = [g for g in TDS7 if g in ex_m.columns]
                tds_s = ((ex_m[tds_c] - ex_m[tds_c].mean()) / (ex_m[tds_c].std() + 1e-9)).mean(axis=1)
                for fname, ser in [("TDS_7gene", tds_s)] + [(g, ex_m[g]) for g in ["PAX8", "FOXE1", "SLC5A5", "B2M", "CD276", "PLAUR", "GPNMB", "EZH2", "CBX2"] if g in ex_m.columns]:
                    vals = ser.values
                    med = np.nanmedian(vals)
                    stat, p, o_minus_e, _ = logrank_test(times, events, vals > med)
                    mskcc_surv_rows.append({
                        "cohort": sub_label, "endpoint": "OS", "feature": fname,
                        "n_patients": int(len(times)), "n_events": int(events.sum()),
                        "logrank_stat": round(stat, 3), "logrank_p": float(p),
                        "high_expr_excess_events": round(o_minus_e, 2),
                        "direction": "HIGH=WORSE" if o_minus_e > 0 else "HIGH=BETTER",
                    })
        else:
            print(f"  Parsed {cname}: {meta['group'].value_counts().to_dict()}", flush=True)

        # Group comparison: ATC vs Normal (or ATC vs PDTC for MSKCC)
        ref_grp = "Normal" if (meta["group"] == "Normal").sum() >= 5 else "PDTC"
        atc_idx = meta.index[meta["group"] == "ATC"]
        ref_idx = meta.index[meta["group"] == ref_grp]
        if len(atc_idx) >= 5 and len(ref_idx) >= 5:
            for g in sorted(expr.columns):
                va = expr.loc[atc_idx, g].dropna().values
                vr = expr.loc[ref_idx, g].dropna().values
                if len(va) < 3 or len(vr) < 3:
                    continue
                _, p = mannwhitneyu(va, vr, alternative="two-sided")
                rep_rows.append({
                    "cohort": cname, "comparison": f"ATC_vs_{ref_grp}",
                    "n_atc": len(va), "n_ref": len(vr), "gene": g,
                    "ref_mean_log2": round(float(vr.mean()), 4),
                    "atc_mean_log2": round(float(va.mean()), 4),
                    "log2fc_atc_vs_ref": round(float(va.mean() - vr.mean()), 4),
                    "mw_p": float(p),
                })

    rep_df = pd.DataFrame(rep_rows)
    rep_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_3hospital_bulk_atc_replication.csv", index=False)
    surv_df = pd.DataFrame(mskcc_surv_rows)
    surv_df.to_csv(OUT_DIR / "EXPLORATORY_study3c_clinical_survival.csv", index=False)

    print("\n  --- 3-HOSPITAL INDEPENDENT BULK ATC REPLICATION (log2FC ATC vs Normal/PDTC) ---")
    piv_r = rep_df.pivot(index="gene", columns="cohort", values="log2fc_atc_vs_ref")
    key_show = [g for g in ["PAX8","FOXE1","NKX2-1","SLC5A5","TG","TPO","TSHR","CD276","PLAUR","GPNMB","CD44","EZH2","CBX2","DNMT1","B2M"] if g in piv_r.index]
    print(piv_r.loc[key_show].round(3).to_string())

    print("\n  --- CLINICAL SURVIVAL TESTS (TCGA-THCA DFS/OS + MSKCC Lethal PDTC/ATC OS) ---")
    print(surv_df[surv_df["logrank_p"] < 0.25].sort_values(["cohort", "endpoint", "logrank_p"]).to_string(index=False))
    return {"n_bulk_rows": len(rep_df), "n_surv_rows": len(surv_df)}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    p1 = run_pillar1_tahoe_wetlab()
    p2 = run_pillar2_tcga_methylation_and_survival()
    p3 = run_pillar3_three_hospitals_and_mskcc_survival(p2["surv_rows_tcga"])
    out = {"status": "EXPLORATORY_STUDY3C_WETLAB_VALIDATION", "elapsed_s": round(time.time() - t0, 1), "pillar1": p1, "pillar2_n_tcga": p2["n_tcga_matched"], "pillar3": p3}
    (OUT_DIR / "EXPLORATORY_study3c_wetlab_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] Study #3C independent wet-lab & clinical validation finished in {time.time()-t0:.1f}s -> {OUT_DIR}")


if __name__ == "__main__":
    main()
