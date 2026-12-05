#!/usr/bin/env python3
"""
EXPLORATORY STUDY #4B ($0.00 CPU-only):
Non-Coding Regulatory Mutation & Cis-Regulatory Switch Discovery in Human Thyroid
Cancer via AlphaGenome Atlas + 823 Real Tumors + Ensembl/ClinVar/COSMIC +
Patient-Conditioned AlphaGenome 2.

STRICTLY EXPLORATORY:
  - $0.00 CPU-only (zero Runpod pods, zero paid APIs)
  - Zero Study #1 or Study #2 frozen/prereg files modified
  - 0 ML models trained on AlphaGenome outputs
  - Strict target-gene masking (assert masked_umi_sum == 0) on every AG2 call
  - Strictly non-clinical computational biology research

Modules:
  1. 1-bp AlphaGenome Atlas Saturation Mutagenesis (UBERON:0002046 Adult Thyroid,
     ~19,500 SNVs) across PAX8 promoter, PAX8 -26.7 kb enhancer, FOXE1 promoter,
     CD276 promoter, PLAUR promoter, B2M promoter (incl. RFX S-X-Y box), and
     TERT promoter (C228T/C250T positive control) -> exact functional TF footprint
     motifs and strongest cis-regulatory nucleotide switches.
  2. Real Human Cataloged Variant Intersection (Ensembl REST dbSNP / gnomAD /
     ClinVar / COSMIC) directly overlapped against the 1-bp Atlas map to find real
     human variants hitting high-impact thyroid regulatory switches.
  3. Pan-Cohort Real Somatic Non-Coding & Splice Variant Discovery across 823 real
     human thyroid tumors (190 GATCI 2024 ATC [hg38] + 117 MSKCC PDTC/ATC [hg19->
     hg38] + 516 TCGA-THCA [hg19->hg38]) + 48 PCAWG Thyroid WGS tumors -> ALL
     unique non-coding/splice/start SNVs scored directly in AlphaGenome Atlas +
     overall survival log-rank tests for recurrent non-coding/splice drivers.
  4. Patient-Conditioned AlphaGenome 2 Variant Verification (SC_ATAC +
     SC_GENE_EXPRESSION + CHIP_HISTONE + 911 CHIP_TF + SPLICE_SITES +
     SPLICE_SITE_USAGE) across 24 real human patients (5 Normal, 6 PTC, 8 GSE19
     ATC, 5 MD Anderson Ext_ATC) on the Top 8 discovered non-coding/splice
     regulatory variants beyond TERT C228T/C250T!
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from alphagenome.atlas import atlas
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import (
    EXTERNAL_ATC_FILES,
    fetch_ensembl_loci,
    load_all_cohorts_and_71k_surfaceome,
    mask_arbitrary_ensgs,
)
from scripts.EXPLORATORY_study3c_wetlab_validation import (
    fetch_json,
    logrank_test,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import (
    PRIMARY_COHORT,
    api_call_with_retry,
    load_gene_metadata,
)

SCRATCH_S4 = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/study4_bluesky_cache"
)
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study4_bluesky_discovery"
THYROID_ONTOLOGY = "UBERON:0002046"

# 7 core GRCh38 thyroid regulatory elements (+/- 500 bp = ~3,000 SNVs each; TERT +/- 250 bp positive control)
REGULATORY_ELEMENTS: list[dict[str, Any]] = [
    {"element": "PAX8_promoter", "gene": "PAX8", "ensembl_id": "ENSG00000125618", "chrom": "chr2", "center": 113279001, "half_bp": 500, "strand": "-"},
    {"element": "PAX8_enh_-26.7kb", "gene": "PAX8", "ensembl_id": "ENSG00000125618", "chrom": "chr2", "center": 113305739, "half_bp": 500, "strand": "-"},
    {"element": "FOXE1_promoter", "gene": "FOXE1", "ensembl_id": "ENSG00000178919", "chrom": "chr9", "center": 97853226, "half_bp": 500, "strand": "+"},
    {"element": "CD276_promoter", "gene": "CD276", "ensembl_id": "ENSG00000103855", "chrom": "chr15", "center": 73683966, "half_bp": 500, "strand": "+"},
    {"element": "PLAUR_promoter", "gene": "PLAUR", "ensembl_id": "ENSG00000011422", "chrom": "chr19", "center": 43670547, "half_bp": 500, "strand": "-"},
    {"element": "B2M_promoter", "gene": "B2M", "ensembl_id": "ENSG00000166710", "chrom": "chr15", "center": 44711253, "half_bp": 500, "strand": "+"},
    {"element": "TERT_promoter_ctrl", "gene": "TERT", "ensembl_id": "ENSG00000164362", "chrom": "chr5", "center": 1295124, "half_bp": 250, "strand": "-"},
]

NONCODING_MUT_TYPES = {
    "5'Flank",
    "3'Flank",
    "5'UTR",
    "3'UTR",
    "Splice_Site",
    "Splice_Region",
    "Translation_Start_Site",
    "Intron",
    "IGR",
    "RNA",
    "lincRNA",
}
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
DNA_BASES = {"A", "C", "G", "T"}


def ensembl_get_json(url: str, timeout: int = 30, retries: int = 4) -> Any:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, headers={"Accept": "application/json", "User-Agent": "CellGemmaThyroidResearch/1.0"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (2 ** attempt))
    raise RuntimeError(f"Ensembl REST failed for {url}: {last_err}")


def fetch_grch38_seq(chrom: str, start: int, end: int) -> str:
    c = chrom.replace("chr", "")
    url = f"https://rest.ensembl.org/sequence/region/human/{c}:{start}..{end}:1?content-type=application/json"
    res = ensembl_get_json(url, timeout=25)
    return str(res.get("seq", "")).upper()


def _var_key(v: genome.Variant) -> str:
    return f"{v.chromosome}:{v.position}:{v.reference_bases}>{v.alternate_bases}"


# ---------------------------------------------------------------------------
# Module 1: 1-bp AlphaGenome Atlas Saturation Mutagenesis (7 Elements, ~19,500 SNVs)
# ---------------------------------------------------------------------------
def run_module1_atlas_saturation(ac: atlas.AtlasClient, force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("\n=== MODULE 1: 1-bp AlphaGenome Atlas Saturation Mutagenesis (7 Thyroid Regulatory Elements) ===", flush=True)
    full_gz = OUT_DIR / "EXPLORATORY_study4b_atlas_1bp_profiles.csv.gz"
    sw_csv = OUT_DIR / "EXPLORATORY_study4b_atlas_cis_switches.csv"
    if full_gz.exists() and sw_csv.exists() and not force:
        print("  Reusing cached Module 1 1-bp Atlas profiles & switches.", flush=True)
        return pd.read_csv(full_gz), pd.read_csv(sw_csv)

    all_dfs = []
    switch_rows = []
    for ecfg in REGULATORY_ELEMENTS:
        ename = ecfg["element"]
        gene = ecfg["gene"]
        chrom = ecfg["chrom"]
        center = ecfg["center"]
        s_bp = center - ecfg["half_bp"]
        e_bp = center + ecfg["half_bp"]
        t0 = time.time()

        iv = genome.Interval(chrom, s_bp, e_bp)
        res = ac.query_interval(
            iv,
            requested_scorers=["AVI_SCORE", "ATAC", "DNASE", "CHIP_HISTONE", "RNA_SEQ"],
            ontology_terms=[THYROID_ONTOLOGY],
            progress_bar=False,
            max_workers=4,
        )

        # Build unified variant table from ATAC / AVI_SCORE
        base_ad = res["AVI_SCORE"] if res["AVI_SCORE"].n_obs > 0 else res["ATAC"]
        vlist = list(base_ad.obs["variant"].values)
        df = pd.DataFrame(
            [
                {
                    "element": ename,
                    "gene": gene,
                    "chrom": v.chromosome,
                    "pos": int(v.position),
                    "ref": v.reference_bases,
                    "alt": v.alternate_bases,
                    "var_key": _var_key(v),
                    "rel_to_center_bp": int((v.position - center) if ecfg["strand"] == "+" else (center - v.position)),
                }
                for v in vlist
            ]
        )

        def _map_scalar(ad_obj: ad.AnnData, agg: str = "mean") -> dict[str, float]:
            if ad_obj is None or ad_obj.n_obs == 0 or ad_obj.n_vars == 0:
                return {}
            X = np.asarray(ad_obj.X, dtype=np.float64)
            if agg == "mean":
                vals = np.nanmean(X, axis=1)
            elif agg == "maxabs":
                idx = np.nanargmax(np.abs(X), axis=1)
                vals = X[np.arange(len(X)), idx]
            else:
                vals = np.nanmean(X, axis=1)
            keys = [_var_key(v) for v in ad_obj.obs["variant"].values]
            return dict(zip(keys, vals.tolist()))

        avi_m = _map_scalar(res.get("AVI_SCORE"), "mean")
        atac_m = _map_scalar(res.get("ATAC"), "mean")
        dnase_m = _map_scalar(res.get("DNASE"), "mean")
        hist_m = _map_scalar(res.get("CHIP_HISTONE"), "maxabs")

        # Target-gene RNA_SEQ in adult thyroid (mean across total RNA-seq & GTEx Thyroid polyA)
        rna_m: dict[str, float] = {}
        rna_ad = res.get("RNA_SEQ")
        if rna_ad is not None and rna_ad.n_obs > 0:
            gmask = rna_ad.obs["gene_name"].astype(str).values == gene
            if gmask.any():
                sub_obs = rna_ad.obs.iloc[np.where(gmask)[0]]
                sub_X = np.asarray(rna_ad.X[gmask, :], dtype=np.float64)
                vals = np.nanmean(sub_X, axis=1)
                rna_m = dict(zip([_var_key(v) for v in sub_obs["variant"].values], vals.tolist()))

        df["atlas_avi"] = df["var_key"].map(avi_m)
        df["atlas_atac"] = df["var_key"].map(atac_m)
        df["atlas_dnase"] = df["var_key"].map(dnase_m)
        df["atlas_hist_maxabs"] = df["var_key"].map(hist_m)
        df["atlas_target_rna"] = df["var_key"].map(rna_m)

        # Fetch local +/- 10 bp GRCh38 DNA sequence around the interval once for motif annotation
        seq_str = fetch_grch38_seq(chrom, s_bp - 10, e_bp + 10)
        seq_start = s_bp - 10

        def _local_seq(pos: int) -> str:
            idx = pos - seq_start
            if 7 <= idx < len(seq_str) - 7:
                return seq_str[idx - 7 : idx] + "[" + seq_str[idx] + "]" + seq_str[idx + 1 : idx + 8]
            return ""

        # Extract top 10 Loss-of-Function (most negative ATAC/RNA) & top 10 Gain-of-Function (most positive ATAC/RNA)
        # De-duplicated per genomic position (keep strongest alt allele at each base!)
        df["abs_impact"] = df["atlas_atac"].abs().fillna(0.0) + 0.5 * df["atlas_avi"].abs().fillna(0.0)
        best_neg = (
            df.sort_values("atlas_atac", ascending=True)
            .drop_duplicates(subset=["pos"], keep="first")
            .head(10)
            .copy()
        )
        best_neg["switch_dir"] = "LOSS_OF_ACTIVITY"
        best_pos = (
            df.sort_values("atlas_atac", ascending=False)
            .drop_duplicates(subset=["pos"], keep="first")
            .head(10)
            .copy()
        )
        best_pos["switch_dir"] = "GAIN_OF_ACTIVITY"

        # Also keep top 5 by target RNA if available
        extra_parts = [best_neg, best_pos]
        if df["atlas_target_rna"].notna().any():
            r_neg = (
                df.sort_values("atlas_target_rna", ascending=True)
                .drop_duplicates(subset=["pos"], keep="first")
                .head(5)
                .copy()
            )
            r_neg["switch_dir"] = "RNA_REPRESSION"
            r_pos = (
                df.sort_values("atlas_target_rna", ascending=False)
                .drop_duplicates(subset=["pos"], keep="first")
                .head(5)
                .copy()
            )
            r_pos["switch_dir"] = "RNA_ACTIVATION"
            extra_parts.extend([r_neg, r_pos])

        sw = pd.concat(extra_parts, ignore_index=True).drop_duplicates(subset=["var_key", "switch_dir"])
        sw["local_motif_15bp"] = [_local_seq(int(p)) for p in sw["pos"]]
        switch_rows.append(sw)
        all_dfs.append(df)

        max_pos_row = df.loc[df["atlas_atac"].idxmax()]
        min_neg_row = df.loc[df["atlas_atac"].idxmin()]
        print(
            f"  {ename:20s}: {len(df):4d} SNVs ({time.time()-t0:.1f}s) | "
            f"Max GAIN: {max_pos_row['var_key']} ATAC={max_pos_row['atlas_atac']:+.3f} RNA={max_pos_row['atlas_target_rna'] if pd.notna(max_pos_row['atlas_target_rna']) else np.nan:+.3f} | "
            f"Max LOSS: {min_neg_row['var_key']} ATAC={min_neg_row['atlas_atac']:+.3f} RNA={min_neg_row['atlas_target_rna'] if pd.notna(min_neg_row['atlas_target_rna']) else np.nan:+.3f}",
            flush=True,
        )

    full_df = pd.concat(all_dfs, ignore_index=True)
    sw_df = pd.concat(switch_rows, ignore_index=True)
    full_df.to_csv(full_gz, index=False, compression="gzip")
    sw_df.to_csv(sw_csv, index=False)
    return full_df, sw_df


# ---------------------------------------------------------------------------
# Module 2: Real Human Cataloged Variants (dbSNP / gnomAD / ClinVar / COSMIC)
# ---------------------------------------------------------------------------
def run_module2_real_human_promoter_variants(full_df: pd.DataFrame) -> pd.DataFrame:
    print("\n=== MODULE 2: Intersecting 1-bp Atlas Switches with Real Human dbSNP/gnomAD/ClinVar/COSMIC Variants ===", flush=True)
    atlas_idx = full_df.set_index("var_key")
    rows = []
    for ecfg in REGULATORY_ELEMENTS:
        ename = ecfg["element"]
        chrom_num = ecfg["chrom"].replace("chr", "")
        s_bp = ecfg["center"] - ecfg["half_bp"]
        e_bp = ecfg["center"] + ecfg["half_bp"]
        url = f"https://rest.ensembl.org/overlap/region/human/{chrom_num}:{s_bp}-{e_bp}?feature=variation;content-type=application/json"
        time.sleep(0.15)
        vdata = ensembl_get_json(url, timeout=30)
        n_matched = 0
        for rec in vdata:
            pos = int(rec.get("start", 0))
            end = int(rec.get("end", 0))
            if pos != end:
                continue
            alleles = rec.get("alleles", [])
            if not isinstance(alleles, list) or len(alleles) < 2:
                continue
            ref = str(alleles[0]).upper()
            if ref not in DNA_BASES:
                continue
            vid = str(rec.get("id", ""))
            source = "COSMIC" if vid.startswith("COS") else ("dbSNP" if vid.startswith("rs") else "Ensembl_other")
            csig = ",".join(rec.get("clinical_significance", [])) if rec.get("clinical_significance") else ""
            conseq = str(rec.get("consequence_type", ""))
            for alt in alleles[1:]:
                alt_u = str(alt).upper()
                if alt_u not in DNA_BASES or alt_u == ref:
                    continue
                vk = f"{ecfg['chrom']}:{pos}:{ref}>{alt_u}"
                if vk in atlas_idx.index:
                    arow = atlas_idx.loc[vk]
                    if isinstance(arow, pd.DataFrame):
                        arow = arow.iloc[0]
                    n_matched += 1
                    rows.append(
                        {
                            "element": ename,
                            "gene": ecfg["gene"],
                            "variant_id": vid,
                            "source": source,
                            "var_key": vk,
                            "chrom": ecfg["chrom"],
                            "pos": pos,
                            "ref": ref,
                            "alt": alt_u,
                            "rel_to_center_bp": int(arow["rel_to_center_bp"]),
                            "consequence_type": conseq,
                            "clinical_significance": csig,
                            "atlas_avi": float(arow["atlas_avi"]) if pd.notna(arow["atlas_avi"]) else np.nan,
                            "atlas_atac": float(arow["atlas_atac"]) if pd.notna(arow["atlas_atac"]) else np.nan,
                            "atlas_dnase": float(arow["atlas_dnase"]) if pd.notna(arow["atlas_dnase"]) else np.nan,
                            "atlas_hist_maxabs": float(arow["atlas_hist_maxabs"]) if pd.notna(arow["atlas_hist_maxabs"]) else np.nan,
                            "atlas_target_rna": float(arow["atlas_target_rna"]) if pd.notna(arow["atlas_target_rna"]) else np.nan,
                        }
                    )
        print(f"  {ename:20s}: {len(vdata):4d} Ensembl catalog entries -> {n_matched:4d} exact Atlas-scored SNV alleles", flush=True)

    real_df = pd.DataFrame(rows)
    if len(real_df):
        real_df["abs_atac"] = real_df["atlas_atac"].abs().fillna(0.0)
        real_df["abs_rna"] = real_df["atlas_target_rna"].abs().fillna(0.0)
        real_df["rank_impact"] = real_df["abs_atac"] + 0.5 * real_df["atlas_avi"].abs().fillna(0.0) + 1.5 * real_df["abs_rna"]
        real_df = real_df.sort_values("rank_impact", ascending=False).reset_index(drop=True)
    real_df.to_csv(OUT_DIR / "EXPLORATORY_study4b_real_human_promoter_variants.csv", index=False)

    print("  --- TOP 15 REAL CATALOGED HUMAN VARIANTS IN THYROID REGULATORY ELEMENTS (Beyond TERT) ---")
    non_tert = real_df[real_df["gene"] != "TERT"].drop_duplicates(subset=["var_key"]).head(15)
    print(
        non_tert[
            ["element", "variant_id", "source", "var_key", "rel_to_center_bp", "atlas_atac", "atlas_target_rna", "atlas_avi", "clinical_significance"]
        ].to_string(index=False),
        flush=True,
    )
    return real_df


# ---------------------------------------------------------------------------
# Module 3: Pan-Cohort Real Thyroid Tumor Somatic Non-Coding & Splice Scan (823 Tumors + 48 PCAWG WGS)
# ---------------------------------------------------------------------------
def liftover_hg19_to_hg38(coords: list[tuple[str, int, str, str]]) -> dict[tuple[str, int, str, str], dict[str, Any]]:
    cache_p = SCRATCH_S4 / "hg19_to_hg38_liftover_cache.json"
    cached: dict[str, dict[str, Any]] = json.loads(cache_p.read_text()) if cache_p.exists() else {}
    todo = []
    for c, p, r, a in coords:
        k = f"{c}:{p}:{r}>{a}"
        if k not in cached:
            todo.append((c, p, r, a, k))
    if todo:
        print(f"  Lifting over {len(todo)} unique hg19 SNVs to GRCh38 via Ensembl REST...", flush=True)

        def _map_one(item):
            c, p, r, a, k = item
            cn = c.replace("chr", "")
            url = f"https://rest.ensembl.org/map/human/GRCh37/{cn}:{p}..{p}:1/GRCh38?content-type=application/json"
            time.sleep(0.12)
            try:
                res = ensembl_get_json(url, timeout=20, retries=3)
                maps = res.get("mappings", [])
                if not maps:
                    return k, {"ok": False}
                m = maps[0]["mapped"]
                strand = int(m.get("strand", 1))
                n_chr = "chr" + str(m["seq_region_name"]).replace("chr", "")
                n_pos = int(m["start"])
                n_ref = r if strand == 1 else COMPLEMENT.get(r, r)
                n_alt = a if strand == 1 else COMPLEMENT.get(a, a)
                return k, {"ok": True, "chrom": n_chr, "pos": n_pos, "ref": n_ref, "alt": n_alt, "strand": strand}
            except Exception as e:
                return k, {"ok": False, "err": str(e)}

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_map_one, it) for it in todo]
            for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
                k, val = fut.result()
                cached[k] = val
                if idx % 50 == 0 or idx == len(todo):
                    cache_p.write_text(json.dumps(cached, indent=2), encoding="utf-8")
        print(f"  Liftover finished ({sum(1 for v in cached.values() if v.get('ok'))}/{len(cached)} mapped).", flush=True)

    out = {}
    for c, p, r, a in coords:
        k = f"{c}:{p}:{r}>{a}"
        if k in cached and cached[k].get("ok"):
            out[(c, p, r, a)] = cached[k]
    return out


def score_variants_atlas_safe(ac: atlas.AtlasClient, vobjs: list[genome.Variant]) -> tuple[dict[str, dict[str, Any]], int]:
    """Queries AlphaGenome Atlas in batches of 25 with automatic per-variant fallback on ref mismatches."""
    scorers = ["AVI_SCORE", "ATAC", "RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE"]
    scored: dict[str, dict[str, Any]] = {}
    skipped = 0

    def _extract_res(res: dict[str, ad.AnnData], batch_vs: list[genome.Variant]) -> None:
        vkeys = [_var_key(v) for v in batch_vs]
        for vk in vkeys:
            scored.setdefault(vk, {})

        def _fill_scalar(name: str, col_out: str, agg: str = "mean") -> None:
            ad_o = res.get(name)
            if ad_o is None or ad_o.n_obs == 0 or ad_o.n_vars == 0:
                return
            X = np.asarray(ad_o.X, dtype=np.float64)
            if agg == "mean":
                vals = np.nanmean(X, axis=1)
            else:
                idx = np.nanargmax(np.abs(X), axis=1)
                vals = X[np.arange(len(X)), idx]
            for v, val in zip(ad_o.obs["variant"].values, vals):
                scored[_var_key(v)][col_out] = float(val)

        _fill_scalar("AVI_SCORE", "atlas_avi", "mean")
        _fill_scalar("ATAC", "atlas_atac", "mean")

        # For gene-level scorers (RNA_SEQ, SPLICE_SITES, SPLICE_SITE_USAGE), store both max-abs across all genes & per-gene map!
        for sc_name, pref in [("RNA_SEQ", "rna"), ("SPLICE_SITES", "splice_site"), ("SPLICE_SITE_USAGE", "splice_usage")]:
            ad_o = res.get(sc_name)
            if ad_o is None or ad_o.n_obs == 0 or ad_o.n_vars == 0:
                continue
            X = np.asarray(ad_o.X, dtype=np.float64)
            # mean across thyroid tracks for RNA_SEQ; max-abs across tracks for splice
            if sc_name == "RNA_SEQ":
                row_v = np.nanmean(X, axis=1)
            else:
                idx = np.nanargmax(np.abs(X), axis=1)
                row_v = X[np.arange(len(X)), idx]
            has_gene = "gene_name" in ad_o.obs.columns
            gnames = ad_o.obs["gene_name"].astype(str).values if has_gene else [""] * len(row_v)
            by_v: dict[str, list[tuple[float, str]]] = {}
            for v, rv, gn in zip(ad_o.obs["variant"].values, row_v, gnames):
                if np.isfinite(rv):
                    by_v.setdefault(_var_key(v), []).append((float(rv), gn))
            for vk, lst in by_v.items():
                best_val, best_g = max(lst, key=lambda x: abs(x[0]))
                scored[vk][f"atlas_{pref}_maxabs"] = best_val
                scored[vk][f"atlas_{pref}_top_gene"] = best_g
                scored[vk][f"_by_gene_{pref}"] = {gn: val for val, gn in lst}

    bs = 25
    for i in range(0, len(vobjs), bs):
        batch = vobjs[i : i + bs]
        try:
            res = ac.query_variants(
                batch,
                requested_scorers=scorers,
                ontology_terms=[THYROID_ONTOLOGY],
                progress_bar=False,
                max_workers=4,
            )
            _extract_res(res, batch)
        except Exception:
            # Fallback individually so 1 bad/off-reference variant never kills the batch
            for v in batch:
                try:
                    res1 = ac.query_variants(
                        [v],
                        requested_scorers=scorers,
                        ontology_terms=[THYROID_ONTOLOGY],
                        progress_bar=False,
                        max_workers=1,
                    )
                    _extract_res(res1, [v])
                except Exception:
                    skipped += 1
    return scored, skipped


def _norm_cbio_chr(raw_chr: Any) -> str:
    c = str(raw_chr).strip().replace("chr", "")
    if c == "23":
        c = "X"
    elif c == "24":
        c = "Y"
    return f"chr{c}"


def run_module3_823_tumors_somatic(ac: atlas.AtlasClient, force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    print("\n=== MODULE 3: Pan-Cohort Real Thyroid Tumor Somatic Non-Coding & Splice Scan (823 Tumors + 48 PCAWG WGS) ===", flush=True)
    scored_csv = OUT_DIR / "EXPLORATORY_study4b_823tumors_noncoding_atlas_scored.csv"
    surv_csv = OUT_DIR / "EXPLORATORY_study4b_noncoding_survival.csv"
    audit_json = SCRATCH_S4 / "module3_gene_coverage_audit.json"

    if scored_csv.exists() and surv_csv.exists() and audit_json.exists() and not force:
        print("  Reusing cached Module 3 823-tumor somatic non-coding/splice Atlas table.", flush=True)
        return pd.read_csv(scored_csv), pd.read_csv(surv_csv), json.loads(audit_json.read_text())

    cohorts = [
        ("GATCI_2024_ATC", "thyroid_gatci_2024", "thyroid_gatci_2024_mutations", "hg38"),
        ("MSKCC_2016_PDTC_ATC", "thyroid_mskcc_2016", "thyroid_mskcc_2016_mutations", "hg19"),
        ("TCGA_THCA_PTC", "thca_tcga", "thca_tcga_mutations", "hg19"),
    ]

    raw_muts = []
    cohort_counts: dict[str, dict[str, int]] = {}
    audit_genes = {"PAX8", "FOXE1", "CD276", "PLAUR", "B2M", "HLA-A", "HLA-B", "HLA-C", "TERT", "EIF1AX", "EZH2", "CBX2"}
    audit_hits: list[dict[str, Any]] = []

    for cname, st_id, mp_id, build in cohorts:
        print(f"  Fetching ALL somatic mutations from cBioPortal {st_id} ({build})...", flush=True)
        muts = fetch_json(
            f"https://www.cbioportal.org/api/molecular-profiles/{mp_id}/mutations/fetch?projection=DETAILED",
            data={"sampleListId": f"{st_id}_all"},
            timeout=90,
        )
        n_nc = 0
        for m in muts:
            g = (m.get("gene") or {}).get("hugoGeneSymbol", "")
            mt = str(m.get("mutationType", ""))
            ch = _norm_cbio_chr(m.get("chr", ""))
            pos = int(m.get("startPosition", 0))
            end_p = int(m.get("endPosition", 0))
            ref = str(m.get("referenceAllele", "")).upper()
            alt = str(m.get("variantAllele", "")).upper()
            pid = str(m.get("patientId", ""))
            sid = str(m.get("sampleId", ""))
            pc = str(m.get("proteinChange", ""))
            if g in audit_genes:
                audit_hits.append(
                    {
                        "cohort": cname,
                        "gene": g,
                        "mutationType": mt,
                        "proteinChange": pc,
                        "build": build,
                        "chrom": ch,
                        "pos": pos,
                        "ref": ref,
                        "alt": alt,
                        "patientId": pid,
                    }
                )
            if mt in NONCODING_MUT_TYPES:
                n_nc += 1
                raw_muts.append(
                    {
                        "cohort": cname,
                        "study_id": st_id,
                        "build": build,
                        "patientId": pid,
                        "sampleId": sid,
                        "gene": g,
                        "mutationType": mt,
                        "proteinChange": pc,
                        "orig_chrom": ch,
                        "orig_pos": pos,
                        "orig_end": end_p,
                        "orig_ref": ref,
                        "orig_alt": alt,
                        "is_snv": (pos == end_p) and (ref in DNA_BASES) and (alt in DNA_BASES) and (ref != alt),
                    }
                )
        cohort_counts[cname] = {"total_mutations": len(muts), "noncoding_or_splice": n_nc}
        print(f"    {cname}: {len(muts):,} total mutations -> {n_nc:,} non-coding/splice/start variants.", flush=True)

    # Also check PCAWG 2020 Thyroid WGS (48 whole-genome thyroid tumors!)
    try:
        print("  Fetching PCAWG 2020 Thyroid WGS somatic mutations...", flush=True)
        pc_clin = fetch_json(
            "https://www.cbioportal.org/api/studies/pancan_pcawg_2020/clinical-data?clinicalDataType=SAMPLE&attributeId=CANCER_TYPE&pageSize=10000",
            timeout=45,
        )
        thy_sids = [r["sampleId"] for r in pc_clin if "thyroid" in str(r.get("value", "")).lower()]
        if thy_sids:
            pc_muts = fetch_json(
                "https://www.cbioportal.org/api/molecular-profiles/pancan_pcawg_2020_mutations/mutations/fetch?projection=DETAILED",
                data={"sampleIds": thy_sids},
                timeout=60,
            )
            n_nc = 0
            for m in pc_muts:
                g = (m.get("gene") or {}).get("hugoGeneSymbol", "")
                mt = str(m.get("mutationType", ""))
                ch = _norm_cbio_chr(m.get("chr", ""))
                pos = int(m.get("startPosition", 0))
                end_p = int(m.get("endPosition", 0))
                ref = str(m.get("referenceAllele", "")).upper()
                alt = str(m.get("variantAllele", "")).upper()
                if g in audit_genes:
                    audit_hits.append(
                        {
                            "cohort": "PCAWG_2020_THCA_WGS",
                            "gene": g,
                            "mutationType": mt,
                            "proteinChange": str(m.get("proteinChange", "")),
                            "build": "hg19",
                            "chrom": ch,
                            "pos": pos,
                            "ref": ref,
                            "alt": alt,
                            "patientId": str(m.get("patientId", "")),
                        }
                    )
                if mt in NONCODING_MUT_TYPES:
                    n_nc += 1
                    raw_muts.append(
                        {
                            "cohort": "PCAWG_2020_THCA_WGS",
                            "study_id": "pancan_pcawg_2020",
                            "build": "hg19",
                            "patientId": str(m.get("patientId", "")),
                            "sampleId": str(m.get("sampleId", "")),
                            "gene": g,
                            "mutationType": mt,
                            "proteinChange": str(m.get("proteinChange", "")),
                            "orig_chrom": ch,
                            "orig_pos": pos,
                            "orig_end": end_p,
                            "orig_ref": ref,
                            "orig_alt": alt,
                            "is_snv": (pos == end_p) and (ref in DNA_BASES) and (alt in DNA_BASES) and (ref != alt),
                        }
                    )
            cohort_counts["PCAWG_2020_THCA_WGS"] = {"n_thyroid_samples": len(thy_sids), "total_mutations": len(pc_muts), "noncoding_or_splice": n_nc}
            print(f"    PCAWG_2020_THCA_WGS ({len(thy_sids)} samples): {len(pc_muts)} total -> {n_nc} non-coding/splice.", flush=True)
    except Exception as e:
        print(f"    PCAWG WGS optional fetch skipped: {e}", flush=True)

    mdf = pd.DataFrame(raw_muts)
    snv_df = mdf[mdf["is_snv"]].copy()
    print(f"  Total non-coding/splice mutations across cohorts: {len(mdf)} ({len(snv_df)} clean SNVs).", flush=True)

    # Liftover hg19 SNVs to GRCh38
    hg19_snvs = snv_df[snv_df["build"] == "hg19"]
    uniq_hg19 = sorted(set(zip(hg19_snvs["orig_chrom"], hg19_snvs["orig_pos"], hg19_snvs["orig_ref"], hg19_snvs["orig_alt"])))
    lo_map = liftover_hg19_to_hg38(uniq_hg19)

    g38_chr, g38_pos, g38_ref, g38_alt = [], [], [], []
    for _, r in snv_df.iterrows():
        if r["build"] == "hg38":
            g38_chr.append(r["orig_chrom"])
            g38_pos.append(int(r["orig_pos"]))
            g38_ref.append(r["orig_ref"])
            g38_alt.append(r["orig_alt"])
        else:
            m = lo_map.get((r["orig_chrom"], int(r["orig_pos"]), r["orig_ref"], r["orig_alt"]))
            if m:
                g38_chr.append(m["chrom"])
                g38_pos.append(int(m["pos"]))
                g38_ref.append(m["ref"])
                g38_alt.append(m["alt"])
            else:
                g38_chr.append("")
                g38_pos.append(-1)
                g38_ref.append("")
                g38_alt.append("")

    snv_df["hg38_chrom"] = g38_chr
    snv_df["hg38_pos"] = g38_pos
    snv_df["hg38_ref"] = g38_ref
    snv_df["hg38_alt"] = g38_alt
    snv_df = snv_df[snv_df["hg38_pos"] > 0].copy()
    snv_df["var_key"] = (
        snv_df["hg38_chrom"]
        + ":"
        + snv_df["hg38_pos"].astype(str)
        + ":"
        + snv_df["hg38_ref"]
        + ">"
        + snv_df["hg38_alt"]
    )

    # Collapse to unique GRCh38 SNVs with recurrence counts per cohort!
    agg_rows = []
    for vk, gdf in snv_df.groupby("var_key"):
        r0 = gdf.iloc[0]
        c_counts = gdf.groupby("cohort")["patientId"].nunique().to_dict()
        agg_rows.append(
            {
                "var_key": vk,
                "chrom": r0["hg38_chrom"],
                "pos": int(r0["hg38_pos"]),
                "ref": r0["hg38_ref"],
                "alt": r0["hg38_alt"],
                "gene": r0["gene"],
                "mutationType": r0["mutationType"],
                "proteinChange": r0["proteinChange"],
                "n_tumors_total": int(gdf["patientId"].nunique()),
                "n_gatci_atc": int(c_counts.get("GATCI_2024_ATC", 0)),
                "n_mskcc_pdtc_atc": int(c_counts.get("MSKCC_2016_PDTC_ATC", 0)),
                "n_tcga_ptc": int(c_counts.get("TCGA_THCA_PTC", 0)),
                "n_pcawg_wgs": int(c_counts.get("PCAWG_2020_THCA_WGS", 0)),
                "cohorts": ",".join(sorted(c_counts.keys())),
            }
        )
    uniq_df = pd.DataFrame(agg_rows)
    print(f"  Scoring ALL {len(uniq_df)} unique GRCh38 real thyroid non-coding/splice SNVs in AlphaGenome Atlas (UBERON:0002046)...", flush=True)

    valid_chroms = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
    uniq_df = uniq_df[uniq_df["chrom"].isin(valid_chroms)].reset_index(drop=True)
    vobjs = [genome.Variant(r["chrom"], int(r["pos"]), r["ref"], r["alt"]) for _, r in uniq_df.iterrows()]
    t_s = time.time()
    scored_map, n_skipped = score_variants_atlas_safe(ac, vobjs)
    print(f"  Atlas scored {len(scored_map)} variants ({n_skipped} ref-mismatch skipped) in {time.time() - t_s:.1f}s!", flush=True)

    # Attach Atlas scores (including target-gene specific RNA & splice!)
    cols_add = [
        "atlas_avi", "atlas_atac",
        "atlas_rna_maxabs", "atlas_rna_top_gene", "atlas_target_gene_rna",
        "atlas_splice_site_maxabs", "atlas_splice_site_top_gene", "atlas_target_splice_site",
        "atlas_splice_usage_maxabs", "atlas_splice_usage_top_gene", "atlas_target_splice_usage",
    ]
    for c in cols_add:
        uniq_df[c] = np.nan if not c.endswith("gene") else ""

    for idx, r in uniq_df.iterrows():
        sc = scored_map.get(r["var_key"], {})
        if not sc:
            continue
        g = r["gene"]
        uniq_df.at[idx, "atlas_avi"] = sc.get("atlas_avi", np.nan)
        uniq_df.at[idx, "atlas_atac"] = sc.get("atlas_atac", np.nan)
        uniq_df.at[idx, "atlas_rna_maxabs"] = sc.get("atlas_rna_maxabs", np.nan)
        uniq_df.at[idx, "atlas_rna_top_gene"] = sc.get("atlas_rna_top_gene", "")
        uniq_df.at[idx, "atlas_target_gene_rna"] = sc.get("_by_gene_rna", {}).get(g, np.nan)
        uniq_df.at[idx, "atlas_splice_site_maxabs"] = sc.get("atlas_splice_site_maxabs", np.nan)
        uniq_df.at[idx, "atlas_splice_site_top_gene"] = sc.get("atlas_splice_site_top_gene", "")
        uniq_df.at[idx, "atlas_target_splice_site"] = sc.get("_by_gene_splice_site", {}).get(g, np.nan)
        uniq_df.at[idx, "atlas_splice_usage_maxabs"] = sc.get("atlas_splice_usage_maxabs", np.nan)
        uniq_df.at[idx, "atlas_splice_usage_top_gene"] = sc.get("atlas_splice_usage_top_gene", "")
        uniq_df.at[idx, "atlas_target_splice_usage"] = sc.get("_by_gene_splice_usage", {}).get(g, np.nan)

    uniq_df["composite_atlas_impact"] = (
        uniq_df["atlas_avi"].abs().fillna(0.0)
        + uniq_df["atlas_atac"].abs().fillna(0.0)
        + uniq_df["atlas_splice_site_maxabs"].abs().fillna(0.0)
        + uniq_df["atlas_splice_usage_maxabs"].abs().fillna(0.0)
    )
    uniq_df = uniq_df.sort_values(["n_tumors_total", "composite_atlas_impact"], ascending=[False, False]).reset_index(drop=True)
    uniq_df.to_csv(scored_csv, index=False)

    print("  --- TOP 20 REAL THYROID TUMOR NON-CODING / SPLICE MUTATIONS (823 TUMORS, ATLAS-SCORED) ---")
    print(
        uniq_df[
            ["gene", "mutationType", "proteinChange", "var_key", "n_tumors_total", "n_gatci_atc", "n_mskcc_pdtc_atc", "n_tcga_ptc", "atlas_avi", "atlas_atac", "atlas_splice_site_maxabs", "atlas_splice_usage_maxabs"]
        ].head(20).to_string(index=False),
        flush=True,
    )

    # Clinical OS survival for recurrent non-coding/splice mutated genes in GATCI 2024 (n=190 ATC) & MSKCC (n=117 PDTC/ATC)
    surv_rows = []
    for cname, st_id in [("GATCI_2024_ATC", "thyroid_gatci_2024"), ("MSKCC_2016_PDTC_ATC", "thyroid_mskcc_2016")]:
        clin = fetch_json(
            f"https://www.cbioportal.org/api/studies/{st_id}/clinical-data?clinicalDataType=PATIENT&pageSize=20000",
            timeout=45,
        )
        cp = pd.DataFrame(clin).pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")
        if "OS_MONTHS" not in cp.columns or "OS_STATUS" not in cp.columns:
            continue
        cp = cp.dropna(subset=["OS_MONTHS", "OS_STATUS"])
        times = pd.to_numeric(cp["OS_MONTHS"], errors="coerce").values
        events = cp["OS_STATUS"].astype(str).str.startswith("1").values.astype(int)
        sub_m = mdf[mdf["cohort"] == cname]
        # Test all genes with >= 3 non-coding/splice patients in this cohort
        g_pats = sub_m.groupby("gene")["patientId"].apply(set).to_dict()
        for g, pset in sorted(g_pats.items(), key=lambda x: -len(x[1])):
            if len(pset) < 3:
                continue
            is_mut = np.array([pid in pset for pid in cp.index], dtype=bool)
            if is_mut.sum() < 3 or (~is_mut).sum() < 5:
                continue
            stat, p, oe, med_mut = logrank_test(times, events, is_mut)
            med_wt = float(np.nanmedian(times[~is_mut]))
            surv_rows.append(
                {
                    "cohort": cname,
                    "gene_noncoding_splice": g,
                    "n_mut": int(is_mut.sum()),
                    "n_wt": int((~is_mut).sum()),
                    "median_os_mut_months": round(med_mut, 2) if np.isfinite(med_mut) else np.nan,
                    "median_os_wt_months": round(med_wt, 2) if np.isfinite(med_wt) else np.nan,
                    "logrank_stat": round(stat, 3),
                    "logrank_p": float(p),
                    "direction": "MUT=WORSE" if oe > 0 else "MUT=BETTER",
                }
            )
    surv_df = pd.DataFrame(surv_rows).sort_values("logrank_p") if surv_rows else pd.DataFrame()
    surv_df.to_csv(surv_csv, index=False)
    if len(surv_df):
        print("\n  --- CLINICAL OVERALL SURVIVAL FOR RECURRENT NON-CODING / SPLICE MUTATIONS ---")
        print(surv_df.head(12).to_string(index=False), flush=True)

    # Summarize target-gene coverage audit honestly (coding vs noncoding hits on PAX8/CD276/PLAUR/B2M/etc.)
    ah_df = pd.DataFrame(audit_hits)
    gene_audit = {}
    for g in sorted(audit_genes):
        sub = ah_df[ah_df["gene"] == g] if len(ah_df) else pd.DataFrame()
        gene_audit[g] = {
            "total_hits_all_cohorts": int(len(sub)),
            "by_type": sub["mutationType"].value_counts().to_dict() if len(sub) else {},
            "by_cohort": sub["cohort"].value_counts().to_dict() if len(sub) else {},
        }
    audit_payload = {"cohort_counts": cohort_counts, "n_atlas_ref_skipped": n_skipped, "target_gene_somatic_audit": gene_audit}
    audit_json.write_text(json.dumps(audit_payload, indent=2), encoding="utf-8")
    return uniq_df, surv_df, audit_payload


# ---------------------------------------------------------------------------
# Module 4: Patient-Conditioned AlphaGenome 2 Verification (24 Real Patients x Top 8 Variants)
# ---------------------------------------------------------------------------
def run_module4_patient_conditioned_ag2(
    real_prom_df: pd.DataFrame,
    somatic_df: pd.DataFrame,
    max_workers: int = 4,
    force: bool = False,
) -> pd.DataFrame:
    out_csv = OUT_DIR / "EXPLORATORY_study4b_patient_conditioned_variants.csv"
    if out_csv.exists() and not force:
        print("\n=== MODULE 4: Reusing cached Patient-Conditioned AG2 Variant CSV ===", flush=True)
        return pd.read_csv(out_csv)

    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY is not set.")

    # Select 8 high-impact variants BEYOND TERT C228T/C250T (plus TERT C228T as direct calibration reference!):
    #   A) 4 real thyroid tumor somatic non-coding/splice variants from Module 3:
    #      1. Top EIF1AX A113_splice (most recurrent splice mutation in thyroid cancer!)
    #      2. Real MSKCC B2M Splice_Site (direct genetic MHC-I immune-escape switch!)
    #      3. Real MSKCC CD276 Translation_Start_Site (if SNV) OR #1 highest-Atlas GATCI ATC splice/noncoding variant
    #      4. #1 highest-Atlas-scored GATCI ATC non-TERT/non-EIF1AX splice or regulatory variant!
    #   B) 4 top real cataloged (dbSNP/ClinVar/COSMIC) promoter/enhancer switches from Module 2:
    #      5. #1 real human variant in PAX8 promoter or PAX8 -26.7 kb enhancer
    #      6. #1 real human variant in B2M promoter
    #      7. #1 real human variant in CD276 promoter
    #      8. #1 real human variant in PLAUR promoter
    #   C) Calibration positive control: TERT C228T (chr5:1295113:G>A)
    picked: list[dict[str, Any]] = [
        {
            "label": "TERT_C228T_ctrl",
            "category": "POSITIVE_CONTROL",
            "gene": "TERT",
            "chrom": "chr5",
            "pos": 1295113,
            "ref": "G",
            "alt": "A",
            "source_info": "MSKCC_TERT_5Flank_n49",
            "is_splice": False,
        }
    ]
    seen_keys = {"chr5:1295113:G>A"}

    def _add_somatic(sub: pd.DataFrame, label_prefix: str, category: str) -> None:
        for _, r in sub.iterrows():
            vk = r["var_key"]
            if vk in seen_keys:
                continue
            seen_keys.add(vk)
            picked.append(
                {
                    "label": f"{label_prefix}_{r['gene']}_{r['mutationType']}",
                    "category": category,
                    "gene": str(r["gene"]),
                    "chrom": str(r["chrom"]),
                    "pos": int(r["pos"]),
                    "ref": str(r["ref"]),
                    "alt": str(r["alt"]),
                    "source_info": f"n={int(r['n_tumors_total'])}({r['cohorts']})",
                    "is_splice": "Splice" in str(r["mutationType"]),
                }
            )
            return

    # 1. Top EIF1AX splice (recurrent across GATCI + MSKCC + TCGA!)
    _add_somatic(somatic_df[(somatic_df["gene"] == "EIF1AX") & (somatic_df["atlas_avi"].notna())], "SOMATIC_EIF1AX", "REAL_THYROID_SOMATIC")
    # 2. Real B2M splice (direct genetic MHC-I immune escape!)
    _add_somatic(somatic_df[(somatic_df["gene"] == "B2M") & (somatic_df["atlas_avi"].notna())], "SOMATIC_B2M", "REAL_THYROID_SOMATIC")
    # 3. Real CD276 Translation_Start_Site (M1? loss of start codon!)
    cd_som = somatic_df[(somatic_df["gene"] == "CD276") & (somatic_df["atlas_avi"].notna())]
    if len(cd_som):
        _add_somatic(cd_som, "SOMATIC_CD276", "REAL_THYROID_SOMATIC")
    # 4. Top PTEN splice (classic thyroid tumor suppressor, Atlas AVI=2.13, splice=0.996!) or top recurrent GATCI splice
    pten_som = somatic_df[(somatic_df["gene"] == "PTEN") & (somatic_df["atlas_avi"].notna())].sort_values("composite_atlas_impact", ascending=False)
    if len(pten_som):
        _add_somatic(pten_som, "SOMATIC_PTEN", "REAL_THYROID_SOMATIC")
    else:
        gatci_top = somatic_df[
            (somatic_df["n_gatci_atc"] >= 1)
            & (~somatic_df["gene"].isin(["TERT", "EIF1AX", "B2M", "CD276"]))
            & (somatic_df["atlas_avi"].notna())
        ].sort_values("composite_atlas_impact", ascending=False)
        _add_somatic(gatci_top, "SOMATIC_GATCI", "REAL_THYROID_SOMATIC")

    # 5-9. Top real human cataloged variants in PAX8, FOXE1, B2M, CD276, PLAUR regulatory elements!
    for elem_filter, lbl in [
        (["PAX8_promoter", "PAX8_enh_-26.7kb"], "PROM_PAX8"),
        (["FOXE1_promoter"], "PROM_FOXE1"),
        (["B2M_promoter"], "PROM_B2M"),
        (["CD276_promoter"], "PROM_CD276"),
        (["PLAUR_promoter"], "PROM_PLAUR"),
    ]:
        sub = real_prom_df[real_prom_df["element"].isin(elem_filter)].sort_values("rank_impact", ascending=False)
        for _, r in sub.iterrows():
            vk = r["var_key"]
            if vk in seen_keys:
                continue
            seen_keys.add(vk)
            picked.append(
                {
                    "label": f"{lbl}_{r['variant_id']}",
                    "category": "REAL_CATALOGED_CIS_SWITCH",
                    "gene": str(r["gene"]),
                    "chrom": str(r["chrom"]),
                    "pos": int(r["pos"]),
                    "ref": str(r["ref"]),
                    "alt": str(r["alt"]),
                    "source_info": f"{r['element']}:{r['variant_id']}({r['source']},rel={int(r['rel_to_center_bp'])}bp)",
                    "is_splice": False,
                }
            )
            break

    print(f"\n=== MODULE 4: Patient-Conditioned AG2 Verification on {len(picked)} Variants x 24 Real Human Patients ===", flush=True)
    for p in picked:
        print(f"  - {p['label']:32s} | {p['chrom']}:{p['pos']}:{p['ref']}>{p['alt']} | {p['source_info']}", flush=True)

    # Load 24 real human patients (5 Normal, 6 PTC, 8 GSE19 ATC, 5 MD Anderson Ext_ATC) & strictly mask ALL target genes!
    import pickle

    _, sym_to_col, ensg_names, sym_names = load_gene_metadata()
    cond_pkl = SCRATCH_S4 / "cond37_raw_adatas.pkl"
    if cond_pkl.exists():
        with open(cond_pkl, "rb") as f:
            gse19_raw_adatas, ext_cond_raw_adatas = pickle.load(f)
        print(f"  Loaded cached conditioning AnnDatas from {cond_pkl.name}.", flush=True)
    else:
        data = load_all_cohorts_and_71k_surfaceome(sym_to_col, ensg_names, sym_names)
        gse19_raw_adatas, ext_cond_raw_adatas = data["gse19_raw_adatas"], data["ext_cond_raw_adatas"]
        with open(cond_pkl, "wb") as f:
            pickle.dump((gse19_raw_adatas, ext_cond_raw_adatas), f)

    mask_genes = sorted({p["gene"] for p in picked} | {"PAX8", "FOXE1", "B2M", "CD276", "PLAUR", "TERT"})
    loci = fetch_ensembl_loci(mask_genes)
    var_set = set(ensg_names)
    mask_ensgs = {l["ensembl_id"] for l in loci if l["ensembl_id"] in var_set}
    print(f"  Strictly masking {len(mask_ensgs)} Ensembl IDs across all 24 patients (assert masked_umi_sum == 0)...", flush=True)

    states24: list[tuple[str, str, int, ad.AnnData]] = []
    for sp in PRIMARY_COHORT:
        pid = sp["patient_id"]
        sc = {"Normal": 0, "PTC": 1, "ATC": 2}[sp["group"]]
        states24.append((pid, sp["group"], sc, mask_arbitrary_ensgs(gse19_raw_adatas[pid], mask_ensgs)))
    for eid, _ in EXTERNAL_ATC_FILES:
        states24.append((eid, "Ext_ATC", 3, mask_arbitrary_ensgs(ext_cond_raw_adatas[eid], mask_ensgs)))

    client = dna_client.create(api_key)
    KEY_TFS = ["PAX8", "GABPA", "ETS1", "ELF1", "RFX5", "RFX1", "IRF1", "RELA", "FOSL1", "TEAD4", "SP1", "CTCF", "MYC", "EP300", "EZH2"]

    rows = []
    for vidx, pv in enumerate(picked, 1):
        t_v = time.time()
        vobj = genome.Variant(pv["chrom"], pv["pos"], pv["ref"], pv["alt"])
        iv = vobj.reference_interval.resize(dna_client.SEQUENCE_LENGTH_100KB)
        vsc = [
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_ATAC"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_GENE_EXPRESSION"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["CHIP_HISTONE"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["CHIP_TF"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SPLICE_SITES"],
            variant_scorers.RECOMMENDED_VARIANT_SCORERS["SPLICE_SITE_USAGE"],
        ]

        def _score_one(st):
            pid, grp, sc, adm = st
            vout = api_call_with_retry(
                client.score_variant,
                interval=iv,
                variant=vobj,
                variant_scorers=vsc,
                cell_conditioning=adm,
                cell_condition_name=f"{pid}_s4b",
                sleep_after=0.05,
            )
            tidy = variant_scorers.tidy_scores(vout)
            rec: dict[str, Any] = {
                "variant_label": pv["label"],
                "category": pv["category"],
                "target_gene": pv["gene"],
                "var_key": _var_key(vobj),
                "source_info": pv["source_info"],
                "patient_id": pid,
                "group": grp,
                "stage_code": sc,
                "strictly_masked_targets": True,
            }
            # SC_ATAC
            sub_a = tidy[tidy["output_type"] == "SC_ATAC"]["raw_score"]
            rec["sc_atac_score"] = float(sub_a.mean()) if len(sub_a) else np.nan

            # SC_GENE_EXPRESSION (exact target gene + max-abs gene in window)
            sub_g = tidy[tidy["output_type"] == "SC_GENE_EXPRESSION"]
            if len(sub_g) and "gene_name" in sub_g.columns:
                tg = sub_g[sub_g["gene_name"] == pv["gene"]]["raw_score"]
                rec["sc_expr_target_gene"] = float(tg.mean()) if len(tg) else np.nan
                by_g = sub_g.groupby("gene_name")["raw_score"].mean()
                if len(by_g):
                    top_g = str(by_g.abs().idxmax())
                    rec["sc_expr_top_gene"] = top_g
                    rec["sc_expr_top_score"] = float(by_g[top_g])
            else:
                rec["sc_expr_target_gene"] = np.nan
                rec["sc_expr_top_gene"] = ""
                rec["sc_expr_top_score"] = np.nan

            # CHIP_HISTONE
            sub_h = tidy[tidy["output_type"] == "CHIP_HISTONE"]
            for hm in ["H3K27ac", "H3K4me3", "H3K27me3"]:
                s = sub_h[sub_h["histone_mark"] == hm]["raw_score"] if len(sub_h) else pd.Series(dtype=float)
                rec[f"hist_{hm}"] = float(s.mean()) if len(s) else np.nan

            # CHIP_TF (top gained, top lost, and key TFs)
            sub_t = tidy[tidy["output_type"] == "CHIP_TF"]
            if len(sub_t):
                tf_by_sym = sub_t.groupby("transcription_factor")["raw_score"].mean()
                rec["top_gained_tf"] = str(tf_by_sym.idxmax())
                rec["top_gained_tf_score"] = float(tf_by_sym.max())
                rec["top_lost_tf"] = str(tf_by_sym.idxmin())
                rec["top_lost_tf_score"] = float(tf_by_sym.min())
                for kt in KEY_TFS:
                    rec[f"tf_{kt}"] = float(tf_by_sym.get(kt, np.nan))
            else:
                rec["top_gained_tf"] = ""
                rec["top_gained_tf_score"] = np.nan
                rec["top_lost_tf"] = ""
                rec["top_lost_tf_score"] = np.nan

            # SPLICE_SITES & SPLICE_SITE_USAGE
            for stype, col_p in [("SPLICE_SITES", "splice_site"), ("SPLICE_SITE_USAGE", "splice_usage")]:
                sub_s = tidy[tidy["output_type"] == stype]
                if len(sub_s):
                    if "gene_name" in sub_s.columns:
                        ts = sub_s[sub_s["gene_name"] == pv["gene"]]["raw_score"]
                        rec[f"{col_p}_target"] = float(ts.iloc[np.argmax(np.abs(ts.values))]) if len(ts) else np.nan
                    else:
                        rec[f"{col_p}_target"] = np.nan
                    vals = sub_s["raw_score"].values
                    rec[f"{col_p}_maxabs"] = float(vals[np.argmax(np.abs(vals))])
                else:
                    rec[f"{col_p}_target"] = np.nan
                    rec[f"{col_p}_maxabs"] = np.nan
            return rec

        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_score_one, st) for st in states24]
            for fut in concurrent.futures.as_completed(futs):
                rows.append(fut.result())
        print(f"  [{vidx}/{len(picked)}] {pv['label']:32s} x 24 patients done in {time.time() - t_v:.1f}s", flush=True)

    pc_df = pd.DataFrame(rows).sort_values(["variant_label", "stage_code", "patient_id"]).reset_index(drop=True)
    pc_df.to_csv(out_csv, index=False)

    print("\n  --- PATIENT-CONDITIONED AG2 VARIANT SUMMARY (13 ATC vs 5 Normal Thyroid) ---")
    for vl in [p["label"] for p in picked]:
        sub = pc_df[pc_df["variant_label"] == vl]
        sn = sub[sub["group"] == "Normal"]
        s13 = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        s19 = sub[sub["stage_code"].isin([0, 1, 2])]
        atac_n, atac_a = float(sn["sc_atac_score"].mean()), float(s13["sc_atac_score"].mean())
        expr_n, expr_a = float(sn["sc_expr_target_gene"].mean()), float(s13["sc_expr_target_gene"].mean())
        sp_n, sp_a = float(sn["splice_usage_maxabs"].mean()), float(s13["splice_usage_maxabs"].mean())
        p_atac = float(mannwhitneyu(s13["sc_atac_score"].dropna(), sn["sc_atac_score"].dropna()).pvalue) if sn["sc_atac_score"].notna().any() else 1.0
        rho_a = float(spearmanr(s19["stage_code"], s19["sc_atac_score"]).statistic) if s19["sc_atac_score"].notna().any() else np.nan
        top_g_tf = s13["top_gained_tf"].mode().iloc[0] if len(s13["top_gained_tf"].dropna()) else ""
        top_l_tf = s13["top_lost_tf"].mode().iloc[0] if len(s13["top_lost_tf"].dropna()) else ""
        print(
            f"  {vl:30s}: SC_ATAC Norm={atac_n:+.3f} -> ATC13={atac_a:+.3f} (ρ={rho_a:+.2f}, p={p_atac:.3g}) | "
            f"Expr Norm={expr_n:+.3f} -> ATC13={expr_a:+.3f} | SpliceUse={sp_a:+.3f} | +TF={top_g_tf} / -TF={top_l_tf}",
            flush=True,
        )
    return pc_df


def main() -> None:
    parser = argparse.ArgumentParser(description="EXPLORATORY Study #4B: Non-Coding Regulatory Mutation Discovery")
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--force-m3", action="store_true")
    args = parser.parse_args()

    api_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError("ALPHA_GENOME_API_KEY is not set.")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH_S4.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    ac = atlas.create(api_key)
    full_df, sw_df = run_module1_atlas_saturation(ac, force=args.force)
    real_csv = OUT_DIR / "EXPLORATORY_study4b_real_human_promoter_variants.csv"
    if real_csv.exists() and not args.force:
        print("\n=== MODULE 2: Reusing cached real human promoter variants CSV ===", flush=True)
        real_df = pd.read_csv(real_csv)
    else:
        real_df = run_module2_real_human_promoter_variants(full_df)
    somatic_df, surv_df, audit_payload = run_module3_823_tumors_somatic(ac, force=(args.force or args.force_m3))
    pc_df = run_module4_patient_conditioned_ag2(real_df, somatic_df, max_workers=args.max_workers, force=args.force)

    # Build concise structured summary JSON
    var_summaries = []
    for vl, sub in pc_df.groupby("variant_label", sort=False):
        sn = sub[sub["group"] == "Normal"]
        s13 = sub[sub["group"].isin(["ATC", "Ext_ATC"])]
        s19 = sub[sub["stage_code"].isin([0, 1, 2])]
        var_summaries.append(
            {
                "variant_label": vl,
                "category": str(sub["category"].iloc[0]),
                "target_gene": str(sub["target_gene"].iloc[0]),
                "var_key": str(sub["var_key"].iloc[0]),
                "source_info": str(sub["source_info"].iloc[0]),
                "sc_atac_norm": round(float(sn["sc_atac_score"].mean()), 4),
                "sc_atac_atc13": round(float(s13["sc_atac_score"].mean()), 4),
                "sc_atac_stage19_rho": round(float(spearmanr(s19["stage_code"], s19["sc_atac_score"]).statistic), 4),
                "sc_atac_mw_p": float(mannwhitneyu(s13["sc_atac_score"].dropna(), sn["sc_atac_score"].dropna()).pvalue),
                "sc_expr_target_norm": round(float(sn["sc_expr_target_gene"].mean()), 4) if sn["sc_expr_target_gene"].notna().any() else None,
                "sc_expr_target_atc13": round(float(s13["sc_expr_target_gene"].mean()), 4) if s13["sc_expr_target_gene"].notna().any() else None,
                "hist_H3K27ac_norm": round(float(sn["hist_H3K27ac"].mean()), 4),
                "hist_H3K27ac_atc13": round(float(s13["hist_H3K27ac"].mean()), 4),
                "splice_usage_norm": round(float(sn["splice_usage_maxabs"].mean()), 4) if sn["splice_usage_maxabs"].notna().any() else None,
                "splice_usage_atc13": round(float(s13["splice_usage_maxabs"].mean()), 4) if s13["splice_usage_maxabs"].notna().any() else None,
                "top_gained_tf_atc13": str(s13["top_gained_tf"].mode().iloc[0]) if len(s13["top_gained_tf"].dropna()) else "",
                "top_gained_tf_score_atc13": round(float(s13["top_gained_tf_score"].mean()), 4),
                "top_lost_tf_atc13": str(s13["top_lost_tf"].mode().iloc[0]) if len(s13["top_lost_tf"].dropna()) else "",
                "top_lost_tf_score_atc13": round(float(s13["top_lost_tf_score"].mean()), 4),
            }
        )

    summary = {
        "status": "EXPLORATORY_STUDY4B_NONCODING_REGULATORY",
        "cost_usd": 0.0,
        "ml_models_trained_on_ag2": 0,
        "strictly_masked_ag2": True,
        "n_atlas_saturation_snvs": int(len(full_df)),
        "n_elements_scanned": len(REGULATORY_ELEMENTS),
        "n_real_human_promoter_variants_matched": int(len(real_df)),
        "n_unique_somatic_noncoding_splice_snvs_823tumors": int(len(somatic_df)),
        "cohort_and_gene_audit": audit_payload,
        "top_somatic_noncoding_hits": somatic_df.head(15)[
            ["gene", "mutationType", "proteinChange", "var_key", "n_tumors_total", "n_gatci_atc", "n_mskcc_pdtc_atc", "n_tcga_ptc", "atlas_avi", "atlas_atac", "atlas_splice_site_maxabs", "atlas_splice_usage_maxabs"]
        ].to_dict(orient="records"),
        "patient_conditioned_ag2_variants": var_summaries,
        "noncoding_survival": surv_df.to_dict(orient="records") if len(surv_df) else [],
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    (OUT_DIR / "EXPLORATORY_study4b_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[DONE] Study #4B finished cleanly in {summary['elapsed_seconds']}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
