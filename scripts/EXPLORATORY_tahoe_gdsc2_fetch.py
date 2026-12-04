#!/usr/bin/env python3
"""EXPLORATORY ($0 CPU-only): Fetch real lab-measured Tahoe-100M pseudobulk differential expression
across ALL ID-verified Tahoe cell lines x structure-verified GDSC2 drugs at 5.0 uM (matching CellGemma)
AND dose-matched lower concentrations (0.05 / 0.5 uM for potent drugs with GDSC2 MAX_CONC < 1.5 uM).

Uses a thread-local requests.Session HTTP byte-range reader with 4 MB read-ahead caching (zero fsspec/aiohttp
event-loop contention), strict socket timeouts, and per-shard checkpointing in scratch outside git.
Writes compact concordance & per-(line, drug, conc) frozen-S1 + Hallmark tables to
results/EXPLORATORY_tahoe_gdsc2_ceiling/.

Strictly labelled EXPLORATORY; touches ZERO frozen files.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import io
import json
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests
from rdkit import Chem
from rdkit.Chem import inchi

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707/scratch/tahoe_gdsc2_cache"
)
SHARD_CACHE_DIR = SCRATCH / "shard_cache_v1"
OUT_DIR = ROOT / "results/EXPLORATORY_tahoe_gdsc2_ceiling"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SHARD_CACHE_DIR.mkdir(parents=True, exist_ok=True)

TAHOE_BASE_URL = (
    "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/"
    "metadata/pseudobulk_differential_expression/"
)
READ_COLS = [
    "gene_name",
    "log2FoldChange",
    "padj",
    "drug",
    "Cell_Name_Vevo",
    "concentration",
    "plate",
]
EXPECTED_CONTROLS_SHA256 = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
EXPECTED_FROZEN = {
    "scripts/score_cellgemma_outputs.py": "3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05",
    "data/genesets/preregistered_genesets_frozen.json": "e7b2bed870af05d13dae381d78db6eb7b9188204f25480b236ccd996b7f01176",
}

_TLS = threading.local()


def get_session() -> requests.Session:
    sess = getattr(_TLS, "sess", None)
    if sess is None:
        sess = requests.Session()
        adapter = requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=4)
        sess.mount("https://", adapter)
        sess.mount("http://", adapter)
        _TLS.sess = sess
    return sess


class VirtualRangeFile(io.RawIOBase):
    """In-memory seekable view over exact fetched HTTP byte spans of a remote Parquet file."""

    def __init__(self, size: int, spans: list[tuple[int, bytes]]):
        self.size = size
        self.spans = spans
        self.pos = 0

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        else:
            raise ValueError(f"Unsupported whence: {whence}")
        self.pos = max(0, min(self.pos, self.size))
        return self.pos

    def tell(self) -> int:
        return self.pos

    def read(self, n: int = -1) -> bytes:
        if self.pos >= self.size:
            return b""
        end = self.size if (n is None or n < 0) else min(self.size, self.pos + n)
        for s, buf in self.spans:
            if s <= self.pos and end <= s + len(buf):
                out = buf[self.pos - s : end - s]
                self.pos = end
                return out
        raise IOError(f"Missing byte range {self.pos}..{end}")

    def readinto(self, b) -> int:
        data = self.read(len(b))
        n = len(data)
        b[:n] = data
        return n


def read_parquet_row_groups_exact(url: str, rgs: list[int], cols: list[str], timeout: float = 30.0):
    """Fetch Parquet footer once, then issue 1-3 coalesced HTTP Range GETs for ONLY the exact
    compressed column-chunk spans of the requested row groups and columns."""
    sess = get_session()
    r = sess.head(url, allow_redirects=True, timeout=timeout)
    r.raise_for_status()
    cdn_url = r.url
    size = int(r.headers["Content-Length"])

    # Fetch last 6.5 MB in one request (Tahoe footers are ~5.8 MB)
    tail_len = min(size, 6_815_744)
    tail_start = size - tail_len
    r_foot = sess.get(cdn_url, headers={"Range": f"bytes={tail_start}-{size - 1}"}, timeout=timeout)
    r_foot.raise_for_status()
    foot_buf = r_foot.content
    assert len(foot_buf) == tail_len and foot_buf[-4:] == b"PAR1"
    flen = int.from_bytes(foot_buf[-8:-4], "little")
    foot_need_start = size - 8 - flen
    if foot_need_start < tail_start:
        # Rare >6.5 MB footer: fetch exact remaining prefix
        r_pre = sess.get(cdn_url, headers={"Range": f"bytes={foot_need_start}-{tail_start - 1}"}, timeout=timeout)
        r_pre.raise_for_status()
        foot_buf = r_pre.content + foot_buf
        tail_start = foot_need_start

    pf0 = pq.ParquetFile(VirtualRangeFile(size, [(tail_start, foot_buf)]))
    md = pf0.metadata
    col_set = set(cols)
    intervals = []
    for g in rgs:
        rg = md.row_group(g)
        for ci in range(rg.num_columns):
            col = rg.column(ci)
            if col.path_in_schema in col_set:
                off = col.dictionary_page_offset if col.has_dictionary_page else col.data_page_offset
                intervals.append((off, off + col.total_compressed_size))
    intervals.sort()
    merged: list[tuple[int, int]] = []
    for s, e in intervals:
        if merged and s <= merged[-1][1] + 512 * 1024:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))

    spans: list[tuple[int, bytes]] = [(tail_start, foot_buf)]
    for s, e in merged:
        if s >= tail_start and e <= size:
            continue
        r_d = sess.get(cdn_url, headers={"Range": f"bytes={s}-{e - 1}"}, timeout=timeout)
        r_d.raise_for_status()
        buf = r_d.content
        assert len(buf) == e - s, f"Short range read: got {len(buf)} expected {e - s}"
        spans.append((s, buf))

    pf1 = pq.ParquetFile(VirtualRangeFile(size, spans))
    return pf1.read_row_groups(rgs, columns=cols)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_frozen_scorer_and_genesets():
    for rel, exp in EXPECTED_FROZEN.items():
        got = sha256_file(ROOT / rel)
        assert got == exp, f"Frozen SHA-256 mismatch: {rel}"
    spec = importlib.util.spec_from_file_location("frozen_scorer", str(ROOT / "scripts/score_cellgemma_outputs.py"))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    gs_json = json.loads((ROOT / "data/genesets/preregistered_genesets_frozen.json").read_text(encoding="utf-8"))
    hallmark_sets = {}
    gmt_path = ROOT / "data/genesets/h.all.v2024.1.Hs.symbols.gmt"
    if gmt_path.exists():
        for line in gmt_path.read_text(encoding="utf-8").splitlines():
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                hallmark_sets[parts[0]] = {g.upper() for g in parts[2:] if g}
    return mod, gs_json["sets"], hallmark_sets


def load_tahoe_universe() -> tuple[list[str], dict[str, int]]:
    p = ROOT / "data/cellgemma_assets/controls_sample.json"
    assert sha256_file(p) == EXPECTED_CONTROLS_SHA256
    genes = [g.upper() for g in json.loads(p.read_text(encoding="utf-8"))["tahoe"]["genes"]]
    assert len(genes) == 19720 and len(set(genes)) == 19720
    return genes, {g: i for i, g in enumerate(genes)}


def build_verified_concordance() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    gdsc = pd.read_parquet(ROOT / "data/gdsc/GDSC2_8.5.parquet")
    ml = pd.read_csv(SCRATCH / "model_list_20261013.csv", low_memory=False)
    idx = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz")
    idx["tahoe_drug"] = idx["drug"].astype(str).str.strip()

    tlines = (
        idx[["Cell_Name_Vevo", "Cell_ID_DepMap"]]
        .dropna(subset=["Cell_ID_DepMap"])
        .drop_duplicates()
        .sort_values("Cell_Name_Vevo")
    )
    ml_clean = (
        ml[["model_id", "model_name", "BROAD_ID", "tissue", "cancer_type"]]
        .dropna(subset=["BROAD_ID"])
        .drop_duplicates("BROAD_ID")
    )
    line_map = tlines.merge(ml_clean, left_on="Cell_ID_DepMap", right_on="BROAD_ID", how="inner")
    gdsc_sids = set(gdsc["SANGER_MODEL_ID"].dropna().unique())
    line_map = line_map[line_map["model_id"].isin(gdsc_sids)].rename(columns={"model_id": "SANGER_MODEL_ID"}).reset_index(drop=True)

    dr = pd.read_parquet(ROOT / "data/seen_sets/tahoe_drug_metadata.parquet")
    dr = dr[dr["drug"] != "DMSO_TF"].copy()
    dr["tahoe_drug"] = dr["drug"].astype(str).str.strip()
    dr["cid_int"] = pd.to_numeric(dr["pubchem_cid"], errors="coerce")

    def ik_parts(smi):
        if not isinstance(smi, str) or not smi.strip():
            return (None, None)
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return (None, None)
        frags = Chem.GetMolFrags(m, asMols=True)
        f = max(frags, key=lambda x: x.GetNumHeavyAtoms())
        k = inchi.MolToInchiKey(f)
        return (k[:14], k) if k else (None, None)

    parts = dr["canonical_smiles"].map(ik_parts)
    dr["ik14"] = [x[0] for x in parts]
    dr["ik_full"] = [x[1] for x in parts]
    norm = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())
    dr["base_norm"] = dr["tahoe_drug"].str.replace(r"\s*\([^)]*\)\s*$", "", regex=True).map(norm)

    idx_5_counts = idx[np.isclose(idx["concentration"], 5.0, atol=1e-3)].groupby("tahoe_drug")["n_cells_trt"].sum().to_dict()
    dr["n_cells_5uM_total"] = dr["tahoe_drug"].map(lambda d: int(idx_5_counts.get(d, 0)))

    cand = pd.read_csv(ROOT / "data/panel/candidates_annotated.csv")
    cand2 = cand[cand["DATASET"] == "GDSC2"].copy()
    cand2["cid_int"] = pd.to_numeric(cand2["pubchem_cid"], errors="coerce")
    cand2["name_norm"] = cand2["DRUG_NAME"].map(norm)
    cand2["ik_full"] = cand2["pubchem_inchikey"].fillna(cand2["INCHI_KEY"]).astype(str).str.strip()

    panel = pd.read_csv(ROOT / "drug_panel.csv")
    panel_ids = set(panel[panel["gdsc_dataset"] == "GDSC2"]["gdsc_drug_id"].astype(int))
    a549_24_ids = set(pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv")["gdsc_drug_id"].astype(int))

    drug_rows = []
    for _, r in cand2.iterrows():
        hit = pd.DataFrame()
        rule = ""
        if pd.notna(r["cid_int"]):
            hit = dr[dr["cid_int"] == r["cid_int"]]
            if len(hit):
                rule = "pubchem_cid"
        if not len(hit) and isinstance(r["ik_full"], str) and len(r["ik_full"]) == 27:
            hit = dr[dr["ik_full"] == r["ik_full"]]
            if len(hit):
                rule = "ik_full"
        if not len(hit) and pd.notna(r["ik14"]):
            ch = dr[dr["ik14"] == r["ik14"]]
            if len(ch) == 1:
                hit = ch
                rule = "ik14_unique"
            elif len(ch) > 1:
                en = ch[ch["base_norm"] == r["name_norm"]]
                if len(en):
                    hit = en
                    rule = "ik14+name"
        if len(hit):
            hit = hit.sort_values(["n_cells_5uM_total", "tahoe_drug"], ascending=[False, True])
            if int(r["DRUG_ID"]) == 1372 and "Trametinib (DMSO_TF solvate)" in set(hit["tahoe_drug"]):
                h = hit[hit["tahoe_drug"] == "Trametinib (DMSO_TF solvate)"].iloc[0]
            else:
                h = hit.iloc[0]
            drug_rows.append(
                dict(
                    gdsc_drug_id=int(r["DRUG_ID"]),
                    gdsc_drug_name=str(r["DRUG_NAME"]),
                    tahoe_drug=str(h["tahoe_drug"]),
                    match_rule=rule,
                    pathway=str(r["pathway"]),
                    putative_target=str(r["putative_target"]),
                    gdsc_max_conc_uM=float(r["max_conc_uM"]) if pd.notna(r["max_conc_uM"]) else np.nan,
                    in_thyroid_panel_142=int(int(r["DRUG_ID"]) in panel_ids),
                    in_a549_prereg3_24=int(int(r["DRUG_ID"]) in a549_24_ids),
                )
            )

    seen_dids = {d["gdsc_drug_id"] for d in drug_rows}
    for did, dname, tdrug in [(1502, "Bicalutamide", "Bicalutamide"), (1806, "Oxaliplatin", "Oxaliplatin")]:
        if did not in seen_dids and tdrug in set(dr["tahoe_drug"]):
            sub_g = gdsc[gdsc["DRUG_ID"] == did]
            if len(sub_g):
                drug_rows.append(
                    dict(
                        gdsc_drug_id=did,
                        gdsc_drug_name=dname,
                        tahoe_drug=tdrug,
                        match_rule="exact_name_extra_gdsc2",
                        pathway=str(sub_g["PATHWAY_NAME"].dropna().iloc[0]) if sub_g["PATHWAY_NAME"].notna().any() else "",
                        putative_target=str(sub_g["PUTATIVE_TARGET"].dropna().iloc[0]) if sub_g["PUTATIVE_TARGET"].notna().any() else "",
                        gdsc_max_conc_uM=float(sub_g["MAX_CONC"].median()),
                        in_thyroid_panel_142=int(did in panel_ids),
                        in_a549_prereg3_24=int(did in a549_24_ids),
                    )
                )

    drug_map = pd.DataFrame(drug_rows).sort_values("gdsc_drug_name").reset_index(drop=True)

    sub_gdsc = gdsc[gdsc["DRUG_ID"].isin(set(drug_map["gdsc_drug_id"]))].copy()
    g_per_line_drug = (
        sub_gdsc.groupby(["SANGER_MODEL_ID", "DRUG_ID"], as_index=False)
        .agg(
            AUC=("AUC", "mean"),
            LN_IC50=("LN_IC50", "mean"),
            Z_SCORE=("Z_SCORE", "mean"),
            RMSE=("RMSE", "mean"),
            MAX_CONC=("MAX_CONC", "mean"),
            MIN_CONC=("MIN_CONC", "mean"),
            n_gdsc_curves=("AUC", "count"),
        )
    )
    drug_tot = g_per_line_drug.groupby("DRUG_ID", as_index=False).agg(
        auc_sum_all=("AUC", "sum"),
        auc_cnt_all=("AUC", "count"),
        ic50_sum_all=("LN_IC50", "sum"),
        ic50_cnt_all=("LN_IC50", "count"),
    )
    g_per_line_drug = g_per_line_drug.merge(drug_tot, on="DRUG_ID", how="left")
    g_per_line_drug["B1_mean_AUC_excl_line"] = (
        (g_per_line_drug["auc_sum_all"] - g_per_line_drug["AUC"]) / (g_per_line_drug["auc_cnt_all"] - 1)
    )
    g_per_line_drug["B1_mean_LN_IC50_excl_line"] = (
        (g_per_line_drug["ic50_sum_all"] - g_per_line_drug["LN_IC50"]) / (g_per_line_drug["ic50_cnt_all"] - 1)
    )

    gdsc_matched = (
        g_per_line_drug.merge(line_map, on="SANGER_MODEL_ID", how="inner")
        .merge(drug_map, left_on="DRUG_ID", right_on="gdsc_drug_id", how="inner")
    )

    def dose_matched_conc(max_c: float) -> float:
        if not np.isfinite(max_c):
            return 5.0
        if max_c <= 0.15:
            return 0.05
        if max_c < 1.5:
            return 0.5
        return 5.0

    gdsc_matched["dose_matched_conc"] = gdsc_matched["MAX_CONC"].map(dose_matched_conc)

    idx["conc_r"] = idx["concentration"].round(3)
    idx_best = (
        idx.sort_values(["Cell_Name_Vevo", "tahoe_drug", "conc_r", "n_cells_trt", "plate"], ascending=[True, True, True, False, True])
        .drop_duplicates(["Cell_Name_Vevo", "tahoe_drug", "conc_r"], keep="first")
        .copy()
    )

    jobs_5 = gdsc_matched.copy()
    jobs_5["target_conc"] = 5.0
    jobs_5["is_5uM_cohort"] = 1
    jobs_5["is_dose_matched_cohort"] = (np.isclose(jobs_5["dose_matched_conc"], 5.0)).astype(int)

    jobs_low = gdsc_matched[~np.isclose(gdsc_matched["dose_matched_conc"], 5.0)].copy()
    jobs_low["target_conc"] = jobs_low["dose_matched_conc"]
    jobs_low["is_5uM_cohort"] = 0
    jobs_low["is_dose_matched_cohort"] = 1

    jobs = pd.concat([jobs_5, jobs_low], ignore_index=True)
    jobs["conc_r"] = jobs["target_conc"].round(3)
    jobs = jobs.merge(
        idx_best[["Cell_Name_Vevo", "tahoe_drug", "conc_r", "plate", "n_cells_trt", "n_cells_ctrl", "shard", "rg_first", "rg_last"]],
        on=["Cell_Name_Vevo", "tahoe_drug", "conc_r"],
        how="inner",
    ).reset_index(drop=True)
    jobs["job_id"] = np.arange(len(jobs), dtype=int)
    return line_map, drug_map, jobs


def score_gene_lists(up: list[str], dn: list[str], scorer) -> dict:
    if len(up) < scorer.MIN_DIR or len(dn) < scorer.MIN_DIR:
        return dict(CD=np.nan, P=np.nan, S1=np.nan, P_alt=np.nan, S1_alt=np.nan, n_up=len(up), n_down=len(dn))
    U = up[: scorer.K]
    D = dn[: scorer.K]
    cd = scorer.frac(U, scorer.DEATH) - scorer.frac(D, scorer.DEATH)
    p = scorer.frac(D, scorer.PROL) - scorer.frac(U, scorer.PROL)
    pa = scorer.frac(D, scorer.PROL_ALT) - scorer.frac(U, scorer.PROL_ALT)
    return dict(CD=cd, P=p, S1=cd + p, P_alt=pa, S1_alt=cd + pa, n_up=len(up), n_down=len(dn))


def fetch_or_load_shard(
    shard: str,
    shard_jobs: list[dict],
    uni_map: dict[str, int],
    scorer,
    sub_sets: dict[str, np.ndarray],
) -> tuple[str, int, bool]:
    npz_path = SHARD_CACHE_DIR / f"{shard}.npz"
    json_path = SHARD_CACHE_DIR / f"{shard}.json"
    expected_ids = [int(j["job_id"]) for j in shard_jobs]
    if npz_path.exists() and json_path.exists():
        meta = json.loads(json_path.read_text(encoding="utf-8"))
        if [int(r["job_id"]) for r in meta] == expected_ids:
            return shard, len(expected_ids), True

    rgs = sorted({g for j in shard_jobs for g in range(int(j["rg_first"]), int(j["rg_last"]) + 1)})
    url = TAHOE_BASE_URL + shard
    tbl = None
    last_err = None
    for attempt in range(4):
        try:
            tbl = read_parquet_row_groups_exact(url, rgs, READ_COLS, timeout=30.0)
            break
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    if tbl is None:
        raise RuntimeError(f"Failed shard {shard} ({len(rgs)} rgs): {last_err}")

    df = tbl.to_pandas()
    df["drug_s"] = df["drug"].astype(str).str.strip()
    df["line_s"] = df["Cell_Name_Vevo"].astype(str).str.strip()
    df["plate_s"] = df["plate"].astype(str).str.strip()
    df["conc_r"] = df["concentration"].astype(float).round(3)
    df["gene_upper"] = df["gene_name"].astype(str).str.strip().str.upper()

    n_genes = len(uni_map)
    lfc_rows = np.zeros((len(shard_jobs), n_genes), dtype=np.float32)
    tks_rows = np.zeros((len(shard_jobs), n_genes), dtype=np.int8)
    tka_rows = np.zeros((len(shard_jobs), n_genes), dtype=np.int8)
    recs = []
    for k, j in enumerate(shard_jobs):
        sub = df[
            (df["drug_s"] == j["tahoe_drug"])
            & (df["line_s"] == j["Cell_Name_Vevo"])
            & (df["plate_s"] == str(j["plate"]).strip())
            & (df["conc_r"] == float(j["conc_r"]))
        ]
        g_idx = sub["gene_upper"].map(uni_map)
        valid = g_idx.notna()
        sub_v = sub.loc[valid]
        idx_arr = g_idx.loc[valid].astype(np.int32).to_numpy()
        lfc_arr = sub_v["log2FoldChange"].astype(np.float32).to_numpy()
        padj_arr = sub_v["padj"].astype(np.float32).to_numpy()

        lfc_vec = np.full(n_genes, np.nan, dtype=np.float32)
        lfc_vec[idx_arr] = lfc_arr

        fin_sig = np.isfinite(lfc_arr) & np.isfinite(padj_arr) & (padj_arr < 0.05)
        sig_genes = sub_v["gene_upper"].to_numpy()[fin_sig]
        sig_lfc = lfc_arr[fin_sig]
        pos_m = sig_lfc > 0
        neg_m = sig_lfc < 0
        up_sig = sig_genes[pos_m][np.argsort(-sig_lfc[pos_m])].tolist()
        dn_sig = sig_genes[neg_m][np.argsort(sig_lfc[neg_m])].tolist()
        r_sig = score_gene_lists(up_sig, dn_sig, scorer)

        fin_all = np.isfinite(lfc_arr)
        all_genes = sub_v["gene_upper"].to_numpy()[fin_all]
        all_lfc = lfc_arr[fin_all]
        p_all = all_lfc > 0
        n_all = all_lfc < 0
        up_all = all_genes[p_all][np.argsort(-all_lfc[p_all])[:120]].tolist()
        dn_all = all_genes[n_all][np.argsort(all_lfc[n_all])[:120]].tolist()
        r_all = score_gene_lists(up_all, dn_all, scorer)

        for g in up_sig[:100]:
            tks_rows[k, uni_map[g]] = 1
        for g in dn_sig[:100]:
            tks_rows[k, uni_map[g]] = -1
        for g in up_all[:100]:
            tka_rows[k, uni_map[g]] = 1
        for g in dn_all[:100]:
            tka_rows[k, uni_map[g]] = -1

        rec = {
            "job_id": int(j["job_id"]),
            "n_genes_matched": int(len(idx_arr)),
            "n_sig_de": int(fin_sig.sum()),
            "n_sig_up": int(pos_m.sum()),
            "n_sig_dn": int(neg_m.sum()),
            "median_abs_lfc_sig": float(np.median(np.abs(sig_lfc))) if len(sig_lfc) else np.nan,
            **{f"MeasSig_{kk}": vv for kk, vv in r_sig.items()},
            **{f"MeasAll_{kk}": vv for kk, vv in r_all.items()},
        }
        for sname, sidx in sub_sets.items():
            vals = lfc_vec[sidx]
            vals = vals[np.isfinite(vals)]
            rec[f"ContLFC_{sname}"] = float(np.mean(vals)) if len(vals) else np.nan
        rec["ContLFC_S1"] = rec.get("ContLFC_DEATH_STRESS", np.nan) - rec.get("ContLFC_PROLIF_HALLMARK", np.nan)
        recs.append(rec)

        lfc_clean = np.clip(np.nan_to_num(lfc_vec, nan=0.0, posinf=10.0, neginf=-10.0), -10.0, 10.0).astype(np.float32)
        lfc_rows[k] = lfc_clean

    tmp_npz = npz_path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp_npz, job_ids=np.array(expected_ids, dtype=np.int32), lfc=lfc_rows, topk_sig=tks_rows, topk_all=tka_rows)
    tmp_npz.replace(npz_path)
    tmp_json = json_path.with_suffix(".tmp.json")
    tmp_json.write_text(json.dumps(recs), encoding="utf-8")
    tmp_json.replace(json_path)
    return shard, len(expected_ids), False


def repair_straddling_rows(workers: int = 16) -> None:
    """Repair any fetched (line, drug, conc) rows with n_genes_matched < 19720 that straddled
    two adjacent Parquet shards by fetching all index chunks for that (line, drug, conc, plate)
    and recomputing exact scores and matrices."""
    scorer, frozen_sets, hallmark_sets = load_frozen_scorer_and_genesets()
    genes, uni_map = load_tahoe_universe()
    scores_csv = OUT_DIR / "EXPLORATORY_tahoe_gdsc2_measured_scores.csv"
    cache_npz = SCRATCH / "tahoe_gdsc2_matrices.npz"
    scores_df = pd.read_csv(scores_csv)
    z = np.load(cache_npz, allow_pickle=False)
    lfc_mat = z["lfc"].copy()
    topk_sig_mat = z["topk_sig"].copy()
    topk_all_mat = z["topk_all"].copy()
    assert np.array_equal(scores_df["job_id"].to_numpy(), z["job_id"])

    idx = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz")
    idx["tahoe_drug"] = idx["drug"].astype(str).str.strip()
    idx["conc_r"] = idx["concentration"].round(3)

    sub_sets_raw = {
        "DEATH_STRESS": set(frozen_sets["DEATH_STRESS"]),
        "PROLIF_HALLMARK": set(frozen_sets["PROLIF_HALLMARK"]),
        "PROLIF_WHITFIELD": set(frozen_sets["PROLIF_WHITFIELD"]),
    }
    for hname in [
        "HALLMARK_APOPTOSIS",
        "HALLMARK_P53_PATHWAY",
        "HALLMARK_DNA_REPAIR",
        "HALLMARK_E2F_TARGETS",
        "HALLMARK_G2M_CHECKPOINT",
        "HALLMARK_MYC_TARGETS_V1",
        "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
        "HALLMARK_HYPOXIA",
        "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    ]:
        if hname in hallmark_sets:
            sub_sets_raw[hname] = hallmark_sets[hname]
    sub_sets = {k: np.array([uni_map[g] for g in v if g in uni_map], dtype=np.int32) for k, v in sub_sets_raw.items()}

    low_df = scores_df[scores_df["n_genes_matched"] < 19720].copy()
    print(f"Repairing {len(low_df)} shard-straddling rows...", flush=True)
    if len(low_df) == 0:
        return

    def repair_one(row_dict: dict):
        jid = int(row_dict["job_id"])
        hits = idx[
            (idx["Cell_Name_Vevo"] == row_dict["Cell_Name_Vevo"])
            & (idx["tahoe_drug"] == row_dict["tahoe_drug"])
            & (idx["conc_r"] == round(float(row_dict["target_conc"]), 3))
            & (idx["plate"].astype(str).str.strip() == str(row_dict["plate"]).strip())
        ]
        dfs = []
        for _, h in hits.iterrows():
            rgs = list(range(int(h["rg_first"]), int(h["rg_last"]) + 1))
            tbl = read_parquet_row_groups_exact(TAHOE_BASE_URL + str(h["shard"]), rgs, READ_COLS, timeout=30.0)
            d = tbl.to_pandas()
            d = d[
                (d["drug"].astype(str).str.strip() == row_dict["tahoe_drug"])
                & (d["Cell_Name_Vevo"].astype(str).str.strip() == row_dict["Cell_Name_Vevo"])
                & (d["plate"].astype(str).str.strip() == str(row_dict["plate"]).strip())
                & (d["concentration"].astype(float).round(3) == round(float(row_dict["target_conc"]), 3))
            ]
            dfs.append(d)
        sub = pd.concat(dfs, ignore_index=True)
        sub["gene_upper"] = sub["gene_name"].astype(str).str.strip().str.upper()
        sub = sub.drop_duplicates("gene_upper", keep="first")
        g_idx = sub["gene_upper"].map(uni_map)
        valid = g_idx.notna()
        sub_v = sub.loc[valid]
        idx_arr = g_idx.loc[valid].astype(np.int32).to_numpy()
        lfc_arr = sub_v["log2FoldChange"].astype(np.float32).to_numpy()
        padj_arr = sub_v["padj"].astype(np.float32).to_numpy()

        n_genes = len(uni_map)
        lfc_vec = np.full(n_genes, np.nan, dtype=np.float32)
        lfc_vec[idx_arr] = lfc_arr

        fin_sig = np.isfinite(lfc_arr) & np.isfinite(padj_arr) & (padj_arr < 0.05)
        sig_genes = sub_v["gene_upper"].to_numpy()[fin_sig]
        sig_lfc = lfc_arr[fin_sig]
        pos_m = sig_lfc > 0
        neg_m = sig_lfc < 0
        up_sig = sig_genes[pos_m][np.argsort(-sig_lfc[pos_m])].tolist()
        dn_sig = sig_genes[neg_m][np.argsort(sig_lfc[neg_m])].tolist()
        r_sig = score_gene_lists(up_sig, dn_sig, scorer)

        fin_all = np.isfinite(lfc_arr)
        all_genes = sub_v["gene_upper"].to_numpy()[fin_all]
        all_lfc = lfc_arr[fin_all]
        p_all = all_lfc > 0
        n_all = all_lfc < 0
        up_all = all_genes[p_all][np.argsort(-all_lfc[p_all])[:120]].tolist()
        dn_all = all_genes[n_all][np.argsort(all_lfc[n_all])[:120]].tolist()
        r_all = score_gene_lists(up_all, dn_all, scorer)

        tks = np.zeros(n_genes, dtype=np.int8)
        tka = np.zeros(n_genes, dtype=np.int8)
        for g in up_sig[:100]:
            tks[uni_map[g]] = 1
        for g in dn_sig[:100]:
            tks[uni_map[g]] = -1
        for g in up_all[:100]:
            tka[uni_map[g]] = 1
        for g in dn_all[:100]:
            tka[uni_map[g]] = -1

        rec = {
            "n_genes_matched": int(len(idx_arr)),
            "n_sig_de": int(fin_sig.sum()),
            "n_sig_up": int(pos_m.sum()),
            "n_sig_dn": int(neg_m.sum()),
            "median_abs_lfc_sig": float(np.median(np.abs(sig_lfc))) if len(sig_lfc) else np.nan,
            **{f"MeasSig_{kk}": vv for kk, vv in r_sig.items()},
            **{f"MeasAll_{kk}": vv for kk, vv in r_all.items()},
        }
        for sname, sidx in sub_sets.items():
            vals = lfc_vec[sidx]
            vals = vals[np.isfinite(vals)]
            rec[f"ContLFC_{sname}"] = float(np.mean(vals)) if len(vals) else np.nan
        rec["ContLFC_S1"] = rec.get("ContLFC_DEATH_STRESS", np.nan) - rec.get("ContLFC_PROLIF_HALLMARK", np.nan)
        lfc_clean = np.clip(np.nan_to_num(lfc_vec, nan=0.0, posinf=10.0, neginf=-10.0), -10.0, 10.0).astype(np.float32)
        return jid, rec, lfc_clean, tks, tka

    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        res = list(ex.map(repair_one, low_df.to_dict("records")))
    for jid, rec, lfc_c, tks, tka in res:
        lfc_mat[jid] = lfc_c
        topk_sig_mat[jid] = tks
        topk_all_mat[jid] = tka
        for k, v in rec.items():
            scores_df.at[jid, k] = v

    scores_df.to_csv(scores_csv, index=False)
    np.savez_compressed(cache_npz, genes=np.array(genes), job_id=scores_df["job_id"].to_numpy(dtype=np.int32), lfc=lfc_mat, topk_sig=topk_sig_mat, topk_all=topk_all_mat)
    man_path = OUT_DIR / "EXPLORATORY_fetch_manifest.json"
    meta = json.loads(man_path.read_text(encoding="utf-8"))
    meta["straddling_rows_repaired"] = int(len(low_df))
    meta["n_genes_matched_min_after_repair"] = int(scores_df["n_genes_matched"].min())
    meta["scores_csv_sha256"] = sha256_file(scores_csv)
    meta["cache_npz_size_bytes"] = int(cache_npz.stat().st_size)
    man_path.write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    print(f"Repaired {len(low_df)} rows in {time.perf_counter()-t0:.1f}s | min n_genes_matched = {scores_df['n_genes_matched'].min()}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--limit-shards", type=int, default=0)
    ap.add_argument("--max-seconds", type=int, default=480)
    ap.add_argument("--repair-straddling", action="store_true")
    args = ap.parse_args()

    if args.repair_straddling:
        repair_straddling_rows(workers=args.workers)
        return

    scorer, frozen_sets, hallmark_sets = load_frozen_scorer_and_genesets()
    genes, uni_map = load_tahoe_universe()
    line_map, drug_map, jobs = build_verified_concordance()

    line_map.to_csv(OUT_DIR / "EXPLORATORY_tahoe_gdsc2_lines_verified.csv", index=False)
    drug_map.to_csv(OUT_DIR / "EXPLORATORY_tahoe_gdsc2_drugs_verified.csv", index=False)

    print(
        f"Verified concordance: {len(line_map)} lines x {len(drug_map)} drugs -> "
        f"{len(jobs)} jobs ({int(jobs['is_5uM_cohort'].sum())} at 5.0 uM; {int(jobs['is_dose_matched_cohort'].sum())} dose-matched) "
        f"across {jobs['shard'].nunique()} shards.",
        flush=True,
    )

    sub_sets_raw = {
        "DEATH_STRESS": set(frozen_sets["DEATH_STRESS"]),
        "PROLIF_HALLMARK": set(frozen_sets["PROLIF_HALLMARK"]),
        "PROLIF_WHITFIELD": set(frozen_sets["PROLIF_WHITFIELD"]),
    }
    for hname in [
        "HALLMARK_APOPTOSIS",
        "HALLMARK_P53_PATHWAY",
        "HALLMARK_DNA_REPAIR",
        "HALLMARK_E2F_TARGETS",
        "HALLMARK_G2M_CHECKPOINT",
        "HALLMARK_MYC_TARGETS_V1",
        "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
        "HALLMARK_HYPOXIA",
        "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    ]:
        if hname in hallmark_sets:
            sub_sets_raw[hname] = hallmark_sets[hname]
    sub_sets = {k: np.array([uni_map[g] for g in v if g in uni_map], dtype=np.int32) for k, v in sub_sets_raw.items()}

    shard_groups = [(sh, grp.to_dict("records")) for sh, grp in jobs.groupby("shard")]
    if args.limit_shards > 0:
        shard_groups = shard_groups[: args.limit_shards]

    t0 = time.perf_counter()
    done_shards = 0
    done_jobs = 0
    cached_shards = 0
    timed_out = False

    # Process in waves of 48 shards so we can cleanly check --max-seconds without abandoning in-flight threads
    wave_size = 48
    for start in range(0, len(shard_groups), wave_size):
        if time.perf_counter() - t0 >= args.max_seconds:
            timed_out = True
            print(f"Reached --max-seconds={args.max_seconds}; exiting cleanly for resume.", flush=True)
            break
        wave = shard_groups[start : start + wave_size]
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(fetch_or_load_shard, sh, sjobs, uni_map, scorer, sub_sets) for sh, sjobs in wave]
            for fut in as_completed(futs):
                sh, nj, was_cached = fut.result()
                done_shards += 1
                done_jobs += nj
                if was_cached:
                    cached_shards += 1
        el = time.perf_counter() - t0
        print(
            f"  Progress: {done_shards}/{len(shard_groups)} shards (cached={cached_shards}) | "
            f"{done_jobs} jobs | {el:.1f}s ({done_jobs / max(el, 1e-6):.1f} jobs/s)",
            flush=True,
        )

    if args.limit_shards > 0:
        print(f"Benchmark limit-shards={args.limit_shards} complete in {time.perf_counter()-t0:.1f}s", flush=True)
        return
    if timed_out:
        raise SystemExit(42)

    # Assemble all cached shards into final matrices + CSV
    print("Assembling all cached shards into final matrices...", flush=True)
    n_jobs = len(jobs)
    n_genes = len(genes)
    lfc_mat = np.zeros((n_jobs, n_genes), dtype=np.float32)
    topk_sig_mat = np.zeros((n_jobs, n_genes), dtype=np.int8)
    topk_all_mat = np.zeros((n_jobs, n_genes), dtype=np.int8)
    score_recs: list[dict] = []

    for sh, _ in shard_groups:
        z = np.load(SHARD_CACHE_DIR / f"{sh}.npz", allow_pickle=False)
        jids = z["job_ids"]
        lfc_mat[jids] = z["lfc"]
        topk_sig_mat[jids] = z["topk_sig"]
        topk_all_mat[jids] = z["topk_all"]
        score_recs.extend(json.loads((SHARD_CACHE_DIR / f"{sh}.json").read_text(encoding="utf-8")))

    assert len(score_recs) == n_jobs, f"Expected {n_jobs} score_recs, got {len(score_recs)}"
    scores_csv = OUT_DIR / "EXPLORATORY_tahoe_gdsc2_measured_scores.csv"
    scores_df = jobs.merge(pd.DataFrame(score_recs), on="job_id", how="left").sort_values("job_id").reset_index(drop=True)
    scores_df.to_csv(scores_csv, index=False)

    cache_npz = SCRATCH / "tahoe_gdsc2_matrices.npz"
    np.savez_compressed(
        cache_npz,
        genes=np.array(genes),
        job_id=scores_df["job_id"].to_numpy(dtype=np.int32),
        lfc=lfc_mat,
        topk_sig=topk_sig_mat,
        topk_all=topk_all_mat,
    )
    elapsed = round(time.perf_counter() - t0, 2)
    meta = {
        "label": "EXPLORATORY Tahoe-100M x GDSC2 multi-line multi-dose fetch ($0 CPU-only)",
        "elapsed_seconds_final_run": elapsed,
        "n_lines_verified": int(len(line_map)),
        "n_drugs_verified": int(len(drug_map)),
        "n_total_jobs": int(n_jobs),
        "n_5uM_jobs": int(scores_df["is_5uM_cohort"].sum()),
        "n_dose_matched_jobs": int(scores_df["is_dose_matched_cohort"].sum()),
        "n_shards_read": int(len(shard_groups)),
        "scores_csv_sha256": sha256_file(scores_csv),
        "cache_npz_path": str(cache_npz),
        "cache_npz_size_bytes": int(cache_npz.stat().st_size),
    }
    (OUT_DIR / "EXPLORATORY_fetch_manifest.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    print("DONE:", json.dumps(meta, indent=1), flush=True)


if __name__ == "__main__":
    main()
