#!/usr/bin/env python3
"""EXPLORATORY audit (notes/EXPLORATORY_GPNMB_AUDIT.md): does Google's #1 CellGemma-nominated
GPNMB inducer (NVP-BHG712) raise GPNMB mRNA in the independent measured Tahoe-100M screen, and
is it specific vs other drugs?

$0: HTTP byte-range reads of ONLY indexed row groups of the public tahoebio/Tahoe-100M DE parquet.
No GPU, no model inference, no paid API. Does NOT touch Paper 1 files or Baseline G.

Run from repo root:  python3 -I scripts/EXPLORATORY_gpnmb_audit.py
"""
from __future__ import annotations
import hashlib, json, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import fsspec, numpy as np, pandas as pd, pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
IDX = ROOT / "results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz"
TRUTH24 = ROOT / "results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
CONTROLS_JSON = ROOT / "data/cellgemma_assets/controls_sample.json"
OUT = ROOT / "results/EXPLORATORY_gpnmb_audit"
EXPECTED_CONTROLS_SHA256 = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
BASE = ("https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/"
        "metadata/pseudobulk_differential_expression/")
COLS = ["gene_name", "log2FoldChange", "padj", "baseMean", "drug",
        "Cell_Name_Vevo", "concentration", "plate", "n_cells_trt", "n_cells_ctrl"]
DRUG = "NVP-BHG712"
GENE = "GPNMB"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def load_universe() -> set[str]:
    assert sha256_file(CONTROLS_JSON) == EXPECTED_CONTROLS_SHA256, "controls_sample.json sha mismatch"
    g = [x.upper() for x in json.loads(CONTROLS_JSON.read_text())["tahoe"]["genes"]]
    assert len(g) == 19720 and len(set(g)) == 19720
    return set(g)


def fetch_result(row: dict, universe: set[str]) -> dict:
    """Read the indexed row groups for one (drug,line,conc,plate); return GPNMB stats + within-drug rank."""
    shard, rgf, rgl = str(row["shard"]), int(row["rg_first"]), int(row["rg_last"])
    url = BASE + shard
    rgs = list(range(rgf, rgl + 1))
    last = None
    tbl = None
    for att in range(4):
        try:
            fs = fsspec.filesystem("https")
            with fs.open(url, "rb", block_size=2 ** 16, cache_type="readahead") as fh:
                tbl = pq.ParquetFile(fh).read_row_groups(rgs, columns=COLS)
            break
        except Exception as e:  # noqa
            last = e
            time.sleep(1.5 * (att + 1))
    if tbl is None:
        raise RuntimeError(f"fetch failed {row['Cell_Name_Vevo']} {row['concentration']}: {last}")
    df = tbl.to_pandas()
    m = ((df["drug"].astype(str).str.strip() == DRUG)
         & (df["Cell_Name_Vevo"].astype(str).str.strip() == str(row["Cell_Name_Vevo"]).strip())
         & np.isclose(df["concentration"].astype(float), float(row["concentration"]), atol=1e-3)
         & (df["plate"].astype(str).str.strip() == str(row["plate"]).strip()))
    sub = df.loc[m].copy()
    assert len(sub) > 0, f"0 rows for {row['Cell_Name_Vevo']} {row['concentration']}"
    sub["gene_upper"] = sub["gene_name"].astype(str).str.strip().str.upper()
    uni = sub.loc[sub["gene_upper"].isin(universe)].copy()
    assert uni["gene_upper"].duplicated().sum() == 0
    l2 = uni.set_index("gene_upper")["log2FoldChange"].astype(float)
    assert GENE in l2.index, f"{GENE} missing for {row['Cell_Name_Vevo']}"
    g_l2 = float(l2[GENE])
    valid = l2.dropna()
    # within-drug rank: fraction of genes with log2FC strictly less than GPNMB (1.0 = most up-regulated)
    pct_up = float((valid < g_l2).mean())
    rank_from_top = int((valid > g_l2).sum()) + 1
    gp = uni.loc[uni["gene_upper"] == GENE].iloc[0]
    return {
        "line": str(row["Cell_Name_Vevo"]).strip(),
        "conc_uM": float(row["concentration"]),
        "plate": str(row["plate"]).strip(),
        "n_cells_trt": int(row["n_cells_trt"]),
        "gpnmb_log2fc": g_l2,
        "gpnmb_padj": float(gp["padj"]) if pd.notna(gp["padj"]) else np.nan,
        "gpnmb_baseMean": float(gp["baseMean"]) if pd.notna(gp["baseMean"]) else np.nan,
        "gpnmb_pct_upregulated_within_drug": pct_up,
        "gpnmb_rank_from_top": rank_from_top,
        "n_genes_valid": int(valid.shape[0]),
        "shard": shard, "rg_first": rgf, "rg_last": rgl, "n_row_groups_read": len(rgs),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    universe = load_universe()
    idx = pd.read_csv(IDX)
    nvp = idx[idx["drug"].astype(str).str.lower() == DRUG.lower()].copy()
    assert len(nvp) > 0, "NVP-BHG712 not in index"
    # A549 all 3 doses + every line at 5 uM (dedup)
    sel = nvp[(nvp["Cell_Name_Vevo"].astype(str).str.strip() == "A549")
              | np.isclose(nvp["concentration"].astype(float), 5.0, atol=1e-3)].copy()
    sel = sel.drop_duplicates(subset=["Cell_Name_Vevo", "concentration", "plate"]).reset_index(drop=True)
    print(f"Fetching NVP-BHG712 GPNMB for {len(sel)} (line,conc) results "
          f"(~{int((sel.rg_last-sel.rg_first+1).sum())} row groups)...")
    recs = sel.to_dict("records")
    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=6) as ex:
        out = list(ex.map(lambda r: fetch_result(r, universe), recs))
    res = pd.DataFrame(out).sort_values(["conc_uM", "line"]).reset_index(drop=True)
    res.to_csv(OUT / "nvp_bhg712_gpnmb_measured.csv", index=False)
    print(f"  done in {time.perf_counter()-t0:.1f}s -> nvp_bhg712_gpnmb_measured.csv")

    # Across-drug baseline on A549 5 uM (already on disk)
    t24 = pd.read_parquet(TRUTH24)
    base = t24[t24["gene_upper"] == GENE][["tahoe_drug", "log2FoldChange"]].copy()
    base = base.rename(columns={"log2FoldChange": "gpnmb_log2fc"}).sort_values("gpnmb_log2fc", ascending=False)
    base.to_csv(OUT / "a549_5uM_gpnmb_baseline_24drugs.csv", index=False)

    # NVP on A549 5 uM vs the 24-drug null
    a549_5 = res[(res.line == "A549") & np.isclose(res.conc_uM, 5.0, atol=1e-3)]
    nvp_a549_5 = float(a549_5.gpnmb_log2fc.iloc[0]) if len(a549_5) else np.nan
    null_vals = base["gpnmb_log2fc"].astype(float).to_numpy()
    pctile = float((null_vals < nvp_a549_5).mean()) if np.isfinite(nvp_a549_5) else np.nan

    # Cross-line generalization at 5 uM
    line5 = res[np.isclose(res.conc_uM, 5.0, atol=1e-3)]
    frac_up = float((line5.gpnmb_log2fc > 0).mean())
    summary = {
        "exploratory": True,
        "drug": DRUG, "gene": GENE,
        "n_lines_5uM": int(line5.line.nunique()),
        "gpnmb_log2fc_5uM_median": float(line5.gpnmb_log2fc.median()),
        "gpnmb_log2fc_5uM_mean": float(line5.gpnmb_log2fc.mean()),
        "gpnmb_log2fc_5uM_min": float(line5.gpnmb_log2fc.min()),
        "gpnmb_log2fc_5uM_max": float(line5.gpnmb_log2fc.max()),
        "frac_lines_gpnmb_up_5uM": frac_up,
        "within_drug_pct_upreg_5uM_median": float(line5.gpnmb_pct_upregulated_within_drug.median()),
        "a549": {
            "dose_response_log2fc": {f"{c:g}uM": float(res[(res.line=='A549') & np.isclose(res.conc_uM,c,atol=1e-3)].gpnmb_log2fc.iloc[0])
                                     for c in sorted(res[res.line=='A549'].conc_uM.unique())},
            "nvp_gpnmb_log2fc_5uM": nvp_a549_5,
            "across_drug_null_n": int(len(null_vals)),
            "across_drug_null_median": float(np.median(null_vals)),
            "across_drug_null_max": float(np.max(null_vals)),
            "nvp_percentile_in_null_5uM": pctile,
            "within_drug_pct_upreg_5uM": float(a549_5.gpnmb_pct_upregulated_within_drug.iloc[0]) if len(a549_5) else np.nan,
            "within_drug_rank_from_top_5uM": int(a549_5.gpnmb_rank_from_top.iloc[0]) if len(a549_5) else -1,
        },
    }
    (OUT / "EXPLORATORY_gpnmb_audit_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
