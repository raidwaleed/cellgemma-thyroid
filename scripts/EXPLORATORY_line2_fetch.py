#!/usr/bin/env python3
"""EXPLORATORY input-shift-law Phase 0 (step 4): fetch measured Tahoe-100M pseudobulk DE truth for a SECOND cell line
(default HT-29, DepMap ACH-000552) at 5 uM for the same 24 panel drugs as the A549 study.

Run from repo root:  python3 -I scripts/EXPLORATORY_line2_fetch.py --line HT-29
Re-uses (imports) helpers from scripts/EXPLORATORY_input_shift_fetch_truth.py but does NOT modify it; the original
hard-codes A549 so the per-drug fetch is re-implemented here with the line as a parameter. Same schema/filters/plate rule
(most treated cells; ties -> lowest plate number). Output: results/EXPLORATORY_input_shift_law/line2/truth/.
No metrics computed. $0: HTTP byte-range reads of public HF files only.
"""
from __future__ import annotations
import argparse, importlib.util, json, re, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import fsspec, numpy as np, pandas as pd, pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location("a549_fetch", ROOT / "scripts/EXPLORATORY_input_shift_fetch_truth.py")
A = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(A)

INDEX = ROOT / "results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz"
DRUGS_24 = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"


def build_line_drug_table(line: str) -> pd.DataFrame:
    idx = pd.read_csv(INDEX)
    idx["drug"] = idx["drug"].astype(str).str.strip()
    panel = pd.read_csv(DRUGS_24).sort_values("tahoe_drug").reset_index(drop=True)
    s = idx[(idx["Cell_Name_Vevo"] == line) & np.isclose(idx["concentration"].astype(float), 5.0, atol=1e-3)
            & idx["drug"].isin(panel["tahoe_drug"])]
    s = (s.sort_values(["drug", "n_cells_trt", "plate"], ascending=[True, False, True])
           .drop_duplicates("drug", keep="first").sort_values("drug").reset_index(drop=True))
    assert len(s) == 24, f"{line}: only {len(s)}/24 panel drugs at 5 uM in index"
    chunks = {}
    for _, r in s.iterrows():
        h = idx[(idx["Cell_Name_Vevo"] == line) & np.isclose(idx["concentration"].astype(float), 5.0, atol=1e-3)
                & (idx["drug"] == r["drug"]) & (idx["plate"].astype(str) == str(r["plate"]))]
        chunks[r["drug"]] = [(str(x.shard), int(x.rg_first), int(x.rg_last)) for x in h.itertuples()]
    out = panel[["tahoe_drug", "gdsc_drug_id", "panel_drug_name"]].merge(
        s[["drug", "plate", "n_cells_trt", "n_cells_ctrl", "shard", "rg_first", "rg_last", "Cell_ID_DepMap"]],
        left_on="tahoe_drug", right_on="drug", how="left").drop(columns="drug")
    assert out["shard"].notna().all()
    # a result may straddle two shards (or consecutive row-group runs): the index then lists several chunks -> fetch all
    out["chunks"] = out["tahoe_drug"].map(chunks)
    return out


def fetch_one(row: dict, line: str, universe: set[str]):
    drug, plate, shard = row["tahoe_drug"], str(row["plate"]).strip(), row["shard"]
    rgs = list(range(int(row["rg_first"]), int(row["rg_last"]) + 1))
    tbls = []
    for sh, r0, r1 in row["chunks"]:
        url = A.TAHOE_BASE_URL + sh
        tbl, err = None, None
        for att in range(4):
            try:
                with fsspec.filesystem("https").open(url, "rb", block_size=2**16, cache_type="readahead") as fh:
                    tbl = pq.ParquetFile(fh).read_row_groups(list(range(r0, r1 + 1)), columns=A.READ_COLS)
                break
            except Exception as e:
                err = e; time.sleep(1.5 * (att + 1))
        if tbl is None:
            raise RuntimeError(f"{drug}: {err}")
        tbls.append(tbl.to_pandas())
    n_chunks = len(row["chunks"])
    df = pd.concat(tbls, ignore_index=True)
    m = ((df["drug"].astype(str).str.strip() == drug) & (df["Cell_Name_Vevo"].astype(str).str.strip() == line)
         & np.isclose(df["concentration"].astype(float), 5.0, atol=1e-3) & (df["plate"].astype(str).str.strip() == plate))
    sub = df.loc[m].copy(); n_raw = len(sub)
    assert n_raw > 0, f"0 rows for {drug}"
    assert sub["n_cells_trt"].dropna().unique().tolist() == [int(row["n_cells_trt"])]
    assert sub["n_cells_ctrl"].dropna().unique().tolist() == [int(row["n_cells_ctrl"])]
    sub["gene_name"] = sub["gene_name"].astype(str).str.strip(); sub["gene_upper"] = sub["gene_name"].str.upper()
    u = sub[sub["gene_upper"].isin(universe)]
    u = u.drop_duplicates("gene_upper", keep="first")   # a boundary row group can be read via two chunks
    out = pd.DataFrame({
        "tahoe_drug": drug, "gdsc_drug_id": int(row["gdsc_drug_id"]), "panel_drug_name": str(row["panel_drug_name"]),
        "plate": plate, "gene_name": u["gene_name"].to_numpy(), "gene_upper": u["gene_upper"].to_numpy(),
        "log2FoldChange": u["log2FoldChange"].astype(np.float64).to_numpy(), "padj": u["padj"].astype(np.float64).to_numpy(),
        "baseMean": u["baseMean"].astype(np.float64).to_numpy()}).sort_values("gene_upper").reset_index(drop=True)
    meta = {"tahoe_drug": drug, "panel_drug_name": str(row["panel_drug_name"]), "plate": plate, "shard": shard,
            "rg_first": rgs[0], "rg_last": rgs[-1], "n_index_chunks": n_chunks, "chunks": [list(c) for c in row["chunks"]], "n_cells_trt": int(row["n_cells_trt"]), "n_cells_ctrl": int(row["n_cells_ctrl"]),
            "n_rows_raw_matched": int(n_raw), "n_genes_in_universe": int(len(out)),
            "n_finite_log2FoldChange": int(np.isfinite(out["log2FoldChange"]).sum()),
            "n_finite_padj": int(np.isfinite(out["padj"]).sum()), "n_finite_baseMean": int(np.isfinite(out["baseMean"]).sum())}
    return out, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="HT-29")
    ap.add_argument("--out-dir", default=str(ROOT / "results/EXPLORATORY_input_shift_law/line2/truth"))
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    out_dir = Path(a.out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    tab = build_line_drug_table(a.line)
    uni = A.load_tahoe_universe()
    t0 = time.perf_counter()
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda r: fetch_one(r, a.line, uni), tab.to_dict("records")))
    full = pd.concat([r[0] for r in res], ignore_index=True).sort_values(["tahoe_drug", "gene_upper"]).reset_index(drop=True)
    safe = re.sub(r"[^A-Za-z0-9]+", "", a.line)
    p = out_dir / f"EXPLORATORY_tahoe_{safe}_5uM_24drugs.parquet"
    full.to_parquet(p, index=False, compression="zstd")
    man = {"label": "EXPLORATORY input-shift-law Phase 0 measured truth (no metrics)", "cell_line": a.line,
           "depmap_id": str(tab["Cell_ID_DepMap"].iloc[0]), "concentration_uM": 5.0, "n_drugs": 24,
           "total_rows": int(len(full)), "elapsed_s": round(time.perf_counter() - t0, 1),
           "source": A.TAHOE_BASE_URL, "output_file": str(p.relative_to(ROOT)), "output_sha256": A.sha256_file(p),
           "input_sha256": {"G2_tahoe_de_index_all.csv.gz": A.sha256_file(INDEX), "drugs_24.csv": A.sha256_file(DRUGS_24),
                            "controls_sample.json": A.EXPECTED_CONTROLS_SHA256},
           "per_drug": [r[1] for r in res]}
    (out_dir / f"truth_manifest_{safe}.json").write_text(json.dumps(man, indent=1) + "\n")
    for m in man["per_drug"]:
        print(f"{m['tahoe_drug']:32s} plate {m['plate']:>2s} trt {m['n_cells_trt']:5d} genes {m['n_genes_in_universe']} finite_padj {m['n_finite_padj']}")
    print(p, man["output_sha256"])

if __name__ == "__main__":
    main()
