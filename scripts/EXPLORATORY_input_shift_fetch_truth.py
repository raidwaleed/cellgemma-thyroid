#!/usr/bin/env python3
"""EXPLORATORY PRE-REGISTRATION III (notes/PREREG_INPUT_SHIFT.md §3):
Selectively fetch the 24 measured Tahoe-100M A549 5 uM pseudobulk differential expression results
from tahoebio/Tahoe-100M on Hugging Face via HTTP byte-range reads of ONLY the indexed row groups.

Run from the repository root:
    .venv/bin/python -I scripts/EXPLORATORY_input_shift_fetch_truth.py

Pre-committed design & implementation details:
  * Reads the 24 fixed drugs from results/EXPLORATORY_input_shift/inputs/drugs_24.csv (cross-checked against
    results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv; Docetaxel uses plate 14 per §3).
  * Never downloads whole Parquet shards: reads ONLY row groups [rg_first .. rg_last] inclusive per drug,
    then filters rows on (drug, Cell_Name_Vevo == "A549", concentration ≈ 5.0, plate) because boundary row
    groups can straddle two results.
  * Restricts to the 19,720-gene tahoe decoder universe (controls_sample.json["tahoe"]["genes"], upper-cased,
    hash-verified), per notes/PREREG_INPUT_SHIFT.md §3.
  * Saves filtered rows (keeping gene_name, log2FoldChange, padj, baseMean plus drug/plate keys and uppercase
    gene symbol) to results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet, along with
    SHA-256 and per-drug integrity counts in truth_manifest.json.
  * Computes NO metrics and touches NO model outputs or Baseline G.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fsspec
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
G2_CSV = ROOT / "results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv"
DRUGS_24_CSV = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"
CONTROLS_JSON = ROOT / "data/cellgemma_assets/controls_sample.json"
OUT_DIR = ROOT / "results/EXPLORATORY_input_shift/truth"

EXPECTED_CONTROLS_SHA256 = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
TAHOE_BASE_URL = (
    "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/"
    "metadata/pseudobulk_differential_expression/"
)
READ_COLS = [
    "gene_name",
    "log2FoldChange",
    "padj",
    "baseMean",
    "drug",
    "Cell_Name_Vevo",
    "concentration",
    "plate",
    "n_cells_trt",
    "n_cells_ctrl",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_tahoe_universe() -> set[str]:
    if not CONTROLS_JSON.exists():
        raise FileNotFoundError(f"Missing {CONTROLS_JSON}; fetch pinned CellGemma assets first.")
    got = sha256_file(CONTROLS_JSON)
    assert got == EXPECTED_CONTROLS_SHA256, f"controls_sample.json sha256 mismatch: {got}"
    genes = [g.upper() for g in json.loads(CONTROLS_JSON.read_text(encoding="utf-8"))["tahoe"]["genes"]]
    assert len(genes) == 19720 and len(set(genes)) == 19720
    return set(genes)


def fetch_one_drug(row_dict: dict, tahoe_universe: set[str]) -> tuple[pd.DataFrame, dict]:
    tahoe_drug = str(row_dict["tahoe_drug"]).strip()
    plate_str = str(row_dict["plate"]).strip()
    shard = str(row_dict["shard"]).strip()
    rg_first = int(row_dict["rg_first"])
    rg_last = int(row_dict["rg_last"])
    exp_trt = int(row_dict["n_cells_trt"])
    exp_ctrl = int(row_dict["n_cells_ctrl"])

    url = TAHOE_BASE_URL + shard
    rg_indices = list(range(rg_first, rg_last + 1))

    last_err: Exception | None = None
    tbl = None
    for attempt in range(4):
        try:
            fs = fsspec.filesystem("https")
            with fs.open(url, "rb", block_size=2**16, cache_type="readahead") as fh:
                pf = pq.ParquetFile(fh)
                tbl = pf.read_row_groups(rg_indices, columns=READ_COLS)
            break
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    if tbl is None:
        raise RuntimeError(f"Failed fetching {tahoe_drug} from {shard} [{rg_first}..{rg_last}]: {last_err}")

    df = tbl.to_pandas()
    mask = (
        (df["drug"].astype(str).str.strip() == tahoe_drug)
        & (df["Cell_Name_Vevo"].astype(str).str.strip() == "A549")
        & np.isclose(df["concentration"].astype(float), 5.0, atol=1e-3)
        & (df["plate"].astype(str).str.strip() == plate_str)
    )
    sub = df.loc[mask].copy()
    n_raw = len(sub)
    assert n_raw > 0, f"0 rows matched after filtering for {tahoe_drug} (plate {plate_str}) in {shard}"

    got_trt = sub["n_cells_trt"].dropna().unique().tolist()
    got_ctrl = sub["n_cells_ctrl"].dropna().unique().tolist()
    assert got_trt == [exp_trt], f"{tahoe_drug}: n_cells_trt {got_trt} != expected [{exp_trt}]"
    assert got_ctrl == [exp_ctrl], f"{tahoe_drug}: n_cells_ctrl {got_ctrl} != expected [{exp_ctrl}]"

    sub["gene_name"] = sub["gene_name"].astype(str).str.strip()
    sub["gene_upper"] = sub["gene_name"].str.upper()
    in_uni = sub.loc[sub["gene_upper"].isin(tahoe_universe)].copy()

    n_dup = int(in_uni["gene_upper"].duplicated().sum())
    assert n_dup == 0, f"{tahoe_drug}: found {n_dup} duplicate uppercase gene symbols inside tahoe universe"

    out = pd.DataFrame(
        {
            "tahoe_drug": tahoe_drug,
            "gdsc_drug_id": int(row_dict["gdsc_drug_id"]),
            "panel_drug_name": str(row_dict["panel_drug_name"]),
            "plate": plate_str,
            "gene_name": in_uni["gene_name"].to_numpy(),
            "gene_upper": in_uni["gene_upper"].to_numpy(),
            "log2FoldChange": in_uni["log2FoldChange"].astype(np.float64).to_numpy(),
            "padj": in_uni["padj"].astype(np.float64).to_numpy(),
            "baseMean": in_uni["baseMean"].astype(np.float64).to_numpy(),
        }
    ).sort_values("gene_upper").reset_index(drop=True)

    meta = {
        "tahoe_drug": tahoe_drug,
        "gdsc_drug_id": int(row_dict["gdsc_drug_id"]),
        "panel_drug_name": str(row_dict["panel_drug_name"]),
        "plate": plate_str,
        "shard": shard,
        "rg_first": rg_first,
        "rg_last": rg_last,
        "n_row_groups_read": len(rg_indices),
        "n_cells_trt": exp_trt,
        "n_cells_ctrl": exp_ctrl,
        "n_rows_raw_matched": int(n_raw),
        "n_rows_in_tahoe_universe": int(len(out)),
        "n_nonnull_log2FoldChange": int(out["log2FoldChange"].notna().sum()),
        "n_nonnull_padj": int(out["padj"].notna().sum()),
        "n_nonnull_baseMean": int(out["baseMean"].notna().sum()),
    }
    return out, meta


def main() -> None:
    ap = argparse.ArgumentParser(description="Selectively fetch 24 Tahoe-100M A549 5 uM DE truth tables.")
    ap.add_argument("--drugs-csv", default=str(DRUGS_24_CSV))
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    drugs_path = Path(args.drugs_csv)
    drugs = pd.read_csv(drugs_path).sort_values("tahoe_drug").reset_index(drop=True)
    assert len(drugs) == 24, f"Expected 24 drugs in {drugs_path}, got {len(drugs)}"

    # Cross-check against G2_A549_5uM_matched_drugs.csv
    g2 = pd.read_csv(G2_CSV)
    g2["drug_clean"] = g2["drug"].astype(str).str.strip()
    g2_sel = (
        g2.sort_values(["drug_clean", "n_cells_trt", "plate"], ascending=[True, False, True])
        .drop_duplicates(subset=["drug_clean"], keep="first")
        .sort_values("drug_clean")
        .reset_index(drop=True)
    )
    assert drugs["tahoe_drug"].tolist() == g2_sel["drug_clean"].tolist(), "Drug list mismatch vs G2 index"
    assert drugs["plate"].astype(str).tolist() == g2_sel["plate"].astype(str).tolist(), "Plate mismatch vs G2 index"
    assert drugs["shard"].tolist() == g2_sel["shard"].tolist(), "Shard mismatch vs G2 index"

    tahoe_universe = load_tahoe_universe()
    records = drugs.to_dict(orient="records")

    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        results = list(ex.map(lambda r: fetch_one_drug(r, tahoe_universe), records))
    elapsed_s = round(time.perf_counter() - t0, 2)

    dfs = [df for df, _ in results]
    per_drug_meta = [m for _, m in results]

    full = pd.concat(dfs, ignore_index=True).sort_values(["tahoe_drug", "gene_upper"]).reset_index(drop=True)
    out_parquet = out_dir / "EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
    full.to_parquet(out_parquet, index=False, compression="zstd")
    out_sha = sha256_file(out_parquet)

    manifest = {
        "label": "EXPLORATORY (PRE-REGISTRATION III measured truth — NO metrics computed)",
        "source_dataset": "tahoebio/Tahoe-100M (metadata/pseudobulk_differential_expression/)",
        "cell_line": "A549",
        "concentration_uM": 5.0,
        "n_drugs": len(per_drug_meta),
        "total_rows_saved": int(len(full)),
        "tahoe_universe_size": len(tahoe_universe),
        "elapsed_seconds": elapsed_s,
        "input_sha256": {
            "G2_A549_5uM_matched_drugs.csv": sha256_file(G2_CSV),
            "drugs_24.csv": sha256_file(drugs_path),
            "controls_sample.json": EXPECTED_CONTROLS_SHA256,
        },
        "output_file": str(out_parquet.relative_to(ROOT)) if out_parquet.is_relative_to(ROOT) else str(out_parquet),
        "output_size_bytes": int(out_parquet.stat().st_size),
        "output_sha256": out_sha,
        "per_drug": per_drug_meta,
    }
    manifest_path = out_dir / "truth_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")

    print(
        f"Fetched {len(per_drug_meta)} drugs ({len(full):,} tahoe-universe rows) in {elapsed_s}s | "
        f"{out_parquet.name}: {out_parquet.stat().st_size:,} bytes | sha256 {out_sha}"
    )
    print(
        "Per-drug universe rows min/max:",
        min(m["n_rows_in_tahoe_universe"] for m in per_drug_meta),
        max(m["n_rows_in_tahoe_universe"] for m in per_drug_meta),
        "| non-null lfc min/max:",
        min(m["n_nonnull_log2FoldChange"] for m in per_drug_meta),
        max(m["n_nonnull_log2FoldChange"] for m in per_drug_meta),
    )


if __name__ == "__main__":
    main()
