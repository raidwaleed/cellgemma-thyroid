#!/usr/bin/env python3
"""Gate G2 of notes/PREREG_INPUT_SHIFT.md: index Tahoe-100M pseudobulk DE shards by Parquet footer only.
Reads row-group statistics (drug, line, concentration, plate, cell counts) via HTTP range requests; reads NO expression
values. Writes the full index (gzipped) and the A549 5 uM rows for the 24 matched panel drugs.
Run from the repo root:  python scripts/EXPLORATORY_tahoe_de_index.py
"""
import sys, gzip, csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pyarrow.parquet as pq, fsspec, pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/EXPLORATORY_input_shift"; OUT.mkdir(parents=True, exist_ok=True)
N = 1026
BASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/"
COLS = ["drug", "Cell_Name_Vevo", "Cell_ID_DepMap", "concentration", "plate", "n_cells_trt", "n_cells_ctrl"]

def index_shard(i):
    name = f"train-{i:05d}-of-{N:05d}.parquet"
    fs = fsspec.filesystem("https")
    for attempt in range(4):
        try:
            with fs.open(BASE + name, "rb", block_size=2**16, cache_type="readahead") as fh:
                md = pq.ParquetFile(fh).metadata
                rows = {}
                for g in range(md.num_row_groups):
                    rg = md.row_group(g)
                    st = {rg.column(j).path_in_schema: rg.column(j).statistics for j in range(rg.num_columns)}
                    vals = []
                    for c in COLS:
                        s = st[c]
                        assert s.has_min_max and s.min == s.max, (name, g, c)  # one combo per row group
                        vals.append(s.min)
                    key = tuple(vals)
                    r = rows.setdefault(key, [name, g, g, 0])
                    r[2] = g; r[3] += rg.num_rows
                return [list(k) + v for k, v in rows.items()]
        except Exception as e:
            err = e
    raise RuntimeError(f"{name}: {err}")

with ThreadPoolExecutor(12) as ex:
    res = list(ex.map(index_shard, range(N)))
idx = pd.DataFrame([r for shard in res for r in shard],
                   columns=COLS + ["shard", "rg_first", "rg_last", "n_rows"])
idx.to_csv(OUT / "G2_tahoe_de_index_all.csv.gz", index=False)
matched = set(pd.read_csv(ROOT / "results/testB_B0/tahoe_matched_gdsc2_panel_drugs.csv").tahoe_drug.str.strip())
a = idx[(idx.Cell_Name_Vevo == "A549") & (idx.concentration.round(3) == 5.0) & (idx.drug.str.strip().isin(matched))]
a.sort_values(["drug", "n_cells_trt"], ascending=[True, False]).to_csv(OUT / "G2_A549_5uM_matched_drugs.csv", index=False)
print("shards", N, "| combos", len(idx), "| lines", idx.Cell_Name_Vevo.nunique(), "| drugs", idx.drug.nunique(),
      "| concs", sorted(idx.concentration.round(3).unique()))
print("A549 5uM results for matched drugs:", len(a), "| drugs covered:", a.drug.nunique(), "of", len(matched))
print("matched drugs with NO A549 5uM result:", sorted(matched - set(a.drug.str.strip())))
print("drugs with >1 A549 5uM result:", a.drug.value_counts()[lambda s: s > 1].to_dict())
