#!/usr/bin/env python3
"""EXPLORATORY held-out MIX-Seq test (notes/PREREG_HELDOUT_MIXSEQ.md): build run inputs and $0 baselines.

CPU only, no GPU, no model output. Deterministic. Modes (default `all`):
  inputs     -> results/EXPLORATORY_heldout_mixseq/run_inputs/   (profiles JSON, 2-drug CSV, line table, manifest)
  tahoe      -> results/EXPLORATORY_heldout_mixseq/baselines/    (fetch + cache Tahoe DE for the drug-mean baselines)
  baselines  -> results/EXPLORATORY_heldout_mixseq/baselines/    (G, DM, DM5 lists and per-line M1 tables)
  all        -> inputs, tahoe, baselines, then run_inputs/slot_grid.csv + MANIFEST (needs the runner file)

Run from the repo root:   python3 -I scripts/EXPLORATORY_heldout_mixseq_build_inputs.py all
HTTPS (Hugging Face range reads of the public Tahoe-100M DE parquet files) goes through the session proxy; TLS
verification is never disabled.

Design choices fixed here (all stated in the pre-registration):
  * Model inputs: ONE all-cell expt-3 DMSO profile per usable line (cell ids ending in `_all` in
    data/cellgemma_assets/controls_mixseq_expt3.json); `source` = top-1000 genes by the repo rule (topk of the
    expression vector), `mean_global` = top-1000 of max(0, expression + mean_delta_global), via make_profile()
    of scripts/EXPLORATORY_input_shift_law_build_inputs.py (identical to the A549/HT-29 runs).
  * Truth: expt 3, genes with counts_treated + counts_ctrl >= 50, lines with >= 40 QC cells in both groups
    (the truth parquet already contains only such lines).
  * Baseline G: build_baseline_g() of scripts/EXPLORATORY_input_shift_analyse.py (drug-agnostic global prior).
  * Baseline DM / DM5 ("generic drug response"): per drug, Tahoe-100M DESeq2 log2FC at 0.5 uM (DM) or 5 uM (DM5),
    averaged over Tahoe cell lines.  Rules (fixed): drug families {Trametinib, Trametinib (DMSO_TF solvate)} and
    {Dabrafenib}; per (family, cell line, dose) ONE Tahoe entry = the (drug name, plate) with the most treated cells
    (ties: lowest plate, then name) -- same plate rule as the earlier Tahoe truth fetches, extended across the two
    trametinib names; a line enters the mean only if that entry has >= 100 treated cells; within a line only genes
    with finite log2FC and baseMean >= 10 count; a gene needs >= 10 contributing lines; mean over lines; up list =
    100 genes with the largest positive mean, down list = 100 with the most negative mean (ties by upper-case symbol).
    For the 4 IN_TAHOE MIX-Seq lines the matching Tahoe line (same DepMap ID) is left out of the mean.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from EXPLORATORY_input_shift_build_inputs import load_tahoe_assets  # noqa: E402  (frozen asset loader + topk)
from EXPLORATORY_input_shift_law_build_inputs import make_profile  # noqa: E402


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


isa = _load_mod("isa_hm", ROOT / "scripts/EXPLORATORY_input_shift_analyse.py")

OUT = ROOT / "results/EXPLORATORY_heldout_mixseq"
RUN_IN = OUT / "run_inputs"
BASE_DIR = OUT / "baselines"
CONTROLS_MX = ROOT / "data/cellgemma_assets/controls_mixseq_expt3.json"
PROV_MX = ROOT / "data/cellgemma_assets/controls_mixseq_expt3.provenance.json"
TRUTH = OUT / "truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet"
LABELS = OUT / "line_labels_cell_counts_and_mutation_flags.csv"
DRUGS_24 = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"
TAHOE_INDEX = ROOT / "results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz"
RUNNER = ROOT / "runpod/EXPLORATORY_run_heldout_mixseq_runpod.py"

EXPECTED_SHA256 = {
    "controls_mixseq_expt3.json": "4cb17cbb978eb446c1c92a27f471f7fcf33f840ec8aa73b54c48238dce91a5a3",
    "controls_mixseq_expt3.provenance.json": "92dc47cc8a107f49fe277411e2218bca7b345a75d403003ac4e5bbc041ad66b2",
    "EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet": "2eb0de0b0c0f930037f9c90a47b08910580058b3fbfdfe45336832b1dc547d00",
    "drugs_24.csv": "8829ac8b8fae9c37033440254d0af4512e0c1823adf18790a83111f5cb01b6fc",
    "G2_tahoe_de_index_all.csv.gz": "c6bd06758eca9f598e99b03cd8fd3156e854610150de8aaa12b41e463be8a86a",
}
MIN_UMI = 50              # total UMI (treated + control) filter on truth genes
MIN_CELLS = 40            # QC cells per group (already enforced in the truth file; re-checked)
K_TOP = 100
EXPT = 3
PROMPT_CONC_UM = 0.5      # concentration written into the prompt (both drugs)
# arm label -> (tahoe_drug string in drugs_24.csv, truth drug label, reps)
ARMS = {"mx_tram": ("Trametinib (DMSO_TF solvate)", "Trametinib", 3), "mx_dab": ("Dabrafenib", "Dabrafenib", 2)}
TAHOE_BASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/"
TAHOE_COLS = ["gene_name", "log2FoldChange", "baseMean", "drug", "Cell_Name_Vevo", "concentration", "plate", "n_cells_trt"]
FAMILIES = {"trametinib": ["Trametinib", "Trametinib (DMSO_TF solvate)"], "dabrafenib": ["Dabrafenib"]}
DOSES = (0.5, 5.0)
MIN_TAHOE_TRT_CELLS = 100
TAHOE_MIN_BASEMEAN = 10.0
MIN_LINES_PER_GENE = 10
MIX_PREFIX = "MIXSEQ_expt3_DMSO24h_"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_inputs() -> dict:
    paths = {"controls_mixseq_expt3.json": CONTROLS_MX, "controls_mixseq_expt3.provenance.json": PROV_MX,
             "EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet": TRUTH, "drugs_24.csv": DRUGS_24,
             "G2_tahoe_de_index_all.csv.gz": TAHOE_INDEX}
    got = {}
    for k, p in paths.items():
        got[k] = sha256_file(p)
        assert got[k] == EXPECTED_SHA256[k], f"sha256 mismatch for {p}: {got[k]}"
    return got


# --------------------------------------------------------------------------- truth
def load_truth_df() -> pd.DataFrame:
    t = pd.read_parquet(TRUTH)
    t = t[t["expt"] == EXPT].copy()
    assert (t["n_treated_cells"] >= MIN_CELLS).all() and (t["n_ctrl_cells"] >= MIN_CELLS).all()
    return t


def truth_maps(truth_df: pd.DataFrame, drug: str) -> dict[str, "isa.DrugTruth"]:
    """line -> DrugTruth (lfc_map over genes with total UMI >= MIN_UMI and finite log2FC). M3 sets are unused."""
    d = truth_df[truth_df["drug"] == drug]
    d = d[(d["counts_treated"] + d["counts_ctrl"]) >= MIN_UMI]
    out = {}
    for line, g in d.groupby("line", sort=True):
        assert not g["gene_upper"].duplicated().any()
        lfc = g["log2FoldChange"].to_numpy(np.float64)
        genes = g["gene_upper"].to_numpy(str)
        fin = np.isfinite(lfc)
        v = lfc[fin]
        out[str(line)] = isa.DrugTruth(
            tahoe_drug=str(line), lfc_map={str(a): float(b) for a, b in zip(genes[fin], v)},
            meas_up=frozenset(), meas_dn=frozenset(), m3_eligible=False, n_sig_up_total=0, n_sig_dn_total=0,
            frac_meas_pos=float((v > 0).mean()), frac_meas_neg=float((v < 0).mean()))
    return out


def line_cell_counts(truth_df: pd.DataFrame, drug: str) -> pd.DataFrame:
    d = truth_df[truth_df["drug"] == drug].drop_duplicates("line")
    return d[["line", "depmap_id", "n_treated_cells", "n_ctrl_cells"]].set_index("line")


# --------------------------------------------------------------------------- inputs
def build_inputs() -> dict:
    sha = check_inputs()
    RUN_IN.mkdir(parents=True, exist_ok=True)
    _, universe, dvec, asset_hashes = load_tahoe_assets()
    ctl = json.loads(CONTROLS_MX.read_text(encoding="utf-8"))["tahoe"]
    assert [g.upper() for g in ctl["genes"]] == universe, "MIX-Seq controls gene order differs from the Tahoe universe"
    prov = {p["cell_id"]: p for p in json.loads(PROV_MX.read_text(encoding="utf-8"))["profiles"]}
    labels = pd.read_csv(LABELS).set_index("line")
    truth_df = load_truth_df()
    usable = {a: set(truth_df[truth_df["drug"] == v[1]]["line"].unique()) for a, v in ARMS.items()}
    tcnt = {a: line_cell_counts(truth_df, v[1]) for a, v in ARMS.items()}

    cells = [c for c in ctl["cells"] if c["cell_id"].endswith("_all")]
    cells.sort(key=lambda c: c["cell_id"])
    assert len(cells) == 66, len(cells)
    profiles, rows = [], []
    for pidx, c in enumerate(cells):
        cid = c["cell_id"]
        assert cid.startswith(MIX_PREFIX)
        line = cid[len(MIX_PREFIX):-len("_all")]
        p = prov[cid]
        assert p["line"] == line and p["kind"] == "all"
        expr = np.array(c["expression"], dtype=np.float64)
        prof = make_profile(pidx, "mx", int(p["n_cells"]), 1543, 0, [], expr, universe, dvec)
        # the prep recorded the top-1000 sentence with the same rule: they must agree exactly
        assert prof["source"] == c["prompt_sentence"].split(), f"{cid}: source differs from prompt_sentence"
        assert len(prof["source"]) == 1000 and len(prof["mean_global"]) == 1000
        prof.update({"arm": "mx", "point": "mx", "cell_id": cid, "model_id": p["depmap_id"], "cell_line": line,
                     "tahoe_status": p["tahoe_status"], "thyroid": bool(p["thyroid"]),
                     "braf_mut": float(labels.loc[line, "BRAF_MUT"]), "n_dmso_cells": int(p["n_cells"]),
                     "usable": {a: bool(line in usable[a]) for a in ARMS}})
        profiles.append(prof)
        row = {"profile_idx": pidx, "line": line, "depmap_id": p["depmap_id"], "tahoe_status": p["tahoe_status"],
               "thyroid": bool(p["thyroid"]), "BRAF_MUT": float(labels.loc[line, "BRAF_MUT"]),
               "KRAS_MUT": float(labels.loc[line, "KRAS_MUT"]), "n_dmso_cells_input": int(p["n_cells"]),
               "n_expressed_genes_input": int(prof["stats"]["n_expressed_gt0"])}
        for a in ARMS:
            row[f"usable_{a}"] = bool(line in usable[a])
            row[f"n_trt_{a}"] = int(tcnt[a].loc[line, "n_treated_cells"]) if line in usable[a] else 0
            row[f"n_ctrl_{a}"] = int(tcnt[a].loc[line, "n_ctrl_cells"]) if line in usable[a] else 0
        rows.append(row)
    lt = pd.DataFrame(rows)
    assert int(lt["usable_mx_tram"].sum()) == 66 and int(lt["usable_mx_dab"].sum()) == 65
    assert set(lt.loc[lt.usable_mx_tram, "tahoe_status"]) == {"HELD_OUT", "IN_TAHOE"}
    (RUN_IN / "mixseq_profiles.json").write_text(json.dumps(profiles), encoding="utf-8")
    lt.to_csv(RUN_IN / "line_table.csv", index=False)

    # two-drug file: identifying columns copied unchanged from drugs_24.csv (Tahoe-specific columns dropped)
    d24 = pd.read_csv(DRUGS_24, dtype=str, keep_default_na=False)
    keep = d24[d24["tahoe_drug"].isin([v[0] for v in ARMS.values()])].sort_values("tahoe_drug")
    assert len(keep) == 2
    keep[["tahoe_drug", "gdsc_drug_id", "panel_drug_name", "pubchem_cid", "smiles"]].to_csv(RUN_IN / "drugs_mixseq2.csv", index=False)
    info = {"asset_hashes": asset_hashes, "input_sha256": sha, "n_profiles": len(profiles)}
    print(f"inputs: {len(profiles)} profiles; usable tram={int(lt.usable_mx_tram.sum())} dab={int(lt.usable_mx_dab.sum())}")
    return info


# --------------------------------------------------------------------------- Tahoe fetch + drug-mean baselines
def select_tahoe_entries() -> pd.DataFrame:
    idx = pd.read_csv(TAHOE_INDEX)
    idx["drug"] = idx["drug"].astype(str).str.strip()
    fam_of = {n: f for f, ns in FAMILIES.items() for n in ns}
    s = idx[idx["drug"].isin(fam_of) & np.isclose(idx["concentration"].astype(float).to_numpy()[:, None], np.array(DOSES)[None, :], atol=1e-3).any(axis=1)].copy()
    s["family"] = s["drug"].map(fam_of)
    s["conc_uM"] = s["concentration"].astype(float).round(3)
    s["plate"] = s["plate"].astype(str).str.strip()
    ent = (s.groupby(["family", "Cell_ID_DepMap", "Cell_Name_Vevo", "conc_uM", "drug", "plate"], as_index=False)
             .agg(n_cells_trt=("n_cells_trt", "first"), n_cells_ctrl=("n_cells_ctrl", "first")))
    ent["plate_num"] = pd.to_numeric(ent["plate"], errors="coerce")
    ent = (ent.sort_values(["family", "Cell_ID_DepMap", "conc_uM", "n_cells_trt", "plate_num", "drug"], ascending=[True, True, True, False, True, True])
              .drop_duplicates(["family", "Cell_ID_DepMap", "conc_uM"], keep="first")
              .sort_values(["family", "conc_uM", "Cell_Name_Vevo"]).reset_index(drop=True))
    chunks = []
    for r in ent.itertuples():
        h = s[(s["Cell_ID_DepMap"] == r.Cell_ID_DepMap) & (s["conc_uM"] == r.conc_uM) & (s["drug"] == r.drug) & (s["plate"] == r.plate)]
        chunks.append([(str(x.shard), int(x.rg_first), int(x.rg_last)) for x in h.itertuples()])
    ent["chunks"] = chunks
    return ent


def fetch_entry(row: dict, universe: set[str]) -> pd.DataFrame:
    import fsspec
    import pyarrow.parquet as pq
    tbls = []
    for sh, r0, r1 in row["chunks"]:
        err = None
        for att in range(4):
            try:
                with fsspec.filesystem("https").open(TAHOE_BASE + sh, "rb", block_size=2**16, cache_type="readahead") as fh:
                    tbls.append(pq.ParquetFile(fh).read_row_groups(list(range(r0, r1 + 1)), columns=TAHOE_COLS).to_pandas())
                err = None
                break
            except Exception as e:  # noqa: BLE001
                err = e
                time.sleep(2 * (att + 1))
        if err is not None:
            raise RuntimeError(f"{row['drug']} {row['Cell_Name_Vevo']} {row['conc_uM']}: {err}")
    df = pd.concat(tbls, ignore_index=True)
    m = ((df["drug"].astype(str).str.strip() == row["drug"]) & (df["Cell_Name_Vevo"].astype(str).str.strip() == row["Cell_Name_Vevo"])
         & np.isclose(df["concentration"].astype(float), row["conc_uM"], atol=1e-3) & (df["plate"].astype(str).str.strip() == row["plate"]))
    d = df[m].copy()
    assert len(d) > 0, row
    d["gene_upper"] = d["gene_name"].astype(str).str.strip().str.upper()
    d = d[d["gene_upper"].isin(universe)].drop_duplicates("gene_upper")
    return pd.DataFrame({
        "family": row["family"], "tahoe_line": row["Cell_Name_Vevo"], "depmap_id": row["Cell_ID_DepMap"], "entry_drug": row["drug"],
        "conc_uM": float(row["conc_uM"]), "plate": row["plate"], "n_cells_trt": int(row["n_cells_trt"]),
        "gene_upper": d["gene_upper"].to_numpy(), "log2FoldChange": d["log2FoldChange"].astype(np.float32).to_numpy(),
        "baseMean": d["baseMean"].astype(np.float32).to_numpy()})


def tahoe_cache_path(family: str) -> Path:
    return BASE_DIR / f"EXPLORATORY_tahoe_{family}_0p5_5uM_DE.parquet"


def fetch_tahoe(refetch: bool = False) -> dict[str, Path]:
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    paths = {f: tahoe_cache_path(f) for f in FAMILIES}
    if all(p.exists() for p in paths.values()) and not refetch:
        return paths
    _, universe, _, _ = load_tahoe_assets()
    uset = set(universe)
    ent = select_tahoe_entries()
    print(f"tahoe: {len(ent)} entries to fetch", flush=True)
    t0 = time.time()
    done = [0]

    def _one(r):
        o = fetch_entry(r, uset)
        done[0] += 1
        if done[0] % 20 == 0:
            print(f"  fetched {done[0]}/{len(ent)} ({time.time()-t0:.0f}s)", flush=True)
        return o
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(_one, ent.to_dict("records")))
    df = pd.concat(res, ignore_index=True)
    for f in FAMILIES:
        d = df[df["family"] == f].drop(columns="family")
        for c in ("tahoe_line", "depmap_id", "entry_drug", "plate", "gene_upper"):
            d[c] = d[c].astype("category")
        d.sort_values(["conc_uM", "tahoe_line", "gene_upper"]).reset_index(drop=True).to_parquet(paths[f], index=False, compression="zstd")
        sz = paths[f].stat().st_size
        print(f"  wrote {paths[f].name}: {len(d)} rows, {sz/1e6:.1f} MB", flush=True)
        assert sz < 45e6, "cache file too large"
    print(f"tahoe fetch done in {time.time()-t0:.0f}s")
    return paths


class DrugMean:
    """Per (family, dose) matrices over Tahoe lines; supports leave-one-line-out means."""

    def __init__(self, family: str, conc: float, universe: list[str]):
        d = pd.read_parquet(tahoe_cache_path(family))
        d = d[np.isclose(d["conc_uM"].astype(float), conc, atol=1e-3)]
        d = d.assign(tahoe_line=d["tahoe_line"].astype(str), depmap_id=d["depmap_id"].astype(str), gene_upper=d["gene_upper"].astype(str))
        meta = (d.drop_duplicates("depmap_id")[["depmap_id", "tahoe_line", "entry_drug", "plate", "n_cells_trt"]]
                  .sort_values("tahoe_line").reset_index(drop=True))
        self.meta_all = meta.copy()
        meta = meta[meta["n_cells_trt"] >= MIN_TAHOE_TRT_CELLS].reset_index(drop=True)
        self.meta = meta
        gi = {g: i for i, g in enumerate(universe)}
        li = {dep: i for i, dep in enumerate(meta["depmap_id"])}
        X = np.full((len(meta), len(universe)), np.nan)
        for dep, g in d.groupby("depmap_id", sort=False):
            if dep not in li:
                continue
            ii = g["gene_upper"].map(gi).to_numpy()
            v = g["log2FoldChange"].to_numpy(np.float64).copy()
            v[~(np.isfinite(v) & (g["baseMean"].to_numpy(np.float64) >= TAHOE_MIN_BASEMEAN))] = np.nan
            X[li[dep], ii] = v
        self.X = X
        self.ok = np.isfinite(X)
        self.S = np.nansum(X, axis=0)
        self.N = self.ok.sum(axis=0)
        self.li = li
        self.universe = universe

    def mean(self, leave_out_depmap: str | None = None) -> np.ndarray:
        S, N = self.S.copy(), self.N.copy()
        if leave_out_depmap is not None and leave_out_depmap in self.li:
            r = self.li[leave_out_depmap]
            S = S - np.where(self.ok[r], self.X[r], 0.0)
            N = N - self.ok[r]
        m = np.where(N >= MIN_LINES_PER_GENE, S / np.maximum(N, 1), np.nan)
        return m

    def lists(self, leave_out_depmap: str | None = None, k: int = K_TOP):
        m = self.mean(leave_out_depmap)
        syms = np.array(self.universe, dtype=object)
        v = np.nan_to_num(m, nan=0.0)
        up = [self.universe[i] for i in np.lexsort((syms, -v)) if v[i] > 0.0][:k]
        dn = [self.universe[i] for i in np.lexsort((syms, v)) if v[i] < 0.0][:k]
        assert len(up) == k and len(dn) == k
        comb = up + dn
        gi = {g: i for i, g in enumerate(self.universe)}
        absv = np.array([abs(v[gi[g]]) for g in comb])
        order = np.lexsort((np.array(comb, dtype=object), -absv))
        pos = {comb[i]: r for r, i in enumerate(order)}
        return up, dn, pos


# --------------------------------------------------------------------------- baselines
def compute_baselines() -> dict:
    sha = check_inputs()
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    fetch_tahoe()
    _, universe, _, _ = load_tahoe_assets()
    delta = {k.upper(): float(v) for k, v in json.loads(isa.DELTA_PATH.read_text(encoding="utf-8")).items()}
    u_g, d_g, pos_g = isa.build_baseline_g(delta, universe)
    lt = pd.read_csv(RUN_IN / "line_table.csv")
    truth_df = load_truth_df()
    dm = {(f, c): DrugMean(f, c, universe) for f in FAMILIES for c in DOSES}
    info = {}
    lists_out = {"G": {"up": u_g, "down": d_g}}
    for (f, c), obj in dm.items():
        info[f"{f}_{c:g}uM"] = {"n_tahoe_lines_total": int(len(obj.meta_all)), "n_tahoe_lines_used": int(len(obj.meta)),
                                "lines_excluded_lt_100_trt_cells": obj.meta_all.loc[obj.meta_all["n_cells_trt"] < MIN_TAHOE_TRT_CELLS, "tahoe_line"].tolist(),
                                "n_genes_with_mean": int((obj.N >= MIN_LINES_PER_GENE).sum())}
        up, dn, _ = obj.lists(None)
        lists_out[f"DM_{f}_{c:g}uM_all_lines"] = {"up": up, "down": dn}
    rows = []
    for arm, (_, tdrug, _) in ARMS.items():
        fam = "trametinib" if arm == "mx_tram" else "dabrafenib"
        tm = truth_maps(truth_df, tdrug)
        for r in lt[lt[f"usable_{arm}"]].itertuples():
            tr = tm[r.line]
            loo = r.depmap_id if r.tahoe_status == "IN_TAHOE" else None
            row = {"arm": arm, "drug": tdrug, "profile_idx": r.profile_idx, "line": r.line, "depmap_id": r.depmap_id,
                   "tahoe_status": r.tahoe_status, "thyroid": r.thyroid, "BRAF_MUT": r.BRAF_MUT,
                   "n_trt_cells": getattr(r, f"n_trt_{arm}"), "n_ctrl_cells": getattr(r, f"n_ctrl_{arm}"),
                   "n_truth_genes_F50": len(tr.lfc_map), "random_M1": 0.5 * (tr.frac_meas_pos + tr.frac_meas_neg),
                   "loo_tahoe_line_removed": bool(loo is not None and loo in dm[(fam, 0.5)].li)}
            sc = isa.score_gene_lists(u_g, d_g, pos_g, tr)
            row.update({"G_M1": sc["M1"], "G_n_u_present": sc["n_u_present"], "G_n_d_present": sc["n_d_present"]})
            for tag, c in (("DM", 0.5), ("DM5", 5.0)):
                up, dn, pos = dm[(fam, c)].lists(loo)
                sc = isa.score_gene_lists(up, dn, pos, tr)
                row.update({f"{tag}_M1": sc["M1"], f"{tag}_n_u_present": sc["n_u_present"], f"{tag}_n_d_present": sc["n_d_present"]})
                if loo is not None:
                    lists_out[f"{tag}_{fam}_{c:g}uM_loo_{r.line}"] = {"up": up, "down": dn}
            rows.append(row)
    B = pd.DataFrame(rows)
    B.to_csv(BASE_DIR / "EXPLORATORY_baselines_per_line.csv", index=False)
    (BASE_DIR / "EXPLORATORY_baseline_gene_lists.json").write_text(json.dumps(lists_out, indent=1) + "\n", encoding="utf-8")

    def summ(df: pd.DataFrame) -> dict:
        o = {"n_lines": int(len(df))}
        for c in ("random_M1", "G_M1", "DM_M1", "DM5_M1"):
            v = df[c].to_numpy(np.float64)
            o[c] = {"mean": float(np.nanmean(v)), "sd": float(np.nanstd(v, ddof=1)) if len(v) > 1 else float("nan"), "median": float(np.nanmedian(v)),
                    "min": float(np.nanmin(v)), "max": float(np.nanmax(v))}
        o["DM_minus_G"] = float(np.nanmean(df["DM_M1"] - df["G_M1"]))
        o["DM5_minus_DM"] = float(np.nanmean(df["DM5_M1"] - df["DM_M1"]))
        return o
    S = {"label": "EXPLORATORY held-out MIX-Seq: $0 baselines (no model output)", "input_sha256": sha,
         "rules": {"min_umi": MIN_UMI, "k_top": K_TOP, "min_tahoe_trt_cells": MIN_TAHOE_TRT_CELLS, "tahoe_min_basemean": TAHOE_MIN_BASEMEAN,
                   "min_lines_per_gene": MIN_LINES_PER_GENE}, "tahoe_drug_mean": info,
         "tahoe_cache_sha256": {tahoe_cache_path(f).name: sha256_file(tahoe_cache_path(f)) for f in FAMILIES}, "groups": {}}
    for arm in ARMS:
        b = B[B["arm"] == arm]
        S["groups"][arm] = {"ALL": summ(b), "HELD_OUT": summ(b[b.tahoe_status == "HELD_OUT"]), "IN_TAHOE": summ(b[b.tahoe_status == "IN_TAHOE"])}
        if arm == "mx_dab":
            S["groups"][arm]["BRAF_FLAGGED"] = summ(b[b.BRAF_MUT == 1])
            S["groups"][arm]["BRAF_UNFLAGGED"] = summ(b[b.BRAF_MUT != 1])
    (BASE_DIR / "EXPLORATORY_baselines_summary.json").write_text(json.dumps(S, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({a: {g: {k: S["groups"][a][g][k]["mean"] if isinstance(S["groups"][a][g][k], dict) else S["groups"][a][g][k]
                                 for k in ("n_lines", "random_M1", "G_M1", "DM_M1", "DM5_M1")} for g in S["groups"][a]} for a in S["groups"]}, indent=1))
    return S


# --------------------------------------------------------------------------- grid + manifest
def write_grid_and_manifest() -> None:
    spec = importlib.util.spec_from_file_location("hm_runner", RUNNER)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    slots = runner.heldout_load_grid(RUN_IN)
    g = pd.DataFrame([{k: s[k] for k in ("arm", "profile_idx", "cell_line", "model_id", "tahoe_drug", "gdsc_drug_id", "panel_drug_name",
                                          "conc_uM", "rep", "slot_key", "slot_seed")} for s in slots])
    assert not g.duplicated(["arm", "profile_idx", "tahoe_drug", "rep"]).any() and g["slot_key"].is_unique and g["slot_seed"].is_unique
    g.to_csv(RUN_IN / "slot_grid.csv", index=False)
    files = ["mixseq_profiles.json", "drugs_mixseq2.csv", "line_table.csv", "slot_grid.csv"]
    man = {"label": "EXPLORATORY held-out MIX-Seq run inputs (notes/PREREG_HELDOUT_MIXSEQ.md)", "n_slots": len(g),
           "slots_by_arm": g["arm"].value_counts().to_dict(), "prompt_conc_uM": PROMPT_CONC_UM,
           "run_inputs_sha256": {f: sha256_file(RUN_IN / f) for f in files},
           "source_sha256": check_inputs(),
           "other_sha256": {"runner": sha256_file(RUNNER), "build_script": sha256_file(Path(__file__)),
                            "drug_panel.csv": sha256_file(ROOT / "drug_panel.csv"), "run_bundle.zip": sha256_file(ROOT / "run_bundle.zip"),
                            "controls_sample.json": sha256_file(ROOT / "data/cellgemma_assets/controls_sample.json"),
                            "mean_delta_global.json": sha256_file(isa.DELTA_PATH),
                            "labels_csv": sha256_file(LABELS)},
           "baseline_files_sha256": {p.name: sha256_file(p) for p in sorted(BASE_DIR.glob("*")) if p.is_file()}}
    (RUN_IN / "MANIFEST.json").write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")
    print("grid", len(g), g["arm"].value_counts().to_dict(), "| manifest written")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", nargs="?", default="all", choices=["inputs", "tahoe", "baselines", "all"])
    ap.add_argument("--refetch", action="store_true")
    a = ap.parse_args()
    if a.mode in ("inputs", "all"):
        build_inputs()
    if a.mode in ("tahoe", "all"):
        fetch_tahoe(refetch=a.refetch)
    if a.mode in ("baselines", "all"):
        compute_baselines()
    if a.mode == "all":
        write_grid_and_manifest()


if __name__ == "__main__":
    main()
