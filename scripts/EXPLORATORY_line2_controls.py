#!/usr/bin/env python3
"""EXPLORATORY input-shift-law Phase 0 (steps 2-3): reconstruct CellGemma-format Tahoe "control cells" and build them
for a second cell line. $0: HTTP range reads of the public HF dataset tahoebio/Tahoe-100M only, no GPU, no keys.

FINDING (validated in `validate` mode, see results/EXPLORATORY_input_shift_law/line2/PHASE0_REPORT.md):
the 100 shipped A549 "cells" in data/cellgemma_assets/controls_sample.json are NOT single cells. Each is the SUM OF RAW UMI
COUNTS OF A 20-CELL POOL of A549 DMSO_TF cells from one plate (plate12), restricted to the 19,720-gene universe
(gene symbol upper-cased; ~16% of raw counts fall outside the universe and are dropped BEFORE normalisation),
rescaled to a total of 1,543 and log1p'd, rounded to 6 decimals. Pool membership rule of the shipped file is not
documented; pools are disjoint and expression-similar (kNN-like). This script's `build` mode uses an approximation:
seed + 19 nearest unused neighbours (Euclid, 10 unscaled PCs of log1p(CP10k) over the universe genes).

Modes (run from repo root, `python3 -I scripts/EXPLORATORY_line2_controls.py <mode> ...`):
  obs        download+cache DMSO rows of obs_metadata.parquet (column-pruned range reads, ~0.7 GB transferred)
  probe      cache first/last sublibrary of expression shards in a shard range (locator)
  extract    locate + read raw counts for all pass_filter=='full' DMSO cells of (--line, --plate)
  validate   (A549 plate12) recover the shipped pools by non-negative least squares and compare with the approximate recipe
  build      make --n-pools pools with the approximate recipe and write data/cellgemma_assets/controls_<LINE>.json
"""
from __future__ import annotations
import argparse, hashlib, json, pickle, re, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import aiohttp, fsspec
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.compute as pc, pyarrow.parquet as pq
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parent.parent
HF = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/"
CONTROLS = ROOT / "data/cellgemma_assets/controls_sample.json"
CONTROLS_SHA = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
DEPTH = 1543.0
POOL = 20


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def fs():
    return fsspec.filesystem("https", client_kwargs={"timeout": aiohttp.ClientTimeout(total=90)})


def retry(fn, n=5):
    err = None
    for _ in range(n):
        try:
            return fn()
        except Exception as e:  # noqa
            err = e
    raise err


def load_controls():
    assert sha256(CONTROLS) == CONTROLS_SHA, "controls_sample.json hash mismatch"
    return json.loads(CONTROLS.read_text())["tahoe"]


# ---------------------------------------------------------------- obs / probe / extract
def cmd_obs(a):
    W = Path(a.work); W.mkdir(parents=True, exist_ok=True)
    u = HF + "metadata/obs_metadata.parquet"
    cols = ["plate", "BARCODE_SUB_LIB_ID", "sample", "gene_count", "tscp_count", "drug", "cell_name", "pass_filter", "sublibrary"]

    def one(i):
        def go():
            with fs().open(u, "rb", block_size=2**20) as f:
                t = pq.ParquetFile(f).read_row_group(i, columns=cols)
            n = t.num_rows
            t = t.append_column("rg", pa.array([i] * n, pa.int16())).append_column("rg_row", pa.array(range(n), pa.int32()))
            return t.filter(pc.equal(t["drug"], "DMSO_TF")), n
        return retry(go)
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(one, range(96)))
    t = pa.concat_tables([r[0] for r in res])
    pq.write_table(t, W / "obs_dmso.parquet")
    print("DMSO rows", t.num_rows, "of", sum(r[1] for r in res))


def cmd_probe(a):
    W = Path(a.work)

    def one(n):
        def go():
            with fs().open(HF + f"data/train-{n:05d}-of-03388.parquet", "rb", block_size=2**18) as f:
                pf = pq.ParquetFile(f)
                x = pf.read_row_group(0, columns=["BARCODE_SUB_LIB_ID"]).to_pandas().iloc[0, 0]
                y = pf.read_row_group(pf.metadata.num_row_groups - 1, columns=["BARCODE_SUB_LIB_ID"]).to_pandas().iloc[-1, 0]
            return n, x, y
        return retry(go)
    with ThreadPoolExecutor(16) as ex:
        r = list(ex.map(one, range(a.shard_lo, a.shard_hi)))
    pd.DataFrame(r, columns=["shard", "first", "last"]).to_csv(W / "probe2.csv", index=False)


def _index_shard(n):
    def go():
        with fs().open(HF + f"data/train-{n:05d}-of-03388.parquet", "rb", block_size=2**18) as f:
            pf = pq.ParquetFile(f)
            ids = pf.read(columns=["BARCODE_SUB_LIB_ID"])["BARCODE_SUB_LIB_ID"].to_pylist()
            sizes = [pf.metadata.row_group(i).num_rows for i in range(pf.metadata.num_row_groups)]
        return n, ids, sizes
    return retry(go)


def _read_rg(job):
    n, rg, rows = job

    def go():
        with fs().open(HF + f"data/train-{n:05d}-of-03388.parquet", "rb", block_size=2**20) as f:
            t = pq.ParquetFile(f).read_row_group(rg, columns=["genes", "expressions", "BARCODE_SUB_LIB_ID", "drug", "cell_line_id", "plate", "sample"]).to_pandas()
        out = {}
        for r in rows:
            x = t.iloc[r]
            out[x["BARCODE_SUB_LIB_ID"]] = dict(genes=np.asarray(x["genes"], dtype=np.int64), expr=np.asarray(x["expressions"], dtype=np.float32),
                                                 drug=x["drug"], cl=x["cell_line_id"], plate=x["plate"], sample=x["sample"])
        return out
    return retry(go)


def fetch_cells(work, targets):
    """Locate (shard, row-group, row) of each BARCODE_SUB_LIB_ID via sublibrary-sorted shards, then read only those row groups."""
    p = pd.read_csv(Path(work) / "probe2.csv")
    p["l0"] = p["first"].str.split("-").str[1]; p["l1"] = p["last"].str.split("-").str[1]
    libs = {t.split("-")[1] for t in targets}
    shards = sorted(set(p.shard[p.l0.isin(libs) | p.l1.isin(libs)]))
    tset = set(targets); loc = {}
    with ThreadPoolExecutor(16) as ex:
        for k, (n, ids, sizes) in enumerate(ex.map(_index_shard, shards)):
            cum = np.cumsum([0] + sizes)
            for r, i in enumerate(ids):
                if i in tset:
                    rg = int(np.searchsorted(cum, r, side="right") - 1); loc[i] = (n, rg, r - int(cum[rg]))
            if k % 40 == 0:
                print("index", k, len(shards), flush=True)
    g = {}
    for i, (n, rg, r) in loc.items():
        g.setdefault((n, rg), []).append(r)
    res = {}
    with ThreadPoolExecutor(16) as ex:
        for o in ex.map(_read_rg, [(n, rg, rows) for (n, rg), rows in g.items()]):
            res.update(o)
    print("located", len(loc), "read", len(res), "of", len(targets))
    return res, loc


def cmd_extract(a):
    W = Path(a.work)
    o = pd.read_parquet(W / "obs_dmso.parquet")
    sel = o[(o.cell_name == a.line) & (o.plate == a.plate) & (o.pass_filter == "full")]
    res, loc = fetch_cells(W, sel.BARCODE_SUB_LIB_ID.tolist())
    pickle.dump((res, loc), open(W / a.raw_pickle, "wb"))


# ---------------------------------------------------------------- recipe
def count_matrix(res, universe, gene_meta):
    """raw counts -> (cells x 19,720) in the universe. token_id -> HGNC symbol (gene_metadata.parquet) -> UPPER-CASE."""
    ui = {g: i for i, g in enumerate(universe)}
    tok = np.full(int(gene_meta.token_id.max()) + 2, -1)
    for tk, s in zip(gene_meta.token_id, gene_meta.gene_symbol):
        j = ui.get(str(s).upper(), -1)
        if j >= 0:
            tok[tk] = j
    ids = list(res); rows, cols, vals, tot_all, tot_out = [], [], [], [], []
    for r, i in enumerate(ids):
        g = res[i]["genes"][1:]; e = res[i]["expr"][1:]   # first entry is the CLS marker token (value -2)
        u = tok[g]; m = u >= 0
        rows += [r] * int(m.sum()); cols += list(u[m]); vals += list(e[m]); tot_all.append(e.sum()); tot_out.append(e[~m].sum())
    C = sp.csr_matrix((vals, (rows, cols)), shape=(len(ids), len(universe)))
    return ids, C, np.array(tot_all), np.array(tot_out)


def pseudo_cell(S):
    """Recipe: pooled raw counts over the universe -> total 1,543 -> log1p -> 6 dp."""
    return np.round(np.log1p(S / S.sum() * DEPTH), 6)


def embed(C, npc=10):
    X = sp.diags(1 / np.asarray(C.sum(1)).ravel()) @ C.astype(np.float64) * 1e4
    X.data = np.log1p(X.data)
    Xd = X.toarray(); Xd -= Xd.mean(0)
    U, S, _ = np.linalg.svd(Xd, full_matrices=False)
    return U[:, :npc] * S[:npc]


def make_pools(C, n_pools, seed, k=POOL, npc=10):
    """Approximate recipe: random seed cell (fixed numpy seed) + its k-1 nearest unused cells; pools disjoint."""
    Z = embed(C, npc)
    order = np.random.default_rng(seed).permutation(C.shape[0]); used = np.zeros(C.shape[0], bool); out = []
    for s in order:
        if used[s]:
            continue
        d = np.linalg.norm(Z - Z[s], axis=1); d[used] = np.inf; d[s] = -1
        nn = np.argsort(d)[:k]; used[nn] = True; out.append((int(s), nn))
        if len(out) == n_pools:
            break
    return out


def topk_set(vec, universe, k=1000):
    idx = [i for i in np.lexsort((np.array(universe, dtype=object), -vec)) if vec[i] > 0][:k]
    return set(idx)


def jacc_stats(vecs, universe):
    tops = [topk_set(v, universe) for v in vecs]
    js = [len(tops[i] & tops[j]) / len(tops[i] | tops[j]) for i in range(len(tops)) for j in range(i + 1, len(tops))]
    return tops, float(np.mean(js))


# ---------------------------------------------------------------- validate (A549)
def cmd_validate(a):
    from scipy.optimize import nnls
    W = Path(a.work); tahoe = load_controls(); uni = [g.upper() for g in tahoe["genes"]]
    gm = pd.read_parquet(W / "gene_metadata.parquet")
    res, _ = pickle.load(open(W / a.raw_pickle, "rb")); res2, _ = pickle.load(open(W / "shipped_raw.pkl", "rb")); res.update(res2)
    ids, C, tot_all, tot_out = count_matrix(res, uni, gm); idx = {i: k for k, i in enumerate(ids)}; C = C.tocsr()
    rows = []; pools = {}
    for c in tahoe["cells"]:
        cid = c["cell_id"]
        if cid not in idx:
            rows.append(dict(cell_id=cid, status="seed_not_in_expression_data")); continue
        sh = np.array(c["expression"], dtype=np.float64); x = np.expm1(sh); s = np.round(x * (1 / x[x > 0].min()))   # counts, smallest count = 1
        cand = [k for k in range(C.shape[0]) if np.all(C.getrow(k).data <= s[C.getrow(k).indices] + 0.5)]
        A = C[cand].T.toarray(); w, _ = nnls(A, s); sel = [cand[j] for j in np.where(w > 0.5)[0]]
        S = np.asarray(C[sel].sum(0)).ravel(); err = float(np.abs(pseudo_cell(S) - sh).max())
        pools[cid] = [ids[k] for k in sel]
        rows.append(dict(cell_id=cid, status="exact" if err < 1e-5 else "pool_incomplete", n_pool=len(sel), max_abs_err=err, pool_umi_in_universe=float(S.sum())))
    df = pd.DataFrame(rows)
    ex = df[df.status == "exact"]
    ship = [np.array(c["expression"]) for c in tahoe["cells"]]
    _, j_ship = jacc_stats(ship, uni)
    out = dict(n_shipped=len(tahoe["cells"]), n_exact=int(len(ex)), n_pool_incomplete=int((df.status == "pool_incomplete").sum()),
               n_seed_missing=int((df.status == "seed_not_in_expression_data").sum()),
               exact_pool_size_counts=ex.n_pool.value_counts().to_dict(), exact_max_abs_err_max=float(ex.max_abs_err.max()),
               exact_max_abs_err_median=float(ex.max_abs_err.median()),
               pools_disjoint=len({x for p in pools.values() for x in p}) == sum(len(p) for p in pools.values()),
               frac_raw_counts_outside_universe=float(tot_out.sum() / tot_all.sum()),
               shipped_nnz_mean=float(np.mean([(v > 0).sum() for v in ship])), shipped_pairwise_top1000_jaccard=j_ship)
    cross = lambda ta, tb: float(np.mean([len(x & y) / len(x | y) for x in ta for y in tb]))
    top_ship = [topk_set(v, uni) for v in ship]
    for seed in (0, 1):
        pl = make_pools(C, 100, seed)
        vecs = [pseudo_cell(np.asarray(C[nn].sum(0)).ravel()) for _, nn in pl]
        t, j = jacc_stats(vecs, uni)
        out[f"knn_recipe_seed{seed}"] = dict(nnz_mean=float(np.mean([(v > 0).sum() for v in vecs])), pairwise_top1000_jaccard=j, cross_jaccard_vs_shipped=cross(t, top_ship))
    rng = np.random.default_rng(5); perm = rng.permutation(C.shape[0])[:2000].reshape(100, 20)
    vecs = [pseudo_cell(np.asarray(C[r].sum(0)).ravel()) for r in perm]; t, j = jacc_stats(vecs, uni)
    out["random_pools_of_20"] = dict(nnz_mean=float(np.mean([(v > 0).sum() for v in vecs])), pairwise_top1000_jaccard=j, cross_jaccard_vs_shipped=cross(t, top_ship))
    vecs = [pseudo_cell(np.asarray(C[i].sum(0)).ravel()) for i in range(100)]; t, j = jacc_stats(vecs, uni)
    out["single_raw_cells"] = dict(nnz_mean=float(np.mean([(v > 0).sum() for v in vecs])), pairwise_top1000_jaccard=j, cross_jaccard_vs_shipped=cross(t, top_ship))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    df.to_csv(Path(a.out).with_suffix(".per_cell.csv"), index=False)
    print(json.dumps(out, indent=1))


# ---------------------------------------------------------------- build
def cmd_build(a):
    W = Path(a.work); tahoe = load_controls(); uni_raw = tahoe["genes"]; uni = [g.upper() for g in uni_raw]
    gm = pd.read_parquet(W / "gene_metadata.parquet")
    res, _ = pickle.load(open(W / a.raw_pickle, "rb"))
    ids, C, tot_all, tot_out = count_matrix(res, uni, gm); C = C.tocsr()
    assert all(res[i]["cl"] == a.cellosaurus and res[i]["drug"] == "DMSO_TF" and res[i]["plate"] == a.plate for i in ids), "unexpected cell line/drug/plate"
    pl = make_pools(C, a.n_pools, a.seed)
    cells = []; meta = []
    for s, nn in pl:
        S = np.asarray(C[nn].sum(0)).ravel(); v = pseudo_cell(S)
        cid = ids[s]
        cells.append({"cell_id": cid, "prompt_sentence": " ".join(_topk_names(v, uni_raw, uni)), "expression": [float(x) for x in v]})
        meta.append(dict(cell_id=cid, pool_members=[ids[k] for k in nn], pool_umi_in_universe=float(S.sum()), nnz=int((v > 0).sum()),
                         samples=sorted({res[ids[k]]["sample"] for k in nn})))
    n_ok = len(cells)
    assert n_ok >= 50, "Gate 0 failed: fewer than 50 clean cells"
    out = {"tahoe": {"cell_line": a.line, "cell_line_id": a.cellosaurus, "genes": uni_raw, "cells": cells}}
    Path(a.out).write_text(json.dumps(out))
    sidecar = dict(line=a.line, cellosaurus=a.cellosaurus, plate=a.plate, seed=a.seed, n_cells_available=len(ids), n_pools=n_ok, pool_size=POOL,
                   frac_raw_counts_outside_universe=float(tot_out.sum() / tot_all.sum()), recipe="see script docstring", pools=meta,
                   out_sha256=sha256(a.out))
    Path(a.out).with_suffix(".provenance.json").write_text(json.dumps(sidecar, indent=1) + "\n")
    print("wrote", a.out, sidecar["out_sha256"], "pools", n_ok)


def _topk_names(v, uni_raw, uni):
    """Frozen repo rule (EXPLORATORY_input_shift_build_inputs.topk): value desc, ties by upper-case symbol asc, v>0."""
    idx = [i for i in np.lexsort((np.array(uni, dtype=object), -v)) if v[i] > 0][:1000]
    return [uni_raw[i] for i in idx]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["obs", "probe", "extract", "validate", "build"])
    ap.add_argument("--work", required=True, help="scratch dir for caches (large temporary downloads)")
    ap.add_argument("--line", default="HT-29"); ap.add_argument("--cellosaurus", default="CVCL_0320")
    ap.add_argument("--plate", default="plate12"); ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--n-pools", type=int, default=100)
    ap.add_argument("--shard-lo", type=int, default=1900); ap.add_argument("--shard-hi", type=int, default=2300)
    ap.add_argument("--raw-pickle", default="ht29_p12_raw.pkl"); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    {"obs": cmd_obs, "probe": cmd_probe, "extract": cmd_extract, "validate": cmd_validate, "build": cmd_build}[a.mode](a)


if __name__ == "__main__":
    main()
