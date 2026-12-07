#!/usr/bin/env python3
"""EXPLORATORY held-out test prep: MIX-Seq (McFarland et al. 2020, figshare 10298696) -> truth, reliability gate, model inputs.
$0 / CPU only. Reads public figshare files only. Deterministic.

Run from repo root:
  python3 -I scripts/EXPLORATORY_heldout_mixseq_prep.py --work <scratch dir> all
Modes: fetch (download+verify+unzip into fresh dirs), qc, truth, reliability, tahoe, inputs, all.
`--work` receives raw downloads (never inside the repo). Everything under results/EXPLORATORY_heldout_mixseq/ is regenerated.
"""
from __future__ import annotations
import argparse, hashlib, json, os, sys, time, zipfile, warnings
warnings.filterwarnings('ignore')
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io, scipy.stats as st

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/EXPLORATORY_heldout_mixseq"
CONTROLS = ROOT / "data/cellgemma_assets/controls_sample.json"
CONTROLS_SHA = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
TAHOE_INDEX = ROOT / "results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz"
FIG = "https://ndownloader.figshare.com/files/"
FILES = {  # id: (name, md5 from figshare API)
    18716372: ("Trametinib_24hr_expt3.zip", "529f574d73ab1358dac5ab86682b187a"),
    18716363: ("Dabrafenib_24hr_expt3.zip", "b52bfd5026249cdad6b831fb0cbb43cc"),
    18716390: ("DMSO_24hr_expt3.zip", "2d0eb7fbd0b017c9b4dfd6b2978c9274"),
    24848534: ("Trametinib_expt10.zip", "4161abb5c75ad947e314c694a363c8ca"),
    24848522: ("Gemcitabine_expt10.zip", "0b5c94294f29a9d22a0bbe20242b7c8a"),
    24848513: ("DMSO_expt10.zip", "f98d3e9b4a3cb02e8e1f75d105d75882"),
    24848579: ("README.txt", "681292e2dc103b37f8ebb5d3e3b16e34"),
    18716510: ("Supp.xlsx", "42b8df97cfb407c81619c877a03f2e47"),
}
# (expt, condition) -> folder; drug label
CONDS = [(3, "DMSO", "DMSO_24hr_expt3"), (3, "Trametinib", "Trametinib_24hr_expt3"), (3, "Dabrafenib", "Dabrafenib_24hr_expt3"),
         (10, "DMSO", "DMSO_expt10"), (10, "Trametinib", "Trametinib_expt10"), (10, "Gemcitabine", "Gemcitabine_expt10")]
MIN_CELLS = 40
PSEUDO = 1.0   # CPM pseudocount (see report)
K_TOP = 100
THYROID_NAMES = ["8505C", "CAL62", "SW579", "FTC238", "BCPAP", "FTC133", "8305C", "S117"]
DEPTH = 1543.0


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def universe():
    assert sha256(CONTROLS) == CONTROLS_SHA
    d = json.loads(CONTROLS.read_text())["tahoe"]
    raw = d["genes"]; up = [g.upper() for g in raw]
    assert len(raw) == 19720 and len(set(up)) == 19720
    return raw, up


# ------------------------------------------------------------------ fetch
def cmd_fetch(a):
    W = Path(a.work); (W / "dl").mkdir(parents=True, exist_ok=True)
    import subprocess
    rec = []
    for fid, (name, m5) in FILES.items():
        p = W / "dl" / name
        if not p.exists():
            subprocess.run(["curl", "-sSL", "--fail", "-o", str(p), FIG + str(fid)], check=True)
        assert md5(p) == m5, f"md5 mismatch {name}"
        rec.append(dict(figshare_file_id=fid, name=name, bytes=p.stat().st_size, md5=m5, sha256=sha256(p)))
        if name.endswith(".zip"):
            d = W / name[:-4]
            if not d.exists():
                d.mkdir()
                with zipfile.ZipFile(p) as z:
                    z.extractall(d)   # zip-slip safe: stdlib extractall sanitises member paths
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rec).to_csv(OUT / "download_manifest.csv", index=False)
    print("fetched", len(rec))


def folder(W, f):
    d = Path(W) / f / f
    return d if d.exists() else Path(W) / f


# ------------------------------------------------------------------ QC / matrices
def load_cond(W, expt, cond, fold, uni):
    """-> dict(cls DataFrame (QC-normal cells), X csr cells x 19720 universe counts, tot all-gene UMI per QC cell, gene stats)"""
    d = folder(W, fold)
    cls = pd.read_csv(d / "classifications.csv")
    bc = pd.read_csv(d / "barcodes.tsv", header=None)[0].tolist()
    genes = pd.read_csv(d / "genes.tsv", sep="\t", header=None)
    assert len(bc) == len(cls) and (cls.barcode.values == np.array(bc)).all(), "barcode order mismatch"
    M = scipy.io.mmread(d / "matrix.mtx").tocsc()     # genes x cells
    assert M.shape == (len(genes), len(bc)), (M.shape, len(genes), len(bc))
    M = M.T.tocsr()                                    # cells x genes
    keep = np.where(cls.cell_quality.values == "normal")[0]
    cls = cls.iloc[keep].reset_index(drop=True); M = M[keep]
    sym = genes[1].astype(str).str.upper().values
    ui = {g: i for i, g in enumerate(uni)}
    col = np.array([ui.get(s, -1) for s in sym])
    # duplicate symbols in genes.tsv map to the same universe column; counts are summed
    sel = np.where(col >= 0)[0]
    P = sp.csr_matrix((np.ones(len(sel)), (sel, col[sel])), shape=(len(sym), len(uni)))
    X = (M @ P).tocsr()
    tot_all = np.asarray(M.sum(1)).ravel()
    info = dict(n_genes_tsv=len(genes), n_universe_genes_matched=int(len(set(col[sel]))), frac_counts_in_universe=float(X.sum() / M.sum()),
                n_all=len(bc))
    return dict(cls=cls, X=X, tot_all=tot_all, info=info)


def load_all(a):
    W = Path(a.work); cache = W / "cache"; cache.mkdir(exist_ok=True)
    _, uni = universe(); out = {}
    for expt, cond, fold in CONDS:
        cp = cache / f"{fold}.npz"
        if cp.exists():
            z = np.load(cp, allow_pickle=True)
            cls = pd.read_pickle(cache / f"{fold}.cls.pkl")
            out[(expt, cond)] = dict(cls=cls, X=sp.load_npz(cache / f"{fold}.X.npz"), tot_all=z["tot_all"], info=json.loads(str(z["info"])))
        else:
            r = load_cond(W, expt, cond, fold, uni)
            sp.save_npz(cache / f"{fold}.X.npz", r["X"]); r["cls"].to_pickle(cache / f"{fold}.cls.pkl")
            np.savez(cp, tot_all=r["tot_all"], info=json.dumps(r["info"]))
            out[(expt, cond)] = r
        print("loaded", expt, cond, out[(expt, cond)]["X"].shape, out[(expt, cond)]["info"], flush=True)
    return out


def supp_tables(W):
    import openpyxl, warnings
    warnings.simplefilter("ignore")
    wb = openpyxl.load_workbook(Path(W) / "dl/Supp.xlsx", read_only=True)
    t1 = pd.DataFrame(list(wb["Supplementary Table 1"].iter_rows(values_only=True))[1:], columns=["ccle", "depmap", "experiments"]).dropna(subset=["ccle"])
    return t1


def tahoe_lines():
    d = pd.read_csv(TAHOE_INDEX)
    return d[["Cell_Name_Vevo", "Cell_ID_DepMap"]].drop_duplicates()


def line_table(data, W):
    """per (expt, condition, line): QC singlet counts, labels."""
    rows = []
    for (expt, cond), r in data.items():
        c = r["cls"]
        g = c.groupby(["singlet_ID", "DepMap_ID"]).size().reset_index(name="n_qc_singlets")
        g["expt"] = expt; g["condition"] = cond
        rows.append(g)
    t = pd.concat(rows).rename(columns={"singlet_ID": "line", "DepMap_ID": "depmap_id"})
    tl = tahoe_lines(); tset = set(tl.Cell_ID_DepMap)
    t["tahoe_status"] = np.where(t.depmap_id.isin(tset), "IN_TAHOE", "HELD_OUT")
    t["tahoe_name"] = t.depmap_id.map(dict(zip(tl.Cell_ID_DepMap, tl.Cell_Name_Vevo)))
    base = t.line.str.split("_").str[0]
    t["thyroid"] = t.line.str.endswith("_THYROID")
    return t[["expt", "condition", "line", "depmap_id", "tahoe_status", "tahoe_name", "thyroid", "n_qc_singlets"]].sort_values(["expt", "condition", "line"]).reset_index(drop=True)


def cmd_qc(a, data=None):
    data = data or load_all(a)
    t = line_table(data, a.work)
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT / "qc_cells_per_line_condition.csv", index=False)
    # cell_quality composition per file
    comp = []
    for (expt, cond, fold) in CONDS:
        c = pd.read_csv(folder(a.work, fold) / "classifications.csv", usecols=["cell_quality"]).cell_quality.value_counts()
        row = dict(expt=expt, condition=cond, **c.to_dict()); row["total_barcodes"] = int(c.sum()); comp.append(row)
    pd.DataFrame(comp).to_csv(OUT / "qc_cell_quality_composition.csv", index=False)
    inf = [dict(expt=e, condition=c, **data[(e, c)]["info"]) for (e, c, f) in CONDS]
    pd.DataFrame(inf).to_csv(OUT / "qc_gene_universe_coverage.csv", index=False)
    return data, t


# ------------------------------------------------------------------ truth
def group_sums(data, expt, cond):
    """-> DataFrame index line, plus dense (lines x 19720) summed counts and n cells"""
    r = data[(expt, cond)]; c = r["cls"]
    lines = sorted(c.singlet_ID.unique()); li = {l: i for i, l in enumerate(lines)}
    G = sp.csr_matrix((np.ones(len(c)), (c.singlet_ID.map(li).values, np.arange(len(c)))), shape=(len(lines), len(c)))
    S = np.asarray((G @ r["X"]).todense())
    n = np.asarray(G.sum(1)).ravel().astype(int)
    dep = c.drop_duplicates("singlet_ID").set_index("singlet_ID").DepMap_ID.to_dict()
    return lines, S, n, dep


def lfc(St, Sc, pc=PSEUDO):
    """pseudobulk log2FC. CPM library = total UMI of the pseudobulk inside the (matched) 19,720-gene universe."""
    cpm_t = St / St.sum() * 1e6; cpm_c = Sc / Sc.sum() * 1e6
    return np.log2((cpm_t + pc) / (cpm_c + pc))


def all_pseudobulks(data):
    """dict[(expt, drug)] -> {line: dict(St, Sc, nt, nc, dep)}"""
    out = {}
    for expt, cond, _ in CONDS:
        if cond == "DMSO":
            continue
        lt, St, nt, dt = group_sums(data, expt, cond)
        lc, Sc, nc, dc = group_sums(data, expt, "DMSO")
        ci = {l: i for i, l in enumerate(lc)}
        d = {}
        for i, l in enumerate(lt):
            if l in ci:
                d[l] = dict(St=St[i], Sc=Sc[ci[l]], nt=int(nt[i]), nc=int(nc[ci[l]]), dep=dt[l])
        out[(expt, cond)] = d
    return out


def cmd_truth(a, data, pb, matched):
    genes_up = np.array(universe()[1])[matched]
    rows = []
    for (expt, drug), d in pb.items():
        for l, r in d.items():
            if r["nt"] >= MIN_CELLS and r["nc"] >= MIN_CELLS:
                v = lfc(r["St"][matched], r["Sc"][matched])
                rows.append(pd.DataFrame(dict(line=l, depmap_id=r["dep"], expt=expt, drug=drug, gene_upper=genes_up, log2FoldChange=v,
                                              n_treated_cells=r["nt"], n_ctrl_cells=r["nc"], counts_treated=r["St"][matched].astype(np.int64),
                                              counts_ctrl=r["Sc"][matched].astype(np.int64))))
    t = pd.concat(rows, ignore_index=True)
    (OUT / "truth").mkdir(parents=True, exist_ok=True)
    f = OUT / "truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet"
    t.to_parquet(f, index=False)
    print("truth", t.shape, t.groupby(["expt", "drug"]).line.nunique().to_dict())
    return t, f


def matched_mask(W):
    _, uni = universe()
    hs = set()
    for _, _, fold in CONDS:
        hs.add(sha256(folder(W, fold) / "genes.tsv"))
    assert len(hs) == 1, "genes.tsv differs between experiments"
    g = set(pd.read_csv(folder(W, CONDS[0][2]) / "genes.tsv", sep="\t", header=None)[1].astype(str).str.upper())
    return np.array([x in g for x in uni])


# ------------------------------------------------------------------ reliability
FILTERS = [0, 20, 50, 100, 200]   # min total raw counts (treated + control) in the experiment for a gene to be used


def passes(St, Sc, F):
    return (St + Sc) >= max(F, 1)


def m1(top_src, lfc_tgt, ok_tgt, k=K_TOP):
    """top_src: (up_idx, down_idx) gene indices; scored vs target LFC on genes passing target filter. Missing genes dropped."""
    up, dn = top_src
    u = up[ok_tgt[up]]; d = dn[ok_tgt[dn]]
    fu = float((lfc_tgt[u] > 0).mean()) if len(u) else np.nan
    fd = float((lfc_tgt[d] < 0).mean()) if len(d) else np.nan
    return 0.5 * (fu + fd), fu, fd, len(u) + len(d)


def top_lists(v, ok, k=K_TOP):
    idx = np.where(ok)[0]
    o = idx[np.argsort(-v[idx], kind="stable")]
    return o[:k], o[::-1][:k]


def pair_metrics(va, oka, vb, okb):
    """a = reference list source, b = target; both full-length vectors over matched genes."""
    both = oka & okb
    res = {}
    res["n_genes_both"] = int(both.sum())
    if both.sum() > 10:
        x, y = va[both], vb[both]
        res["pearson"] = float(st.pearsonr(x, y)[0]); res["spearman"] = float(st.spearmanr(x, y)[0])
        nz = (x != 0) & (y != 0)
        res["sign_agree_all"] = float((np.sign(x[nz]) == np.sign(y[nz])).mean())
        big = np.abs(x) >= 0.25
        res["sign_agree_absA_ge_0.25"] = float((np.sign(x[big & nz]) == np.sign(y[big & nz])).mean()) if (big & nz).sum() else np.nan
    ab = m1(top_lists(va, oka), vb, okb)
    ba = m1(top_lists(vb, okb), va, oka)
    res.update(M1_a_to_b=ab[0], M1_b_to_a=ba[0], M1_mean=0.5 * (ab[0] + ba[0]),
               up_a_to_b=ab[1], down_a_to_b=ab[2], up_b_to_a=ba[1], down_b_to_a=ba[2], n_scored_a_to_b=ab[3], n_scored_b_to_a=ba[3])
    return res


def cmd_reliability(a, pb, matched):
    """Trametinib in both expts: within-line cross-experiment vs across-line; relaxed cell threshold (>=10 in all 4 groups) with n recorded."""
    A, B = pb[(3, "Trametinib")], pb[(10, "Trametinib")]
    common = sorted(set(A) & set(B))
    elig = [l for l in common if min(A[l]["nt"], A[l]["nc"], B[l]["nt"], B[l]["nc"]) >= 10]
    vec = {}
    for l in elig:
        vec[("a", l)] = lfc(A[l]["St"][matched], A[l]["Sc"][matched]); vec[("b", l)] = lfc(B[l]["St"][matched], B[l]["Sc"][matched])
    rows = []; base = []
    for F in FILTERS:
        ok = {}
        for l in elig:
            ok[("a", l)] = passes(A[l]["St"][matched], A[l]["Sc"][matched], F); ok[("b", l)] = passes(B[l]["St"][matched], B[l]["Sc"][matched], F)
        for l in elig:
            mn = min(A[l]["nt"], A[l]["nc"], B[l]["nt"], B[l]["nc"])
            r = pair_metrics(vec[("a", l)], ok[("a", l)], vec[("b", l)], ok[("b", l)])
            # across-line baseline for this line: its expt3 list vs every other line's expt10 truth (and reverse)
            xs = []
            for m in elig:
                if m == l:
                    continue
                q = pair_metrics(vec[("a", l)], ok[("a", l)], vec[("b", m)], ok[("b", m)])
                xs.append(q)
            xdf = pd.DataFrame(xs)
            base_line = {f"across_{k}": float(xdf[k].mean()) for k in ["pearson", "spearman", "sign_agree_all", "M1_a_to_b", "M1_b_to_a", "M1_mean"]}
            # x-line in the other direction: other line's expt3 list vs this line's expt10 truth -> captured by M1_b_to_a of (m, l); compute explicitly
            ys = [pair_metrics(vec[("a", m)], ok[("a", m)], vec[("b", l)], ok[("b", l)]) for m in elig if m != l]
            ydf = pd.DataFrame(ys)
            base_line["across_M1_other_expt3_to_this_expt10"] = float(ydf["M1_a_to_b"].mean())
            rows.append(dict(line=l, depmap_id=A[l]["dep"], count_filter=F, min_cells=mn, n3_trt=A[l]["nt"], n3_ctrl=A[l]["nc"],
                             n10_trt=B[l]["nt"], n10_ctrl=B[l]["nc"], **r, **base_line))
    R = pd.DataFrame(rows)
    R["meets_40"] = R.min_cells >= MIN_CELLS
    R.to_csv(OUT / "reliability_trametinib_cross_experiment_per_line.csv", index=False)
    return R


def summarise_reliability(R):
    out = []
    cols = ["pearson", "spearman", "sign_agree_all", "sign_agree_absA_ge_0.25", "M1_mean", "M1_a_to_b", "M1_b_to_a", "across_pearson",
            "across_spearman", "across_sign_agree_all", "across_M1_mean"]
    for sub, m in [("all_lines_ge10", R.min_cells >= 10), ("lines_ge40", R.meets_40), ("lines_20_39", (R.min_cells >= 20) & (R.min_cells < 40))]:
        for F, g in R[m].groupby("count_filter"):
            row = dict(subset=sub, count_filter=F, n_lines=len(g))
            for c in cols:
                row[c + "_median"] = float(g[c].median()); row[c + "_q25"] = float(g[c].quantile(.25)); row[c + "_q75"] = float(g[c].quantile(.75))
            row["frac_lines_within_gt_across_M1"] = float((g.M1_mean > g.across_M1_mean).mean())
            out.append(row)
    S = pd.DataFrame(out); S.to_csv(OUT / "reliability_trametinib_summary.csv", index=False)
    # dependence on cell number (binned by min cells over the 4 groups), filter 50
    g = R[R.count_filter == 50].copy()
    g["cell_bin"] = pd.cut(g.min_cells, [9, 19, 29, 39, 59, 99, 1000], labels=["10-19", "20-29", "30-39", "40-59", "60-99", "100+"])
    D = g.groupby("cell_bin", observed=True).agg(n_lines=("line", "size"), M1_median=("M1_mean", "median"), M1_across_median=("across_M1_mean", "median"),
                                                  spearman_median=("spearman", "median"), across_spearman_median=("across_spearman", "median")).reset_index()
    D.to_csv(OUT / "reliability_trametinib_by_cell_bin_filter50.csv", index=False)
    rho = {f"spearman_{c}_vs_min_cells_F{F}": float(st.spearmanr(gg.min_cells, gg[c])[0]) for F, gg in R.groupby("count_filter") for c in ["M1_mean", "spearman"]}
    return S, D, rho


# ------------------------------------------------------------------ split-half (applies to all drugs, incl. those without a replicate)
SPLIT_SEED = 20261216
N_SPLITS = 5
N_BASE_LINES = 12


def cmd_split_half(a, data, matched):
    """Random split of treated and DMSO cells of one line into halves (A,B); M1 etc. between halves. Same metrics as cross-experiment.
    Baseline: half A of line X vs half B of 12 randomly chosen other eligible lines of the same (expt, drug)."""
    rng = np.random.default_rng(SPLIT_SEED)
    rows = []
    for expt, cond, _ in CONDS:
        if cond == "DMSO":
            continue
        T, C = data[(expt, cond)], data[(expt, "DMSO")]
        ct, cc = T["cls"].singlet_ID.values, C["cls"].singlet_ID.values
        elig = sorted(l for l in set(ct) & set(cc) if (ct == l).sum() >= MIN_CELLS and (cc == l).sum() >= MIN_CELLS)
        idx_t = {l: np.where(ct == l)[0] for l in elig}; idx_c = {l: np.where(cc == l)[0] for l in elig}
        for sp_i in range(N_SPLITS):
            halves = {}
            for l in elig:
                pt = rng.permutation(idx_t[l]); pc_ = rng.permutation(idx_c[l])
                h = {}
                for k, (it, ic) in enumerate([(pt[: len(pt) // 2], pc_[: len(pc_) // 2]), (pt[len(pt) // 2:], pc_[len(pc_) // 2:])]):
                    St = np.asarray(T["X"][it].sum(0)).ravel()[matched]; Sc = np.asarray(C["X"][ic].sum(0)).ravel()[matched]
                    h[k] = (St, Sc, lfc(St, Sc))
                halves[l] = h
            for F in (20, 50):
                for l in elig:
                    A, B = halves[l][0], halves[l][1]
                    r = pair_metrics(A[2], passes(A[0], A[1], F), B[2], passes(B[0], B[1], F))
                    oth = [m for m in rng.permutation([x for x in elig if x != l])[:N_BASE_LINES]]
                    bs = [pair_metrics(A[2], passes(A[0], A[1], F), halves[m][1][2], passes(halves[m][1][0], halves[m][1][1], F)) for m in oth]
                    bdf = pd.DataFrame(bs)
                    rows.append(dict(expt=expt, drug=cond, line=l, split=sp_i, count_filter=F, n_trt=len(idx_t[l]), n_ctrl=len(idx_c[l]),
                                     **{k: r.get(k) for k in ["n_genes_both", "pearson", "spearman", "sign_agree_all", "M1_mean", "M1_a_to_b", "M1_b_to_a"]},
                                     across_M1_mean=float(bdf.M1_mean.mean()), across_spearman=float(bdf.spearman.mean())))
    D = pd.DataFrame(rows)
    L = D.groupby(["expt", "drug", "line", "count_filter", "n_trt", "n_ctrl"], as_index=False).mean(numeric_only=True).drop(columns="split")
    L.to_csv(OUT / "reliability_split_half_per_line.csv", index=False)
    L["n_min"] = np.minimum(L.n_trt, L.n_ctrl)
    L["cell_bin"] = pd.cut(L.n_min, [39, 59, 99, 199, 10000], labels=["40-59", "60-99", "100-199", "200+"])
    S = L.groupby(["expt", "drug", "count_filter", "cell_bin"], observed=True).agg(
        n_lines=("line", "size"), M1_median=("M1_mean", "median"), M1_q25=("M1_mean", lambda x: x.quantile(.25)), M1_q75=("M1_mean", lambda x: x.quantile(.75)),
        across_M1_median=("across_M1_mean", "median"), spearman_median=("spearman", "median"), across_spearman_median=("across_spearman", "median")).reset_index()
    S.to_csv(OUT / "reliability_split_half_summary.csv", index=False)
    S2 = L.groupby(["expt", "drug", "count_filter"]).agg(n_lines=("line", "size"), M1_median=("M1_mean", "median"), across_M1_median=("across_M1_mean", "median"),
                                                          spearman_median=("spearman", "median"), across_spearman_median=("across_spearman", "median"),
                                                          frac_lines_within_gt_across=("M1_mean", lambda x: np.nan)).reset_index()
    S2["frac_lines_within_gt_across"] = L.assign(w=L.M1_mean > L.across_M1_mean).groupby(["expt", "drug", "count_filter"]).w.mean().values
    S2.to_csv(OUT / "reliability_split_half_summary_by_drug.csv", index=False)
    return L, S, S2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fetch", "qc", "core", "tahoe", "inputs", "all"])
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    if a.mode in ("fetch", "all"):
        cmd_fetch(a)
    data, qc = cmd_qc(a)
    matched = matched_mask(a.work)
    pb = all_pseudobulks(data)
    if a.mode in ("core", "all"):
        t, f = cmd_truth(a, data, pb, matched)
        R = cmd_reliability(a, pb, matched)
        S, D, rho = summarise_reliability(R)
        print(S.to_string()); print(D.to_string()); print(rho)
        L, SS, S2 = cmd_split_half(a, data, matched); print(S2.to_string()); print(SS.to_string())


if __name__ == "__main__":
    main()
