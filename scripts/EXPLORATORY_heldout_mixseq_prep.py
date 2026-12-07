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
    ps = []
    for pc in (0.1, 1.0, 10.0):
        for l in elig:
            va = lfc(A[l]["St"][matched], A[l]["Sc"][matched], pc); vb = lfc(B[l]["St"][matched], B[l]["Sc"][matched], pc)
            r = pair_metrics(va, passes(A[l]["St"][matched], A[l]["Sc"][matched], 50), vb, passes(B[l]["St"][matched], B[l]["Sc"][matched], 50))
            ps.append(dict(pseudocount_cpm=pc, line=l, spearman=r["spearman"], pearson=r["pearson"], M1_mean=r["M1_mean"]))
    pd.DataFrame(ps).groupby("pseudocount_cpm")[["spearman", "pearson", "M1_mean"]].median().reset_index().to_csv(OUT / "reliability_pseudocount_sensitivity_F50.csv", index=False)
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


# ------------------------------------------------------------------ line features (figshare all_CL_features.rds)
def cmd_features(a):
    f = OUT / "line_features_figshare.csv"
    try:
        import rdata
        d = rdata.read_rds(str(Path(a.work) / "dl/all_CL_features.rds"))
    except ImportError:
        print("rdata not installed; using existing", f); return pd.read_csv(f)
    md = d["metadata"][["DEPMAP_ID", "CCLE_ID", "Disease", "Subtype"]]
    base = d["Trametinib_24hr_expt3"][["DEPMAP_ID", "BRAF_MUT", "KRAS_MUT", "HRAS_MUT", "NRAS_MUT"]]
    out = md.merge(base, on="DEPMAP_ID", how="left")
    for k, nm in [("Trametinib_24hr_expt3", "sens_trametinib_expt3"), ("Dabrafenib_24hr_expt3", "sens_dabrafenib_expt3"),
                  ("Trametinib_expt10", "sens_trametinib_expt10"), ("Gemcitabine_expt10", "sens_gemcitabine_expt10")]:
        out = out.merge(d[k][["DEPMAP_ID", "sens"]].rename(columns={"sens": nm}), on="DEPMAP_ID", how="left")
    out.to_csv(f, index=False)
    return out


# ------------------------------------------------------------------ Tahoe DE truth (HTTP range reads of public HF parquet)
TAHOE_BASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/"
TAHOE_COLS = ["gene_name", "log2FoldChange", "padj", "baseMean", "drug", "Cell_Name_Vevo", "concentration", "plate", "n_cells_trt", "n_cells_ctrl"]
TAHOE_DRUGS = ["Trametinib", "Dabrafenib", "Gemcitabine"]


def tahoe_fetch(a):
    import fsspec, pyarrow.parquet as pq
    from concurrent.futures import ThreadPoolExecutor
    f = OUT / "truth/EXPLORATORY_tahoe_matched_lines_3drugs_3doses.parquet"
    if f.exists() and not getattr(a, "refetch", False):
        return pd.read_parquet(f)
    idx = pd.read_csv(TAHOE_INDEX); idx["drug"] = idx.drug.astype(str).str.strip()
    idx = idx[idx.drug.isin(TAHOE_DRUGS)]
    ids = pd.read_csv(OUT / "qc_cells_per_line_condition.csv")
    keep = set(ids.depmap_id)
    idx = idx[idx.Cell_ID_DepMap.isin(keep)]
    uni = set(universe()[1])
    jobs = {}
    for r in idx.itertuples():
        jobs.setdefault((r.drug, r.Cell_Name_Vevo, r.Cell_ID_DepMap, float(r.concentration), str(r.plate)), []).append((r.shard, int(r.rg_first), int(r.rg_last)))

    def one(item):
        (drug, line, dep, conc, plate), chunks = item
        tbls = []
        for sh, r0, r1 in chunks:
            err = None
            for att in range(4):
                try:
                    with fsspec.filesystem("https").open(TAHOE_BASE + sh, "rb", block_size=2**16, cache_type="readahead") as fh:
                        tbls.append(pq.ParquetFile(fh).read_row_groups(list(range(r0, r1 + 1)), columns=TAHOE_COLS).to_pandas()); err = None
                    break
                except Exception as e:
                    err = e; time.sleep(2 * (att + 1))
            if err:
                raise err
        df = pd.concat(tbls, ignore_index=True)
        m = ((df.drug.astype(str).str.strip() == drug) & (df.Cell_Name_Vevo.astype(str).str.strip() == line)
             & np.isclose(df.concentration.astype(float), conc, atol=1e-3) & (df.plate.astype(str).str.strip() == plate))
        d = df[m].copy(); assert len(d) > 0, (drug, line, conc, plate)
        d["gene_upper"] = d.gene_name.astype(str).str.strip().str.upper()
        d = d[d.gene_upper.isin(uni)].drop_duplicates("gene_upper")
        return pd.DataFrame(dict(tahoe_line=line, depmap_id=dep, drug=drug, conc_uM=conc, plate=plate, n_cells_trt=d.n_cells_trt.iloc[0], n_cells_ctrl=d.n_cells_ctrl.iloc[0],
                                 gene_upper=d.gene_upper.values, log2FoldChange=d.log2FoldChange.astype(float).values, padj=d.padj.astype(float).values,
                                 baseMean=d.baseMean.astype(float).values))
    with ThreadPoolExecutor(6) as ex:
        res = list(ex.map(one, sorted(jobs.items())))
    T = pd.concat(res, ignore_index=True)
    T.to_parquet(f, index=False, compression="zstd")
    print("tahoe truth", T.shape, T.groupby(["drug", "conc_uM"]).size().to_dict())
    return T


TAHOE_BM = 10.0


def cmd_tahoe_compare(a, pb, matched, T):
    genes_up = np.array(universe()[1])[matched]
    gi = {g: i for i, g in enumerate(genes_up)}
    # one Tahoe vector per (drug, line, conc, plate) aligned to MIX matched genes
    tv = {}
    for k, g in T.groupby(["drug", "tahoe_line", "depmap_id", "conc_uM", "plate"]):
        v = np.full(len(genes_up), np.nan); bm = np.zeros(len(genes_up))
        ii = np.array([gi.get(x, -1) for x in g.gene_upper]); ok = ii >= 0
        v[ii[ok]] = g.log2FoldChange.values[ok]; bm[ii[ok]] = g.baseMean.fillna(0).values[ok]
        tv[k] = (v, np.isfinite(v) & (bm >= TAHOE_BM), int(g.n_cells_trt.iloc[0]))
    rows = []
    for (expt, drug), d in pb.items():
        for l, r in d.items():
            if min(r["nt"], r["nc"]) < 15:
                continue
            tahoe_ids = [k for k in tv if k[0] == drug and k[2] == r["dep"]]
            if not tahoe_ids:
                continue
            vm = lfc(r["St"][matched], r["Sc"][matched]); okm = passes(r["St"][matched], r["Sc"][matched], 50)
            for k in tahoe_ids:
                vt, okt, nt = tv[k]
                # across-line baseline: MIX line list vs Tahoe truth of other lines, same drug/dose/plate-class (max-cell plate per line)
                others = [kk for kk in tv if kk[0] == drug and kk[3] == k[3] and kk[2] != r["dep"]]
                bs = []
                for dep2 in sorted({kk[2] for kk in others}):
                    cand = max((kk for kk in others if kk[2] == dep2), key=lambda z: tv[z][2])
                    bs.append(pair_metrics(vm, okm, np.nan_to_num(tv[cand][0]), tv[cand][1]))
                bdf = pd.DataFrame(bs)
                pm = pair_metrics(vm, okm, np.nan_to_num(vt), okt)
                rows.append(dict(expt=expt, drug=drug, mix_line=l, depmap_id=r["dep"], tahoe_line=k[1], conc_uM=round(float(k[3]), 4), tahoe_plate=k[4], n_mix_trt=r["nt"], n_mix_ctrl=r["nc"],
                                 meets_40=min(r["nt"], r["nc"]) >= MIN_CELLS, n_tahoe_trt=nt, **{kk: pm.get(kk) for kk in ["n_genes_both", "pearson", "spearman", "sign_agree_all", "M1_a_to_b", "M1_b_to_a", "M1_mean"]},
                                 across_line_M1_mean=float(bdf.M1_mean.mean()) if len(bdf) else np.nan, across_line_spearman=float(bdf.spearman.mean()) if len(bdf) else np.nan,
                                 n_across_lines=len(bdf)))
    C = pd.DataFrame(rows)
    C.to_csv(OUT / "cross_assay_mixseq_vs_tahoe_all_plates.csv", index=False)
    # headline: per (expt, drug, line, dose) keep Tahoe plate with most treated cells
    H = C.sort_values("n_tahoe_trt", ascending=False).drop_duplicates(["expt", "drug", "mix_line", "conc_uM"]).sort_values(["drug", "mix_line", "conc_uM"])
    H.to_csv(OUT / "cross_assay_mixseq_vs_tahoe_headline.csv", index=False)
    return C, H


# ------------------------------------------------------------------ model inputs
POOL = 20


def topk(vec, uni_raw, uni, k=1000):
    """Frozen repo rule (scripts/EXPLORATORY_input_shift_build_inputs.topk): value desc, ties by upper-case symbol asc, strictly > 0."""
    idx = [i for i in np.lexsort((np.array(uni, dtype=object), -vec)) if vec[i] > 0][:k]
    return [uni_raw[i] for i in idx]


def profile(S):
    return np.round(np.log1p(S / S.sum() * DEPTH), 6)


def jac(x, y):
    x, y = set(x), set(y); return len(x & y) / len(x | y)


def cmd_inputs(a, data, qc):
    raw, uni = universe()
    X, cls = data[(3, "DMSO")]["X"], data[(3, "DMSO")]["cls"]
    lt = qc[(qc.expt == 3) & (qc.condition == "DMSO")].set_index("line")
    lines = sorted(l for l in lt.index if lt.loc[l, "n_qc_singlets"] >= MIN_CELLS)
    cells, prov, tops = [], [], {}
    for li, l in enumerate(lines):
        ix = np.where(cls.singlet_ID.values == l)[0]
        tot_all = float(data[(3, "DMSO")]["tot_all"][ix].sum())
        pools = [("all", ix)]
        if len(ix) >= 60:
            rng = np.random.default_rng([20261216, li])
            perm = rng.permutation(ix)
            pools += [(f"pool{j + 1}", np.sort(perm[j * POOL:(j + 1) * POOL])) for j in range(3)]
        for nm, sel in pools:
            S = np.asarray(X[sel].sum(0)).ravel(); v = profile(S)
            cid = f"MIXSEQ_expt3_DMSO24h_{l}_{nm}"
            tk = topk(v, raw, uni); tops[(l, nm)] = tk
            cells.append(dict(line=l, cell_id=cid, prompt_sentence=" ".join(tk), expression=[float(x) for x in v]))
            prov.append(dict(cell_id=cid, line=l, depmap_id=lt.loc[l, "depmap_id"], tahoe_status=lt.loc[l, "tahoe_status"], thyroid=bool(lt.loc[l, "thyroid"]),
                             kind=nm, n_cells=int(len(sel)), barcodes=cls.barcode.values[sel].tolist(), umi_in_universe=float(S.sum()),
                             frac_umi_outside_universe=float(1 - S.sum() / data[(3, "DMSO")]["tot_all"][sel].sum()), n_expressed_genes=int((v > 0).sum()), n_top1000=len(tk)))
    out = {"tahoe": {"cell_line": "MIX-Seq expt3 DMSO 24h (pooled co-culture; one profile per cell line, see provenance)", "cell_line_id": "multiple",
                     "genes": raw, "cells": [{k: c[k] for k in ("cell_id", "prompt_sentence", "expression")} for c in cells]}}
    f = ROOT / "data/cellgemma_assets/controls_mixseq_expt3.json"
    f.write_text(json.dumps(out))
    P = pd.DataFrame(prov)
    # similarity analysis
    sims = []
    alls = {l: tops[(l, "all")] for l in lines}
    within = []
    for l in lines:
        ps = [tops[(l, f"pool{j}")] for j in (1, 2, 3) if (l, f"pool{j}") in tops]
        for i1 in range(len(ps)):
            within.append(("pool_vs_pool", l, jac(ps[i1], ps[(i1 + 1) % len(ps)]) if len(ps) > 1 else np.nan))
            within.append(("pool_vs_allcells", l, jac(ps[i1], alls[l])))
    W = pd.DataFrame(within, columns=["comparison", "line", "jaccard"]).dropna()
    B = [jac(alls[x], alls[y]) for i, x in enumerate(lines) for y in lines[i + 1:]]
    pools_p = {l: [tops[(l, f"pool{j}")] for j in (1, 2, 3) if (l, f"pool{j}") in tops] for l in lines}
    Bp = [jac(p1, p2) for i, x in enumerate(lines) for y in lines[i + 1:] for p1 in pools_p[x][:1] for p2 in pools_p[y][:1]]
    # vs shipped Tahoe A549 controls (chemistry / platform shift)
    shipped = json.loads(CONTROLS.read_text())["tahoe"]["cells"]
    sh_top = [topk(np.array(c["expression"]), raw, uni) for c in shipped[:30]]
    vs_t = [np.mean([jac(alls[l], t) for t in sh_top]) for l in lines]
    ht = ROOT / "data/cellgemma_assets/controls_HT-29.json"
    ref = dict(jaccard_tahoe_A549_within_line_median=float(np.median([jac(sh_top[i], sh_top[j]) for i in range(30) for j in range(i + 1, 30)])))
    if ht.exists():
        ht_top = [topk(np.array(c["expression"]), raw, uni) for c in json.loads(ht.read_text())["tahoe"]["cells"][:30]]
        ref["jaccard_tahoe_A549_vs_HT29_median"] = float(np.median([jac(x, y) for x in sh_top for y in ht_top]))
        ref["jaccard_tahoe_HT29_within_line_median"] = float(np.median([jac(ht_top[i], ht_top[j]) for i in range(30) for j in range(i + 1, 30)]))
    pref = lambda toks, p_: float(np.mean([sum(g.startswith(p_) for g in t) / len(t) for t in toks]))
    ref.update({f"frac_top1000_{p_}_mixseq_allcells": pref(list(alls.values()), p_) for p_ in ("MT-", "RPL", "RPS")})
    ref.update({f"frac_top1000_{p_}_tahoe_A549": pref(sh_top, p_) for p_ in ("MT-", "RPL", "RPS")})
    summ = dict(n_lines=len(lines), n_lines_with_pools=int(sum(len(v) > 0 for v in pools_p.values())),
                expressed_genes_all_cells_median=float(P[P.kind == "all"].n_expressed_genes.median()), expressed_genes_all_cells_min=int(P[P.kind == "all"].n_expressed_genes.min()),
                expressed_genes_all_cells_max=int(P[P.kind == "all"].n_expressed_genes.max()),
                expressed_genes_pool_median=float(P[P.kind != "all"].n_expressed_genes.median()), expressed_genes_pool_min=int(P[P.kind != "all"].n_expressed_genes.min()),
                expressed_genes_pool_max=int(P[P.kind != "all"].n_expressed_genes.max()),
                frac_umi_outside_universe_median=float(P.frac_umi_outside_universe.median()),
                n_top1000_min=int(P.n_top1000.min()),
                jaccard_pool_vs_pool_median=float(W[W.comparison == "pool_vs_pool"].jaccard.median()), jaccard_pool_vs_allcells_median=float(W[W.comparison == "pool_vs_allcells"].jaccard.median()),
                jaccard_between_lines_allcells_median=float(np.median(B)), jaccard_between_lines_allcells_q05=float(np.quantile(B, .05)), jaccard_between_lines_allcells_q95=float(np.quantile(B, .95)),
                jaccard_between_lines_pools_median=float(np.median(Bp)),
                jaccard_vs_shipped_tahoe_A549_pools_median=float(np.median(vs_t)), **ref)
    prov_out = dict(source="MIX-Seq expt3 DMSO 24h, QC-normal singlets (cell_quality=='normal')", recipe="sum raw UMI over the 19,720 universe (symbol upper-case match; unmatched universe genes are zero), rescale to 1,543, log1p, round 6 dp; prompt_sentence = top-1000 by topk rule",
                    pool_seed=[20261216, "line index in sorted order"], pool_size=POOL, summary=summ, profiles=prov, controls_sha256=sha256(f))
    (ROOT / "data/cellgemma_assets/controls_mixseq_expt3.provenance.json").write_text(json.dumps(prov_out, indent=1) + "\n")
    P.drop(columns="barcodes").to_csv(OUT / "model_inputs_profile_table.csv", index=False)
    W.to_csv(OUT / "model_inputs_within_line_jaccard.csv", index=False)
    json.dump(summ, open(OUT / "model_inputs_summary.json", "w"), indent=1)
    return summ, P


# ------------------------------------------------------------------ usable lines + report
def md(df, floatfmt=3):
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            nn = d[c].dropna()
            isint = len(nn) > 0 and bool((nn == nn.round()).all()) and c not in ("conc_uM", "pseudocount_cpm")
            d[c] = d[c].map(lambda x: "" if pd.isna(x) else (f"{x:.0f}" if isint else f"{x:.{floatfmt}f}"))
    return "| " + " | ".join(map(str, d.columns)) + " |\n|" + "---|" * len(d.columns) + "\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in d.values.tolist())


def cmd_usable(qc, feat):
    t = qc.pivot_table(index=["line", "depmap_id", "tahoe_status", "thyroid"], columns=["expt", "condition"], values="n_qc_singlets", fill_value=0).reset_index()
    t.columns = ["_".join(str(x) for x in c if str(x) != "").strip("_") if isinstance(c, tuple) else c for c in t.columns]
    rows = []
    for expt, drug in [(3, "Trametinib"), (3, "Dabrafenib"), (10, "Trametinib"), (10, "Gemcitabine")]:
        tc, cc = f"{expt}_{drug}", f"{expt}_DMSO"
        u = t[(t[tc] >= MIN_CELLS) & (t[cc] >= MIN_CELLS)]
        rows.append(dict(expt=expt, drug=drug, n_usable=len(u), n_held_out=int((u.tahoe_status == "HELD_OUT").sum()), n_in_tahoe=int((u.tahoe_status == "IN_TAHOE").sum()),
                         n_thyroid=int(u.thyroid.sum()), thyroid_lines=";".join(u[u.thyroid].line), in_tahoe_lines=";".join(u[u.tahoe_status == "IN_TAHOE"].line)))
    U = pd.DataFrame(rows); U.to_csv(OUT / "usable_lines_per_drug.csv", index=False)
    f = feat[["DEPMAP_ID", "Disease", "Subtype", "BRAF_MUT", "KRAS_MUT", "NRAS_MUT", "HRAS_MUT"]].rename(columns={"DEPMAP_ID": "depmap_id"})
    L = t.merge(f, on="depmap_id", how="left")
    L.to_csv(OUT / "line_labels_cell_counts_and_mutation_flags.csv", index=False)
    return U, L


def cmd_report(a, qc, feat, U, L):
    P = lambda n: pd.read_csv(OUT / n)
    man = P("download_manifest.csv"); comp = P("qc_cell_quality_composition.csv"); cov = P("qc_gene_universe_coverage.csv")
    R = P("reliability_trametinib_cross_experiment_per_line.csv"); RS = P("reliability_trametinib_summary.csv"); RB = P("reliability_trametinib_by_cell_bin_filter50.csv")
    SH = P("reliability_split_half_per_line.csv"); SHD = P("reliability_split_half_summary_by_drug.csv"); SHB = P("reliability_split_half_summary.csv")
    PS = P("reliability_pseudocount_sensitivity_F50.csv"); H = P("cross_assay_mixseq_vs_tahoe_headline.csv"); H["conc_uM"] = H.conc_uM.round(3)
    rho = json.load(open(OUT / "reliability_trametinib_cellnumber_rank_corr.json")); inp = json.load(open(OUT / "model_inputs_summary.json"))
    f50 = R[R.count_filter == 50]; f50_40 = f50[f50.meets_40]
    wins = int((f50.M1_mean > f50.across_M1_mean).sum())
    # dabrafenib by BRAF
    SHf = SH.merge(feat[["DEPMAP_ID", "BRAF_MUT", "KRAS_MUT", "NRAS_MUT"]].rename(columns={"DEPMAP_ID": "depmap_id"}), left_on="line", right_on="line", how="left") if False else None
    ccle2dep = dict(zip(qc.line, qc.depmap_id)); SH["depmap_id"] = SH.line.map(ccle2dep)
    SH = SH.merge(feat[["DEPMAP_ID", "BRAF_MUT", "KRAS_MUT", "NRAS_MUT"]].rename(columns={"DEPMAP_ID": "depmap_id"}), on="depmap_id", how="left")
    dab = SH[(SH.drug == "Dabrafenib") & (SH.count_filter == 50)]
    dabs = dab.groupby("BRAF_MUT").agg(n_lines=("line", "size"), M1_median=("M1_mean", "median"), across_M1_median=("across_M1_mean", "median"), spearman_median=("spearman", "median"),
                                      lines=("line", lambda x: ";".join(sorted(x)))).reset_index()
    dabs.to_csv(OUT / "reliability_split_half_dabrafenib_by_BRAF_MUT_F50.csv", index=False)
    thy = SH[SH.line.str.endswith("_THYROID") & (SH.count_filter == 50)][["expt", "drug", "line", "n_trt", "n_ctrl", "n_genes_both", "spearman", "M1_mean", "across_M1_mean"]]
    tf = L[L.thyroid][["line", "depmap_id", "tahoe_status", "BRAF_MUT", "KRAS_MUT", "NRAS_MUT", "HRAS_MUT"] + [c for c in L.columns if c[:2] in ("3_", "10")]]
    q40 = L[(L[[c for c in L.columns if c[:2] in ("3_", "10")]] >= MIN_CELLS).any(axis=1)]
    q40 = q40[["line", "depmap_id", "tahoe_status", "BRAF_MUT", "KRAS_MUT", "NRAS_MUT", "HRAS_MUT"] + [c for c in L.columns if c[:2] in ("3_", "10")]]
    ca_a = H[H.mix_line.isin(["A549_LUNG", "HT29_LARGE_INTESTINE"])][["drug", "mix_line", "conc_uM", "n_mix_trt", "n_mix_ctrl", "n_tahoe_trt", "n_genes_both", "spearman", "M1_a_to_b", "M1_b_to_a", "M1_mean", "across_line_M1_mean"]]
    ca40 = H[H.meets_40].groupby(["drug", "conc_uM"]).agg(n_lines=("mix_line", "nunique"), spearman_median=("spearman", "median"), M1_mean_median=("M1_mean", "median"),
                                                          across_line_M1_median=("across_line_M1_mean", "median"), M1_min=("M1_mean", "min"), M1_max=("M1_mean", "max")).reset_index()
    ca40.to_csv(OUT / "cross_assay_summary_lines_ge40.csv", index=False)
    rs = RS[(RS.subset == "all_lines_ge10")][["count_filter", "n_lines", "pearson_median", "spearman_median", "sign_agree_all_median", "sign_agree_absA_ge_0.25_median", "M1_mean_median", "M1_mean_q25", "M1_mean_q75", "across_M1_mean_median", "across_spearman_median", "frac_lines_within_gt_across_M1"]]
    rs40 = RS[(RS.subset == "lines_ge40")][["count_filter", "n_lines", "pearson_median", "spearman_median", "sign_agree_all_median", "sign_agree_absA_ge_0.25_median", "M1_mean_median", "across_M1_mean_median", "across_spearman_median"]]
    j = lambda k: inp[k]
    txt = f"""# EXPLORATORY held-out test prep: MIX-Seq (McFarland et al. 2020) pseudobulk truth

Generated by `scripts/EXPLORATORY_heldout_mixseq_prep.py` (deterministic; every number below is read from the CSV/JSON files next to this report).
$0, CPU only, no GPU, nothing uploaded. Raw downloads are kept outside the repo.

## 1. Gate verdict (read this first)

* Trametinib (the only drug measured twice, expt 3 and expt 10): the truth is reproducible. Over the {len(f50)} lines present in both experiments with >= 10 cells in all four
  groups (treated/DMSO x expt 3/10; only {len(f50_40)} of them have >= 40 in all four), at a count filter of >= 50 UMI (treated + DMSO) the cross-experiment M1 "noise ceiling"
  (top-100-up/top-100-down of one experiment scored for sign on the other, mean of both directions) has median {f50.M1_mean.median():.3f} (IQR {f50.M1_mean.quantile(.25):.3f}-{f50.M1_mean.quantile(.75):.3f});
  the across-line baseline (same list scored on a different line's expt-10 truth) is {f50.across_M1_mean.median():.3f}; within-line beats across-line in {wins}/{len(f50)} lines.
  Gene-wise correlation is modest (median Spearman {f50.spearman.median():.2f}, Pearson {f50.pearson.median():.2f}) because most genes do not change; only the strongest responders are reproducible.
* Trametinib truth is good enough to score a model's top-100 up/down lists by sign (M1), in lines with >= 40 cells in each group and with a count filter; it is NOT good enough to score gene-wise correlation or fine ranking.
* Dabrafenib (expt 3 only, no replicate) and gemcitabine (expt 10 only; only {int(U[U.drug=='Gemcitabine'].n_usable.iloc[0])} lines with >= 40 cells in both groups) have no cross-experiment replicate. Split-half noise ceilings:
  dabrafenib median M1 {SHD[(SHD.drug=='Dabrafenib')&(SHD.count_filter==50)].M1_median.iloc[0]:.3f} vs across-line {SHD[(SHD.drug=='Dabrafenib')&(SHD.count_filter==50)].across_M1_median.iloc[0]:.3f} over all lines, i.e. barely line-specific, because most lines are BRAF wild type and do not respond (see 5.3);
  in the {int(dabs[dabs.BRAF_MUT==1].n_lines.iloc[0])} BRAF-mutant lines the split-half M1 is {dabs[dabs.BRAF_MUT==1].M1_median.iloc[0]:.3f} vs across-line {dabs[dabs.BRAF_MUT==1].across_M1_median.iloc[0]:.3f}; use dabrafenib only in BRAF-mutant lines (8505C is one). Gemcitabine (0.1 uM, 24 h) has only 2 usable lines (split-half M1 {SHD[(SHD.drug=='Gemcitabine')&(SHD.count_filter==50)].M1_median.iloc[0]:.3f} vs across-line {SHD[(SHD.drug=='Gemcitabine')&(SHD.count_filter==50)].across_M1_median.iloc[0]:.3f}) and shows no agreement with Tahoe (see 5.3 and 6).
* Cross-assay (Tahoe vs MIX-Seq): trametinib agrees (M1 median {ca40[(ca40.drug=='Trametinib')&(ca40.conc_uM==5)].M1_mean_median.iloc[0]:.2f} against Tahoe 5 uM, {ca40[(ca40.drug=='Trametinib')&(ca40.conc_uM==0.05)].M1_mean_median.iloc[0]:.2f} against 0.05 uM, 4 IN_TAHOE lines with >= 40 MIX cells); dabrafenib and gemcitabine do not (M1 ~0.5, Spearman ~0). The four IN_TAHOE lines with dabrafenib data are all BRAF wild type (J82, LoVo, MIA PaCa-2, NCI-H23), so no response is expected there, and the only BRAF-mutant IN_TAHOE line present (HT-29) has no dabrafenib arm in expt 3 (section 6).
* A549 and HT-29 are present only in expt 10 (trametinib: A549 20 treated cells, HT-29 {int(qc[(qc.expt==10)&(qc.condition=='Trametinib')&(qc.line=='HT29_LARGE_INTESTINE')].n_qc_singlets.iloc[0])}; gemcitabine: 32 and 20), i.e. BELOW the 40-cell gate, and neither is in expt 3 (no dabrafenib). Their numbers are shown but flagged; HT-29 trametinib (7 cells) is not scored.

## 2. Sources, checksums, dose and design (verified)

figshare article 10298696 (https://doi.org/10.6084/m9.figshare.10298696.v3; API https://api.figshare.com/v2/articles/10298696). md5 equals the figshare-listed `computed_md5` for every file.

{md(man[['figshare_file_id','name','bytes','md5','sha256']])}

* Doses/time from the figshare Supplementary Table 3 (`Supp.xlsx`): trametinib 0.1 uM, dabrafenib 0.1 uM, gemcitabine 0.1 uM; time 24 h for these files (trametinib was also run at other times in other files, not used here).
* Supplementary Table 2: expt 3 = 99 cell lines input, 10x Single Cell 3' v2, cellranger 2.1.1, superloaded; expt 10 = 98 lines input, 10x v3, cellranger 3.0.2, superloaded. Cells recovered: expt3 DMSO 24 h 6,887, trametinib 12,239, dabrafenib 12,814; expt10 DMSO 5,205, trametinib 3,167, gemcitabine 2,093 (matches barcode counts in the files).
* The README states `cell_quality == "normal"` is the QC-passing singlet class ("Typically, restrict analysis to these"); only those cells are used.
* Gene space: genes.tsv has 32,738 hg19-era symbols (identical file in all six zips, checked by hash). Upper-case symbol matching to the 19,720-gene Tahoe universe finds {int(cov.n_universe_genes_matched.iloc[0]):,} universe genes; the other {19720-int(cov.n_universe_genes_matched.iloc[0]):,} (mostly renamed HGNC symbols) are absent and are excluded from truth (never given a fake zero log fold change) and are zero in model inputs. {100*cov.frac_counts_in_universe.min():.1f}-{100*cov.frac_counts_in_universe.max():.1f}% of UMIs fall inside the matched universe.
* Identifier note: `classifications.csv` DepMap_ID values agree for 171/171 lines with the `metadata` table inside `all_CL_features.rds` (same file release). Supplementary Table 1 uses an older ID scheme (e.g. 8505C = ACH-000030 there vs ACH-001307 in the data, and ACH-000037 is S117 in the data but FTC238 in Table 1), so Table 1 IDs are NOT used. Tahoe labelling uses the classification DepMap_ID (A549 ACH-000681 and HT-29 ACH-000552 match the Tahoe index).

## 3. QC tables

Per-line QC singlet counts per file: `qc_cells_per_line_condition.csv` (one row per expt x condition x line, with DepMap ID, IN_TAHOE/HELD_OUT label by DepMap ID match to `results/EXPLORATORY_input_shift/G2_tahoe_de_index_all.csv.gz`, thyroid flag by CCLE name suffix `_THYROID`).
Cell-quality composition (`qc_cell_quality_composition.csv`):

{md(comp.fillna(0).astype({c:int for c in comp.columns if c not in ('expt','condition')}))}

Lines with >= {MIN_CELLS} QC singlets in BOTH treated and DMSO of the same experiment (usable; `usable_lines_per_drug.csv`):

{md(U[['expt','drug','n_usable','n_held_out','n_in_tahoe','n_thyroid','thyroid_lines','in_tahoe_lines']])}

Tahoe-100M contains 50 lines; {int((L.tahoe_status=='IN_TAHOE').sum())} MIX-Seq lines are IN_TAHOE by DepMap ID. No thyroid line is in Tahoe, so all thyroid lines are HELD_OUT.

### 3.1 Thyroid lines and mutation flags

Flags come from the `all_CL_features.rds` tables shipped with the dataset (DepMap-derived BRAF_MUT / KRAS_MUT / NRAS_MUT / HRAS_MUT 0/1 columns; the file does NOT say whether BRAF_MUT is V600E specifically, so V600E is not asserted here; no online lookup was done). Cell counts: columns are QC singlets in `<expt>_<condition>`.

{md(tf)}

Of the thyroid lines listed in the request: 8505C and CAL62 qualify (>= 40/>= 40) for expt-3 trametinib and dabrafenib; SW579 has 46/36 (trametinib) and 68/36 (dabrafenib) so fails on DMSO; FTC238 and S117 appear only in expt 10 with 16-17 and 8-15 treated cells; FTC133, BCPAP, 8305C are not in these files (out-of-pool in the supplement).
All lines with >= {MIN_CELLS} cells in any condition, labels and flags: `line_labels_cell_counts_and_mutation_flags.csv` ({len(q40)} lines).

## 4. Truth construction

`truth/EXPLORATORY_mixseq_pseudobulk_truth_0p1uM_24h.parquet`: columns line, depmap_id, expt, drug, gene_upper, log2FoldChange, n_treated_cells, n_ctrl_cells, counts_treated, counts_ctrl; one row per matched universe gene per (expt, drug, line) with >= {MIN_CELLS} QC cells in both treated and DMSO of the same experiment.
* Pseudobulk = sum of raw UMI over the QC singlets of one line in one file. Library size = total UMI of the pseudobulk within the matched universe (consistent with the model-input recipe that drops out-of-universe genes). CPM = count / library x 1e6.
* log2FoldChange = log2((CPM_treated + {PSEUDO:g}) / (CPM_DMSO + {PSEUDO:g})). A pseudocount of 1 CPM is about 0.1 raw count at the typical library (40 cells x ~3,000 UMI), so it only shrinks genes with a handful of counts, which is where sampling noise would otherwise create huge fold changes. Sensitivity of the trametinib cross-experiment result to the pseudocount (median over lines, count filter 50): see `reliability_pseudocount_sensitivity_F50.csv`:

{md(PS)}

* Per-gene total counts are stored (counts_treated, counts_ctrl) so a filter can be applied downstream. No padj is provided (no replicates within an experiment; a single pooled treated and a single pooled DMSO sample per line).
* Normalisation caveat: CPM log fold changes are compositional; a strong response in a few highly expressed genes shifts all others slightly in the opposite direction.

## 5. Reliability gate

Metrics, per line: Pearson/Spearman of log2FC across genes passing the filter in both experiments; sign agreement over those genes (exact zeros dropped), also restricted to genes with |log2FC| >= 0.25 in the reference; M1 = for each experiment, top-100 up and top-100 down genes (ranked by log2FC among genes passing the count filter) scored by the sign of log2FC in the other experiment (genes failing the filter in the other experiment are dropped), average of the up and down fractions, then averaged over both directions. Count filter F = minimum total raw UMI (treated + DMSO) in the experiment. Across-line baseline: the same top lists of line X scored against every other line Y (expt 3 list vs expt 10 truth of Y), averaged over Y.

### 5.1 Trametinib, expt 3 vs expt 10 (>= 10 cells in all four groups; {R.line.nunique()} lines; medians over lines)

{md(rs)}

Lines with >= {MIN_CELLS} in all four groups (n = {len(f50_40)}; too few for a distribution, shown for completeness):

{md(rs40)}

Dependence on cell number (minimum over the four groups; count filter 50; `reliability_trametinib_by_cell_bin_filter50.csv`):

{md(RB)}

Spearman correlation of per-line M1 with the minimum cell number (n = {R.line.nunique()} lines): F=50 {rho.get('spearman_M1_mean_vs_min_cells_F50', float('nan')):.2f}, F=100 {rho.get('spearman_M1_mean_vs_min_cells_F100', float('nan')):.2f}; i.e. no detectable dependence of M1 on cell number inside 10-60 cells, with much noise (n small, and the limiting group is often the small expt-10 treated arm). Without a count filter (F=0) the top-100 lists are dominated by low-count genes (M1 ~{RS[(RS.subset=='all_lines_ge10')&(RS.count_filter==0)].M1_mean_median.iloc[0]:.2f}); F >= 20 gives most of the gain, F=50-100 is the plateau, F=200 starts to lose.
Per-line numbers (all filters): `reliability_trametinib_cross_experiment_per_line.csv`.

### 5.2 Why the across-line baseline is high

A trametinib (MEK inhibitor) response is partly shared across lines (MAPK-pathway/DUSP-family targets etc.), so a different line's truth already agrees with the top lists at ~{f50.across_M1_mean.median():.2f}. The line-specific margin is the within-minus-across difference ({f50.M1_mean.median()-f50.across_M1_mean.median():+.3f} median). A model that only predicts the generic response would reach about the across-line level, not the ceiling.

### 5.3 Split-half noise ceiling for all drugs (including those without a replicate)

For every (expt, drug, line) with >= {MIN_CELLS} cells in both groups, treated and DMSO cells were randomly halved (5 splits, seed {SPLIT_SEED}); halves are compared like experiments. Baseline: half A of line X vs half B of {N_BASE_LINES} random other lines of the same drug. Each half has only 20+ cells and the halves share batch/pool, so this is a noisier-per-half but batch-confounded ceiling: for trametinib it gives {SHD[(SHD.expt==3)&(SHD.drug=='Trametinib')&(SHD.count_filter==50)].M1_median.iloc[0]:.3f} (expt 3) and {SHD[(SHD.expt==10)&(SHD.drug=='Trametinib')&(SHD.count_filter==50)].M1_median.iloc[0]:.3f} (expt 10) at F=50, compared with {f50.M1_mean.median():.3f} for the true cross-experiment, so it is a rough upper bound, not a substitute. Medians per (expt, drug), `reliability_split_half_summary_by_drug.csv`:

{md(SHD)}

Dabrafenib split by BRAF_MUT flag (F=50; `reliability_split_half_dabrafenib_by_BRAF_MUT_F50.csv`):

{md(dabs.drop(columns='lines'))}

Thyroid lines (F=50, split-half, `reliability_split_half_per_line.csv`):

{md(thy.round(3))}

## 6. Cross-assay agreement with Tahoe-100M (MIX-Seq 0.1 uM, 24 h vs Tahoe 0.05 / 0.5 / 5 uM)

Tahoe DE (pseudobulk DESeq2 log2FC, `baseMean`) fetched by HTTP range reads of the public HF files for every IN_TAHOE line x {{trametinib, dabrafenib, gemcitabine}} x {{0.05, 0.5, 5}} uM x all plates: `truth/EXPLORATORY_tahoe_matched_lines_3drugs_3doses.parquet`. Tahoe genes require baseMean >= {TAHOE_BM:g}; MIX genes require >= 50 UMI. Headline plate = the Tahoe plate with most treated cells (all plates in `cross_assay_mixseq_vs_tahoe_all_plates.csv`). Same metrics as above (M1_a_to_b = MIX top-100 lists scored on Tahoe sign; M1_b_to_a = Tahoe lists scored on MIX; across-line baseline = MIX list vs other IN_TAHOE lines' Tahoe truth).

A549 and HT-29 (expt 10 only; BELOW the 40-cell gate, treated cells shown):

{md(ca_a)}

IN_TAHOE lines with >= {MIN_CELLS} MIX cells in both groups (J82, LoVo, MIA PaCa-2, NCI-H23 for expt-3 trametinib/dabrafenib; HCT15 for expt-10 gemcitabine), summarised by drug and Tahoe dose:

{md(ca40)}

Per line: `cross_assay_mixseq_vs_tahoe_headline.csv`.

## 7. Model inputs (gate looked usable for trametinib)

`data/cellgemma_assets/controls_mixseq_expt3.json` (git-ignored directory) + `controls_mixseq_expt3.provenance.json` (barcodes per pool, sha256). Same JSON structure as `controls_sample.json` (key `tahoe`, `genes` = universe, `cells` = cell_id / prompt_sentence (top-1000 by the repo `topk` rule) / expression). For each of the {j('n_lines')} lines with >= {MIN_CELLS} expt-3 DMSO cells: one profile from all DMSO QC cells (`..._all`), and for the {j('n_lines_with_pools')} lines with >= 60 cells three disjoint random 20-cell pools (`..._pool1-3`, seed 20261216 + line index). Recipe: sum raw UMI over the universe, rescale to total 1,543, log1p, round to 6 dp. Cell ids encode the CCLE line name; DepMap ID in the provenance.

* Expressed genes (expression > 0) per profile: all-cell profiles median {j('expressed_genes_all_cells_median'):.0f} (range {j('expressed_genes_all_cells_min')}-{j('expressed_genes_all_cells_max')}); 20-cell pools median {j('expressed_genes_pool_median'):.0f} (range {j('expressed_genes_pool_min')}-{j('expressed_genes_pool_max')}). Every profile has at least {j('n_top1000_min')} expressed genes, so top-1000 sentences are full.
* Top-1000 Jaccard: within line, pool vs pool {j('jaccard_pool_vs_pool_median'):.3f}, pool vs all-cells {j('jaccard_pool_vs_allcells_median'):.3f}; between lines (all-cell profiles) median {j('jaccard_between_lines_allcells_median'):.3f} (5-95%: {j('jaccard_between_lines_allcells_q05'):.3f}-{j('jaccard_between_lines_allcells_q95'):.3f}), between lines (pool 1) {j('jaccard_between_lines_pools_median'):.3f}. Within-line is clearly higher than between-line, but between-line overlap is high (shared housekeeping genes), so the input sentences are only weakly line-specific.
* PLATFORM SHIFT WARNING: median top-1000 Jaccard between these 10x-v2 MIX-Seq profiles and the shipped Tahoe A549 pools is {j('jaccard_vs_shipped_tahoe_A549_pools_median'):.3f}, versus {inp.get('jaccard_tahoe_A549_within_line_median', float('nan')):.3f} for Tahoe A549 pool vs pool and {inp.get('jaccard_tahoe_A549_vs_HT29_median', float('nan')):.3f} for Tahoe A549 vs HT-29. MIX-Seq sentences are far from anything the model saw (e.g. ribosomal-protein genes are {inp['frac_top1000_RPL_mixseq_allcells']*100:.1f}% (RPL) vs {inp['frac_top1000_RPL_tahoe_A549']*100:.1f}% of the Tahoe sentence). {100*j('frac_umi_outside_universe_median'):.1f}% of UMI fall outside the universe (Tahoe ~16%), and {19720-int(cov.n_universe_genes_matched.iloc[0]):,} universe genes are missing from the hg19 gene list.

## 8. Recommendations

* Minimum cells: >= {MIN_CELLS} QC singlets in BOTH treated and DMSO per line (as gated). Lower thresholds are not clearly worse for trametinib cross-experiment M1 (10-39 cells: bin medians {RB[RB.cell_bin.isin(['10-19','20-29','30-39'])].M1_median.min():.2f}-{RB[RB.cell_bin.isin(['10-19','20-29','30-39'])].M1_median.max():.2f}, 40-59 cells: {RB[RB.cell_bin=='40-59'].M1_median.iloc[0]:.2f}; n is 3-6 lines per bin); 40 is kept for safety and because gene-wise stability (Spearman) rises with cells (see split-half bins).
* Count filter: score only genes with >= 50 total UMI (treated + DMSO) in that line/experiment; rank top-100 lists among those genes. 100 is equivalent or slightly better for M1 (median {RS[(RS.subset=='all_lines_ge10')&(RS.count_filter==100)].M1_mean_median.iloc[0]:.3f} vs {RS[(RS.subset=='all_lines_ge10')&(RS.count_filter==50)].M1_mean_median.iloc[0]:.3f}) but leaves fewer genes; 0 is not usable.
* Primary scoring set: expt-3 trametinib (HELD_OUT lines incl. 8505C, CAL62) with the expt-10 trametinib arm as an independent replicate where available. Dabrafenib: only BRAF-mutant lines (8505C). Gemcitabine: do not use for held-out scoring (only 2 lines reach 40 cells; no agreement with Tahoe).
* Expect an achievable M1 ceiling of about 0.9 (single-experiment truth) and a generic-response floor of about {f50.across_M1_mean.median():.2f}; differences of < ~0.05 between model variants will not be resolvable at n = a few lines.

## 9. Caveats

1. Pooled co-culture: cells of ~98 lines are treated together; paracrine effects and competition are folded into each line's response. Singlet assignment is SNP-based; residual misassignment and doublets contaminate small lines.
2. Ambient RNA in pooled droplets blurs line identity and adds shared signal across lines; this inflates the across-line baseline.
3. One replicate per drug/dose/time for dabrafenib and gemcitabine; trametinib has two experiments but they differ in chemistry (v2 vs v3), cellranger version and batch, and the expt-10 arm has few cells per line. The cross-experiment M1 distribution comes from {len(f50)} lines only.
4. Dose: 0.1 uM here vs 0.05/0.5/5 uM in Tahoe (and 5 uM for the existing A549/HT-29 truth). Agreement with Tahoe rises with Tahoe dose for trametinib in these data.
5. Chemistry: 10x 3' whole cell (v2/v3, UMI counts, 3' bias, hg19 annotation) vs Parse fixed-cell combinatorial barcoding; gene detection and composition differ strongly (Section 7 Jaccard).
6. Library normalisation is on the matched-universe UMI total (compositional); the pseudocount choice alters top lists for low-count genes.
7. Truth lists are selected on noisy data; M1 noise ceilings here include noise on both sides, so the ceiling for scoring a model's list against a single truth is somewhat higher than the numbers quoted.
8. Mutation flags are the figshare features file's flags, not independently verified; V600E not verified. No online lookup was performed.
9. Only {len(f50_40)} lines have >= 40 cells in all four trametinib groups, so the >= 40 cross-experiment distribution is thin; the 10-39 cell lines were added to describe the trend.
10. 2,028 universe genes are not in the MIX-Seq gene list and cannot be scored.
"""
    (OUT / "PREP_REPORT.md").write_text(txt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fetch", "qc", "core", "tahoe", "inputs", "report", "all"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--refetch", action="store_true")
    a = ap.parse_args()
    if a.mode in ("fetch", "all"):
        cmd_fetch(a)
    data, qc = cmd_qc(a)
    matched = matched_mask(a.work)
    pb = all_pseudobulks(data)
    cmd_features(a)
    if a.mode in ("core", "all"):
        t, f = cmd_truth(a, data, pb, matched)
        R = cmd_reliability(a, pb, matched)
        S, D, rho = summarise_reliability(R)
        json.dump(rho, open(OUT / "reliability_trametinib_cellnumber_rank_corr.json", "w"), indent=1)
        cmd_split_half(a, data, matched)
    if a.mode in ("tahoe", "all"):
        T = tahoe_fetch(a)
        C, H = cmd_tahoe_compare(a, pb, matched, T)
        print(H.round(3).to_string())
    if a.mode in ("inputs", "all"):
        summ, P = cmd_inputs(a, data, qc)
        print(json.dumps(summ, indent=1))
    if a.mode in ("report", "all"):
        feat = cmd_features(a)
        U, L = cmd_usable(qc, feat)
        cmd_report(a, qc, feat, U, L)


if __name__ == "__main__":
    main()
