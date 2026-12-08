#!/usr/bin/env python3
"""EXPLORATORY ATC / thyroid CRISPR-dependency analysis implementing notes/PREREG_ATC_DEPENDENCIES.md.

Hypothesis-generating only. No clinical claim. Public data, CPU, $0.

Modes (exactly one):
  --selftest [DIR]   synthetic data only; needs no real files; writes nothing outside DIR (default: temp dir)
  --check            loads the real files, verifies sha256, matrix shape, line membership and the pre-registered
                     line sets/driver flags, writes the DESIGN-INPUT tables only. Computes NO per-gene statistic.
  --run --prereg-sha256 HEX   the real analysis. Refuses unless HEX equals the sha256 of the frozen
                     notes/PREREG_ATC_DEPENDENCIES.md (i.e. the reviewer has frozen it) and the data hashes match.

Run with:  python3 -I scripts/EXPLORATORY_atc_dependencies_analyse.py --check
"""
import argparse
import hashlib
import json
import math
import os
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_dependencies")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_DEPENDENCIES.md")

# ----------------------------------------------------------------------------------------------
# Frozen configuration (mirrors section "Statistic" of the pre-registration)
# ----------------------------------------------------------------------------------------------
CFG = dict(
    DELTA_MIN=-0.30,      # mean(test) - mean(reference) must be <= this
    MEAN_MAX=-0.50,       # mean(test) must be <= this (absolute dependency level)
    DEP_THRESH=-0.50,     # a single line "depends" if Chronos <= this
    CONSIST_FRAC=0.5,     # at least ceil(0.5*n) test lines must depend
    P_SCREEN=0.01,        # nominal one-sided Mann-Whitney p for the headline (screening) list
    Q_MAX=0.05,           # Benjamini-Hochberg q (one-sided Mann-Whitney) over all complete genes: STRICT tier
    PANESS_MEDIAN=-0.50,  # pan-essential if the median of the reference lines <= this
    LOO_DELTA=-0.20,      # leave-one-line-out robustness flag
    G1_DELTA=-0.30,       # method-level positive controls
    G2_DELTA=-0.20,       # thyroid-level positive controls (small n)
    N_NULL=2000,          # random sets per null per contrast
    TOPN=50,              # rows of the headline reporting table
    SEED=20261301,
)

DATA = {
    "effect": ("data/depmap_24q4_CRISPRGeneEffect/CRISPRGeneEffect.csv", "3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b"),
    "dependency": ("data/depmap_24q4_CRISPRGeneDependency/CRISPRGeneDependency.csv", "76f2df90bc2a0d70bac667dda83a052d04a1220cdc70e01ce0f6508d59ebea40"),
    "model": ("data/depmap_24q4_Model/Model.csv", "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa"),
    "common_inferred": ("data/depmap_24q4_CRISPRInferredCommonEssentials/CRISPRInferredCommonEssentials.csv", "0352de5335ae3bf72250dd136d1b0df87a6b72f653df34c2560cce17c0e7d928"),
    "common_controls": ("data/depmap_24q4_AchillesCommonEssentialControls/AchillesCommonEssentialControls.csv", "a1a48ad516011c521b1981769e2f78de84d1410371f8517a7428349be6e6b98a"),
    "mutations": ("data/depmap_24q4_OmicsSomaticMutations/OmicsSomaticMutations.csv", "92e86ab6a8457ef99908daf2a2c82d9529320e23cd6c6b7adc128adc1e0f41c8"),
    "dgidb_interactions": ("data/dgidb_interactions/interactions.tsv", "08af778126a4f22a10fddb7fe06745df07f068ce76c016fe22c59c524ef3de9c"),
    "dgidb_categories": ("data/dgidb_categories/categories.tsv", "946c513cd3ed9c94e36b24681d42e1e598aa7edfac8d3461ffa283504657f3db"),
}

# Line sets fixed BY NAME (DepMap 24Q4 ModelIDs). Name -> (ModelID, DepMap subtype)
THYROID_LINES = {
    "CAL-62": ("ACH-000174", "anaplastic"),
    "BHT-101": ("ACH-000191", "anaplastic"),
    "8305C": ("ACH-001306", "anaplastic"),
    "8505C": ("ACH-001307", "anaplastic"),
    "MB-1": ("ACH-001356", "anaplastic"),
    "ASH-3": ("ACH-001443", "anaplastic"),
    "HOTHC": ("ACH-002041", "anaplastic"),
    "B-CPAP": ("ACH-000456", "poorly_differentiated"),
    "TT2609-C02": ("ACH-000716", "follicular"),
    "FTC-133": ("ACH-000903", "follicular"),
    "IHH-4": ("ACH-001528", "papillary"),
}
ATC = ["CAL-62", "BHT-101", "8305C", "8505C", "MB-1", "ASH-3", "HOTHC"]
BRAF_THY = ["BHT-101", "B-CPAP", "8305C", "8505C", "IHH-4"]          # BRAF p.V600E in OmicsSomaticMutations
RAS_THY = ["CAL-62", "TT2609-C02", "ASH-3", "HOTHC"]                 # KRAS G12R (CAL-62), NRAS Q61R (others)
NRAS_THY = ["TT2609-C02", "ASH-3", "HOTHC"]
KRAS_THY = ["CAL-62"]
MELANOMA_DISEASE = "Melanoma"
# fixed descriptive look-ups, reported regardless of outcome (no selection role)
WATCHLIST = ["BRAF", "KRAS", "NRAS", "HRAS", "RAF1", "MAP2K1", "MAPK1", "PAX8", "NKX2-1", "FOXE1", "HHEX", "TSHR",
             "MYC", "MCL1", "PIK3CA", "CTNNB1", "TERT", "MDM2", "SOX10", "MITF"]

# ----------------------------------------------------------------------------------------------
# Statistics
# ----------------------------------------------------------------------------------------------

def sha256_file(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def symbol_of(col):
    return col.split(" (")[0]


def bh_qvalues(p):
    """Benjamini-Hochberg adjusted p-values (monotone), same length/order as p."""
    p = np.asarray(p, dtype=float)
    m = p.size
    order = np.argsort(p, kind="stable")
    ranked = p[order] * m / (np.arange(m) + 1.0)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(m)
    q[order] = np.minimum(ranked, 1.0)
    return q


def mwu_lower(Xt, Xr):
    """One-sided (test lower than reference) Mann-Whitney per column, normal approximation with continuity
    correction and no tie correction (Chronos scores are continuous). Returns (U_test, p, auc_lower), where
    U_test counts pairs test>ref (+0.5 ties) and auc_lower = P(test < ref) + 0.5 P(tie)."""
    n, m = Xt.shape[0], Xr.shape[0]
    ranks = stats.rankdata(np.vstack([Xt, Xr]), axis=0)
    U = ranks[:n].sum(0) - n * (n + 1) / 2.0
    mu = n * m / 2.0
    sd = math.sqrt(n * m * (n + m + 1) / 12.0)
    p = stats.norm.cdf((U + 0.5 - mu) / sd)
    return U, p, 1.0 - U / (n * m)


def contrast(Xt, Xr, symbols, pan_static, cfg=CFG):
    """Full per-gene table for test lines Xt vs reference lines Xr (both lines x genes, same gene order)."""
    n = Xt.shape[0]
    k = int(math.ceil(cfg["CONSIST_FRAC"] * n))
    mean_t = Xt.mean(0, dtype=np.float64)
    mean_r = Xr.mean(0, dtype=np.float64)
    med_r = np.median(Xr, axis=0)
    delta = mean_t - mean_r
    _, p, auc = mwu_lower(Xt, Xr)
    q = bh_qvalues(p)
    n_dep = (Xt <= cfg["DEP_THRESH"]).sum(0)
    pan = pan_static | (med_r <= cfg["PANESS_MEDIAN"])
    # leave-one-line-out robustness (only if n >= 3)
    if n >= 3:
        s = Xt.sum(0, dtype=np.float64)
        loo = np.max([(s - Xt[i]) / (n - 1) - mean_r for i in range(n)], axis=0)  # worst (least negative) delta
    else:
        loo = np.full(Xt.shape[1], np.nan)
    rule = (~pan) & (delta <= cfg["DELTA_MIN"]) & (mean_t <= cfg["MEAN_MAX"]) & (n_dep >= k)
    screen = rule & (p <= cfg["P_SCREEN"])
    strict = rule & (q <= cfg["Q_MAX"])
    df = pd.DataFrame(dict(symbol=symbols, mean_test=mean_t, mean_ref=mean_r, median_ref=med_r, delta=delta,
                           auc_lower=auc, p_mwu=p, q_bh=q, n_test=n, n_test_dep=n_dep, need_dep=k,
                           pan_essential=pan, loo_worst_delta=loo, passes_screen=screen, passes_strict=strict))
    df["robust_loo"] = df["loo_worst_delta"] <= cfg["LOO_DELTA"]
    return df


def null_counts(Xpool, lineage, pan_static, n, cfg, kind, seed, B=None):
    """Empirical null for the number of genes passing the full rule.
    kind 'mixed'    : n lines drawn uniformly from the pool (any lineages)
    kind 'lineage'  : a lineage with >= n pool lines is drawn uniformly, then n of its lines
    The reference is the rest of the pool. Ranks are computed once within the pool (equivalent to the
    two-sample rank sum of set vs rest)."""
    B = B or cfg["N_NULL"]
    rng = np.random.default_rng(seed)
    N, G = Xpool.shape
    m = N - n
    Rk = stats.rankdata(Xpool, axis=0)
    tot = Xpool.sum(0, dtype=np.float64)
    med_pool = np.median(Xpool, axis=0)           # reference median approximated by the pool median (documented)
    pan = pan_static | (med_pool <= cfg["PANESS_MEDIAN"])
    k = int(math.ceil(cfg["CONSIST_FRAC"] * n))
    mu = n * m / 2.0
    sd = math.sqrt(n * m * (n + m + 1) / 12.0)
    lin_levels = [l for l in pd.unique(lineage) if (lineage == l).sum() >= n]
    lin_idx = {l: np.flatnonzero(lineage == l) for l in lin_levels}
    counts = np.zeros(B, dtype=int)         # strict tier (BH q)
    counts_screen = np.zeros(B, dtype=int)  # screening tier (nominal p)
    for b in range(B):
        if kind == "mixed":
            idx = rng.choice(N, size=n, replace=False)
        else:
            l = lin_levels[rng.integers(len(lin_levels))]
            idx = rng.choice(lin_idx[l], size=n, replace=False)
        Xs = Xpool[idx]
        s = Xs.sum(0, dtype=np.float64)
        mean_t = s / n
        mean_r = (tot - s) / m
        delta = mean_t - mean_r
        cand = (~pan) & (delta <= cfg["DELTA_MIN"]) & (mean_t <= cfg["MEAN_MAX"]) & ((Xs <= cfg["DEP_THRESH"]).sum(0) >= k)
        if not cand.any():
            continue
        U = Rk[idx].sum(0) - n * (n + 1) / 2.0
        p = stats.norm.cdf((U + 0.5 - mu) / sd)
        q = bh_qvalues(p)
        counts[b] = int((cand & (q <= cfg["Q_MAX"])).sum())
        counts_screen[b] = int((cand & (p <= cfg["P_SCREEN"])).sum())
    return counts_screen, counts


def null_summary(counts, observed):
    c = np.asarray(counts)
    return dict(B=int(c.size), observed=int(observed), null_median=float(np.median(c)), null_mean=float(c.mean()),
                null_p95=float(np.percentile(c, 95)), null_max=int(c.max()),
                p_null_ge_observed=float((1 + (c >= observed).sum()) / (c.size + 1)),
                empirical_fdr=(float(min(1.0, np.median(c) / observed)) if observed > 0 else None))


# ----------------------------------------------------------------------------------------------
# Pipeline shared by the real run and the self-test
# ----------------------------------------------------------------------------------------------

class Data:
    """lines x genes matrix plus the metadata the pre-registered rules need."""

    def __init__(self, ids, X, symbols, lineage, disease, name_to_id, pan_static, tp53mut, sets):
        self.ids = np.asarray(ids)
        self.X = X
        self.symbols = np.asarray(symbols)
        self.lineage = np.asarray(lineage)
        self.disease = np.asarray(disease)
        self.name_to_id = name_to_id
        self.pan_static = np.asarray(pan_static, dtype=bool)
        self.tp53mut = np.asarray(tp53mut, dtype=bool)   # per line
        self.sets = sets                                  # dict of genotype sets of ModelIDs (lists)
        self.pos = {i: k for k, i in enumerate(self.ids)}
        self.gpos = {s: k for k, s in enumerate(self.symbols)}

    def rows(self, idlist):
        return np.array([self.pos[i] for i in idlist])

    def thy_ids(self, names):
        return [self.name_to_id[n] for n in names]


def gene_row(df, sym):
    r = df[df.symbol == sym]
    return None if r.empty else r.iloc[0]


def run_controls(D, cfg=CFG):
    """Positive controls. G1: method level over the whole matrix. G2: thyroid level."""
    all_rows = np.arange(len(D.ids))
    res = []
    g1 = [("BRAF", "BRAF_V600E_all_lines"), ("KRAS", "KRAS_hotspot_all_lines"), ("NRAS", "NRAS_hotspot_all_lines"),
          ("SOX10", "melanoma_lines"), ("MITF", "melanoma_lines")]
    cache = {}
    for gene, setname in g1:
        if setname not in cache:
            tr = D.rows(D.sets[setname])
            rr = np.setdiff1d(all_rows, tr)
            cache[setname] = contrast(D.X[tr], D.X[rr], D.symbols, D.pan_static, cfg)
        r = gene_row(cache[setname], gene)
        ok = bool(r is not None and r.delta <= cfg["G1_DELTA"] and r.q_bh <= cfg["Q_MAX"])
        res.append(dict(level="G1", gene=gene, test_set=setname, n_test=int(len(D.sets[setname])),
                        delta=None if r is None else float(r.delta), q_bh=None if r is None else float(r.q_bh), passed=ok))
    nonthy = np.flatnonzero(D.lineage != "Thyroid")
    thy_in = lambda names: D.rows(D.thy_ids(names))
    g2 = [("BRAF", BRAF_THY, "BRAF_V600E_all_lines"), ("NRAS", NRAS_THY, "NRAS_hotspot_all_lines"),
          ("KRAS", KRAS_THY, "KRAS_hotspot_all_lines")]
    for gene, names, setname in g2:
        carriers = set(D.rows(D.sets[setname]).tolist())
        ref = np.array([i for i in nonthy if i not in carriers])
        tr = thy_in(names)
        gi = D.gpos[gene]
        delta = float(D.X[tr, gi].mean() - D.X[ref, gi].mean())
        res.append(dict(level="G2", gene=gene, test_set="+".join(names), n_test=len(names), delta=delta,
                        q_bh=None, passed=bool(delta <= cfg["G2_DELTA"])))
    c = pd.DataFrame(res)
    g1ok = bool(c[c.level == "G1"].passed.all())
    gate = dict(G1_all_pass=g1ok,
                stratum_BRAF_ok=bool(c[(c.level == "G2") & (c.gene == "BRAF")].passed.all()),
                stratum_RAS_ok=bool(c[(c.level == "G2") & (c.gene.isin(["NRAS", "KRAS"]))].passed.all()))
    return c, gate


def analyse_contrast(D, test_names, label, cfg, with_null=True, ref_rows=None, null_kinds=("mixed", "lineage")):
    tr = D.rows(D.thy_ids(test_names))
    nonthy = np.flatnonzero(D.lineage != "Thyroid")
    rr = nonthy if ref_rows is None else ref_rows
    df = contrast(D.X[tr], D.X[rr], D.symbols, D.pan_static, cfg)
    # sensitivity S1: reference restricted to TP53 loss/hotspot-mutant non-thyroid lines
    rr_tp = np.array([i for i in nonthy if D.tp53mut[i]])
    if len(rr_tp) >= 50:
        s1 = contrast(D.X[tr], D.X[rr_tp], D.symbols, D.pan_static, cfg)
        df["passes_screen_TP53mut_reference"] = s1["passes_screen"].values
        df["delta_TP53mut_reference"] = s1["delta"].values
    df["rank_delta"] = df["delta"].rank(method="first")
    df = df.sort_values(["delta", "symbol"], kind="stable").reset_index(drop=True)
    summ = dict(label=label, n_test=len(tr), test_lines=list(test_names), n_reference=int(len(rr)),
                n_genes=int(df.shape[0]), n_pass_screen=int(df.passes_screen.sum()), n_pass_strict=int(df.passes_strict.sum()),
                n_screen_robust_loo=int((df.passes_screen & df.robust_loo).sum()),
                n_screen_and_TP53mut_ref=int((df.passes_screen & df.get("passes_screen_TP53mut_reference", False)).sum()))
    if with_null and len(tr) >= 3:
        pool = D.X[nonthy]
        for kind in null_kinds:
            c_screen, c_strict = null_counts(pool, D.lineage[nonthy], D.pan_static, len(tr), cfg, kind, cfg["SEED"] + sum(map(ord, label)))
            summ["null_" + kind + "_screen"] = null_summary(c_screen, summ["n_pass_screen"])
            summ["null_" + kind + "_strict"] = null_summary(c_strict, summ["n_pass_strict"])
    return df, summ


def annotate_druggability(df, inter, cats):
    sym = df["symbol"].astype(str).str.upper()
    dg = set(cats.loc[cats.iloc[:, 1].str.upper() == "DRUGGABLE GENOME", cats.columns[0]].str.upper())
    ca = set(cats.loc[cats.iloc[:, 1].str.upper() == "CLINICALLY ACTIONABLE", cats.columns[0]].str.upper())
    kin = set(cats.loc[cats.iloc[:, 1].str.upper() == "KINASE", cats.columns[0]].str.upper())
    inter = inter.copy()
    inter["g"] = inter["gene_name"].astype(str).str.upper()
    appr = inter[inter["approved"].astype(str).str.upper() == "TRUE"].groupby("g")["drug_name"].agg(lambda s: ";".join(sorted(set(map(str, s)))[:5]))
    nd = inter.groupby("g")["drug_name"].nunique()
    df = df.copy()
    df["dgidb_druggable_genome"] = sym.isin(dg)
    df["dgidb_clinically_actionable"] = sym.isin(ca)
    df["dgidb_kinase"] = sym.isin(kin)
    df["dgidb_n_drugs"] = sym.map(nd).fillna(0).astype(int)
    df["dgidb_approved_drugs_first5"] = sym.map(appr).fillna("")
    return df


def full_run(D, cfg, outdir, inter=None, cats=None, labels=None):
    os.makedirs(outdir, exist_ok=True)
    ctrl, gate = run_controls(D, cfg)
    ctrl.to_csv(os.path.join(outdir, "positive_controls.csv"), index=False)
    summary = dict(config=cfg, controls_gate=gate, contrasts={})
    jobs = [("primary_ATC", ATC, "primary", True), ("secondary_all_thyroid", list(THYROID_LINES), "secondary", gate["G1_all_pass"]),
            ("exploratory_BRAF_thyroid", BRAF_THY, "exploratory", gate["G1_all_pass"] and gate["stratum_BRAF_ok"]),
            ("exploratory_RAS_thyroid", RAS_THY, "exploratory", gate["G1_all_pass"] and gate["stratum_RAS_ok"])]
    for label, names, tier, _ in jobs:
        informative = bool(gate["G1_all_pass"]) and (
            (label != "exploratory_BRAF_thyroid" or gate["stratum_BRAF_ok"]) and (label != "exploratory_RAS_thyroid" or gate["stratum_RAS_ok"]))
        df, summ = analyse_contrast(D, names, label, cfg)
        summ["tier"] = tier
        summ["declared_informative"] = informative
        if inter is not None and cats is not None:
            df = annotate_druggability(df, inter, cats)
        fn = f"{label}_all_genes.csv.gz"
        df.to_csv(os.path.join(outdir, fn), index=False, float_format="%.6g")
        hits = df[df.passes_screen].copy()
        hits.head(cfg["TOPN"]).to_csv(os.path.join(outdir, f"{label}_top{cfg['TOPN']}_passing.csv"), index=False, float_format="%.6g")
        hits.to_csv(os.path.join(outdir, f"{label}_all_passing.csv"), index=False, float_format="%.6g")
        # fixed second reporting list: top TOPN by delta among non-pan-essential genes irrespective of thresholds
        df[~df.pan_essential].head(cfg["TOPN"]).to_csv(os.path.join(outdir, f"{label}_top{cfg['TOPN']}_by_delta_no_filter.csv"), index=False, float_format="%.6g")
        df[df.symbol.isin(WATCHLIST)].to_csv(os.path.join(outdir, f"{label}_watchlist.csv"), index=False, float_format="%.6g")
        summary["contrasts"][label] = summ
        if not informative:
            summ["note"] = "UNINFORMATIVE by the pre-registered control rule; table written for transparency, no leads may be drawn"
    with open(os.path.join(outdir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    return summary


# ----------------------------------------------------------------------------------------------
# Real data loading
# ----------------------------------------------------------------------------------------------

def verify_hashes(keys):
    for k in keys:
        rel, want = DATA[k]
        got = sha256_file(os.path.join(ROOT, rel))
        if got != want:
            sys.exit(f"sha256 mismatch for {rel}: {got} != {want}")


def load_real(check_only=False):
    verify_hashes(["effect", "model", "common_inferred", "common_controls", "mutations"])
    ep = os.path.join(ROOT, DATA["effect"][0])
    cols = pd.read_csv(ep, nrows=0).columns.tolist()
    dtypes = {c: np.float32 for c in cols[1:]}
    E = pd.read_csv(ep, index_col=0, dtype=dtypes)
    model = pd.read_csv(os.path.join(ROOT, DATA["model"][0])).set_index("ModelID")
    assert model.index.is_unique and E.index.is_unique
    assert set(E.index) <= set(model.index), "CRISPR ModelIDs missing from Model.csv"
    complete = ~np.isnan(E.values).any(0)
    info = dict(n_lines=int(E.shape[0]), n_genes_total=int(E.shape[1]), n_genes_complete=int(complete.sum()),
                n_genes_dropped_for_missing=int((~complete).sum()))
    E = E.loc[:, complete]
    symbols = [symbol_of(c) for c in E.columns]
    assert len(set(symbols)) == len(symbols), "duplicate gene symbols"
    ids = E.index.to_numpy()
    lineage = model.loc[ids, "OncotreeLineage"].to_numpy()
    disease = model.loc[ids, "OncotreePrimaryDisease"].to_numpy()
    name_to_id = {n: v[0] for n, v in THYROID_LINES.items()}
    # thyroid membership must equal the pre-registered list
    thy_found = sorted(ids[lineage == "Thyroid"])
    assert thy_found == sorted(name_to_id.values()), f"thyroid line set differs from pre-registration: {thy_found}"
    for n, (mid, sub) in THYROID_LINES.items():
        assert model.loc[mid, "CellLineName"].replace("-", "") .upper() == n.replace("-", "").upper(), (n, model.loc[mid, "CellLineName"])
    atc_found = sorted(i for i in ids[lineage == "Thyroid"] if model.loc[i, "OncotreeCode"] == "THAP")
    assert atc_found == sorted(name_to_id[n] for n in ATC), "ATC (OncotreeCode THAP) set differs from pre-registration"
    # mutations
    mut = pd.read_csv(os.path.join(ROOT, DATA["mutations"][0]),
                      usecols=["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "VepImpact", "Hotspot", "LikelyLoF", "Pos", "AF"],
                      low_memory=False)
    mut = mut[mut.ModelID.isin(set(ids))]
    hot = mut[mut.Hotspot.astype(str) == "True"]
    miss = hot[hot.VariantInfo.astype(str).str.contains("missense")]
    sets = {
        "BRAF_V600E_all_lines": sorted(set(mut[(mut.HugoSymbol == "BRAF") & (mut.ProteinChange == "p.V600E")].ModelID)),
        "KRAS_hotspot_all_lines": sorted(set(miss[miss.HugoSymbol == "KRAS"].ModelID)),
        "NRAS_hotspot_all_lines": sorted(set(miss[miss.HugoSymbol == "NRAS"].ModelID)),
        "HRAS_hotspot_all_lines": sorted(set(miss[miss.HugoSymbol == "HRAS"].ModelID)),
        "melanoma_lines": sorted(ids[disease == MELANOMA_DISEASE].tolist()),
    }
    # the thyroid strata must equal the pre-registered ones
    thy_ids = set(name_to_id.values())
    assert sorted(set(sets["BRAF_V600E_all_lines"]) & thy_ids) == sorted(name_to_id[n] for n in BRAF_THY), "BRAF thyroid stratum mismatch"
    assert sorted((set(sets["KRAS_hotspot_all_lines"]) | set(sets["NRAS_hotspot_all_lines"]) | set(sets["HRAS_hotspot_all_lines"])) & thy_ids) == sorted(name_to_id[n] for n in RAS_THY), "RAS thyroid stratum mismatch"
    tp = mut[(mut.HugoSymbol == "TP53") & ((mut.LikelyLoF.astype(str) == "True") | (mut.Hotspot.astype(str) == "True"))]
    tp53 = np.isin(ids, np.asarray(tp.ModelID.unique()))
    # pan-essential static mask
    ce = pd.read_csv(os.path.join(ROOT, DATA["common_inferred"][0]))["Essentials"].map(symbol_of)
    cc = pd.read_csv(os.path.join(ROOT, DATA["common_controls"][0]))["Gene"].map(symbol_of)
    pan = np.isin(np.asarray(symbols), np.array(sorted(set(ce) | set(cc))))
    D = Data(ids, E.to_numpy(), symbols, lineage, disease, name_to_id, pan, tp53, sets)
    info.update(n_pan_static_in_matrix=int(pan.sum()), n_tp53_loss_or_hotspot_lines=int(tp53.sum()),
                n_thyroid=len(thy_found), set_sizes={k: len(v) for k, v in sets.items()})
    return D, info, mut, model


def driver_table(mut, model, ids_by_name):
    genes = ["BRAF", "NRAS", "HRAS", "KRAS", "TP53", "RET", "PTEN", "PIK3CA", "PIK3CB", "NF1", "NF2", "EIF1AX", "AKT1", "APC", "ATM", "CTNNB1", "CDKN2A", "ARID1A"]
    rows = []
    for name, mid in ids_by_name.items():
        m = mut[mut.ModelID == mid]
        parts = {}
        for g in genes:
            x = m[(m.HugoSymbol == g) & m.VepImpact.isin(["HIGH", "MODERATE"])]
            if len(x):
                parts[g] = "; ".join(f"{(r.ProteinChange if isinstance(r.ProteinChange, str) else r.VariantInfo)}" for r in x.itertuples())
        t = m[(m.HugoSymbol == "TERT") & (m.VariantInfo == "upstream_gene_variant")]
        tert = "; ".join(f"chr5:{int(r.Pos)}" for r in t.itertuples())
        rows.append(dict(name=name, model_id=mid, depmap_subtype=THYROID_LINES[name][1],
                         oncotree=model.loc[mid, "OncotreeSubtype"], primary_or_metastasis=model.loc[mid, "PrimaryOrMetastasis"],
                         BRAF_V600E=("BRAF" in parts and "V600E" in parts["BRAF"]),
                         RAS=" ".join(f"{g}:{parts[g]}" for g in ["KRAS", "NRAS", "HRAS"] if g in parts),
                         TP53=parts.get("TP53", ""), RET=parts.get("RET", ""), PTEN=parts.get("PTEN", ""),
                         PIK3CA_PIK3CB=" ".join(parts.get(g, "") for g in ["PIK3CA", "PIK3CB"]).strip(),
                         NF1=parts.get("NF1", ""), other=" ".join(f"{g}:{parts[g]}" for g in ["NF2", "EIF1AX", "AKT1", "APC", "ATM", "CTNNB1", "CDKN2A", "ARID1A"] if g in parts),
                         TERT_upstream_calls_hg38=tert))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------
# Synthetic self-test
# ----------------------------------------------------------------------------------------------

def make_synthetic(seed=1, noise=0.15):
    rng = np.random.default_rng(seed)
    lineages = [f"L{i}" for i in range(9)]
    ids, lin, dis = [], [], []
    for l in lineages:
        for j in range(40):
            ids.append(f"ACH-{l}-{j:03d}"); lin.append(l); dis.append("Melanoma" if (l == "L0" and j < 25) else l)
    thy_names = list(THYROID_LINES)
    for n in thy_names:
        ids.append(THYROID_LINES[n][0]); lin.append("Thyroid"); dis.append("Anaplastic")
    ids = np.array(ids); lin = np.array(lin)
    nL = len(ids)
    G = 800
    syms = [f"G{i}" for i in range(G)]
    syms[0], syms[1], syms[2], syms[3], syms[4], syms[5] = "BRAF", "KRAS", "NRAS", "SOX10", "MITF", "PANESS"
    X = rng.normal(0, noise, size=(nL, G)).astype(np.float32)
    name_to_id = {n: v[0] for n, v in THYROID_LINES.items()}
    pos = {i: k for k, i in enumerate(ids)}
    # genotype sets
    nonthy_idx = np.flatnonzero(lin != "Thyroid")
    braf_other = list(ids[nonthy_idx[::9][:30]])
    kras_other = list(ids[nonthy_idx[1::11][:30]])
    nras_other = list(ids[nonthy_idx[2::13][:20]])
    mel = [i for i, d in zip(ids, dis) if d == "Melanoma"]
    sets = {"BRAF_V600E_all_lines": braf_other + [name_to_id[n] for n in BRAF_THY],
            "KRAS_hotspot_all_lines": kras_other + [name_to_id["CAL-62"]],
            "NRAS_hotspot_all_lines": nras_other + [name_to_id[n] for n in NRAS_THY],
            "HRAS_hotspot_all_lines": [], "melanoma_lines": mel}
    for gi, s in [(0, "BRAF_V600E_all_lines"), (1, "KRAS_hotspot_all_lines"), (2, "NRAS_hotspot_all_lines"), (3, "melanoma_lines"), (4, "melanoma_lines")]:
        for i in sets[s]:
            X[pos[i], gi] += -0.8
    # planted selective ATC genes
    for i in [name_to_id[n] for n in ATC]:
        X[pos[i], 10] += -0.9              # G10: all ATC
    for n in ATC[:5]:
        X[pos[name_to_id[n]], 11] += -0.9  # G11: 5 of 7 ATC
    for n in ATC[:3]:
        X[pos[name_to_id[n]], 12] += -0.9  # G12: only 3 of 7 (should fail consistency)
    for i in [name_to_id[n] for n in ATC]:
        X[pos[i], 13] += -0.2              # G13: weak
    X[:, 5] += -1.2                         # PANESS: everywhere
    X[:, 14] += -0.9 * (lin == "L3")        # G14: lineage-specific for non-thyroid lineage (must not be thyroid hit)
    pan_static = np.zeros(G, dtype=bool); pan_static[5] = True
    tp53 = rng.random(nL) < 0.6
    D = Data(ids, X, syms, lin, dis, name_to_id, pan_static, tp53, sets)
    return D


def selftest(outdir):
    cfg = dict(CFG)
    cfg["N_NULL"] = 150
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + msg)
        ok = ok and bool(cond)

    # 1. BH against a hand-computed example
    q = bh_qvalues([0.01, 0.04, 0.03, 0.005])
    check(np.allclose(q, [0.02, 0.04, 0.04, 0.02]), f"BH q-values {np.round(q, 4).tolist()}")
    # 2. Mann-Whitney agrees with scipy
    rng = np.random.default_rng(0)
    a, b = rng.normal(-0.5, 1, (7, 5)), rng.normal(0, 1, (300, 5))
    _, p, _ = mwu_lower(a, b)
    ref = [stats.mannwhitneyu(a[:, j], b[:, j], alternative="less", method="asymptotic").pvalue for j in range(5)]
    check(np.allclose(p, ref, rtol=1e-8), "Mann-Whitney one-sided p equals scipy asymptotic")
    # 3. synthetic pipeline
    D = make_synthetic()
    ctrl, gate = run_controls(D, cfg)
    check(gate["G1_all_pass"] and gate["stratum_BRAF_ok"] and gate["stratum_RAS_ok"], f"controls pass on planted effects: {gate}")
    summ = full_run(D, cfg, outdir)
    prim = pd.read_csv(os.path.join(outdir, "primary_ATC_all_genes.csv.gz")).set_index("symbol")
    check(bool(prim.loc["G10", "passes_screen"]), "planted all-ATC gene G10 passes")
    check(bool(prim.loc["G11", "passes_screen"]), "planted 5/7 ATC gene G11 passes")
    check(not bool(prim.loc["G12", "passes_screen"]), "planted 3/7 gene G12 fails the consistency rule")
    check(not bool(prim.loc["G13", "passes_screen"]), "weak gene G13 fails the effect threshold")
    check(not bool(prim.loc["G14", "passes_screen"]), "non-thyroid lineage-specific gene G14 is not a thyroid hit")
    check(bool(prim.loc["PANESS", "pan_essential"]) and not bool(prim.loc["PANESS", "passes_screen"]), "pan-essential gene excluded")
    npass = int(prim.passes_screen.sum())
    check(npass <= 4, f"only planted genes pass (n_pass={npass})")
    nm = summ["contrasts"]["primary_ATC"]["null_mixed_screen"]
    nl = summ["contrasts"]["primary_ATC"]["null_lineage_screen"]
    check(nm["null_median"] <= 1 and nl["null_median"] <= 1, f"empirical nulls near zero on pure noise (mixed median {nm['null_median']}, lineage median {nl['null_median']})")
    check(nm["p_null_ge_observed"] < 0.05, f"observed pass count exceeds the mixed null (p={nm['p_null_ge_observed']:.4f})")
    # 4. fast null equals slow contrast for one fixed set
    nonthy = np.flatnonzero(D.lineage != "Thyroid")
    pool = D.X[nonthy]
    rng = np.random.default_rng(5)
    idx = rng.choice(len(nonthy), 7, replace=False)
    rest = np.setdiff1d(np.arange(len(nonthy)), idx)
    slow = contrast(pool[idx], pool[rest], D.symbols, D.pan_static, cfg)
    # emulate one iteration of the fast path
    Rk = stats.rankdata(pool, axis=0)
    n, m = 7, len(rest)
    U = Rk[idx].sum(0) - n * (n + 1) / 2.0
    pf = stats.norm.cdf((U + 0.5 - n * m / 2.0) / math.sqrt(n * m * (n + m + 1) / 12.0))
    check(np.allclose(pf, slow.p_mwu.values), "fast pooled-rank p equals the direct two-sample p")
    # 5. uninformative gate: kill BRAF effect and require the gate to fire
    D2 = make_synthetic()
    D2.X[:, D2.gpos["BRAF"]] = np.random.default_rng(3).normal(0, 0.15, D2.X.shape[0])
    _, gate2 = run_controls(D2, cfg)
    check(not gate2["G1_all_pass"], "gate fires when the BRAF control fails")
    # 6. sets and config sanity
    check(len(ATC) == 7 and len(THYROID_LINES) == 11 and set(ATC) <= set(THYROID_LINES) and set(BRAF_THY) | set(RAS_THY) <= set(THYROID_LINES), "line-set definitions consistent")
    check(not (set(BRAF_THY) & set(RAS_THY)), "BRAF and RAS thyroid strata are disjoint")
    print("SELFTEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    a = ap.parse_args()
    if a.selftest is not None:
        d = a.selftest or tempfile.mkdtemp(prefix="atcdep_selftest_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("self-test must not write into the results directory")
        sys.exit(selftest(d))
    if a.check:
        D, info, mut, model = load_real()
        print(json.dumps(info, indent=2))
        os.makedirs(os.path.join(OUT, "design_inputs"), exist_ok=True)
        dt = driver_table(mut, model, D.name_to_id)
        dt.to_csv(os.path.join(OUT, "design_inputs", "thyroid_lines_with_crispr_and_drivers.csv"), index=False)
        man = pd.DataFrame([dict(file=rel, sha256=h, size_bytes=os.path.getsize(os.path.join(ROOT, rel))) for rel, h in DATA.values()])
        man.to_csv(os.path.join(OUT, "design_inputs", "data_manifest.csv"), index=False)
        with open(os.path.join(OUT, "design_inputs", "check_info.json"), "w") as f:
            json.dump(info, f, indent=2)
        print(dt.to_string())
        print("CHECK OK: no per-gene statistic computed")
        return
    if a.run:
        if not a.prereg_sha256 or sha256_file(PREREG) != a.prereg_sha256:
            sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of the frozen notes/PREREG_ATC_DEPENDENCIES.md")
        verify_hashes(["dgidb_interactions", "dgidb_categories"])
        D, info, mut, model = load_real()
        inter = pd.read_csv(os.path.join(ROOT, DATA["dgidb_interactions"][0]), sep="\t", low_memory=False)
        cats = pd.read_csv(os.path.join(ROOT, DATA["dgidb_categories"][0]), sep="\t")
        summary = full_run(D, CFG, OUT, inter, cats)
        summary["data_info"] = info
        summary["prereg_sha256"] = a.prereg_sha256
        with open(os.path.join(OUT, "summary.json"), "w") as f:
            json.dump(summary, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
        print("RUN COMPLETE; see", OUT)


if __name__ == "__main__":
    main()
