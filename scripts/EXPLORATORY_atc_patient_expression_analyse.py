#!/usr/bin/env python3
"""EXPLORATORY - ATC patient-expression validation layer (pre-registered in notes/PREREG_ATC_PATIENT_EXPRESSION.md).

Usage
  python3 -I scripts/EXPLORATORY_atc_patient_expression_analyse.py --selftest
  python3 -I scripts/EXPLORATORY_atc_patient_expression_analyse.py --processed data/patient_expression/processed \
        --out results/EXPLORATORY_atc_patient_expression --calibrate-only        # controls + random-gene calibration, no candidates
  python3 -I scripts/EXPLORATORY_atc_patient_expression_analyse.py --processed ... --out ... --candidates genes.txt

Inputs (written by EXPLORATORY_atc_patient_expression_prepare.py): <cohort>_gene_log2.tsv.gz + <cohort>_samples.tsv for the bulk
cohorts, <cohort>_sc_aggregates.npz for the single-cell cohorts, HPA_v25_rna_tissue_consensus_nTPM.tsv.gz.
The candidate file is one HGNC symbol per line (or a table with a 'gene' column; '#' lines ignored). Nothing in the statistics,
thresholds or universe depends on the candidate list.  All constants below are the frozen ones of the pre-registration.
"""
import argparse, gzip, hashlib, json, math, os, sys, tempfile, time
import numpy as np
import pandas as pd
from scipy import stats

# ----------------------------------------------------------------------------------------------- frozen constants
SEED = 20261231
BULK_COHORTS = {
    # role, platform, contrasts used in the pass rule
    "GSE33630": dict(role="discovery", platform="GPL570 microarray (RMA)", contrasts={"ATC_vs_Normal": ("ATC", "Normal"), "ATC_vs_PTC": ("ATC", "PTC")}),
    "GSE126698": dict(role="replication_A", platform="RNA-seq (FPM, TMM)", contrasts={"ATC_vs_Normal": ("ATC", "Normal"), "ATC_vs_PTC": ("ATC", "PTC")}),
    "GSE65144": dict(role="replication_B", platform="GPL570 microarray (MAS5)", contrasts={"ATC_vs_Normal": ("ATC", "Normal")}),
    "GSE76039": dict(role="context_only", platform="GPL570 microarray (gcRMA)", contrasts={"ATC_vs_PDTC": ("ATC", "PDTC")}),
}
DISCOVERY = "GSE33630"
REPLICATION_NORMAL = ("GSE126698", "GSE65144")   # >= 1 of these must also call UP vs Normal
REPLICATION_PTC = ("GSE126698",)                 # must call UP vs PTC
LFC_MIN = {"ATC_vs_Normal": 1.0, "ATC_vs_PTC": math.log2(1.5)}   # log2 units
Q_DISCOVERY = 0.05          # BH over all tested genes of the cohort-contrast
P_REPLICATION = 0.05        # raw two-sided Mann-Whitney p, direction up
EXPR_PCTL = 40.0            # ATC median must be >= this percentile of universe genes' ATC medians (per cohort)
SC_MIN_MAL_CELLS = 50       # malignant cells for a sample to be eligible
SC_DET_FRAC = 0.05          # fraction of malignant cells with UMI >= 1
SC_DET_SAMPLE_FRAC = 0.5    # in >= this fraction (ceil) of eligible ATC samples
SC_RATIO_MIN = 0.5          # malignant pooled detection / max other-lineage pooled detection (pseudo 0.01)
SC_PSEUDO = 0.01
SC_MIN_OTHER_CELLS = 100    # pooled ATC cells for a non-malignant lineage to be used in the ratio
SC_MAL = "Malignant cell"
SC_OTHER = ["T cell", "NK cell", "B cell", "Myeloid cell", "Fibroblast", "Endothelial cell"]
SC_PRIMARY = "GSE193581"
SC_REPL = "GSE232237"       # descriptive replication: PTPRC-negative cells of ATC samples
SAFETY_TPM = 10.0
N_PERM_DEFAULT = 100
N_MC_DEFAULT = 10000

CONTROLS = {
    "thyroid_differentiation_expected_DOWN": ["TG", "TPO", "TSHR", "PAX8", "FOXE1", "NKX2-1", "SLC26A4", "IYD"],
    "proliferation_expected_UP": ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "MCM2", "AURKB", "BIRC5", "CENPF", "UBE2C"],
    "not_thyroid_expected_NOT_EXPRESSED": ["ALB", "APOA1", "INS", "GCG", "MYH6", "SFTPC"],
    "sc_expected_NOT_malignant_specific": ["PTPRC", "CD3E", "CD79A", "LYZ", "PECAM1", "VWF"],
    "sc_expected_detected_in_malignant": ["ACTB", "GAPDH", "B2M", "TMSB4X"],
}


# ----------------------------------------------------------------------------------------------- statistics
def bh(p):
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


def mwu_rows(A, B):
    """Row-wise two-sided Mann-Whitney U, normal approximation with tie and continuity correction (== scipy method='asymptotic').
    A: genes x n1, B: genes x n2. returns (p, auc) where auc = P(A > B) + 0.5 P(tie)."""
    n1, n2 = A.shape[1], B.shape[1]
    X = np.hstack([A, B])
    R = stats.rankdata(X, axis=1)
    U1 = R[:, :n1].sum(axis=1) - n1 * (n1 + 1) / 2.0
    N = n1 + n2
    # tie correction: sum(t^3 - t) per row
    srt = np.sort(X, axis=1)
    tie_term = np.zeros(X.shape[0])
    for i in range(X.shape[0]):
        _, c = np.unique(srt[i], return_counts=True)
        tie_term[i] = np.sum(c.astype(float) ** 3 - c)
    mu = n1 * n2 / 2.0
    sigma2 = n1 * n2 / 12.0 * ((N + 1) - tie_term / (N * (N - 1)))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (np.abs(U1 - mu) - 0.5) / np.sqrt(sigma2)
    p = np.where(sigma2 > 0, 2 * stats.norm.sf(np.maximum(z, 0)), 1.0)
    return np.minimum(p, 1.0), U1 / (n1 * n2)


def mwu_rows_fast(A, B):
    """Same as mwu_rows but vectorised tie term (sort + run lengths); used for large matrices."""
    n1, n2 = A.shape[1], B.shape[1]
    X = np.hstack([A, B])
    R = stats.rankdata(X, axis=1)
    U1 = R[:, :n1].sum(axis=1) - n1 * (n1 + 1) / 2.0
    N = n1 + n2
    srt = np.sort(X, axis=1)
    # run lengths of equal values per row
    newrun = np.ones_like(srt, dtype=bool)
    newrun[:, 1:] = srt[:, 1:] != srt[:, :-1]
    tie_term = np.zeros(X.shape[0])
    idx = np.arange(N)
    for i in np.nonzero(~newrun[:, 1:].all(axis=1))[0]:   # only rows that have ties
        starts = np.nonzero(newrun[i])[0]
        c = np.diff(np.append(starts, N)).astype(float)
        tie_term[i] = np.sum(c ** 3 - c)
    mu = n1 * n2 / 2.0
    sigma2 = n1 * n2 / 12.0 * ((N + 1) - tie_term / (N * (N - 1)))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (np.abs(U1 - mu) - 0.5) / np.sqrt(sigma2)
    p = np.where(sigma2 > 0, 2 * stats.norm.sf(np.maximum(z, 0)), 1.0)
    return np.minimum(p, 1.0), U1 / (n1 * n2)


def contrast(X, g, a, b):
    """X genes x samples DataFrame, g Series of group labels aligned to columns; effect = mean(a) - mean(b) in log2 space."""
    ia = np.nonzero((g == a).values)[0]; ib = np.nonzero((g == b).values)[0]
    A = X.values[:, ia]; B = X.values[:, ib]
    p, auc = mwu_rows_fast(A, B)
    return pd.DataFrame({"mean_a": A.mean(1), "mean_b": B.mean(1), "median_a": np.median(A, axis=1), "log2fc": A.mean(1) - B.mean(1),
                         "p": p, "auc": auc, "n_a": len(ia), "n_b": len(ib)}, index=X.index)


# ----------------------------------------------------------------------------------------------- loading
def load_bulk(proc, cohort, gene_filter=None):
    X = pd.read_csv(os.path.join(proc, f"{cohort}_gene_log2.tsv.gz"), sep="\t", index_col=0)
    S = pd.read_csv(os.path.join(proc, f"{cohort}_samples.tsv"), sep="\t", index_col=0)
    # the samples file index is GSM (arrays) or sample title (RNA-seq); columns of X are the same ids
    g = S["group"].reindex(X.columns)
    assert g.notna().all(), f"{cohort}: samples without group"
    X.index = X.index.astype(str).str.upper()
    X = X[~X.index.duplicated(keep="first")]      # symbols that differ only by case (rows are stored highest-mean first)
    if gene_filter is not None:
        X = X[X.index.isin(gene_filter)]
    return X, g


def load_sc(proc, name):
    z = np.load(os.path.join(proc, f"{name}_sc_aggregates.npz"), allow_pickle=False)
    genes = pd.Index([str(x).upper() for x in z["genes"]])
    keys = pd.DataFrame([k.split("|") for k in z["keys"]], columns=["sample", "group", "lineage"])
    keys["ncells"] = z["ncells"]
    return genes, keys, z["det"], z["umi"]


def load_hpa(proc):
    H = pd.read_csv(os.path.join(proc, "HPA_v25_rna_tissue_consensus_nTPM.tsv.gz"), sep="\t", index_col=0)
    H.index = H.index.astype(str).str.upper()
    return H


# ----------------------------------------------------------------------------------------------- core computations
def bulk_tables(proc, perm_seed=None, gene_filter=None):
    """returns dict[(cohort, contrast)] -> DataFrame(stats + up/down calls) and dict cohort -> expression percentile Series.
    If perm_seed is given, group labels are shuffled within each cohort (calibration of the machinery under no group difference)."""
    out = {}; expr_pct = {}; atc_med = {}
    rng = np.random.default_rng(perm_seed) if perm_seed is not None else None
    for cohort, cfg in BULK_COHORTS.items():
        X, g = load_bulk(proc, cohort, gene_filter)
        if rng is not None:
            g = pd.Series(rng.permutation(g.values), index=g.index)
        # "expressed in ATC": ATC median vs the percentile cutoff among genes of that cohort
        ia = np.nonzero((g == "ATC").values)[0]
        med = pd.Series(np.median(X.values[:, ia], axis=1), index=X.index)
        cut = np.percentile(med.values, EXPR_PCTL)
        atc_med[cohort] = med
        expr_pct[cohort] = med.rank(pct=True) * 100
        for cname, (a, b) in cfg["contrasts"].items():
            T = contrast(X, g, a, b)
            T["q"] = bh(T["p"].values)
            T["expressed"] = med.reindex(T.index).values >= cut
            thr = LFC_MIN.get(cname, 1.0)
            if cohort == DISCOVERY:
                T["up"] = (T["log2fc"] >= thr) & (T["q"] < Q_DISCOVERY) & T["expressed"]
            else:
                T["up"] = (T["log2fc"] >= thr) & (T["p"] < P_REPLICATION) & T["expressed"]
            T["down_sig"] = (T["log2fc"] <= -thr) & (T["p"] < P_REPLICATION)
            out[(cohort, cname)] = T
    return out, expr_pct


def sc_table(proc, name, malignant_label, other_labels, mode):
    """mode 'author': malignant vs author-labelled lineages (primary). mode 'ptprc': PTPRC-negative cells of ATC samples (descriptive)."""
    genes, keys, det, umi = load_sc(proc, name)
    atc = keys["group"] == "ATC"
    mal_rows = np.nonzero(atc.values & (keys["lineage"] == malignant_label).values & (keys["ncells"].values >= SC_MIN_MAL_CELLS))[0]
    n_elig = len(mal_rows)
    frac = det[mal_rows, :] / keys["ncells"].values[mal_rows][:, None]
    n_det_samples = (frac >= SC_DET_FRAC).sum(axis=0)
    need = int(math.ceil(SC_DET_SAMPLE_FRAC * n_elig)) if n_elig else 10**9
    T = pd.DataFrame(index=genes)
    T["sc_n_eligible_samples"] = n_elig
    T["sc_median_frac_malignant"] = np.median(frac, axis=0) if n_elig else np.nan
    T["sc_n_samples_detected"] = n_det_samples
    T["sc_detected"] = n_det_samples >= need
    # pooled fractions over all ATC samples
    pm_cells = keys["ncells"].values[mal_rows].sum()
    pm = det[mal_rows, :].sum(axis=0) / max(pm_cells, 1)
    T["sc_pooled_frac_malignant"] = pm
    if mode == "author":
        best = np.zeros(len(genes)); best_name = np.array([""] * len(genes), dtype=object)
        for lin in other_labels:
            rows = np.nonzero(atc.values & (keys["lineage"] == lin).values)[0]
            nc = keys["ncells"].values[rows].sum() if len(rows) else 0
            if nc < SC_MIN_OTHER_CELLS:
                continue
            f = det[rows, :].sum(axis=0) / nc
            upd = f > best
            best = np.where(upd, f, best); best_name = np.where(upd, lin, best_name)
        T["sc_max_other_frac"] = best; T["sc_max_other_lineage"] = best_name
        T["sc_ratio"] = (pm + SC_PSEUDO) / (best + SC_PSEUDO)
        T["sc_nonmalignant_dominant"] = T["sc_ratio"] < SC_RATIO_MIN
        T["sc_pass"] = T["sc_detected"] & ~T["sc_nonmalignant_dominant"]
    else:
        T["sc_pass"] = T["sc_detected"]
    T = T[~T.index.duplicated(keep="first")]
    return T


def hpa_table(proc):
    H = load_hpa(proc)
    thy = [c for c in H.columns if c.lower() == "thyroid gland"]
    non = [c for c in H.columns if c not in thy]
    T = pd.DataFrame(index=H.index)
    T["hpa_thyroid_nTPM"] = H[thy[0]] if thy else np.nan
    T["hpa_max_nonthyroid_nTPM"] = H[non].max(axis=1)
    T["hpa_max_nonthyroid_tissue"] = H[non].idxmax(axis=1)
    T["hpa_n_nonthyroid_tissues_ge10"] = (H[non] >= SAFETY_TPM).sum(axis=1)
    T["hpa_n_nonthyroid_tissues"] = len(non)
    T["hpa_flag_broad_normal_expression"] = T["hpa_n_nonthyroid_tissues_ge10"] >= 0.5 * len(non)
    return T


def assemble(proc, perm_seed=None, with_sc=True):
    H = hpa_table(proc)
    bt, expr_pct = bulk_tables(proc, perm_seed, set(H.index))   # protein-coding-like genes only (HPA gene list)
    universe = None
    for cohort in ("GSE33630", "GSE126698", "GSE65144"):
        idx = bt[(cohort, "ATC_vs_Normal")].index
        universe = idx if universe is None else universe.intersection(idx)
    universe = universe.intersection(H.index)
    sc = None
    if with_sc:
        sc = sc_table(proc, SC_PRIMARY, SC_MAL, SC_OTHER, "author")
        universe = universe.intersection(sc.index)
    D = pd.DataFrame(index=universe)
    for (cohort, cname), T in bt.items():
        t = T.reindex(universe)
        for col in ("log2fc", "p", "q", "up", "down_sig", "expressed"):
            D[f"{cohort}_{cname}_{col}"] = t[col].values
    # bulk rules
    thr_n = f"{DISCOVERY}_ATC_vs_Normal_up"
    up_n = D[thr_n].astype(bool) & np.logical_or.reduce([D[f"{c}_ATC_vs_Normal_up"].astype(bool).values for c in REPLICATION_NORMAL])
    contradiction = np.logical_or.reduce([D[f"{c}_ATC_vs_Normal_down_sig"].astype(bool).values for c in ("GSE33630", "GSE126698", "GSE65144")])
    D["B1_vs_normal"] = up_n & ~contradiction
    D["B2_vs_PTC"] = D[f"{DISCOVERY}_ATC_vs_PTC_up"].astype(bool) & np.logical_and.reduce([D[f"{c}_ATC_vs_PTC_up"].astype(bool).values for c in REPLICATION_PTC])
    D["mean_atc_expr_pctl_discovery"] = expr_pct[DISCOVERY].reindex(universe).values
    if sc is not None:
        for col in sc.columns:
            D[col] = sc[col].reindex(universe).values
        D["SC_malignant"] = D["sc_pass"].astype(bool)
        D["PASS_primary"] = D["B1_vs_normal"] & D["SC_malignant"]
        D["PASS_full"] = D["PASS_primary"] & D["B2_vs_PTC"]
    # descriptive single-cell replication (PTPRC-negative cells of ATC samples; not part of any pass rule)
    if with_sc and os.path.exists(os.path.join(proc, f"{SC_REPL}_sc_aggregates.npz")):
        r = sc_table(proc, SC_REPL, "PTPRC_neg", None, "ptprc").reindex(universe)
        D["screpl_median_frac_ptprc_neg"] = r["sc_median_frac_malignant"].values
        D["screpl_n_eligible_samples"] = r["sc_n_eligible_samples"].values
        D["screpl_detected"] = r["sc_detected"].values
    # context cohort (not part of any pass rule)
    t = bt[("GSE76039", "ATC_vs_PDTC")].reindex(universe)
    D["ctx_GSE76039_ATC_vs_PDTC_log2fc"] = t["log2fc"].values; D["ctx_GSE76039_ATC_vs_PDTC_p"] = t["p"].values
    return D, bt, H, sc


def expressed_pool(D):
    """random-gene pool: universe genes called 'expressed in ATC' in the discovery cohort (ATC median >= P40 in that cohort)."""
    return D[D[f"{DISCOVERY}_ATC_vs_Normal_expressed"].astype(bool)]


def calibrate(D, proc, n_perm, seed, gene_filter, with_sc=True):
    pool = expressed_pool(D)
    cols = ["B1_vs_normal", "B2_vs_PTC"] + (["SC_malignant", "PASS_primary", "PASS_full"] if with_sc else [])
    res = {"universe_genes": int(len(D)), "expressed_pool_genes": int(len(pool)), "pass_rate_random_expressed_gene": {c: float(pool[c].mean()) for c in cols},
           "n_pass_in_pool": {c: int(pool[c].sum()) for c in cols}}
    # label-permutation null for the bulk rule (no true ATC-vs-reference difference; keeps platform, n and gene correlation)
    perm = {c: [] for c in ("B1_vs_normal", "B2_vs_PTC")}
    for i in range(n_perm):
        bt, _ = bulk_tables(proc, perm_seed=seed + 1000 + i, gene_filter=gene_filter)
        u = D.index
        b1 = bt[(DISCOVERY, "ATC_vs_Normal")].reindex(u)["up"].astype(bool).values
        r1 = np.logical_or.reduce([bt[(c, "ATC_vs_Normal")].reindex(u)["up"].astype(bool).values for c in REPLICATION_NORMAL])
        d = np.logical_or.reduce([bt[(c, "ATC_vs_Normal")].reindex(u)["down_sig"].astype(bool).values for c in ("GSE33630", "GSE126698", "GSE65144")])
        perm["B1_vs_normal"].append(float((b1 & r1 & ~d)[D[f"{DISCOVERY}_ATC_vs_Normal_expressed"].astype(bool).values].mean()))
        b2 = bt[(DISCOVERY, "ATC_vs_PTC")].reindex(u)["up"].astype(bool).values & np.logical_and.reduce([bt[(c, "ATC_vs_PTC")].reindex(u)["up"].astype(bool).values for c in REPLICATION_PTC])
        perm["B2_vs_PTC"].append(float(b2[D[f"{DISCOVERY}_ATC_vs_Normal_expressed"].astype(bool).values].mean()))
    res["label_permutation_null_pass_rate"] = {k: dict(n_perm=n_perm, mean=float(np.mean(v)) if v else None, max=float(np.max(v)) if v else None) for k, v in perm.items()}
    return res


REFERENCE_SETS = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]


def reference_class_rates(D, gmt):
    """Aggregate pass rates of fixed MSigDB Hallmark classes (cell-cycle / MYC / EMT genes), because dependency and drug-target candidates
    are enriched for such genes and a uniformly random gene is then too easy a null. Aggregate only; no per-gene output."""
    if not gmt or not os.path.exists(gmt):
        return None
    pool = expressed_pool(D)
    out = {}
    with open(gmt) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] in REFERENCE_SETS:
                gs = [g.upper() for g in p[2:]]
                sub = pool[pool.index.isin(gs)]
                out[p[0]] = dict(n_genes_in_set=len(gs), n_in_expressed_pool=int(len(sub)),
                                 **{c: float(sub[c].mean()) for c in ("B1_vs_normal", "B2_vs_PTC", "SC_malignant", "PASS_primary", "PASS_full") if c in sub.columns})
    return out


def controls_report(D):
    rows = []
    for grp, genes in CONTROLS.items():
        for g in genes:
            r = dict(group=grp, gene=g, in_universe=g in D.index)
            if g in D.index:
                x = D.loc[g]
                for c in ("GSE33630", "GSE126698", "GSE65144"):
                    r[f"{c}_lfc_vs_normal"] = x[f"{c}_ATC_vs_Normal_log2fc"]; r[f"{c}_p_vs_normal"] = x[f"{c}_ATC_vs_Normal_p"]
                for c in ("GSE33630", "GSE126698"):
                    r[f"{c}_lfc_vs_PTC"] = x[f"{c}_ATC_vs_PTC_log2fc"]
                r["expressed_discovery"] = bool(x[f"{DISCOVERY}_ATC_vs_Normal_expressed"])
                r["B1"] = bool(x["B1_vs_normal"])
                if "sc_pass" in D.columns:
                    r["sc_median_frac_malignant"] = x["sc_median_frac_malignant"]; r["sc_ratio"] = x["sc_ratio"]; r["sc_detected"] = bool(x["sc_detected"])
                    r["sc_nonmalignant_dominant"] = bool(x["sc_nonmalignant_dominant"]); r["SC_malignant"] = bool(x["SC_malignant"])
            rows.append(r)
    C = pd.DataFrame(rows)
    verdict = {}
    d = C[C.group == "thyroid_differentiation_expected_DOWN"]; d = d[d.in_universe]
    if len(d):
        ok = [(r["GSE33630_lfc_vs_normal"] < -1 and r["GSE33630_p_vs_normal"] < 0.05) and
              (r["GSE126698_lfc_vs_normal"] < 0 or r["GSE65144_lfc_vs_normal"] < 0) for _, r in d.iterrows()]
        verdict["thyroid_differentiation_down_fraction"] = float(np.mean(ok))
    p = C[C.group == "proliferation_expected_UP"]; p = p[p.in_universe]
    if len(p):
        ok = [(r["GSE33630_lfc_vs_normal"] > 0) and (r["GSE126698_lfc_vs_normal"] > 0 or r["GSE65144_lfc_vs_normal"] > 0) for _, r in p.iterrows()]
        verdict["proliferation_up_fraction"] = float(np.mean(ok))
        verdict["proliferation_B1_pass_fraction"] = float(np.mean(p["B1"]))
    n = C[C.group == "not_thyroid_expected_NOT_EXPRESSED"]; n = n[n.in_universe]
    if len(n):
        verdict["not_expressed_fail_expressed_criterion_fraction"] = float(np.mean(~n["expressed_discovery"].astype(bool)))
        verdict["not_expressed_B1_pass_fraction"] = float(np.mean(n["B1"].astype(bool)))      # expected 0
    if "sc_pass" in D.columns:
        s = C[C.group == "sc_expected_NOT_malignant_specific"]; s = s[s.in_universe]
        if len(s): verdict["sc_immune_stromal_fail_fraction"] = float(np.mean(~s["SC_malignant"].astype(bool)))
        s = C[C.group == "sc_expected_detected_in_malignant"]; s = s[s.in_universe]
        if len(s): verdict["sc_detected_fraction"] = float(np.mean(s["sc_detected"].astype(bool)))
    gate = (verdict.get("thyroid_differentiation_down_fraction", 0) >= 0.8 and verdict.get("proliferation_up_fraction", 0) >= 0.8
            and verdict.get("sc_detected_fraction", 1) >= 0.8 and verdict.get("sc_immune_stromal_fail_fraction", 1) >= 0.8
            and verdict.get("not_expressed_B1_pass_fraction", 0) == 0)
    verdict["PIPELINE_CONTROL_GATE_PASSED"] = bool(gate)
    return C, verdict


def score_candidates(D, H, genes, n_mc, seed):
    genes = [g.upper() for g in genes]
    pool = expressed_pool(D)
    dec = pd.qcut(pool["mean_atc_expr_pctl_discovery"], 10, labels=False, duplicates="drop")   # deciles within the expressed pool
    rows = []
    for g in genes:
        r = {"gene": g, "testable": g in D.index}
        if g in D.index:
            x = D.loc[g]
            for c in ("B1_vs_normal", "B2_vs_PTC", "SC_malignant", "PASS_primary", "PASS_full"):
                r[c] = bool(x[c])
            r["expressed_discovery"] = bool(x[f"{DISCOVERY}_ATC_vs_Normal_expressed"])
            for k in D.columns:
                if k.endswith("_log2fc") or k.startswith("sc_") or k.startswith("ctx_") or k.startswith("screpl_"):
                    r[k] = x[k]
            if g in H.index:
                for k in H.columns:
                    r[k] = H.loc[g, k]
            r["expression_decile_in_pool"] = int(dec.loc[g]) if g in dec.index else -1    # -1 = not 'expressed' (cannot pass)
        rows.append(r)
    S = pd.DataFrame(rows)
    T = S[S.testable.astype(bool)]
    out = {"n_candidates": len(genes), "n_testable": int(len(T)), "not_testable": S[~S.testable.astype(bool)]["gene"].tolist()}
    for k in ("B1_vs_normal", "B2_vs_PTC", "SC_malignant", "PASS_primary", "PASS_full"):
        out[f"n_{k}"] = int(T[k].sum())
    # expression-matched Monte Carlo (primary and full pass)
    rng = np.random.default_rng(seed + 7)
    dec_idx = {d: np.nonzero((dec == d).values)[0] for d in sorted(dec.unique())}
    cand_dec = [int(d) for d in T["expression_decile_in_pool"].values]
    mc = {}
    for flag in ("PASS_primary", "PASS_full"):
        arr = pool[flag].astype(bool).values
        if len(T) == 0:
            continue
        # per-candidate matched background rate
        rates = [arr[dec_idx[d]].mean() if d in dec_idx else 0.0 for d in cand_dec]
        draws = np.zeros(n_mc, dtype=int)
        for d in cand_dec:
            ix = dec_idx.get(d)
            if ix is None:          # candidate not expressed in ATC: it cannot pass, background contribution 0
                continue
            draws += arr[rng.choice(ix, size=n_mc)].astype(int)
        obs = int(T[flag].sum())
        mc[flag] = dict(observed=obs, expected_under_matched_random_genes=float(np.sum(rates)), mc_p_ge_observed=float((1 + np.sum(draws >= obs)) / (n_mc + 1)),
                        null_mean=float(draws.mean()), null_95th=float(np.percentile(draws, 95)))
    out["matched_random_gene_null"] = mc
    return S, out


# ----------------------------------------------------------------------------------------------- IO helpers
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def read_candidates(path):
    genes = []
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f if l.strip() and not l.startswith("#")]
    if lines and ("\t" in lines[0] or "," in lines[0]):      # table: needs a header with a gene/symbol column
        sep = "\t" if "\t" in lines[0] else ","
        df = pd.read_csv(path, sep=sep, comment="#")
        col = [c for c in df.columns if c.lower() in ("gene", "symbol", "gene_symbol")][0]
        genes = df[col].astype(str).tolist()
    else:
        genes = [l.split()[0] for l in lines]
    seen = []
    for g in genes:
        g = g.strip().upper()
        if g and g not in seen:
            seen.append(g)
    return seen


def run(proc, out, candidates, calibrate_only, n_perm, n_mc, seed, quiet=False, gmt=None):
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    D, bt, H, sc = assemble(proc)
    C, verdict = controls_report(D)
    cal = calibrate(D, proc, n_perm, seed, set(H.index))
    cal["reference_class_pass_rates"] = reference_class_rates(D, gmt)
    C.to_csv(os.path.join(out, "EXPLORATORY_control_genes.tsv"), sep="\t", index=False, float_format="%.4g")
    summary = {"label": "EXPLORATORY", "controls_verdict": verdict, "calibration": cal,
               "frozen_constants": dict(LFC_MIN=LFC_MIN, Q_DISCOVERY=Q_DISCOVERY, P_REPLICATION=P_REPLICATION, EXPR_PCTL=EXPR_PCTL, SC_MIN_MAL_CELLS=SC_MIN_MAL_CELLS,
                                        SC_DET_FRAC=SC_DET_FRAC, SC_DET_SAMPLE_FRAC=SC_DET_SAMPLE_FRAC, SC_RATIO_MIN=SC_RATIO_MIN, SAFETY_TPM=SAFETY_TPM, SEED=seed),
               "cohort_sample_counts": {}}
    for cohort in BULK_COHORTS:
        _, g = load_bulk(proc, cohort)
        summary["cohort_sample_counts"][cohort] = g.value_counts().to_dict()
    eligible = sc[["sc_n_eligible_samples"]].iloc[0, 0] if sc is not None else None
    summary["sc_eligible_atc_samples_gse193581"] = int(eligible) if eligible is not None else None
    if candidates:
        genes = read_candidates(candidates)
        S, cs = score_candidates(D, H, genes, n_mc, seed)
        S.to_csv(os.path.join(out, "EXPLORATORY_candidate_scores.tsv"), sep="\t", index=False, float_format="%.4g")
        summary["candidates"] = cs
        summary["candidate_file_sha256"] = sha256(candidates)
    summary["runtime_s"] = round(time.time() - t0, 1)
    with open(os.path.join(out, "EXPLORATORY_summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    if not quiet:
        print(json.dumps({k: summary[k] for k in ("controls_verdict", "calibration")}, indent=1, default=str))
    return summary, D, C


# ----------------------------------------------------------------------------------------------- self-test
def _write_synth(proc, rng, G=2500):
    """synthetic processed directory with planted structure; returns dict of planted gene sets."""
    genes = [f"G{i:04d}" for i in range(G)]
    planted = {"UP": genes[:30], "DOWN": genes[30:50], "UP_NO_SC": genes[50:60], "UP_IMMUNE": genes[60:70], "UP_ONLY_DISC": genes[70:80]}
    sizes = {"GSE33630": dict(ATC=11, Normal=45, PTC=49), "GSE126698": dict(ATC=10, Normal=6, PTC=6, FTC=6), "GSE65144": dict(ATC=12, Normal=13), "GSE76039": dict(ATC=20, PDTC=17)}
    base = rng.normal(8, 2.0, size=G)
    for cohort, sz in sizes.items():
        labs = [k for k, n in sz.items() for _ in range(n)]
        mu = np.tile(base[:, None], (1, len(labs)))
        X = mu + rng.normal(0, 0.4, size=mu.shape)
        a = np.array([l == "ATC" for l in labs])
        for gname in planted["UP"] + planted["UP_NO_SC"] + planted["UP_IMMUNE"]:
            X[genes.index(gname), a] += 2.5
        for gname in planted["UP_ONLY_DISC"]:
            if cohort == "GSE33630": X[genes.index(gname), a] += 2.5
        for gname in planted["DOWN"]:
            X[genes.index(gname), a] -= 3.0
        cols = [f"{cohort}_S{i}" for i in range(len(labs))]
        pd.DataFrame(X, index=genes, columns=cols).to_csv(os.path.join(proc, f"{cohort}_gene_log2.tsv.gz"), sep="\t", index_label="gene")
        pd.DataFrame({"title": cols, "group": labs}).set_index("title").to_csv(os.path.join(proc, f"{cohort}_samples.tsv"), sep="\t")
    # single cell: 8 ATC samples (7 eligible), lineages
    keys = []; ncells = []; det = []; umi = []
    lineages = [SC_MAL] + SC_OTHER
    for s in range(8):
        for lin in lineages:
            n = (300 if lin == SC_MAL else 200) if s < 7 else (10 if lin == SC_MAL else 200)
            p = np.full(G, 0.02)
            if lin == SC_MAL:
                for gname in planted["UP"] + planted["UP_ONLY_DISC"] + planted["DOWN"]:
                    p[genes.index(gname)] = 0.4
            else:
                for gname in planted["UP_IMMUNE"]:
                    p[genes.index(gname)] = 0.6
            d = rng.binomial(n, p)
            keys.append((f"ATC{s}", "ATC", lin)); ncells.append(n); det.append(d); umi.append(d * 2)
    np.savez_compressed(os.path.join(proc, f"{SC_PRIMARY}_sc_aggregates.npz"), genes=np.array(genes), keys=np.array([f"{a}|{b}|{c}" for a, b, c in keys]),
                        ncells=np.array(ncells), det=np.vstack(det), umi=np.vstack(umi))
    tissues = [f"t{i}" for i in range(20)] + ["thyroid gland"]
    H = pd.DataFrame(rng.gamma(1.0, 5.0, size=(G, len(tissues))), index=genes, columns=tissues)
    H.index.name = "Gene name"
    H.to_csv(os.path.join(proc, "HPA_v25_rna_tissue_consensus_nTPM.tsv.gz"), sep="\t")
    return planted, genes


def selftest():
    rng = np.random.default_rng(123)
    # 1. statistics against scipy / manual references
    A = rng.normal(size=(200, 7)); B = rng.normal(0.5, 1, size=(200, 12))
    A[:20] = np.round(A[:20]); B[:20] = np.round(B[:20])    # force ties
    p, auc = mwu_rows_fast(A, B)
    ref = np.array([stats.mannwhitneyu(A[i], B[i], method="asymptotic", use_continuity=True).pvalue for i in range(200)])
    assert np.allclose(p, ref, rtol=1e-8, atol=1e-12), np.max(np.abs(p - ref))
    p2, _ = mwu_rows(A, B)
    assert np.allclose(p, p2)
    pv = rng.uniform(size=500); pv[:20] = 1e-6
    q = bh(pv)
    from scipy.stats import false_discovery_control
    assert np.allclose(q, false_discovery_control(pv, method="bh"))
    # 2. end-to-end on a synthetic processed directory
    with tempfile.TemporaryDirectory() as td:
        proc = os.path.join(td, "proc"); out = os.path.join(td, "out"); os.makedirs(proc)
        planted, genes = _write_synth(proc, rng)
        cand = os.path.join(td, "cand.txt")
        mix = planted["UP"][:10] + planted["UP_NO_SC"][:3] + planted["UP_IMMUNE"][:3] + planted["UP_ONLY_DISC"][:3] + planted["DOWN"][:3] + genes[-20:-14] + ["NOT_A_GENE"]
        with open(cand, "w") as f:
            f.write("# synthetic\n" + "\n".join(mix) + "\n")
        summary, D, C = run(proc, out, cand, False, n_perm=5, n_mc=500, seed=SEED, quiet=True)
        S = pd.read_csv(os.path.join(out, "EXPLORATORY_candidate_scores.tsv"), sep="\t").set_index("gene")
        # planted UP genes with single-cell detection must pass; the others must fail the right component
        assert S.loc[planted["UP"][:10], "PASS_primary"].all(), S.loc[planted["UP"][:10], ["B1_vs_normal", "SC_malignant"]]
        assert S.loc[planted["UP"][:10], "B2_vs_PTC"].all()
        assert (~S.loc[planted["UP_NO_SC"][:3], "SC_malignant"]).all() and (~S.loc[planted["UP_NO_SC"][:3], "PASS_primary"]).all()
        assert (~S.loc[planted["UP_IMMUNE"][:3], "SC_malignant"]).all()          # detected in malignant? no (p=.02), and immune-dominant
        assert (~S.loc[planted["UP_ONLY_DISC"][:3], "B1_vs_normal"]).all()       # replication cohorts show no effect
        assert (~S.loc[planted["DOWN"][:3], "PASS_primary"]).all()
        assert not bool(S.loc["NOT_A_GENE", "testable"])
        # null genes: almost never pass (<= 3 of 6 chosen null genes would already be alarming)
        assert S.loc[genes[-20:-14], "PASS_primary"].sum() == 0
        cal = summary["calibration"]
        assert cal["pass_rate_random_expressed_gene"]["PASS_primary"] < 0.05
        assert 25 <= cal["n_pass_in_pool"]["PASS_primary"] <= 35 + 5, cal["n_pass_in_pool"]
        assert "matched_random_gene_null" in summary["candidates"] and summary["candidates"]["matched_random_gene_null"]["PASS_primary"]["mc_p_ge_observed"] < 0.05
        # label-permutation null: bulk rule must be rare when labels are shuffled
        assert cal["label_permutation_null_pass_rate"]["B1_vs_normal"]["max"] < 0.02
        # controls on synthetic data have no control genes in the universe -> verdict must exist and gate must be False
        assert summary["controls_verdict"]["PIPELINE_CONTROL_GATE_PASSED"] is False
    print("SELFTEST PASSED")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--processed", default="data/patient_expression/processed")
    ap.add_argument("--out", default="results/EXPLORATORY_atc_patient_expression")
    ap.add_argument("--candidates")
    ap.add_argument("--calibrate-only", action="store_true")
    ap.add_argument("--hallmark-gmt", default="data/genesets/h.all.v2026.1.Hs.symbols.gmt", help="MSigDB Hallmark file for the reference-class calibration")
    ap.add_argument("--n-perm", type=int, default=N_PERM_DEFAULT)
    ap.add_argument("--n-mc", type=int, default=N_MC_DEFAULT)
    ap.add_argument("--seed", type=int, default=SEED)
    a = ap.parse_args()
    if a.selftest:
        selftest(); return
    if not a.candidates and not a.calibrate_only:
        ap.error("give --candidates FILE or --calibrate-only")
    run(a.processed, a.out, a.candidates, a.calibrate_only, a.n_perm, a.n_mc, a.seed, gmt=a.hallmark_gmt)


if __name__ == "__main__":
    main()
