#!/usr/bin/env python3
"""EXPLORATORY - transcriptional changes of vemurafenib-resistant thyroid-cancer cell clones (GSE178267), joined to DepMap CRISPR
dependencies and to the repo's drug-sensitivity target table.  Implements notes/PREREG_ATC_BRAFI_RESISTANCE.md.

Hypothesis-generating only.  Public data, CPU, $0.  No clinical, therapeutic or novelty claim.

Modes (exactly one):
  --selftest            synthetic data only; needs no real files.
  --check               real files: verifies sha256, sample-to-arm mapping, counts, control-gene and line membership.
                        Prints NO gene-level expression, fold-change or dependency value and no per-gene outcome statistic.
  --run --prereg-sha256 HEX
                        the real analysis. Refuses unless HEX equals the sha256 of notes/PREREG_ATC_BRAFI_RESISTANCE.md AND the
                        first token of notes/PREREG_ATC_BRAFI_RESISTANCE.sha256.txt (i.e. the reviewer has frozen it).

Run with a Python that has pandas, numpy, scipy and xlrd==2.0.1 (the GSE178267 tables are legacy BIFF .xls):
    python3 -I scripts/EXPLORATORY_atc_brafi_resistance_analyse.py --check
"""
import argparse
import gzip
import hashlib
import io
import json
import math
import os
import re
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_BRAFI_RESISTANCE.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_BRAFI_RESISTANCE.sha256.txt")
DATA = os.path.join(ROOT, "data", "atc_brafi_resistance")
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_brafi_resistance")

# ---------------------------------------------------------------------------------------------------------------------
# Frozen configuration (mirrors sections 6-12 of the pre-registration)
# ---------------------------------------------------------------------------------------------------------------------
CFG = dict(
    PSEUDO=1.0,            # log2(FPKM + 1)
    EXPR_FLOOR=1.0,        # FPKM floor: mean FPKM of the higher arm >= 1 (candidate), arm mean >= 1 in some arm (universe)
    LFC_MIN=math.log2(1.5),  # 0.585: conservative log2 fold change needed
    CAP=100,               # candidate list cap
    MIN_SHARED=10,         # fewer shared-up genes than this: join declared uninformative
    N_BINS=20,             # expression bins for the matched null
    N_NULL=10000,
    ALPHA=0.025,           # two primary join tests (a) and (b): 0.05 / 2
    ALPHA_H1=0.05,         # cross-line overlap above chance
    MIN_OBS=3,             # at least this many hits for "supported"
    DEP_THRESH=-0.5,       # Chronos <= this: line depends on the gene (same as the dependency track)
    DEP_MIN_LINES=3,       # >= ceil(0.5 * 5) BRAF-V600E thyroid lines
    MAX_NOMINEES=3,
    G2_MEDIAN=-0.30,       # MAPK-output median log2FC (parental, vemurafenib vs untreated) must be <= this ...
    G2_MIN_DOWN=5,         # ... and at least this many of 8 genes negative
    G3_MEDIAN=-0.585,      # external dabrafenib arm
    G3_MIN_DOWN=6,
    G4_MIN_UP=5,           # of 7 published acute-response genes must be higher with vemurafenib, in each line
    SEED=20261208,
)

MAPK_OUTPUT = ["DUSP6", "DUSP4", "SPRY2", "SPRY4", "ETV4", "ETV5", "PHLDA1", "EGR1"]
IFN_ACUTE = ["HLA-A", "HLA-B", "B2M", "TAP1", "IRF1", "ICAM1", "IL6"]

# gene -> source tag (names that appear in the text/abstract/title of the pages the preparer read; see pre-registration section 4)
PRIOR_ART = {
    "STAT1": "PMID36790391", "STAT3": "PMID36790391", "IRF1": "PMID36790391", "ICAM1": "PMID36790391", "HLA-A": "PMID36790391",
    "B2M": "PMID36790391", "TAP1": "PMID36790391", "IL6": "PMID36790391", "SOCS1": "PMID36790391", "IFNGR1": "PMID36790391",
    "JAK2": "PMID36790391",
    "AHR": "PMID40360477", "ARNT": "PMID40360477",
    "WWTR1": "PMID42035477",
    "PHGDH": "PMID43015301", "EGFR": "PMID43015301", "LRIG1": "PMID43015301",
    "EPHA2": "PMID42143022", "MAST1": "PMID42143022",
    "ERBB3": "PMID23365119(title only)", "PTPN11": "PMID30605687(title only)",
}

# expected files: relative path -> sha256 (recorded at preparation)
HASHES = {
    "GSE178267/GSE178267_expression.8505C.xls.gz": "b301e639a9978b7f76da23816304ca086d3129c34d0951fb96c6a49511ef6728",
    "GSE178267/GSE178267_expression.WRO.xls.gz": "a1fba5c6fa83daf589d4cc72248a13bfddf7fcaf2e883e7525858cd513757137",
    "GSE178267/GSE178267_series_matrix.txt.gz": "91f08efb4316b2f1bc820a0aec2fc2925de7f7cd094e346616f92cf63dc58f9c",
    "GSE327924/GSE327924_RSEM.tsv.gz": "31f5bc4242156ea6320aa5de831a841ab052639300e3a1f454de88cbb976ca15",
    "GSE327924/GSE327924_series_matrix.txt.gz": "1f0bc35fa7bf19dff69e418d1eb9f9e801afd9b2e5c6927e29b9898af8d7dab3",
    "GSE286108/GSE286108_Gene_count_C.csv.gz": "8ffece2e9f56fe96adfc12b2e11b94d4a1ba03529cc560bd7b489bf6bf87a8ac",
    "GSE286108/GSE286108_Gene_count_DT.csv.gz": "52f355844a58cbb13b4ac286866a780c1af3dc559f763b324909d2b97f200a72",
    "GSE286108/GSE286108_series_matrix.txt.gz": "4e1c7ea4937159e87f4cff0074691d01707673d33395d102ed53578dc339d095",
}
REPO_INPUTS = {  # (path relative to repo root, sha256 or None = recorded at run)
    "effect": ("data/depmap_24q4_CRISPRGeneEffect/CRISPRGeneEffect.csv", "3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b"),
    "model": ("data/depmap_24q4_Model/Model.csv", "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa"),
    "common": ("data/depmap_24q4_CRISPRInferredCommonEssentials/CRISPRInferredCommonEssentials.csv",
               "0352de5335ae3bf72250dd136d1b0df87a6b72f653df34c2560cce17c0e7d928"),
    "lines": ("results/EXPLORATORY_atc_dependencies/design_inputs/thyroid_lines_with_crispr_and_drivers.csv", None),
    "targets": ("results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_drug_target_table.csv", None),
    "family_calls": ("results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_family_calls_ATC.csv", None),
    "strata": ("results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_strata_vs_nonthyroid_descriptive.csv", None),
}
BRAF_LINES_EXPECTED = ["8305C", "8505C", "BHT-101", "B-CPAP", "IHH-4"]
SAMPLE_RE = re.compile(r"^(8505C|WRO)-(Par|Vemr\d+)-(UT|Vem2uM)-([12])$")
FAMILY = {"GDSC1": "GDSC", "GDSC2": "GDSC", "PRISM_primary": "PRISM", "PRISM_secondary": "PRISM", "CTRPv2": "CTRPv2"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def need_xlrd():
    try:
        import xlrd  # noqa: F401
        return xlrd
    except ImportError:
        sys.exit("xlrd (==2.0.1) is required to read the legacy .xls tables of GSE178267: pip install xlrd==2.0.1")


# ---------------------------------------------------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------------------------------------------------
def clean_symbols(df, symbols):
    """upper-case symbols; rows with blank/'-' symbols and ALL rows whose symbol occurs more than once are dropped (counted)."""
    s = pd.Series([str(x).strip().upper() for x in symbols], index=df.index)
    blank = s.isin(["", "-", "NAN"])
    dup = s.duplicated(keep=False) & ~blank
    keep = ~blank & ~dup
    out = df.loc[keep.values].copy()
    out.index = s[keep].values
    return out, dict(n_rows=int(len(df)), n_blank=int(blank.sum()), n_dup_rows_dropped=int(dup.sum()), n_kept=int(keep.sum()))


def read_xls_gz(path):
    xlrd = need_xlrd()
    with gzip.open(path, "rb") as f:
        wb = xlrd.open_workbook(file_contents=f.read())
    sh = wb.sheet_by_index(0)
    header = sh.row_values(0)
    rows = [sh.row_values(i) for i in range(1, sh.nrows)]
    df = pd.DataFrame(rows, columns=header)
    return df


def load_gse178267(root):
    """returns (dict line -> log2(FPKM+1) frame, dict line -> raw FPKM frame, meta frame, qc dict)"""
    logs, raws, metas, qc = {}, {}, [], {}
    for line in ("8505C", "WRO"):
        df = read_xls_gz(os.path.join(root, "GSE178267", "GSE178267_expression.%s.xls.gz" % line))
        sample_cols = [c for c in df.columns if c not in ("Gene", "Locus")]
        vals = df[sample_cols].apply(pd.to_numeric, errors="coerce")
        vals, q = clean_symbols(vals, df["Gene"].values)
        qc[line] = q
        if vals.isna().any().any() or (vals < 0).any().any():
            sys.exit("GSE178267 %s: non-numeric or negative FPKM values found; stop and report to the reviewer" % line)
        raws[line] = vals
        logs[line] = np.log2(vals + CFG["PSEUDO"])
        for c in sample_cols:
            m = SAMPLE_RE.match(c)
            if not m:
                sys.exit("unexpected sample column name %r" % c)
            metas.append(dict(sample=c, line=m.group(1), clone=m.group(2), geno="Par" if m.group(2) == "Par" else "Res",
                              treat=m.group(3), rep=int(m.group(4))))
    return logs, raws, pd.DataFrame(metas), qc


def parse_geo_matrix(path):
    """returns dict key -> list of strings for the !Sample_title / !Sample_geo_accession / !Sample_description / treatment rows"""
    out = {}
    with gzip.open(path, "rt", encoding="utf-8-sig") as f:
        for ln in f:
            if ln.startswith("!Sample_") or ln.startswith("!Series_geo_accession") or ln.startswith("!Series_title"):
                parts = ln.rstrip("\n").split("\t")
                out.setdefault(parts[0], []).append([p.strip('"') for p in parts[1:]])
            elif ln.startswith("!series_matrix_table_begin"):
                break
    return out


def check_series_matrix_gse178267(root, meta):
    g = parse_geo_matrix(os.path.join(root, "GSE178267", "GSE178267_series_matrix.txt.gz"))
    titles = g["!Sample_title"][0]
    gsm = g["!Sample_geo_accession"][0]
    assert len(titles) == 16 and len(gsm) == 16, "series matrix does not list 16 samples"
    assert sorted(titles) == sorted(meta["sample"].tolist()), "series-matrix titles differ from xls column names"
    return dict(zip(titles, gsm))


def load_counts_gse327924(root):
    g = parse_geo_matrix(os.path.join(root, "GSE327924", "GSE327924_series_matrix.txt.gz"))
    titles = g["!Sample_title"][0]
    desc = g["!Sample_description"][0]
    lib = {d.replace("Library name:", "").strip(): t for d, t in zip(desc, titles)}
    df = pd.read_csv(os.path.join(root, "GSE327924", "GSE327924_RSEM.tsv.gz"), sep="\t", compression="gzip")
    cols = [c for c in df.columns if c not in ("gene_id", "GeneName")]
    assert sorted(cols) == sorted(lib), "RSEM columns do not match series-matrix library names"
    vals, q = clean_symbols(df[cols].apply(pd.to_numeric, errors="coerce"), df["GeneName"].values)
    vals = vals.rename(columns=lib)
    arms = {}
    for c in vals.columns:
        t = c.lower()
        if "shctrl" in t and "vehicle" in t:
            arms.setdefault("ctrl_vehicle", []).append(c)
        elif "shctrl" in t and "dabrafenib" in t:
            arms.setdefault("ctrl_dabrafenib", []).append(c)
    return vals, arms, q


def load_counts_gse286108(root):
    parts = []
    for f in ("Gene_count_C", "Gene_count_DT"):
        df = pd.read_csv(os.path.join(root, "GSE286108", "GSE286108_%s.csv.gz" % f), encoding="utf-8-sig")
        sym = df.iloc[:, 0].values
        v = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
        v, q = clean_symbols(v, sym)
        parts.append(v)
    both = parts[0].join(parts[1], how="inner")
    arms = {k: [c for c in both.columns if c.startswith(p)] for k, p in
            dict(ntc_day0="C_NTC", ahr_day0="C_AHR", ntc_day4_DT="DT_NTC", ahr_day4_DT="DT_AHR").items()}
    return both, arms


def log_cpm(counts):
    cpm = counts / counts.sum(axis=0) * 1e6
    return np.log2(cpm + 1.0)


# ---------------------------------------------------------------------------------------------------------------------
# Differential expression: a ranked / descriptive rule fixed in advance (2 replicates per arm: no inference is attempted)
# ---------------------------------------------------------------------------------------------------------------------
def arm_cols(meta, line, geno, treat):
    m = meta[(meta.line == line) & (meta.geno == geno) & (meta.treat == treat)].sort_values("rep")
    return m["sample"].tolist()


def conservative_lfc(logdf, a_cols, b_cols):
    """a vs b. mean log2FC and the 'conservative' log2FC = the smallest-magnitude of the 4 replicate-pair differences a_i - b_j when all
    4 share a sign, else 0 (the replicate ranges overlap or straddle)."""
    A = logdf[a_cols].values
    B = logdf[b_cols].values
    diffs = np.stack([A[:, i] - B[:, j] for i in range(A.shape[1]) for j in range(B.shape[1])], axis=1)
    mn, mx = diffs.min(axis=1), diffs.max(axis=1)
    cons = np.where(mn > 0, mn, np.where(mx < 0, mx, 0.0))
    return pd.DataFrame({"mean_lfc": A.mean(axis=1) - B.mean(axis=1), "cons_lfc": cons}, index=logdf.index)


def contrast_table(logs, raws, meta, line, g1, g2, treat):
    a, b = arm_cols(meta, line, g1[0], g1[1]), arm_cols(meta, line, g2[0], g2[1])
    t = conservative_lfc(logs[line], a, b)
    t["fpkm_a"] = raws[line][a].mean(axis=1)
    t["fpkm_b"] = raws[line][b].mean(axis=1)
    return t


def median_centre(logdf, expressed_mask):
    med = logdf.loc[expressed_mask].median(axis=0)
    return logdf - med


# ---------------------------------------------------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------------------------------------------------
def gate_integrity(meta, logs):
    res = {"pass": True, "detail": {}}
    for line in ("8505C", "WRO"):
        m = meta[meta.line == line]
        arms = m.groupby(["geno", "treat"]).size()
        ok_arms = len(arms) == 4 and (arms == 2).all()
        res["detail"][line + "_arms_n2"] = bool(ok_arms)
        lg = logs[line]
        keep = (2 ** lg - 1).max(axis=1) >= 1.0
        cor = lg.loc[keep].corr(method="pearson")
        nn_ok = True
        for s in cor.columns:
            others = cor[s].drop(s)
            partner = m[(m.geno == m.set_index("sample").loc[s, "geno"]) & (m.treat == m.set_index("sample").loc[s, "treat"]) & (m["sample"] != s)]["sample"]
            if len(partner) != 1 or others.idxmax() != partner.iloc[0]:
                nn_ok = False
        res["detail"][line + "_replicate_is_nearest_neighbour_for_all_samples"] = bool(nn_ok)
        res["pass"] &= bool(ok_arms and nn_ok)
    return res


def gate_mapk(meta, logs, raws):
    """G2: parental, vemurafenib vs untreated: MAPK-output genes down."""
    res = {"pass": True, "per_line": {}}
    for line in ("8505C", "WRO"):
        t = contrast_table(logs, raws, meta, line, ("Par", "Vem2uM"), ("Par", "UT"), None)
        have = [g for g in MAPK_OUTPUT if g in t.index]
        lf = t.loc[have, "mean_lfc"]
        ok = len(have) >= 6 and lf.median() <= CFG["G2_MEDIAN"] and (lf < 0).sum() >= CFG["G2_MIN_DOWN"]
        res["per_line"][line] = dict(n_genes=len(have), median_lfc=float(lf.median()) if len(have) else None, n_down=int((lf < 0).sum()), passed=bool(ok))
        res["pass"] &= bool(ok)
    return res


def gate_ifn(meta, logs, raws):
    """G4: reproduction of the authors' acute-response headline (published genes higher with vemurafenib), per line."""
    res = {"pass": True, "per_line": {}}
    for line in ("8505C", "WRO"):
        t = contrast_table(logs, raws, meta, line, ("Par", "Vem2uM"), ("Par", "UT"), None)
        have = [g for g in IFN_ACUTE if g in t.index]
        up = int((t.loc[have, "mean_lfc"] > 0).sum())
        ok = len(have) >= 6 and up >= CFG["G4_MIN_UP"]
        res["per_line"][line] = dict(n_genes=len(have), n_up=up, passed=bool(ok))
        res["pass"] &= bool(ok)
    return res


def gate_external(counts, arms):
    """G3: independent dataset (8505C, dabrafenib vs vehicle, n = 4 vs 4): MAPK-output genes down."""
    if "ctrl_vehicle" not in arms or "ctrl_dabrafenib" not in arms or len(arms["ctrl_vehicle"]) < 3 or len(arms["ctrl_dabrafenib"]) < 3:
        return dict(pass_=False, reason="arms not found", n_vehicle=len(arms.get("ctrl_vehicle", [])), n_dabrafenib=len(arms.get("ctrl_dabrafenib", [])))
    lg = log_cpm(counts)
    d = lg[arms["ctrl_dabrafenib"]].mean(axis=1) - lg[arms["ctrl_vehicle"]].mean(axis=1)
    have = [g for g in MAPK_OUTPUT if g in d.index]
    ok = len(have) >= 6 and d[have].median() <= CFG["G3_MEDIAN"] and (d[have] < 0).sum() >= CFG["G3_MIN_DOWN"]
    return dict(pass_=bool(ok), n_genes=len(have), median_lfc=float(d[have].median()) if have else None, n_down=int((d[have] < 0).sum()),
                n_vehicle=len(arms["ctrl_vehicle"]), n_dabrafenib=len(arms["ctrl_dabrafenib"]), per_gene=d[have].round(3).to_dict())


# ---------------------------------------------------------------------------------------------------------------------
# Candidate lists
# ---------------------------------------------------------------------------------------------------------------------
def build_candidates(c1, universe):
    """c1: dict line -> contrast table (Res vs Par, untreated). Returns dict of ranked frames (before the cap)."""
    L1, L2 = c1["8505C"].reindex(universe), c1["WRO"].reindex(universe)
    thr, floor = CFG["LFC_MIN"], CFG["EXPR_FLOOR"]
    up1 = (L1.cons_lfc >= thr) & (L1.fpkm_a >= floor)
    up2 = (L2.cons_lfc >= thr) & (L2.fpkm_a >= floor)
    dn1 = (L1.cons_lfc <= -thr) & (L1.fpkm_b >= floor)
    dn2 = (L2.cons_lfc <= -thr) & (L2.fpkm_b >= floor)
    shared_up = pd.DataFrame({"cons_8505C": L1.cons_lfc, "cons_WRO": L2.cons_lfc, "mean_8505C": L1.mean_lfc, "mean_WRO": L2.mean_lfc})[up1 & up2]
    shared_up["rank_key"] = shared_up[["cons_8505C", "cons_WRO"]].min(axis=1)
    shared_up["tie"] = (shared_up.mean_8505C + shared_up.mean_WRO) / 2
    shared_dn = pd.DataFrame({"cons_8505C": L1.cons_lfc, "cons_WRO": L2.cons_lfc, "mean_8505C": L1.mean_lfc, "mean_WRO": L2.mean_lfc})[dn1 & dn2]
    shared_dn["rank_key"] = -shared_dn[["cons_8505C", "cons_WRO"]].max(axis=1)
    shared_dn["tie"] = -(shared_dn.mean_8505C + shared_dn.mean_WRO) / 2
    out = {}
    for name, df in (("up_shared", shared_up), ("down_shared", shared_dn)):
        df = df.reset_index().rename(columns={"index": "symbol"}).sort_values(["rank_key", "tie", "symbol"], ascending=[False, False, True])
        out[name] = df.reset_index(drop=True)
    for nm, L, flag, sign in (("up_8505C", L1, up1, 1), ("up_WRO", L2, up2, 1)):
        df = pd.DataFrame({"cons": L.cons_lfc, "mean": L["mean_lfc"]})[flag].reset_index().rename(columns={"index": "symbol"})
        out[nm] = df.sort_values(["cons", "mean", "symbol"], ascending=[False, False, True]).reset_index(drop=True)
    return out


def expression_bins(logs, universe):
    m = (logs["8505C"].reindex(universe).mean(axis=1) + logs["WRO"].reindex(universe).mean(axis=1)) / 2
    q = np.unique(np.quantile(m.values, np.linspace(0, 1, CFG["N_BINS"] + 1)))
    b = np.clip(np.searchsorted(q, m.values, side="right") - 1, 0, len(q) - 2)
    return pd.Series(b, index=universe)


def matched_null_sets(cand_idx, bins, n_null, rng):
    """cand_idx: integer positions of the candidate genes within the universe. For each draw, every candidate is replaced by a random
    non-candidate gene of the same expression bin (without replacement within a bin; with replacement only if a bin is too small)."""
    bins = np.asarray(bins)
    cand_idx = np.asarray(cand_idx)
    in_cand = np.zeros(len(bins), bool)
    in_cand[cand_idx] = True
    pools = {b: np.where((bins == b) & ~in_cand)[0] for b in np.unique(bins[cand_idx])}
    need = {b: int((bins[cand_idx] == b).sum()) for b in pools}
    draws = np.empty((n_null, len(cand_idx)), dtype=int)
    short = 0
    for i in range(n_null):
        parts = []
        for b, pool in pools.items():
            k = need[b]
            if len(pool) >= k:
                parts.append(rng.choice(pool, size=k, replace=False))
            else:
                short += 1
                parts.append(rng.choice(pool, size=k, replace=True))
        draws[i] = np.concatenate(parts)
    return draws, short


def empirical_p(obs, null_stats):
    return float((1 + np.sum(np.asarray(null_stats) >= obs)) / (1 + len(null_stats)))


# ---------------------------------------------------------------------------------------------------------------------
# Join resources
# ---------------------------------------------------------------------------------------------------------------------
def dependency_flags(effect, braf_ids, other_ids, common_ess):
    """effect: DataFrame models x 'SYMBOL (id)'. Returns frame indexed by SYMBOL with the dependency flag (rule fixed in the pre-registration)."""
    sym = [c.split(" (")[0].upper() for c in effect.columns]
    if len(set(sym)) != len(sym):
        raise ValueError("duplicate gene symbols in the Chronos matrix")
    B = effect.loc[braf_ids].values
    O = effect.loc[other_ids].values
    n_dep = (B <= CFG["DEP_THRESH"]).sum(axis=0)
    mean_B = B.mean(axis=0)
    med_O = np.nanmedian(O, axis=0)
    complete = ~np.isnan(B).any(axis=0)
    ce = np.array([s in common_ess for s in sym])
    flag = complete & (n_dep >= CFG["DEP_MIN_LINES"]) & (mean_B <= CFG["DEP_THRESH"]) & ~ce & (med_O > CFG["DEP_THRESH"])
    return pd.DataFrame(dict(mean_chronos_braf_thyroid=mean_B, n_lines_dependent=n_dep, median_chronos_other_lineages=med_O,
                             common_essential=ce, testable=complete, dep_flag=flag), index=sym)


def drug_links(targets, family_calls=None, strata=None):
    """gene -> n distinct drug keys, n families with an annotated drug, drug names; plus descriptive sensitivity attachments."""
    t = targets.copy()
    t["gene"] = t["target"].astype(str).str.upper().str.strip()
    t["family"] = t["screen"].map(FAMILY)
    g = t.groupby("gene").agg(n_drugs=("drug_key", "nunique"), n_families=("family", "nunique"),
                              drugs=("drug_name", lambda x: ";".join(sorted(set(map(str, x)))[:12])))
    return g


def sens_attach(gene_row_drugs, targets_gene, family_calls, strata):
    """descriptive: best ATC-set family theta and BRAF-stratum theta among the drugs hitting the gene (no calls made from it)."""
    out = dict(best_theta_ATC_family=np.nan, n_ATC_selective_calls=0, best_theta_BRAF_stratum=np.nan)
    if targets_gene is None or len(targets_gene) == 0:
        return out
    keys = set(targets_gene["drug_key"])
    if family_calls is not None and len(family_calls):
        fc = family_calls[family_calls.drug_key.isin(keys)]
        if len(fc):
            out["best_theta_ATC_family"] = float(fc.theta.max())
            out["n_ATC_selective_calls"] = int(fc.selective.astype(str).str.lower().isin(["true", "1"]).sum())
    if strata is not None and len(strata):
        names = set(targets_gene["drug_name"].astype(str).str.lower())
        s = strata[strata.stratum.astype(str).str.contains("BRAF", case=False) & strata.drug_name.astype(str).str.lower().isin(names)]
        if len(s):
            out["best_theta_BRAF_stratum"] = float(s.theta.max())
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Core analysis (shared by --selftest and --run)
# ---------------------------------------------------------------------------------------------------------------------
def analyse(logs, raws, meta, dep, links, ext_gate, comparator, rng, outdir, targets=None, family_calls=None, strata=None, write=True):
    summary = {"config": {k: (float(v) if isinstance(v, float) else v) for k, v in CFG.items()}}
    g1 = gate_integrity(meta, logs)
    g2 = gate_mapk(meta, logs, raws)
    g4 = gate_ifn(meta, logs, raws)
    summary["gates"] = dict(G1_integrity=g1, G2_mapk_parental=g2, G3_external=ext_gate, G4_reproduction=g4)

    # universe: genes in both lines with arm-mean FPKM >= floor in some arm, in each line
    def expressed(line):
        arms = [arm_cols(meta, line, g, t) for g in ("Par", "Res") for t in ("UT", "Vem2uM")]
        return pd.concat([raws[line][a].mean(axis=1) for a in arms], axis=1).max(axis=1) >= CFG["EXPR_FLOOR"]
    both = raws["8505C"].index.intersection(raws["WRO"].index)
    e1, e2 = expressed("8505C"), expressed("WRO")
    U = [g for g in both if e1[g] and e2[g]]
    summary["n_universe_expressed_in_both_lines"] = len(U)

    c1 = {l: contrast_table(logs, raws, meta, l, ("Res", "UT"), ("Par", "UT"), None) for l in ("8505C", "WRO")}
    c2 = {l: contrast_table(logs, raws, meta, l, ("Res", "Vem2uM"), ("Par", "Vem2uM"), None) for l in ("8505C", "WRO")}
    cand = build_candidates(c1, U)
    summary["n_pass_rule"] = {k: int(len(v)) for k, v in cand.items()}

    # --- join universe: expressed AND testable in the Chronos matrix
    dep_ok = dep.index[dep.testable.values]
    dep_ok_set = set(dep_ok)
    UJ = [g for g in U if g in dep_ok_set]
    summary["n_join_universe"] = len(UJ)
    pos = {g: i for i, g in enumerate(UJ)}
    bins = expression_bins(logs, UJ).values
    dep_flag = dep.reindex(UJ).dep_flag.fillna(False).values.astype(bool)
    nf = links["n_families"].to_dict()
    drug_flag = np.array([nf.get(g, 0) >= 2 for g in UJ])

    def test_list(name, df, cap, symcol="symbol"):
        lst = df[symcol].tolist()[:cap]
        kept = [g for g in lst if g in pos]
        res = dict(list=name, n_listed=len(lst), n_in_join_universe=len(kept))
        if len(kept) < CFG["MIN_SHARED"]:
            res["status"] = "UNINFORMATIVE_too_few_candidates"
            return res, kept
        idx = np.array([pos[g] for g in kept])
        draws, short = matched_null_sets(idx, bins, CFG["N_NULL"], rng)
        for tag, flag in (("a_dependency", dep_flag), ("b_drug_linked", drug_flag)):
            obs = int(flag[idx].sum())
            nul = flag[draws].sum(axis=1)
            res[tag] = dict(observed=obs, null_mean=float(nul.mean()), null_p95=float(np.quantile(nul, 0.95)), p_one_sided=empirical_p(obs, nul))
        res["null_short_bins"] = int(short)
        return res, kept

    joins = {}
    kept_lists = {}
    for nm in ("up_shared", "up_8505C"):
        r, kept = test_list(nm, cand[nm], CFG["CAP"])
        joins[nm] = r
        kept_lists[nm] = kept
    summary["join_tests"] = joins

    # --- H1: cross-line overlap above chance (expression-matched random sets of the sizes of the two line-specific lists)
    Uset = set(U)
    a8 = [g for g in cand["up_8505C"].symbol if g in Uset]
    aw = [g for g in cand["up_WRO"].symbol if g in Uset]
    posU = {g: i for i, g in enumerate(U)}
    binsU = expression_bins(logs, U).values
    ia = np.array([posU[g] for g in a8]) if a8 else np.array([], int)
    iw = np.array([posU[g] for g in aw]) if aw else np.array([], int)
    obs_ov = len(set(ia) & set(iw))
    if len(ia) >= 10 and len(iw) >= 10:
        da, _ = matched_null_sets(ia, binsU, CFG["N_NULL"], rng)
        dw, _ = matched_null_sets(iw, binsU, CFG["N_NULL"], rng)
        nul_ov = np.array([len(set(da[i]) & set(dw[i])) for i in range(CFG["N_NULL"])])
        h1 = dict(n_8505C=len(ia), n_WRO=len(iw), observed_overlap=obs_ov, null_mean=float(nul_ov.mean()), p_one_sided=empirical_p(obs_ov, nul_ov))
    else:
        h1 = dict(n_8505C=len(ia), n_WRO=len(iw), observed_overlap=obs_ov, p_one_sided=None, note="a line list has < 10 genes: H1 not testable")
    summary["H1_cross_line_overlap"] = h1

    # --- comparator (descriptive): direction of the shared-up list in the AHR-knockout resistance model
    if comparator is not None:
        lg, arms = comparator
        if arms.get("ahr_day0") and arms.get("ntc_day0"):
            lc = log_cpm(lg)
            d = lc[arms["ahr_day0"]].mean(axis=1) - lc[arms["ntc_day0"]].mean(axis=1)
            lst = [g for g in kept_lists["up_shared"] if g in d.index]
            summary["comparator_GSE286108"] = dict(n_candidates_present=len(lst), n_positive_direction=int((d[lst] > 0).sum()) if lst else 0,
                                                   note="AHR knockout vs control at day 0; a different resistance mechanism; descriptive only")

    # --- status
    gates_ok = g1["pass"] and g2["pass"] and g4["pass"]
    ext_ok = bool(ext_gate.get("pass_", False))
    status = "UNINFORMATIVE"
    reason = []
    if not gates_ok:
        reason.append("an internal gate (G1/G2/G4) failed")
    if not ext_ok:
        reason.append("external positive control G3 failed or arms missing")
    jt = joins["up_shared"]
    if "status" in jt:
        reason.append("fewer than %d shared-up candidates in the join universe" % CFG["MIN_SHARED"])
    if not reason:
        h1_ok = h1.get("p_one_sided") is not None and h1["p_one_sided"] <= CFG["ALPHA_H1"]
        sup = []
        for tag in ("a_dependency", "b_drug_linked"):
            r = jt[tag]
            if r["observed"] >= CFG["MIN_OBS"] and r["p_one_sided"] <= CFG["ALPHA"]:
                sup.append(tag)
        if h1_ok and sup:
            status = "SUPPORTED_EXPLORATORY"
        else:
            status = "NOT_SUPPORTED"
        summary["h1_ok"] = bool(h1_ok)
        summary["supported_tests"] = sup
    summary["status"] = status
    summary["uninformative_reasons"] = reason

    # --- tables
    def annotate(df, kept_set, cap, line_cols):
        d = df.head(cap).copy()
        d["prior_art"] = d.symbol.map(PRIOR_ART).fillna("")
        d["dep_flag"] = [bool(dep.reindex([g]).dep_flag.fillna(False).iloc[0]) if g in dep.index else False for g in d.symbol]
        d["mean_chronos_braf_thyroid"] = [float(dep.mean_chronos_braf_thyroid.get(g, np.nan)) for g in d.symbol]
        d["n_drug_families"] = [int(links.n_families.get(g, 0)) for g in d.symbol]
        d["drugs"] = [links.drugs.get(g, "") for g in d.symbol]
        att = []
        for g in d.symbol:
            tg = targets[targets.target.astype(str).str.upper() == g] if targets is not None else None
            att.append(sens_attach(None, tg, family_calls, strata))
        d = pd.concat([d.reset_index(drop=True), pd.DataFrame(att)], axis=1)
        d["in_join_universe"] = d.symbol.isin(kept_set)
        return d

    tab_shared = annotate(cand["up_shared"], set(kept_lists["up_shared"]), CFG["CAP"], None)
    tab_8505 = annotate(cand["up_8505C"], set(kept_lists["up_8505C"]), CFG["CAP"], None)
    nom = tab_shared[(tab_shared.dep_flag) & (tab_shared.n_drug_families >= 2) & (tab_shared.in_join_universe)].head(CFG["MAX_NOMINEES"])
    nom8 = tab_8505[(tab_8505.dep_flag) & (tab_8505.n_drug_families >= 2) & (tab_8505.in_join_universe)].head(CFG["MAX_NOMINEES"])
    summary["nominees_shared"] = nom.symbol.tolist() if status == "SUPPORTED_EXPLORATORY" else []
    summary["nominees_shared_if_status_not_supported_listed_for_transparency_only"] = nom.symbol.tolist()
    summary["nominees_8505C_secondary_descriptive"] = nom8.symbol.tolist()

    if write:
        os.makedirs(outdir, exist_ok=True)
        tab_shared.to_csv(os.path.join(outdir, "EXPLORATORY_candidates_up_shared_annotated.csv"), index=False)
        tab_8505.to_csv(os.path.join(outdir, "EXPLORATORY_candidates_up_8505C_annotated.csv"), index=False)
        cand["up_WRO"].head(CFG["CAP"]).to_csv(os.path.join(outdir, "EXPLORATORY_candidates_up_WRO.csv"), index=False)
        cand["down_shared"].head(CFG["CAP"]).to_csv(os.path.join(outdir, "EXPLORATORY_candidates_down_shared_descriptive.csv"), index=False)
        for l in ("8505C", "WRO"):
            c1[l].to_csv(os.path.join(outdir, "EXPLORATORY_C1_res_vs_par_untreated_%s.csv.gz" % l))
            c2[l].to_csv(os.path.join(outdir, "EXPLORATORY_C2_res_vs_par_vemurafenib_%s.csv.gz" % l))
        with open(os.path.join(outdir, "EXPLORATORY_summary.json"), "w") as f:
            json.dump(summary, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    return summary


# ---------------------------------------------------------------------------------------------------------------------
# Real-data loading
# ---------------------------------------------------------------------------------------------------------------------
def verify_inputs(strict=True):
    rows, bad = [], 0
    for rel, want in HASHES.items():
        p = os.path.join(DATA, rel)
        got = sha256(p) if os.path.exists(p) else None
        rows.append((rel, got, want)); bad += got != want
    for k, (rel, want) in REPO_INPUTS.items():
        p = os.path.join(ROOT, rel)
        got = sha256(p) if os.path.exists(p) else None
        rows.append((rel, got, want))
        if want is not None:
            bad += got != want
        elif got is None:
            bad += 1
    return rows, bad


def load_braf_ids(lines_csv, model_csv):
    lines = pd.read_csv(lines_csv)
    b = lines[lines.BRAF_V600E.astype(str).str.lower() == "true"].sort_values("name")
    names = b["name"].tolist()
    assert names == sorted(BRAF_LINES_EXPECTED), "BRAF-V600E thyroid lines differ from the pre-registered five: %s" % names
    return b["model_id"].tolist(), names


def load_dependency(effect_path, model_path, braf_ids, common_path):
    model = pd.read_csv(model_path)
    eff = pd.read_csv(effect_path, index_col=0)
    other = [m for m in model.loc[model.OncotreeLineage != "Thyroid", "ModelID"] if m in eff.index]
    common = set(s.split(" (")[0].upper() for s in pd.read_csv(common_path).iloc[:, 0])
    assert all(m in eff.index for m in braf_ids), "BRAF-V600E thyroid models missing from the CRISPR matrix"
    return dependency_flags(eff, braf_ids, other, common), len(other)


def check_prereg_hash(given):
    want = open(PREREG_SHA).read().split()[0] if os.path.exists(PREREG_SHA) else None
    if want is None or not os.path.exists(PREREG):
        sys.exit("REFUSED: %s or the pre-registration itself does not exist (the reviewer has not frozen it)" % PREREG_SHA)
    actual = sha256(PREREG)
    if not (given == want == actual):
        sys.exit("REFUSED: --prereg-sha256 / frozen hash file / actual file hash disagree (%s / %s / %s)" % (given, want, actual))


def cmd_check():
    rows, bad = verify_inputs()
    print("input hashes (path | ok):")
    for rel, got, want in rows:
        print("  %-110s %s" % (rel, "OK" if got == want else ("RECORDED:" + str(got)) if want is None and got else "MISSING/DIFFERENT"))
    logs, raws, meta, qc = load_gse178267(DATA)
    gsm = check_series_matrix_gse178267(DATA, meta)
    print("\nGSE178267 sample -> arm mapping (series-matrix GSM):")
    for _, r in meta.sort_values(["line", "geno", "treat", "rep"]).iterrows():
        print("  %-22s %s line=%-5s clone=%-7s geno=%s treat=%-7s rep=%d" % (r["sample"], gsm[r["sample"]], r.line, r.clone, r.geno, r.treat, r.rep))
    print("arm sizes:", meta.groupby(["line", "geno", "treat"]).size().to_dict())
    print("gene-table QC (rows, blank symbols, rows dropped for duplicated symbols, kept):", qc)
    for l in ("8505C", "WRO"):
        nz = (raws[l] > 0).sum(axis=0)
        print("  %s genes with FPKM > 0 per sample (design QC, not a result):" % l, nz.to_dict())
    allsym = set(raws["8505C"].index) & set(raws["WRO"].index)
    print("symbols present in both line tables:", len(allsym))
    for nm, gl in (("MAPK_OUTPUT", MAPK_OUTPUT), ("IFN_ACUTE", IFN_ACUTE), ("PRIOR_ART", list(PRIOR_ART))):
        print("  control/prior-art genes present as symbols (membership only): %s %d/%d missing=%s" % (nm, sum(g in allsym for g in gl), len(gl), [g for g in gl if g not in allsym]))
    cnt, arms, q = load_counts_gse327924(DATA)
    print("\nGSE327924 samples:", cnt.shape[1], "arms:", {k: len(v) for k, v in arms.items()}, "gene-table QC:", q)
    print("  MAPK_OUTPUT membership:", sum(g in cnt.index for g in MAPK_OUTPUT), "/", len(MAPK_OUTPUT))
    c2, arms2 = load_counts_gse286108(DATA)
    print("GSE286108 samples:", c2.shape[1], "arms:", {k: len(v) for k, v in arms2.items()})
    lines = os.path.join(ROOT, REPO_INPUTS["lines"][0])
    ids, names = load_braf_ids(lines, None)
    print("\nBRAF-V600E thyroid lines used for dependency (from the sister track's design table):", dict(zip(names, ids)) if len(ids) == len(names) else ids)
    hdr = pd.read_csv(os.path.join(ROOT, REPO_INPUTS["effect"][0]), usecols=[0])
    present = [m for m in ids if m in set(hdr.iloc[:, 0])]
    print("  of these in the CRISPR matrix:", len(present), "/", len(ids))
    cols = pd.read_csv(os.path.join(ROOT, REPO_INPUTS["effect"][0]), nrows=0).columns[1:]
    csym = set(c.split(" (")[0].upper() for c in cols)
    print("  Chronos gene columns:", len(cols), "; of the GSE178267 symbols present in Chronos columns:", len(allsym & csym))
    tg = pd.read_csv(os.path.join(ROOT, REPO_INPUTS["targets"][0]))
    print("drug-target table:", tg.shape, "columns", list(tg.columns), "screens", tg.screen.value_counts().to_dict())
    for k in ("family_calls", "strata"):
        print(k, "columns:", list(pd.read_csv(os.path.join(ROOT, REPO_INPUTS[k][0]), nrows=0).columns))
    print("\nCHECK DONE; input mismatches:", bad)
    return bad


def cmd_run(given):
    check_prereg_hash(given)
    rows, bad = verify_inputs()
    if bad:
        sys.exit("REFUSED: input hash mismatch; run --check")
    rng = np.random.default_rng(CFG["SEED"])
    logs, raws, meta, qc = load_gse178267(DATA)
    ids, names = load_braf_ids(os.path.join(ROOT, REPO_INPUTS["lines"][0]), None)
    dep, n_other = load_dependency(os.path.join(ROOT, REPO_INPUTS["effect"][0]), os.path.join(ROOT, REPO_INPUTS["model"][0]), ids,
                                   os.path.join(ROOT, REPO_INPUTS["common"][0]))
    tg = pd.read_csv(os.path.join(ROOT, REPO_INPUTS["targets"][0]))
    fam = pd.read_csv(os.path.join(ROOT, REPO_INPUTS["family_calls"][0]))
    st = pd.read_csv(os.path.join(ROOT, REPO_INPUTS["strata"][0]))
    links = drug_links(tg)
    cnt, arms, q327 = load_counts_gse327924(DATA)
    ext = gate_external(cnt, arms)
    comp = load_counts_gse286108(DATA)
    s = analyse(logs, raws, meta, dep, links, ext, comp, rng, OUT, targets=tg, family_calls=fam, strata=st)
    s["n_non_thyroid_models_for_dependency"] = n_other
    s["gene_table_qc_GSE178267"] = qc
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "EXPLORATORY_input_sha256.txt"), "w") as f:
        for rel, got, want in rows:
            f.write("%s  %s\n" % (got, rel))
    with open(os.path.join(OUT, "EXPLORATORY_summary.json"), "w") as f:
        json.dump(s, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print("STATUS:", s["status"], s["uninformative_reasons"])
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# Self-test on synthetic data
# ---------------------------------------------------------------------------------------------------------------------
def _synthetic(seed, n_genes=4000, n_shared=60, n_line=40, plant=True, break_mapk=False, n_shared_big=None):
    rng = np.random.default_rng(seed)
    genes = ["G%04d" % i for i in range(n_genes)]
    ctrl = MAPK_OUTPUT + IFN_ACUTE + ["STAT1"]
    genes[:len(ctrl)] = ctrl
    base = rng.lognormal(mean=1.0, sigma=1.5, size=n_genes)
    cols = {}
    meta = []
    n_sh = n_shared_big if n_shared_big else n_shared
    shared = list(range(40, 40 + n_sh))
    spec = {"8505C": list(range(500, 500 + n_line)), "WRO": list(range(700, 700 + n_line))}
    for line, clone in (("8505C", "Vemr1"), ("WRO", "Vemr6")):
        d = {}
        for geno in ("Par", "Res"):
            for treat in ("UT", "Vem2uM"):
                eff = np.zeros(n_genes)
                if treat == "Vem2uM" and geno == "Par":
                    eff[[genes.index(g) for g in MAPK_OUTPUT]] = -2.0 if not break_mapk else 0.0
                if treat == "Vem2uM":
                    eff[[genes.index(g) for g in IFN_ACUTE]] = 1.2
                if geno == "Res" and plant:
                    eff[shared] += 1.8
                    eff[spec[line]] += 1.8
                for rep in (1, 2):
                    name = "%s-%s-%s-%d" % (line, "Par" if geno == "Par" else clone, treat, rep)
                    d[name] = base * 2 ** (eff + rng.normal(0, 0.12, n_genes))
                    meta.append(dict(sample=name, line=line, clone=clone if geno == "Res" else "Par", geno=geno, treat=treat, rep=rep))
        df = pd.DataFrame(d, index=genes)
        cols[line] = df
    raws = cols
    logs = {l: np.log2(raws[l] + 1) for l in raws}
    # Chronos: 5 BRAF lines + 60 others; flag 25 shared genes as dependencies, 10 control (unplanted) genes too
    models = ["B%d" % i for i in range(5)] + ["O%d" % i for i in range(60)]
    eff = pd.DataFrame(rng.normal(0, 0.15, (len(models), n_genes)), index=models, columns=["%s (%d)" % (g, i) for i, g in enumerate(genes)])
    dep_genes = list(range(40, 65)) + list(range(2000, 2010))
    eff.iloc[:5, dep_genes] -= 0.9
    dep = dependency_flags(eff, models[:5], models[5:], set())
    # drug table: 20 of the shared genes (a subset overlapping dependency genes) and 10 unrelated genes have drugs in two families
    rows = []
    for i in list(range(50, 70)) + list(range(3000, 3010)):
        for sc in ("GDSC2", "PRISM_secondary"):
            rows.append(dict(drug_key="K%d" % i, screen=sc, drug_name="drug%d" % i, target=genes[i]))
    tg = pd.DataFrame(rows)
    fam = pd.DataFrame(dict(family=["GDSC"], drug_key=["K50"], screen=["GDSC2"], entry=[""], drug_name=["drug50"], n_fg=[5], n_bg=[500],
                            theta=[0.7], delta=[0.3], q=[0.5], p_exact=[0.1], selective=[False]))
    st = pd.DataFrame(dict(screen=["GDSC2"], drug_name=["drug50"], theta=[0.8], stratum=["BRAF_V600"]))
    cnt = pd.DataFrame(rng.poisson(200 * base[:, None], (n_genes, 8)).astype(float), index=genes,
                       columns=["a_veh_%d" % i for i in range(4)] + ["a_dab_%d" % i for i in range(4)])
    cnt.loc[MAPK_OUTPUT, [c for c in cnt.columns if "dab" in c]] *= 0.25
    arms = {"ctrl_vehicle": [c for c in cnt.columns if "veh" in c], "ctrl_dabrafenib": [c for c in cnt.columns if "dab" in c]}
    return logs, raws, pd.DataFrame(meta), dep, drug_links(tg), gate_external(cnt, arms), tg, fam, st


def cmd_selftest():
    ok = 0

    def check(cond, msg):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + msg)
        if not cond:
            raise SystemExit("selftest failed: " + msg)
        ok += 1

    old = CFG["N_NULL"]
    CFG["N_NULL"] = 1000
    tmp = tempfile.mkdtemp()
    try:
        # 1 planted shared signal
        logs, raws, meta, dep, links, ext, tg, fam, st = _synthetic(1)
        s = analyse(logs, raws, meta, dep, links, ext, None, np.random.default_rng(5), os.path.join(tmp, "a"), tg, fam, st)
        check(s["gates"]["G1_integrity"]["pass"] and s["gates"]["G2_mapk_parental"]["pass"] and s["gates"]["G4_reproduction"]["pass"], "gates G1/G2/G4 pass on planted data")
        check(s["gates"]["G3_external"]["pass_"], "external gate G3 passes on planted data")
        shared = pd.read_csv(os.path.join(tmp, "a", "EXPLORATORY_candidates_up_shared_annotated.csv"))
        planted = set("G%04d" % i for i in range(40, 100))
        check(len(shared) == CFG["CAP"] or len(shared) < CFG["CAP"], "candidate list is capped at %d (got %d)" % (CFG["CAP"], len(shared)))
        check(len(set(shared.symbol) & planted) >= 50, "most planted shared genes recovered (%d/60)" % len(set(shared.symbol) & planted))
        check(s["join_tests"]["up_shared"]["a_dependency"]["p_one_sided"] < 0.01, "dependency enrichment detected in planted data")
        check(s["join_tests"]["up_shared"]["b_drug_linked"]["p_one_sided"] < 0.01, "drug-link enrichment detected in planted data")
        check(s["H1_cross_line_overlap"]["p_one_sided"] < 0.01, "cross-line overlap above chance in planted data")
        check(s["status"] == "SUPPORTED_EXPLORATORY", "status SUPPORTED_EXPLORATORY on planted data (got %s)" % s["status"])
        check(len(s["nominees_shared"]) <= CFG["MAX_NOMINEES"] and len(s["nominees_shared"]) >= 1, "1-%d nominees named" % CFG["MAX_NOMINEES"])
        # 2 no signal
        logs, raws, meta, dep, links, ext, tg, fam, st = _synthetic(2, plant=False)
        s0 = analyse(logs, raws, meta, dep, links, ext, None, np.random.default_rng(6), os.path.join(tmp, "b"), tg, fam, st, write=False)
        check(s0["status"] in ("UNINFORMATIVE", "NOT_SUPPORTED"), "no planted signal never gives SUPPORTED (got %s)" % s0["status"])
        # 2b planted shared signal but no dependency / drug links -> NOT_SUPPORTED (a real null result is reported as such)
        logs, raws, meta, dep, links, ext, tg, fam, st = _synthetic(1)
        dep2 = dep.copy()
        dep2["dep_flag"] = False
        s2b = analyse(logs, raws, meta, dep2, links.iloc[0:0], ext, None, np.random.default_rng(9), os.path.join(tmp, "e"), tg, fam, st, write=False)
        check(s2b["status"] == "NOT_SUPPORTED", "shared signal without any dependency/drug link gives NOT_SUPPORTED (got %s)" % s2b["status"])
        # 3 broken positive control -> uninformative
        logs, raws, meta, dep, links, ext, tg, fam, st = _synthetic(3, break_mapk=True)
        s3 = analyse(logs, raws, meta, dep, links, ext, None, np.random.default_rng(7), os.path.join(tmp, "c"), tg, fam, st, write=False)
        check(s3["status"] == "UNINFORMATIVE" and not s3["gates"]["G2_mapk_parental"]["pass"], "failed MAPK control gives UNINFORMATIVE")
        # 4 cap
        logs, raws, meta, dep, links, ext, tg, fam, st = _synthetic(4, n_shared_big=250, n_genes=6000)
        s4 = analyse(logs, raws, meta, dep, links, ext, None, np.random.default_rng(8), os.path.join(tmp, "d"), tg, fam, st)
        t4 = pd.read_csv(os.path.join(tmp, "d", "EXPLORATORY_candidates_up_shared_annotated.csv"))
        check(len(t4) == CFG["CAP"] and s4["n_pass_rule"]["up_shared"] >= 200, "cap enforced: %d passed the rule, %d listed" % (s4["n_pass_rule"]["up_shared"], len(t4)))
        # 5 unit checks of the conservative rule
        lg = pd.DataFrame({"a1": [3.0, 3.0, 1.0], "a2": [3.5, 2.0, 1.0], "b1": [1.0, 1.0, 1.2], "b2": [1.2, 1.5, 1.0]}, index=["x", "y", "z"])
        r = conservative_lfc(lg, ["a1", "a2"], ["b1", "b2"])
        check(r.loc["x", "cons_lfc"] > 1.7 and r.loc["y", "cons_lfc"] == 0.5 and r.loc["z", "cons_lfc"] == 0.0, "conservative log2FC = smallest replicate-pair difference, 0 if ranges overlap")
        # 6 matched null respects bins and excludes candidates
        bins = np.repeat(np.arange(5), 40)
        d, short = matched_null_sets(np.array([0, 1, 45, 90]), bins, 50, np.random.default_rng(1))
        check(all(bins[d[:, 0]] == 0) and all(bins[d[:, 2]] == 1) and not np.isin(d, [0, 1, 45, 90]).any(), "matched null keeps expression bins and excludes the candidates")
        # 7 prereg hash refusal
        global PREREG, PREREG_SHA
        o1, o2 = PREREG, PREREG_SHA
        PREREG, PREREG_SHA = os.path.join(tmp, "p.md"), os.path.join(tmp, "p.sha256.txt")
        open(PREREG, "w").write("x")
        refused = False
        try:
            check_prereg_hash("0" * 64)
        except SystemExit:
            refused = True
        check(refused, "refuses when the frozen hash file is missing")
        open(PREREG_SHA, "w").write(sha256(PREREG) + "  notes/x.md\n")
        refused = False
        try:
            check_prereg_hash("1" * 64)
        except SystemExit:
            refused = True
        check(refused, "refuses when the supplied hash differs")
        check_prereg_hash(sha256(PREREG))
        check(True, "accepts a matching hash")
        PREREG, PREREG_SHA = o1, o2
        # 8 duplicate-symbol handling
        df = pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0]})
        out, q = clean_symbols(df, ["a", "B", "b", "-"])
        check(list(out.index) == ["A"] and q["n_dup_rows_dropped"] == 2 and q["n_blank"] == 1, "duplicated and blank symbols are dropped and counted")
    finally:
        CFG["N_NULL"] = old
    print("SELFTEST OK (%d checks)" % ok)
    return 0


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", action="store_true")
    g.add_argument("--check", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256", default=None)
    a = ap.parse_args()
    if a.selftest:
        sys.exit(cmd_selftest())
    if a.check:
        sys.exit(1 if cmd_check() else 0)
    if not a.prereg_sha256:
        sys.exit("--run requires --prereg-sha256 <sha>")
    sys.exit(cmd_run(a.prereg_sha256))


if __name__ == "__main__":
    main()
