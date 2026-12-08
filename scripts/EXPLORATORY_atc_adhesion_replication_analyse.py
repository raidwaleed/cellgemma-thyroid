#!/usr/bin/env python3
"""EXPLORATORY cross-modality replication test of the post hoc ATC "adhesion" hint (RNAi, DEMETER2 / Novartis DRIVE).

Implements notes/PREREG_ATC_ADHESION_REPLICATION.md. Hypothesis-generating only. No clinical claim.

Modes (exactly one):
  --selftest [DIR]   synthetic data only; also prints a synthetic power table
  --check            verifies input files (sha256), line matching, counts and positive-control availability.
                     Reads only file headers, row labels and metadata tables. It does NOT read the score matrix
                     values and computes NO statistic for the hypothesis genes or the secondary set.
  --power            power of the decision rule from random NON-hypothesis, non-pathway genes only (reads values of
                     other genes; never the hypothesis genes or the secondary set)
  --run --prereg-sha256 HEX
                     the real test. Refuses unless HEX equals both the sha256 of the frozen
                     notes/PREREG_ATC_ADHESION_REPLICATION.md and the value in
                     notes/PREREG_ATC_ADHESION_REPLICATION.sha256.txt, and every data hash matches.

Run with:  python3 -I scripts/EXPLORATORY_atc_adhesion_replication_analyse.py --check
"""
import argparse
import gzip
import hashlib
import json
import math
import os
import re
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_adhesion_replication")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_ADHESION_REPLICATION.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_ADHESION_REPLICATION.sha256.txt")

# ----------------------------------------------------------------------------------------------
# Frozen configuration (mirrors the pre-registration)
# ----------------------------------------------------------------------------------------------
CFG = dict(
    SEED=20261401,
    ALPHA=0.05,             # both nulls must give one-sided p <= ALPHA
    FLOOR_PRIMARY=-0.10,    # primary set: observed set shift must be <= this (DEMETER2 units)
    FLOOR_SECONDARY=0.0,    # secondary set: shift must be < 0
    MIN_LINES_BELOW=2,      # of 3 ATC lines, at least this many individually below the reference by LINE_BELOW
    LINE_BELOW=-0.05,
    B_GENE=10000,           # gene-matched random sets
    B_LINE=10000,           # random line sets per line-null family
    B_POWER=5000,           # power simulation draws
    N_MEAN_BINS=20,
    N_SD_BINS=3,
    MIN_BIN=30,             # fewer pool genes than this in a (mean, sd) bin -> match on mean bin only
    DELTA_STAR=-0.20,       # reference true shift for the power statement
    POWER_MIN=0.50,         # below this the outcome "not replicated" cannot be declared (-> uninformative)
    PANESS_MEDIAN=-0.50,    # pool genes with reference median <= this are removed from the power pool
    G_POS_MEDIAN=-0.50,     # per ATC line, median Hart positive-control score must be <= this
    G_NEG_ABS=0.15,         # per ATC line, |median Hart negative-control score| must be <= this
    G_ONC_DELTA=-0.25,      # BRAF V600E / KRAS hotspot lines vs non-carriers (non-thyroid)
    G_ONC_P=0.001,
    G_ATC_BRAF_DELTA=-0.20,  # BRAF in the ATC lines vs non-carrier non-thyroid lines
)

DATA = {
    "scores": ("data/depmap_demeter2_fs6025238_drive/D2_DRIVE_gene_dep_scores.csv",
               "3f863c296188be1aa8a491ef5489b135a9bfd65266f05d0690225d20fc38254b"),
    "cl_data": ("data/depmap_demeter2_fs6025238_drive/D2_DRIVE_CL_data.csv",
                "c41be38026e570317978f89cebc28c14f803ffbf4b034e0865fa217cc71b5479"),
    "sample_info": ("data/depmap_demeter2_fs6025238_drive/sample_info.csv",
                    "8dcbd6da1e4858e7fa5b3910e8cf3feb1045a0c31a2e5d252eb3f2afe86dd036"),
    "mutations": ("data/depmap_demeter2_fs6025238_drive/CCLE_mutation_data.csv",
                  "386af8dc560d61a136554124504e8546eae4649962147bf8112ad339c9da7eaa"),
    "hart_pos": ("data/depmap_demeter2_fs6025238_drive/Hart-pos-controls.csv",
                 "d8ba38bab0200eee0fdeb287f3196ac362547b0492c9da80bc950b761ce016de"),
    "hart_neg": ("data/depmap_demeter2_fs6025238_drive/Hart-neg-controls.csv",
                 "0ec9832fe6068e6fcf3d18410faa5034debdbc057d5e11449b6e745eedfcf316"),
    "kegg": ("data/kegg_hsa04510_20261208/hsa04510.txt",
             "70ce4a735bc1ee223d69b0f16fce93962e298afc0360f8d86f58ae5feed5440b"),
}
# metadata used only for the independence audit in --check
AUDIT = {
    "screenmap24q4": ("data/depmap_24q4_CRISPRScreenMap/CRISPRScreenMap.csv",
                      "668347965c7d5283da79ef7b6d315951d0cf6c5313551305971e8eec9503b3be"),
    "model24q4": ("data/depmap_24q4_Model/Model.csv",
                  "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa"),
    "sanger_models": ("data/sanger_cmp_model_list_2026/model_list_latest.csv.gz",
                      "333affaa690c9f7e517467a6f78b00ffb418cb8449e2eb1cc5d93d85f7b0862e"),
    "score_replicates": ("data/depmap_projectscore_ceres_fs9116732/replicate_map.csv", "839275320b757c8b4f4fbea409a01902ad8c79cf5e089ef1be5dbf4deb65cefd"),
}

# Fixed by name (CCLE names in the DEMETER2 release). Hypothesis genes chosen post hoc from the discovery analysis.
ATC_LINES = ["8305C_THYROID", "8505C_THYROID", "BHT101_THYROID"]
THYROID_EXCLUDED_FROM_REFERENCE = ["8305C_THYROID", "8505C_THYROID", "BHT101_THYROID", "BCPAP_THYROID", "SW579_THYROID"]
HYPOTHESIS = {"FERMT2": 10979, "TLN1": 7094, "ITGB5": 3693, "PTK2": 5747}
SECONDARY_LABEL = "KEGG hsa04510 Focal adhesion (human), minus hypothesis genes, minus Hart positive controls"
DISCOVERY_THYROID_MODELIDS = ["ACH-000174", "ACH-000191", "ACH-001306", "ACH-001307", "ACH-001356", "ACH-001443",
                              "ACH-002041", "ACH-000456", "ACH-000716", "ACH-000903", "ACH-001528"]


def sha256_file(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def sym_of(label):
    return label.split(" (")[0]


def entrez_of(label):
    m = re.search(r"\((\d+)\)\s*$", label)
    return int(m.group(1)) if m else None


# ----------------------------------------------------------------------------------------------
# Core statistics
# ----------------------------------------------------------------------------------------------

def mwu_lower(a, b):
    """one-sided Mann-Whitney (a lower than b), exact scipy asymptotic."""
    return float(stats.mannwhitneyu(a, b, alternative="less", method="asymptotic").pvalue)


def make_bins(mean_ref, sd_ref, pool_mask, n_mean, n_sd):
    me = np.quantile(mean_ref[pool_mask], np.linspace(0, 1, n_mean + 1)[1:-1])
    sd = np.quantile(sd_ref[pool_mask], np.linspace(0, 1, n_sd + 1)[1:-1])
    mb = np.digitize(mean_ref, me)
    sb = np.digitize(sd_ref, sd)
    return mb, mb * n_sd + sb


def candidate_lists(mb, bins, pool_mask, min_bin):
    pool_idx = np.flatnonzero(pool_mask)
    by_bin, by_mean = {}, {}
    for i in pool_idx:
        by_bin.setdefault(int(bins[i]), []).append(i)
        by_mean.setdefault(int(mb[i]), []).append(i)
    by_bin = {k: np.array(v) for k, v in by_bin.items()}
    by_mean = {k: np.array(v) for k, v in by_mean.items()}

    def get(t):
        c = by_bin.get(int(bins[t]))
        if c is None or len(c) < min_bin:
            c = by_mean.get(int(mb[t]))
        return c
    return get


def gene_matched_null(delta_g, mb, bins, pool_mask, targets, B, rng, min_bin):
    """Mean per-gene shift of B random gene sets, each target gene replaced by a random pool gene with similar
    reference-line mean and SD. Uses only pool (non-target) genes."""
    get = candidate_lists(mb, bins, pool_mask, min_bin)
    acc = np.zeros(B)
    for t in targets:
        c = get(t)
        acc += delta_g[c[rng.integers(0, len(c), B)]]
    return acc / len(targets)


def line_null(Xnt, lineage_nt, gidx, n, kind, B, rng, geno_mask=None):
    """Mean per-gene shift (random n lines vs the remaining non-thyroid lines) over genes gidx."""
    Xg = Xnt[:, gidx].astype(np.float64)
    N = Xg.shape[0]
    tot = Xg.sum(0)
    if kind == "mixed":
        pool_sets = None
    elif kind == "lineage":
        levels = [l for l in pd.unique(lineage_nt) if (lineage_nt == l).sum() >= n]
        idx_by = {l: np.flatnonzero(lineage_nt == l) for l in levels}
    elif kind == "genotype":
        gpool = np.flatnonzero(geno_mask)
        if len(gpool) < n + 3:
            return None
    out = np.empty(B)
    for b in range(B):
        if kind == "mixed":
            idx = rng.choice(N, n, replace=False)
        elif kind == "lineage":
            l = levels[rng.integers(len(levels))]
            idx = rng.choice(idx_by[l], n, replace=False)
        else:
            idx = rng.choice(gpool, n, replace=False)
        s = Xg[idx].sum(0)
        out[b] = ((s / n) - (tot - s) / (N - n)).mean()
    return out


def pval_le(null, obs):
    return float((1 + np.sum(null <= obs)) / (len(null) + 1))


def evaluate_set(X, atc_rows, nt_rows, lineage_nt, geno_nt, targets, pool_mask, floor, cfg, rng, with_geno=True):
    """X: lines x genes (complete genes). targets: gene column indices. Returns dict of the pre-registered statistics."""
    n = len(atc_rows)
    Xnt = X[nt_rows]
    mean_ref = Xnt.mean(0, dtype=np.float64)
    sd_ref = Xnt.std(0, dtype=np.float64)
    mean_atc = X[atc_rows].mean(0, dtype=np.float64)
    delta_g = mean_atc - mean_ref
    mb, bins = make_bins(mean_ref, sd_ref, pool_mask, cfg["N_MEAN_BINS"], cfg["N_SD_BINS"])
    obs = float(delta_g[targets].mean())
    line_delta = [float((X[r, targets] - mean_ref[targets]).mean()) for r in atc_rows]
    null_gene = gene_matched_null(delta_g, mb, bins, pool_mask, targets, cfg["B_GENE"], rng, cfg["MIN_BIN"])
    nl = {k: line_null(Xnt, lineage_nt, targets, n, k, cfg["B_LINE"], rng, geno_nt if k == "genotype" else None)
          for k in (["mixed", "lineage"] + (["genotype"] if with_geno and geno_nt is not None else []))}
    res = dict(n_genes=int(len(targets)), shift_observed=obs, line_shifts=line_delta,
               n_lines_below=int(sum(d <= cfg["LINE_BELOW"] for d in line_delta)),
               p_gene_matched=pval_le(null_gene, obs),
               null_gene_q05=float(np.quantile(null_gene, 0.05)), null_gene_median=float(np.median(null_gene)))
    for k, v in nl.items():
        if v is None:
            res["p_line_" + k] = None
            continue
        res["p_line_" + k] = pval_le(v, obs)
        res["null_line_%s_q05" % k] = float(np.quantile(v, 0.05))
        res["null_line_%s_median" % k] = float(np.median(v))
    rule = (obs <= floor and obs < 0 and res["n_lines_below"] >= cfg["MIN_LINES_BELOW"]
            and res["p_gene_matched"] <= cfg["ALPHA"] and res["p_line_lineage"] <= cfg["ALPHA"])
    res["rule_met"] = bool(rule)
    if res.get("p_line_genotype") is not None:
        res["also_significant_vs_BRAF_V600E_coherent_null"] = bool(res["p_line_genotype"] <= cfg["ALPHA"])
    return res


def power_null(X, nt_rows, lineage_nt, pool_mask, n_lines, n_genes, B, rng):
    """Noise of the set-level shift when 'n_genes' random pool genes and 'n_lines' random lineage-coherent
    non-thyroid lines are used. Uses only pool genes (never hypothesis or pathway genes)."""
    Xnt = X[nt_rows]
    pool = np.flatnonzero(pool_mask)
    levels = [l for l in pd.unique(lineage_nt) if (lineage_nt == l).sum() >= n_lines]
    idx_by = {l: np.flatnonzero(lineage_nt == l) for l in levels}
    N = Xnt.shape[0]
    out = np.empty(B)
    for b in range(B):
        g = rng.choice(pool, n_genes, replace=False)
        l = levels[rng.integers(len(levels))]
        idx = rng.choice(idx_by[l], n_lines, replace=False)
        Xg = Xnt[:, g].astype(np.float64)
        s = Xg[idx].sum(0)
        out[b] = ((s / n_lines) - (Xg.sum(0) - s) / (N - n_lines)).mean()
    return out


def power_at(pnull, delta_star, floor, alpha=0.05):
    """Power of the decision rule when the true shift is delta_star: critical value c = min(floor, empirical alpha
    quantile of the noise distribution), noise centred at its median."""
    c = min(floor, float(np.quantile(pnull, alpha)))
    return float(np.mean(delta_star + (pnull - np.median(pnull)) <= c)), c


# ----------------------------------------------------------------------------------------------
# Gates (positive controls)
# ----------------------------------------------------------------------------------------------

def run_gates(X, genes, lines, atc_rows, nt_rows, braf_nt, kras_nt, hart_pos_idx, hart_neg_idx, cfg):
    rows = []
    gpos = {g: i for i, g in enumerate(genes)}
    for r in atc_rows:
        mp = float(np.median(X[r, hart_pos_idx]))
        mn = float(np.median(X[r, hart_neg_idx]))
        rows.append(dict(gate="G1_line_quality", subject=lines[r], value=mp, value2=mn,
                         passed=bool(mp <= cfg["G_POS_MEDIAN"] and abs(mn) <= cfg["G_NEG_ABS"])))
    for gene, carriers, label in [("BRAF", braf_nt, "G2_BRAF_V600E_pancancer"), ("KRAS", kras_nt, "G3_KRAS_hotspot_pancancer")]:
        gi = gpos.get(gene)
        if gi is None or carriers.sum() < 5:
            rows.append(dict(gate=label, subject=gene, value=None, value2=None, passed=False))
            continue
        a = X[nt_rows][carriers][:, gi]
        b = X[nt_rows][~carriers][:, gi]
        d = float(a.mean() - b.mean())
        p = mwu_lower(a, b)
        rows.append(dict(gate=label, subject="%s n=%d" % (gene, int(carriers.sum())), value=d, value2=p,
                         passed=bool(d <= cfg["G_ONC_DELTA"] and p <= cfg["G_ONC_P"])))
    gi = gpos.get("BRAF")
    if gi is None:
        rows.append(dict(gate="G4_BRAF_in_ATC_lines", subject="BRAF", value=None, value2=None, passed=False))
    else:
        d = float(X[atc_rows, gi].mean() - X[nt_rows][~braf_nt][:, gi].mean())
        rows.append(dict(gate="G4_BRAF_in_ATC_lines", subject="BRAF", value=d, value2=None,
                         passed=bool(d <= cfg["G_ATC_BRAF_DELTA"])))
    g = pd.DataFrame(rows)
    return g, bool(g.passed.all())


def decide(gates_ok, all_genes_present, primary, power, cfg):
    if not gates_ok:
        return "UNINFORMATIVE (positive-control gate failed)"
    if not all_genes_present:
        return "UNINFORMATIVE (a hypothesis gene is not testable)"
    if primary["rule_met"]:
        return "REPLICATED"
    if power >= cfg["POWER_MIN"]:
        return "NOT REPLICATED"
    return "UNINFORMATIVE (rule not met and power at the reference shift below %.2f)" % cfg["POWER_MIN"]


# ----------------------------------------------------------------------------------------------
# Real data
# ----------------------------------------------------------------------------------------------

def verify_hashes(table, keys=None):
    for k, (rel, want) in table.items():
        if keys is not None and k not in keys:
            continue
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p):
            sys.exit("missing input file: " + rel)
        if want is not None:
            got = sha256_file(p)
            if got != want:
                sys.exit("sha256 mismatch for %s: %s != %s" % (rel, got, want))


def parse_kegg(path):
    t = open(path).read()
    g = t.split("\nGENE", 1)[1]
    g = re.split(r"\n[A-Z]{3,}\s", g, maxsplit=1)[0]
    g = "GENE" + g
    return sorted(set(re.findall(r"^\s*(?:GENE)?\s*\d+\s+([A-Za-z0-9\-\.]+);", g, re.M)))


def read_labels_only(path):
    """Header (line names) and first column (gene labels) of the score matrix, without reading any score."""
    hdr = pd.read_csv(path, nrows=0).columns.tolist()
    lines = hdr[1:]
    genes = pd.read_csv(path, usecols=[0]).iloc[:, 0].astype(str).tolist()
    return lines, genes


def load_meta():
    si = pd.read_csv(os.path.join(ROOT, DATA["sample_info"][0])).set_index("CCLE_ID")
    mut = pd.read_csv(os.path.join(ROOT, DATA["mutations"][0]),
                      usecols=["Hugo_Symbol", "Tumor_Sample_Barcode", "Protein_Change"], low_memory=False)
    hp = pd.read_csv(os.path.join(ROOT, DATA["hart_pos"][0]))["Gene_Symbol"].astype(str).tolist()
    hn = pd.read_csv(os.path.join(ROOT, DATA["hart_neg"][0]))["Gene_Symbol"].astype(str).tolist()
    return si, mut, hp, hn


def genotype_sets(mut, lines):
    ln = set(lines)
    m = mut[mut.Tumor_Sample_Barcode.isin(ln)]
    braf = set(m[(m.Hugo_Symbol == "BRAF") & (m.Protein_Change.astype(str) == "p.V600E")].Tumor_Sample_Barcode)
    kras = set(m[(m.Hugo_Symbol == "KRAS") & m.Protein_Change.astype(str).str.match(r"^p\.[GQ](12|13|61)")].Tumor_Sample_Barcode)
    return braf, kras


def do_check():
    verify_hashes(DATA)
    verify_hashes(AUDIT)
    info = {}
    lines, gene_labels = read_labels_only(os.path.join(ROOT, DATA["scores"][0]))
    si, mut, hp, hn = load_meta()
    info["n_lines"] = len(lines)
    info["n_gene_rows"] = len(gene_labels)
    info["lines_unique"] = len(set(lines)) == len(lines)
    thy = [l for l in lines if si.loc[l, "disease"] == "thyroid"]
    info["thyroid_lines_in_matrix"] = thy
    info["atc_lines_found"] = [l for l in ATC_LINES if l in lines]
    info["atc_all_found"] = len(info["atc_lines_found"]) == 3
    info["excluded_thyroid_lines_found"] = [l for l in THYROID_EXCLUDED_FROM_REFERENCE if l in lines]
    info["thyroid_set_equals_expected"] = sorted(thy) == sorted(THYROID_EXCLUDED_FROM_REFERENCE)
    nt = [l for l in lines if l not in THYROID_EXCLUDED_FROM_REFERENCE]
    info["n_reference_lines"] = len(nt)
    lin = si.loc[nt, "disease"]
    info["n_lineages_with_ge3_reference_lines"] = int((lin.value_counts() >= 3).sum())
    braf, kras = genotype_sets(mut, lines)
    info["braf_v600e_lines_total"] = len(braf)
    info["braf_v600e_thyroid_lines"] = sorted(braf & set(THYROID_EXCLUDED_FROM_REFERENCE))
    info["braf_v600e_nonthyroid_lines"] = len(braf - set(THYROID_EXCLUDED_FROM_REFERENCE))
    info["atc_lines_all_BRAF_V600E_in_mutation_table"] = all(l in braf for l in ATC_LINES)
    info["kras_hotspot_nonthyroid_lines"] = len(kras - set(THYROID_EXCLUDED_FROM_REFERENCE))
    labs = {sym_of(g): g for g in gene_labels}
    info["controls_BRAF_KRAS_rows_present"] = ("BRAF" in labs and "KRAS" in labs)
    info["hart_pos_listed"] = len(hp)
    info["hart_pos_rows_present"] = int(sum(g in labs for g in hp))
    info["hart_neg_listed"] = len(hn)
    info["hart_neg_rows_present"] = int(sum(g in labs for g in hn))
    info["hypothesis_gene_rows_present_with_expected_entrez"] = {g: (g in labs and entrez_of(labs[g]) == e) for g, e in HYPOTHESIS.items()}
    kegg = parse_kegg(os.path.join(ROOT, DATA["kegg"][0]))
    info["kegg_hsa04510_n_genes"] = len(kegg)
    sec = [g for g in kegg if g not in HYPOTHESIS and g not in set(hp)]
    info["secondary_set_size_after_exclusions"] = len(sec)
    info["secondary_set_rows_present"] = int(sum(g in labs for g in sec))
    info["note_values"] = "score values were not read in --check; per-gene completeness is evaluated in --run"
    # independence audit (metadata only)
    sm = pd.read_csv(os.path.join(ROOT, AUDIT["screenmap24q4"][0]))
    d = sm[sm.ModelID.isin(DISCOVERY_THYROID_MODELIDS)]
    libs = d.ScreenID.str.extract(r"\.([A-Z]+\d+)$")[0]
    info["discovery_thyroid_models_with_screens"] = int(d.ModelID.nunique())
    info["discovery_thyroid_screens_total"] = int(len(d))
    info["discovery_thyroid_screen_library_codes"] = libs.value_counts().to_dict()
    info["models_24q4_with_any_KY_screen"] = int(sm[sm.ScreenID.str.contains(r"\.KY")].ModelID.nunique())
    info["discovery_thyroid_models_with_KY_screen"] = int(d[d.ScreenID.str.contains(r"\.KY")].ModelID.nunique())
    sg = pd.read_csv(os.path.join(ROOT, AUDIT["sanger_models"][0]))
    sgt = sg[sg.tissue.astype(str).str.contains("hyroid", case=False)]
    info["sanger_models_with_crispr_ko_data_total"] = int((sg.crispr_ko_data == True).sum())
    info["sanger_thyroid_models"] = int(len(sgt))
    info["sanger_thyroid_models_with_crispr_ko_data"] = int((sgt.crispr_ko_data == True).sum())
    rm = pd.read_csv(os.path.join(ROOT, AUDIT["score_replicates"][0]))
    mdl = pd.read_csv(os.path.join(ROOT, AUDIT["model24q4"][0])).set_index("ModelID")
    thyroid_ids = set(mdl.index[mdl.OncotreeLineage == "Thyroid"])
    info["project_score_ceres_lines"] = int(rm.DepMap_ID.nunique())
    info["project_score_ceres_thyroid_lines"] = int(len(set(rm.DepMap_ID) & thyroid_ids))
    print(json.dumps(info, indent=2, default=str))
    ok = (info["atc_all_found"] and info["thyroid_set_equals_expected"] and info["controls_BRAF_KRAS_rows_present"]
          and all(info["hypothesis_gene_rows_present_with_expected_entrez"].values())
          and info["braf_v600e_nonthyroid_lines"] >= 10 and info["kras_hotspot_nonthyroid_lines"] >= 10)
    print("CHECK " + ("OK" if ok else "PROBLEM") + ": no statistic computed for the hypothesis genes or the secondary set")
    return 0 if ok else 1


def load_matrix():
    S = pd.read_csv(os.path.join(ROOT, DATA["scores"][0]), index_col=0)
    S = S.T  # lines x genes
    labels = S.columns.astype(str).tolist()
    syms = [sym_of(c) for c in labels]
    assert len(set(syms)) == len(syms), "duplicate gene symbols"
    return S.index.astype(str).to_numpy(), np.array(syms), S.to_numpy(dtype=np.float32), labels


def prepare(include_values=True):
    si, mut, hp, hn = load_meta()
    lines, syms, X, labels = load_matrix()
    complete = ~np.isnan(X).any(0)
    kegg = parse_kegg(os.path.join(ROOT, DATA["kegg"][0]))
    lin = np.array([si.loc[l, "disease"] for l in lines])
    atc_rows = np.array([int(np.flatnonzero(lines == l)[0]) for l in ATC_LINES])
    nt_mask = ~np.isin(lines, THYROID_EXCLUDED_FROM_REFERENCE)
    nt_rows = np.flatnonzero(nt_mask)
    braf, kras = genotype_sets(mut, lines)
    braf_nt = np.array([l in braf for l in lines[nt_rows]])
    kras_nt = np.array([l in kras for l in lines[nt_rows]])
    return dict(lines=lines, syms=syms, X=X, complete=complete, kegg=kegg, hp=hp, hn=hn, lin=lin, atc_rows=atc_rows,
                nt_rows=nt_rows, braf_nt=braf_nt, kras_nt=kras_nt)


def do_run(prereg_sha):
    if not os.path.exists(PREREG_SHA):
        sys.exit("refusing to run: %s does not exist (the reviewer has not frozen the pre-registration)" % PREREG_SHA)
    if not os.path.exists(PREREG):
        sys.exit("refusing to run: pre-registration file missing")
    want = open(PREREG_SHA).read().split()[0].strip().lower()
    if not (prereg_sha and prereg_sha.lower() == want == sha256_file(PREREG)):
        sys.exit("refusing to run: --prereg-sha256 must equal the value in the .sha256.txt file and the sha256 of the .md")
    verify_hashes(DATA)
    P = prepare()
    syms, X = P["syms"], P["X"]
    gi = {s: i for i, s in enumerate(syms)}
    rng = np.random.default_rng(CFG["SEED"])
    hp_idx = np.array([gi[g] for g in P["hp"] if g in gi and P["complete"][gi[g]]])
    hn_idx = np.array([gi[g] for g in P["hn"] if g in gi and P["complete"][gi[g]]])
    gates, gates_ok = run_gates(X, syms, P["lines"], P["atc_rows"], P["nt_rows"], P["braf_nt"], P["kras_nt"], hp_idx, hn_idx, CFG)
    hyp = [g for g in HYPOTHESIS if g in gi and P["complete"][gi[g]]]
    all_present = len(hyp) == len(HYPOTHESIS)
    hyp_idx = np.array([gi[g] for g in hyp])
    sec_syms = [g for g in P["kegg"] if g not in HYPOTHESIS and g not in set(P["hp"]) and g in gi and P["complete"][gi[g]]]
    sec_idx = np.array([gi[g] for g in sec_syms])
    excl = np.zeros(len(syms), dtype=bool)
    for g in list(HYPOTHESIS) + P["kegg"] + list(P["hp"]):
        if g in gi:
            excl[gi[g]] = True
    pool = P["complete"] & ~excl
    lin_nt = P["lin"][P["nt_rows"]]
    geno_nt = P["braf_nt"]
    os.makedirs(OUT, exist_ok=True)
    gates.to_csv(os.path.join(OUT, "gates.csv"), index=False, float_format="%.6g")
    # power from non-hypothesis, non-pathway, non-pan-essential-like pool genes
    ref_med = np.median(X[P["nt_rows"]], axis=0)
    ppool = pool & (ref_med > CFG["PANESS_MEDIAN"])
    pn = power_null(X, P["nt_rows"], lin_nt, ppool, 3, len(hyp_idx) if len(hyp_idx) else 4, CFG["B_POWER"], rng)
    pw, crit = power_at(pn, CFG["DELTA_STAR"], CFG["FLOOR_PRIMARY"])
    summary = dict(config=CFG, prereg_sha256=prereg_sha, gates_all_pass=gates_ok, hypothesis_genes_testable=hyp,
                   power_at_delta_star=pw, power_critical_value=crit, secondary_set=SECONDARY_LABEL, secondary_n=len(sec_idx),
                   n_reference_lines=int(len(P["nt_rows"])))
    primary = None
    if all_present and len(hyp_idx):
        primary = evaluate_set(X, P["atc_rows"], P["nt_rows"], lin_nt, geno_nt, hyp_idx, pool, CFG["FLOOR_PRIMARY"], CFG, rng)
        per_gene = pd.DataFrame(dict(gene=hyp, shift=[float(X[P["atc_rows"], g].mean() - X[P["nt_rows"], g].mean()) for g in hyp_idx]))
        per_gene.to_csv(os.path.join(OUT, "primary_per_gene_descriptive.csv"), index=False, float_format="%.6g")
        summary["primary"] = primary
    sec = None
    if len(sec_idx) >= 20:
        sec = evaluate_set(X, P["atc_rows"], P["nt_rows"], lin_nt, geno_nt, sec_idx, pool, CFG["FLOOR_SECONDARY"], CFG, rng)
        summary["secondary"] = sec
    verdict = decide(gates_ok, all_present, primary or dict(rule_met=False), pw, CFG)
    summary["verdict_primary"] = verdict
    summary["secondary_status"] = ("descriptive only (primary not replicated)" if verdict != "REPLICATED" else
                                   ("supports" if (sec and sec["rule_met"]) else "does not support"))
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print("RUN COMPLETE:", verdict, "| see", OUT)
    return 0


def do_power():
    verify_hashes(DATA)
    P = prepare()
    syms, X = P["syms"], P["X"]
    gi = {s: i for i, s in enumerate(syms)}
    excl = np.zeros(len(syms), dtype=bool)
    for g in list(HYPOTHESIS) + P["kegg"] + list(P["hp"]):
        if g in gi:
            excl[gi[g]] = True
    ref_med = np.median(X[P["nt_rows"]], axis=0)
    ppool = P["complete"] & ~excl & (ref_med > CFG["PANESS_MEDIAN"])
    rng = np.random.default_rng(CFG["SEED"] + 1)
    pn = power_null(X, P["nt_rows"], P["lin"][P["nt_rows"]], ppool, 3, 4, CFG["B_POWER"], rng)
    print("noise SD of the 4-gene, 3-line shift (random non-hypothesis genes):", round(float(pn.std()), 4))
    for d in (-0.10, -0.15, -0.20, -0.30, -0.40):
        pw, c = power_at(pn, d, CFG["FLOOR_PRIMARY"])
        print("true shift %.2f -> power %.3f (critical value %.3f)" % (d, pw, c))
    return 0


# ----------------------------------------------------------------------------------------------
# Synthetic self-test
# ----------------------------------------------------------------------------------------------

def make_synthetic(seed, sigma, shift, n_lin=20, per_lin=20, G=1500, n_sec=20, rho_sec=1.0):
    rng = np.random.default_rng(seed)
    N = n_lin * per_lin + 3
    mu = rng.normal(-0.10, 0.20, G)
    sd = sigma * np.exp(rng.normal(0, 0.3, G))
    lin_names = np.repeat([f"L{i}" for i in range(n_lin)], per_lin)
    lin_eff = rng.normal(0, 0.5 * sigma, (n_lin, G))
    X = np.empty((N, G), dtype=np.float32)
    X[:-3] = mu + lin_eff[np.repeat(np.arange(n_lin), per_lin)] + rng.normal(0, 1, (N - 3, G)) * sd
    X[-3:] = mu + lin_eff[0] * 0 + rng.normal(0, 1, (3, G)) * sd
    if shift:
        X[-3:, :4] += shift
        X[-3:, 4:4 + n_sec] += shift * rho_sec
    atc = np.array([N - 3, N - 2, N - 1])
    nt = np.arange(N - 3)
    return X, atc, nt, lin_names


def sim_cell(shift, sigma, trials, cfg, seed0, sec_shift=0.0):
    rej_p, rej_s = 0, 0
    for t in range(trials):
        X, atc, nt, lin = make_synthetic(seed0 + t, sigma, shift)
        pool = np.ones(X.shape[1], dtype=bool)
        pool[:24] = False
        rng = np.random.default_rng(seed0 * 7 + t)
        r = evaluate_set(X, atc, nt, lin, None, np.arange(4), pool, cfg["FLOOR_PRIMARY"], cfg, rng, with_geno=False)
        rej_p += int(r["rule_met"])
    return rej_p / trials


def selftest(outdir):
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + msg)
        ok = ok and bool(cond)

    cfg = dict(CFG)
    cfg.update(B_GENE=1500, B_LINE=600, B_POWER=1500)
    # 1. matching: matched null is centred near the observed distribution of random sets
    X, atc, nt, lin = make_synthetic(1, 0.25, 0.0)
    pool = np.ones(X.shape[1], dtype=bool)
    pool[:24] = False
    rng = np.random.default_rng(0)
    mean_ref = X[nt].mean(0)
    mb, bins = make_bins(mean_ref, X[nt].std(0), pool, cfg["N_MEAN_BINS"], cfg["N_SD_BINS"])
    delta_g = X[atc].mean(0) - mean_ref
    ng = gene_matched_null(delta_g, mb, bins, pool, np.arange(4), 3000, rng, cfg["MIN_BIN"])
    check(abs(np.median(ng)) < 0.05, "gene-matched null centred near 0 on noise (median %.3f)" % np.median(ng))
    # 2. line-null kinds run and are centred
    nl = line_null(X[nt], lin, np.arange(4), 3, "lineage", 400, rng)
    check(abs(np.median(nl)) < 0.05 and len(nl) == 400, "lineage-coherent line null centred (median %.3f)" % np.median(nl))
    # 3. size under the null
    size = sim_cell(0.0, 0.25, 120, cfg, 1000)
    check(size <= 0.09, "type-I rate under no effect (sigma 0.25): %.3f (alpha 0.05, 120 trials)" % size)
    # 4. planted effect detected
    pw = sim_cell(-0.40, 0.25, 60, cfg, 2000)
    check(pw >= 0.8, "planted shift -0.40 detected (power %.2f)" % pw)
    # 5. gates fire
    G, N = 300, 120
    rng = np.random.default_rng(3)
    Xs = rng.normal(0, 0.1, (N, G)).astype(np.float32)
    genes = [f"G{i}" for i in range(G)]
    genes[0], genes[1] = "BRAF", "KRAS"
    atc_rows = np.array([N - 3, N - 2, N - 1])
    nt_rows = np.arange(N - 3)
    braf_nt = np.zeros(N - 3, dtype=bool); braf_nt[:20] = True
    kras_nt = np.zeros(N - 3, dtype=bool); kras_nt[20:40] = True
    Xs[:, 2:22] -= 1.0       # Hart-positive-like block
    Xs[np.ix_(np.flatnonzero(braf_nt), [0])] -= 0.8
    Xs[np.ix_(np.flatnonzero(kras_nt), [1])] -= 0.8
    Xs[atc_rows, 0] -= 0.8
    lines = np.array([f"L{i}" for i in range(N)])
    pos = np.arange(2, 22); neg = np.arange(22, 60)
    g, okg = run_gates(Xs, genes, lines, atc_rows, nt_rows, braf_nt, kras_nt, pos, neg, cfg)
    check(okg, "gates pass on planted controls")
    Xb = Xs.copy(); Xb[np.ix_(np.flatnonzero(braf_nt), [0])] += 0.8
    _, okb = run_gates(Xb, genes, lines, atc_rows, nt_rows, braf_nt, kras_nt, pos, neg, cfg)
    check(not okb, "gate fires when the BRAF control is removed")
    # 6. verdict logic
    d = lambda ok_, gates, pres, pw_: decide(gates, pres, dict(rule_met=ok_), pw_, cfg)
    check(d(True, False, True, 0.9).startswith("UNINFORMATIVE"), "failed gate -> uninformative even if rule met")
    check(d(True, True, True, 0.1) == "REPLICATED", "rule met -> replicated")
    check(d(False, True, True, 0.7) == "NOT REPLICATED", "rule not met, adequate power -> not replicated")
    check(d(False, True, True, 0.2).startswith("UNINFORMATIVE"), "rule not met, low power -> uninformative")
    # 7. refusal without a frozen sha file (the real file must not exist before the reviewer freezes)
    if not os.path.exists(PREREG_SHA):
        try:
            do_run("0" * 64)
            check(False, "run must refuse without a sha256.txt")
        except SystemExit as e:
            check("refusing" in str(e), "--run refuses when the .sha256.txt file is absent")
    # 8. KEGG parser on the frozen copy (if present)
    kp = os.path.join(ROOT, DATA["kegg"][0])
    if os.path.exists(kp):
        k = parse_kegg(kp)
        check(150 < len(k) < 260, "KEGG parser returns a plausible gene count (%d)" % len(k))
    # 9. synthetic power table (noise sigma = per-gene, per-line SD in DEMETER2-like units, ASSUMED)
    print("\nSynthetic power of the full rule (3 ATC lines vs 400 reference lines, 4 genes shifted equally, 100 trials/cell,")
    print("B_GENE=%d, B_LINE=%d):" % (cfg["B_GENE"], cfg["B_LINE"]))
    print("sigma \\ true shift " + " ".join("%6.2f" % s for s in (0.0, -0.10, -0.20, -0.30, -0.40)))
    for sg in (0.15, 0.25, 0.35):
        row = [sim_cell(s, sg, 100, cfg, 5000 + int(1000 * sg)) for s in (0.0, -0.10, -0.20, -0.30, -0.40)]
        print("   %.2f           " % sg + " ".join("%6.2f" % r for r in row))
    print("SELFTEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--power", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    a = ap.parse_args()
    if a.selftest is not None:
        d = a.selftest or tempfile.mkdtemp(prefix="atcadh_selftest_")
        sys.exit(selftest(d))
    if a.check:
        sys.exit(do_check())
    if a.power:
        sys.exit(do_power())
    if a.run:
        sys.exit(do_run(a.prereg_sha256))


if __name__ == "__main__":
    main()
