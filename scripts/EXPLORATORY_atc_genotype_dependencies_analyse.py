#!/usr/bin/env python3
"""EXPLORATORY genotype-defined CRISPR-dependency analysis implementing notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md.

Hypothesis-generating only. No clinical or therapeutic claim. Public data, CPU, $0.

Modes (exactly one):
  --selftest [DIR]        synthetic data only; writes nothing outside DIR (default: temp dir)
  --check                 real inputs: sha256, matrix shape, line membership, genotype calls, class sizes, admission rule,
                          thyroid carriers, positive-control gene availability. Reads NO Chronos value in any class contrast
                          (the effect matrix is read only to find which genes have no missing value). Writes design tables.
  --power                 synthetic power on synthetic Chronos values (real class label structure = metadata only)
  --plumbing [DIR]        real genotype/lineage METADATA with the Chronos matrix REPLACED BY RANDOM NOISE (plus planted
                          control effects); exercises the whole --run code path. No real Chronos value is used.
  --run --prereg-sha256 HEX
                          the real analysis. Refuses unless HEX equals the sha256 of notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md
                          AND equals the content of notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.sha256.txt, and the data hashes match.

Run with:  python3 -I scripts/EXPLORATORY_atc_genotype_dependencies_analyse.py --check
Expected --run time on 4 CPU cores / 15 GB: roughly 10-20 minutes (loading ~4 min, 5 classes x 2000 label permutations).
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy import special

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_genotype_dependencies")
DESIGN = os.path.join(OUT, "design_inputs")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_GENOTYPE_DEPENDENCIES.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_GENOTYPE_DEPENDENCIES.sha256.txt")

# ----------------------------------------------------------------------------------------------
# Frozen configuration
# ----------------------------------------------------------------------------------------------
CFG = dict(
    # class admission (section 4 of the pre-registration)
    MIN_PATIENT_FREQ=0.05,        # pooled ATC patient frequency, point estimate
    MIN_PATIENT_ASSESSABLE=30,    # pooled patients in whom every component was assessable
    MIN_IN=25,                    # non-thyroid DepMap lines in class (with CRISPR data)
    MIN_REF=300,                  # non-thyroid DepMap lines clearly outside class
    MIN_W=25.0,                   # effective n  W = sum_l n1_l n0_l / (n1_l + n0_l)  (SE of the adjusted delta <= 0.06 at SD 0.30)
    MIN_LINEAGES=4,               # lineages with >= 2 in-class and >= 2 reference lines
    MAX_CLASSES=6,
    # genotype calls
    CN_DEL=0.20,                  # relative copy number (2**log2value - 1) <= this: homozygous-deletion-like (MUT)
    CN_WT=0.60,                   # >= this: clearly not deleted (WT); in between: ambiguous
    # statistic and rule
    DELTA_MAX=-0.25,              # lineage-adjusted delta must be <= this
    Q_MAX=0.05,                   # BH over all complete genes, one-sided
    MEAN_IN_MAX=-0.40,            # unadjusted mean Chronos of the in-class lines (informative lineages)
    LOLO_MAX=-0.15,               # leave-one-lineage-out worst adjusted delta
    DISEASE_MAX=-0.15,            # adjusted delta with OncotreePrimaryDisease strata
    PANESS_MEDIAN=-0.50,
    # gates
    G1_STRONG=-0.30,              # BRAF, KRAS, NRAS
    G1_MODERATE=-0.15,            # PRMT5, MAT2A, MDM2 (reverse)
    G2_OWN_DRIVER=-0.50,
    # nominees
    CAP_PER_CLASS=10,
    CAP_TOTAL=30,
    # null
    N_NULL=2000,
    NULL_P=0.01,                  # 0.05 / 5 classes
    SEED=20261401,
    # thyroid held-out consistency
    MIN_CARRIERS=3,
    CONSIST_FRAC=2.0 / 3.0,
    CONSIST_MARGIN=0.125,
)

DATA = {
    "effect": ("data/depmap_24q4_CRISPRGeneEffect/CRISPRGeneEffect.csv", "3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b"),
    "model": ("data/depmap_24q4_Model/Model.csv", "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa"),
    "mutations": ("data/depmap_24q4_OmicsSomaticMutations/OmicsSomaticMutations.csv", "92e86ab6a8457ef99908daf2a2c82d9529320e23cd6c6b7adc128adc1e0f41c8"),
    "cn": ("data/depmap_24q4_OmicsCNGene/OmicsCNGene.csv", "4851d3e939d48837a39a0f01294deb90fa507a85703586a927b77474f999134c"),
    "common_inferred": ("data/depmap_24q4_CRISPRInferredCommonEssentials/CRISPRInferredCommonEssentials.csv", "0352de5335ae3bf72250dd136d1b0df87a6b72f653df34c2560cce17c0e7d928"),
    "common_controls": ("data/depmap_24q4_AchillesCommonEssentialControls/AchillesCommonEssentialControls.csv", "a1a48ad516011c521b1981769e2f78de84d1410371f8517a7428349be6e6b98a"),
    "synlethdb_sl": ("data/synlethdb3_zenodo22843223/Human.SL.detailed.tsv", "237e72316d53f81b155a40a6bed5217091a8dc36e98f15811bd26315e7a47c85"),
    "patient_freq": ("results/EXPLORATORY_atc_genotype_dependencies/design_inputs/patient_frequencies.csv", "125e32c564872ce248064aa4584695efebcb3af672ca647b0ceaa6f5c2fa1dbb"),
    "drug_target": ("results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_drug_target_table.csv", "6a7aee05c3a890c7c3204c14b0b38cfcfff47a333ddbb72f04f096a5ad937ce7"),
    "family_calls_atc": ("results/EXPLORATORY_atc_drug_sensitivity/EXPLORATORY_family_calls_ATC.csv", "bc9108e66060451e4a08e868db66908e877a08421c8edc977ead2ec3bc1fe6db"),
}
# files read only after the pre-registration is frozen (--run) are listed here; --check hashes the rest
RUN_ONLY = {"drug_target", "family_calls_atc"}

THYROID_LINES = {
    "CAL-62": "ACH-000174", "BHT-101": "ACH-000191", "8305C": "ACH-001306", "8505C": "ACH-001307", "MB-1": "ACH-001356",
    "ASH-3": "ACH-001443", "HOTHC": "ACH-002041", "B-CPAP": "ACH-000456", "TT2609-C02": "ACH-000716", "FTC-133": "ACH-000903",
    "IHH-4": "ACH-001528",
}
ATC = ["CAL-62", "BHT-101", "8305C", "8505C", "MB-1", "ASH-3", "HOTHC"]

# ----------------------------------------------------------------------------------------------
# Genotype components and candidate classes (patient side: scripts/EXPLORATORY_atc_genotype_cohort_frequencies.py)
# ----------------------------------------------------------------------------------------------
# state per (line, component): 1 = altered (MUT), 0 = clearly wild-type, -1 = ambiguous / not callable
CLASS_COMPONENTS = {
    "C1_BRAF_V600E_and_TP53mut": ["BRAF_V600E", "TP53"],
    "C2_RAS_hotspot_and_TP53mut": ["RAS_HOT", "TP53"],
    "C3_CDKN2A_MTAP_codeleted": ["CDKN2A_DEL", "MTAP_DEL"],
    "C4_TP53mut_and_TERTprom": ["TP53", "TERT_PROM"],
    "C5_PI3K_axis_loss_or_activation": ["PI3K_AXIS"],
    "C6_SWI_SNF_loss": ["SWISNF_LOSS"],
    "C7_NF2_loss": ["NF2_LOSS"],
}
SWISNF = ["ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1"]
RAS_RE = re.compile(r"^p\.(G12|G13|Q61)[A-Z*]")
PIK3CA_RE = re.compile(r"^p\.(E542|E545|H1047)")
TERT_HG38 = (1295113, 1295135)       # C228T, C250T in hg38 (DepMap 24Q4 coordinates)

# Prior art (fixed named list; the preparer's recollection of widely reported genotype-selective dependencies; not verified
# against primary literature in the preparation session; the reviewer verifies at freeze). A hit in this list is labelled KNOWN.
PRIOR_ART = {
    "C1_BRAF_V600E_and_TP53mut": ["BRAF", "MAP2K1", "MAPK1", "MAPK3", "RAF1", "SHOC2"],
    "C2_RAS_hotspot_and_TP53mut": ["KRAS", "NRAS", "HRAS", "RAF1", "SHOC2", "SOS1", "PTPN11", "MAP2K1", "MAPK1"],
    "C3_CDKN2A_MTAP_codeleted": ["PRMT5", "WDR77", "MAT2A", "RIOK1", "PRMT1", "CDK4", "CDK6"],
    "C4_TP53mut_and_TERTprom": ["TERT", "GABPA", "GABPB1"],
    "C5_PI3K_axis_loss_or_activation": ["PIK3CA", "PIK3CB", "PDPK1", "AKT1"],
    "C6_SWI_SNF_loss": ["ARID1A", "ARID1B", "SMARCA2", "SMARCA4", "SMARCC1", "SMARCC2", "ARID2", "PBRM1", "EZH2"],
    "C7_NF2_loss": ["YAP1", "WWTR1", "TEAD1", "TEAD3", "TEAD4"],
}
# genotype genes whose SynLethDB 3.0 partners (experimental sources only) are labelled KNOWN for the class
SYNLETH_DRIVERS = {
    "C1_BRAF_V600E_and_TP53mut": ["BRAF", "TP53"], "C2_RAS_hotspot_and_TP53mut": ["KRAS", "NRAS", "HRAS", "TP53"],
    "C3_CDKN2A_MTAP_codeleted": ["CDKN2A", "MTAP"], "C4_TP53mut_and_TERTprom": ["TP53", "TERT"],
    "C5_PI3K_axis_loss_or_activation": ["PIK3CA", "PTEN"], "C6_SWI_SNF_loss": SWISNF, "C7_NF2_loss": ["NF2"],
}
SYNLETH_SOURCES = {"CRISPR/CRISPRi", "GenomeRNAi", "RNAi Screen", "High Throughput", "Low Throughput"}

# gating positive controls: (gene, single-component contrast, in-state, ref-state, gate threshold key, direction text)
G1 = [
    ("BRAF", "BRAF_V600E", 1, 0, "G1_STRONG"),
    ("KRAS", "KRAS_HOT", 1, 0, "G1_STRONG"),
    ("NRAS", "NRAS_HOT", 1, 0, "G1_STRONG"),
    ("PRMT5", "MTAP_DEL", 1, 0, "G1_MODERATE"),
    ("MAT2A", "MTAP_DEL", 1, 0, "G1_MODERATE"),
    ("MDM2", "TP53", 0, 1, "G1_MODERATE"),     # reverse control: more MDM2-dependent in TP53-wild-type lines
]
G1_METHOD = ["BRAF", "KRAS", "NRAS"]            # must all pass or the whole analysis is UNINFORMATIVE
G1_CLASS = {"C3_CDKN2A_MTAP_codeleted": ["PRMT5", "MAT2A"], "C2_RAS_hotspot_and_TP53mut": ["MDM2"],
            "C1_BRAF_V600E_and_TP53mut": ["MDM2"], "C4_TP53mut_and_TERTprom": ["MDM2"]}


# ----------------------------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------------------------

def sha256_file(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def symbol_of(col):
    return col.split(" (")[0]


def jdefault(o):
    if hasattr(o, "item"):
        return o.item()
    if isinstance(o, (set, tuple)):
        return list(o)
    return str(o)


def bh_crit(p_sorted_rows, q):
    """For rows of ascending-sorted p-values return the largest p with p <= q*i/m (BH critical value); -1 if none."""
    m = p_sorted_rows.shape[1]
    thr = q * (np.arange(m) + 1.0) / m
    ok = p_sorted_rows <= thr
    return np.where(ok, p_sorted_rows, -1.0).max(axis=1)


def bh_qvalues(p):
    p = np.asarray(p, dtype=float)
    m = p.size
    order = np.argsort(p, kind="stable")
    r = p[order] * m / (np.arange(m) + 1.0)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(m)
    q[order] = np.minimum(r, 1.0)
    return q


# ----------------------------------------------------------------------------------------------
# Lineage-adjusted statistic (the single primary statistic)
# ----------------------------------------------------------------------------------------------
# Strata l (OncotreeLineage). Within every stratum with n1 >= 1 in-class and n0 >= 1 reference lines:
#   d_l = mean(in) - mean(ref),  w_l = n1 n0 / (n1 + n0).      T = sum_l w_l d_l / W,  W = sum_l w_l.
# Under random relabelling of lines WITHIN strata (n1_l fixed), E[T] = 0 and
#   Var(T) = sum_l w_l s2_l / W^2,   s2_l = unbiased variance of all n_l lines of the stratum  (exact; hypergeometric).
# z = T / sqrt(Var(T)); one-sided p = Phi(z) (in-class more negative = more dependent).

def make_blocks(strata, y):
    blocks = []
    for l in pd.unique(strata):
        ix = np.flatnonzero(strata == l)
        n1 = int(y[ix].sum())
        n0 = len(ix) - n1
        if n1 >= 1 and n0 >= 1:
            blocks.append((l, ix, n1, n0))
    return blocks


def effective_n(blocks):
    return float(sum(n1 * n0 / (n1 + n0) for _, _, n1, n0 in blocks))


def adj_stats(X, blocks, y):
    """X lines x genes (any float dtype). Returns dict with T, sd, z, p, lolo_worst, mean_in, mean_ref, median_ref, W."""
    W = 0.0
    num = 0.0
    var = 0.0
    contrib = []
    ins = 0.0
    n_in = 0
    for _, ix, n1, n0 in blocks:
        Xl = X[ix].astype(np.float64, copy=False)
        yl = y[ix]
        m1 = Xl[yl].mean(0)
        m0 = Xl[~yl].mean(0)
        w = n1 * n0 / (n1 + n0)
        d = m1 - m0
        s2 = Xl.var(0, ddof=1)
        W += w
        num = num + w * d
        var = var + w * s2
        contrib.append((w, d))
        ins = ins + Xl[yl].sum(0)
        n_in += n1
    T = num / W
    sd = np.sqrt(var) / W
    z = np.where(sd > 0, T / np.where(sd > 0, sd, 1.0), 0.0)
    if len(blocks) >= 2:
        lolo = np.max([(num - w * d) / (W - w) for w, d in contrib], axis=0)
    else:
        lolo = np.full(T.shape, np.nan)
    sel = np.concatenate([ix for _, ix, _, _ in blocks])
    ref_rows = np.concatenate([ix[~y[ix]] for _, ix, _, _ in blocks])
    return dict(T=T, sd=sd, z=z, p=special.ndtr(z), lolo=lolo, W=W, mean_in=ins / n_in,
                mean_ref=X[ref_rows].mean(0, dtype=np.float64), median_ref=np.median(X[ref_rows], axis=0), sel=sel)


def rule_pass(T, q_ok, mean_in, lolo, pan, cfg):
    """Hit = not pan-essential, adjusted delta <= floor, BH q <= Q_MAX, in-class mean <= MEAN_IN_MAX, and LOLO guard.
    Returns (hit_without_lolo, hit)."""
    base = (~pan) & (T <= cfg["DELTA_MAX"]) & q_ok & (mean_in <= cfg["MEAN_IN_MAX"])
    return base, base & (lolo <= cfg["LOLO_MAX"])


def null_hit_counts(X, blocks, y, pan, cfg, B, seed, chunk=100):
    """Empirical null: label permutation within strata (n1_l fixed), same rule end to end (steps 1-5; the pan-essential
    median criterion uses the pool median of the analysed lines, and the disease-strata flag is not evaluated).
    Returns array (B,) of hit counts."""
    rng = np.random.default_rng(seed)
    G = X.shape[1]
    W = effective_n(blocks)
    pre = []
    var = np.zeros(G)
    n_in_total = 0
    for _, ix, n1, n0 in blocks:
        Xl = X[ix].astype(np.float32)
        s2 = Xl.astype(np.float64).var(0, ddof=1)
        w = n1 * n0 / (n1 + n0)
        var += w * s2
        pre.append((Xl, Xl.sum(0, dtype=np.float64), n1, n0, w))
        n_in_total += n1
    sd = np.sqrt(var) / W
    ok_sd = sd > 0
    counts = np.zeros(B, dtype=int)
    for start in range(0, B, chunk):
        c = min(chunk, B - start)
        num = np.zeros((c, G))
        ins = np.zeros((c, G))
        wd = []
        for Xl, tot, n1, n0, w in pre:
            nl = Xl.shape[0]
            r = rng.random((c, nl))
            kth = np.partition(r, n1 - 1, axis=1)[:, n1 - 1:n1]
            sel = (r <= kth).astype(np.float32)
            s1 = (sel @ Xl).astype(np.float64)
            m1 = s1 / n1
            m0 = (tot[None, :] - s1) / n0
            d = w * (m1 - m0)
            num += d
            ins += s1
            wd.append((w, d))
        T = num / W
        z = np.where(ok_sd, T / np.where(ok_sd, sd, 1.0), 0.0)
        p = special.ndtr(z)
        crit = bh_crit(np.sort(p, axis=1), cfg["Q_MAX"])
        lolo = np.max([(num - d) / (W - w) for w, d in wd], axis=0) if len(wd) >= 2 else np.full(T.shape, np.nan)
        mean_in = ins / n_in_total
        hit = (~pan[None, :]) & (T <= cfg["DELTA_MAX"]) & (p <= crit[:, None]) & (mean_in <= cfg["MEAN_IN_MAX"]) & (lolo <= cfg["LOLO_MAX"])
        counts[start:start + c] = hit.sum(1)
    return counts


def null_summary(counts, observed):
    c = np.asarray(counts)
    return dict(B=int(c.size), observed=int(observed), null_median=float(np.median(c)), null_mean=float(c.mean()),
                null_p95=float(np.percentile(c, 95)), null_max=int(c.max()),
                p_null_ge_observed=float((1 + (c >= observed).sum()) / (c.size + 1)),
                empirical_fdr=(float(min(1.0, np.median(c) / observed)) if observed > 0 else None))


# ----------------------------------------------------------------------------------------------
# Data container shared by the real run, the plumbing test and the self-test
# ----------------------------------------------------------------------------------------------

class Data:
    def __init__(self, ids, X, symbols, lineage, disease, geno, pan_static, thyroid_ids, synleth, extra=None):
        self.ids = np.asarray(ids)
        self.X = X                                   # lines x genes (float32), ALL lines with CRISPR data, complete genes only
        self.symbols = np.asarray(symbols)
        self.lineage = np.asarray(lineage)
        self.disease = np.asarray(disease)
        self.geno = geno                             # DataFrame index ModelID, int8 states per component
        self.pan_static = np.asarray(pan_static, dtype=bool)
        self.thyroid_ids = dict(thyroid_ids)         # name -> ModelID
        self.synleth = synleth                       # dict gene -> set of partner genes (experimental sources)
        self.extra = extra or {}
        self.pos = {i: k for k, i in enumerate(self.ids)}
        self.gpos = {s: k for k, s in enumerate(self.symbols)}
        self.nonthy = np.flatnonzero(~np.isin(self.ids, list(self.thyroid_ids.values())))


def class_labels(D, comps, rows=None):
    """y (in-class) and ref masks over rows (default all non-thyroid lines). in = every component MUT; ref = not in and at
    least one component clearly WT; other lines (ambiguous, none WT) belong to neither arm."""
    rows = D.nonthy if rows is None else rows
    st = D.geno.loc[D.ids[rows], comps].to_numpy()
    inn = (st == 1).all(1)
    ref = (~inn) & (st == 0).any(1)
    return rows, inn, ref


def class_design(D, comps):
    rows, inn, ref = class_labels(D, comps)
    keep = inn | ref
    r = rows[keep]
    y = inn[keep]
    return r, y, make_blocks(D.lineage[r], y)


def design_summary(D, comps):
    rows, inn, ref = class_labels(D, comps)
    r, y, blocks = class_design(D, comps)
    lin = D.lineage[rows]
    n_lin2 = 0
    for l in pd.unique(lin):
        if (inn & (lin == l)).sum() >= 2 and (ref & (lin == l)).sum() >= 2:
            n_lin2 += 1
    return dict(n_in=int(inn.sum()), n_ref=int(ref.sum()), n_dropped_ambiguous=int((~inn & ~ref).sum()),
                n_informative_strata=len(blocks), n_in_in_informative=int(sum(b[2] for b in blocks)),
                W=effective_n(blocks), n_lineages_2x2=n_lin2)


# ----------------------------------------------------------------------------------------------
# Per-class analysis
# ----------------------------------------------------------------------------------------------

def label_hit(D, cname, gene):
    if gene in PRIOR_ART.get(cname, []):
        src = ["PRIOR_ART_TABLE"]
    else:
        src = []
    if any(gene in D.synleth.get(d, set()) for d in SYNLETH_DRIVERS.get(cname, [])):
        src.append("SYNLETHDB3")
    return ("KNOWN" if src else "CANDIDATE"), "+".join(src)


def analyse_class(D, cname, cfg, B=None, with_null=True, seed_offset=0):
    comps = CLASS_COMPONENTS[cname]
    r, y, blocks = class_design(D, comps)
    X = D.X[r]
    S = adj_stats(X, blocks, y)
    G = X.shape[1]
    q = bh_qvalues(S["p"])
    pan = D.pan_static | (S["median_ref"] <= cfg["PANESS_MEDIAN"])
    _, hit = rule_pass(S["T"], q <= cfg["Q_MAX"], S["mean_in"], S["lolo"], pan, cfg)
    # disease-strata sensitivity flag (all genes; cheap)
    dblocks = make_blocks(D.disease[r], y)
    Sd = adj_stats(X, dblocks, y) if len(dblocks) >= 2 else None
    T_dis = Sd["T"] if Sd is not None else np.full(G, np.nan)
    df = pd.DataFrame(dict(symbol=D.symbols, adj_delta=S["T"], se=S["sd"], z=S["z"], p=S["p"], q_bh=q, mean_in=S["mean_in"],
                           mean_ref=S["mean_ref"], median_ref=S["median_ref"], lolo_worst=S["lolo"], adj_delta_disease_strata=T_dis,
                           pan_essential=pan, hit=hit))
    df["robust"] = df.hit & (df.lolo_worst <= cfg["LOLO_MAX"]) & (df.adj_delta_disease_strata <= cfg["DISEASE_MAX"])
    lab = [label_hit(D, cname, g) if h else ("", "") for g, h in zip(df.symbol, df.hit)]
    df["label"] = [a for a, _ in lab]
    df["known_source"] = [b for _, b in lab]
    df["nominee_eligible"] = df.robust & (df.label == "CANDIDATE")
    df = df.sort_values(["adj_delta", "symbol"], kind="stable").reset_index(drop=True)
    summ = dict(class_name=cname, components=comps, **design_summary(D, comps), n_genes=int(G),
                n_hits=int(df.hit.sum()), n_robust=int(df.robust.sum()), n_known=int((df.hit & (df.label == "KNOWN")).sum()),
                n_candidates=int((df.hit & (df.label == "CANDIDATE")).sum()), n_nominee_eligible=int(df.nominee_eligible.sum()))
    prior = PRIOR_ART.get(cname, [])
    pr = df[df.symbol.isin(prior)]
    summ["prior_art_recovered"] = dict(n_listed=len(prior), n_in_matrix=int(len(pr)), n_adj_delta_le_floor_and_q=int(((pr.adj_delta <= cfg["G1_MODERATE"]) & (pr.q_bh <= cfg["Q_MAX"])).sum()),
                                       genes_recovered=pr[(pr.adj_delta <= cfg["G1_MODERATE"]) & (pr.q_bh <= cfg["Q_MAX"])].symbol.tolist())
    if with_null:
        Bn = B or cfg["N_NULL"]
        counts = null_hit_counts(X, blocks, y, pan, cfg, Bn, cfg["SEED"] + seed_offset + sum(map(ord, cname)))
        summ["null"] = null_summary(counts, summ["n_hits"])
    return df, summ


def run_gates(D, cfg):
    """G1 controls: one single-component contrast each, lineage-adjusted, over all non-thyroid lines."""
    rows = []
    cache = {}
    for gene, comp, s_in, s_ref, thr_key in G1:
        key = (comp, s_in, s_ref)
        if key not in cache:
            st = D.geno.loc[D.ids[D.nonthy], comp].to_numpy()
            inn = st == s_in
            ref = st == s_ref
            keep = inn | ref
            r = D.nonthy[keep]
            y = inn[keep]
            blocks = make_blocks(D.lineage[r], y)
            S = adj_stats(D.X[r], blocks, y)
            cache[key] = (S, bh_qvalues(S["p"]), int(y.sum()), int(len(y) - y.sum()), len(blocks))
        S, q, n1, n0, nb = cache[key]
        if gene not in D.gpos:
            rows.append(dict(gene=gene, contrast=comp, n_in=n1, n_ref=n0, adj_delta=None, q_bh=None, threshold=cfg[thr_key], passed=False, note="gene not in matrix"))
            continue
        gi = D.gpos[gene]
        ok = bool(S["T"][gi] <= cfg[thr_key] and q[gi] <= cfg["Q_MAX"])
        rows.append(dict(gene=gene, contrast=comp + ("(in=WT)" if s_in == 0 else ""), n_in=n1, n_ref=n0, n_strata=nb,
                         adj_delta=float(S["T"][gi]), q_bh=float(q[gi]), threshold=cfg[thr_key], passed=ok, note=""))
    c = pd.DataFrame(rows)
    method_ok = bool(c[c.gene.isin(G1_METHOD)].passed.all())
    return c, method_ok


def own_driver_gate(D, cname, cfg):
    """G2 for C1/C2: mean Chronos of the line's own mutated driver gene(s) in the in-class lines <= G2_OWN_DRIVER."""
    comps = CLASS_COMPONENTS[cname]
    rows, inn, _ = class_labels(D, comps)
    r = rows[inn]
    if cname.startswith("C1"):
        genes = [["BRAF"]] * len(r)
    elif cname.startswith("C2"):
        genes = []
        for i in D.ids[r]:
            g = [x for x in ("KRAS", "NRAS", "HRAS") if D.geno.at[i, x + "_HOT"] == 1]
            genes.append(g)
    else:
        return None
    vals = [np.mean([D.X[D.pos[i], D.gpos[g]] for g in gg if g in D.gpos]) for i, gg in zip(D.ids[r], genes) if gg]
    if not vals:
        return dict(applicable=True, n=0, mean=None, passed=False)
    m = float(np.mean(vals))
    return dict(applicable=True, n=len(vals), mean=m, passed=bool(m <= cfg["G2_OWN_DRIVER"]))


def class_gate(D, cname, gates_df, cfg):
    need = G1_CLASS.get(cname, [])
    g1_ok = bool(gates_df[gates_df.gene.isin(need)].passed.all()) if need else True
    g2 = own_driver_gate(D, cname, cfg)
    g2_ok = True if g2 is None else g2["passed"]
    return dict(class_G1_genes=need, class_G1_pass=g1_ok, own_driver=g2, class_gate_pass=bool(g1_ok and g2_ok))


# thyroid held-out consistency (descriptive; tiny n; not a test with power)

def thyroid_carriers(D, cname):
    comps = CLASS_COMPONENTS[cname]
    out = []
    for name, mid in D.thyroid_ids.items():
        if (D.geno.loc[mid, comps] == 1).all():
            out.append(name)
    return out


def consistent(xc, ref_median, cfg):
    k = len(xc)
    below = int((xc < ref_median).sum())
    return bool(below >= math.ceil(cfg["CONSIST_FRAC"] * k) and float(np.mean(xc)) <= ref_median - cfg["CONSIST_MARGIN"])


def thyroid_check(D, cname, df, nominees, cfg):
    car = thyroid_carriers(D, cname)
    rows_idx = np.array([D.pos[D.thyroid_ids[n]] for n in car], dtype=int)
    evaluable = len(car) >= cfg["MIN_CARRIERS"]
    # baseline: the same rule applied to every non-pan-essential gene that is not a hit
    out_rows = []
    base_rate = None
    if len(car) >= 1:
        xc_all = D.X[rows_idx]                                # carriers x genes
        med = df.set_index("symbol").loc[D.symbols, "median_ref"].to_numpy()
        k = len(car)
        below = (xc_all < med[None, :]).sum(0)
        cons = (below >= math.ceil(cfg["CONSIST_FRAC"] * k)) & (xc_all.mean(0) <= med - cfg["CONSIST_MARGIN"])
        pool = (~df.set_index("symbol").loc[D.symbols, "pan_essential"].to_numpy()) & (~df.set_index("symbol").loc[D.symbols, "hit"].to_numpy())
        base_rate = float(cons[pool].mean()) if pool.any() else None
        for g in nominees:
            gi = D.gpos[g]
            c = bool(cons[gi])
            out_rows.append(dict(class_name=cname, gene=g, n_carriers=k, carriers=";".join(car), carrier_mean=float(xc_all[:, gi].mean()),
                                 ref_median=float(med[gi]), n_carriers_below_ref_median=int(below[gi]), consistent=c,
                                 outcome=("supported" if c else "not supported") if evaluable else "uninformative (carriers < %d)" % cfg["MIN_CARRIERS"]))
    summ = dict(class_name=cname, carriers=car, n_carriers=len(car), carriers_atc=[c for c in car if c in ATC], evaluable=evaluable, baseline_rate_nonhit_genes=base_rate,
                n_nominees=len(nominees), n_consistent=int(sum(r["consistent"] for r in out_rows)) if evaluable else None)
    if evaluable and base_rate is not None and nominees:
        from scipy import stats
        summ["binom_p_descriptive"] = float(stats.binomtest(summ["n_consistent"], len(nominees), max(base_rate, 1e-9), alternative="greater").pvalue)
    return pd.DataFrame(out_rows), summ


def select_nominees(per_class_df, cfg):
    """Per class the top CAP_PER_CLASS eligible genes by adjusted delta; overall CAP_TOTAL by round-robin over class rank."""
    lists = {}
    for cname, df in per_class_df.items():
        e = df[df.nominee_eligible].sort_values(["adj_delta", "symbol"], kind="stable")
        lists[cname] = e.symbol.tolist()[:cfg["CAP_PER_CLASS"]]
    chosen = {c: [] for c in lists}
    n = 0
    for rank in range(cfg["CAP_PER_CLASS"]):
        for c in sorted(lists):
            if rank < len(lists[c]) and n < cfg["CAP_TOTAL"]:
                chosen[c].append(lists[c][rank])
                n += 1
    return chosen, lists


def join_drugs(nominee_rows, dt, fc):
    """Fixed join: nominee gene symbol == upper-case target token in the drug-target table of the drug-sensitivity track."""
    dt = dt.copy()
    dt["target_u"] = dt["target"].astype(str).str.upper()
    out = []
    for cname, gene in nominee_rows:
        m = dt[dt.target_u == gene.upper()]
        if m.empty:
            out.append(dict(class_name=cname, gene=gene, drug_key="", screen="", drug_name="", note="no tested drug carries this gene as annotated target"))
            continue
        for r in m.itertuples():
            f = fc[(fc.drug_key == r.drug_key) & (fc.screen == r.screen)] if fc is not None else pd.DataFrame()
            if f.empty:
                out.append(dict(class_name=cname, gene=gene, drug_key=r.drug_key, screen=r.screen, drug_name=r.drug_name, note="no ATC family call row"))
            else:
                for q in f.itertuples():
                    out.append(dict(class_name=cname, gene=gene, drug_key=r.drug_key, screen=r.screen, drug_name=r.drug_name, entry=q.entry,
                                    theta=q.theta, q=q.q, selective=q.selective, note=""))
    return pd.DataFrame(out)


def full_run(D, cfg, outdir, class_names, patient_freq=None, dt=None, fc=None, B=None, log=print):
    os.makedirs(outdir, exist_ok=True)
    gates, method_ok = run_gates(D, cfg)
    gates.to_csv(os.path.join(outdir, "positive_controls_G1.csv"), index=False)
    log("G1 method gate (BRAF, KRAS, NRAS):", method_ok)
    summary = dict(config=cfg, G1_method_pass=method_ok, classes={})
    per_class = {}
    for k, cname in enumerate(class_names):
        log("class", cname)
        df, summ = analyse_class(D, cname, cfg, B=B, seed_offset=k)
        cg = class_gate(D, cname, gates, cfg)
        summ["gates"] = cg
        informative = bool(method_ok and cg["class_gate_pass"])
        summ["informative"] = informative
        df.to_csv(os.path.join(outdir, f"{cname}_all_genes.csv.gz"), index=False, float_format="%.6g")
        df[df.hit].to_csv(os.path.join(outdir, f"{cname}_hits.csv"), index=False, float_format="%.6g")
        df[~df.pan_essential].head(50).to_csv(os.path.join(outdir, f"{cname}_top50_by_adj_delta_no_filter.csv"), index=False, float_format="%.6g")
        per_class[cname] = df
        nul = summ.get("null", {})
        if not informative:
            summ["outcome"] = "UNINFORMATIVE"
        elif summ["n_nominee_eligible"] == 0 or nul.get("p_null_ge_observed", 1.0) > cfg["NULL_P"]:
            summ["outcome"] = "NOT SUPPORTED"
        else:
            summ["outcome"] = "SUPPORTED (discovery level; hypothesis only)"
        summary["classes"][cname] = summ
    # nominees only from informative classes with the discovery-level outcome
    elig = {c: d for c, d in per_class.items() if summary["classes"][c]["outcome"].startswith("SUPPORTED")}
    chosen, uncapped = select_nominees(elig, cfg)
    summary["nominees"] = chosen
    summary["nominees_uncapped_counts"] = {c: int(per_class[c].nominee_eligible.sum()) for c in per_class}
    th_rows = []
    for cname in chosen:
        tdf, tsum = thyroid_check(D, cname, per_class[cname], chosen[cname], cfg)
        th_rows.append(tdf)
        summary["classes"][cname]["thyroid_check"] = tsum
    # thyroid descriptive carriers for every class, nominees or not
    for cname in class_names:
        summary["classes"][cname].setdefault("thyroid_carriers", thyroid_carriers(D, cname))
    pd.concat(th_rows, ignore_index=True).to_csv(os.path.join(outdir, "thyroid_heldout_consistency.csv"), index=False, float_format="%.6g") if th_rows else None
    rows = [(c, g) for c, gl in chosen.items() for g in gl]
    with open(os.path.join(outdir, "EXPLORATORY_candidates_batch2_genotype_track.tsv"), "w") as f:
        f.write("# EXPLORATORY. Batch 2 candidate list for the patient-expression layer. Rule (fixed before scoring, section 11 of\n"
                "# notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md): robust CANDIDATE (not KNOWN) hits of informative, discovery-supported classes,\n"
                "# at most 10 per class and 30 overall (round-robin by adjusted delta), nothing added or removed.\n")
        pd.DataFrame([(g, c) for c, g in rows], columns=["gene", "contrast"]).to_csv(f, sep="\t", index=False)
    if dt is not None:
        join_drugs(rows, dt, fc).to_csv(os.path.join(outdir, "join_nominees_to_drug_targets.csv"), index=False)
    with open(os.path.join(outdir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=jdefault)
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


def build_genotypes(mut, cn_ratio, ids):
    """Component states for every model in ids (1 MUT, 0 WT, -1 ambiguous). mut: DataFrame with ModelID, HugoSymbol,
    ProteinChange, VariantInfo, VepImpact, Hotspot(bool), LikelyLoF(bool), Pos. cn_ratio: DataFrame ModelID x gene symbol."""
    ids = list(ids)
    idx = pd.Index(ids)
    M = mut[mut.ModelID.isin(set(ids))]

    def cod(genes):
        return M[M.HugoSymbol.isin(genes)]

    def state(mut_set, any_set):
        s = pd.Series(0, index=idx, dtype=np.int8)
        s[idx.isin(any_set)] = -1
        s[idx.isin(mut_set)] = 1
        return s

    def cn_state(g):
        if g not in cn_ratio.columns:
            return pd.Series(-1, index=idx, dtype=np.int8)
        r = cn_ratio[g].reindex(idx)
        s = pd.Series(-1, index=idx, dtype=np.int8)
        s[r >= CFG["CN_WT"]] = 0
        s[r <= CFG["CN_DEL"]] = 1
        return s

    G = pd.DataFrame(index=idx)
    braf = cod(["BRAF"])
    G["BRAF_V600E"] = state(set(braf[braf.ProteinChange == "p.V600E"].ModelID), set(braf.ModelID))
    for g in ("KRAS", "NRAS", "HRAS"):
        d = cod([g])
        hot = d[d.ProteinChange.fillna("").str.match(RAS_RE) & (d.VepImpact == "MODERATE")]
        G[g + "_HOT"] = state(set(hot.ModelID), set(d.ModelID))
    ras_cols = G[["KRAS_HOT", "NRAS_HOT", "HRAS_HOT"]]
    rs = pd.Series(0, index=idx, dtype=np.int8)
    rs[(ras_cols == -1).any(axis=1)] = -1
    rs[(ras_cols == 1).any(axis=1)] = 1
    G["RAS_HOT"] = rs
    tp = cod(["TP53"])
    tcn = cn_state("TP53")
    G["TP53"] = state(set(tp[tp.LikelyLoF | tp.Hotspot].ModelID) | set(tcn.index[tcn == 1]), set(tp.ModelID))
    G.loc[(tcn == -1) & (G.TP53 == 0), "TP53"] = -1
    G["CDKN2A_DEL"] = cn_state("CDKN2A")
    G["MTAP_DEL"] = cn_state("MTAP")
    tt = M[(M.HugoSymbol == "TERT") & (M.VariantInfo == "upstream_gene_variant") & M.Pos.isin(TERT_HG38)]
    G["TERT_PROM"] = state(set(tt.ModelID), set())     # absence of a call cannot be told from absence of coverage

    pik = cod(["PIK3CA"])
    pikm = pik[pik.ProteinChange.fillna("").str.match(PIK3CA_RE)]
    pt = cod(["PTEN"])
    ptc = cn_state("PTEN")
    m = set(pikm.ModelID) | set(pt[pt.LikelyLoF].ModelID) | set(ptc.index[ptc == 1])
    G["PI3K_AXIS"] = state(m, set(pik.ModelID) | set(pt.ModelID))
    G.loc[(ptc == -1) & (G.PI3K_AXIS == 0), "PI3K_AXIS"] = -1

    def loss(genes):
        d = cod(genes)
        mm = set(d[d.LikelyLoF].ModelID)
        c = pd.concat([cn_state(g) for g in genes], axis=1)
        mm |= set(c.index[(c == 1).any(axis=1)])
        s = state(mm, set(d.ModelID))
        s.loc[((c == -1).any(axis=1)) & (s == 0)] = -1
        return s

    G["SWISNF_LOSS"] = loss(SWISNF)
    G["NF2_LOSS"] = loss(["NF2"])
    return G.astype(np.int8)


def load_synleth():
    d = pd.read_csv(os.path.join(ROOT, DATA["synlethdb_sl"][0]), sep="\t", low_memory=False)
    d = d[d["rel_source"].isin(SYNLETH_SOURCES)]
    m = {}
    for a, b in zip(d["x_name"].astype(str), d["y_name"].astype(str)):
        m.setdefault(a, set()).add(b)
        m.setdefault(b, set()).add(a)
    return m


def load_real(read_effect=True, keys=None):
    """read_effect=True: read the Chronos matrix (needed to find the complete-case genes and, for --run, the values).
    read_effect=False (--power, --plumbing): only the header and the model index are read; D.X is a zero-filled placeholder
    of shape (lines, 17087) that the caller replaces; no Chronos value is read."""
    keys = keys or [k for k in DATA if k not in RUN_ONLY]
    verify_hashes(keys)
    ep = os.path.join(ROOT, DATA["effect"][0])
    cols = pd.read_csv(ep, nrows=0).columns.tolist()
    model = pd.read_csv(os.path.join(ROOT, DATA["model"][0])).set_index("ModelID")
    if read_effect:
        E = pd.read_csv(ep, index_col=0, dtype={c: np.float32 for c in cols[1:]})
        complete = ~np.isnan(E.values).any(0)
        info = dict(n_lines=int(E.shape[0]), n_genes_total=int(E.shape[1]), n_genes_complete=int(complete.sum()))
        E = E.loc[:, complete]
        symbols = [symbol_of(c) for c in E.columns]
        ids = E.index.to_numpy()
        Xv = E.to_numpy()
    else:
        ids = pd.read_csv(ep, usecols=[0]).iloc[:, 0].to_numpy()
        symbols = [symbol_of(c) for c in cols[1:17088]]       # placeholder gene set of the real size (17,087)
        Xv = np.zeros((len(ids), len(symbols)), dtype=np.float32)
        info = dict(n_lines=int(len(ids)), n_genes_total=int(len(cols) - 1), n_genes_complete=None)
    assert len(set(ids)) == len(ids) and set(ids) <= set(model.index)
    assert len(set(symbols)) == len(symbols)
    lineage = model.loc[ids, "OncotreeLineage"].to_numpy()
    disease = model.loc[ids, "OncotreePrimaryDisease"].fillna("NA").to_numpy()
    thy_found = sorted(ids[lineage == "Thyroid"])
    assert thy_found == sorted(THYROID_LINES.values()), "thyroid set differs from the pre-registered list"
    mut = pd.read_csv(os.path.join(ROOT, DATA["mutations"][0]),
                      usecols=["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "VepImpact", "Hotspot", "LikelyLoF", "Pos"], low_memory=False)
    mut["Hotspot"] = mut["Hotspot"].astype(str) == "True"
    mut["LikelyLoF"] = mut["LikelyLoF"].astype(str) == "True"
    cp = os.path.join(ROOT, DATA["cn"][0])
    ccols = pd.read_csv(cp, nrows=0).columns.tolist()
    want = {"CDKN2A", "MTAP", "PTEN", "NF2", "TP53"} | set(SWISNF)
    sel = [c for c in ccols[1:] if symbol_of(c) in want]
    cn = pd.read_csv(cp, usecols=[ccols[0]] + sel, index_col=0)
    cn_ratio = (2.0 ** cn - 1.0)
    cn_ratio.columns = [symbol_of(c) for c in cn_ratio.columns]
    assert set(ids) <= set(cn_ratio.index), "CN missing for CRISPR models"
    geno = build_genotypes(mut, cn_ratio, ids)
    ce = pd.read_csv(os.path.join(ROOT, DATA["common_inferred"][0]))["Essentials"].map(symbol_of)
    cc = pd.read_csv(os.path.join(ROOT, DATA["common_controls"][0]))["Gene"].map(symbol_of)
    pan = np.isin(np.asarray(symbols), np.array(sorted(set(ce) | set(cc))))
    synleth = load_synleth()
    D = Data(ids, Xv, symbols, lineage, disease, geno, pan, THYROID_LINES, synleth)
    info["n_pan_static_in_matrix"] = int(pan.sum())
    return D, info, model


# ----------------------------------------------------------------------------------------------
# Admission (class sizes + patient frequency), --check
# ----------------------------------------------------------------------------------------------

def admission_table(D, cfg):
    pf = pd.read_csv(os.path.join(ROOT, DATA["patient_freq"][0]))
    pf = pf[pf.study.str.startswith("POOLED") & (pf.level == "class")].set_index("name")
    rows = []
    for cname, comps in CLASS_COMPONENTS.items():
        s = design_summary(D, comps)
        a = int(pf.loc[cname, "n_assessable"])
        k = int(pf.loc[cname, "n_carrier"])
        fr = float(pf.loc[cname, "freq"]) if a > 0 else float("nan")
        crit = dict(patient_freq=fr >= cfg["MIN_PATIENT_FREQ"], patient_assessable=a >= cfg["MIN_PATIENT_ASSESSABLE"],
                    n_in=s["n_in"] >= cfg["MIN_IN"], n_ref=s["n_ref"] >= cfg["MIN_REF"], W=s["W"] >= cfg["MIN_W"],
                    lineages=s["n_lineages_2x2"] >= cfg["MIN_LINEAGES"])
        rows.append(dict(class_name=cname, components="+".join(comps), patient_n_carrier=k, patient_n_assessable=a, patient_freq=fr,
                         **s, **{"ok_" + k2: v for k2, v in crit.items()}, passes_all=bool(all(crit.values()))))
    t = pd.DataFrame(rows)
    adm = t[t.passes_all].sort_values(["patient_freq", "class_name"], ascending=[False, True]).head(cfg["MAX_CLASSES"]).class_name.tolist()
    t["admitted"] = t.class_name.isin(adm)
    return t, adm


def do_check():
    D, info, model = load_real(read_effect=True)
    os.makedirs(DESIGN, exist_ok=True)
    adm, admitted = admission_table(D, CFG)
    adm.to_csv(os.path.join(DESIGN, "class_admission.csv"), index=False, float_format="%.4f")
    comp_rows = []
    for c in D.geno.columns:
        st = D.geno.loc[D.ids[D.nonthy], c]
        comp_rows.append(dict(component=c, n_mut=int((st == 1).sum()), n_wt=int((st == 0).sum()), n_ambiguous=int((st == -1).sum())))
    pd.DataFrame(comp_rows).to_csv(os.path.join(DESIGN, "component_sizes_nonthyroid.csv"), index=False)
    # lineage composition of every class
    lc = []
    for cname, comps in CLASS_COMPONENTS.items():
        rows, inn, ref = class_labels(D, comps)
        lin = D.lineage[rows]
        for l in sorted(set(lin)):
            lc.append(dict(class_name=cname, lineage=l, n_in=int((inn & (lin == l)).sum()), n_ref=int((ref & (lin == l)).sum())))
    pd.DataFrame(lc).to_csv(os.path.join(DESIGN, "class_lineage_composition.csv"), index=False)
    # overlaps between classes (lines)
    ov = pd.DataFrame({c: pd.Series((D.geno.loc[D.ids[D.nonthy], comps] == 1).all(axis=1).to_numpy(), index=D.ids[D.nonthy]) for c, comps in CLASS_COMPONENTS.items()})
    ov.T.dot(ov.astype(int)).to_csv(os.path.join(DESIGN, "class_overlap_nonthyroid.csv"))
    # thyroid carriers (genotype only)
    tc = []
    for name, mid in THYROID_LINES.items():
        r = dict(name=name, model_id=mid, atc=name in ATC)
        for cname, comps in CLASS_COMPONENTS.items():
            r[cname] = int((D.geno.loc[mid, comps] == 1).all())
        for c in D.geno.columns:
            r["state_" + c] = int(D.geno.loc[mid, c])
        tc.append(r)
    pd.DataFrame(tc).to_csv(os.path.join(DESIGN, "thyroid_lines_class_membership.csv"), index=False)
    # control / prior-art gene availability (metadata only: matrix columns, pan-essential lists, SynLethDB)
    genes = sorted(set(g for g, *_ in G1) | set(x for v in PRIOR_ART.values() for x in v))
    av = []
    for g in genes:
        av.append(dict(gene=g, in_complete_matrix=g in D.gpos, pan_essential_static_list=bool(D.pan_static[D.gpos[g]]) if g in D.gpos else None,
                       synlethdb_experimental_partners=len(D.synleth.get(g, set())),
                       used_in=";".join([c.split("_")[0] for c, v in PRIOR_ART.items() if g in v] + (["G1"] if g in [x[0] for x in G1] else []))))
    pd.DataFrame(av).to_csv(os.path.join(DESIGN, "control_and_prior_art_gene_availability.csv"), index=False)
    sl = []
    for cname, drv in SYNLETH_DRIVERS.items():
        sl.append(dict(class_name=cname, drivers=";".join(drv), n_partner_genes=len(set().union(*[D.synleth.get(d, set()) for d in drv])),
                       drivers_with_no_partner=";".join(d for d in drv if not D.synleth.get(d))))
    pd.DataFrame(sl).to_csv(os.path.join(DESIGN, "synlethdb_partner_counts.csv"), index=False)
    man = pd.DataFrame([dict(key=k, file=rel, sha256=h, size_bytes=os.path.getsize(os.path.join(ROOT, rel))) for k, (rel, h) in DATA.items()])
    man.to_csv(os.path.join(DESIGN, "data_manifest.csv"), index=False)
    info.update(admitted_classes=admitted, n_nonthyroid_lines=int(len(D.nonthy)))
    with open(os.path.join(DESIGN, "check_info.json"), "w") as f:
        json.dump(info, f, indent=2, default=jdefault)
    pd.set_option("display.width", 250)
    print(json.dumps(info, indent=2, default=jdefault))
    print(adm.drop(columns=["components"]).to_string())
    print("CHECK OK: no per-gene outcome statistic of any class contrast computed")


# ----------------------------------------------------------------------------------------------
# Synthetic data (self-test, power, plumbing)
# ----------------------------------------------------------------------------------------------

def synth_geno(rng, lineages, n_per, comps_rates):
    ids, lin = [], []
    for li, l in enumerate(lineages):
        for j in range(n_per):
            ids.append(f"ACH-S{li:02d}{j:03d}")
            lin.append(l)
    return np.array(ids), np.array(lin)


def make_synthetic(seed=1, noise=0.15, G=600, n_lin=10, n_per=60):
    """Synthetic world. Lineages L0..; class membership of 'SYN_CLASS' (single component SYN) is enriched in lineage L0 (confounding).
    Planted genes: A (true class dependency), B (lineage L0 effect only: confounded, must NOT pass), C (class effect in one lineage
    only: LOLO must reject), D (pan-essential), E (weak), plus control genes for the gates."""
    rng = np.random.default_rng(seed)
    lineages = [f"L{i}" for i in range(n_lin)]
    ids, lin = synth_geno(rng, lineages, n_per, None)
    thy_ids = list(THYROID_LINES.values())
    ids = np.concatenate([ids, thy_ids])
    lin = np.concatenate([lin, np.array(["Thyroid"] * len(thy_ids))])
    N = len(ids)
    disease = np.array([f"{l}_d{int(i[-3:]) % 2}" if l != "Thyroid" else "Thyroid" for l, i in zip(lin, ids)])
    syms = [f"G{i}" for i in range(G)]
    ctrl = ["BRAF", "KRAS", "NRAS", "PRMT5", "MAT2A", "MDM2"]
    syms[:6] = ctrl
    syms[6:13] = ["A", "B", "C", "D", "E", "F", "H"]
    X = rng.normal(0, noise, size=(N, G)).astype(np.float32)
    # per-lineage means (lineage effects on every gene)
    lm = rng.normal(0, 0.10, size=(n_lin, G))
    for li, l in enumerate(lineages):
        X[lin == l] += lm[li].astype(np.float32)
    comp = ["BRAF_V600E", "KRAS_HOT", "NRAS_HOT", "HRAS_HOT", "RAS_HOT", "TP53", "CDKN2A_DEL", "MTAP_DEL", "TERT_PROM", "PI3K_AXIS", "SWISNF_LOSS", "NF2_LOSS"]
    geno = pd.DataFrame(0, index=ids, columns=comp, dtype=np.int8)
    nonthy = lin != "Thyroid"

    def assign(col, base, enrich_l0=0.0):
        p = np.where(lin == "L0", min(0.95, base + enrich_l0), base)
        v = (rng.random(N) < p) & nonthy
        geno.loc[ids[v], col] = 1

    assign("BRAF_V600E", 0.10); assign("KRAS_HOT", 0.12); assign("NRAS_HOT", 0.08)
    assign("MTAP_DEL", 0.15); assign("TP53", 0.60)
    assign("PI3K_AXIS", 0.15, 0.55)            # enriched in L0 (the confounded class)
    assign("SWISNF_LOSS", 0.20); assign("NF2_LOSS", 0.05); assign("CDKN2A_DEL", 0.15); assign("TERT_PROM", 0.2)
    r = geno[["KRAS_HOT", "NRAS_HOT", "HRAS_HOT"]].max(axis=1)
    geno["RAS_HOT"] = r
    pos = {i: k for k, i in enumerate(ids)}
    cn = lambda col: ids[(geno[col] == 1).to_numpy()]
    gp = {s: k for k, s in enumerate(syms)}
    for i in cn("BRAF_V600E"): X[pos[i], gp["BRAF"]] -= 0.9
    for i in cn("KRAS_HOT"): X[pos[i], gp["KRAS"]] -= 0.9
    for i in cn("NRAS_HOT"): X[pos[i], gp["NRAS"]] -= 0.9
    for i in cn("MTAP_DEL"):
        X[pos[i], gp["PRMT5"]] -= 0.4; X[pos[i], gp["MAT2A"]] -= 0.4
    for i in ids[(geno["TP53"] == 0).to_numpy() & nonthy]: X[pos[i], gp["MDM2"]] -= 0.5
    cls = ids[(geno["PI3K_AXIS"] == 1).to_numpy()]
    for i in cls: X[pos[i], gp["A"]] -= 0.7                                   # true class dependency
    X[lin == "L0", gp["B"]] -= 0.8                                           # lineage L0 effect only (class enriched in L0)
    for i in cls:
        if lin[pos[i]] == "L3": X[pos[i], gp["C"]] -= 2.0                    # class effect confined to one lineage
    X[:, gp["D"]] -= 1.3                                                      # pan-essential
    for i in cls: X[pos[i], gp["E"]] -= 0.1                                   # weak
    for i in cls: X[pos[i], gp["H"]] -= 0.7                                   # true class dependency, not in the prior-art list (CANDIDATE)
    thy_car = list(THYROID_LINES.values())[:4]                                # synthetic thyroid carriers of the class
    for i in thy_car:
        geno.loc[i, "PI3K_AXIS"] = 1
        X[pos[i], gp["A"]] -= 0.7; X[pos[i], gp["H"]] -= 0.7
    pan_static = np.zeros(G, dtype=bool); pan_static[gp["D"]] = True
    D = Data(ids, X, syms, lin, disease, geno, pan_static, {n: THYROID_LINES[n] for n in THYROID_LINES}, {"PIK3CA": {"F"}})
    return D


SYN_CLASSES = {"S1_synthetic": ["PI3K_AXIS"]}


def selftest(outdir):
    cfg = dict(CFG)
    cfg["N_NULL"] = 300
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + msg)
        ok = ok and bool(cond)

    # 1. BH
    q = bh_qvalues([0.01, 0.04, 0.03, 0.005])
    check(np.allclose(q, [0.02, 0.04, 0.04, 0.02]), f"BH q-values {np.round(q, 4).tolist()}")
    ps = np.sort(np.array([[0.001, 0.02, 0.5, 0.9]]), axis=1)
    check(bh_crit(ps, 0.05)[0] == 0.02 and bh_crit(np.array([[0.2, 0.5]]), 0.05)[0] == -1, "BH critical value helper")
    # 2. closed-form variance equals empirical permutation SD
    rng = np.random.default_rng(0)
    strata = np.repeat(np.arange(4), [30, 40, 20, 10]); y = np.zeros(100, bool)
    for l, n1 in zip(range(4), [5, 8, 3, 2]):
        ix = np.flatnonzero(strata == l); y[ix[:n1]] = True
    X = rng.normal(0, 1, (100, 3)) * np.array([0.5, 1.0, 2.0]) + rng.normal(0, 1, (4, 3))[strata]
    blocks = make_blocks(strata, y)
    S = adj_stats(X, blocks, y)
    Ts = []
    for _ in range(4000):
        yy = np.zeros(100, bool)
        for l, n1 in zip(range(4), [5, 8, 3, 2]):
            ix = np.flatnonzero(strata == l); yy[rng.choice(ix, n1, replace=False)] = True
        Ts.append(adj_stats(X, blocks, yy)["T"])
    emp = np.std(Ts, axis=0, ddof=1)
    check(np.allclose(emp, S["sd"], rtol=0.06), f"closed-form SE {np.round(S['sd'], 4).tolist()} vs permutation SD {np.round(emp, 4).tolist()}")
    # 3. vectorised null reproduces the rule on pure noise and is lineage-aware
    D = make_synthetic()
    gates, method_ok = run_gates(D, cfg)
    check(method_ok and bool(gates.passed.all()), f"G1 controls pass on planted effects ({gates.passed.sum()}/{len(gates)})")
    # patch the class table for the synthetic class
    CLASS_COMPONENTS.update(SYN_CLASSES); PRIOR_ART["S1_synthetic"] = ["A"]; SYNLETH_DRIVERS["S1_synthetic"] = ["PIK3CA"]
    df, summ = analyse_class(D, "S1_synthetic", cfg, B=300)
    h = df.set_index("symbol")
    check(bool(h.loc["A", "hit"]) and bool(h.loc["A", "robust"]), "planted class dependency A is a robust hit")
    check(h.loc["A", "label"] == "KNOWN" and h.loc["A", "known_source"] == "PRIOR_ART_TABLE", "A labelled KNOWN through the prior-art table")
    check(not bool(h.loc["B", "hit"]), f"lineage-L0-only gene B is NOT a hit despite class enrichment in L0 (adj delta {h.loc['B', 'adj_delta']:.3f})")
    check(not bool(h.loc["C", "robust"]), f"single-lineage class effect C does not survive the LOLO guard (hit={bool(h.loc['C', 'hit'])}, lolo={h.loc['C', 'lolo_worst']:.3f})")
    check(not bool(h.loc["D", "hit"]) and bool(h.loc["D", "pan_essential"]), "pan-essential D excluded")
    check(not bool(h.loc["E", "hit"]), "weak E fails the effect floor")
    check(h.loc["F", "label"] in ("", "KNOWN", "CANDIDATE"), "label column present")
    check(summ["null"]["null_median"] <= 1 and summ["null"]["null_p95"] <= 3, f"permutation null near zero on noise (median {summ['null']['null_median']}, p95 {summ['null']['null_p95']})")
    check(summ["null"]["p_null_ge_observed"] < 0.05, f"observed hit count exceeds null (p={summ['null']['p_null_ge_observed']:.4f})")
    # a naive (unadjusted) test would have called B: show that adjustment matters
    r, y, _ = class_design(D, ["PI3K_AXIS"])
    naive = D.X[r][y][:, D.gpos["B"]].mean() - D.X[r][~y][:, D.gpos["B"]].mean()
    check(naive <= -0.20 and h.loc["B", "adj_delta"] > -0.15, f"confounded gene B: naive delta {naive:.3f}, lineage-adjusted {h.loc['B', 'adj_delta']:.3f}")
    # 4. KNOWN vs CANDIDATE through the synthetic SynLethDB map
    check(label_hit(D, "S1_synthetic", "F") == ("KNOWN", "SYNLETHDB3") and label_hit(D, "S1_synthetic", "G30") == ("CANDIDATE", ""), "KNOWN/CANDIDATE labelling from the SynLethDB map")
    # 5. gate fires
    D2 = make_synthetic()
    D2.X[:, D2.gpos["BRAF"]] = np.random.default_rng(3).normal(0, 0.15, D2.X.shape[0])
    _, m2 = run_gates(D2, cfg)
    check(not m2, "method gate fires when the BRAF control fails")
    # 6. full pipeline on synthetic data + file outputs + caps
    check(bool(h.loc["H", "nominee_eligible"]) and h.loc["H", "label"] == "CANDIDATE", "planted H (not in prior art) is a CANDIDATE nominee-eligible hit")
    cfg2 = dict(cfg); cfg2["CAP_PER_CLASS"] = 2; cfg2["CAP_TOTAL"] = 2
    summary = full_run(D, cfg2, outdir, ["S1_synthetic"], B=300, log=lambda *a: None)
    th = pd.read_csv(os.path.join(outdir, "thyroid_heldout_consistency.csv"))
    check(summary["classes"]["S1_synthetic"]["outcome"].startswith("SUPPORTED") and "H" in summary["nominees"]["S1_synthetic"], f"synthetic class SUPPORTED at discovery level, nominees {summary['nominees']}")
    check((th.outcome == "supported").all() and len(th) >= 1 and th.n_carriers.iloc[0] == 4, f"held-out thyroid consistency 'supported' for planted carriers ({th.outcome.tolist()})")
    need = ["positive_controls_G1.csv", "S1_synthetic_all_genes.csv.gz", "S1_synthetic_hits.csv", "summary.json", "EXPLORATORY_candidates_batch2_genotype_track.tsv"]
    check(all(os.path.exists(os.path.join(outdir, f)) for f in need), "all fixed output files written")
    cfg3 = dict(cfg); cfg3["CAP_PER_CLASS"] = 1
    ch, _ = select_nominees({"S1_synthetic": df}, cfg3)
    check(len(ch["S1_synthetic"]) <= 1, f"per-class nominee cap respected ({ch})")
    # 7. thyroid consistency rule
    xc = np.array([-1.0, -0.9, -0.2]); check(consistent(xc, 0.0, cfg), "consistency rule: 3 carriers, 3/3 below median and mean well below -> consistent")
    check(not consistent(np.array([-0.05, 0.1, -0.02]), 0.0, cfg), "consistency rule rejects a null-like gene")
    # 8. refusal when the pre-registration hash does not match
    check(not prereg_hash_ok("0" * 64), "--run refuses a wrong pre-registration hash")
    # 9. design constants
    check(set(ATC) <= set(THYROID_LINES) and len(ATC) == 7 and len(THYROID_LINES) == 11, "line-set definitions consistent")
    check(all(g in dict((x[0], 1) for x in G1) for g in G1_METHOD), "method-gate genes are among the G1 controls")
    print("SELFTEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def power_synthetic(outdir, reps=1000, seed=7):
    """Power on SYNTHETIC Chronos values for the real class label structure (lineage x in/ref counts = metadata).
    One planted gene per cell; gene SD within lineage in {0.20, 0.30}; effect in {-0.15, -0.25, -0.35, -0.50, -0.75};
    fraction of in-class lines that respond in {1.0, 0.5}. Hit rule as in the pre-registration with the BH step replaced by
    p <= 0.05 / G (G = 17,087), the most conservative BH threshold (one true positive)."""
    D, info, _ = load_real(read_effect=False, keys=["effect", "model", "mutations", "cn", "common_inferred", "common_controls", "synlethdb_sl", "patient_freq"])
    # synthetic stand-in values: only the label structure of the real classes is used
    rng = np.random.default_rng(seed)
    G = 17087
    zcrit = float(special.ndtri(0.05 / G))
    rows = []
    adm, admitted = admission_table(D, CFG)
    for cname in CLASS_COMPONENTS:
        r, y, blocks = class_design(D, CLASS_COMPONENTS[cname])
        lin = D.lineage[r]
        if not blocks:
            continue
        n = len(r)
        for sd in (0.20, 0.30):
            for eff in (-0.15, -0.25, -0.35, -0.50, -0.75):
                for frac in (1.0, 0.5):
                    hit = 0
                    for _ in range(reps):
                        base = rng.normal(-0.1, 0.15, size=len(np.unique(lin)))  # lineage means
                        lm = dict(zip(np.unique(lin), base))
                        x = np.array([lm[l] for l in lin]) + rng.normal(0, sd, n)
                        resp = y & (rng.random(n) < frac)
                        x = x + np.where(resp, eff, 0.0)
                        xx = x[:, None].astype(np.float32)
                        S = adj_stats(xx, blocks, y)
                        # same-gene permutation-free decision: z-based as in the pipeline
                        ok = (S["T"][0] <= CFG["DELTA_MAX"]) and (S["z"][0] <= zcrit) and (S["mean_in"][0] <= CFG["MEAN_IN_MAX"]) and (S["lolo"][0] <= CFG["LOLO_MAX"])
                        hit += bool(ok)
                    rows.append(dict(class_name=cname, admitted=cname in admitted, n_in=int(y.sum()), W=round(effective_n(blocks), 1), within_lineage_sd=sd,
                                     effect_in_responders=eff, fraction_responding=frac, power=hit / reps, reps=reps))
    os.makedirs(outdir, exist_ok=True)
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(outdir, "power_synthetic.csv"), index=False)
    print(t[(t.fraction_responding == 1.0) & (t.within_lineage_sd == 0.30)].pivot_table(index="class_name", columns="effect_in_responders", values="power").round(2).to_string())
    print("(rows: real class label structure; Chronos values: synthetic; no real gene-effect value read)")
    return t


# ----------------------------------------------------------------------------------------------
# Plumbing test: real metadata + noise matrix
# ----------------------------------------------------------------------------------------------

def plumbing(outdir):
    D, info, _ = load_real(read_effect=False)
    rng = np.random.default_rng(11)
    X = rng.normal(0, 0.2, size=D.X.shape).astype(np.float32)           # noise; no real value is ever read in this mode
    D.X = X
    pos = D.pos
    for gene, comp, v in [("BRAF", "BRAF_V600E", -1.0), ("KRAS", "KRAS_HOT", -1.0), ("NRAS", "NRAS_HOT", -1.0), ("PRMT5", "MTAP_DEL", -0.5), ("MAT2A", "MTAP_DEL", -0.5)]:
        for i in D.ids[(D.geno[comp] == 1).to_numpy()]:
            D.X[pos[i], D.gpos[gene]] += v
    for i in D.ids[(D.geno["TP53"] == 0).to_numpy()]:
        D.X[pos[i], D.gpos["MDM2"]] -= 0.6
    # planted class dependencies on three arbitrary genes (class C5, including its thyroid carriers) to exercise the nominee,
    # held-out and join code paths on the real label structure
    planted = [g for g in ("ACTL6B", "NEUROG2", "ZNF804A") if g in D.gpos]
    for i in D.ids[(D.geno["PI3K_AXIS"] == 1).to_numpy()]:
        for g in planted:
            D.X[pos[i], D.gpos[g]] -= 0.9
    adm, admitted = admission_table(D, CFG)
    dt = pd.read_csv(os.path.join(ROOT, DATA["drug_target"][0]))        # annotation table only; no response value is read here
    cfg = dict(CFG)
    summary = full_run(D, cfg, outdir, admitted, dt=dt, fc=None, B=300, log=print)
    print("plumbing outputs in", outdir, "planted:", planted)
    print("nominees:", summary["nominees"])
    return summary


# ----------------------------------------------------------------------------------------------

def prereg_hash_ok(h):
    if not os.path.exists(PREREG) or not os.path.exists(PREREG_SHA):
        return False
    txt = open(PREREG_SHA).read().split()
    return bool(h) and sha256_file(PREREG) == h and h in txt


def do_run(h):
    if not prereg_hash_ok(h):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md and appear in "
                 "notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.sha256.txt")
    D, info, model = load_real(read_effect=True, keys=list(DATA))
    adm, admitted = admission_table(D, CFG)
    os.makedirs(OUT, exist_ok=True)
    adm.to_csv(os.path.join(OUT, "class_admission.csv"), index=False, float_format="%.4f")
    dt = pd.read_csv(os.path.join(ROOT, DATA["drug_target"][0]))
    fc = pd.read_csv(os.path.join(ROOT, DATA["family_calls_atc"][0]))
    summary = full_run(D, CFG, OUT, admitted, dt=dt, fc=fc)
    summary["data_info"] = info
    summary["admitted_classes"] = admitted
    summary["prereg_sha256"] = h
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=jdefault)
    print("RUN COMPLETE; see", OUT)


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--power", action="store_true")
    g.add_argument("--plumbing", nargs="?", const="", metavar="DIR")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    a = ap.parse_args()
    if a.selftest is not None:
        d = a.selftest or tempfile.mkdtemp(prefix="atcgeno_selftest_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("self-test must not write into the results directory")
        sys.exit(selftest(d))
    if a.check:
        do_check()
    elif a.power:
        power_synthetic(os.path.join(OUT, "power"))
    elif a.plumbing is not None:
        d = a.plumbing or tempfile.mkdtemp(prefix="atcgeno_plumbing_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("plumbing test must not write into the results directory")
        plumbing(d)
    elif a.run:
        do_run(a.prereg_sha256)


if __name__ == "__main__":
    main()
