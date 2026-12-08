#!/usr/bin/env python3
"""POST HOC DEVIATION sensitivity analysis of the frozen ATC adhesion replication test.

NOT the pre-registered test. The frozen outcome (UNINFORMATIVE) is unchanged and is not touched here.
Single deviation (fixed by the reviewer before any value was seen): a gene is testable if it is non-missing in all 3 ATC
lines and non-missing in >= 90% of the 392 reference lines; reference statistics use the available reference lines.
The same criterion defines the gene-matched pool (and bins); line-set nulls draw line sets in which the target genes
are non-missing. Everything else is imported unchanged from the frozen script.

Run once:  python3 -I scripts/EXPLORATORY_atc_adhesion_replication_posthoc.py
"""
import importlib.util
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_adhesion_replication_posthoc")
LABEL = "POST HOC DEVIATION — not the pre-registered test; frozen outcome remains UNINFORMATIVE"
MIN_REF_FRAC = 0.90  # DEVIATION: relaxed testability criterion

_spec = importlib.util.spec_from_file_location("frozen_atc", os.path.join(HERE, "EXPLORATORY_atc_adhesion_replication_analyse.py"))
F = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F)
CFG = F.CFG


def line_null_na(Xnt, lineage_nt, gidx, n, kind, B, rng, geno_mask=None):
    """Copy of frozen line_null. CHANGED: NaN-aware. Line sets are drawn only from reference lines in which all target
    genes are non-missing; the 'remaining' mean uses each gene's available reference lines."""
    Xg = Xnt[:, gidx].astype(np.float64)
    elig = ~np.isnan(Xg).any(1)                      # CHANGED: eligible lines (all targets non-missing)
    cnt = (~np.isnan(Xg)).sum(0)                     # CHANGED: per-gene available reference lines
    Xg = np.where(np.isnan(Xg), 0.0, Xg)             # CHANGED: zero-fill for sums (eligible lines have no NaN)
    tot = Xg.sum(0)
    eidx = np.flatnonzero(elig)                      # CHANGED
    if kind == "mixed":
        pass
    elif kind == "lineage":
        levels = [l for l in pd.unique(lineage_nt[eidx]) if (lineage_nt[eidx] == l).sum() >= n]   # CHANGED: eligible only
        idx_by = {l: eidx[lineage_nt[eidx] == l] for l in levels}                                  # CHANGED
    elif kind == "genotype":
        gpool = np.flatnonzero(geno_mask & elig)     # CHANGED: & elig
        if len(gpool) < n + 3:
            return None
    out = np.empty(B)
    for b in range(B):
        if kind == "mixed":
            idx = rng.choice(eidx, n, replace=False)  # CHANGED: eidx instead of N
        elif kind == "lineage":
            l = levels[rng.integers(len(levels))]
            idx = rng.choice(idx_by[l], n, replace=False)
        else:
            idx = rng.choice(gpool, n, replace=False)
        s = Xg[idx].sum(0)
        out[b] = ((s / n) - (tot - s) / (cnt - n)).mean()   # CHANGED: cnt (per-gene) instead of N - n
    return out


def evaluate_set_na(X, atc_rows, nt_rows, lineage_nt, geno_nt, targets, pool_mask, floor, cfg, rng, with_geno=True):
    """Copy of frozen evaluate_set. CHANGED lines: nan-aware reference mean/SD, nan-aware line null."""
    n = len(atc_rows)
    Xnt = X[nt_rows]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mean_ref = np.nanmean(Xnt, axis=0, dtype=np.float64)   # CHANGED (was .mean)
        sd_ref = np.nanstd(Xnt, axis=0, dtype=np.float64)      # CHANGED (was .std)
    mean_atc = X[atc_rows].mean(0, dtype=np.float64)
    delta_g = mean_atc - mean_ref
    mb, bins = F.make_bins(mean_ref, sd_ref, pool_mask, cfg["N_MEAN_BINS"], cfg["N_SD_BINS"])
    obs = float(delta_g[targets].mean())
    line_delta = [float((X[r, targets] - mean_ref[targets]).mean()) for r in atc_rows]
    null_gene = F.gene_matched_null(delta_g, mb, bins, pool_mask, targets, cfg["B_GENE"], rng, cfg["MIN_BIN"])
    nl = {k: line_null_na(Xnt, lineage_nt, targets, n, k, cfg["B_LINE"], rng, geno_nt if k == "genotype" else None)  # CHANGED
          for k in (["mixed", "lineage"] + (["genotype"] if with_geno and geno_nt is not None else []))}
    res = dict(n_genes=int(len(targets)), shift_observed=obs, line_shifts=line_delta,
               n_lines_below=int(sum(d <= cfg["LINE_BELOW"] for d in line_delta)),
               p_gene_matched=F.pval_le(null_gene, obs),
               null_gene_q05=float(np.quantile(null_gene, 0.05)), null_gene_median=float(np.median(null_gene)),
               n_pool_genes=int(pool_mask.sum()))
    Xt = Xnt[:, targets]
    res["n_reference_lines_all_targets_nonmissing"] = int((~np.isnan(Xt).any(1)).sum())
    for k, v in nl.items():
        if v is None:
            res["p_line_" + k] = None
            continue
        res["p_line_" + k] = F.pval_le(v, obs)
        res["null_line_%s_q05" % k] = float(np.quantile(v, 0.05))
        res["null_line_%s_median" % k] = float(np.median(v))
    rule = (obs <= floor and obs < 0 and res["n_lines_below"] >= cfg["MIN_LINES_BELOW"]
            and res["p_gene_matched"] <= cfg["ALPHA"] and res["p_line_lineage"] <= cfg["ALPHA"])
    res["rule_met"] = bool(rule)
    if res.get("p_line_genotype") is not None:
        res["also_significant_vs_BRAF_V600E_coherent_null"] = bool(res["p_line_genotype"] <= cfg["ALPHA"])
    return res


def main():
    F.verify_hashes(F.DATA)
    P = F.prepare()
    syms, X, nt_rows, atc_rows = P["syms"], P["X"], P["nt_rows"], P["atc_rows"]
    assert len(nt_rows) == 392 and len(atc_rows) == 3
    gi = {s: i for i, s in enumerate(syms)}
    rng = np.random.default_rng(CFG["SEED"])
    # --- relaxed testability (DEVIATION) ---
    atc_ok = ~np.isnan(X[atc_rows]).any(0)
    ref_n = (~np.isnan(X[nt_rows])).sum(0)
    testable = atc_ok & (ref_n >= MIN_REF_FRAC * len(nt_rows))
    # gates + power: identical to frozen (complete genes)
    hp_idx = np.array([gi[g] for g in P["hp"] if g in gi and P["complete"][gi[g]]])
    hn_idx = np.array([gi[g] for g in P["hn"] if g in gi and P["complete"][gi[g]]])
    gates, gates_ok = F.run_gates(X, syms, P["lines"], atc_rows, nt_rows, P["braf_nt"], P["kras_nt"], hp_idx, hn_idx, CFG)
    hyp = [g for g in F.HYPOTHESIS if g in gi and testable[gi[g]]]
    all_present = len(hyp) == len(F.HYPOTHESIS)
    hyp_idx = np.array([gi[g] for g in hyp])
    sec_syms = [g for g in P["kegg"] if g not in F.HYPOTHESIS and g not in set(P["hp"]) and g in gi and testable[gi[g]]]
    sec_idx = np.array([gi[g] for g in sec_syms])
    excl = np.zeros(len(syms), dtype=bool)
    for g in list(F.HYPOTHESIS) + P["kegg"] + list(P["hp"]):
        if g in gi:
            excl[gi[g]] = True
    pool = testable & ~excl                              # DEVIATION: relaxed pool (frozen: complete & ~excl)
    pool_frozen = P["complete"] & ~excl
    lin_nt = P["lin"][nt_rows]
    geno_nt = P["braf_nt"]
    os.makedirs(OUT, exist_ok=True)
    gates.to_csv(os.path.join(OUT, "gates.csv"), index=False, float_format="%.6g")
    ref_med_c = np.median(X[nt_rows], axis=0)            # identical to frozen (power pool uses complete genes)
    ppool = pool_frozen & (ref_med_c > CFG["PANESS_MEDIAN"])
    pn = F.power_null(X, nt_rows, lin_nt, ppool, 3, len(hyp_idx) if len(hyp_idx) else 4, CFG["B_POWER"], rng)
    pw, crit = F.power_at(pn, CFG["DELTA_STAR"], CFG["FLOOR_PRIMARY"])
    summary = dict(label=LABEL, config=CFG, relaxed_criterion="non-missing in all 3 ATC lines and in >= 90% of 392 reference lines",
                   gates_all_pass=gates_ok, hypothesis_genes_testable=hyp, power_at_delta_star=pw, power_critical_value=crit,
                   power_note="power simulation identical to frozen (complete-gene pool)",
                   n_testable_genes_relaxed=int(testable.sum()), n_complete_genes_frozen=int(P["complete"].sum()),
                   n_pool_relaxed=int(pool.sum()), n_pool_frozen=int(pool_frozen.sum()),
                   secondary_set=F.SECONDARY_LABEL + " (testable under relaxed criterion)", secondary_n=len(sec_idx),
                   n_reference_lines=int(len(nt_rows)))
    primary = None
    if all_present:
        primary = evaluate_set_na(X, atc_rows, nt_rows, lin_nt, geno_nt, hyp_idx, pool, CFG["FLOOR_PRIMARY"], CFG, rng)
        rows = []
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for g, i in zip(hyp, hyp_idx):
                col = X[nt_rows, i]
                ok = ~np.isnan(col)
                r = dict(gene=g, n_reference_lines_used=int(ok.sum()), reference_mean=float(col[ok].mean()),
                         reference_median=float(np.median(col[ok])))
                for ln, rr in zip(F.ATC_LINES, atc_rows):
                    r["value_" + ln] = float(X[rr, i])
                r["atc_mean"] = float(X[atc_rows, i].mean())
                r["atc_minus_reference_mean"] = r["atc_mean"] - r["reference_mean"]
                rows.append(r)
        pg = pd.DataFrame(rows)
        pg.to_csv(os.path.join(OUT, "primary_per_gene.csv"), index=False, float_format="%.6g")
        summary["primary"] = primary
        summary["primary_per_gene"] = rows
    if len(sec_idx) >= 20:
        summary["secondary"] = evaluate_set_na(X, atc_rows, nt_rows, lin_nt, geno_nt, sec_idx, pool, CFG["FLOOR_SECONDARY"], CFG, rng)
    verdict = F.decide(gates_ok, all_present, primary or dict(rule_met=False), pw, CFG)
    summary["verdict_under_relaxed_criterion"] = verdict
    summary["verdict_note"] = "Post hoc sensitivity only; the frozen verdict stays UNINFORMATIVE."
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(LABEL)
    print("RUN COMPLETE:", verdict, "| see", OUT)


if __name__ == "__main__":
    main()
