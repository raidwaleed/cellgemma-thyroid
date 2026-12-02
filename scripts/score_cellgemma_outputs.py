#!/usr/bin/env python3
"""Pre-registered scoring of CellGemma raw outputs (notes/PREREGISTRATION.md, section 3). No GDSC data touched here.
Input : cellgemma_raw_outputs.csv (from notebooks/run_cellgemma.py)
Output: per-generation scores and per-(line,drug,conc) aggregates."""
import sys, json, hashlib
import numpy as np, pandas as pd
K, MIN_DIR = 100, 20
GS = json.load(open("data/genesets/preregistered_genesets_frozen.json"))["sets"]
DEATH, PROL, PROL_ALT = set(GS["DEATH_STRESS"]), set(GS["PROLIF_HALLMARK"]), set(GS["PROLIF_WHITFIELD"])
def parse(text):
    up, dn, seen = [], [], set()
    for t in str(text).split():
        if len(t) > 1 and t[0] in "+-":
            g = t[1:].upper()
            if g not in seen:
                seen.add(g); (up if t[0] == "+" else dn).append(g)
    return up, dn
def frac(lst, S): return sum(g in S for g in lst) / len(lst)
def score_row(text):
    up, dn = parse(text)
    r = dict(n_up=len(up), n_down=len(dn), S_len=len(up) + len(dn))
    if len(up) < MIN_DIR or len(dn) < MIN_DIR:
        r.update(CD=np.nan, P=np.nan, S1=np.nan, P_alt=np.nan, S1_alt=np.nan); return r
    U, D = up[:K], dn[:K]
    cd = frac(U, DEATH) - frac(D, DEATH)
    p = frac(D, PROL) - frac(U, PROL)
    pa = frac(D, PROL_ALT) - frac(U, PROL_ALT)
    r.update(CD=cd, P=p, S1=cd + p, P_alt=pa, S1_alt=cd + pa)
    return r
def main(inp, out_prefix):
    raw = pd.read_csv(inp)
    sc = pd.DataFrame([score_row(t) for t in raw.raw_text])
    g = pd.concat([raw.drop(columns=["raw_text"]), sc], axis=1)
    g.to_csv(out_prefix + "_per_generation.csv", index=False)
    key = ["model_id", "cell_line", "drug_id", "drug_name", "conc_uM"]
    agg = g.groupby(key).agg(n_reps=("rep", "count"), n_reps_scored=("S1", "count"),
                             S1=("S1", "mean"), S1_sd=("S1", "std"), CD=("CD", "mean"), P=("P", "mean"),
                             S1_alt=("S1_alt", "mean"), S_len=("S_len", "mean"),
                             frac_truncated=("finished_eos", lambda x: 1 - x.mean())).reset_index()
    agg.to_csv(out_prefix + "_per_condition.csv", index=False)
    print(agg.describe().T[["count", "mean", "std"]])
if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
