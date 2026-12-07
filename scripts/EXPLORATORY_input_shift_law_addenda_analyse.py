#!/usr/bin/env python3
"""PREREG IV Addendum A (unsubsampled A549 ladder) and Addendum B (HT-29 replication) analysis.
Implements exactly the frozen rules in notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md and _B.md, reusing
the SHA-checked PREREG III scorer via scripts/EXPLORATORY_input_shift_analyse.py.

Run: python3 -I scripts/EXPLORATORY_input_shift_law_addenda_analyse.py
"""
from __future__ import annotations
import importlib.util, json, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location("isa", ROOT / "scripts/EXPLORATORY_input_shift_analyse.py")
isa = importlib.util.module_from_spec(_spec)
sys.modules["isa"] = isa
_spec.loader.exec_module(isa)

R = ROOT / "results"
PRIOR = R / "EXPLORATORY_input_shift/cellgemma_raw_outputs.csv"
V2 = R / "EXPLORATORY_input_shift_law/raw/cellgemma_raw_outputs.csv"
RUN2 = R / "EXPLORATORY_input_shift_law/run2/raw/cellgemma_raw_outputs.csv"
TRUTH_A = R / "EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
TRUTH_H = R / "EXPLORATORY_input_shift_law/line2/truth/EXPLORATORY_tahoe_HT29_5uM_24drugs.parquet"
DRUGS = R / "EXPLORATORY_input_shift/inputs/drugs_24.csv"
OUT = R / "EXPLORATORY_input_shift_law/run2/analysis"
N_BOOT = 20000


def boot_ci(x, seed):
    x = np.asarray(x, dtype=np.float64); x = x[np.isfinite(x)]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(N_BOOT, len(x)))
    m = x[idx].mean(axis=1)
    return {"mean": float(x.mean()), "lo": float(np.percentile(m, 2.5)), "hi": float(np.percentile(m, 97.5)), "n": int(len(x))}


def score_rows(rows, truth_map, drugs, parse):
    """per-drug mean M1/M2/M3 over scorable generations (score each generation, then average)."""
    out = {}
    for d in drugs:
        sub = rows[rows["tahoe_drug"].astype(str).str.strip() == d]
        acc = {"M1": [], "M2": [], "M3": []}
        for r in sub.itertuples(index=False):
            up, dn, pos = isa.parse_with_positions(r.raw_text, frozen_parse=parse)
            sc = isa.score_gene_lists(up, dn, pos, truth_map[d])
            if sc["scorable"]:
                for k in acc:
                    if np.isfinite(sc[k]):
                        acc[k].append(sc[k])
        out[d] = {k: (float(np.mean(v)) if v else float("nan")) for k, v in acc.items()}
        out[d]["n"] = len(sub)
    return out


def vec(pm, drugs, m="M1"):
    return np.array([pm[d][m] for d in drugs], dtype=np.float64)


def ident_matrix(rows, truth_map, drugs, parse):
    """M[i, j] = mean M1 of generations made for drug i scored against measured truth of drug j."""
    M = np.full((len(drugs), len(drugs)), np.nan)
    for i, di in enumerate(drugs):
        sub = rows[rows["tahoe_drug"].astype(str).str.strip() == di]
        parsed = [isa.parse_with_positions(t, frozen_parse=parse) for t in sub["raw_text"]]
        for j, dj in enumerate(drugs):
            v = [isa.score_gene_lists(u, d, p, truth_map[dj])["M1"] for u, d, p in parsed]
            v = [x for x in v if np.isfinite(x)]
            M[i, j] = np.mean(v) if v else np.nan
    return M


def main():
    parse = isa.load_frozen_parse(isa.SCORER_PATH)
    ctl = json.loads(isa.CONTROLS_PATH.read_text())["tahoe"]
    universe = [g.upper() for g in ctl["genes"]]
    uset = set(universe)
    delta = {k.upper(): float(v) for k, v in json.loads(isa.DELTA_PATH.read_text()).items()}
    drugs = pd.read_csv(DRUGS).sort_values("tahoe_drug")["tahoe_drug"].astype(str).str.strip().tolist()
    tA = isa.build_drug_truth_map(pd.read_parquet(TRUTH_A), universe_set=uset)
    tH = isa.build_drug_truth_map(pd.read_parquet(TRUTH_H), universe_set=uset)
    assert all(d in tA and d in tH for d in drugs)
    prior, v2, run2 = pd.read_csv(PRIOR), pd.read_csv(V2), pd.read_csv(RUN2)
    arm = lambda df, a: df[df["arm"].astype(str).str.strip() == a]

    # integrity of the new run
    keys = list(zip(run2["arm"], run2["profile_idx"], run2["tahoe_drug"], run2["rep"]))
    integ = {"rows": len(run2), "dup_keys": len(keys) - len(set(keys)),
             "arms": run2["arm"].value_counts().to_dict(),
             "finite_ok_all": bool((run2["finite_ok"].astype(str).isin(["1", "True", "true"])).all()),
             "errors": int(run2["error"].fillna("").astype(str).str.len().gt(0).sum()),
             "frac_truncated_by_arm": {a: float(1 - (g["finished_eos"].astype(str).isin(["1", "True", "true"])).mean())
                                       for a, g in run2.groupby("arm")}}

    # ---------------- Addendum A (A549) ----------------
    pm = {"k1": score_rows(arm(prior, "T"), tA, drugs, parse), "M": score_rows(arm(prior, "M"), tA, drugs, parse)}
    for a in ("k3", "k10", "k30", "d1543"):
        pm[a] = score_rows(arm(v2, a), tA, drugs, parse)
    for a in ("u3", "u10", "u30", "u100"):
        pm[a] = score_rows(arm(run2, a), tA, drugs, parse)
    lad = ["k1", "u3", "u10", "u30", "u100"]; ks = [1, 3, 10, 30, 100]
    m1 = {a: float(np.nanmean(vec(pm[a], drugs))) for a in pm}
    m2 = {a: float(np.nanmean(vec(pm[a], drugs, "M2"))) for a in pm}
    m3 = {a: float(np.nanmean(vec(pm[a], drugs, "M3"))) for a in pm}
    rho = float(stats.spearmanr(np.log(ks), [m1[a] for a in lad]).statistic)
    d_m1 = boot_ci(vec(pm["k1"], drugs) - vec(pm["u100"], drugs), 20261212)
    A1 = bool(rho < 0 and d_m1["mean"] > 0.02)
    A1eq = bool(d_m1["lo"] >= -0.02 and d_m1["hi"] <= 0.02)
    u_mean = np.mean([vec(pm[a], drugs, "M2") for a in ("u3", "u10", "u30", "u100")], axis=0)
    k_mean = np.mean([vec(pm[a], drugs, "M2") for a in ("k3", "k10", "k30", "d1543")], axis=0)
    k1m2 = vec(pm["k1"], drugs, "M2")
    d_u, d_k = boot_ci(k1m2 - u_mean, 20261212), boot_ci(k1m2 - k_mean, 20261212)
    d_ku = boot_ci((k1m2 - k_mean) - (k1m2 - u_mean), 20261212)
    if d_u["lo"] > 0:
        A2 = "aggregation lowers M2"
    elif d_u["lo"] <= 0 <= d_u["hi"] and d_ku["lo"] > 0:
        A2 = "resampling, not aggregation"
    else:
        A2 = "unresolved"
    addA = {"M1": m1, "M2": m2, "M3": m3, "spearman_M1_logk_unsubsampled": rho,
            "M1_k1_minus_u100": d_m1, "A1_degradation_supported": A1, "A1eq_equivalence_declared": A1eq,
            "A1_verdict": "degradation" if A1 else ("equivalent within 0.02" if A1eq else "inconclusive"),
            "M2_d_u": d_u, "M2_d_k": d_k, "M2_d_k_minus_d_u": d_ku, "A2_verdict": A2,
            "paired_M1_u_minus_k": {f"u{k}-k{k}": boot_ci(vec(pm[f"u{k}"], drugs) - vec(pm[f"k{k}" if k != 100 else "d1543"], drugs), 20261212)
                                    for k in (3, 10, 30, 100)}}

    # ---------------- Addendum B (HT-29) ----------------
    ph = {a: score_rows(arm(run2, a), tH, drugs, parse) for a in ("h_k1", "h_u100", "h_d500")}
    u_g, d_g, pos_g = isa.build_baseline_g(delta, universe)
    gH = np.array([isa.score_gene_lists(u_g, d_g, pos_g, tH[d])["M1"] for d in drugs])
    b1 = isa.sign_flip_permutation_test(vec(ph["h_k1"], drugs) - gH, seed=20261214)
    B1 = bool(b1["delta"] > 0 and b1["p_one_sided"] < 0.05)
    idm = {a: ident_matrix(arm(run2, a), tH, drugs, parse) for a in ("h_k1", "h_u100", "h_d500")}
    ident = {}
    for a, M in idm.items():
        correct = (np.nanargmax(M, axis=1) == np.arange(len(drugs))).astype(float)
        off = (np.nansum(M) - np.nansum(np.diag(M))) / (M.size - len(drugs))
        ident[a] = {"top1": boot_ci(correct, 20261213), "diag_mean": float(np.nanmean(np.diag(M))), "offdiag_mean": float(off)}
        pd.DataFrame(M, index=drugs, columns=drugs).to_csv(OUT / f"HT29_ident_M1_matrix_{a}.csv")
    B2 = bool(ident["h_k1"]["top1"]["lo"] > 0.25)
    b3 = boot_ci(vec(ph["h_k1"], drugs) - vec(ph["h_u100"], drugs), 20261213)
    B3 = "equivalent within 0.02" if (b3["lo"] >= -0.02 and b3["hi"] <= 0.02) else ("degradation" if b3["lo"] > 0 else "inconclusive")
    b4 = boot_ci(vec(ph["h_u100"], drugs) - vec(ph["h_d500"], drugs), 20261213)
    B4 = bool(b4["lo"] > 0)
    addB = {"M1": {a: float(np.nanmean(vec(ph[a], drugs))) for a in ph},
            "M2": {a: float(np.nanmean(vec(ph[a], drugs, "M2"))) for a in ph},
            "M3": {a: float(np.nanmean(vec(ph[a], drugs, "M3"))) for a in ph},
            "baseline_G_M1": float(np.nanmean(gH)),
            "B1_validity": {"perm": b1, "replicated": B1},
            "B2_identification": {"by_arm": ident, "replicated": B2, "chance": 1 / 24},
            "B3_pooling": {"M1_h_k1_minus_h_u100": b3, "verdict": B3},
            "B4_low_depth": {"M1_h_u100_minus_h_d500": b4, "replicated": B4}}

    summary = {"label": "EXPLORATORY (PREREG IV Addenda A and B)", "integrity_run2": integ,
               "addendum_A_A549": addA, "addendum_B_HT29": addB,
               "input_sha256": {p.name + "@" + p.parent.parent.name: isa.sha256_file(p) for p in (PRIOR, V2, RUN2, TRUTH_A, TRUTH_H)}}
    rows = [{"line": "A549", "point": a, "tahoe_drug": d, **{k: pm[a][d][k] for k in ("M1", "M2", "M3", "n")}} for a in pm for d in drugs]
    rows += [{"line": "HT-29", "point": a, "tahoe_drug": d, **{k: ph[a][d][k] for k in ("M1", "M2", "M3", "n")}} for a in ph for d in drugs]
    pd.DataFrame(rows).to_csv(OUT / "EXPLORATORY_addenda_per_drug_metrics.csv", index=False)
    (OUT / "EXPLORATORY_addenda_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    main()
