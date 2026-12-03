#!/usr/bin/env python3
"""EXPLORATORY Test A of notes/PREREG_FOLLOWUP.md section 2: test the two components of S1 separately.

  S_death  = CD  (death/stress index)          A1: T_death  = mean over 13 lines of Spearman(CD, AUC)
  S_prolif = P   (proliferation-suppression)   A2: T_prolif = mean over 13 lines of Spearman(P,  AUC)

EXPLORATORY because the GDSC2 outcome was already known when this test was specified (PREREG_FOLLOWUP.md section 0).
Everything else is copied from scripts/step4_compare_gdsc.py so the machinery is identical to the failed primary test:
same 142 GDSC2 drugs, same pairwise-complete handling, same drug-label permutation (one permutation applied to all 13
lines at once), same p formula (1 + #{T_perm <= T_obs}) / (1 + N), same B1, same partial Spearman, same bootstrap.
Differences fixed by PREREG_FOLLOWUP.md: seed 20261204 (one generator, used in this order: A1 permutations, A2
permutations, then bootstrap CIs); Holm across A1 and A2; success = T < 0 AND Holm p < 0.05 AND rho < 0 in >= 9/13 lines.
Run from the repo root:  python scripts/EXPLORATORY_component_test.py
"""
import json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results/EXPLORATORY_component_test"; OUT.mkdir(parents=True, exist_ok=True)
NPERM, NBOOT, RNG = 10000, 2000, np.random.default_rng(20261204)
LINES = ["8305C", "8505C", "ASH-3", "B-CPAP", "BHT-101", "CAL-62", "FTC-133", "HTC-C3", "IHH-4", "ML-1", "RO82-W-1", "TT", "TT2609-C02"]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

COND = ROOT / "results/full142_combined/scores_per_condition.csv"
TIDY = ROOT / "data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv"
G2 = ROOT / "data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv"
PANEL = ROOT / "drug_panel.csv"
# hashes fixed in PREREG_FOLLOWUP.md / step-4 run records: refuse to compute anything if an input differs
EXPECT = {COND: "55d2d43761ac91ad6513815ea95168bf6d06d8c2582d08395ed3dca925e4e0ba",
          G2: "73d968832cbaffeeab73793eb1f1970a5f076398b285d9cb37ffd783296ab1b4",
          PANEL: "3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02"}
for p, h in EXPECT.items():
    assert sha(p) == h, f"input hash mismatch for {p}: refusing to run"
hashes = {str(p.relative_to(ROOT)): sha(p) for p in [COND, TIDY, G2, PANEL, ROOT / "notes/PREREG_FOLLOWUP.md"]}

panel = pd.read_csv(PANEL)
cond = pd.read_csv(COND); cond = cond[cond.drug_id.astype(str) != "CTRL_DMSO"].copy(); cond["drug_id"] = cond.drug_id.astype(int)
tidy = pd.read_csv(TIDY)
g2_ids = panel[panel.gdsc_dataset == "GDSC2"].gdsc_drug_id.tolist()
DRUGS = sorted(g2_ids, key=lambda d: int(panel.set_index("gdsc_drug_id").run_order[d]))
assert len(DRUGS) == 142

def mat(df, col, ids, line_col="cell_line", drug_col="drug_id"):
    m = df.pivot_table(index=line_col, columns=drug_col, values=col, aggfunc="first")
    return m.reindex(index=LINES, columns=ids).to_numpy(float)

S1 = mat(cond, "S1", DRUGS); CD = mat(cond, "CD", DRUGS); P = mat(cond, "P", DRUGS)
tg = tidy[tidy.dataset == "GDSC2"]
AUC = mat(tg, "AUC", DRUGS, "cell_line_name", "gdsc_drug_id")
sid13 = set(tidy.sanger_model_id)
g2 = pd.read_csv(G2, usecols=["SANGER_MODEL_ID", "CANCER_TYPE", "DRUG_ID", "AUC"])
g2nt = g2[(~g2.CANCER_TYPE.astype(str).str.contains("hyroid")) & (~g2.SANGER_MODEL_ID.isin(sid13)) & (g2.DRUG_ID.isin(DRUGS))]
B1 = np.tile(g2nt.groupby("DRUG_ID").AUC.mean().reindex(DRUGS).to_numpy(float), (len(LINES), 1))

def sp(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    if m.sum() < 4: return np.nan, int(m.sum())
    return stats.spearmanr(x[m], y[m]).statistic, int(m.sum())
def per_line(X, Y):
    r = [sp(X[i], Y[i]) for i in range(len(LINES))]
    return np.array([a for a, _ in r]), np.array([b for _, b in r])
def T_stat(X, Y): return np.nanmean(per_line(X, Y)[0])
def perm_primary(X, Y):
    tobs = T_stat(X, Y); ts = np.empty(NPERM)
    for k in range(NPERM):
        ts[k] = T_stat(X[:, RNG.permutation(X.shape[1])], Y)
    return tobs, (1 + (ts <= tobs).sum()) / (1 + NPERM), ts
def boot_ci(x, y):
    m = ~np.isnan(x) & ~np.isnan(y); x, y = x[m], y[m]; n = len(x); b = []
    for _ in range(NBOOT):
        i = RNG.integers(0, n, n)
        if len(set(x[i])) > 1 and len(set(y[i])) > 1: b.append(stats.spearmanr(x[i], y[i]).statistic)
    return np.percentile(b, [2.5, 97.5])
def partial(x, y, z):
    m = ~np.isnan(x) & ~np.isnan(y) & ~np.isnan(z)
    rxy = stats.spearmanr(x[m], y[m]).statistic; rxz = stats.spearmanr(x[m], z[m]).statistic; ryz = stats.spearmanr(y[m], z[m]).statistic
    return (rxy - rxz * ryz) / np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
def holm(ps):
    ps = np.asarray(ps, float); o = np.argsort(ps); adj = np.empty_like(ps); run = 0
    for k, i in enumerate(o):
        run = max(run, min(1, (len(ps) - k) * ps[i])); adj[i] = run
    return adj

# sanity checks (section 2.3): the decomposition holds and the published S1 result is reproduced
ok = ~np.isnan(S1)
identity_max_abs_err = float(np.nanmax(np.abs(CD[ok] + P[ok] - S1[ok])))
assert identity_max_abs_err < 1e-9, identity_max_abs_err
T_S1_check = float(T_stat(S1, AUC))

R = {"LABEL": "EXPLORATORY (outcome already known when specified; see notes/PREREG_FOLLOWUP.md section 0)",
     "input_sha256": hashes, "n_gdsc2_drugs": len(DRUGS), "seed": 20261204, "n_perm": NPERM,
     "check_identity_CD_plus_P_equals_S1_max_abs_err": identity_max_abs_err,
     "check_T_S1_reproduced": T_S1_check, "check_T_S1_published": -0.0134}

tab = pd.DataFrame({"cell_line": LINES})
res = {}
for key, X in [("A1_S_death_CD", CD), ("A2_S_prolif_P", P)]:
    T, p, _ = perm_primary(X, AUC)
    rho, n = per_line(X, AUC)
    res[key] = dict(T=float(T), p_one_sided=float(p), n_lines_rho_neg=int((rho < 0).sum()), n_pairs=int(n.sum()))
    tab[f"{key}_rho"] = rho; tab[f"{key}_n"] = n
adj = holm([res["A1_S_death_CD"]["p_one_sided"], res["A2_S_prolif_P"]["p_one_sided"]])
for k, a in zip(["A1_S_death_CD", "A2_S_prolif_P"], adj):
    r = res[k]; r["p_holm"] = float(a)
    r["supported_by_prereg_rule"] = bool(r["T"] < 0 and a < 0.05 and r["n_lines_rho_neg"] >= 9)
R["tests"] = res

# descriptive (section 2.3)
for key, X in [("A1_S_death_CD", CD), ("A2_S_prolif_P", P)]:
    cis = [boot_ci(X[i], AUC[i]) for i in range(len(LINES))]
    tab[f"{key}_ci95_lo"] = [c[0] for c in cis]; tab[f"{key}_ci95_hi"] = [c[1] for c in cis]
    tab[f"{key}_partial_given_B1"] = [partial(X[i], AUC[i], B1[i]) for i in range(len(LINES))]
tab["spearman_CD_vs_P"] = [sp(CD[i], P[i])[0] for i in range(len(LINES))]
R["descriptive"] = dict(
    mean_partial_CD_AUC_given_B1=float(tab.A1_S_death_CD_partial_given_B1.mean()),
    mean_partial_P_AUC_given_B1=float(tab.A2_S_prolif_P_partial_given_B1.mean()),
    mean_spearman_CD_vs_P=float(tab.spearman_CD_vs_P.mean()),
    mean_sd_CD=float(np.nanmean(np.nanstd(CD, 1))), mean_sd_P=float(np.nanmean(np.nanstd(P, 1))))

tab.to_csv(OUT / "EXPLORATORY_component_per_line.csv", index=False)
json.dump(R, open(OUT / "EXPLORATORY_component_summary.json", "w"), indent=1)
print(json.dumps(R, indent=1))
print(tab.round(3).to_string(index=False))
