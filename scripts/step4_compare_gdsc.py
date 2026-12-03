#!/usr/bin/env python3
"""Step 4 (+ Step-5 flags): compare frozen CellGemma tier-A scores with GDSC 8.5 measurements, exactly as
notes/PREREGISTRATION.md sections 4-5 specify. Written 3 Dec 2026 (Asia/Makassar) AFTER scoring was frozen.
Run from the project root:  venv_analysis/bin/python scripts/step4_compare_gdsc.py

Pre-committed choices for things the prereg does not pin down (written before any result was looked at):
  * Condition S1 = mean over scored repeats (scorer output); a condition with 0 scored repeats is NA and the drug is
    dropped for that line only (pairwise-complete), as is any line x drug pair without a GDSC curve.
  * Permutation p-values: 10,000 draws, numpy seed 20261203, p = (1 + #{T_perm <= T_obs}) / (1 + 10,000).
  * Line-centering (Secondary 1, F3): per line, subtract the mean over the GDSC2 drugs that have BOTH values.
  * Partial Spearman = Pearson partial correlation of ranks (standard formula from the three pairwise Spearman rhos).
  * B1 = mean GDSC2 AUC per drug over all GDSC2 lines whose CANCER_TYPE is not thyroid and not one of the 13 lines.
  * 95% CIs for per-line rho: percentile bootstrap over drugs, 2,000 resamples (descriptive only).
  * "max conc >= 5 uM" robustness subset: drugs whose GDSC max conc is >= 5 uM on every one of the 13 lines.
  * F1 replicate stability: S1_sd <= median S1_sd over all GDSC2 tier-A conditions; NA SD (<2 scored reps) = not stable.
  * EXPLORATORY (labelled, not in prereg): Pearson r; 'overall' drug-level rank agreement (Spearman of per-drug mean S1
    over lines vs per-drug mean AUC over lines); per-pathway-group mean percentile gap (pm - pg); sensitivity that
    drops every generation that ended on EOS before the 1,024-token cap ('short' outputs) and recomputes S1.
    One-sided generations (<20 up or <20 down) are already NA under the frozen scoring rule, so no extra rule is needed.
"""
import json, hashlib, itertools
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
import os  # optional overrides (default = the original tier-A step-4 run, unchanged)
OUT = Path(os.environ.get("STEP4_OUT", ROOT / "results/step4_comparison")); OUT.mkdir(parents=True, exist_ok=True)
NPERM, NBOOT, RNG = 10000, 2000, np.random.default_rng(20261203)
LINES = ["8305C", "8505C", "ASH-3", "B-CPAP", "BHT-101", "CAL-62", "FTC-133", "HTC-C3", "IHH-4", "ML-1", "RO82-W-1", "TT", "TT2609-C02"]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

# ---------------------------------------------------------------- inputs
RAW = Path(os.environ.get("STEP4_RAW", ROOT / "results/tierA_runpod/cellgemma_raw_outputs.csv"))
COND = Path(os.environ.get("STEP4_COND", ROOT / "results/tierA_runpod/score_parsecheck/tierA_per_condition.csv"))
GEN = Path(os.environ.get("STEP4_GEN", ROOT / "results/tierA_runpod/score_parsecheck/tierA_per_generation.csv"))
TIDY = ROOT / "data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv"
G2 = ROOT / "data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv"
PANEL = ROOT / "drug_panel.csv"
hashes = {str(p.relative_to(ROOT)): sha(p) for p in [RAW, COND, GEN, TIDY, G2, PANEL, ROOT / "scripts/score_cellgemma_outputs.py",
                                                     ROOT / "notes/PREREGISTRATION.md"]}
panel = pd.read_csv(PANEL)
cond = pd.read_csv(COND); cond = cond[cond.drug_id.astype(str) != "CTRL_DMSO"].copy(); cond["drug_id"] = cond.drug_id.astype(int)
dmso = pd.read_csv(COND); dmso = dmso[dmso.drug_id.astype(str) == "CTRL_DMSO"]
gen = pd.read_csv(GEN); gen = gen[gen.drug_id.astype(str) != "CTRL_DMSO"].copy(); gen["drug_id"] = gen.drug_id.astype(int)
tidy = pd.read_csv(TIDY)
MAX_RO = int(os.environ.get("STEP4_MAX_RUN_ORDER", 50))   # 50 = tier A; 158 = full panel (only GDSC2 drugs were run beyond 50)
tierA = panel[panel.run_order <= MAX_RO]
g2_ids = tierA[tierA.gdsc_dataset == "GDSC2"].gdsc_drug_id.tolist()
g1_ids = panel[(panel.run_order <= 50) & (panel.gdsc_dataset == "GDSC1")].gdsc_drug_id.tolist()
name = dict(zip(panel.gdsc_drug_id, panel.drug_name))
meta = panel.set_index("gdsc_drug_id")[["drug_name", "pathway_group", "gdsc_pathway", "gdsc_putative_target", "seen_tier", "gdsc_max_conc_uM"]]
DRUGS = sorted(g2_ids, key=lambda d: int(panel.set_index("gdsc_drug_id").run_order[d]))

def mat(df, col, ids, line_col="cell_line", drug_col="drug_id"):
    m = df.pivot_table(index=line_col, columns=drug_col, values=col, aggfunc="first")
    return m.reindex(index=LINES, columns=ids).to_numpy(float)

S1 = mat(cond, "S1", DRUGS); S1alt = mat(cond, "S1_alt", DRUGS); SLEN = mat(cond, "S_len", DRUGS); SD = mat(cond, "S1_sd", DRUGS)
tg = tidy[tidy.dataset == "GDSC2"]
AUC = mat(tg, "AUC", DRUGS, "cell_line_name", "gdsc_drug_id"); LNIC = mat(tg, "LN_IC50", DRUGS, "cell_line_name", "gdsc_drug_id")
MAXC = mat(tg, "max_conc_uM", DRUGS, "cell_line_name", "gdsc_drug_id")

# B1: pan-cancer (non-thyroid) mean AUC per drug, GDSC2 only
sid13 = set(tidy.sanger_model_id)
g2 = pd.read_csv(G2, usecols=["SANGER_MODEL_ID", "CANCER_TYPE", "DRUG_ID", "AUC"])
g2nt = g2[(~g2.CANCER_TYPE.astype(str).str.contains("hyroid")) & (~g2.SANGER_MODEL_ID.isin(sid13)) & (g2.DRUG_ID.isin(DRUGS))]
B1s = g2nt.groupby("DRUG_ID").AUC.mean(); B1n = g2nt.groupby("DRUG_ID").SANGER_MODEL_ID.nunique()
B1 = np.tile(B1s.reindex(DRUGS).to_numpy(float), (len(LINES), 1))

# ---------------------------------------------------------------- helpers
def sp(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    if m.sum() < 4: return np.nan, int(m.sum())
    return stats.spearmanr(x[m], y[m]).statistic, int(m.sum())
def pe(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    return (stats.pearsonr(x[m], y[m]).statistic if m.sum() >= 4 else np.nan), int(m.sum())
def per_line(X, Y):
    r = [sp(X[i], Y[i]) for i in range(len(LINES))]
    return np.array([a for a, _ in r]), np.array([b for _, b in r])
def T_stat(X, Y): return np.nanmean(per_line(X, Y)[0])
def perm_primary(X, Y):
    """same drug-label permutation applied to the score vector of all 13 lines at once"""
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
def center(X, Y):
    m = ~np.isnan(X) & ~np.isnan(Y)
    Xc, Yc = np.where(m, X, np.nan), np.where(m, Y, np.nan)
    return Xc - np.nanmean(Xc, 1, keepdims=True), Yc - np.nanmean(Yc, 1, keepdims=True)
def holm(ps):
    ps = np.asarray(ps, float); o = np.argsort(ps); adj = np.empty_like(ps); run = 0
    for k, i in enumerate(o):
        run = max(run, min(1, (len(ps) - k) * ps[i])); adj[i] = run
    return adj

R = {"input_sha256": hashes, "n_gdsc2_drugs_tierA": len(DRUGS), "n_gdsc1_drugs_tierA": len(g1_ids)}

# ---------------------------------------------------------------- PRIMARY
rho, n = per_line(S1, AUC)
T, p_primary, Tnull = perm_primary(S1, AUC)
n_neg = int((rho < 0).sum())
R["primary"] = dict(T_obs=T, p_one_sided=p_primary, n_lines_rho_negative=n_neg, null_mean=float(Tnull.mean()), null_sd=float(Tnull.std()),
                    support_H1=bool(T < 0 and p_primary < 0.05 and n_neg >= 9), practically_notable=bool(T <= -0.30),
                    criteria="T_obs<0 AND p<0.05 AND rho_l<0 in >=9/13 lines")
tab = pd.DataFrame(dict(cell_line=LINES, n_drugs=n, spearman_S1_AUC=rho))
ci = np.array([boot_ci(S1[i], AUC[i]) for i in range(len(LINES))])
tab["ci95_lo"], tab["ci95_hi"] = ci[:, 0], ci[:, 1]
tab["p_line_two_sided_descriptive"] = [stats.spearmanr(S1[i][~np.isnan(S1[i]) & ~np.isnan(AUC[i])], AUC[i][~np.isnan(S1[i]) & ~np.isnan(AUC[i])]).pvalue for i in range(len(LINES))]
tab["EXPLORATORY_pearson_S1_AUC"] = [pe(S1[i], AUC[i])[0] for i in range(len(LINES))]
# baseline B1
tab["spearman_B1_AUC"] = per_line(B1, AUC)[0]
tab["partial_spearman_S1_AUC_given_B1"] = [partial(S1[i], AUC[i], B1[i]) for i in range(len(LINES))]
R["baseline_B1"] = dict(mean_rho_B1_AUC=float(np.nanmean(tab.spearman_B1_AUC)), mean_partial_S1_AUC_given_B1=float(np.nanmean(tab.partial_spearman_S1_AUC_given_B1)),
                        n_nonthyroid_lines_per_drug_min=int(B1n.reindex(DRUGS).min()), n_nonthyroid_lines_per_drug_max=int(B1n.reindex(DRUGS).max()))
R["EXPLORATORY_pearson_mean_r"] = float(np.nanmean(tab.EXPLORATORY_pearson_S1_AUC))

# ---------------------------------------------------------------- SECONDARY 1 (per drug across lines, line-centred)
Sc, Ac = center(S1, AUC)
rd, keep = [], []
for j, d in enumerate(DRUGS):
    m = ~np.isnan(Sc[:, j]) & ~np.isnan(Ac[:, j])
    if m.sum() >= 8:
        keep.append((j, m)); rd.append(stats.spearmanr(Sc[m, j], Ac[m, j]).statistic)
rd = np.array(rd); med_obs = float(np.nanmedian(rd))
null = np.empty((NPERM, len(keep)))
for c, (j, m) in enumerate(keep):
    xs = stats.rankdata(Sc[m, j]); ys = stats.rankdata(Ac[m, j]); ys = (ys - ys.mean()) / ys.std()
    P = np.argsort(RNG.random((NPERM, len(xs))), 1); xp = xs[P]; xp = (xp - xp.mean(1, keepdims=True)) / xp.std(1, keepdims=True)
    null[:, c] = (xp * ys).mean(1)
med_null = np.nanmedian(null, 1); p_sec1 = (1 + (med_null <= med_obs).sum()) / (1 + NPERM)
per_drug = pd.DataFrame(dict(drug_id=[DRUGS[j] for j, _ in keep], drug_name=[name[DRUGS[j]] for j, _ in keep],
                             n_lines=[int(m.sum()) for _, m in keep], rho_d_linecentred=rd))
per_drug = per_drug.join(meta[["pathway_group", "seen_tier"]], on="drug_id")
R["secondary1"] = dict(median_rho_d=med_obs, p_one_sided=p_sec1, n_drugs=len(keep), n_rho_d_negative=int((rd < 0).sum()))

# ---------------------------------------------------------------- SECONDARY 2 (S1_alt, S_len)
T_alt, p_alt, _ = perm_primary(S1alt, AUC); T_len, p_len, _ = perm_primary(SLEN, AUC)
tab["spearman_S1alt_AUC"] = per_line(S1alt, AUC)[0]; tab["spearman_Slen_AUC"] = per_line(SLEN, AUC)[0]
adj = holm([p_sec1, p_alt, p_len])
R["secondary2"] = dict(S1_alt=dict(T_obs=T_alt, p_one_sided=p_alt, n_lines_neg=int((tab.spearman_S1alt_AUC < 0).sum())),
                       S_len=dict(T_obs=T_len, p_one_sided=p_len, n_lines_neg=int((tab.spearman_Slen_AUC < 0).sum())))
R["holm_adjusted_exploratory"] = dict(secondary1=adj[0], secondary2_S1_alt=adj[1], secondary2_S_len=adj[2])

# ---------------------------------------------------------------- ROBUSTNESS (descriptive, no tests)
rob = {}
tab["spearman_S1_LNIC50"] = per_line(S1, LNIC)[0]; rob["LN_IC50"] = np.nanmean(tab.spearman_S1_LNIC50)
ok5 = np.nanmin(MAXC, 0) >= 5
tab["spearman_S1_AUC_maxconc_ge5"] = per_line(S1[:, ok5], AUC[:, ok5])[0]
rob["maxconc_ge5uM"] = dict(n_drugs=int(ok5.sum()), mean_rho=np.nanmean(tab.spearman_S1_AUC_maxconc_ge5))
g0 = gen[gen.rep == 0]; S1_r1 = mat(g0, "S1", DRUGS)
tab["spearman_S1_R1_AUC"] = per_line(S1_r1, AUC)[0]; rob["R1_rep0_only"] = np.nanmean(tab.spearman_S1_R1_AUC)
gl = gen[gen.finished_eos == 0].groupby(["cell_line", "drug_id"]).S1.mean().reset_index()
S1_long = mat(gl, "S1", DRUGS)
tab["EXPLORATORY_spearman_S1_dropEOSshort_AUC"] = per_line(S1_long, AUC)[0]
rob["EXPLORATORY_drop_generations_ended_on_EOS"] = dict(n_generations_dropped=int((gen.finished_eos == 1).sum()),
                                                        mean_rho=np.nanmean(tab.EXPLORATORY_spearman_S1_dropEOSshort_AUC))
seen = meta.reindex(DRUGS).seen_tier.to_numpy()
rob["by_seen_tier"] = {t: dict(n_drugs=int((seen == t).sum()), mean_rho=float(np.nanmean(per_line(S1[:, seen == t], AUC[:, seen == t])[0])))
                       for t in sorted(set(seen)) if (seen == t).sum() >= 5}
rob["DMSO_S1"] = dict(n=int(dmso.S1.notna().sum()), mean=float(dmso.S1.mean()), sd=float(dmso.S1.std()),
                      drug_conditions_mean=float(np.nanmean(S1)), drug_conditions_sd=float(np.nanstd(S1)),
                      DMSO_percentile_within_line=[float((np.sum(S1[i] < v) / np.sum(~np.isnan(S1[i])))) if v == v else None
                                                   for i, v in enumerate(dmso.set_index("cell_line").S1.reindex(LINES))])
R["robustness_descriptive"] = rob
# GDSC1 drugs: descriptive only (4 drugs; no correlation)
tg1 = tidy[(tidy.dataset == "GDSC1") & tidy.gdsc_drug_id.isin(g1_ids)]
g1tab = cond[cond.drug_id.isin(g1_ids)].merge(tg1[["cell_line_name", "gdsc_drug_id", "AUC", "LN_IC50"]],
                                              left_on=["cell_line", "drug_id"], right_on=["cell_line_name", "gdsc_drug_id"], how="left")
g1tab[["cell_line", "drug_name", "S1", "S1_sd", "n_reps_scored", "AUC", "LN_IC50"]].to_csv(OUT / "gdsc1_drugs_descriptive.csv", index=False)

# ---------------------------------------------------------------- DIAGNOSTICS
allD = sorted(set(cond.drug_id)); S1all = mat(cond, "S1", allD)
li, dj = np.where(~np.isnan(S1all)); y = S1all[li, dj]
def r2(cols):
    X = np.column_stack([np.ones(len(y))] + cols); b = np.linalg.lstsq(X, y, rcond=None)[0]; return 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()
Lx = [(li == k).astype(float) for k in range(1, len(LINES))]; Dx = [(dj == k).astype(float) for k in range(1, len(allD))]
gs = gen.dropna(subset=["S1"]); wv = gs.groupby(["cell_line", "drug_id"]).S1.var().mean(); tv = gs.S1.var()
R["diagnostics"] = dict(variance_partition_condition_S1=dict(R2_line_only=r2(Lx), R2_drug_only=r2(Dx), R2_line_plus_drug=r2(Lx + Dx),
                        residual=1 - r2(Lx + Dx), n_conditions=len(y)),
                        generation_level_within_condition_variance_fraction=float(wv / tv),
                        frac_generations_truncated=float(1 - gen.finished_eos.mean()), frac_generations_scored=float(gen.S1.notna().mean()),
                        median_replicate_sd_S1=float(np.nanmedian(SD)), mean_S1=float(np.nanmean(S1all)), sd_S1=float(np.nanstd(S1all)))
raw = pd.read_csv(RAW, usecols=["cell_line", "drug_id", "rep", "raw_text"]); raw = raw[(raw.rep == 0) & (raw.drug_id != "CTRL_DMSO")]
def ups(t):
    up, seen_ = [], set()
    for w in str(t).split():
        if len(w) > 1 and w[0] in "+-":
            g = w[1:].upper()
            if g not in seen_: seen_.add(g); up.append(g) if w[0] == "+" else None
    return set(up[:100])
J = []
for ln, grp in raw.groupby("cell_line"):
    L = [ups(t) for t in grp.raw_text]; J.append(np.mean([len(a & b) / len(a | b) for a, b in itertools.combinations(L, 2) if a | b]))
R["diagnostics"]["mean_pairwise_jaccard_top100_up_across_drugs_within_line_rep0"] = float(np.mean(J))

# ---------------------------------------------------------------- EXPLORATORY: overall and drug-class agreement
mS, mA = np.nanmean(np.where(np.isnan(AUC), np.nan, S1), 0), np.nanmean(np.where(np.isnan(S1), np.nan, AUC), 0)
R["EXPLORATORY_overall_drug_level"] = dict(spearman_meanS1_vs_meanAUC=float(sp(mS, mA)[0]), n=int(sp(mS, mA)[1]),
                                          p_two_sided_descriptive=float(stats.spearmanr(mS, mA).pvalue))
def pct(v):
    m = ~np.isnan(v); o = np.full(len(v), np.nan); r = stats.rankdata(v[m]); o[m] = (r - 1) / (m.sum() - 1); return o
both = ~np.isnan(S1) & ~np.isnan(AUC)
PM = np.array([pct(np.where(both[i], S1[i], np.nan)) for i in range(len(LINES))])
PG = np.array([pct(np.where(both[i], -AUC[i], np.nan)) for i in range(len(LINES))])
gap = PM - PG
cls = meta.reindex(DRUGS).pathway_group.to_numpy()
classtab = pd.DataFrame([dict(pathway_group=c, n_drugs=int((cls == c).sum()), drugs="; ".join(name[DRUGS[j]] for j in np.where(cls == c)[0]),
                              mean_pm=float(np.nanmean(PM[:, cls == c])), mean_pg=float(np.nanmean(PG[:, cls == c])),
                              mean_gap_pm_minus_pg=float(np.nanmean(gap[:, cls == c])),
                              mean_S1=float(np.nanmean(S1[:, cls == c])), mean_AUC=float(np.nanmean(AUC[:, cls == c]))) for c in sorted(set(cls))])
classtab.sort_values("mean_gap_pm_minus_pg").to_csv(OUT / "EXPLORATORY_drug_class_gap.csv", index=False)

# ---------------------------------------------------------------- STEP 5 flags (prereg section 5)
med_sd = float(np.nanmedian(np.where(both, SD, np.nan))); stable = (SD <= med_sd)
long = []
for i, ln in enumerate(LINES):
    for j, d in enumerate(DRUGS):
        if not both[i, j]: continue
        f = "model-over" if PM[i, j] >= 0.8 and PG[i, j] <= 0.2 else "model-under" if PM[i, j] <= 0.2 and PG[i, j] >= 0.8 else ""
        long.append(dict(cell_line=ln, drug_id=d, drug_name=name[d], S1=S1[i, j], S1_sd=SD[i, j], replicate_stable=bool(stable[i, j]),
                         AUC=AUC[i, j], LN_IC50=LNIC[i, j], pm=PM[i, j], pg=PG[i, j], pm_minus_pg=gap[i, j], F1_raw=f,
                         F1=f if f and stable[i, j] else "", max_conc_uM=MAXC[i, j], B1_nonthyroid_meanAUC=B1[i, j]))
L = pd.DataFrame(long).join(meta[["pathway_group", "seen_tier", "gdsc_putative_target"]], on="drug_id")
F2 = L[L.F1 != ""].groupby(["drug_name", "F1"]).size().reset_index(name="n_lines_flagged")
F2["F2_flag_ge8_lines"] = F2.n_lines_flagged >= 8
# F3
F3 = []
for j, d in enumerate(DRUGS):
    m = ~np.isnan(Sc[:, j]) & ~np.isnan(Ac[:, j])
    if m.sum() < 8: continue
    rs = stats.rankdata(-Sc[m, j], method="min"); rg = stats.rankdata(Ac[m, j], method="min")   # 1 = most sensitive
    for ln, a, b in zip(np.array(LINES)[m], rs, rg):
        if abs(a - b) >= 9: F3.append(dict(drug_name=name[d], cell_line=ln, rank_model=int(a), rank_gdsc=int(b), diff=int(a - b)))
F3 = pd.DataFrame(F3)
top = pd.concat([g.sort_values("pm_minus_pg", ascending=(fl == "model-under")).head(10)
                 for (ln, fl), g in L[L.F1 != ""].groupby(["cell_line", "F1"])]) if (L.F1 != "").any() else L.head(0)
L.to_csv(OUT / "step4_long_line_x_drug.csv", index=False); per_drug.to_csv(OUT / "secondary1_per_drug_rho.csv", index=False)
top.to_csv(OUT / "step5_F1_top10_per_line_direction.csv", index=False); F2.sort_values("n_lines_flagged", ascending=False).to_csv(OUT / "step5_F2_drug_counts.csv", index=False)
F3.to_csv(OUT / "step5_F3_line_specific.csv", index=False)
R["step5"] = dict(median_sd_threshold=med_sd, n_pairs=int(both.sum()), F1_raw_over=int((L.F1_raw == "model-over").sum()), F1_raw_under=int((L.F1_raw == "model-under").sum()),
                  F1_stable_over=int((L.F1 == "model-over").sum()), F1_stable_under=int((L.F1 == "model-under").sum()),
                  chance_expectation_per_direction=0.04 * int(both.sum()), F2_drugs=F2[F2.F2_flag_ge8_lines].drug_name.tolist(), n_F3=len(F3))
tab.to_csv(OUT / "step4_results_per_line.csv", index=False)
json.dump(R, open(OUT / "step4_summary.json", "w"), indent=1, default=float)

# ---------------------------------------------------------------- plots
fig, ax = plt.subplots(3, 5, figsize=(17, 10)); ax = ax.ravel()
for i, ln in enumerate(LINES):
    m = both[i]; ax[i].scatter(S1[i, m], AUC[i, m], s=14, alpha=.7)
    ax[i].set_title(f"{ln}  rho={rho[i]:+.2f} (n={n[i]})", fontsize=9); ax[i].set_xlabel("S1 (model)", fontsize=8); ax[i].set_ylabel("GDSC2 AUC", fontsize=8)
ax[13].hist(Tnull, 50, color="0.7"); ax[13].axvline(T, color="r"); ax[13].set_title(f"Primary T={T:+.3f}, perm p={p_primary:.3f}", fontsize=9)
ax[13].set_xlabel("mean rho under drug-label permutation", fontsize=8); ax[14].axis("off")
fig.suptitle("CellGemma S1 vs GDSC2 AUC per thyroid line (tier A, GDSC2 drugs). H1 predicts a NEGATIVE slope.", fontsize=11)
fig.tight_layout(); fig.savefig(OUT / "scatter_S1_vs_AUC_per_line.png", dpi=120); plt.close(fig)
fig, a = plt.subplots(figsize=(9, 4.5)); x = np.arange(len(LINES))
a.bar(x, rho, color=["tab:blue" if v < 0 else "tab:orange" for v in rho]); a.errorbar(x, rho, yerr=[rho - ci[:, 0], ci[:, 1] - rho], fmt="none", ecolor="k", capsize=3)
a.axhline(0, color="k", lw=.8); a.axhline(T, color="r", ls="--", label=f"mean rho T={T:+.3f}"); a.set_xticks(x, LINES, rotation=45, ha="right")
a.set_ylabel("Spearman rho (S1 vs AUC)"); a.set_title("Per-line rho with 95% bootstrap CI (descriptive); negative = agrees with H1"); a.legend()
fig.tight_layout(); fig.savefig(OUT / "bar_rho_per_line_CI.png", dpi=120); plt.close(fig)
fig, a = plt.subplots(figsize=(6, 5)); a.scatter(mS, mA)
for j, d in enumerate(DRUGS): a.annotate(name[d], (mS[j], mA[j]), fontsize=6)
a.set_xlabel("mean S1 over 13 lines"); a.set_ylabel("mean GDSC2 AUC over 13 lines"); a.set_title("EXPLORATORY drug-level agreement", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "EXPLORATORY_drug_level_meanS1_vs_meanAUC.png", dpi=120); plt.close(fig)
print(json.dumps(R, indent=1, default=float)); print(tab.round(3).to_string())
