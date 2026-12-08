#!/usr/bin/env python3
"""EXPLORATORY POST HOC checks for PREREG VI follow-up. Not pre-registered. Read-only on all frozen inputs.
Part A: independent recomputation of the four headline contrasts (own aggregation and own sign-flip test; frozen scorer for per-generation M1).
Part B: post hoc contrasts (model(MIX input) minus DM, by experiment, four MIX-truth lines) and output-overlap analysis.
Run: python3 -I scripts/EXPLORATORY_heldout_followup_posthoc.py [--out-dir DIR]   (default results/EXPLORATORY_heldout_mixseq_followup/posthoc)
"""
from __future__ import annotations
import argparse, importlib.util, itertools, json, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("fu_an", ROOT / "scripts/EXPLORATORY_heldout_followup_analyse.py")
an = importlib.util.module_from_spec(spec); sys.modules["fu_an"] = an; spec.loader.exec_module(an)
fb, hb, isa = an.fb, an.hb, an.isa
FU = fb.OUT
RNG = np.random.default_rng(20270301)   # post hoc seed, not pre-registered


def boot(d, n=20000):
    d = np.asarray(d, float); i = RNG.integers(0, len(d), (n, len(d)))
    m = d[i].mean(1); return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]


def signflip_p(d, n=100000):
    d = np.asarray(d, float); obs = d.mean()
    s = RNG.choice([-1, 1], (n, len(d)))
    return float(((s * d).mean(1) >= obs - 1e-12).mean())


def jac(a, b):
    a, b = set(a), set(b); return len(a & b) / len(a | b) if (a | b) else np.nan


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out-dir", default=str(FU / "posthoc")); a = ap.parse_args()
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(FU / "raw/cellgemma_raw_outputs.csv")
    vraw = pd.read_csv(fb.VOUT / "raw/cellgemma_raw_outputs.csv")
    grid = pd.read_csv(fb.RUN_IN / "slot_grid.csv")
    parse = isa.load_frozen_parse(isa.SCORER_PATH)
    _, universe, _, _ = hb.load_tahoe_assets()
    dm05, mixtruth = an.build_truths(universe)
    dep_of = dict(zip(grid["cell_line"], grid["model_id"]))
    bx = pd.read_csv(fb.BASE_DIR / "EXPLORATORY_baselines_crossover_per_line.csv").set_index("line")
    bh = pd.read_csv(fb.BASE_DIR / "EXPLORATORY_baselines_heldout_per_line.csv"); H = bh[bh.tahoe_status == "HELD_OUT"].set_index("line")
    lists = json.loads((fb.BASE_DIR / "EXPLORATORY_baseline_gene_lists.json").read_text())
    R = {}
    # ---------- Part A: independent recompute from raw text
    rows, lst = [], {}
    for r in raw.itertuples(index=False):
        arm, line = str(r.arm).strip(), r.cell_line
        up, dn, pos = isa.parse_with_positions("" if pd.isna(r.raw_text) else str(r.raw_text), frozen_parse=parse)
        tr = dm05.truth(dep_of[line]) if arm != "dose005" else mixtruth[line]
        sc = isa.score_gene_lists(up, dn, pos, tr)
        rows.append(dict(arm=arm, line=line, rep=int(r.rep), scorable=bool(sc["scorable"]), M1=sc["M1"] if sc["scorable"] else np.nan))
        lst[(arm, line, int(r.rep))] = (up[:100], dn[:100])
    G = pd.DataFrame(rows)
    lm = lambda arm: G[(G.arm == arm) & G.scorable].groupby("line").M1.mean()
    xt, xm, d5 = lm("xo_tahoe"), lm("xo_mix"), lm("dose005")
    vl = pd.read_csv(fb.V_RUN_IN / "line_table.csv"); i2l = dict(zip(vl.profile_idx, vl.line))
    vrows = []
    for r in vraw[vraw.arm.astype(str).str.strip() == "mx_tram"].itertuples(index=False):
        l = i2l[int(r.profile_idx)]; up, dn, pos = isa.parse_with_positions(str(r.raw_text), frozen_parse=parse)
        sc = isa.score_gene_lists(up, dn, pos, mixtruth[l]); vrows.append(dict(line=l, rep=int(r.rep), M1=sc["M1"] if sc["scorable"] else np.nan))
    V = pd.DataFrame(vrows).dropna()
    v01 = V[V.rep.isin([0, 1])].groupby("line").M1.mean()
    dm_x = bx["DM_loo_M1_tahoe"]; dm_h = H["DM_M1"]
    def con(a, b):
        d = (a - b).dropna(); return dict(n=int(len(d)), mean_a=float(a.loc[d.index].mean()), mean_b=float(b.loc[d.index].mean()), diff=float(d.mean()), n_pos=int((d > 0).sum()),
                                           n_neg=int((d < 0).sum()), boot95=boot(d), p_signflip_100k=signflip_p(d))
    R["A_recompute"] = {"HX1_tahoe_minus_mix": con(xt, xm), "HX2_tahoe_minus_DMloo": con(xt, dm_x.reindex(xt.index)),
                        "HD1_0p05_minus_0p5_reps01": con(d5, v01.reindex(d5.index)), "HD2_0p05_minus_DM": con(d5, dm_h.reindex(d5.index))}
    # ---------- Part B1: model(MIX input) vs DM leave-line-out, and Tahoe input vs DM (post hoc intervals)
    R["B1_posthoc"] = {"mix_input_minus_DMloo": con(xm, dm_x.reindex(xm.index)), "tahoe_input_minus_DMloo": con(xt, dm_x.reindex(xt.index)),
                       "mix_input_minus_NN": con(xm, bx["NN_M1_tahoe"].reindex(xm.index)), "mix_input_minus_G": con(xm, bx["G_M1_tahoe"].reindex(xm.index)),
                       "0p05_minus_DM005": con(d5, H["DM005_M1"].reindex(d5.index)), "0p05_minus_NN": con(d5, H["NN_M1"].reindex(d5.index)),
                       "0p5reps01_minus_NN": con(v01.reindex(d5.index), H["NN_M1"].reindex(d5.index))}
    # ---------- B2: by experiment, and expt-3 vs expt-10 difference in the platform cost
    X = pd.DataFrame({"t": xt, "m": xm, "expt": bx["expt_used"]}); X["d"] = X.t - X.m
    e = {int(k): g for k, g in X.groupby("expt")}
    diff_by = {str(k): dict(n=int(len(g)), mean_tahoe=float(g.t.mean()), mean_mix=float(g.m.mean()), diff=float(g.d.mean()), boot95=boot(g.d) if len(g) > 1 else None) for k, g in e.items()}
    obs = e[3].d.mean() - e[10].d.mean(); allv = X.d.to_numpy(); n3 = len(e[3]); cnt = 0; N = 20000
    for _ in range(N):
        p = RNG.permutation(allv); cnt += (abs(p[:n3].mean() - p[n3:].mean()) >= abs(obs) - 1e-12)
    R["B2_by_expt"] = {"by_expt": diff_by, "expt3_minus_expt10_in_platform_cost": float(obs), "perm_p_two_sided_20000": float(cnt / N),
                       "note": "n=10 vs 7; mix-input M1 is lower for expt 3 lines; chemistry (10x v2 vs v3) is confounded with which lines are in each stratum"}
    # ---------- B3: four lines with MIX truth
    four = [l for l in bx.index if bx.loc[l, "has_mix_truth"]]
    pl = pd.read_csv(FU / "analysis/EXPLORATORY_followup_crossover_per_line.csv").set_index("line").loc[four]
    R["B3_four_lines_mix_truth"] = pl[["model_tahoe_input_mixtruth", "model_mix_input_mixtruth", "V_allcell_0p5_mixtruth", "DM_loo_M1_mix", "model_tahoe_input", "model_mix_input", "DM_loo_M1_tahoe"]].round(4).to_dict("index")
    # ---------- B4: output overlap
    lines = list(bx.index); dmu, dmd = lists["DM_trametinib_all_lines"]["up"][:100], lists["DM_trametinib_all_lines"]["down"][:100]
    def pair_jac(k1, k2):
        return 0.5 * (jac(lst[k1][0], lst[k2][0]) + jac(lst[k1][1], lst[k2][1]))
    ov = []
    for l in lines:
        T = [("xo_tahoe", l, r) for r in range(6)]; M = [("xo_mix", l, r) for r in range(6)]
        wt = [pair_jac(a_, b_) for a_, b_ in itertools.combinations(T, 2)]; wm = [pair_jac(a_, b_) for a_, b_ in itertools.combinations(M, 2)]
        cr = [pair_jac(a_, b_) for a_ in T for b_ in M]
        dmt = [0.5 * (jac(lst[k][0], dmu) + jac(lst[k][1], dmd)) for k in T]; dmm = [0.5 * (jac(lst[k][0], dmu) + jac(lst[k][1], dmd)) for k in M]
        ov.append(dict(line=l, within_tahoe_reps=np.mean(wt), within_mix_reps=np.mean(wm), cross_input=np.mean(cr), tahoe_vs_DMall=np.mean(dmt), mix_vs_DMall=np.mean(dmm)))
    OV = pd.DataFrame(ov).set_index("line")
    # between-line overlap per arm (rep 0 of each line vs rep 0 of other lines)
    def between(arm):
        v = [pair_jac((arm, a_, 0), (arm, b_, 0)) for a_, b_ in itertools.combinations(lines, 2)]; return float(np.mean(v))
    OV.round(4).to_csv(out / "posthoc_output_overlap_per_line.csv")
    R["B4_overlap_mean_over_17_lines_top100_jaccard_mean_of_up_and_down"] = {**OV.mean().round(4).to_dict(), "between_lines_tahoe_input": between("xo_tahoe"), "between_lines_mix_input": between("xo_mix"),
                                                                              "cross_input_minus_mean_within": float(OV.cross_input.mean() - 0.5 * (OV.within_tahoe_reps.mean() + OV.within_mix_reps.mean()))}
    # Tahoe-input M1 if the generic DM list were scored on its own: reference
    R["ref_DMloo_mean_tahoe_truth"] = float(dm_x.mean())
    (out / "posthoc_summary.json").write_text(json.dumps(R, indent=1, default=float) + "\n")
    print(json.dumps(R, indent=1, default=float))


if __name__ == "__main__":
    main()
