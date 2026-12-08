#!/usr/bin/env python3
"""EXPLORATORY follow-up analysis implementing exactly notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md (PRE-REGISTRATION VI).

Real run (after the GPU run):
    python3 -I scripts/EXPLORATORY_heldout_followup_analyse.py
reads results/EXPLORATORY_heldout_mixseq_followup/raw/cellgemma_raw_outputs.csv (new, 328 rows) and the PREREG V raw outputs
results/EXPLORATORY_heldout_mixseq/raw/cellgemma_raw_outputs.csv (sha256 checked, never altered) and writes
results/EXPLORATORY_heldout_mixseq_followup/analysis/{EXPLORATORY_followup_summary.json, ..._crossover_per_line.csv, ..._dose_per_line.csv, ..._per_generation.csv}.

Any other --raw path requires an explicit --out-dir (so synthetic data can never write into the real analysis folder).
`--selftest SCRATCH_DIR` writes SYNTHETIC generations (never model output) to SCRATCH_DIR and runs the full pipeline on them;
SCRATCH_DIR must not be inside results/.

Scoring (inherited from the SHA-checked PREREG III/V scorer): parse = frozen parse(); first 100 up and first 100 down genes after de-duplication;
a generation with < 20 up or < 20 down genes is unscorable; M1 = mean(fraction of listed up genes with measured log2FC > 0, fraction of listed
down genes with log2FC < 0) over listed genes present in the truth table; exact zeros are misses. Line-level model M1 = mean of per-generation M1 over scorable reps.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


fb = _load("fu_build", ROOT / "scripts/EXPLORATORY_heldout_followup_build_inputs.py")
hm = _load("hm_analyse", ROOT / "scripts/EXPLORATORY_heldout_mixseq_analyse.py")   # PREREG V analysis: boot_ci, perm_test, check_integrity, make_synthetic
isa = fb.isa
hb = fb.hb

OUT = fb.OUT
DEFAULT_RAW = OUT / "raw/cellgemma_raw_outputs.csv"
DEFAULT_OUT = OUT / "analysis"
V_RAW = fb.VOUT / "raw/cellgemma_raw_outputs.csv"
V_RAW_SHA256 = "cef77e6cbebf408b4195a0c1163dbc4e3d2997c5e694a8170e1ab69f588366df"
CONC_BY_ARM = {"xo_tahoe": 0.5, "xo_mix": 0.5, "dose005": 0.05}
N_BOOT = hm.N_BOOT
ALPHA = 0.05
MIN_LINES_INFERENCE = 6          # fewer scorable crossover lines than this: descriptive only
MAX_UNSCORABLE = 0.10            # more unscorable generations in an arm than this: "degraded output", tests descriptive only
DOSE_REP_RULE = (0, 1)           # PREREG V reps used for the 0.5 uM comparison (primary); all 3 reps = sensitivity
SEEDS = {"HX1": 20270121, "HX1_boot": 20270122, "HX2": 20270123, "HD1": 20270124, "HD1_boot": 20270125, "HD2": 20270126, "HD2_boot": 20270127,
         "sens_HX1_expt3_only": 20270128, "sens_HD1_all3reps": 20270129}
jsonable, boot_ci, perm_test, mean_or_nan = hm.jsonable, hm.boot_ci, hm.perm_test, hm.mean_or_nan


# ----------------------------------------------------------------------------- integrity
def check_integrity_new(raw: pd.DataFrame, grid: pd.DataFrame, allow_incomplete: bool) -> dict:
    key = lambda df: list(zip(df["arm"].astype(str).str.strip(), df["profile_idx"].astype(int), df["tahoe_drug"].astype(str).str.strip(), df["rep"].astype(int)))
    kr, kg = key(raw), key(grid)
    sr, sg = set(kr), set(kg)
    comp = {"expected": len(sg), "rows": len(kr), "n_duplicate_keys": len(kr) - len(sr), "n_missing": len(sg - sr), "n_extra": len(sr - sg),
            "complete": bool(sr == sg and len(kr) == len(sr))}
    m = raw.assign(_k=kr).merge(grid.assign(_k=kg)[["_k", "cell_line", "model_id", "cell_id", "slot_seed", "conc_uM"]], on="_k", how="left", suffixes=("", "_grid"))
    arm = raw["arm"].astype(str).str.strip()
    comp["conc_matches_arm"] = bool(all(np.isclose(float(c), CONC_BY_ARM[a]) for a, c in zip(arm, raw["conc_uM"])))
    comp["conc_by_arm_in_raw"] = {a: sorted(set(map(float, raw.loc[arm == a, "conc_uM"]))) for a in CONC_BY_ARM}
    comp["conc_matches_grid"] = bool(np.allclose(m["conc_uM"].astype(float), m["conc_uM_grid"].astype(float)))
    comp["cell_line_matches_grid"] = bool((m["cell_line"] == m["cell_line_grid"]).all())
    comp["model_id_matches_grid"] = bool((m["model_id"] == m["model_id_grid"]).all())
    comp["cell_id_matches_grid"] = bool((m["cell_id"] == m["cell_id_grid"]).all())
    comp["slot_seed_matches_grid"] = bool((m["slot_seed"].astype(int) == m["slot_seed_grid"]).all())
    comp["slot_seeds_unique"] = bool(raw["slot_seed"].astype(int).is_unique)
    comp["n_error_rows"] = int(raw["error"].fillna("").astype(str).str.len().gt(0).sum()) if "error" in raw else 0
    comp["finite_ok_all"] = bool(raw["finite_ok"].astype(str).isin(["1", "True", "true"]).all()) if "finite_ok" in raw else True
    comp["frac_truncated"] = float(1 - raw["finished_eos"].astype(str).isin(["1", "True", "true"]).mean()) if "finished_eos" in raw else float("nan")
    bad = [k for k in ("conc_matches_arm", "conc_matches_grid", "cell_line_matches_grid", "model_id_matches_grid", "cell_id_matches_grid", "slot_seed_matches_grid",
                       "slot_seeds_unique") if not comp[k]]
    if bad or comp["n_error_rows"] or not comp["finite_ok_all"] or (not comp["complete"] and not allow_incomplete):
        raise ValueError(f"integrity failure: {bad}; completeness={comp}")
    return comp


# ----------------------------------------------------------------------------- scoring
def score_text(text, parse, truths: dict) -> dict:
    """truths: name -> DrugTruth (or None). Returns n_up, n_down, scorable and M1 against each truth."""
    up, dn, pos = isa.parse_with_positions("" if pd.isna(text) else str(text), frozen_parse=parse)
    out = {}
    for name, tr in truths.items():
        sc = isa.score_gene_lists(up, dn, pos, tr) if tr is not None else None
        out[name] = float("nan") if sc is None else sc["M1"]
        if sc is not None:
            out["n_up"], out["n_down"], out["scorable"] = sc["n_up"], sc["n_down"], bool(sc["scorable"])
    if "n_up" not in out:
        out["n_up"], out["n_down"], out["scorable"] = len(up), len(dn), (len(up) >= isa.MIN_DIR and len(dn) >= isa.MIN_DIR)
    return out


def build_truths(universe: list[str]):
    """Tahoe truth per crossover line (trametinib 0.5 uM entry) and MIX-Seq truth maps (PREREG V truth)."""
    dm05 = fb.DrugMean(fb.V_BASE / "EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet", 0.5, universe)
    mix = hb.truth_maps(hb.load_truth_df(), "Trametinib")
    return dm05, mix


def line_mean(g: pd.DataFrame, col: str) -> pd.Series:
    s = g[g["scorable"]]
    return s.groupby("line")[col].apply(lambda x: mean_or_nan(x.tolist()))


def paired_test(a: pd.Series, b: pd.Series, seed: int, boot_seed: int | None = None, min_lines: int = 1, degraded: bool = False) -> dict:
    d = (a - b).dropna()
    r = perm_test(d.to_numpy(), seed)
    r["mean_a"], r["mean_b"], r["n_lines"] = float(a.loc[d.index].mean()), float(b.loc[d.index].mean()), int(len(d))
    r["descriptive_only"] = bool(degraded or len(d) < min_lines)
    if r["descriptive_only"]:
        r["supported"] = False
    if boot_seed is not None:
        r["bootstrap_95_diff"] = boot_ci(d.to_numpy(), boot_seed)
    return r


def descriptive_diff(a: pd.Series, b: pd.Series, seed: int | None = None) -> dict:
    d = (a - b).dropna()
    o = {"n_lines": int(len(d)), "mean_a": float(a.loc[d.index].mean()) if len(d) else float("nan"), "mean_b": float(b.loc[d.index].mean()) if len(d) else float("nan"),
         "mean_diff": float(d.mean()) if len(d) else float("nan"), "n_pos": int((d > 0).sum()), "n_neg": int((d < 0).sum())}
    if seed is not None and len(d) > 1:
        o["bootstrap_95_diff"] = boot_ci(d.to_numpy(), seed)
    return o


# ----------------------------------------------------------------------------- interpretation (fixed in the pre-registration)
def interpret_crossover(hx1: bool, hx2: bool, n_lines: int, descriptive: bool) -> dict:
    if descriptive or n_lines < MIN_LINES_INFERENCE:
        return {"code": "DESCRIPTIVE_ONLY", "text": f"fewer than {MIN_LINES_INFERENCE} scorable crossover lines or degraded output: numbers are descriptive, no hypothesis is declared."}
    if hx1 and hx2:
        return {"code": "PLATFORM_SHIFT_COSTS_AND_NATIVE_INPUT_BEATS_DM",
                "text": "H-X1 and H-X2 supported: on seen lines the Tahoe-style input scores above the MIX-Seq-style input and above the leave-line-out generic list. The PREREG V gap to DM is at least partly an input-platform effect."}
    if hx1 and not hx2:
        return {"code": "PLATFORM_SHIFT_COSTS_BUT_NATIVE_INPUT_NOT_ABOVE_DM",
                "text": "H-X1 supported, H-X2 not: input platform matters, but even native-style inputs on seen lines do not beat the generic list. Platform shift does not explain the DM gap."}
    if (not hx1) and hx2:
        return {"code": "NO_PLATFORM_EFFECT_DETECTED_MODEL_ABOVE_DM_ON_SEEN_LINES",
                "text": "H-X2 supported without H-X1: the model beats the generic list on seen lines with either input style; no platform effect is detectable. The PREREG V shortfall is then not explained by input platform (consistent with an unseen-line or dose effect)."}
    return {"code": "NO_PLATFORM_EFFECT_AND_NOT_ABOVE_DM",
            "text": "Neither H-X1 nor H-X2 supported: no detectable platform effect and no gain over the generic list even on seen lines; the PREREG V result is not explained by input platform and is not specific to unseen lines."}


def interpret_dose(hd1: bool, hd2: bool, descriptive: bool) -> dict:
    if descriptive:
        return {"code": "DESCRIPTIVE_ONLY", "text": "degraded output: dose numbers are descriptive, no hypothesis is declared."}
    if hd1 and hd2:
        return {"code": "LOWER_DOSE_HELPS_AND_BEATS_BEST_DM",
                "text": "H-D1 and H-D2 supported: the prompt dose explains part of the PREREG V gap, and at 0.05 uM the model exceeds the best generic list on held-out lines."}
    if hd1 and not hd2:
        return {"code": "LOWER_DOSE_HELPS_BUT_BELOW_BEST_DM",
                "text": "H-D1 supported, H-D2 not: the dose mismatch costs something, but the model still does not reach the best generic list on held-out lines."}
    if (not hd1) and hd2:
        return {"code": "NO_DOSE_GAIN_BUT_ABOVE_BEST_DM",
                "text": "H-D2 supported without H-D1 (would contradict the known PREREG V result at 0.5 uM): check the scoring pipeline before interpreting."}
    return {"code": "NO_DOSE_EFFECT_BELOW_BEST_DM",
            "text": "Neither H-D1 nor H-D2 supported: the prompt dose (0.05 vs 0.5 uM) does not explain the PREREG V gap to the generic list."}


# ----------------------------------------------------------------------------- main analysis
def run_analysis(raw: pd.DataFrame, vraw: pd.DataFrame, out_dir: Path, allow_incomplete: bool = False, check_v_sha: bool = True,
                 v_raw_path: Path | None = None) -> dict:
    parse = isa.load_frozen_parse(isa.SCORER_PATH)
    grid = pd.read_csv(fb.RUN_IN / "slot_grid.csv")
    comp = check_integrity_new(raw, grid, allow_incomplete)
    vgrid = pd.read_csv(fb.V_RUN_IN / "slot_grid.csv")
    vcomp = hm.check_integrity(vraw, vgrid, False)
    if check_v_sha:
        assert fb.sha256_file(v_raw_path or V_RAW) == V_RAW_SHA256, "PREREG V raw outputs changed"
    _, universe, _, _ = hb.load_tahoe_assets()
    dm05, mixtruth = build_truths(universe)
    dep_of = dict(zip(grid["cell_line"], grid["model_id"]))
    bx = pd.read_csv(fb.BASE_DIR / "EXPLORATORY_baselines_crossover_per_line.csv").set_index("line")
    bh = pd.read_csv(fb.BASE_DIR / "EXPLORATORY_baselines_heldout_per_line.csv")
    bsum = json.loads((fb.BASE_DIR / "EXPLORATORY_baselines_summary.json").read_text())
    best_dm = bsum["best_DM_label_over_62_heldout"]

    # ---- per-generation scores, new run
    recs = []
    for r in raw.itertuples(index=False):
        arm, line = str(r.arm).strip(), str(r.cell_line)
        if arm in ("xo_tahoe", "xo_mix"):
            truths = {"M1": dm05.truth(dep_of[line]), "M1_mixtruth": mixtruth.get(line)}
        else:
            truths = {"M1": mixtruth[line]}
        s = score_text(r.raw_text, parse, truths)
        recs.append({"arm": arm, "profile_idx": int(r.profile_idx), "line": line, "rep": int(r.rep), "n_up": s["n_up"], "n_down": s["n_down"], "scorable": s["scorable"],
                     "M1": s["M1"], "M1_mixtruth": s.get("M1_mixtruth", float("nan")), "finished_eos": int(getattr(r, "finished_eos", -1)), "finite_ok": int(getattr(r, "finite_ok", 1))})
    G = pd.DataFrame(recs)
    G.loc[~G["scorable"], ["M1", "M1_mixtruth"]] = np.nan
    G.to_csv(out_dir / "EXPLORATORY_followup_per_generation.csv", index=False)
    # ---- per-generation scores, PREREG V trametinib at 0.5 uM (MIX-Seq truth, same rule)
    vl = pd.read_csv(fb.V_RUN_IN / "line_table.csv")
    idx2line = dict(zip(vl["profile_idx"], vl["line"]))
    vrecs = []
    for r in vraw[vraw["arm"].astype(str).str.strip() == "mx_tram"].itertuples(index=False):
        line = idx2line[int(r.profile_idx)]
        s = score_text(r.raw_text, parse, {"M1": mixtruth[line]})
        vrecs.append({"line": line, "rep": int(r.rep), "scorable": s["scorable"], "M1": s["M1"] if s["scorable"] else float("nan"), "n_up": s["n_up"], "n_down": s["n_down"]})
    VG = pd.DataFrame(vrecs)
    VG.to_csv(out_dir / "EXPLORATORY_followup_per_generation_V_tram_0p5.csv", index=False)

    S = {"label": "EXPLORATORY follow-up (notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md, PRE-REGISTRATION VI)", "integrity": comp, "integrity_V_raw": vcomp,
         "seeds": SEEDS, "n_perm": isa.N_PERM, "n_boot": N_BOOT, "best_DM_label_fixed_in_prereg": best_dm}
    gv = G.groupby("arm").agg(n=("scorable", "size"), frac_scorable=("scorable", "mean"), mean_n_up=("n_up", "mean"), mean_n_down=("n_down", "mean"))
    S["generation_validity"] = {a: {k: float(v) for k, v in r.items()} for a, r in gv.iterrows()}
    degraded = {a: bool(1 - S["generation_validity"][a]["frac_scorable"] > MAX_UNSCORABLE) for a in S["generation_validity"]}
    S["degraded_output_by_arm"] = degraded

    # ============ crossover (H-X1, H-X2)
    xt = line_mean(G[G.arm == "xo_tahoe"], "M1")
    xm = line_mean(G[G.arm == "xo_mix"], "M1")
    X = bx.copy()
    X["model_tahoe_input"] = xt.reindex(X.index)
    X["model_mix_input"] = xm.reindex(X.index)
    X["n_scored_tahoe_input"] = G[(G.arm == "xo_tahoe") & G.scorable].groupby("line").size().reindex(X.index).fillna(0).astype(int)
    X["n_scored_mix_input"] = G[(G.arm == "xo_mix") & G.scorable].groupby("line").size().reindex(X.index).fillna(0).astype(int)
    X["tahoe_minus_mix_input"] = X["model_tahoe_input"] - X["model_mix_input"]
    X["tahoe_input_minus_DM_loo"] = X["model_tahoe_input"] - X["DM_loo_M1_tahoe"]
    X["mix_input_minus_DM_loo"] = X["model_mix_input"] - X["DM_loo_M1_tahoe"]
    X["tahoe_input_minus_G"] = X["model_tahoe_input"] - X["G_M1_tahoe"]
    X["mix_input_minus_G"] = X["model_mix_input"] - X["G_M1_tahoe"]
    X["tahoe_input_minus_NN"] = X["model_tahoe_input"] - X["NN_M1_tahoe"]
    X["mix_input_minus_NN"] = X["model_mix_input"] - X["NN_M1_tahoe"]
    # scores of the same outputs against the MIX-Seq truth (4 lines) and PREREG V all-cell inputs at 0.5 uM (3 reps)
    X["model_tahoe_input_mixtruth"] = line_mean(G[G.arm == "xo_tahoe"], "M1_mixtruth").reindex(X.index)
    X["model_mix_input_mixtruth"] = line_mean(G[G.arm == "xo_mix"], "M1_mixtruth").reindex(X.index)
    X["V_allcell_0p5_mixtruth"] = VG[VG.scorable].groupby("line")["M1"].mean().reindex(X.index)
    X.loc[~X["has_mix_truth"].astype(bool), ["model_tahoe_input_mixtruth", "model_mix_input_mixtruth", "V_allcell_0p5_mixtruth"]] = np.nan
    X.reset_index().to_csv(out_dir / "EXPLORATORY_followup_crossover_per_line.csv", index=False)

    dx = bool(degraded.get("xo_tahoe") or degraded.get("xo_mix"))
    hx1 = paired_test(X["model_tahoe_input"], X["model_mix_input"], SEEDS["HX1"], SEEDS["HX1_boot"], MIN_LINES_INFERENCE, dx)
    hx2 = paired_test(X["model_tahoe_input"], X["DM_loo_M1_tahoe"], SEEDS["HX2"], None, MIN_LINES_INFERENCE, dx)
    e3 = X.index[X["expt_used"] == 3]
    sens3 = paired_test(X.loc[e3, "model_tahoe_input"], X.loc[e3, "model_mix_input"], SEEDS["sens_HX1_expt3_only"], None, MIN_LINES_INFERENCE, dx)
    m4 = X.index[X["has_mix_truth"].astype(bool)]
    S["crossover"] = {
        "n_qualifying_lines": int(len(X)), "lines": list(X.index), "n_scorable_both_inputs": int(X["tahoe_minus_mix_input"].notna().sum()),
        "descriptive_only_if_fewer_than": MIN_LINES_INFERENCE,
        "H_X1_tahoe_input_vs_mix_input_tahoe_truth": hx1, "H_X2_tahoe_input_vs_DM_leave_line_out": hx2,
        "sensitivity_H_X1_expt3_inputs_only_not_a_hypothesis": {**sens3, "lines": list(e3)},
        "descriptive": {"tahoe_input_vs_G": descriptive_diff(X["model_tahoe_input"], X["G_M1_tahoe"]), "mix_input_vs_G": descriptive_diff(X["model_mix_input"], X["G_M1_tahoe"]),
                        "mix_input_vs_DM_loo": descriptive_diff(X["model_mix_input"], X["DM_loo_M1_tahoe"]),
                        "tahoe_input_vs_NN": descriptive_diff(X["model_tahoe_input"], X["NN_M1_tahoe"]), "mix_input_vs_NN": descriptive_diff(X["model_mix_input"], X["NN_M1_tahoe"]),
                        "tahoe_input_vs_NN_tissue_matched_subset": descriptive_diff(X["model_tahoe_input"], X["NNtissue_M1_tahoe"]),
                        "tahoe_input_vs_DM5_loo": descriptive_diff(X["model_tahoe_input"], X["DM5_loo_M1_tahoe"]),
                        "tahoe_minus_mix_input_by_expt_used": {str(e): descriptive_diff(X.loc[X["expt_used"] == e, "model_tahoe_input"], X.loc[X["expt_used"] == e, "model_mix_input"]) for e in (3, 10)},
                        "four_lines_with_MIX_truth_scored_on_MIX_truth": {
                            "lines": list(m4),
                            "tahoe_input": descriptive_diff(X.loc[m4, "model_tahoe_input_mixtruth"], X.loc[m4, "DM_loo_M1_mix"]),
                            "mix_pool_input": descriptive_diff(X.loc[m4, "model_mix_input_mixtruth"], X.loc[m4, "DM_loo_M1_mix"]),
                            "V_allcell_input_0p5": descriptive_diff(X.loc[m4, "V_allcell_0p5_mixtruth"], X.loc[m4, "DM_loo_M1_mix"]),
                            "note": "mean_a = model M1, mean_b = DM leave-line-out M1, both against the MIX-Seq 0.1 uM truth; n = 4, no inference"}},
        "baseline_means_vs_tahoe_truth": {k: float(X[k].mean()) for k in ("random_M1_tahoe", "G_M1_tahoe", "DM_loo_M1_tahoe", "DM5_loo_M1_tahoe", "DM005_loo_M1_tahoe", "NN_M1_tahoe")},
        "interpretation": interpret_crossover(hx1["supported"], hx2["supported"], hx1["n_lines"], dx or hx1["descriptive_only"])}

    # ============ dose bracket (H-D1, H-D2) on the 62 held-out lines
    H = bh[bh.tahoe_status == "HELD_OUT"].set_index("line")
    m005 = line_mean(G[G.arm == "dose005"], "M1")
    vs = VG[VG.scorable]
    m05_2 = vs[vs.rep.isin(DOSE_REP_RULE)].groupby("line")["M1"].mean()
    m05_3 = vs.groupby("line")["M1"].mean()
    D = H.copy()
    D["model_0p05"] = m005.reindex(D.index)
    D["model_0p5_reps01"] = m05_2.reindex(D.index)
    D["model_0p5_all3"] = m05_3.reindex(D.index)
    D["n_scored_0p05"] = G[(G.arm == "dose005") & G.scorable].groupby("line").size().reindex(D.index).fillna(0).astype(int)
    D["dose_gain_0p05_minus_0p5_reps01"] = D["model_0p05"] - D["model_0p5_reps01"]
    D["model_0p05_minus_bestDM"] = D["model_0p05"] - D[f"{best_dm}_M1"]
    D["model_0p05_minus_G"] = D["model_0p05"] - D["G_M1"]
    D["model_0p05_minus_DM005"] = D["model_0p05"] - D["DM005_M1"]
    D["model_0p05_minus_NN"] = D["model_0p05"] - D["NN_M1"]
    D["model_0p5_reps01_minus_bestDM"] = D["model_0p5_reps01"] - D[f"{best_dm}_M1"]
    D.reset_index().to_csv(out_dir / "EXPLORATORY_followup_dose_per_line.csv", index=False)
    dd = bool(degraded.get("dose005"))
    hd1 = paired_test(D["model_0p05"], D["model_0p5_reps01"], SEEDS["HD1"], SEEDS["HD1_boot"], 1, dd)
    hd2 = paired_test(D["model_0p05"], D[f"{best_dm}_M1"], SEEDS["HD2"], SEEDS["HD2_boot"], 1, dd)
    sens_d = paired_test(D["model_0p05"], D["model_0p5_all3"], SEEDS["sens_HD1_all3reps"], None, 1, dd)
    S["dose_bracket"] = {
        "n_heldout_lines": int(len(D)), "n_with_scorable_0p05": int(D["model_0p05"].notna().sum()), "best_DM_label": best_dm,
        "rule_0p5_comparison": f"PREREG V reps {list(DOSE_REP_RULE)} (first 2 of 3) primary; all 3 reps as sensitivity",
        "H_D1_model_0p05_vs_0p5": hd1, "H_D2_model_0p05_vs_best_DM": hd2, "sensitivity_H_D1_all3_reps_not_a_hypothesis": sens_d,
        "descriptive": {"model_0p05_vs_G": descriptive_diff(D["model_0p05"], D["G_M1"], SEEDS["HD2_boot"] + 10),
                        "model_0p05_vs_DM005": descriptive_diff(D["model_0p05"], D["DM005_M1"], SEEDS["HD2_boot"] + 11),
                        "model_0p05_vs_DM_0p5": descriptive_diff(D["model_0p05"], D["DM_M1"], SEEDS["HD2_boot"] + 12),
                        "model_0p05_vs_NN": descriptive_diff(D["model_0p05"], D["NN_M1"], SEEDS["HD2_boot"] + 13),
                        "model_0p05_vs_NN_tissue_matched_subset": descriptive_diff(D["model_0p05"], D["NNtissue_M1"]),
                        "model_0p5_reps01_vs_bestDM": descriptive_diff(D["model_0p5_reps01"], D[f"{best_dm}_M1"], SEEDS["HD2_boot"] + 14),
                        "model_0p5_reps01_vs_NN": descriptive_diff(D["model_0p5_reps01"], D["NN_M1"], SEEDS["HD2_boot"] + 15)},
        "baseline_means_heldout": {k: float(D[k].mean()) for k in ("random_M1", "G_M1", "DM_M1", "DM5_M1", "DM005_M1", "NN_M1")},
        "thyroid_lines_descriptive": {l: {k: (None if pd.isna(D.loc[l, k]) else float(D.loc[l, k])) for k in ("model_0p05", "model_0p5_reps01", "G_M1", "DM_M1", "DM005_M1", "NN_M1")}
                                      for l in ("8505C_THYROID", "CAL62_THYROID") if l in D.index},
        "interpretation": interpret_dose(hd1["supported"], hd2["supported"], dd)}

    # ============ NN baseline on held-out lines (known value, no model needed) next to G and DM
    S["nn_baseline_known_values_heldout"] = {k: float(D[k].mean()) for k in ("random_M1", "G_M1", "DM_M1", "DM5_M1", "DM005_M1", "NN_M1")}
    S["nn_baseline_tissue_matched_subset"] = {"n_lines": int(D["NNtissue_M1"].notna().sum()), "NNtissue_mean": float(D["NNtissue_M1"].mean()),
                                              "NN_mean_same_lines": float(D.loc[D["NNtissue_M1"].notna(), "NN_M1"].mean()), "DM_mean_same_lines": float(D.loc[D["NNtissue_M1"].notna(), "DM_M1"].mean())}
    tests = {"H_X1": hx1, "H_X2": hx2, "H_D1": hd1, "H_D2": hd2}
    ps = [tests[k]["p_one_sided"] for k in tests]
    hol = isa.holm_adjust(ps)
    S["decision"] = {"H_X1": hx1["supported"], "H_X2": hx2["supported"], "H_D1": hd1["supported"], "H_D2": hd2["supported"],
                     "interpretation_crossover": S["crossover"]["interpretation"], "interpretation_dose": S["dose_bracket"]["interpretation"],
                     "holm_adjusted_p_descriptive_only": {k: float(p) for k, p in zip(tests, hol)},
                     "multiplicity": "four tests (H-X1, H-X2, H-D1, H-D2) at one-sided alpha 0.05, uncorrected; Holm-adjusted p reported descriptively; sensitivities and descriptive contrasts are not tests"}
    return S


# ----------------------------------------------------------------------------- synthetic self-test
def make_synthetic_new(variant: str, scratch: Path) -> Path:
    """SYNTHETIC generations on the real follow-up slot grid. Never model output."""
    grid = pd.read_csv(fb.RUN_IN / "slot_grid.csv")
    lists = json.loads((fb.BASE_DIR / "EXPLORATORY_baseline_gene_lists.json").read_text())
    _, universe, _, _ = hb.load_tahoe_assets()
    dm05, mixtruth = build_truths(universe)
    dm_all = lists["DM_trametinib_all_lines"]
    rng = np.random.default_rng(54321)

    def informed(lfc: dict, sd: float):
        g = np.array(list(lfc))
        base = np.array([lfc[x] for x in g])
        v = base + rng.normal(0, sd * base.std(), len(g))   # noise relative to the spread of the truth
        o = np.argsort(-v)
        return g[o[:100]].tolist(), g[o[::-1][:100]].tolist()

    def generic():
        return [g for g in dm_all["up"] if rng.random() > 0.1], [g for g in dm_all["down"] if rng.random() > 0.1]
    texts = []
    for r in grid.itertuples():
        if variant == "random":
            gs = rng.choice(universe, 400, replace=False).tolist()
            up, dn = gs[:200], gs[200:]
        elif variant == "platform":     # Tahoe-style input informed by the Tahoe truth; MIX-style input generic; dose arm generic
            if r.arm == "xo_tahoe":
                up, dn = informed(dm05.truth(r.model_id).lfc_map, 0.7)
            else:
                up, dn = generic()
        elif variant == "dose":         # low-dose arm informed by the MIX truth, others generic
            if r.arm == "dose005":
                up, dn = informed(mixtruth[r.cell_line].lfc_map, 0.7)
            else:
                up, dn = generic()
        else:
            raise ValueError(variant)
        texts.append(" ".join(["+" + g for g in up] + ["-" + g for g in dn]))
    df = grid.copy()
    df["raw_text"] = texts
    df["conc_uM"] = [f"{c:g}" for c in grid["conc_uM"]]
    df["seed"] = 0
    df["new_tokens"] = 600
    df["finished_eos"] = 1
    df["finite_ok"] = 1
    df["error"] = ""
    p = scratch / f"synthetic_followup_raw_{variant}.csv"
    df.to_csv(p, index=False)
    return p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=str(DEFAULT_RAW))
    ap.add_argument("--v-raw", default=str(V_RAW))
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--allow-incomplete", action="store_true")
    ap.add_argument("--selftest", default=None, help="scratch dir for SYNTHETIC data (outside results/)")
    a = ap.parse_args()
    hb.check_inputs()
    fb.check_v_files()
    man = json.loads((fb.RUN_IN / "MANIFEST.json").read_text())
    for f, h in man["run_inputs_sha256"].items():
        assert fb.sha256_file(fb.RUN_IN / f) == h, f"run_inputs/{f} changed since the manifest"
    for f, h in man["baseline_files_sha256"].items():
        assert fb.sha256_file(fb.BASE_DIR / f) == h, f"baselines/{f} changed since the manifest"

    if a.selftest:
        scratch = Path(a.selftest).resolve()
        assert not str(scratch).startswith(str((ROOT / "results").resolve())), "selftest scratch dir must be outside results/"
        scratch.mkdir(parents=True, exist_ok=True)
        vp = hm.make_synthetic("dm", scratch)       # synthetic stand-in for the PREREG V raw outputs (V grid, DM lists with dropout)
        vraw = pd.read_csv(vp)
        for variant in ("platform", "dose", "random"):
            rp = make_synthetic_new(variant, scratch)
            od = scratch / f"out_{variant}"
            od.mkdir(exist_ok=True)
            S = run_analysis(pd.read_csv(rp), vraw, od, check_v_sha=False)
            (od / "EXPLORATORY_followup_summary.json").write_text(json.dumps(jsonable(S), indent=1) + "\n")
            c, d = S["crossover"], S["dose_bracket"]
            print(f"[selftest {variant}] HX1 d={c['H_X1_tahoe_input_vs_mix_input_tahoe_truth']['delta']:.3f} p={c['H_X1_tahoe_input_vs_mix_input_tahoe_truth']['p_one_sided']:.4f} | "
                  f"HX2 d={c['H_X2_tahoe_input_vs_DM_leave_line_out']['delta']:.3f} p={c['H_X2_tahoe_input_vs_DM_leave_line_out']['p_one_sided']:.4f} | "
                  f"HD1 d={d['H_D1_model_0p05_vs_0p5']['delta']:.3f} p={d['H_D1_model_0p05_vs_0p5']['p_one_sided']:.4f} | "
                  f"HD2 d={d['H_D2_model_0p05_vs_best_DM']['delta']:.3f} p={d['H_D2_model_0p05_vs_best_DM']['p_one_sided']:.4f} | {c['interpretation']['code']} | {d['interpretation']['code']}")
        return

    raw_p = Path(a.raw)
    if raw_p.resolve() != DEFAULT_RAW.resolve() and a.out_dir is None:
        sys.exit("refusing: a non-default --raw requires an explicit --out-dir")
    out_dir = Path(a.out_dir) if a.out_dir else DEFAULT_OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(raw_p)
    vraw = pd.read_csv(a.v_raw)
    S = run_analysis(raw, vraw, out_dir, a.allow_incomplete, check_v_sha=True, v_raw_path=Path(a.v_raw))
    S["input_sha256"] = {"raw_outputs": fb.sha256_file(raw_p), "V_raw_outputs": fb.sha256_file(Path(a.v_raw)), "run_inputs_MANIFEST.json": fb.sha256_file(fb.RUN_IN / "MANIFEST.json"),
                         "analysis_script": fb.sha256_file(Path(__file__)), **hb.check_inputs()}
    (out_dir / "EXPLORATORY_followup_summary.json").write_text(json.dumps(jsonable(S), indent=1) + "\n", encoding="utf-8")
    print(json.dumps(jsonable(S), indent=1))


if __name__ == "__main__":
    main()
