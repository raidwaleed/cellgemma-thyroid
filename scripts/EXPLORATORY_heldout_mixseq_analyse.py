#!/usr/bin/env python3
"""EXPLORATORY held-out MIX-Seq test: analysis implementing exactly notes/PREREG_HELDOUT_MIXSEQ.md.

Real run (after the GPU run):
    python3 -I scripts/EXPLORATORY_heldout_mixseq_analyse.py
reads results/EXPLORATORY_heldout_mixseq/raw/cellgemma_raw_outputs.csv and writes
results/EXPLORATORY_heldout_mixseq/analysis/{EXPLORATORY_heldout_summary.json, EXPLORATORY_heldout_per_line.csv, ...}.

Any other --raw path requires an explicit --out-dir (so synthetic data can never write into the real analysis folder).
`--selftest SCRATCH_DIR` writes SYNTHETIC generations (never model output) to SCRATCH_DIR and runs the full pipeline on
them; SCRATCH_DIR must not be inside results/.

Scoring (all inherited from the SHA-checked PREREG III scorer, scripts/EXPLORATORY_input_shift_analyse.py):
  parse = frozen parse(); first 100 up and first 100 down genes after de-duplication; a generation with < 20 up or
  < 20 down genes is unscorable; M1 = mean(fraction of up genes with measured log2FC > 0, fraction of down genes
  with log2FC < 0) over listed genes present in the truth table (genes absent from the table, i.e. with < 50 UMI,
  are dropped). Line-level model M1 = mean of per-generation M1 over scorable reps.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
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


hb = _load("hb_build", ROOT / "scripts/EXPLORATORY_heldout_mixseq_build_inputs.py")
isa = hb.isa

OUT = hb.OUT
DEFAULT_RAW = OUT / "raw/cellgemma_raw_outputs.csv"
DEFAULT_OUT = OUT / "analysis"

N_BOOT = 20000
SEEDS = {"H1": 20261221, "H2": 20261222, "H2_boot": 20261223, "H3_boot": 20261224, "H5": 20261225,
         "sens_DM5": 20261226, "sens_H5_no22RV1": 20261227}
ALPHA = 0.05
PRACTICAL_MIN_DELTA = 0.02
TRUTH_OWN_SPECIFICITY_CONTEXT = {  # from results/EXPLORATORY_heldout_mixseq/PREP_REPORT.md section 1 / 5.1 (trametinib, expt 3 vs 10, F=50, 18 lines)
    "within_line_M1_median": 0.893, "across_line_M1_median": 0.751, "gap": 0.142}
THYROID = ("8505C_THYROID", "CAL62_THYROID")


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def boot_ci(x, seed: int, n_boot: int = N_BOOT) -> dict:
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return {"mean": float("nan"), "lo": float("nan"), "hi": float("nan"), "n": 0, "seed": seed, "n_boot": n_boot}
    rng = np.random.default_rng(seed)
    m = x[rng.integers(0, len(x), size=(n_boot, len(x)))].mean(axis=1)
    return {"mean": float(x.mean()), "lo": float(np.percentile(m, 2.5)), "hi": float(np.percentile(m, 97.5)),
            "n": int(len(x)), "seed": seed, "n_boot": n_boot}


def perm_test(diffs, seed: int) -> dict:
    r = isa.sign_flip_permutation_test(np.asarray(diffs, dtype=np.float64), seed=seed)
    r["supported"] = bool(np.isfinite(r["delta"]) and r["delta"] > 0 and r["p_one_sided"] < ALPHA)
    r["negligible_size_lt_0.02"] = bool(np.isfinite(r["delta"]) and abs(r["delta"]) < PRACTICAL_MIN_DELTA)
    return r


def jacc(a, b) -> float:
    a, b = set(a), set(b)
    u = a | b
    return float(len(a & b) / len(u)) if u else float("nan")


# ----------------------------------------------------------------------------- scoring
def score_generations(raw: pd.DataFrame, lt: pd.DataFrame, truth: dict, parse) -> tuple[pd.DataFrame, dict, dict]:
    """Per-generation records, parsed top-100 lists (scorable only), and per-gen M1 against every trametinib truth."""
    idx2line = dict(zip(lt["profile_idx"], lt["line"]))
    recs, lists, vs_all = [], {}, {}
    for i, r in enumerate(raw.itertuples(index=False)):
        text = "" if pd.isna(r.raw_text) else str(r.raw_text)
        up, dn, pos = isa.parse_with_positions(text, frozen_parse=parse)
        line = idx2line[int(r.profile_idx)]
        arm = str(r.arm).strip()
        tm = truth[arm]
        sc = isa.score_gene_lists(up, dn, pos, tm[line])
        key = (arm, int(r.profile_idx), int(r.rep))
        recs.append({"arm": arm, "profile_idx": int(r.profile_idx), "line": line, "rep": int(r.rep), "n_up": sc["n_up"], "n_down": sc["n_down"],
                     "scorable": bool(sc["scorable"]), "M1": sc["M1"], "m1_up": sc["m1_up"], "m1_down": sc["m1_down"],
                     "n_u_present": sc["n_u_present"], "n_d_present": sc["n_d_present"],
                     "finished_eos": int(getattr(r, "finished_eos", -1)), "finite_ok": int(getattr(r, "finite_ok", 1))})
        if sc["scorable"]:
            lists[key] = (up[:isa.K_TOP], dn[:isa.K_TOP])
            if arm == "mx_tram":
                vs_all[key] = {l: isa.score_gene_lists(up, dn, pos, t)["M1"] for l, t in tm.items()}
    return pd.DataFrame(recs), lists, vs_all


def mean_or_nan(v) -> float:
    v = np.asarray([x for x in v if np.isfinite(x)], dtype=np.float64)
    return float(v.mean()) if len(v) else float("nan")


def check_integrity(raw: pd.DataFrame, grid: pd.DataFrame, allow_incomplete: bool) -> dict:
    key = lambda df: list(zip(df["arm"].astype(str).str.strip(), df["profile_idx"].astype(int), df["tahoe_drug"].astype(str).str.strip(), df["rep"].astype(int)))
    kr, kg = key(raw), key(grid)
    sr, sg = set(kr), set(kg)
    comp = {"expected": len(sg), "rows": len(kr), "n_duplicate_keys": len(kr) - len(sr), "n_missing": len(sg - sr), "n_extra": len(sr - sg),
            "complete": bool(sr == sg and len(kr) == len(sr))}
    m = raw.assign(_k=kr).merge(grid.assign(_k=kg)[["_k", "cell_line", "model_id", "slot_seed"]], on="_k", how="left", suffixes=("", "_grid"))
    comp["conc_uM_all_0.5"] = bool(np.allclose(raw["conc_uM"].astype(float), 0.5))
    comp["cell_line_matches_grid"] = bool((m["cell_line"] == m["cell_line_grid"]).all())
    comp["model_id_matches_grid"] = bool((m["model_id"] == m["model_id_grid"]).all())
    comp["slot_seed_matches_grid"] = bool((m["slot_seed"].astype(int) == m["slot_seed_grid"]).all())
    comp["n_error_rows"] = int(raw["error"].fillna("").astype(str).str.len().gt(0).sum()) if "error" in raw else 0
    comp["finite_ok_all"] = bool(raw["finite_ok"].astype(str).isin(["1", "True", "true"]).all()) if "finite_ok" in raw else True
    comp["frac_truncated"] = float(1 - raw["finished_eos"].astype(str).isin(["1", "True", "true"]).mean()) if "finished_eos" in raw else float("nan")
    bad = [k for k in ("conc_uM_all_0.5", "cell_line_matches_grid", "model_id_matches_grid") if not comp[k]]
    if bad or (not comp["complete"] and not allow_incomplete):
        raise ValueError(f"integrity failure: {bad}; completeness={comp}")
    return comp


def interpret(h1: bool, h2: bool, h3: bool) -> dict:
    """Pre-registered interpretation table (notes/PREREG_HELDOUT_MIXSEQ.md section 'Interpretation rules')."""
    if not h1 and not h2:
        code, text = "NO_SIGNAL_OVER_GLOBAL_PRIOR", ("H1 not supported: no evidence that the model beats even the drug-agnostic global prior on these lines. "
            "With the platform shift, the dose mismatch and the one-replicate truth this cannot separate model failure from input/assay shift (see H4).")
    elif not h1 and h2:
        code, text = "ANOMALY_CHECK_BASELINES", "H2 supported without H1 (generic drug response below the global prior): inspect baselines and scoring before interpreting."
    elif h1 and not h2:
        code, text = "NOTHING_BEYOND_GENERIC_DRUG_RESPONSE", ("H1 supported, H2 not: on unseen lines the model adds nothing beyond a generic drug response"
            + ("; a line-specific component is detectable (H3) but it does not lift the model above the generic list." if h3 else "; no line specificity (H3 not supported)."))
    elif h1 and h2 and h3:
        code, text = "DRUG_AND_LINE_SPECIFIC", "H1, H2 and H3 supported: the model exceeds a generic drug response on unseen lines and its output depends on the input line."
    else:
        code, text = "DRUG_SPECIFIC_NOT_LINE_SPECIFIC", ("H1 and H2 supported, H3 not: the model exceeds the Tahoe-average generic response but no cell-line dependence "
            "is detectable; this is not evidence that it generalises across cell contexts.")
    return {"code": code, "text": text}


# ----------------------------------------------------------------------------- main analysis
def run_analysis(raw: pd.DataFrame, out_dir: Path, base_csv: Path, lists_json: Path, allow_incomplete: bool = False) -> dict:
    parse = isa.load_frozen_parse(isa.SCORER_PATH)
    lt = pd.read_csv(hb.RUN_IN / "line_table.csv")
    grid = pd.read_csv(hb.RUN_IN / "slot_grid.csv")
    comp = check_integrity(raw, grid, allow_incomplete)
    truth_df = hb.load_truth_df()
    truth = {a: hb.truth_maps(truth_df, v[1]) for a, v in hb.ARMS.items()}
    base = pd.read_csv(base_csv)
    base_lists = json.loads(lists_json.read_text())

    gen, lists, vs_all = score_generations(raw, lt, truth, parse)
    gen.to_csv(out_dir / "EXPLORATORY_heldout_per_generation.csv", index=False)

    # ---- line-level table
    rows = []
    for b in base.itertuples():
        g = gen[(gen["arm"] == b.arm) & (gen["line"] == b.line)]
        sc = g[g["scorable"]]
        rows.append({"arm": b.arm, "drug": b.drug, "line": b.line, "profile_idx": b.profile_idx, "tahoe_status": b.tahoe_status, "thyroid": b.thyroid, "BRAF_MUT": b.BRAF_MUT,
                     "n_gens": len(g), "n_scored": len(sc), "model_M1": mean_or_nan(sc["M1"]), "rep_M1": ";".join(f"{x:.4f}" for x in sc["M1"]),
                     "G_M1": b.G_M1, "DM_M1": b.DM_M1, "DM5_M1": b.DM5_M1, "random_M1": b.random_M1})
    L = pd.DataFrame(rows)
    for c in ("G", "DM", "DM5"):
        L[f"model_minus_{c}"] = L["model_M1"] - L[f"{c}_M1"]

    S = {"label": "EXPLORATORY held-out MIX-Seq (notes/PREREG_HELDOUT_MIXSEQ.md)", "integrity": comp, "seeds": SEEDS, "n_perm": isa.N_PERM, "n_boot": N_BOOT}
    gt = gen.groupby("arm").agg(n=("scorable", "size"), frac_scorable=("scorable", "mean"), mean_n_up=("n_up", "mean"), mean_n_down=("n_down", "mean"))
    S["generation_validity"] = {a: {k: float(v) for k, v in r.items()} for a, r in gt.iterrows()}

    tram = L[L["arm"] == "mx_tram"].copy().set_index("line")
    ho = tram[(tram["tahoe_status"] == "HELD_OUT") & np.isfinite(tram["model_M1"])]
    S["primary_population"] = {"n_held_out_lines_usable": int((tram["tahoe_status"] == "HELD_OUT").sum()), "n_with_scorable_model_output": int(len(ho))}

    # ---- H1, H2 (+ sensitivity DM5)
    h1 = perm_test(ho["model_M1"] - ho["G_M1"], SEEDS["H1"])
    h2 = perm_test(ho["model_M1"] - ho["DM_M1"], SEEDS["H2"])
    h2["bootstrap_95_diff"] = boot_ci((ho["model_M1"] - ho["DM_M1"]).to_numpy(), SEEDS["H2_boot"])
    sens = perm_test(ho["model_M1"] - ho["DM5_M1"], SEEDS["sens_DM5"])
    S["H1_model_vs_G"] = {**h1, "mean_model_M1": float(ho["model_M1"].mean()), "mean_G_M1": float(ho["G_M1"].mean())}
    S["H2_model_vs_DM"] = {**h2, "mean_model_M1": float(ho["model_M1"].mean()), "mean_DM_M1": float(ho["DM_M1"].mean())}
    S["sensitivity_model_vs_DM5_not_a_hypothesis"] = {**sens, "mean_DM5_M1": float(ho["DM5_M1"].mean())}

    # ---- H3 line specificity (trametinib, held-out lines only)
    hl = list(ho.index)
    pidx = dict(zip(lt["line"], lt["profile_idx"]))
    M = np.full((len(hl), len(hl)), np.nan)
    for i, li in enumerate(hl):
        gens_i = [vs_all[k] for k in vs_all if k[0] == "mx_tram" and k[1] == pidx[li]]
        for j, lj in enumerate(hl):
            M[i, j] = mean_or_nan([gv[lj] for gv in gens_i])
    own = np.diag(M).copy()
    oth = np.array([np.nanmean(np.delete(M[i], i)) for i in range(len(hl))]) if len(hl) > 1 else np.full(len(hl), np.nan)
    gap = own - oth
    pd.DataFrame(M, index=hl, columns=hl).to_csv(out_dir / "EXPLORATORY_heldout_H3_matrix_output_line_by_truth_line.csv")
    ci3 = boot_ci(gap, SEEDS["H3_boot"])
    # reference: any line-independent list has mean gap exactly 0 (checked on the DM list)
    dm_list = base_lists["DM_trametinib_0.5uM_all_lines"]
    ref = []
    dm_pos = {g: i for i, g in enumerate(dm_list["up"] + dm_list["down"])}
    mm = np.array([isa.score_gene_lists(dm_list["up"], dm_list["down"], dm_pos, truth["mx_tram"][l])["M1"] for l in hl])
    for i in range(len(hl)):
        ref.append(mm[i] - np.nanmean(np.delete(mm, i)))
    S["H3_line_specificity"] = {"n_lines": int(len(hl)), "mean_own_truth_M1": float(np.nanmean(own)), "mean_other_truth_M1": float(np.nanmean(oth)),
                                "mean_gap": ci3["mean"], "bootstrap_95": ci3, "supported": bool(np.isfinite(ci3["lo"]) and ci3["lo"] > 0),
                                "n_lines_positive_gap": int(np.nansum(gap > 0)), "reference_fixed_DM_list_mean_gap": float(np.nanmean(ref)),
                                "truth_own_specificity_context": TRUTH_OWN_SPECIFICITY_CONTEXT}
    tram.loc[hl, "H3_own_truth_M1"] = own
    tram.loc[hl, "H3_other_truths_M1"] = oth
    tram.loc[hl, "H3_gap"] = gap

    # ---- H4 descriptive: IN_TAHOE vs HELD_OUT
    h4 = {}
    for grp in ("HELD_OUT", "IN_TAHOE"):
        d = tram[(tram["tahoe_status"] == grp) & np.isfinite(tram["model_M1"])]
        h4[grp] = {"n": int(len(d)), "mean_model_M1": float(d["model_M1"].mean()), "mean_DM_M1": float(d["DM_M1"].mean()), "mean_G_M1": float(d["G_M1"].mean()),
                   "mean_model_minus_DM": float(d["model_minus_DM"].mean()), "sd_model_minus_DM": float(d["model_minus_DM"].std(ddof=1)) if len(d) > 1 else float("nan"),
                   "mean_model_minus_G": float(d["model_minus_G"].mean())}
    h4["IN_TAHOE_lines"] = {l: {"model_M1": float(r["model_M1"]), "DM_M1": float(r["DM_M1"]), "model_minus_DM": float(r["model_minus_DM"])}
                            for l, r in tram[tram["tahoe_status"] == "IN_TAHOE"].iterrows()}
    h4["held_out_minus_in_tahoe"] = {"model_M1": h4["HELD_OUT"]["mean_model_M1"] - h4["IN_TAHOE"]["mean_model_M1"],
                                     "model_minus_DM": h4["HELD_OUT"]["mean_model_minus_DM"] - h4["IN_TAHOE"]["mean_model_minus_DM"]}
    S["H4_descriptive_no_test"] = h4

    # ---- H5 dabrafenib
    dab = L[L["arm"] == "mx_dab"].copy().set_index("line")
    fl = dab[(dab["BRAF_MUT"] == 1) & np.isfinite(dab["model_M1"])]
    h5 = perm_test(fl["model_M1"] - fl["DM_M1"], SEEDS["H5"])
    nf = fl.drop(index=[l for l in fl.index if l == "22RV1_PROSTATE"])
    h5s = perm_test(nf["model_M1"] - nf["DM_M1"], SEEDS["sens_H5_no22RV1"])
    unfl = dab[dab["BRAF_MUT"] != 1]
    # descriptive: top-100 Jaccard within vs between BRAF-flag groups (all dabrafenib lines with scorable output)
    dl = {}
    for (arm, pi, rep), (u, d) in lists.items():
        if arm == "mx_dab":
            dl.setdefault(pi, []).append((u, d))
    idx2 = dict(zip(lt["profile_idx"], lt["line"]))
    flag = {l: bool(dab.loc[l, "BRAF_MUT"] == 1) for l in dab.index}
    pair_vals = {"FF": [], "UU": [], "FU": []}
    for a, b in itertools.combinations(sorted(dl), 2):
        la, lb = idx2[a], idx2[b]
        v = [0.5 * (jacc(ua, ub) + jacc(da, db)) for (ua, da) in dl[a] for (ub, db) in dl[b]]
        cat = "FF" if flag[la] and flag[lb] else ("UU" if (not flag[la]) and (not flag[lb]) else "FU")
        pair_vals[cat].append(float(np.mean(v)))
    within_all = pair_vals["FF"] + pair_vals["UU"]
    same_line = [0.5 * (jacc(r1[0], r2[0]) + jacc(r1[1], r2[1])) for reps in dl.values() for r1, r2 in itertools.combinations(reps, 2)]
    S["H5_dabrafenib"] = {
        "braf_flagged_lines": list(fl.index), "n_flagged_scored": int(len(fl)), "n_flagged_total": int((dab["BRAF_MUT"] == 1).sum()),
        "underpowered_note": "about 7 lines: the sign-flip test cannot go below p = 1/128 even if every difference is positive",
        "model_vs_DM": {**h5, "mean_model_M1": float(fl["model_M1"].mean()), "mean_DM_M1": float(fl["DM_M1"].mean()), "mean_G_M1": float(fl["G_M1"].mean())},
        "descriptive_not_hypotheses": {"mean_model_minus_G": float((fl["model_M1"] - fl["G_M1"]).mean()), "mean_model_minus_0.5": float((fl["model_M1"] - 0.5).mean()),
                                       "mean_DM_minus_0.5": float((fl["DM_M1"] - 0.5).mean()),
                                       "note": "the Tahoe-average dabrafenib list scores below 0.5 in BRAF-flagged lines (known before the run), so model > DM is a weak bar here"},
        "sensitivity_excluding_22RV1_not_a_hypothesis": {**h5s, "n_lines": int(len(nf))},
        "unflagged_lines_NOT_scored_against_truth": int(len(unfl)),
        "jaccard_top100_descriptive": {"mean_within_groups": float(np.mean(within_all)) if within_all else float("nan"),
                                       "mean_FF": float(np.mean(pair_vals["FF"])) if pair_vals["FF"] else float("nan"),
                                       "mean_UU": float(np.mean(pair_vals["UU"])) if pair_vals["UU"] else float("nan"),
                                       "mean_between_FU": float(np.mean(pair_vals["FU"])) if pair_vals["FU"] else float("nan"),
                                       "within_minus_between": (float(np.mean(within_all) - np.mean(pair_vals["FU"])) if within_all and pair_vals["FU"] else float("nan")),
                                       "n_pairs": {k: len(v) for k, v in pair_vals.items()},
                                       "mean_same_line_rep_to_rep": float(np.mean(same_line)) if same_line else float("nan")}}

    # ---- thyroid lines individually (descriptive)
    th = {}
    for l in THYROID:
        e = {}
        if l in tram.index:
            r = tram.loc[l]
            e["trametinib"] = {k: (None if pd.isna(r[k]) else float(r[k])) for k in ("model_M1", "G_M1", "DM_M1", "DM5_M1", "model_minus_G", "model_minus_DM", "H3_gap", "random_M1")}
            e["trametinib"]["rep_M1"] = r["rep_M1"]
        if l in dab.index and dab.loc[l, "BRAF_MUT"] == 1:
            r = dab.loc[l]
            e["dabrafenib_BRAF_flagged"] = {k: (None if pd.isna(r[k]) else float(r[k])) for k in ("model_M1", "G_M1", "DM_M1", "model_minus_DM")}
            e["dabrafenib_BRAF_flagged"]["rep_M1"] = r["rep_M1"]
        else:
            e["dabrafenib"] = "not scored (line not BRAF-flagged)"
        th[l] = e
    S["thyroid_lines_descriptive"] = th

    S["decision"] = {"H1": h1["supported"], "H2": h2["supported"], "H3": S["H3_line_specificity"]["supported"], "H5": h5["supported"],
                     "interpretation_H1_H2_H3": interpret(h1["supported"], h2["supported"], S["H3_line_specificity"]["supported"]),
                     "multiplicity": "5 tests (H1, H2, H3, H5, plus H4 descriptive); uncorrected"}
    L_out = L.merge(tram[["H3_own_truth_M1", "H3_other_truths_M1", "H3_gap"]].reset_index(), on="line", how="left")
    L_out.loc[L_out["arm"] != "mx_tram", ["H3_own_truth_M1", "H3_other_truths_M1", "H3_gap"]] = np.nan
    L_out.to_csv(out_dir / "EXPLORATORY_heldout_per_line.csv", index=False)
    return S


# ----------------------------------------------------------------------------- synthetic self-test
def make_synthetic(variant: str, scratch: Path) -> Path:
    """SYNTHETIC generations on the real slot grid. Never model output."""
    grid = pd.read_csv(hb.RUN_IN / "slot_grid.csv")
    lists = json.loads((hb.BASE_DIR / "EXPLORATORY_baseline_gene_lists.json").read_text())
    _, universe, _, _ = hb.load_tahoe_assets()
    truth_df = hb.load_truth_df()
    truth = {a: hb.truth_maps(truth_df, v[1]) for a, v in hb.ARMS.items()}
    rng = np.random.default_rng(12345)
    texts = []
    for r in grid.itertuples():
        fam = "trametinib" if r.arm == "mx_tram" else "dabrafenib"
        if variant == "dm":      # generic list with a little rep noise (line independent)
            dm = lists[f"DM_{fam}_0.5uM_all_lines"]
            up = [g for g in dm["up"] if rng.random() > 0.1]
            dn = [g for g in dm["down"] if rng.random() > 0.1]
        elif variant == "random":
            gs = rng.choice(universe, 400, replace=False).tolist()
            up, dn = gs[:200], gs[200:]
        elif variant == "linespecific":   # positive control: genes ranked from the line's own truth plus noise
            lf = truth[r.arm][r.cell_line].lfc_map
            g = np.array(list(lf)); v = np.array([lf[x] for x in g]) + rng.normal(0, 1.0, len(g))
            o = np.argsort(-v)
            up, dn = g[o[:100]].tolist(), g[o[::-1][:100]].tolist()
        else:
            raise ValueError(variant)
        texts.append(" ".join(["+" + g for g in up] + ["-" + g for g in dn]))
    df = grid.rename(columns={}).copy()
    df["raw_text"] = texts
    df["conc_uM"] = "0.5"
    df["seed"] = 0
    df["new_tokens"] = 600
    df["finished_eos"] = 1
    df["finite_ok"] = 1
    df["error"] = ""
    p = scratch / f"synthetic_raw_{variant}.csv"
    df.to_csv(p, index=False)
    return p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=str(DEFAULT_RAW))
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--baselines-dir", default=str(hb.BASE_DIR))
    ap.add_argument("--allow-incomplete", action="store_true")
    ap.add_argument("--selftest", default=None, help="scratch dir for SYNTHETIC data (outside results/)")
    a = ap.parse_args()
    bdir = Path(a.baselines_dir)
    hb.check_inputs()
    man = json.loads((hb.RUN_IN / "MANIFEST.json").read_text())
    for f, h in man["run_inputs_sha256"].items():
        assert hb.sha256_file(hb.RUN_IN / f) == h, f"run_inputs/{f} changed since the manifest"
    for f, h in man["baseline_files_sha256"].items():
        assert hb.sha256_file(bdir / f) == h, f"baselines/{f} changed since the manifest"
    base_csv, lists_json = bdir / "EXPLORATORY_baselines_per_line.csv", bdir / "EXPLORATORY_baseline_gene_lists.json"

    if a.selftest:
        scratch = Path(a.selftest).resolve()
        assert not str(scratch).startswith(str((ROOT / "results").resolve())), "selftest scratch dir must be outside results/"
        scratch.mkdir(parents=True, exist_ok=True)
        for variant in ("dm", "random", "linespecific"):
            raw_p = make_synthetic(variant, scratch)
            od = scratch / f"out_{variant}"
            od.mkdir(exist_ok=True)
            S = run_analysis(pd.read_csv(raw_p), od, base_csv, lists_json)
            (od / "EXPLORATORY_heldout_summary.json").write_text(json.dumps(jsonable(S), indent=1) + "\n")
            print(f"[selftest {variant}] H1 d={S['H1_model_vs_G']['delta']:.3f} p={S['H1_model_vs_G']['p_one_sided']:.4f} | "
                  f"H2 d={S['H2_model_vs_DM']['delta']:.3f} p={S['H2_model_vs_DM']['p_one_sided']:.4f} | H3 gap={S['H3_line_specificity']['mean_gap']:.3f} "
                  f"ci=({S['H3_line_specificity']['bootstrap_95']['lo']:.3f},{S['H3_line_specificity']['bootstrap_95']['hi']:.3f}) | "
                  f"H5 n={S['H5_dabrafenib']['n_flagged_scored']} p={S['H5_dabrafenib']['model_vs_DM']['p_one_sided']:.4f} | {S['decision']['interpretation_H1_H2_H3']['code']}")
        return

    raw_p = Path(a.raw)
    if raw_p.resolve() != DEFAULT_RAW.resolve() and a.out_dir is None:
        sys.exit("refusing: a non-default --raw requires an explicit --out-dir")
    out_dir = Path(a.out_dir) if a.out_dir else DEFAULT_OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(raw_p)
    S = run_analysis(raw, out_dir, base_csv, lists_json, a.allow_incomplete)
    S["input_sha256"] = {"raw_outputs": hb.sha256_file(raw_p), "run_inputs_MANIFEST.json": hb.sha256_file(hb.RUN_IN / "MANIFEST.json"),
                         "baselines_per_line.csv": hb.sha256_file(base_csv), "analysis_script": hb.sha256_file(Path(__file__)), **hb.check_inputs()}
    (out_dir / "EXPLORATORY_heldout_summary.json").write_text(json.dumps(jsonable(S), indent=1) + "\n", encoding="utf-8")
    print(json.dumps(jsonable(S), indent=1))


if __name__ == "__main__":
    main()
