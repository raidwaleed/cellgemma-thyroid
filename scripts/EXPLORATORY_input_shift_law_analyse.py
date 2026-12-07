#!/usr/bin/env python3
"""PREREG IV v2 (notes/PREREG_INPUT_SHIFT_LAW.md) analysis: the aggregation-ladder + depth-sweep
A549 input-shift *law*, scored with the FROZEN PREREG III metrics M1/M2/M3 and decided by the
pre-registered H1 / H2 / Gate-1 rules.

Reuses scripts/EXPLORATORY_input_shift_analyse.py WHOLESALE for every scoring primitive (frozen
parse with SHA check, truth map, score_gene_lists, baseline G, sign-flip permutation). It does NOT
redefine any metric. k1 (= PREREG III Arm T) and D (= PREREG III Arm D) are reused from the prior
720-generation outputs; M (= Arm M, log-mean k100) is carried only as a cross-check.

Run:
    .venv/bin/python -I scripts/EXPLORATORY_input_shift_law_analyse.py
"""
from __future__ import annotations
import importlib.util, json, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
_A = ROOT / "scripts/EXPLORATORY_input_shift_analyse.py"
_spec = importlib.util.spec_from_file_location("isa", _A)
isa = importlib.util.module_from_spec(_spec)
sys.modules["isa"] = isa  # so @dataclass in the loaded module can resolve its __module__
_spec.loader.exec_module(isa)

PRIOR_RAW = ROOT / "results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv"
NEW_RAW = ROOT / "results/EXPLORATORY_input_shift_law/raw/cellgemma_raw_outputs.csv"
TRUTH = ROOT / "results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
DRUGS = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"
OUT = ROOT / "results/EXPLORATORY_input_shift_law/analysis"

# Ladder points -> (source arm label in the raw CSVs, nominal k, depth)
LADDER = [("k1", "T", 1, 1543), ("k3", "k3", 3, 1543), ("k10", "k10", 10, 1543),
          ("k30", "k30", 30, 1543), ("k100", "d1543", 100, 1543)]
DEPTHS = [("d500", "d500", 500), ("d1543", "d1543", 1543), ("d5000", "d5000", 5000),
          ("d20000", "d20000", 20000)]
PRACTICAL_NEGLIGIBLE = 0.02   # PREREG III negligible threshold, reused in H1
GATE1_GAP = 0.05              # PREREG IV Gate 1
SEED_LADDER = 20261210        # fresh perm seeds (not colliding with PREREG III V/C1/C2)
SEED_BULK = 20261211


def per_drug_metric(rows: pd.DataFrame, truth_map, drugs_order, frozen_parse):
    """Return {drug: {M1,M2,M3,n_scored}} = mean metric over scorable gens of these rows per drug."""
    out = {}
    for drug in drugs_order:
        sub = rows[rows["tahoe_drug"].astype(str).str.strip() == drug]
        m = {"M1": [], "M2": [], "M3": []}
        n_sc = 0
        for r in sub.itertuples(index=False):
            up, dn, pos = isa.parse_with_positions(r.raw_text, frozen_parse=frozen_parse)
            sc = isa.score_gene_lists(up, dn, pos, truth_map[drug])
            if sc["scorable"]:
                n_sc += 1
                for k in ("M1", "M2", "M3"):
                    if np.isfinite(sc[k]):
                        m[k].append(sc[k])
        out[drug] = {k: (float(np.mean(v)) if v else float("nan")) for k, v in m.items()}
        out[drug]["n_scored"] = n_sc
    return out


def point_mean(per_drug: dict, drugs_order, metric="M1"):
    vals = np.array([per_drug[d][metric] for d in drugs_order], dtype=np.float64)
    return vals  # per-drug vector (len 24)


def main():
    frozen_parse = isa.load_frozen_parse(isa.SCORER_PATH)
    ctl = json.loads(isa.CONTROLS_PATH.read_text())["tahoe"]
    universe = [g.upper() for g in ctl["genes"]]
    delta_map = {k.upper(): float(v) for k, v in json.loads(isa.DELTA_PATH.read_text()).items()}
    truth_df = pd.read_parquet(TRUTH)
    truth_map = isa.build_drug_truth_map(truth_df, universe_set={g.upper() for g in universe})
    drugs = pd.read_csv(DRUGS).sort_values("tahoe_drug")["tahoe_drug"].astype(str).str.strip().tolist()
    assert len(drugs) == 24

    prior = pd.read_csv(PRIOR_RAW)
    new = pd.read_csv(NEW_RAW)

    # Collect per-drug M1/M2/M3 for every point we need.
    arm_src = {}   # point_label -> source df rows
    for label, arm, k, depth in LADDER:
        src = prior if arm in ("T", "M", "D") else new
        arm_src[label] = src[src["arm"].astype(str).str.strip() == arm]
    for label, arm, depth in DEPTHS:
        arm_src[label] = new[new["arm"].astype(str).str.strip() == arm]
    arm_src["D"] = prior[prior["arm"].astype(str).str.strip() == "D"]
    arm_src["M"] = prior[prior["arm"].astype(str).str.strip() == "M"]

    pd_metrics = {lbl: per_drug_metric(rows, truth_map, drugs, frozen_parse)
                  for lbl, rows in arm_src.items()}

    # ---- H1: aggregation ladder at depth 1543 ----
    ladder_labels = [l for l, _, _, _ in LADDER]
    ladder_k = {l: k for l, _, k, _ in LADDER}
    ladder_M1_vec = {l: point_mean(pd_metrics[l], drugs, "M1") for l in ladder_labels}
    ladder_M1 = {l: float(np.nanmean(ladder_M1_vec[l])) for l in ladder_labels}
    ladder_M2 = {l: float(np.nanmean(point_mean(pd_metrics[l], drugs, "M2"))) for l in ladder_labels}
    ladder_M3 = {l: float(np.nanmean(point_mean(pd_metrics[l], drugs, "M3"))) for l in ladder_labels}

    logk = np.array([math.log(ladder_k[l]) for l in ladder_labels])
    m1arr = np.array([ladder_M1[l] for l in ladder_labels])
    rho = stats.spearmanr(logk, m1arr).statistic
    drop_k1_k100 = ladder_M1["k1"] - ladder_M1["k100"]
    h1_supported = bool(np.isfinite(rho) and rho < 0 and ladder_M1["k100"] < ladder_M1["k1"] - PRACTICAL_NEGLIGIBLE)

    # per-drug degradation vectors for context perm tests (paired across drugs)
    deg_k1_k100 = point_mean(pd_metrics["k1"], drugs, "M1") - point_mean(pd_metrics["k100"], drugs, "M1")
    perm_ladder = isa.sign_flip_permutation_test(deg_k1_k100, seed=SEED_LADDER)

    # ---- bulk anchor D and k1->D gap (Gate 1) ----
    D_M1_vec = point_mean(pd_metrics["D"], drugs, "M1")
    D_M1 = float(np.nanmean(D_M1_vec))
    M_M1 = float(np.nanmean(point_mean(pd_metrics["M"], drugs, "M1")))
    deg_k1_D = point_mean(pd_metrics["k1"], drugs, "M1") - D_M1_vec
    gap_k1_D = ladder_M1["k1"] - D_M1
    perm_bulk = isa.sign_flip_permutation_test(deg_k1_D, seed=SEED_BULK)

    # ---- H2: depth sweep on the all-100 pool ----
    depth_M1 = {l: float(np.nanmean(point_mean(pd_metrics[l], drugs, "M1"))) for l, _, _ in DEPTHS}
    depth_vals = [depth_M1[l] for l, _, _ in DEPTHS]
    depth_ns = [d for _, _, d in DEPTHS]
    depth_rho = stats.spearmanr(np.log(depth_ns), np.array(depth_vals)).statistic

    # Decomposition of the single-cell -> bulk gap (frozen in PREREG IV):
    #   gap(k1 -> D) = [k1 -> k100@d1543] (aggregation, depth held) + [k100@d1543 -> D] (platform)
    agg_term = ladder_M1["k1"] - ladder_M1["k100"]
    platform_term = ladder_M1["k100"] - D_M1

    # ---- Gate 1 ----
    gate1_pass = bool(h1_supported and gap_k1_D > GATE1_GAP)

    # Baseline G floor (drug-agnostic), for reference
    u_g, d_g, pos_g = isa.build_baseline_g(delta_map, universe)
    g_vec = np.array([isa.score_gene_lists(u_g, d_g, pos_g, truth_map[d])["M1"] for d in drugs], dtype=np.float64)
    G_M1 = float(np.nanmean(g_vec))

    summary = {
        "label": "EXPLORATORY (PRE-REGISTRATION IV v2: notes/PREREG_INPUT_SHIFT_LAW.md)",
        "cell_line": "A549 (ACH-000681)",
        "metric": "M1 directional agreement vs measured Tahoe-100M 5uM DE (PREREG III, reused verbatim)",
        "baseline_G_M1_floor": G_M1,
        "n_scored_per_point": {l: {d: pd_metrics[l][d]["n_scored"] for d in drugs} for l in arm_src},
        "ladder": {
            "points": ladder_labels,
            "k": ladder_k,
            "M1": ladder_M1, "M2": ladder_M2, "M3": ladder_M3,
            "spearman_M1_vs_logk": float(rho),
            "drop_k1_minus_k100": drop_k1_k100,
            "negligible_threshold": PRACTICAL_NEGLIGIBLE,
            "perm_k1_minus_k100_paired": perm_ladder,
        },
        "H1_law_supported": h1_supported,
        "H1_rule": "Spearman(M1,log k)<0 AND M1(k100) < M1(k1) - 0.02",
        "bulk": {"D_M1": D_M1, "M_logmean_M1_crosscheck": M_M1,
                 "gap_k1_minus_D": gap_k1_D, "perm_k1_minus_D_paired": perm_bulk},
        "H2_depth": {
            "depth_M1": depth_M1, "depths": depth_ns,
            "spearman_M1_vs_logdepth": float(depth_rho),
            "decomposition_k1_to_D": {
                "total_gap": gap_k1_D,
                "aggregation_term_k1_to_k100@1543": agg_term,
                "platform_term_k100@1543_to_D": platform_term,
                "residual_check": gap_k1_D - (agg_term + platform_term),
            },
        },
        "GATE1_rule": "H1 supported AND (M1(k1) - M1(D)) > 0.05",
        "GATE1_pass": gate1_pass,
        "input_sha256": {
            "prior_raw": isa.sha256_file(PRIOR_RAW),
            "new_raw": isa.sha256_file(NEW_RAW),
            "truth": isa.sha256_file(TRUTH),
        },
    }

    OUT.mkdir(parents=True, exist_ok=True)
    # tidy per-point per-drug table
    rows_out = []
    for lbl in arm_src:
        for d in drugs:
            rr = pd_metrics[lbl][d]
            rows_out.append({"point": lbl, "tahoe_drug": d, "M1": rr["M1"], "M2": rr["M2"],
                             "M3": rr["M3"], "n_scored": rr["n_scored"]})
    pd.DataFrame(rows_out).to_csv(OUT / "EXPLORATORY_law_per_drug_metrics.csv", index=False)
    (OUT / "EXPLORATORY_law_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    summary["output_sha256"] = {
        "EXPLORATORY_law_summary.json": isa.sha256_file(OUT / "EXPLORATORY_law_summary.json"),
        "EXPLORATORY_law_per_drug_metrics.csv": isa.sha256_file(OUT / "EXPLORATORY_law_per_drug_metrics.csv"),
    }
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
