#!/usr/bin/env python3
"""EXPLORATORY (Round 2 of the thyroid reality check; model outputs only: no measured data, no GPU, no cost).

Question: gate G-gen (protocol 7.5) compares two summaries of the 39 NEW generations with the existing outputs of the same lines:
the mean number of called genes per generation, and the share of generations that stop at the 1,024-token cap, each allowed to
differ by at most 25% (relative). How often would those two comparisons fire by chance alone, if the new runs were simply 39 more
draws from the same model and settings as the existing outputs?

Method: the 13-condition plan of `data/EXPLORATORY_thyroid_round2/new_run_conditions.tsv` is mimicked from the EXISTING outputs. The 3
bridging conditions use their own drug's three existing generations; each of the 10 other conditions uses a randomly chosen panel
drug of the same line (never DMSO, never a bridging drug), also with its three existing generations. Both summaries are computed over
the 39 generations and compared with the reference (all existing non-DMSO generations of the lines in the plan), exactly as the
gate does. Repeated N_DRAWS times with a fixed seed.

Run:  python3 -I scripts/EXPLORATORY_thyroid_round2_ggen_noise_check.py     (about 10 seconds)
Output: results/EXPLORATORY_thyroid_round2/ggen_noise_check.json and the same numbers on screen.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
RAW_OUTPUTS = ["results/tierA_runpod/cellgemma_raw_outputs.csv", "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"]
CONDITIONS = REPO / "data" / "EXPLORATORY_thyroid_round2" / "new_run_conditions.tsv"
OUT = REPO / "results" / "EXPLORATORY_thyroid_round2" / "ggen_noise_check.json"
TOL = 0.25           # the gate's tolerance (protocol 7.5); the main script has the same constant
N_DRAWS = 20000
SEED = 20261222


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(n_draws: int = N_DRAWS, seed: int = SEED) -> dict:
    cond = pd.read_csv(CONDITIONS, sep="\t")
    old = pd.concat([pd.read_csv(REPO / p, usecols=["cell_line", "drug_name", "n_up", "n_down", "finished_eos"]) for p in RAW_OUTPUTS],
                    ignore_index=True)
    old = old[old.cell_line.isin(set(cond.line)) & (old.drug_name != "DMSO")].copy()
    old["called"] = old.n_up + old.n_down
    old["cap"] = (old.finished_eos == 0).astype(int)
    ref_called, ref_cap = float(old.called.mean()), float(old.cap.mean())

    g = old.groupby(["cell_line", "drug_name"]).agg(n=("called", "size"), called=("called", "sum"), cap=("cap", "sum")).reset_index()
    assert (g.n == 3).all(), "every panel drug must have exactly 3 existing generations in each line"
    bridging = cond[cond.role == "bridging"]
    fixed = g.merge(bridging.rename(columns={"line": "cell_line", "drug": "drug_name"})[["cell_line", "drug_name"]], on=["cell_line", "drug_name"])
    assert len(fixed) == len(bridging) == 3
    fixed_called, fixed_cap = int(fixed.called.sum()), int(fixed.cap.sum())
    n_random = cond[cond.role != "bridging"].groupby("line").size().to_dict()
    pools = {}
    for line, k in n_random.items():
        pool = g[(g.cell_line == line) & ~g.drug_name.isin(set(bridging.drug))]
        pools[line] = (pool.called.to_numpy(), pool.cap.to_numpy(), int(k))
    n_gen = 3 * len(cond)
    # the plan has a different number of conditions per line, the reference weights the three lines by their generations: the
    # expected value of each summary under the plan's line mix, if every condition behaved like its line's average
    per_line = old.groupby("cell_line").agg(called=("called", "mean"), cap=("cap", "mean"))
    mix = cond.groupby("line").size()
    mix_called = float(sum(k * per_line.loc[l, "called"] for l, k in mix.items()) / len(cond))
    mix_cap = float(sum(k * per_line.loc[l, "cap"] for l, k in mix.items()) / len(cond))
    rng = np.random.default_rng(seed)
    dev_called, dev_cap = np.empty(n_draws), np.empty(n_draws)
    for i in range(n_draws):
        c, p = fixed_called, fixed_cap
        for called, cap, k in pools.values():
            idx = rng.choice(len(called), size=k, replace=False)
            c += int(called[idx].sum())
            p += int(cap[idx].sum())
        dev_called[i] = (c / n_gen - ref_called) / ref_called
        dev_cap[i] = (p / n_gen - ref_cap) / ref_cap
    f_called, f_cap = np.abs(dev_called) > TOL, np.abs(dev_cap) > TOL
    q = lambda a: [float(np.quantile(a, 0.025)), float(np.quantile(a, 0.975))]
    return dict(
        n_draws=int(n_draws), seed=int(seed), tolerance=TOL, n_generations_per_draw=int(n_gen),
        conditions_per_line={k: int(v) for k, v in cond.groupby("line").size().items()},
        reference=dict(n_generations=int(len(old)), mean_called_genes=ref_called, token_cap_share=ref_cap,
                       per_line={l: dict(mean_called_genes=float(d.called.mean()), token_cap_share=float(d.cap.mean()), n=int(len(d)))
                                 for l, d in old.groupby("cell_line")}),
        false_alarm_rate=dict(called_genes=float(f_called.mean()), token_cap_share=float(f_cap.mean()), either=float((f_called | f_cap).mean())),
        n_false_alarms=dict(called_genes=int(f_called.sum()), token_cap_share=int(f_cap.sum()), either=int((f_called | f_cap).sum())),
        relative_deviation_95pct_range=dict(called_genes=q(dev_called), token_cap_share=q(dev_cap)),
        largest_absolute_relative_deviation=dict(called_genes=float(np.abs(dev_called).max()), token_cap_share=float(np.abs(dev_cap).max())),
        expected_deviation_from_line_mix=dict(called_genes=mix_called / ref_called - 1, token_cap_share=mix_cap / ref_cap - 1),
        raw_output_sha256={p: sha256_file(REPO / p) for p in RAW_OUTPUTS})


def main() -> int:
    res = run()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2) + "\n")
    r, fa, dv = res["reference"], res["n_false_alarms"], res["relative_deviation_95pct_range"]
    print("EXPLORATORY G-gen noise check (model outputs only)")
    print("reference: %d existing generations in %s | mean called genes %.1f | token-cap share %.3f"
          % (r["n_generations"], sorted(res["conditions_per_line"]), r["mean_called_genes"], r["token_cap_share"]))
    for l, d in sorted(r["per_line"].items()):
        print("   %-7s called %.1f | cap share %.3f | n=%d" % (l, d["mean_called_genes"], d["token_cap_share"], d["n"]))
    print("%d draws of %d generations (bridging fixed, other conditions random panel drugs of the same line)" % (res["n_draws"], res["n_generations_per_draw"]))
    print("relative deviation, central 95%%: called genes [%.3f, %.3f] | token-cap share [%.3f, %.3f]  (gate tolerance +-%.2f)"
          % (dv["called_genes"][0], dv["called_genes"][1], dv["token_cap_share"][0], dv["token_cap_share"][1], res["tolerance"]))
    lg, mx = res["largest_absolute_relative_deviation"], res["expected_deviation_from_line_mix"]
    print("largest absolute deviation in any draw: called genes %.3f | token-cap share %.3f" % (lg["called_genes"], lg["token_cap_share"]))
    print("shift expected from the plan's line mix alone: called genes %+.3f | token-cap share %+.3f" % (mx["called_genes"], mx["token_cap_share"]))
    print("false alarms: called genes %d | token cap %d | either %d  of %d" % (fa["called_genes"], fa["token_cap_share"], fa["either"], res["n_draws"]))
    print("written:", OUT.relative_to(REPO))
    return 0


if __name__ == "__main__":
    sys.exit(main())
