#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2 DRAFT: development check on ROUND 1 data (already scored and reported).

Purpose: Round 1 (locked verdict NOT SUPPORTED) showed that a "generic" prediction can match a measured response:
for CAL-62 x niraparib the all-drug mean prediction ranked 1st and niraparib's own prediction (rank 3) matched all three
measured responses best. Before locking Round 2, this script asks, on the ROUND 1 measured data ONLY, whether
subtracting the line's all-drug mean prediction ("template adjustment") removes that generic match.

Round 1 data are a development set here: they are already seen and reported. NO Round 2 measured data are used or
opened. The Round 1 locked script is imported read-only (never edited). Needs the cached Round 1 matrices in
.cache/thyroid_reality_check/ (not committed).   Run from the repo root:
    python3 -I scripts/EXPLORATORY_thyroid_round2_dev_on_round1.py
"""
import importlib.util, json, math, time
from pathlib import Path
import numpy as np, pandas as pd

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("r1", REPO / "scripts/EXPLORATORY_thyroid_reality_check.py")
r1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r1)

CACHE = REPO / ".cache" / "thyroid_reality_check"
STUDY_DRUGS = ["Dabrafenib", "Niraparib", "PLX-4720"]           # the drugs Round 1 compared in its confusion matrix (S8)


def main():
    t0 = time.time()
    hg = r1.Hgnc()
    pred = r1.build_predictions(hg)
    N = len(pred["drugs"])
    out, resp = {}, {}
    for pid in ("P1", "P2", "S-b"):
        cfg = r1.PAIRS[pid]
        canon = pd.read_csv(CACHE / f"canon_{pid}.tsv.gz", sep="\t", index_col=0)
        m = cfg["m"]
        C = [f"C{i}" for i in range(1, m + 1)]
        T = [f"T{i}" for i in range(1, m + 1)]
        genes = [g for g in canon.index if g in pred["vidx"]]
        Y = canon.loc[genes, C + T]
        mean = Y.mean(axis=1).to_numpy()
        order = sorted(range(len(genes)), key=lambda i: (-mean[i], genes[i]))
        n_keep = int(r1.KEEP_FRAC * len(genes) + 0.5)
        U = sorted(genes[i] for i in order[:n_keep])
        Yu = Y.loc[U].to_numpy(float)
        mt = r1.moderated_t(Yu, list(range(m, 2 * m)), list(range(m)))
        zr = r1.rank_vec_unit(mt["z"])
        P = pred["P"][cfg["line"]]
        cols = [pred["vidx"][g] for g in U]
        PU = P[:, cols].astype(np.float64)
        tmpl = PU.mean(axis=0)
        variants = {"raw": PU, "template_adjusted": PU - tmpl[None, :]}
        di = pred["didx"][cfg["drug"]]
        res = {}
        for name, M in variants.items():
            rho = r1.rank_rows_unit(M) @ zr
            res[name] = dict(
                rank_true_drug=int(r1.rank_pessimistic(rho, di)), rho_true=round(float(rho[di]), 3),
                median_rho_all_drugs=round(float(np.median(rho)), 3), top8_rho=[round(float(x), 3) for x in np.sort(rho)[::-1][:8]],
                study_drug_ranks={d: int(r1.rank_pessimistic(rho, pred["didx"][d])) for d in STUDY_DRUGS},
                top5_drugs=[pred["drugs"][i] for i in np.argsort(-rho)[:5]])
            if name == "raw":
                tv = r1.rank_rows_unit(tmpl[None, :]) @ zr
                res[name]["all_drug_template_position_among_drugs"] = int(1 + (rho > float(tv[0])).sum())
        out[pid] = dict(line=cfg["line"], drug=cfg["drug"], n_U=len(U), **res)
        resp[pid] = res
    # reproduce the locked Round 1 ranks as a check on this script's plumbing (130, 3, 143)
    out["_check_raw_matches_round1_locked_ranks"] = {pid: out[pid]["raw"]["rank_true_drug"] for pid in ("P1", "P2", "S-b")}
    out["_n_candidates"] = N
    out["_seconds"] = round(time.time() - t0, 1)
    p = REPO / "results/EXPLORATORY_thyroid_round2/dev_on_round1.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2))
    print("raw ranks (must equal Round 1 locked: P1 130, P2 3, S-b 143):", out["_check_raw_matches_round1_locked_ranks"])
    for pid in ("P1", "P2", "S-b"):
        o = out[pid]
        print(f"\n{pid} {o['line']} x {o['drug']}  (|U|={o['n_U']})")
        for name in ("raw", "template_adjusted"):
            x = o[name]
            print(f"  {name:18s} true-drug rank {x['rank_true_drug']:3d} rho {x['rho_true']:+.3f} | median rho over drugs {x['median_rho_all_drugs']:+.3f} | top8 rho {x['top8_rho'][0]:+.3f}..{x['top8_rho'][-1]:+.3f}"
                  f" | study-drug ranks {x['study_drug_ranks']} | top5 {x['top5_drugs']}"
                  + (f" | template position {x['all_drug_template_position_among_drugs']}" if 'all_drug_template_position_among_drugs' in x else ""))
    print("\nwrote", p, "in", out["_seconds"], "s")


if __name__ == "__main__":
    main()
