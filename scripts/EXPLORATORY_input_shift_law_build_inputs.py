#!/usr/bin/env python3
"""PREREG IV v2 (notes/PREREG_INPUT_SHIFT_LAW.md): build the aggregation-ladder + depth-sweep input
profiles for the A549 input-shift *law* run. $0, CPU only.

Reuses the exact asset loader + topk ranking from EXPLORATORY_input_shift_build_inputs.py so the new
cell-sentences are built identically to Arms T/M/D. Emits ONLY the new points (k1 and DepMap-bulk D are
reused from the prior PREREG III run at analysis time):
  ladder:  k3, k10, k30, d1543(=k100 all-100 pool @1543)
  depth :  d500, d5000, d20000   (all-100 pool subsampled down)
Each point has 5 reps. Depth is emulated by seeded multinomial subsampling of pooled counts (the rank-ordered
cell sentence is invariant to count rescaling, so subsampling — not renormalising — is what changes it).

Run:  python3 -I scripts/EXPLORATORY_input_shift_law_build_inputs.py
"""
from __future__ import annotations
import hashlib, json, sys, zlib
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from EXPLORATORY_input_shift_build_inputs import load_tahoe_assets, topk  # identical helpers

OUT = ROOT / "results/EXPLORATORY_input_shift_law/inputs"
COMMON_DEPTH = 1543
LADDER_KS = [3, 10, 30]           # k1 reused (Arm T); k100 == d1543 below
DEPTHS = [500, 1543, 5000, 20000] # on the all-100 pool; 1543 doubles as k100 ladder point
N_REPS = 5
BASE = 20261206


def crc(s: str) -> int:
    return zlib.crc32(s.encode("utf-8")) & 0x7FFFFFFF


def subsample(pool_counts: np.ndarray, depth: int, seed: int) -> np.ndarray:
    """One seeded multinomial draw of `depth` counts from the pooled abundance; returns log1p counts."""
    p = pool_counts / pool_counts.sum()
    draw = np.random.default_rng(seed).multinomial(int(depth), p).astype(np.float64)
    return np.log1p(draw)


def make_profile(pidx: int, point: str, k: int, depth: int, rep: int,
                 subset: list[int], ctrl_log: np.ndarray, universe, dvec) -> dict:
    src = topk(ctrl_log, universe, 1000)
    base = np.maximum(0.0, ctrl_log + dvec)
    mg = topk(base, universe, 1000)
    counts = np.expm1(ctrl_log)
    return {
        "arm": point, "point": point, "profile_idx": pidx, "k": k, "depth": depth, "rep": rep,
        "subset_cell_idx": subset, "cell_id": f"{point}|rep{rep}",
        "model_id": "ACH-000681", "cell_line": "A549",
        "source": src, "mean_global": mg,
        "stats": {"n_expressed_gt0": int((counts > 0).sum()),
                  "n_source": len(src), "depth_realized": float(counts.sum())},
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ctl, universe, dvec, asset_hashes = load_tahoe_assets()
    cells_log = np.array([c["expression"] for c in ctl["cells"]], dtype=np.float64)  # (100, G) log1p@1543
    assert cells_log.shape[0] == 100
    counts_all = np.expm1(cells_log)  # (100, G) counts

    profiles = []
    pidx = 0
    # Aggregation ladder k3/k10/k30: distinct subset per rep, pool, subsample to COMMON_DEPTH
    for k in LADDER_KS:
        for rep in range(N_REPS):
            subset = sorted(np.random.default_rng(crc(f"{BASE}|ladder|{k}|{rep}")).choice(100, k, replace=False).tolist())
            pool = counts_all[subset].sum(axis=0)
            ctrl_log = subsample(pool, COMMON_DEPTH, crc(f"{BASE}|sub|k{k}|{rep}"))
            profiles.append(make_profile(pidx, f"k{k}", k, COMMON_DEPTH, rep, subset, ctrl_log, universe, dvec))
            pidx += 1
    # Depth sweep on all-100 pool (d1543 also serves as ladder point k100)
    pool100 = counts_all.sum(axis=0)
    for depth in DEPTHS:
        for rep in range(N_REPS):
            ctrl_log = subsample(pool100, depth, crc(f"{BASE}|sub|d{depth}|{rep}"))
            point = "d%d" % depth
            profiles.append(make_profile(pidx, point, 100, depth, rep, list(range(100)), ctrl_log, universe, dvec))
            pidx += 1

    out_path = OUT / "law_profiles.json"
    out_path.write_text(json.dumps(profiles, indent=1), encoding="utf-8")
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    manifest = {
        "prereg": "notes/PREREG_INPUT_SHIFT_LAW.md (v2)",
        "asset_hashes": asset_hashes,
        "n_profiles": len(profiles), "n_reps": N_REPS,
        "ladder_ks": LADDER_KS, "depths": DEPTHS, "common_depth": COMMON_DEPTH,
        "reused_from_prereg3": {"k1": "arm_T (10 cells x1)", "D": "arm_D (bulk)"},
        "law_profiles_json_sha256": sha,
    }
    (OUT / "law_inputs_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # Sanity: dropout should rise with k (at fixed depth) and fall with lower depth
    import collections
    byk = collections.defaultdict(list); byd = collections.defaultdict(list)
    for p in profiles:
        if p["depth"] == COMMON_DEPTH and p["point"].startswith("k"):
            byk[p["k"]].append(p["stats"]["n_expressed_gt0"])
        if p["point"].startswith("d"):
            byd[p["depth"]].append(p["stats"]["n_expressed_gt0"])
    print(f"wrote {len(profiles)} profiles -> {out_path}  sha={sha[:12]}")
    print("expressed genes by k @1543:", {k: round(np.mean(v),0) for k,v in sorted(byk.items())})
    print("expressed genes by depth (all-100 pool):", {d: round(np.mean(v),0) for d,v in sorted(byd.items())})


if __name__ == "__main__":
    main()
