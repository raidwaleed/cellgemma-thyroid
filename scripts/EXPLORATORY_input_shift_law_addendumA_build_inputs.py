#!/usr/bin/env python3
"""PREREG IV Addendum A (notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md): unsubsampled aggregation ladder
inputs (u3/u10/u30/u100) for A549. $0, CPU only. Same cell subsets as the v2 k3/k10/k30 points.
Run: python3 -I scripts/EXPLORATORY_input_shift_law_addendumA_build_inputs.py
"""
from __future__ import annotations
import hashlib, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from EXPLORATORY_input_shift_build_inputs import load_tahoe_assets  # noqa: E402
from EXPLORATORY_input_shift_law_build_inputs import crc, make_profile, BASE, N_REPS  # noqa: E402

OUT = ROOT / "results/EXPLORATORY_input_shift_law/addendumA/inputs"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ctl, universe, dvec, asset_hashes = load_tahoe_assets()
    counts_all = np.expm1(np.array([c["expression"] for c in ctl["cells"]], dtype=np.float64))
    assert counts_all.shape[0] == 100
    profiles, pidx = [], 100
    for k in (3, 10, 30):
        for rep in range(N_REPS):
            subset = sorted(np.random.default_rng(crc(f"{BASE}|ladder|{k}|{rep}")).choice(100, k, replace=False).tolist())
            pool = counts_all[subset].sum(axis=0)
            profiles.append(make_profile(pidx, f"u{k}", k, int(round(pool.sum())), rep, subset, np.log1p(pool), universe, dvec))
            pidx += 1
    pool100 = counts_all.sum(axis=0)
    for rep in range(N_REPS):
        profiles.append(make_profile(pidx, "u100", 100, int(round(pool100.sum())), rep, list(range(100)), np.log1p(pool100), universe, dvec))
    out = OUT / "law_profiles.json"
    out.write_text(json.dumps(profiles, indent=1), encoding="utf-8")
    sha = hashlib.sha256(out.read_bytes()).hexdigest()
    (OUT / "law_inputs_manifest.json").write_text(json.dumps({
        "prereg": "notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_A.md", "asset_hashes": asset_hashes,
        "n_profiles": len(profiles), "points": ["u3", "u10", "u30", "u100"],
        "law_profiles_json_sha256": sha}, indent=2), encoding="utf-8")
    import collections
    by = collections.defaultdict(list)
    for p in profiles:
        by[p["point"]].append((p["stats"]["n_expressed_gt0"], p["stats"]["depth_realized"]))
    print(f"wrote {len(profiles)} profiles sha={sha}")
    for k, v in by.items():
        print(k, "expressed", round(np.mean([a for a, _ in v])), "depth", round(np.mean([b for _, b in v])))


if __name__ == "__main__":
    main()
