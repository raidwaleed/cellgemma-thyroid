#!/usr/bin/env python3
"""PREREG IV Addendum B (notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_B.md): HT-29 inputs h_k1/h_u100/h_d500.
$0, CPU only. Also writes the merged run file (Addendum A + B profiles) used for the single GPU run.
Run: python3 -I scripts/EXPLORATORY_input_shift_law_addendumB_build_inputs.py
"""
from __future__ import annotations
import hashlib, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from EXPLORATORY_input_shift_build_inputs import load_tahoe_assets  # noqa: E402
from EXPLORATORY_input_shift_law_build_inputs import crc, make_profile, subsample, BASE, N_REPS  # noqa: E402

CTL = ROOT / "data/cellgemma_assets/controls_HT-29.json"
CTL_SHA = "ef0207da90627341bd5f244dd33177bed26f70376f124faadd05c911cda4f830"
OUT = ROOT / "results/EXPLORATORY_input_shift_law/line2/inputs"
A_PROF = ROOT / "results/EXPLORATORY_input_shift_law/addendumA/inputs/law_profiles.json"
RUN = ROOT / "results/EXPLORATORY_input_shift_law/run2_inputs"


def main() -> None:
    assert hashlib.sha256(CTL.read_bytes()).hexdigest() == CTL_SHA
    _, universe, dvec, asset_hashes = load_tahoe_assets()
    h = json.loads(CTL.read_text())["tahoe"]
    assert [g.upper() for g in h["genes"]] == [g.upper() for g in universe], "gene order mismatch"
    cells_log = np.array([c["expression"] for c in h["cells"]], dtype=np.float64)
    assert cells_log.shape[0] == 100
    counts = np.expm1(cells_log)

    def fix(p, cell_id=None):
        p["model_id"], p["cell_line"] = "ACH-000552", "HT-29"
        if cell_id:
            p["cell_id"] = cell_id
        return p

    profiles, pidx = [], 200
    for i in range(10):
        profiles.append(fix(make_profile(pidx, "h_k1", 1, 1543, 0, [i], cells_log[i], universe, dvec), h["cells"][i]["cell_id"]))
        pidx += 1
    pool = counts.sum(axis=0)
    for rep in range(N_REPS):
        profiles.append(fix(make_profile(pidx, "h_u100", 100, int(round(pool.sum())), rep, list(range(100)), np.log1p(pool), universe, dvec)))
    pidx += 1
    for rep in range(N_REPS):
        cl = subsample(pool, 500, crc(f"{BASE}|sub|h_d500|{rep}"))
        profiles.append(fix(make_profile(pidx, "h_d500", 100, 500, rep, list(range(100)), cl, universe, dvec)))
        pidx += 1

    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "law_profiles.json"
    out.write_text(json.dumps(profiles, indent=1), encoding="utf-8")
    sha = hashlib.sha256(out.read_bytes()).hexdigest()
    merged = json.loads(A_PROF.read_text()) + profiles
    keys = [(p["point"], p["profile_idx"], p["rep"]) for p in merged]
    assert len(set(keys)) == len(keys), "duplicate (point, profile_idx, rep)"
    RUN.mkdir(parents=True, exist_ok=True)
    (RUN / "law_profiles.json").write_text(json.dumps(merged), encoding="utf-8")
    msha = hashlib.sha256((RUN / "law_profiles.json").read_bytes()).hexdigest()
    (OUT / "law_inputs_manifest.json").write_text(json.dumps({
        "prereg": "notes/PREREG_INPUT_SHIFT_LAW_ADDENDUM_B.md", "controls_sha256": CTL_SHA,
        "asset_hashes": asset_hashes, "n_profiles": len(profiles),
        "law_profiles_json_sha256": sha, "merged_run_profiles_sha256": msha,
        "merged_n_profiles": len(merged)}, indent=2), encoding="utf-8")
    print("HT-29 profiles", len(profiles), sha, "| merged", len(merged), msha)
    for pt in ("h_k1", "h_u100", "h_d500"):
        s = [p["stats"] for p in profiles if p["point"] == pt]
        print(pt, "n", len(s), "expressed", round(np.mean([x["n_expressed_gt0"] for x in s])), "n_source", s[0]["n_source"])


if __name__ == "__main__":
    main()
