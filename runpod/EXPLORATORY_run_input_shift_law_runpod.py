#!/usr/bin/env python3
"""PREREG IV v2 (notes/PREREG_INPUT_SHIFT_LAW.md) GPU runner — the aggregation-ladder + depth-sweep A549 run.

Reuses the PREREG III runner (runpod/EXPLORATORY_run_input_shift_runpod.py) WHOLESALE — identical model
load, batched generate, seed derivation, ExpressionDecoder, CSV resume, OOM halving — and overrides ONLY
the grid loader to read law_profiles.json (35 profiles x 24 drugs = 840 slots). k1 (Arm T) and DepMap-bulk
D are reused from the PREREG III outputs at analysis time, not regenerated here.

Run on the pod (or CG_FAKE=1 locally for a no-GPU dry run):
    python3 -I runpod/EXPLORATORY_run_input_shift_law_runpod.py \
        --work /root/st --inputs <law inputs dir> --weights /root/weights \
        --out-dir <out dir> --run-id input_shift_law_runpod
"""
from __future__ import annotations
import csv, importlib.util, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
_PRIOR = ROOT / "runpod/EXPLORATORY_run_input_shift_runpod.py"
_spec = importlib.util.spec_from_file_location("isr_prior", _PRIOR)
isr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(isr)


def law_load_grid(inputs_dir: Path) -> list[dict]:
    inputs_dir = Path(inputs_dir)
    drugs_path = inputs_dir / "drugs_24.csv"
    prof_path = inputs_dir / "law_profiles.json"
    for p in (drugs_path, prof_path):
        if not p.exists():
            raise FileNotFoundError(f"Missing required input file {p}")
    with open(drugs_path, newline="", encoding="utf-8") as fh:
        drugs = sorted(list(csv.DictReader(fh)), key=lambda r: r["tahoe_drug"].strip())
    assert len(drugs) == 24, f"Expected 24 drugs, got {len(drugs)}"
    profiles = json.loads(prof_path.read_text(encoding="utf-8"))
    slots: list[dict] = []
    for dr in drugs:
        for prof in profiles:
            point = str(prof["point"])
            pidx = int(prof["profile_idx"])
            rep = int(prof["rep"])
            did = int(dr["gdsc_drug_id"])
            sk = isr.slot_key(point, pidx, did, rep)
            slots.append({
                "arm": point,
                "profile_idx": pidx,
                "cell_id": str(prof.get("cell_id", "")),
                "model_id": str(prof["model_id"]),
                "cell_line": str(prof["cell_line"]),
                "tahoe_drug": dr["tahoe_drug"].strip(),
                "gdsc_drug_id": did,
                "panel_drug_name": dr["panel_drug_name"].strip(),
                "smiles": dr["smiles"].strip(),
                "conc_uM": isr.CONC_UM,
                "rep": rep,
                "slot_key": sk,
                "slot_seed": isr.slot_seed_for(point, pidx, did, rep),
                "source": prof["source"],
                "mean_global": prof["mean_global"],
            })
    expected = len(profiles) * 24
    assert len(slots) == expected, f"Expected {expected} slots, got {len(slots)}"
    return slots


# Override the grid loader and the slot-count expectation on the reused module.
isr.load_grid = law_load_grid
isr.EXPECTED_TOTAL_SLOTS = None  # law_load_grid enforces its own count


def main() -> None:
    if not any(a == "--run-id" for a in sys.argv):
        sys.argv += ["--run-id", "input_shift_law_runpod"]
    isr.main()


if __name__ == "__main__":
    main()
