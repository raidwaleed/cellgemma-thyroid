#!/usr/bin/env python3
"""EXPLORATORY held-out MIX-Seq GPU runner (notes/PREREG_HELDOUT_MIXSEQ.md).

Thin override of runpod/EXPLORATORY_run_input_shift_runpod.py (same model load, batched generate, seed derivation,
decoder settings, CSV schema, resume, OOM halving).  Overrides ONLY the grid loader:
  * profiles: run_inputs/mixseq_profiles.json (66 all-cell MIX-Seq expt-3 DMSO profiles, one per line)
  * drugs:    run_inputs/drugs_mixseq2.csv (trametinib + dabrafenib, name/SMILES copied from drugs_24.csv)
  * slots:    arm "mx_tram" = Trametinib x every profile with usable["mx_tram"] x reps 0..2   (66 x 3 = 198)
              arm "mx_dab"  = Dabrafenib  x every profile with usable["mx_dab"]  x reps 0..1   (65 x 2 = 130)
              total 328 generations
  * concentration: 0.5 uM for every slot, passed per slot (base default 5.0 is overridden and asserted)
  * slot_key = f"20261206|{arm}|{profile_idx}|{gdsc_drug_id}|{rep}"; slot_seed = crc32(slot_key) & 0x7FFFFFFF (base functions)
A preflight builds the real prompt of the first slot of each arm with the frozen build_prompt()/wrap_turn() and
asserts it contains the drug name, SMILES and "Concentration: 0.5 uM"; it prints the non-gene lines of the prompt.

Pod command (work dir /root/st holds cellgemma_core.py and run_bundle.zip):
    python3 -u runpod/EXPLORATORY_run_heldout_mixseq_runpod.py --work /root/st --inputs /root/st/inputs \
        --weights /root/weights --out-dir /root/out --run-id heldout_mixseq_runpod
Dry run without GPU/weights:   CG_FAKE=1 python3 -I runpod/EXPLORATORY_run_heldout_mixseq_runpod.py ...
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
_PRIOR = ROOT / "runpod/EXPLORATORY_run_input_shift_runpod.py"
_spec = importlib.util.spec_from_file_location("isr_prior", _PRIOR)
isr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(isr)

PROMPT_CONC_UM = 0.5
# arm label -> (tahoe_drug as in drugs_24.csv, number of generation reps)
ARMS = {"mx_tram": ("Trametinib (DMSO_TF solvate)", 3), "mx_dab": ("Dabrafenib", 2)}
EXPECTED_SLOTS = {"mx_tram": 66 * 3, "mx_dab": 65 * 2}


def heldout_load_grid(inputs_dir: Path) -> list[dict]:
    inputs_dir = Path(inputs_dir)
    drugs_path = inputs_dir / "drugs_mixseq2.csv"
    prof_path = inputs_dir / "mixseq_profiles.json"
    for p in (drugs_path, prof_path):
        if not p.exists():
            raise FileNotFoundError(f"Missing required input file {p}")
    with open(drugs_path, newline="", encoding="utf-8") as fh:
        drugs = {r["tahoe_drug"].strip(): r for r in csv.DictReader(fh)}
    profiles = json.loads(prof_path.read_text(encoding="utf-8"))
    assert [p["profile_idx"] for p in profiles] == list(range(len(profiles)))
    slots: list[dict] = []
    for arm, (tdrug, n_reps) in ARMS.items():
        dr = drugs[tdrug]
        did = int(dr["gdsc_drug_id"])
        for prof in profiles:
            if not prof["usable"][arm]:
                continue
            pidx = int(prof["profile_idx"])
            for rep in range(n_reps):
                slots.append({
                    "arm": arm,
                    "profile_idx": pidx,
                    "cell_id": str(prof["cell_id"]),
                    "model_id": str(prof["model_id"]),
                    "cell_line": str(prof["cell_line"]),
                    "tahoe_drug": dr["tahoe_drug"].strip(),
                    "gdsc_drug_id": did,
                    "panel_drug_name": dr["panel_drug_name"].strip(),
                    "smiles": dr["smiles"].strip(),
                    "conc_uM": PROMPT_CONC_UM,
                    "rep": rep,
                    "slot_key": isr.slot_key(arm, pidx, did, rep),
                    "slot_seed": isr.slot_seed_for(arm, pidx, did, rep),
                    "source": prof["source"],
                    "mean_global": prof["mean_global"],
                })
    for arm, n in EXPECTED_SLOTS.items():
        got = sum(1 for s in slots if s["arm"] == arm)
        assert got == n, f"arm {arm}: expected {n} slots, got {got}"
    assert len(slots) == sum(EXPECTED_SLOTS.values()) == 328
    assert len({s["slot_key"] for s in slots}) == len(slots), "duplicate slot keys"
    assert len({(s["arm"], s["profile_idx"], s["tahoe_drug"], s["rep"]) for s in slots}) == len(slots)
    assert all(s["conc_uM"] == 0.5 for s in slots)
    return slots


def preflight(work: Path, inputs: Path) -> None:
    """Build the actual prompt of the first slot of each arm with the frozen builder and assert its content."""
    modal_dir = str(ROOT / "modal")
    for p in (str(work), modal_dir):
        if p not in sys.path:
            sys.path.insert(0, p)
    import cellgemma_core as C  # noqa: E402
    bundle_zip = Path(work) / "run_bundle.zip"
    if not bundle_zip.exists():
        bundle_zip = ROOT / "run_bundle.zip"
    slots = heldout_load_grid(inputs)
    with tempfile.TemporaryDirectory(prefix="cg_hm_pre_") as tmp:
        rc = C.import_frozen(C.verify_bundle(bundle_zip, tmp))
        for arm in ARMS:
            s = next(x for x in slots if x["arm"] == arm)
            prompt = rc.build_prompt(s["panel_drug_name"], s["smiles"], s["conc_uM"], s["source"], s["mean_global"])
            assert "Concentration: 0.5 uM\n" in prompt, "prompt does not carry 0.5 uM"
            assert "Concentration: 5 uM" not in prompt
            assert f"Drug SMILES: {s['smiles']}\n" in prompt and f"Drug name: {s['panel_drug_name']}\n" in prompt
            assert f"Source: {' '.join(s['source'])}\n" in prompt
            head = prompt.split("Source:")[0]
            print(f"[preflight] arm={arm} line={s['cell_line']} ({s['model_id']}) slot_seed={s['slot_seed']} prompt chars={len(prompt)}\n"
                  f"{head}Source: {' '.join(s['source'][:6])} ... ({len(s['source'])} genes)", flush=True)


# Override the grid loader and the slot-count expectation on the reused module (as the law runner does).
isr.load_grid = heldout_load_grid
isr.EXPECTED_TOTAL_SLOTS = None
isr.CONC_UM = PROMPT_CONC_UM  # base constant; the per-slot value above is what reaches build_prompt and the CSV


def _arg(name: str, default=None):
    a = sys.argv
    return a[a.index(name) + 1] if name in a else default


def main() -> None:
    if "--run-id" not in sys.argv:
        sys.argv += ["--run-id", "heldout_mixseq_runpod"]
    assert isr.CONC_UM == 0.5
    preflight(Path(_arg("--work", "/root/st")), Path(_arg("--inputs")))
    isr.main()


if __name__ == "__main__":
    main()
