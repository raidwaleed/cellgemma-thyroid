#!/usr/bin/env python3
"""EXPLORATORY follow-up GPU runner (notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md, PRE-REGISTRATION VI).

Thin override of runpod/EXPLORATORY_run_input_shift_runpod.py (same model load, batched generate, per-call seed derivation,
decoder settings, CSV schema, resume, OOM halving). Overrides ONLY the grid loader, the seed namespace and the expected slot counts:
  * profiles: run_inputs/followup_profiles.json   (kind v_allcell = 62 PREREG V all-cell held-out profiles;
                                                   kind xo_tahoe / xo_mix = 20-cell pools of the crossover lines)
  * drugs:    run_inputs/followup_drugs.csv        (trametinib; name/SMILES identical to PREREG V)
  * arms (arm, profile kind, prompt concentration, reps) and expected slot counts:
        xo_tahoe  xo_tahoe  0.5 uM   6 reps x 17 lines = 102     crossover, Tahoe-style input
        xo_mix    xo_mix    0.5 uM   6 reps x 17 lines = 102     crossover, MIX-Seq-style input (same lines, same rule)
        dose005   v_allcell 0.05 uM  2 reps x 62 lines = 124     dose bracket on the PREREG V held-out lines
        total 328 generations
  * seed namespace 20270105 (PREREG V used 20261206):  slot_key = f"20270105|{arm}|{profile_idx}|{gdsc_drug_id}|{rep}",
    slot_seed = crc32(slot_key) & 0x7FFFFFFF; per-call seed = crc32 of the joined slot keys (base-runner functions, BASE_SEED overridden here).
  * the concentration is passed per slot and written to the CSV; a preflight builds the REAL prompt of every slot with the frozen
    build_prompt()/wrap_turn() and asserts "Concentration: <c:g> uM" for the arm's value (0.05 renders as "0.05"), the drug name, the SMILES,
    the Source line and the Mean Global line.

Pod command (work dir /root/st holds cellgemma_core.py and run_bundle.zip):
    python3 -u runpod/EXPLORATORY_run_heldout_followup_runpod.py --work /root/st --inputs /root/st/inputs \
        --weights /root/weights --out-dir /root/out
Dry run without GPU/weights:   CG_FAKE=1 python3 -I runpod/EXPLORATORY_run_heldout_followup_runpod.py --work <scratch> --inputs <inputs> --out-dir <scratch out>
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

BASE_SEED = 20270105
# arm -> (profile kind, prompt concentration uM, reps)
ARMS = {
    "xo_tahoe": ("xo_tahoe", 0.5, 6),
    "xo_mix": ("xo_mix", 0.5, 6),
    "dose005": ("v_allcell", 0.05, 2),
}
N_CROSSOVER_LINES = 17
N_HELDOUT_LINES = 62
EXPECTED_SLOTS = {"xo_tahoe": N_CROSSOVER_LINES * 6, "xo_mix": N_CROSSOVER_LINES * 6, "dose005": N_HELDOUT_LINES * 2}
EXPECTED_TOTAL = 328
TRAM_NAME = "Trametinib (DMSO_TF solvate)"
TRAM_SMILES = "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1"

# seed namespace (base functions read these module globals)
isr.BASE_SEED = BASE_SEED
assert isr.slot_key("a", 1, 2, 3) == "20270105|a|1|2|3"


def followup_load_grid(inputs_dir: Path) -> list[dict]:
    inputs_dir = Path(inputs_dir)
    drugs_path = inputs_dir / "followup_drugs.csv"
    prof_path = inputs_dir / "followup_profiles.json"
    for p in (drugs_path, prof_path):
        if not p.exists():
            raise FileNotFoundError(f"Missing required input file {p}")
    with open(drugs_path, newline="", encoding="utf-8") as fh:
        drugs = list(csv.DictReader(fh))
    assert len(drugs) == 1 and drugs[0]["tahoe_drug"].strip() == TRAM_NAME
    dr = drugs[0]
    assert dr["smiles"].strip() == TRAM_SMILES and dr["panel_drug_name"].strip() == "Trametinib"
    did = int(dr["gdsc_drug_id"])
    assert did == 1372
    profiles = json.loads(prof_path.read_text(encoding="utf-8"))
    assert [p["profile_idx"] for p in profiles] == list(range(len(profiles)))
    slots: list[dict] = []
    for arm, (kind, conc, n_reps) in ARMS.items():
        for prof in profiles:
            if prof["kind"] != kind:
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
                    "conc_uM": conc,
                    "rep": rep,
                    "slot_key": isr.slot_key(arm, pidx, did, rep),
                    "slot_seed": isr.slot_seed_for(arm, pidx, did, rep),
                    "source": prof["source"],
                    "mean_global": prof["mean_global"],
                })
    for arm, n in EXPECTED_SLOTS.items():
        got = sum(1 for s in slots if s["arm"] == arm)
        assert got == n, f"arm {arm}: expected {n} slots, got {got}"
    assert len(slots) == sum(EXPECTED_SLOTS.values()) == EXPECTED_TOTAL
    assert len({s["slot_key"] for s in slots}) == len(slots), "duplicate slot keys"
    assert len({s["slot_seed"] for s in slots}) == len(slots), "duplicate slot seeds"
    assert len({(s["arm"], s["profile_idx"], s["tahoe_drug"], s["rep"]) for s in slots}) == len(slots)
    assert all(s["slot_key"].startswith("20270105|") for s in slots)
    for s in slots:
        assert s["conc_uM"] == ARMS[s["arm"]][1]
        assert len(s["source"]) == 1000 and len(s["mean_global"]) == 1000
    # the two crossover arms must cover the same lines, and the dose arm only held-out lines
    xt = {s["cell_line"] for s in slots if s["arm"] == "xo_tahoe"}
    xm = {s["cell_line"] for s in slots if s["arm"] == "xo_mix"}
    assert xt == xm and len(xt) == N_CROSSOVER_LINES
    assert len({s["cell_line"] for s in slots if s["arm"] == "dose005"}) == N_HELDOUT_LINES
    return slots


def preflight(work: Path, inputs: Path) -> None:
    """Build the actual prompt of EVERY slot with the frozen builder and assert its content."""
    modal_dir = str(ROOT / "modal")
    for p in (str(work), modal_dir):
        if p not in sys.path:
            sys.path.insert(0, p)
    import cellgemma_core as C  # noqa: E402
    bundle_zip = Path(work) / "run_bundle.zip"
    if not bundle_zip.exists():
        bundle_zip = ROOT / "run_bundle.zip"
    slots = followup_load_grid(inputs)
    with tempfile.TemporaryDirectory(prefix="cg_fu_pre_") as tmp:
        rc = C.import_frozen(C.verify_bundle(bundle_zip, tmp))
        seen_arm = set()
        for s in slots:
            prompt = rc.build_prompt(s["panel_drug_name"], s["smiles"], s["conc_uM"], s["source"], s["mean_global"])
            line = f"Concentration: {s['conc_uM']:g} uM\n"
            assert prompt.count("Concentration:") == 1 and line in prompt, f"{s['arm']}: prompt lacks {line!r}"
            if s["arm"] == "dose005":
                assert line == "Concentration: 0.05 uM\n" and "Concentration: 0.5 uM" not in prompt
            else:
                assert line == "Concentration: 0.5 uM\n" and "Concentration: 0.05 uM" not in prompt
            assert "Concentration: 5 uM" not in prompt
            assert f"Drug SMILES: {s['smiles']}\n" in prompt and "Drug name: Trametinib\n" in prompt
            assert f"Source: {' '.join(s['source'])}\n" in prompt and f"Mean Global prediction: {' '.join(s['mean_global'])}\n" in prompt
            if s["arm"] not in seen_arm:
                seen_arm.add(s["arm"])
                head = prompt.split("Source:")[0]
                print(f"[preflight] arm={s['arm']} line={s['cell_line']} ({s['model_id']}) cell_id={s['cell_id']} slot_seed={s['slot_seed']} prompt chars={len(prompt)}\n"
                      f"{head}Source: {' '.join(s['source'][:6])} ... ({len(s['source'])} genes)", flush=True)
    print(f"[preflight] OK: {len(slots)} prompts built with the frozen builder; concentrations asserted per arm", flush=True)


# Override the grid loader and the slot-count expectation on the reused module.
isr.load_grid = followup_load_grid
isr.EXPECTED_TOTAL_SLOTS = None
isr.CONC_UM = None  # base constant unused here; the per-slot value is what reaches build_prompt and the CSV


def _arg(name: str, default=None):
    a = sys.argv
    return a[a.index(name) + 1] if name in a else default


def main() -> None:
    if "--run-id" not in sys.argv:
        sys.argv += ["--run-id", "heldout_followup_runpod"]
    assert isr.BASE_SEED == 20270105
    preflight(Path(_arg("--work", "/root/st")), Path(_arg("--inputs")))
    isr.main()


if __name__ == "__main__":
    main()
