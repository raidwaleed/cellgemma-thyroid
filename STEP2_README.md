# Step 2 prep index (2 Dec 2026, Asia/Makassar). The model has NOT been run.
- `drug_panel.csv`: 158-drug panel (data dictionary: `data/panel/DRUG_PANEL_README.md`)
- `notes/PREREGISTRATION.md` (+ `notes/PREREG_SELF_HASH.sha256`): frozen design, scores, step-4/5 rules
- `notes/COMPUTE_PLAN.md`: platform feasibility, run counts, time table, pilot decision rule
- `notebooks/run_cellgemma.py`: resumable runner (`--selftest`, `--dry-run`, `--pilot N`); `run_bundle/`: upload-ready folder
- `scripts/score_cellgemma_outputs.py`: frozen scorer; `data/genesets/preregistered_genesets_frozen.json`
- `data/processed/cellgemma_inputs_tahoe_scale/`: per-line Source + Mean Global lists (13 JSON) and `_summary.csv`
- `scripts/step2a..2g_*.py`: reproducible panel/input build (blinded)
