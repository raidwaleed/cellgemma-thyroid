"""Merge the Runpod shard CSVs of the remaining-96-GDSC2-drug run (grid rest_gdsc2, 1,248 conditions x R=3)
-> results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv, plus completeness and diagnostics (merge_report.json).
Then build results/full142_combined/cellgemma_raw_outputs.csv = tier A rows + these rows (for the 142-drug step-4 run)."""
import json, sys, tempfile
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT / "modal"))
import cellgemma_core as C
out = ROOT / "results/rest_gdsc2_runpod"
bdir = C.verify_bundle(ROOT / "run_bundle.zip", tempfile.mkdtemp()); rc = C.import_frozen(bdir)
panel = pd.read_csv(bdir / "drug_panel.csv")
rest = {str(i) for i in panel[(panel.run_order > 50) & (panel.gdsc_dataset == "GDSC2")].gdsc_drug_id}
conds = [c for c in C.load_tier_a_conditions(rc, bdir, max_run_order=10**6, gdsc2_only=True, controls=False) if c[1]["drug_id"] in rest]
assert len(conds) == C.REST_GDSC2_N_CONDITIONS
fields = C.fields_for(rc)
C.merge_shards(out / "pulled", out / "cellgemma_raw_outputs.csv", fields)
merged = C.read_rows(out / "cellgemma_raw_outputs.csv")
res = dict(n_rows=len(merged), completeness=C.completeness(merged, conds), diagnostics=C.diagnostics(merged, rc.parse_signed))
json.dump(res, open(out / "merge_report.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str)[:4000])
comb = ROOT / "results/full142_combined"; comb.mkdir(parents=True, exist_ok=True)
a = pd.read_csv(ROOT / "results/tierA_runpod/cellgemma_raw_outputs.csv", dtype=str, keep_default_na=False)
b = pd.read_csv(out / "cellgemma_raw_outputs.csv", dtype=str, keep_default_na=False)
assert not set(a.drug_id) & set(b.drug_id)
pd.concat([a, b], ignore_index=True).to_csv(comb / "cellgemma_raw_outputs.csv", index=False)
print("combined rows", len(a) + len(b))
