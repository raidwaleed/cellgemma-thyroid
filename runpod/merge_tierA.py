"""Merge the Runpod shard CSVs -> results/tierA_runpod/cellgemma_raw_outputs.csv, completeness, pilot comparison."""
import csv, json, sys, tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT / "modal"))
import cellgemma_core as C
out = ROOT / "results/tierA_runpod"
bdir = C.verify_bundle(ROOT / "run_bundle.zip", tempfile.mkdtemp()); rc = C.import_frozen(bdir)
conds = C.load_tier_a_conditions(rc, bdir); fields = C.fields_for(rc)
rows = C.merge_shards(out / "pulled", out / "cellgemma_raw_outputs.csv", fields)
merged = C.read_rows(out / "cellgemma_raw_outputs.csv")
comp = C.completeness(merged, conds)
pilot = list(csv.DictReader(open(ROOT / "results/pilot/cellgemma_raw_outputs.csv", newline="")))
full = C.diagnostics(merged, rc.parse_signed)
cmp = C.compare_to_pilot(merged, pilot, rc.parse_signed, restrict_to_overlap=True)
pilot_all = C.diagnostics(pilot, rc.parse_signed)
res = dict(n_rows=len(merged), completeness=comp, diagnostics_full_tierA=full, pilot_diagnostics_all36=pilot_all,
           overlap_compare=dict(verdict=cmp["verdict"], flags=cmp["flags"], new=cmp["new"], pilot=cmp["pilot"]))
json.dump(res, open(out / "merge_report.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str)[:6000]); print(C.format_compare(cmp))
