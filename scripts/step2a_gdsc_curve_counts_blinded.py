#!/usr/bin/env python3
"""Step 2a: per-drug curve counts across the 13 thyroid lines (BLINDED).
Only metadata columns are read. LN_IC50, AUC, RMSE, Z_SCORE are never loaded
(pandas usecols), so no response value enters the process for any line."""
import pandas as pd
ov = pd.read_csv("data/processed/depmap_26q3_thyroid_gdsc_overlap.csv")
lines = ov[(ov.in_gdsc_overlap_15 == True) & (ov.has_26q3_default_expression == True)]
assert len(lines) == 13, len(lines)
sids = set(lines.SangerModelID)
META = ["DATASET","SANGER_MODEL_ID","DRUG_ID","DRUG_NAME","PUTATIVE_TARGET","PATHWAY_NAME","MIN_CONC","MAX_CONC"]
out = []
for ds in ("GDSC1","GDSC2"):
    d = pd.read_csv(f"data/gdsc/{ds}_fitted_dose_response_27Oct23.csv", usecols=META)
    d = d[d.SANGER_MODEL_ID.isin(sids)]
    g = d.groupby(["DATASET","DRUG_ID","DRUG_NAME"]).agg(
        n_lines_with_curve=("SANGER_MODEL_ID","nunique"),
        putative_target=("PUTATIVE_TARGET","first"),
        pathway=("PATHWAY_NAME","first"),
        min_conc_uM=("MIN_CONC","min"), max_conc_uM=("MAX_CONC","max"),
        n_distinct_max_conc=("MAX_CONC","nunique")).reset_index()
    out.append(g)
res = pd.concat(out)
res.to_csv("data/panel/gdsc_thyroid13_curve_counts_blinded.csv", index=False)
print(res.groupby("DATASET").size())
print(res.groupby("DATASET").n_lines_with_curve.value_counts().sort_index(ascending=False).head(12))
print("multi max_conc:", (res.n_distinct_max_conc>1).sum())
