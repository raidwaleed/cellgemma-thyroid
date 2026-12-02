#!/usr/bin/env python3
"""Step 3: measured GDSC 8.5 sensitivity table for 13 thyroid lines x 158 panel drugs.

Match key: SANGER_MODEL_ID + DRUG_ID only. Dataset per drug is the assigned
gdsc_dataset from drug_panel.csv (GDSC2 for 142 drugs, GDSC1 for 16).
GDSC1 and GDSC2 are never pooled. The preregistration file is not modified.

Sources (already on disk):
  data/gdsc/GDSC1_fitted_dose_response_27Oct23.csv
  data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv
  data/gdsc/Cell_Lines_Details.xlsx  (annotation only; joined by COSMIC, not name)
  data/processed/depmap_26q3_thyroid_gdsc_overlap.csv
  drug_panel.csv
"""
from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(".")
OUT = ROOT / "data/processed"
NOTES = ROOT / "notes"
REL = "8.5 (27 Oct 2023)"
RMSE_SOFT = 0.2  # extra flag only; official release cutoff is RMSE > 0.3
PROMPT_UM = 5.0


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_details() -> pd.DataFrame:
    d = pd.read_excel(ROOT / "data/gdsc/Cell_Lines_Details.xlsx", sheet_name="Cell line details")
    d.columns = [re.sub(r"\s+", " ", c).strip() for c in d.columns]
    d["cosmic_id"] = pd.to_numeric(d["COSMIC identifier"], errors="coerce")
    keep = d.rename(
        columns={
            "Sample Name": "details_sample_name",
            "GDSC Tissue descriptor 1": "details_tissue_1",
            "GDSC Tissue descriptor 2": "details_tissue_2",
            "Cancer Type (matching TCGA label)": "details_tcga_label",
            "Microsatellite instability Status (MSI)": "details_msi",
            "Screen Medium": "details_screen_medium",
            "Growth Properties": "details_growth",
        }
    )[
        [
            "cosmic_id",
            "details_sample_name",
            "details_tissue_1",
            "details_tissue_2",
            "details_tcga_label",
            "details_msi",
            "details_screen_medium",
            "details_growth",
        ]
    ]
    # COSMIC identifier is unique in this sheet (T-T and TT have different COSMICs).
    assert keep.cosmic_id.is_unique or keep.cosmic_id.isna().any()
    keep = keep.dropna(subset=["cosmic_id"]).drop_duplicates("cosmic_id")
    return keep


def load_curves(path: Path) -> pd.DataFrame:
    cols = [
        "DATASET",
        "NLME_RESULT_ID",
        "NLME_CURVE_ID",
        "CELL_LINE_NAME",
        "SANGER_MODEL_ID",
        "CANCER_TYPE",
        "DRUG_ID",
        "DRUG_NAME",
        "MIN_CONC",
        "MAX_CONC",
        "LN_IC50",
        "AUC",
        "RMSE",
        "Z_SCORE",
    ]
    g = pd.read_csv(path, usecols=cols)
    dups = g.groupby(["SANGER_MODEL_ID", "DRUG_ID"]).size()
    n_dup = int((dups > 1).sum())
    # Resolution rule (documented; not triggered on release 8.5): if a
    # (SANGER_MODEL_ID, DRUG_ID) pair had multiple rows, keep the lowest RMSE,
    # then the lowest NLME_CURVE_ID. 8.5 has no such pairs.
    if n_dup:
        g = g.sort_values(["RMSE", "NLME_CURVE_ID"]).drop_duplicates(
            ["SANGER_MODEL_ID", "DRUG_ID"], keep="first"
        )
    g.attrs["n_duplicate_pairs_before_resolution"] = n_dup
    g.attrs["n_rows"] = len(g)
    return g


def verify_zscore(g: pd.DataFrame) -> float:
    diffs = []
    for _, s in g.groupby("DRUG_ID"):
        z = (s.LN_IC50 - s.LN_IC50.mean()) / s.LN_IC50.std(ddof=1)
        diffs.append(float(np.nanmax(np.abs(z.to_numpy() - s.Z_SCORE.to_numpy()))))
    return max(diffs) if diffs else float("nan")


def main() -> None:
    ov = pd.read_csv(OUT / "depmap_26q3_thyroid_gdsc_overlap.csv")
    lines = ov[(ov.in_gdsc_overlap_15 == True) & (ov.has_26q3_default_expression == True)].copy()
    assert len(lines) == 13, len(lines)
    # COSMIC: DepMap 26Q3 leaves TT blank; Passports / Cell_Lines_Details have 930299.
    # Never join Cell_Lines_Details by name (T-T vs TT collision).
    lines["cosmic_id"] = pd.to_numeric(lines.cosmic_id_passports, errors="coerce")
    assert lines.cosmic_id.notna().all()
    panel = pd.read_csv(ROOT / "drug_panel.csv")
    assert panel.gdsc_drug_id.is_unique and panel.drug_name.is_unique

    details = load_details()
    lines_ann = lines.merge(details, on="cosmic_id", how="left")
    assert lines_ann.details_sample_name.notna().all()
    # Guard: thyroid TT (COSMIC 930299) must not pick up esophageal T-T.
    tt = lines_ann.loc[lines_ann.CellLineName == "TT", "details_sample_name"].iloc[0]
    assert tt == "TT", tt

    g1 = load_curves(ROOT / "data/gdsc/GDSC1_fitted_dose_response_27Oct23.csv")
    g2 = load_curves(ROOT / "data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv")
    zdiff = {"GDSC1": verify_zscore(g1), "GDSC2": verify_zscore(g2)}
    n_dup = {
        "GDSC1": g1.attrs["n_duplicate_pairs_before_resolution"],
        "GDSC2": g2.attrs["n_duplicate_pairs_before_resolution"],
    }
    n_models = {
        "GDSC1": int(g1.SANGER_MODEL_ID.nunique()),
        "GDSC2": int(g2.SANGER_MODEL_ID.nunique()),
    }
    # models per drug (denominator of official Z_SCORE)
    models_per_drug = pd.concat(
        [
            g1.groupby(["DATASET", "DRUG_ID"]).SANGER_MODEL_ID.nunique().rename("n_models_for_zscore"),
            g2.groupby(["DATASET", "DRUG_ID"]).SANGER_MODEL_ID.nunique().rename("n_models_for_zscore"),
        ]
    ).reset_index()

    sids = set(lines.SangerModelID)
    panel_ids = set(panel.gdsc_drug_id)
    allc = pd.concat([g1, g2], ignore_index=True)
    thyroid_panel = allc[allc.SANGER_MODEL_ID.isin(sids) & allc.DRUG_ID.isin(panel_ids)].copy()

    grid = lines_ann[
        [
            "CellLineName",
            "SangerModelID",
            "ModelID",
            "cosmic_id",
            "details_sample_name",
            "details_tissue_1",
            "details_tissue_2",
            "details_tcga_label",
            "details_msi",
            "details_screen_medium",
            "details_growth",
        ]
    ].merge(
        panel[
            [
                "run_order",
                "run_tier",
                "gdsc_drug_id",
                "drug_name",
                "gdsc_dataset",
                "pathway_group",
                "gdsc_pathway",
                "gdsc_putative_target",
            ]
        ],
        how="cross",
    )
    assert len(grid) == 13 * 158

    prim = grid.merge(
        thyroid_panel,
        left_on=["SangerModelID", "gdsc_drug_id", "gdsc_dataset"],
        right_on=["SANGER_MODEL_ID", "DRUG_ID", "DATASET"],
        how="left",
    )
    # name consistency on matched rows
    hit = prim.AUC.notna()
    assert (prim.loc[hit, "CELL_LINE_NAME"] == prim.loc[hit, "CellLineName"]).all()
    assert (prim.loc[hit, "DRUG_NAME"] == prim.loc[hit, "drug_name"]).all()
    assert (prim.loc[hit, "CANCER_TYPE"] == "Thyroid Gland Carcinoma").all()

    prim = prim.merge(models_per_drug, left_on=["gdsc_dataset", "gdsc_drug_id"], right_on=["DATASET", "DRUG_ID"], how="left", suffixes=("", "_m"))

    tidy = pd.DataFrame(
        {
            "cell_line_name": prim.CellLineName,
            "sanger_model_id": prim.SangerModelID,
            "depmap_model_id": prim.ModelID,
            "cosmic_id": prim.cosmic_id.astype("Int64"),
            "details_sample_name": prim.details_sample_name,
            "details_tissue_1": prim.details_tissue_1,
            "details_tissue_2": prim.details_tissue_2,
            "details_tcga_label": prim.details_tcga_label,
            "gdsc_cancer_type": prim.CANCER_TYPE,
            "gdsc_drug_id": prim.gdsc_drug_id,
            "drug_name": prim.drug_name,
            "dataset": prim.gdsc_dataset,
            "run_order": prim.run_order,
            "run_tier": prim.run_tier,
            "pathway_group": prim.pathway_group,
            "has_curve": hit.astype(int),
            "nlme_curve_id": prim.NLME_CURVE_ID,
            "min_conc_uM": prim.MIN_CONC,
            "max_conc_uM": prim.MAX_CONC,
            "LN_IC50": prim.LN_IC50,
            "IC50_uM": np.exp(prim.LN_IC50),
            "AUC": prim.AUC,
            "RMSE": prim.RMSE,
            "z_score": prim.Z_SCORE,
            "n_models_for_zscore": prim.n_models_for_zscore,
            "prompt_dose_uM": PROMPT_UM,
            "prompt_5uM_within_gdsc_range": np.where(
                ~hit, pd.NA, (prim.MIN_CONC <= PROMPT_UM) & (prim.MAX_CONC >= PROMPT_UM)
            ),
            "flag_rmse_ge_0.2": np.where(~hit, pd.NA, prim.RMSE >= RMSE_SOFT),
            "official_rmse_qc_pass": np.where(~hit, pd.NA, prim.RMSE <= 0.3),
        }
    )
    # stable order: panel run_order, then overlap-file line order
    line_order = {sid: i for i, sid in enumerate(lines.SangerModelID)}
    tidy["_lo"] = tidy.sanger_model_id.map(line_order)
    tidy = tidy.sort_values(["run_order", "_lo"]).drop(columns="_lo").reset_index(drop=True)
    # boolean-with-NA written as 1/0/empty
    for c in ("prompt_5uM_within_gdsc_range", "flag_rmse_ge_0.2", "official_rmse_qc_pass"):
        tidy[c] = tidy[c].map({True: 1, False: 0})

    tidy_path = OUT / "gdsc85_thyroid13_panel158_sensitivity_tidy.csv"
    tidy.to_csv(tidy_path, index=False)

    def wide(value: str, path: Path) -> None:
        w = tidy.pivot(index=["sanger_model_id", "cell_line_name", "depmap_model_id"], columns="drug_name", values=value)
        # column order = panel run_order
        w = w.reindex(columns=list(panel.sort_values("run_order").drug_name))
        w = w.reindex(index=pd.MultiIndex.from_frame(
            lines[["SangerModelID", "CellLineName", "ModelID"]].rename(
                columns={"SangerModelID": "sanger_model_id", "CellLineName": "cell_line_name", "ModelID": "depmap_model_id"}
            )
        ))
        w.to_csv(path)

    wide("AUC", OUT / "gdsc85_thyroid13_panel158_AUC_wide.csv")
    wide("LN_IC50", OUT / "gdsc85_thyroid13_panel158_LN_IC50_wide.csv")

    # Coverage / gaps
    gaps = tidy[tidy.has_curve == 0][
        ["cell_line_name", "sanger_model_id", "gdsc_drug_id", "drug_name", "dataset", "run_order"]
    ]
    gaps_path = OUT / "gdsc85_thyroid13_panel158_coverage_gaps.csv"
    gaps.to_csv(gaps_path, index=False)

    high = tidy[tidy['flag_rmse_ge_0.2']==1][
        ["cell_line_name", "sanger_model_id", "drug_name", "gdsc_drug_id", "dataset", "RMSE", "AUC", "LN_IC50", "z_score", "max_conc_uM"]
    ].sort_values("RMSE", ascending=False)
    high_path = OUT / "gdsc85_thyroid13_panel158_high_rmse_ge0.2.csv"
    high.to_csv(high_path, index=False)

    # Per-drug MAX_CONC vs 5 uM (assigned dataset only)
    filled = tidy[tidy.has_curve == 1]
    per = filled.groupby(["run_order", "gdsc_drug_id", "drug_name", "dataset"], as_index=False).agg(
        n_lines_with_curve=("has_curve", "size"),
        min_conc_uM_min=("min_conc_uM", "min"),
        max_conc_uM_min=("max_conc_uM", "min"),
        max_conc_uM_max=("max_conc_uM", "max"),
        n_distinct_max_conc=("max_conc_uM", "nunique"),
        n_lines_5uM_within_range=("prompt_5uM_within_gdsc_range", "sum"),
        n_lines_max_lt_5uM=("max_conc_uM", lambda s: int((s < PROMPT_UM).sum())),
        n_flag_rmse_ge_0p2=("flag_rmse_ge_0.2", "sum"),
        AUC_median=("AUC", "median"),
        LN_IC50_median=("LN_IC50", "median"),
    )
    # also list the distinct MAX_CONC values
    per["max_conc_uM_values"] = filled.groupby(["gdsc_drug_id"]).max_conc_uM.apply(
        lambda s: ",".join(f"{x:g}" for x in sorted(s.unique()))
    ).values
    # wait, groupby order must match. safer:
    vals = (
        filled.groupby("gdsc_drug_id")
        .max_conc_uM.apply(lambda s: ",".join(f"{x:g}" for x in sorted(s.unique())))
        .rename("max_conc_uM_values")
        .reset_index()
    )
    per = per.drop(columns="max_conc_uM_values").merge(vals, on="gdsc_drug_id")
    per["all_curves_5uM_within_range"] = (per.n_lines_5uM_within_range == per.n_lines_with_curve).astype(int)
    per["all_curves_max_lt_5uM"] = (per.n_lines_max_lt_5uM == per.n_lines_with_curve).astype(int)
    per_path = OUT / "gdsc85_panel_maxconc_vs_5uM.csv"
    per.to_csv(per_path, index=False)

    # Unused cross-dataset curves (not in the primary tidy table)
    assigned = set(zip(panel.gdsc_dataset, panel.gdsc_drug_id))
    unused = thyroid_panel[
        ~thyroid_panel.apply(lambda r: (r.DATASET, r.DRUG_ID) in assigned, axis=1)
    ].copy()
    unused_path = OUT / "gdsc85_thyroid13_panel_unassigned_cross_dataset_curves.csv"
    unused.to_csv(unused_path, index=False)

    # Coverage summary numbers for the notes file
    n = len(tidy)
    n_fill = int(tidy.has_curve.sum())
    by_ds = tidy.groupby("dataset").agg(cells=("has_curve", "size"), filled=("has_curve", "sum"))
    gap_by_line = gaps.groupby("cell_line_name").size().sort_values(ascending=False)
    gap_by_drug = gaps.groupby(["dataset", "drug_name"]).size().sort_values(ascending=False)
    n_all_lt5 = int((per.all_curves_max_lt_5uM == 1).sum())
    n_some_lt5 = int(((per.n_lines_max_lt_5uM > 0) & (per.all_curves_max_lt_5uM == 0)).sum())
    n_all_in = int((per.all_curves_5uM_within_range == 1).sum())
    n_var_max = int((per.n_distinct_max_conc > 1).sum())

    report = {
        "n_cells": n,
        "n_filled": n_fill,
        "n_gaps": n - n_fill,
        "by_ds": by_ds.to_dict(),
        "dup": n_dup,
        "zdiff": zdiff,
        "n_models": n_models,
        "n_high_rmse": len(high),
        "rmse_max": float(filled.RMSE.max()),
        "rmse_median": float(filled.RMSE.median()),
        "n_all_lt5": n_all_lt5,
        "n_some_lt5": n_some_lt5,
        "n_all_in": n_all_in,
        "n_var_max": n_var_max,
        "unused_n": len(unused),
        "unused_drugs": {f"{a}|{b}|{c}": int(v) for (a,b,c), v in (unused.groupby(["DATASET","DRUG_ID","DRUG_NAME"]).size().items() if len(unused) else [])},
        "gap_by_line": {str(k): int(v) for k,v in gap_by_line.items()},
        "gap_by_drug": {f"{a}|{b}": int(v) for (a,b), v in gap_by_drug.items()},
        "sha": {p.name: sha256(p) for p in [tidy_path, OUT / "gdsc85_thyroid13_panel158_AUC_wide.csv", OUT / "gdsc85_thyroid13_panel158_LN_IC50_wide.csv", gaps_path, high_path, per_path, unused_path]},
        "src_sha": {
            "GDSC1_fitted_dose_response_27Oct23.csv": sha256(ROOT / "data/gdsc/GDSC1_fitted_dose_response_27Oct23.csv"),
            "GDSC2_fitted_dose_response_27Oct23.csv": sha256(ROOT / "data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv"),
            "Cell_Lines_Details.xlsx": sha256(ROOT / "data/gdsc/Cell_Lines_Details.xlsx"),
            "drug_panel.csv": sha256(ROOT / "drug_panel.csv"),
        },
    }
    # write a compact machine-readable companion for the notes
    import json

    (OUT / "gdsc85_thyroid13_panel158_build_summary.json").write_text(json.dumps(report, indent=2, default=str))
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()
