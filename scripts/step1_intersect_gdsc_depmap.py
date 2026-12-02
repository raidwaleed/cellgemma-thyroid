#!/usr/bin/env python3
"""Intersect DepMap/Passports thyroid lines with GDSC1/GDSC2 and count drugs.

Sources and provenance are written next to the output tables.
"""
from __future__ import annotations

import re
from pathlib import Path

import openpyxl
import pandas as pd

ROOT = Path("/workspace/cellgemma-thyroid")
OUT = ROOT / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)


def norm_name(s) -> str:
    if s is None or (isinstance(s, float) and pd.isna(s)):
        return ""
    t = str(s).strip().upper()
    t = t.replace("–", "-").replace("—", "-")
    t = re.sub(r"[^A-Z0-9]", "", t)
    return t


def cosmic_int(s):
    if s is None or (isinstance(s, float) and pd.isna(s)):
        return pd.NA
    try:
        return int(float(s))
    except (TypeError, ValueError):
        return pd.NA


def load_gdsc_details():
    path = ROOT / "data/gdsc/Cell_Lines_Details.xlsx"
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb["Cell line details"]
    rows = list(ws.iter_rows(values_only=True))
    header = [str(c).replace("\n", " ").strip() if c is not None else "" for c in rows[0]]
    data = []
    for r in rows[1:]:
        if all(x is None or str(x).strip() == "" for x in r):
            continue
        data.append(dict(zip(header, r)))
    df = pd.DataFrame(data)
    df["COSMIC_ID"] = df["COSMIC identifier"].map(cosmic_int)
    df["norm"] = df["Sample Name"].map(norm_name)
    df["is_thyroid"] = (
        df["GDSC Tissue descriptor 1"].astype(str).str.lower().eq("thyroid")
        | df["Cancer Type (matching TCGA label)"].astype(str).str.upper().eq("THCA")
    )
    return df


def load_gdsc_fitted_csv(path, release):
    df = pd.read_csv(path)
    df["source_release"] = release
    df["COSMIC_ID"] = df["COSMIC_ID"].map(cosmic_int)
    df["norm"] = df["CELL_LINE_NAME"].map(norm_name)
    return df


def load_gdsc_fitted_xlsx(path, release):
    df = pd.read_excel(path, engine="openpyxl")
    df["source_release"] = release
    # 8.5 xlsx has no COSMIC_ID column
    if "COSMIC_ID" not in df.columns:
        df["COSMIC_ID"] = pd.NA
    else:
        df["COSMIC_ID"] = df["COSMIC_ID"].map(cosmic_int)
    df["norm"] = df["CELL_LINE_NAME"].map(norm_name)
    return df


def drug_summary(fitted: pd.DataFrame, mask: pd.Series, label: str) -> dict:
    sub = fitted.loc[mask]
    return {
        "subset": label,
        "n_curves": int(len(sub)),
        "n_unique_drugs_by_id": int(sub["DRUG_ID"].nunique()),
        "n_unique_drugs_by_name": int(sub["DRUG_NAME"].nunique()),
        "n_unique_cell_lines_by_name": int(sub["CELL_LINE_NAME"].nunique()),
        "n_unique_sanger_ids": int(sub["SANGER_MODEL_ID"].nunique(dropna=True)),
    }


def per_line_counts(fitted: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
    sub = fitted.loc[mask]
    g = (
        sub.groupby(["SANGER_MODEL_ID", "CELL_LINE_NAME"], dropna=False)
        .agg(
            n_curves=("DRUG_ID", "size"),
            n_unique_drug_ids=("DRUG_ID", "nunique"),
            n_unique_drug_names=("DRUG_NAME", "nunique"),
        )
        .reset_index()
    )
    return g


def main():
    # --- DepMap Model.csv (community redistributed; see provenance note) ---
    dep = pd.read_csv(ROOT / "data/depmap/ChanghaoKan_Model.csv")
    dep["COSMIC_ID"] = dep["COSMICID"].map(cosmic_int)
    dep["norm"] = dep["StrippedCellLineName"].map(norm_name)
    dep["is_thyroid_lineage"] = dep["OncotreeLineage"].astype(str).eq("Thyroid")

    # --- Passports model list (official Sanger, 13 Oct 2026 file) ---
    pas = pd.read_csv(ROOT / "data/passports/model_list_20261013.csv")
    pas["COSMIC_ID"] = pas["COSMIC_ID"].map(cosmic_int)
    pas["norm"] = pas["model_name"].map(norm_name)
    pas["is_thyroid_tissue"] = pas["tissue"].astype(str).eq("Thyroid")

    # --- GDSC details (bundled with FTP current_release / 8.4) ---
    details = load_gdsc_details()

    # --- Fitted dose-response ---
    gdsc1_84 = load_gdsc_fitted_csv(
        ROOT / "data/gdsc/GDSC1_fitted_dose_response_24Jul22.csv", "8.4_24Jul22"
    )
    gdsc2_84 = load_gdsc_fitted_csv(
        ROOT / "data/gdsc/GDSC2_fitted_dose_response_24Jul22.csv", "8.4_24Jul22"
    )
    gdsc1_85 = load_gdsc_fitted_xlsx(
        ROOT / "data/gdsc/GDSC1_fitted_dose_response_27Oct23.xlsx", "8.5_27Oct23"
    )
    gdsc2_85 = load_gdsc_fitted_xlsx(
        ROOT / "data/gdsc/GDSC2_fitted_dose_response_27Oct23.xlsx", "8.5_27Oct23"
    )

    # Build a union identity table for thyroid-associated lines
    # Start from Passports thyroid + DepMap thyroid lineage + user candidates + GDSC details thyroid
    user_cands = [
        "TPC-1", "TPC1", "8505C", "BCPAP", "B-CPAP", "SW579", "CAL-62", "CAL62",
        "FTC-133", "FTC133", "8305C", "FTC-238", "FTC238", "ML-1", "ML1",
        "IHH-4", "IHH4",
    ]
    user_norms = {norm_name(x) for x in user_cands}

    records = []

    def add_row(source, **kwargs):
        records.append({"source": source, **kwargs})

    for _, r in dep[dep["is_thyroid_lineage"] | dep["norm"].isin(user_norms) | dep["CCLEName"].fillna("").str.contains("THYROID", case=False)].iterrows():
        add_row(
            "depmap_model_csv",
            ModelID=r["ModelID"],
            CellLineName=r["CellLineName"],
            StrippedCellLineName=r["StrippedCellLineName"],
            CCLEName=r["CCLEName"],
            SangerModelID=r["SangerModelID"] if pd.notna(r["SangerModelID"]) else pd.NA,
            COSMIC_ID=r["COSMIC_ID"],
            RRID=r["RRID"],
            OncotreeLineage=r["OncotreeLineage"],
            OncotreeSubtype=r["OncotreeSubtype"],
            PublicComments=r["PublicComments"],
            norm=r["norm"],
        )

    for _, r in pas[pas["is_thyroid_tissue"] | pas["norm"].isin(user_norms)].iterrows():
        add_row(
            "passports",
            ModelID=r["BROAD_ID"] if pd.notna(r["BROAD_ID"]) else pd.NA,
            CellLineName=r["model_name"],
            StrippedCellLineName=r["norm"],
            CCLEName=r["CCLE_ID"],
            SangerModelID=r["model_id"],
            COSMIC_ID=r["COSMIC_ID"],
            RRID=r["RRID"],
            OncotreeLineage="Passports tissue=" + str(r["tissue"]),
            OncotreeSubtype=r["cancer_type_detail"],
            PublicComments=r["synonyms"] if pd.notna(r["synonyms"]) else pd.NA,
            norm=r["norm"],
        )

    for _, r in details[details["is_thyroid"] | details["norm"].isin(user_norms)].iterrows():
        add_row(
            "gdsc_cell_lines_details",
            ModelID=pd.NA,
            CellLineName=r["Sample Name"],
            StrippedCellLineName=r["norm"],
            CCLEName=pd.NA,
            SangerModelID=pd.NA,
            COSMIC_ID=r["COSMIC_ID"],
            RRID=pd.NA,
            OncotreeLineage="GDSC tissue=" + str(r["GDSC Tissue descriptor 1"]),
            OncotreeSubtype=r["Cancer Type (matching TCGA label)"],
            PublicComments=pd.NA,
            norm=r["norm"],
        )

    raw = pd.DataFrame(records)

    # Canonical merge keyed primarily by Sanger ID, then BROAD, then COSMIC, then norm name
    # Build one row per "identity cluster"
    # Simpler approach: start from union of key IDs.

    # Collect all thyroid-associated keys
    sanger_ids = set(raw["SangerModelID"].dropna().astype(str))
    broad_ids = set(raw["ModelID"].dropna().astype(str))
    cosmics = set(int(x) for x in raw["COSMIC_ID"].dropna())
    norms = set(raw["norm"].dropna()) | user_norms
    # Remove empty
    sanger_ids.discard("nan")
    sanger_ids.discard("<NA>")
    norms.discard("")

    # For clustering, use DepMap rows as base when present, else Passports, else GDSC details
    dep_thy = dep[
        dep["is_thyroid_lineage"]
        | dep["norm"].isin(user_norms)
        | dep["CCLEName"].fillna("").str.contains("THYROID", case=False)
        | dep["SangerModelID"].isin(sanger_ids)
        | dep["ModelID"].isin(broad_ids)
    ].copy()

    pas_thy = pas[pas["is_thyroid_tissue"] | pas["norm"].isin(user_norms)].copy()
    det_thy = details[details["is_thyroid"] | details["norm"].isin(user_norms)].copy()

    # Index helpers
    dep_by_sanger = dep.set_index(dep["SangerModelID"].astype(str), drop=False)
    dep_by_id = dep.set_index("ModelID", drop=False)
    pas_by_sanger = pas.set_index("model_id", drop=False)
    pas_by_broad = pas.set_index(pas["BROAD_ID"].astype(str), drop=False)
    det_by_cosmic = details.dropna(subset=["COSMIC_ID"]).set_index("COSMIC_ID", drop=False)
    det_by_norm = details.set_index("norm", drop=False)

    # Seeds: every DepMap thyroid-associated + every Passports thyroid + every GDSC details thyroid + user cands
    seeds = []
    seen_sanger, seen_broad, seen_norm = set(), set(), set()

    def seed_from_dep(r):
        seeds.append(("depmap", r))

    for _, r in dep_thy.iterrows():
        seed_from_dep(r)
        if pd.notna(r["SangerModelID"]):
            seen_sanger.add(str(r["SangerModelID"]))
        seen_broad.add(r["ModelID"])
        seen_norm.add(r["norm"])

    for _, r in pas_thy.iterrows():
        sid = str(r["model_id"]) if pd.notna(r["model_id"]) else None
        bid = str(r["BROAD_ID"]) if pd.notna(r["BROAD_ID"]) else None
        if (sid and sid in seen_sanger) or (bid and bid in seen_broad) or r["norm"] in seen_norm:
            continue
        seeds.append(("passports", r))
        if sid:
            seen_sanger.add(sid)
        if bid:
            seen_broad.add(bid)
        seen_norm.add(r["norm"])

    for _, r in det_thy.iterrows():
        if r["norm"] in seen_norm:
            continue
        # try cosmic match already captured
        cid = r["COSMIC_ID"]
        if pd.notna(cid):
            # if any dep/pas has this cosmic, skip
            if cid in set(dep_thy["COSMIC_ID"].dropna()) or cid in set(pas_thy["COSMIC_ID"].dropna()):
                continue
        seeds.append(("gdsc_details", r))
        seen_norm.add(r["norm"])

    # Also add user candidates that matched nothing
    present_norms = seen_norm
    for n in sorted(user_norms):
        if n not in present_norms and n not in {"TPC1", "BCPAP", "CAL62", "FTC133", "FTC238", "ML1", "IHH4"}:
            # alias forms handled by norm; TPC-1 -> TPC1
            pass

    if "TPC1" not in present_norms:
        seeds.append(("unmatched_candidate", {"name": "TPC-1", "norm": "TPC1"}))

    rows_out = []
    for origin, r in seeds:
        if origin == "unmatched_candidate":
            row = {
                "canonical_name": r["name"],
                "stripped_name": r["norm"],
                "depmap_id": pd.NA,
                "sanger_model_id": pd.NA,
                "cosmic_id_depmap": pd.NA,
                "cosmic_id_passports": pd.NA,
                "cosmic_id_gdsc_details": pd.NA,
                "rrid": pd.NA,
                "ccle_name": pd.NA,
                "in_depmap_model_csv": False,
                "depmap_oncotree_lineage": pd.NA,
                "depmap_oncotree_subtype": pd.NA,
                "depmap_public_comments": pd.NA,
                "in_passports_thyroid": False,
                "passports_cancer_type_detail": pd.NA,
                "passports_synonyms": pd.NA,
                "in_gdsc_cell_lines_details_thyroid": False,
                "gdsc_details_name": pd.NA,
                "user_candidate": True,
                "match_notes": "Name not found in DepMap Model.csv, Passports thyroid list, or GDSC Cell_Lines_Details",
            }
            rows_out.append(row)
            continue

        if origin == "depmap":
            name = r["CellLineName"]
            stripped = r["norm"]
            depmap_id = r["ModelID"]
            sanger = r["SangerModelID"] if pd.notna(r["SangerModelID"]) else pd.NA
            cosmic_d = r["COSMIC_ID"]
            rrid = r["RRID"]
            ccle = r["CCLEName"]
            in_dep = True
            lin = r["OncotreeLineage"]
            sub = r["OncotreeSubtype"]
            comments = r["PublicComments"] if pd.notna(r["PublicComments"]) else pd.NA
        elif origin == "passports":
            name = r["model_name"]
            stripped = r["norm"]
            depmap_id = r["BROAD_ID"] if pd.notna(r["BROAD_ID"]) else pd.NA
            sanger = r["model_id"]
            cosmic_d = pd.NA
            rrid = r["RRID"]
            ccle = r["CCLE_ID"]
            in_dep = False
            lin = pd.NA
            sub = pd.NA
            comments = pd.NA
        else:
            name = r["Sample Name"]
            stripped = r["norm"]
            depmap_id = pd.NA
            sanger = pd.NA
            cosmic_d = pd.NA
            rrid = pd.NA
            ccle = pd.NA
            in_dep = False
            lin = pd.NA
            sub = pd.NA
            comments = pd.NA

        # Cross-fill from other tables
        pas_hit = None
        if pd.notna(sanger) and str(sanger) in pas_by_sanger.index:
            pas_hit = pas_by_sanger.loc[str(sanger)]
            if isinstance(pas_hit, pd.DataFrame):
                pas_hit = pas_hit.iloc[0]
        elif pd.notna(depmap_id) and str(depmap_id) in pas_by_broad.index:
            pas_hit = pas_by_broad.loc[str(depmap_id)]
            if isinstance(pas_hit, pd.DataFrame):
                pas_hit = pas_hit.iloc[0]
        elif stripped in set(pas["norm"]):
            tmp = pas[pas["norm"] == stripped]
            # ML-1 name collision: prefer thyroid tissue
            if len(tmp) > 1:
                thy = tmp[tmp["is_thyroid_tissue"]]
                pas_hit = (thy if len(thy) else tmp).iloc[0]
            elif len(tmp) == 1:
                pas_hit = tmp.iloc[0]

        cosmic_p = pas_hit["COSMIC_ID"] if pas_hit is not None else pd.NA
        in_pas_thy = bool(pas_hit is not None and pas_hit["is_thyroid_tissue"])
        pas_detail = pas_hit["cancer_type_detail"] if pas_hit is not None else pd.NA
        pas_syn = pas_hit["synonyms"] if pas_hit is not None and pd.notna(pas_hit["synonyms"]) else pd.NA
        if pas_hit is not None:
            if pd.isna(sanger):
                sanger = pas_hit["model_id"]
            if pd.isna(depmap_id) and pd.notna(pas_hit["BROAD_ID"]):
                depmap_id = pas_hit["BROAD_ID"]
            if pd.isna(rrid) and pd.notna(pas_hit["RRID"]):
                rrid = pas_hit["RRID"]
            if pd.isna(ccle) and pd.notna(pas_hit["CCLE_ID"]):
                ccle = pas_hit["CCLE_ID"]

        # If origin wasn't depmap but we now have a broad id, fill depmap fields
        if not in_dep and pd.notna(depmap_id) and depmap_id in dep_by_id.index:
            drow = dep_by_id.loc[depmap_id]
            in_dep = True
            lin = drow["OncotreeLineage"]
            sub = drow["OncotreeSubtype"]
            comments = drow["PublicComments"] if pd.notna(drow["PublicComments"]) else comments
            cosmic_d = drow["COSMIC_ID"]
            if pd.isna(sanger) and pd.notna(drow["SangerModelID"]):
                sanger = drow["SangerModelID"]
            name = drow["CellLineName"]
            stripped = drow["norm"]
            ccle = drow["CCLEName"] if pd.notna(drow["CCLEName"]) else ccle
            rrid = drow["RRID"] if pd.notna(drow["RRID"]) else rrid

        # GDSC details match by cosmic (prefer) then name
        det_hit = None
        for cid in [cosmic_d, cosmic_p]:
            if pd.notna(cid) and cid in det_by_cosmic.index:
                det_hit = det_by_cosmic.loc[cid]
                if isinstance(det_hit, pd.DataFrame):
                    det_hit = det_hit.iloc[0]
                break
        if det_hit is None and stripped in det_by_norm.index:
            tmp = det_by_norm.loc[stripped]
            det_hit = tmp.iloc[0] if isinstance(tmp, pd.DataFrame) else tmp
        cosmic_g = det_hit["COSMIC_ID"] if det_hit is not None else pd.NA
        in_det = bool(det_hit is not None and det_hit["is_thyroid"])
        det_name = det_hit["Sample Name"] if det_hit is not None else pd.NA

        notes = []
        if pd.notna(cosmic_d) and pd.notna(cosmic_p) and int(cosmic_d) != int(cosmic_p):
            notes.append(f"COSMIC mismatch: DepMap={int(cosmic_d)} vs Passports={int(cosmic_p)}")
        if pd.notna(cosmic_d) and pd.notna(cosmic_g) and int(cosmic_d) != int(cosmic_g):
            notes.append(f"COSMIC mismatch: DepMap={int(cosmic_d)} vs GDSC details={int(cosmic_g)}")
        if pd.notna(cosmic_p) and pd.notna(cosmic_g) and int(cosmic_p) != int(cosmic_g):
            notes.append(f"COSMIC mismatch: Passports={int(cosmic_p)} vs GDSC details={int(cosmic_g)}")
        if in_dep and str(lin) != "Thyroid":
            notes.append(f"DepMap OncotreeLineage is '{lin}', not Thyroid")
        if pd.notna(comments):
            notes.append("DepMap PublicComments: " + str(comments))

        rows_out.append({
            "canonical_name": name,
            "stripped_name": stripped,
            "depmap_id": depmap_id if pd.notna(depmap_id) else pd.NA,
            "sanger_model_id": sanger if pd.notna(sanger) else pd.NA,
            "cosmic_id_depmap": int(cosmic_d) if pd.notna(cosmic_d) else pd.NA,
            "cosmic_id_passports": int(cosmic_p) if pd.notna(cosmic_p) else pd.NA,
            "cosmic_id_gdsc_details": int(cosmic_g) if pd.notna(cosmic_g) else pd.NA,
            "rrid": rrid if pd.notna(rrid) else pd.NA,
            "ccle_name": ccle if pd.notna(ccle) else pd.NA,
            "in_depmap_model_csv": in_dep,
            "depmap_oncotree_lineage": lin if pd.notna(lin) else pd.NA,
            "depmap_oncotree_subtype": sub if pd.notna(sub) else pd.NA,
            "depmap_public_comments": comments if pd.notna(comments) else pd.NA,
            "in_passports_thyroid": in_pas_thy,
            "passports_cancer_type_detail": pas_detail if pd.notna(pas_detail) else pd.NA,
            "passports_synonyms": pas_syn if pd.notna(pas_syn) else pd.NA,
            "in_gdsc_cell_lines_details_thyroid": in_det,
            "gdsc_details_name": det_name if pd.notna(det_name) else pd.NA,
            "user_candidate": stripped in user_norms or norm_name(name) in user_norms,
            "match_notes": "; ".join(notes) if notes else "",
        })

    ident = pd.DataFrame(rows_out).drop_duplicates(subset=["stripped_name", "depmap_id", "sanger_model_id"], keep="first")
    ident = ident.sort_values(["user_candidate", "canonical_name"], ascending=[False, True])

    def match_mask(fitted: pd.DataFrame, ident_df: pd.DataFrame) -> pd.Series:
        sids = set(ident_df["sanger_model_id"].dropna().astype(str))
        names = set(ident_df["stripped_name"].dropna())
        cosmics = set()
        for col in ["cosmic_id_depmap", "cosmic_id_passports", "cosmic_id_gdsc_details"]:
            cosmics |= set(int(x) for x in ident_df[col].dropna())
        mask = fitted["SANGER_MODEL_ID"].astype(str).isin(sids) | fitted["norm"].isin(names)
        if "COSMIC_ID" in fitted.columns and fitted["COSMIC_ID"].notna().any():
            mask = mask | fitted["COSMIC_ID"].isin(cosmics)
        return mask

    # Drug counts for several subsets
    summaries = []
    per_line_frames = []

    def overlapping_ident(ident_df, how):
        if how == "depmap_thyroid_lineage_and_gdsc_details":
            return ident_df[(ident_df["depmap_oncotree_lineage"] == "Thyroid") & ident_df["in_gdsc_cell_lines_details_thyroid"]]
        if how == "depmap_or_passports_thyroid_in_gdsc_dose_response":
            return ident_df  # filter later by actual dose-response presence
        if how == "user_candidates":
            return ident_df[ident_df["user_candidate"]]
        return ident_df

    datasets = {
        "GDSC1_8.5": gdsc1_85,
        "GDSC2_8.5": gdsc2_85,
        "GDSC1_8.4": gdsc1_84,
        "GDSC2_8.4": gdsc2_84,
    }

    # Annotate identity with dose-response presence and per-line drug counts (8.5 primary)
    for ds_name, fitted in datasets.items():
        # full dataset stats
        summaries.append({"dataset": ds_name, **drug_summary(fitted, pd.Series(True, index=fitted.index), "all_lines")})

        # thyroid-associated identity union
        m_all = match_mask(fitted, ident)
        summaries.append({"dataset": ds_name, **drug_summary(fitted, m_all, "thyroid_associated_union")})

        # DepMap Thyroid lineage only
        ident_lin = ident[ident["depmap_oncotree_lineage"] == "Thyroid"]
        m_lin = match_mask(fitted, ident_lin)
        summaries.append({"dataset": ds_name, **drug_summary(fitted, m_lin, "depmap_oncotree_lineage_thyroid")})

        # intersection: DepMap Thyroid lineage AND present in this dose-response file
        summaries.append({"dataset": ds_name, **drug_summary(fitted, m_lin, "depmap_thyroid_lineage_present_in_this_file")})

        # Passports thyroid
        ident_p = ident[ident["in_passports_thyroid"]]
        m_p = match_mask(fitted, ident_p)
        summaries.append({"dataset": ds_name, **drug_summary(fitted, m_p, "passports_thyroid")})

        # GDSC details thyroid
        ident_d = ident[ident["in_gdsc_cell_lines_details_thyroid"]]
        m_d = match_mask(fitted, ident_d)
        summaries.append({"dataset": ds_name, **drug_summary(fitted, m_d, "gdsc_details_thyroid")})

        plc = per_line_counts(fitted, m_all)
        plc["dataset"] = ds_name
        per_line_frames.append(plc)

    sum_df = pd.DataFrame(summaries)
    plc_df = pd.concat(per_line_frames, ignore_index=True)

    # Merge 8.5 per-line counts onto identity table
    def pivot_counts(ds):
        sub = plc_df[plc_df["dataset"] == ds][["SANGER_MODEL_ID", "CELL_LINE_NAME", "n_unique_drug_ids", "n_curves"]]
        sub = sub.rename(columns={
            "n_unique_drug_ids": f"{ds}_n_unique_drug_ids",
            "n_curves": f"{ds}_n_curves",
            "CELL_LINE_NAME": f"{ds}_name",
        })
        return sub

    ident2 = ident.copy()
    for ds in ["GDSC1_8.5", "GDSC2_8.5", "GDSC1_8.4", "GDSC2_8.4"]:
        sub = pivot_counts(ds)
        ident2 = ident2.merge(sub, how="left", left_on="sanger_model_id", right_on="SANGER_MODEL_ID")
        ident2 = ident2.drop(columns=["SANGER_MODEL_ID"])
        # also try name match for rows missing sanger id
        # already merged on sanger; fill from name if needed later

    # Presence flags
    ident2["in_GDSC1_8.5"] = ident2["GDSC1_8.5_n_unique_drug_ids"].notna()
    ident2["in_GDSC2_8.5"] = ident2["GDSC2_8.5_n_unique_drug_ids"].notna()
    ident2["in_GDSC1_8.4"] = ident2["GDSC1_8.4_n_unique_drug_ids"].notna()
    ident2["in_GDSC2_8.4"] = ident2["GDSC2_8.4_n_unique_drug_ids"].notna()
    ident2["in_any_GDSC_dose_response_8.5"] = ident2["in_GDSC1_8.5"] | ident2["in_GDSC2_8.5"]

    # For rows that failed sanger merge, try stripped name against fitted
    for ds_name, fitted in datasets.items():
        missing = ident2[f"{ds_name}_n_unique_drug_ids"].isna()
        if not missing.any():
            continue
        by_norm = (
            fitted.groupby("norm")
            .agg(n_ids=("DRUG_ID", "nunique"), n_curves=("DRUG_ID", "size"), sanger=("SANGER_MODEL_ID", "first"), name=("CELL_LINE_NAME", "first"))
        )
        for idx in ident2[missing].index:
            n = ident2.at[idx, "stripped_name"]
            if n in by_norm.index:
                ident2.at[idx, f"{ds_name}_n_unique_drug_ids"] = int(by_norm.at[n, "n_ids"])
                ident2.at[idx, f"{ds_name}_n_curves"] = int(by_norm.at[n, "n_curves"])
                ident2.at[idx, f"{ds_name}_name"] = by_norm.at[n, "name"]
                ident2.at[idx, f"in_{ds_name}"] = True
        ident2[f"in_{ds_name}"] = ident2[f"{ds_name}_n_unique_drug_ids"].notna()
    ident2["in_any_GDSC_dose_response_8.5"] = ident2["in_GDSC1_8.5"] | ident2["in_GDSC2_8.5"]

    # Overlap core: in DepMap model csv (any lineage or thyroid) AND in GDSC 8.5
    # Report several clearly labeled overlap sets

    ident2.to_csv(OUT / "thyroid_line_identity_and_gdsc_overlap.csv", index=False)
    sum_df.to_csv(OUT / "gdsc_drug_count_summaries.csv", index=False)
    plc_df.to_csv(OUT / "gdsc_per_line_drug_counts.csv", index=False)

    # Also save clean DepMap thyroid lineage table and Passports thyroid table in processed/
    dep_cols = [
        "ModelID", "CellLineName", "StrippedCellLineName", "CCLEName", "OncotreeLineage",
        "OncotreePrimaryDisease", "OncotreeSubtype", "OncotreeCode", "DepmapModelType",
        "ModelType", "SangerModelID", "COSMICID", "WTSIMasterCellID", "RRID",
        "PrimaryOrMetastasis", "SampleCollectionSite", "GrowthPattern", "SourceType", "PublicComments",
    ]
    dep[dep["is_thyroid_lineage"]][dep_cols].sort_values("CellLineName").to_csv(
        OUT / "depmap_model_csv_oncotree_lineage_thyroid.csv", index=False
    )
    pas_cols = [
        "model_id", "model_name", "synonyms", "tissue", "cancer_type", "cancer_type_detail",
        "model_type", "COSMIC_ID", "BROAD_ID", "CCLE_ID", "RRID", "tissue_status",
        "sample_site", "growth_properties",
    ]
    pas[pas["is_thyroid_tissue"]][pas_cols].sort_values("model_name").to_csv(
        OUT / "passports_thyroid_models_20261013.csv", index=False
    )
    details.loc[details["is_thyroid"]].to_csv(OUT / "gdsc_cell_lines_details_thyroid.csv", index=False)

    # Print key overlap lists and counts for the report
    print("===== IDENTITY N =====", len(ident2))
    print(ident2[[
        "canonical_name", "depmap_id", "sanger_model_id",
        "cosmic_id_depmap", "cosmic_id_passports", "cosmic_id_gdsc_details",
        "in_depmap_model_csv", "depmap_oncotree_lineage", "in_passports_thyroid",
        "in_gdsc_cell_lines_details_thyroid", "in_GDSC1_8.5", "in_GDSC2_8.5",
        "GDSC1_8.5_n_unique_drug_ids", "GDSC2_8.5_n_unique_drug_ids",
        "user_candidate", "match_notes",
    ]].to_string(index=False))

    print("\n===== DRUG SUMMARIES =====")
    print(sum_df.to_string(index=False))

    print("\n===== OVERLAP SETS (8.5) =====")
    def show(title, mask):
        sub = ident2[mask]
        print(f"\n-- {title} n={len(sub)} --")
        cols = ["canonical_name", "depmap_id", "sanger_model_id", "cosmic_id_gdsc_details", "cosmic_id_passports", "cosmic_id_depmap", "in_GDSC1_8.5", "in_GDSC2_8.5", "GDSC1_8.5_n_unique_drug_ids", "GDSC2_8.5_n_unique_drug_ids"]
        print(sub[cols].to_string(index=False))

    show("DepMap OncotreeLineage==Thyroid", ident2["depmap_oncotree_lineage"] == "Thyroid")
    show("DepMap Thyroid lineage AND in any GDSC 8.5", (ident2["depmap_oncotree_lineage"] == "Thyroid") & ident2["in_any_GDSC_dose_response_8.5"])
    show("Passports thyroid AND in any GDSC 8.5", ident2["in_passports_thyroid"] & ident2["in_any_GDSC_dose_response_8.5"])
    show("User candidates", ident2["user_candidate"])
    show("In DepMap csv (any lineage) with THYROID CCLE or candidate or passport thyroid, AND GDSC 8.5", ident2["in_depmap_model_csv"] & ident2["in_any_GDSC_dose_response_8.5"])


if __name__ == "__main__":
    main()
