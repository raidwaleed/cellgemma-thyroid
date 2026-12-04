#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3B — STAGE 2 BRIDGE (CPU-only, $0.00):
Apply Google DeepMind's official Stage 2 ExpressionDecoder ('tahoe') to Study #1's
existing DepMap bulk thyroid CellGemma outputs for the 6 overlapping drugs
(Palbociclib, Vorinostat, Dabrafenib, Trametinib, Selumetinib, DMSO) across all
13 DepMap thyroid cancer cell lines, enabling a direct Stage 2 continuous-LFC
comparison between Study #1 bulk cancer cell lines and Study #3B's 13 REAL
PRIMARY HUMAN ATC PATIENTS (GSE193581 + External MD Anderson GSE148673).
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
import pandas as pd

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study3b_decode_and_analyse import (
    ALL_TRACK_GENES,
    DECODER_DIR,
    OUT_DIR,
    TRACK_PANELS,
    load_decoder,
    reconstruct_stage2,
)

OVERLAP_DRUGS = {"Palbociclib", "Vorinostat", "Dabrafenib", "Trametinib", "Selumetinib", "DMSO"}


def main() -> None:
    dec, genes, g_to_idx = load_decoder("tahoe")
    md_raw = json.loads((DECODER_DIR / "decoders" / "tahoe" / "mean_delta_global.json").read_text(encoding="utf-8"))
    dvec = np.array([float(md_raw[k]) for k in md_raw.keys()], dtype=np.float32)

    # Rebuild exact Table M.4 (depth=1543) DepMap baseline vectors per cell line (matching step2d_build_model_inputs.py)
    expr_df = pd.read_csv(REPO_ROOT / "data" / "processed" / "depmap_26q3_thyroid_expression_log2tpm1.csv")
    meta_cols = {"ModelID", "CellLineName", "SangerModelID", "SequencingID", "ModelConditionID"}
    dep_genes = [c for c in expr_df.columns if c not in meta_cols]
    dep_col_idx = {g.upper(): i for i, g in enumerate(dep_genes)}
    uni_map = [(j, dep_col_idx[g]) for j, g in enumerate(genes) if g in dep_col_idx]

    ctrl_by_mid: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for _, r in expr_df.iterrows():
        mid = str(r["ModelID"])
        x = r[dep_genes].astype(float).values
        tpm = np.zeros(len(genes), dtype=np.float64)
        for j, ci in uni_map:
            tpm[j] = max(0.0, 2.0 ** x[ci] - 1.0)
        tot = tpm.sum()
        if tot <= 0:
            continue
        ctrl = np.log1p(tpm / tot * 1543.0).astype(np.float32)
        base = np.maximum(0.0, ctrl + dvec).astype(np.float32)
        ctrl_by_mid[mid] = (ctrl, base)

    tA = pd.read_csv(REPO_ROOT / "results" / "tierA_runpod" / "cellgemma_raw_outputs.csv")
    rG = pd.read_csv(REPO_ROOT / "results" / "rest_gdsc2_runpod" / "cellgemma_raw_outputs.csv")
    s1 = pd.concat([tA, rG], ignore_index=True)
    s1 = s1[s1["drug_name"].isin(OVERLAP_DRUGS)].copy()

    rows = []
    for _, r in s1.iterrows():
        mid = str(r["model_id"])
        if mid not in ctrl_by_mid:
            continue
        ctrl, base = ctrl_by_mid[mid]
        _, total_lfc, res_vec, up, dn = reconstruct_stage2(r["raw_text"], ctrl, base, g_to_idx, dec)
        up_set, dn_set = set(up), set(dn)
        rec = {
            "model_id": mid,
            "cell_line": r["cell_line"],
            "drug_name": r["drug_name"],
            "rep": int(r["rep"]),
            "n_up_valid": len(up),
            "n_down_valid": len(dn),
        }
        for pname, plist in TRACK_PANELS.items():
            idxs = [g_to_idx[g] for g in plist if g in g_to_idx]
            rec[f"panel_res_{pname}"] = float(res_vec[idxs].mean()) if idxs else float("nan")
        for g in ALL_TRACK_GENES:
            idx = g_to_idx.get(g)
            rec[f"res_{g}"] = float(res_vec[idx]) if idx is not None else float("nan")
            rec[f"s1_{g}"] = (1 if g in up_set else 0) - (1 if g in dn_set else 0)
        rows.append(rec)

    out_df = pd.DataFrame(rows)
    out_path = OUT_DIR / "EXPLORATORY_study1_bulk_stage2_lfc.csv"
    out_df.to_csv(out_path, index=False)

    print(f"[DONE] Decoded {len(out_df)} Study #1 DepMap bulk thyroid generations via official Stage 2 ExpressionDecoder -> {out_path}")
    summary = out_df.groupby("drug_name")[["res_HLA-A", "res_HLA-B", "res_HLA-C", "res_B2M", "res_TAP1", "res_CD274", "res_GPNMB", "res_MKI67", "res_PAX8"]].mean().round(4)
    print(summary.to_string())


if __name__ == "__main__":
    main()
