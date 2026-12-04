#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3B — STEP 2 (CPU-only, $0.00):
Official Stage 2 CellGemma ExpressionDecoder Reconstruction & Full-Scope
4-Modality Analysis Across 13 Real Primary Human ATC Patients (2 Hospitals).

Runs Google DeepMind's official Stage 2 ExpressionDecoder MLPs
(decoders/{tahoe,k562,norman,parse}/model.safetensors) on all 572 real-human-ATC
generations from Study #3B, mapping Stage 1 signed residual gene rankings
(+GENE / -GENE) into continuous ~18k-19.7k-gene post-perturbation expression
and LFC vectors.

Outputs saved to results/EXPLORATORY_study3_full_scope_multiomic/:
  - EXPLORATORY_study3b_stage1_hit_rates.csv
  - EXPLORATORY_study3b_stage2_panel_lfc.csv
  - EXPLORATORY_study3b_condition_summary.csv
  - EXPLORATORY_study3b_hospital_concordance.csv
  - EXPLORATORY_study3b_summary.json
"""

from __future__ import annotations

import json
import pathlib
from typing import Any

import numpy as np
import pandas as pd
import safetensors.torch
import torch
from scipy.stats import pearsonr, spearmanr, wilcoxon
from torch import nn

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRATCH_ROOT = (
    pathlib.Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox")
    / "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707"
    / "scratch"
)
DECODER_DIR = SCRATCH_ROOT / "cellgemma_decoders"
BASELINES_NPZ = SCRATCH_ROOT / "study3b_runpod_staging" / "study3b_patient_baselines.npz"
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic"
RAW_CSV = OUT_DIR / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv"

# Biologically curated evaluation gene panels (frozen before inspecting Study #3B outputs)
TRACK_PANELS: dict[str, list[str]] = {
    "MHC_I": ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9", "NLRC5", "IRF1"],
    "CHECKPOINTS": ["CD274", "PDCD1LG2", "CD47", "LGALS9", "IDO1"],
    "SURFACEOME_CART": ["CD276", "PLAUR", "GPNMB", "ICAM1", "EGFR", "TNFRSF12A", "DLL3", "CD44", "CEACAM6", "MET"],
    "THYROID_TDS": ["PAX8", "FOXE1", "NKX2-1", "SLC5A5", "TG", "TPO", "TSHR", "DUOX1", "DUOX2", "IYD", "DIO1", "DIO2", "SLC26A4", "HHEX"],
    "CELL_CYCLE_PROLIF": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "E2F1", "PCNA", "MYC", "CDKN1A", "CDKN2A"],
    "EPIGENETIC_EMT": ["EZH2", "SUZ12", "CBX2", "DNMT1", "HDAC1", "GABPA", "TERT", "VIM", "FN1", "SNAI2", "ZEB1", "CDH1"],
}
ALL_TRACK_GENES = sorted({g for gl in TRACK_PANELS.values() for g in gl})


class ExpressionDecoder(nn.Module):
    """Exact official Stage 2 MLP decoder from google/cellgemma-e4b README.md."""

    def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0) -> None:
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps = 1e-6
        ctrl = control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder(name: str) -> tuple[ExpressionDecoder, list[str], dict[str, int]]:
    dpath = DECODER_DIR / "decoders" / name
    cfg = json.loads((dpath / "config.json").read_text(encoding="utf-8"))
    dec = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    dec.load_state_dict(safetensors.torch.load_file(str(dpath / "model.safetensors")))
    dec.eval()
    md = json.loads((dpath / "mean_delta_global.json").read_text(encoding="utf-8"))
    genes = [g.upper() for g in md.keys()]
    g_to_idx = {g: i for i, g in enumerate(genes)}
    return dec, genes, g_to_idx


def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str]]:
    tokens = str(text).split()
    up = [t[1:].upper() for t in tokens if t.startswith("+") and t[1:].upper() in gene_to_idx]
    dn = [t[1:].upper() for t in tokens if t.startswith("-") and t[1:].upper() in gene_to_idx]
    # Keep first occurrence rank per gene while preserving order
    up_u = list(dict.fromkeys(up))
    dn_u = list(dict.fromkeys(dn))
    return up_u, dn_u


def reconstruct_stage2(
    text: str,
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    gene_to_idx: dict[str, int],
    decoder: ExpressionDecoder,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str], list[str]]:
    """
    Returns (predicted_expr, total_lfc = pred - ctrl, residual_delta = pred - baseline, up, down).
    Uses exact official README feature order:
      [is_up, rank, len(up), len(down), 0,0,0,0,0,0,0,1] + baseline[idx]
    """
    up, dn = parse_genes(text, gene_to_idx)
    residual_vec = np.zeros_like(baseline, dtype=np.float32)
    if up or dn:
        task_oh = [0.0] * 7 + [1.0]  # mean_global residual task
        feats, ctrl_vals, idxs = [], [], []
        for is_up, gl in ((1.0, up), (0.0, dn)):
            for rank, g in enumerate(gl):
                idx = gene_to_idx[g]
                feats.append([is_up, float(rank), float(len(up)), float(len(dn))] + task_oh)
                ctrl_vals.append(float(baseline[idx]))
                idxs.append(idx)
        with torch.no_grad():
            deltas = decoder(
                torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrl_vals, dtype=torch.float32),
            )
        residual_vec[idxs] = deltas.cpu().numpy().flatten()
    pred_expr = baseline + residual_vec
    total_lfc = pred_expr - ctrl_expr
    return pred_expr, total_lfc, residual_vec, up, dn


def main() -> None:
    assert RAW_CSV.exists(), f"Missing {RAW_CSV}"
    raw = pd.read_csv(RAW_CSV)
    print(f"Loaded {len(raw)} Study #3B CellGemma generations (all finite={bool((raw['finite_ok']==1).all())})")

    npz = np.load(BASELINES_NPZ, allow_pickle=True)
    decoders: dict[str, tuple[ExpressionDecoder, list[str], dict[str, int]]] = {}
    for ds in ["tahoe", "k562", "norman", "parse"]:
        decoders[ds] = load_decoder(ds)
        print(f"  Loaded official Stage 2 ExpressionDecoder '{ds}' ({len(decoders[ds][1])} genes)")

    # Reconstruct every row with its matched Stage 2 ExpressionDecoder
    panel_rows: list[dict[str, Any]] = []
    # Also accumulate full-transcriptome residual vectors per (cond_id, cohort) for cross-hospital correlation!
    cohort_res_acc: dict[tuple[str, str, str], list[np.ndarray]] = {}
    stage1_hits: dict[tuple[str, str], dict[str, int]] = {}  # (cond_id, gene) -> {up, down, n}

    for _, r in raw.iterrows():
        ds = str(r["decoder"])
        pid = str(r["patient_id"])
        cid = str(r["cond_id"])
        cohort = str(r["hospital_cohort"])
        dec, genes, g_to_idx = decoders[ds]
        ctrl = npz[f"{ds}__{pid}__ctrl"].astype(np.float32)
        base = npz[f"{ds}__{pid}__base"].astype(np.float32)
        pred_expr, total_lfc, res_vec, up, dn = reconstruct_stage2(r["raw_text"], ctrl, base, g_to_idx, dec)
        up_set, dn_set = set(up), set(dn)

        cohort_res_acc.setdefault((cid, ds, cohort), []).append(res_vec)

        rec: dict[str, Any] = {
            "row_id": r["row_id"],
            "patient_id": pid,
            "hospital_cohort": cohort,
            "cond_id": cid,
            "label": r["label"],
            "modality": r["modality"],
            "decoder": ds,
            "is_combo": int(r["is_combo"]),
            "rep": int(r["rep"]),
            "n_up_valid": len(up),
            "n_down_valid": len(dn),
            "res_l2_norm": float(np.linalg.norm(res_vec)),
        }
        # Composite pathway scores (mean residual delta & mean total LFC across panel genes present in universe)
        for pname, plist in TRACK_PANELS.items():
            idxs = [g_to_idx[g] for g in plist if g in g_to_idx]
            rec[f"panel_res_{pname}"] = float(res_vec[idxs].mean()) if idxs else float("nan")
            rec[f"panel_lfc_{pname}"] = float(total_lfc[idxs].mean()) if idxs else float("nan")

        raw_toks = str(r["raw_text"]).split()
        raw_up_set = {t[1:].upper() for t in raw_toks if t.startswith("+") and len(t) > 1}
        raw_dn_set = {t[1:].upper() for t in raw_toks if t.startswith("-") and len(t) > 1}

        for g in ALL_TRACK_GENES:
            idx = g_to_idx.get(g)
            rec[f"res_{g}"] = float(res_vec[idx]) if idx is not None else float("nan")
            rec[f"lfc_{g}"] = float(total_lfc[idx]) if idx is not None else float("nan")
            rec[f"s1_{g}"] = (1 if g in raw_up_set else 0) - (1 if g in raw_dn_set else 0)
            st = stage1_hits.setdefault((cid, g), {"up": 0, "down": 0, "n": 0})
            st["up"] += int(g in raw_up_set)
            st["down"] += int(g in raw_dn_set)
            st["n"] += 1
        panel_rows.append(rec)

    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(OUT_DIR / "EXPLORATORY_study3b_stage2_panel_lfc.csv", index=False)

    # Stage 1 hit rates table (per condition x tracked gene)
    hit_rows = []
    cond_meta = raw[["cond_id", "label", "modality", "decoder", "is_combo"]].drop_duplicates().set_index("cond_id")
    for (cid, g), st in sorted(stage1_hits.items()):
        cm = cond_meta.loc[cid]
        sub_c = panel_df[panel_df["cond_id"] == cid]
        hit_rows.append({
            "cond_id": cid,
            "label": cm["label"],
            "modality": cm["modality"],
            "decoder": cm["decoder"],
            "gene": g,
            "n_runs": st["n"],
            "n_up": st["up"],
            "n_down": st["down"],
            "net_hit_rate": round((st["up"] - st["down"]) / st["n"], 4),
            "mean_stage2_residual": round(float(sub_c[f"res_{g}"].mean()), 5) if sub_c[f"res_{g}"].notna().any() else np.nan,
            "mean_stage2_total_lfc": round(float(sub_c[f"lfc_{g}"].mean()), 5) if sub_c[f"lfc_{g}"].notna().any() else np.nan,
        })
    hits_df = pd.DataFrame(hit_rows)
    hits_df.to_csv(OUT_DIR / "EXPLORATORY_study3b_stage1_hit_rates.csv", index=False)

    # Patient-level averages (collapse 2 reps -> 13 independent human ATC patients per condition!)
    pat_df = (
        panel_df.groupby(["cond_id", "label", "modality", "decoder", "patient_id", "hospital_cohort"], as_index=False)
        .mean(numeric_only=True)
    )

    # Condition-level summary (mean across 13 patients + Wilcoxon vs 0 for residual, and vs DMSO for tahoe drugs!)
    dmso_pat = pat_df[pat_df["cond_id"] == "DRUG_DMSO"].set_index("patient_id")
    key_genes = [
        "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "PSMB8", "IRF1",
        "CD274", "PDCD1LG2", "IDO1", "LGALS9", "CD47",
        "GPNMB", "CD276", "PLAUR", "EGFR", "TNFRSF12A", "CD44",
        "PAX8", "FOXE1", "NKX2-1", "SLC5A5", "TG", "TPO", "TSHR",
        "MKI67", "TOP2A", "CDK1", "MYC", "CDKN1A", "VIM", "FN1", "EZH2", "TERT",
    ]
    cond_rows = []
    for cid in cond_meta.index:
        cm = cond_meta.loc[cid]
        sub = pat_df[pat_df["cond_id"] == cid].set_index("patient_id")
        rec = {
            "cond_id": cid,
            "label": cm["label"],
            "modality": cm["modality"],
            "decoder": cm["decoder"],
            "is_combo": int(cm["is_combo"]),
            "n_patients": len(sub),
            "mean_n_up": round(float(sub["n_up_valid"].mean()), 1),
            "mean_n_down": round(float(sub["n_down_valid"].mean()), 1),
            "mean_res_l2": round(float(sub["res_l2_norm"].mean()), 4),
        }
        for pname in TRACK_PANELS:
            rec[f"res_{pname}"] = round(float(sub[f"panel_res_{pname}"].mean()), 5)
            rec[f"lfc_{pname}"] = round(float(sub[f"panel_lfc_{pname}"].mean()), 5)
        for g in key_genes:
            rec[f"res_{g}"] = round(float(sub[f"res_{g}"].mean()), 5)
            # Hit count out of 26 runs
            s1_sub = panel_df[panel_df["cond_id"] == cid][f"s1_{g}"]
            rec[f"up26_{g}"] = int((s1_sub > 0).sum())
            rec[f"dn26_{g}"] = int((s1_sub < 0).sum())
            if cm["decoder"] == "tahoe":
                diff_dmso = sub[f"res_{g}"] - dmso_pat.loc[sub.index, f"res_{g}"]
                rec[f"vsDMSO_{g}"] = round(float(diff_dmso.mean()), 5)
        cond_rows.append(rec)
    cond_df = pd.DataFrame(cond_rows)
    cond_df.to_csv(OUT_DIR / "EXPLORATORY_study3b_condition_summary.csv", index=False)

    # Cross-Hospital Concordance (8 GSE193581 ATC vs 5 External MD Anderson GSE148673 ATC) across FULL ~18k-19.7k transcriptome!
    conc_rows = []
    for cid in cond_meta.index:
        ds = str(cond_meta.loc[cid, "decoder"])
        v1 = np.mean(cohort_res_acc[(cid, ds, "GSE193581_Lu2023")], axis=0)
        v2 = np.mean(cohort_res_acc[(cid, ds, "GSE148673_MDAnderson2021")], axis=0)
        # Active genes (non-zero in either hospital) + all genes
        r_all, p_all = pearsonr(v1, v2)
        nz = (np.abs(v1) > 1e-7) | (np.abs(v2) > 1e-7)
        r_nz, p_nz = pearsonr(v1[nz], v2[nz]) if nz.sum() >= 5 else (np.nan, np.nan)
        rho_nz, _ = spearmanr(v1[nz], v2[nz]) if nz.sum() >= 5 else (np.nan, np.nan)
        # Top-100 DEG sign agreement across hospitals
        top_idx = np.argsort(np.abs(v1) + np.abs(v2))[::-1][:100]
        sign_agree = float(np.mean(np.sign(v1[top_idx]) == np.sign(v2[top_idx])))
        conc_rows.append({
            "cond_id": cid,
            "label": cond_meta.loc[cid, "label"],
            "modality": cond_meta.loc[cid, "modality"],
            "decoder": ds,
            "n_genes_universe": len(v1),
            "n_nonzero_either_hospital": int(nz.sum()),
            "pearson_r_all_genes": round(float(r_all), 4),
            "pearson_r_active_genes": round(float(r_nz), 4),
            "spearman_rho_active_genes": round(float(rho_nz), 4),
            "top100_sign_agreement": round(sign_agree, 4),
        })
    conc_df = pd.DataFrame(conc_rows)
    conc_df.to_csv(OUT_DIR / "EXPLORATORY_study3b_hospital_concordance.csv", index=False)

    # Key paired statistical tests across all 13 independent human ATC patients
    def paired_wilcoxon(cid_a: str, cid_b: str, col: str) -> dict[str, Any]:
        sa = pat_df[pat_df["cond_id"] == cid_a].set_index("patient_id")[col]
        sb = pat_df[pat_df["cond_id"] == cid_b].set_index("patient_id")[col].reindex(sa.index)
        diff = (sa - sb).values
        nonzero = diff[np.abs(diff) > 1e-12]
        p = float(wilcoxon(nonzero).pvalue) if len(nonzero) >= 1 else 1.0
        return {
            "mean_a": round(float(sa.mean()), 5),
            "mean_b": round(float(sb.mean()), 5),
            "mean_diff": round(float(diff.mean()), 5),
            "n_a_gt_b": int((diff > 1e-9).sum()),
            "n_patients": int(len(diff)),
            "wilcoxon_p": p,
        }

    # Key hypothesis tests
    stats_out: dict[str, Any] = {
        "n_generations": int(len(raw)),
        "all_finite_ok": bool((raw["finite_ok"] == 1).all()),
        "median_cross_hospital_pearson_r_all_genes": round(float(conc_df["pearson_r_all_genes"].median()), 4),
        "median_cross_hospital_top100_sign_agreement": round(float(conc_df["top100_sign_agreement"].median()), 4),
        "palbociclib_vs_dmso_real_13atc": {
            g: paired_wilcoxon("DRUG_Palbociclib", "DRUG_DMSO", f"res_{g}")
            for g in ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "GPNMB", "CD274", "CD47", "MKI67", "TOP2A", "CDK1", "CDKN1A"]
        },
        "palbociclib_vs_ifng_decoupling_13atc": {
            g: paired_wilcoxon("DRUG_Palbociclib", "CYTO_IFNG", f"res_{g}")
            for g in ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "CD274", "IDO1", "IRF1", "GPNMB"]
        },
        "cdk4_cdk6_ko_vs_palbociclib_key_genes": {
            g: {
                "palbociclib_res": round(float(pat_df[pat_df["cond_id"] == "DRUG_Palbociclib"][f"res_{g}"].mean()), 5),
                "cdk4_cdk6_ko_res": round(float(pat_df[pat_df["cond_id"] == "KO_CDK4_CDK6"][f"res_{g}"].mean()), 5),
            }
            for g in ["HLA-A", "HLA-B", "HLA-C", "B2M", "GPNMB", "CD274", "MKI67", "TOP2A", "CDK1", "CDKN1A"]
        },
        "epigenetic_rediff_drugs_vs_dmso": {
            cid: {
                g: paired_wilcoxon(cid, "DRUG_DMSO", f"res_{g}")
                for g in ["PAX8", "FOXE1", "NKX2-1", "SLC5A5", "TG", "TPO", "TSHR", "HLA-C", "B2M", "GPNMB", "CD276", "PLAUR", "MKI67"]
            }
            for cid in ["DRUG_Tazemetostat", "DRUG_Decitabine", "DRUG_Vorinostat", "DRUG_Dabrafenib", "DRUG_Trametinib", "DRUG_Selumetinib", "COMBO_Dabrafenib_Trametinib", "COMBO_Palbociclib_Tazemetostat"]
        },
    }

    (OUT_DIR / "EXPLORATORY_study3b_summary.json").write_text(json.dumps(stats_out, indent=2), encoding="utf-8")

    print("\n=== STUDY #3B KEY RESULTS (13 Real Human ATC Patients, 2 Hospitals) ===")
    print("Cross-Hospital Full-Transcriptome Concordance (8 GSE193581 vs 5 MD Anderson):")
    print(conc_df[["label", "modality", "pearson_r_all_genes", "pearson_r_active_genes", "top100_sign_agreement"]].to_string(index=False))

    print("\nMHC-I, Checkpoints, Surfaceome & Cell-Cycle Stage 1 Hit Counts (out of 26 real-patient runs) + Stage 2 Residual:")
    show_cols = ["label", "modality", "up26_HLA-A", "up26_HLA-B", "up26_HLA-C", "up26_B2M", "up26_TAP1", "up26_CD274", "up26_GPNMB", "dn26_MKI67", "dn26_TOP2A", "res_HLA-C", "res_B2M", "res_CD274", "res_GPNMB", "res_MKI67"]
    print(cond_df[show_cols].to_string(index=False))

    print("\nThyroid Differentiation (TDS) & Epigenetic Targets Across ALL 22 Conditions:")
    tds_cols = ["label", "modality", "up26_PAX8", "up26_FOXE1", "up26_NKX2-1", "up26_SLC5A5", "up26_TG", "up26_TPO", "up26_TSHR", "res_THYROID_TDS", "res_MHC_I", "res_CHECKPOINTS", "res_CELL_CYCLE_PROLIF"]
    print(cond_df[tds_cols].to_string(index=False))
    print(f"\n[DONE] Saved all Study #3B Stage 2 outputs -> {OUT_DIR}")


if __name__ == "__main__":
    main()
