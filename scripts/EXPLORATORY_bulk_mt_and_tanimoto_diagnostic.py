#!/usr/bin/env python3
"""EXPLORATORY mechanistic diagnostics ($0 CPU-only, post-PRE-REGISTRATION III):
1. DepMap bulk vs Tahoe single-cell Source: composition across all 13 thyroid lines + A549 (Arm D vs T/M):
   mitochondrial (MT-*), ribosomal (RPL*/RPS*), and top-1000 overlap with Tahoe training controls.
2. Output length, 1,024-token truncation, up/down balance, and MT/ribosomal emission in:
   - A549 PRE-REGISTRATION III (720 generations across Arms T, M, D)
   - Thyroid full-142 GDSC2 runs (5,733 generations across 13 lines x 142 drugs + DMSO)
3. Per-drug predictors of the A549 Arm D vs Arm M drop (C1 = M - D on M1 across 24 drugs).
4. Chemical-space similarity (RDKit Morgan/ECFP4 radius-2 2048-bit Tanimoto) of all 142 thyroid GDSC2 drugs
   against Tahoe-100M, LINCS L1000, and sci-Plex 3, tested against repeat stability, S1 magnitude, and
   per-line/per-drug GDSC2 AUC correlation.

Strictly labelled EXPLORATORY; touches ZERO frozen files.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results/EXPLORATORY_mechanistic_diagnostics"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EXPECTED_FROZEN = {
    "scripts/score_cellgemma_outputs.py": "3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05",
    "data/genesets/preregistered_genesets_frozen.json": "e7b2bed870af05d13dae381d78db6eb7b9188204f25480b236ccd996b7f01176",
    "drug_panel.csv": "3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def verify_frozen() -> None:
    for rel, exp in EXPECTED_FROZEN.items():
        got = sha256_file(ROOT / rel)
        assert got == exp, f"Frozen hash mismatch for {rel}: {got} != {exp}"


def load_frozen_scorer():
    spec = importlib.util.spec_from_file_location("frozen_scorer", str(ROOT / "scripts/score_cellgemma_outputs.py"))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def is_mt(g: str) -> bool:
    return g.upper().startswith("MT-")


def is_ribo(g: str) -> bool:
    u = g.upper()
    return bool(re.match(r"^(RPL|RPS)\d", u)) or u in {"RPSA", "RPLP0", "RPLP1", "RPLP2"}


def jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return np.nan
    return len(a & b) / len(a | b)


def analyze_source_profiles() -> tuple[pd.DataFrame, dict]:
    ctl = json.loads((ROOT / "data/cellgemma_assets/controls_sample.json").read_text(encoding="utf-8"))
    uni = [g.upper() for g in ctl["tahoe"]["genes"]]
    cells = np.asarray([c["expression"] for c in ctl["tahoe"]["cells"]], dtype=np.float64)  # (100, 19720)
    assert cells.shape == (100, 19720)

    def topk_vec(vec: np.ndarray, k: int = 1000) -> list[str]:
        idx = [i for i in np.lexsort((np.array(uni, dtype=object), -vec)) if vec[i] > 0][:k]
        return [uni[i] for i in idx]

    # Tahoe 100 single-cell control profiles (A549)
    tahoe_top1000_sets = []
    tahoe_rows = []
    for ci in range(cells.shape[0]):
        s = topk_vec(cells[ci], 1000)
        tahoe_top1000_sets.append(set(s))
        tahoe_rows.append(
            dict(
                group="Tahoe_100_A549_ctrl",
                profile_id=f"tahoe_ctrl_{ci:03d}",
                cell_line="A549",
                n_source=len(s),
                mt_in_top10=sum(is_mt(g) for g in s[:10]),
                mt_in_top100=sum(is_mt(g) for g in s[:100]),
                mt_in_top1000=sum(is_mt(g) for g in s),
                ribo_in_top10=sum(is_ribo(g) for g in s[:10]),
                ribo_in_top100=sum(is_ribo(g) for g in s[:100]),
                ribo_in_top1000=sum(is_ribo(g) for g in s),
                top10_genes=" ".join(s[:10]),
            )
        )

    arm_m = json.loads((ROOT / "results/EXPLORATORY_input_shift/inputs/arm_M_profile.json").read_text(encoding="utf-8"))
    arm_d = json.loads((ROOT / "results/EXPLORATORY_input_shift/inputs/arm_D_profile.json").read_text(encoding="utf-8"))
    arm_m_set = set(g.upper() for g in arm_m["source"])
    arm_d_set = set(g.upper() for g in arm_d["source"])

    def profile_row(group: str, pid: str, line: str, src: list[str]) -> dict:
        su = [g.upper() for g in src]
        ss = set(su)
        j_t = float(np.mean([jaccard(ss, ts) for ts in tahoe_top1000_sets]))
        return dict(
            group=group,
            profile_id=pid,
            cell_line=line,
            n_source=len(su),
            mt_in_top10=sum(is_mt(g) for g in su[:10]),
            mt_in_top100=sum(is_mt(g) for g in su[:100]),
            mt_in_top1000=sum(is_mt(g) for g in su),
            ribo_in_top10=sum(is_ribo(g) for g in su[:10]),
            ribo_in_top100=sum(is_ribo(g) for g in su[:100]),
            ribo_in_top1000=sum(is_ribo(g) for g in su),
            jaccard_vs_arm_M=jaccard(ss, arm_m_set),
            jaccard_vs_arm_D=jaccard(ss, arm_d_set),
            mean_jaccard_vs_100_tahoe_ctrls=j_t,
            top10_genes=" ".join(su[:10]),
        )

    rows = [
        profile_row("A549_Arm_M", "arm_M", "A549", arm_m["source"]),
        profile_row("A549_Arm_D_DepMap", "ACH-000681", "A549", arm_d["source"]),
    ]

    # All 13 frozen thyroid DepMap inputs (read-only)
    thy_dir = ROOT / "data/processed/cellgemma_inputs_tahoe_scale"
    for fp in sorted(thy_dir.glob("ACH-*.json")):
        d = json.loads(fp.read_text(encoding="utf-8"))
        rows.append(profile_row("Thyroid_DepMap_13", d["model_id"], d["cell_line"], d["source"]))

    df_profiles = pd.DataFrame(rows)
    df_tahoe = pd.DataFrame(tahoe_rows)

    # Also compute mean pairwise Jaccard among the 100 Tahoe controls and among the 13 thyroid lines
    thy_sets = [set(g.upper() for g in json.loads(fp.read_text(encoding="utf-8"))["source"]) for fp in sorted(thy_dir.glob("ACH-*.json"))]
    thy_within = [jaccard(thy_sets[i], thy_sets[j]) for i in range(len(thy_sets)) for j in range(i + 1, len(thy_sets))]
    tahoe_within = [jaccard(tahoe_top1000_sets[i], tahoe_top1000_sets[j]) for i in range(25) for j in range(i + 1, 25)]

    summary = {
        "tahoe_100_controls_A549": {
            "mt_in_top10_mean": float(df_tahoe["mt_in_top10"].mean()),
            "mt_in_top100_mean": float(df_tahoe["mt_in_top100"].mean()),
            "mt_in_top1000_mean": float(df_tahoe["mt_in_top1000"].mean()),
            "ribo_in_top10_mean": float(df_tahoe["ribo_in_top10"].mean()),
            "ribo_in_top100_mean": float(df_tahoe["ribo_in_top100"].mean()),
            "ribo_in_top1000_mean": float(df_tahoe["ribo_in_top1000"].mean()),
            "within_25_pairwise_jaccard": float(np.mean(tahoe_within)),
        },
        "a549_arm_M": df_profiles[df_profiles["group"] == "A549_Arm_M"].iloc[0].to_dict(),
        "a549_arm_D_depmap": df_profiles[df_profiles["group"] == "A549_Arm_D_DepMap"].iloc[0].to_dict(),
        "thyroid_13_depmap_summary": {
            "mt_in_top10_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["mt_in_top10"].mean()),
            "mt_in_top10_min": int(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["mt_in_top10"].min()),
            "mt_in_top10_max": int(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["mt_in_top10"].max()),
            "mt_in_top100_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["mt_in_top100"].mean()),
            "mt_in_top1000_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["mt_in_top1000"].mean()),
            "ribo_in_top10_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["ribo_in_top10"].mean()),
            "ribo_in_top100_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["ribo_in_top100"].mean()),
            "ribo_in_top1000_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["ribo_in_top1000"].mean()),
            "jaccard_vs_arm_M_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["jaccard_vs_arm_M"].mean()),
            "jaccard_vs_arm_D_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["jaccard_vs_arm_D"].mean()),
            "mean_jaccard_vs_100_tahoe_ctrls_mean": float(df_profiles[df_profiles["group"] == "Thyroid_DepMap_13"]["mean_jaccard_vs_100_tahoe_ctrls"].mean()),
            "within_thyroid13_pairwise_jaccard": float(np.mean(thy_within)),
        },
    }
    return df_profiles, summary


def parse_output_composition(raw_text: str, scorer) -> dict:
    up, dn = scorer.parse(raw_text)
    toks = str(raw_text).strip().split() if isinstance(raw_text, str) else []
    n_tot = len(up) + len(dn)
    up_k = up[:100]
    dn_k = dn[:100]
    # Check ordering: where do + and - appear in the raw token sequence?
    signed = [t for t in toks if len(t) > 1 and t[0] in "+-"]
    n_s = len(signed)
    if n_s >= 10:
        first_half_up = sum(t[0] == "+" for t in signed[: n_s // 2]) / (n_s // 2)
        second_half_up = sum(t[0] == "+" for t in signed[n_s // 2 :]) / (n_s - n_s // 2)
    else:
        first_half_up = np.nan
        second_half_up = np.nan
    return dict(
        n_up=len(up),
        n_down=len(dn),
        n_total_unique=n_tot,
        up_frac=len(up) / n_tot if n_tot > 0 else np.nan,
        first_half_up_frac=first_half_up,
        second_half_up_frac=second_half_up,
        mt_up_top100=sum(is_mt(g) for g in up_k),
        mt_dn_top100=sum(is_mt(g) for g in dn_k),
        mt_up_all=sum(is_mt(g) for g in up),
        mt_dn_all=sum(is_mt(g) for g in dn),
        ribo_up_top100=sum(is_ribo(g) for g in up_k),
        ribo_dn_top100=sum(is_ribo(g) for g in dn_k),
        death_up_top100=sum(g in scorer.DEATH for g in up_k),
        death_dn_top100=sum(g in scorer.DEATH for g in dn_k),
        prol_up_top100=sum(g in scorer.PROL for g in up_k),
        prol_dn_top100=sum(g in scorer.PROL for g in dn_k),
    )


def analyze_outputs_and_c1_drivers(scorer) -> tuple[dict, pd.DataFrame]:
    # 1. A549 720 generations
    raw_a = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv")
    comp_a = pd.DataFrame([parse_output_composition(t, scorer) for t in raw_a["raw_text"]])
    a_df = pd.concat([raw_a[["arm", "tahoe_drug", "new_tokens", "finished_eos"]], comp_a], axis=1)
    a_df["truncated"] = (~a_df["finished_eos"].astype(bool)).astype(int)

    a_arm_summary = {}
    for arm, g in a_df.groupby("arm"):
        a_arm_summary[arm] = {
            "n_gen": int(len(g)),
            "trunc_rate": float(g["truncated"].mean()),
            "new_tokens_mean": float(g["new_tokens"].mean()),
            "n_up_mean": float(g["n_up"].mean()),
            "n_down_mean": float(g["n_down"].mean()),
            "n_total_unique_mean": float(g["n_total_unique"].mean()),
            "up_frac_mean": float(g["up_frac"].mean()),
            "first_half_up_frac": float(g["first_half_up_frac"].mean()),
            "second_half_up_frac": float(g["second_half_up_frac"].mean()),
            "mt_up_top100_mean": float(g["mt_up_top100"].mean()),
            "mt_dn_top100_mean": float(g["mt_dn_top100"].mean()),
            "mt_dn_all_mean": float(g["mt_dn_all"].mean()),
            "ribo_up_top100_mean": float(g["ribo_up_top100"].mean()),
            "ribo_dn_top100_mean": float(g["ribo_dn_top100"].mean()),
            "death_hits_top100_mean": float((g["death_up_top100"] + g["death_dn_top100"]).mean()),
            "prol_hits_top100_mean": float((g["prol_up_top100"] + g["prol_dn_top100"]).mean()),
        }

    # 2. Thyroid full-142 generations (tierA + rest)
    raw_t1 = pd.read_csv(ROOT / "results/tierA_runpod/cellgemma_raw_outputs.csv")
    raw_t2 = pd.read_csv(ROOT / "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv")
    raw_t = pd.concat([raw_t1, raw_t2], ignore_index=True)
    # Exclude DMSO rows for drug stats (keep separate count)
    raw_t_drugs = raw_t[raw_t["drug_name"].astype(str) != "DMSO"].copy()
    comp_t = pd.DataFrame([parse_output_composition(t, scorer) for t in raw_t_drugs["raw_text"]])
    t_df = pd.concat(
        [raw_t_drugs[["model_id", "cell_line", "drug_id", "drug_name", "new_tokens", "finished_eos"]].reset_index(drop=True), comp_t],
        axis=1,
    )
    t_df["truncated"] = (~t_df["finished_eos"].astype(bool)).astype(int)

    thy_summary = {
        "n_gen_drugs": int(len(t_df)),
        "trunc_rate": float(t_df["truncated"].mean()),
        "new_tokens_mean": float(t_df["new_tokens"].mean()),
        "n_up_mean": float(t_df["n_up"].mean()),
        "n_down_mean": float(t_df["n_down"].mean()),
        "n_total_unique_mean": float(t_df["n_total_unique"].mean()),
        "up_frac_mean": float(t_df["up_frac"].mean()),
        "first_half_up_frac": float(t_df["first_half_up_frac"].mean()),
        "second_half_up_frac": float(t_df["second_half_up_frac"].mean()),
        "mt_up_top100_mean": float(t_df["mt_up_top100"].mean()),
        "mt_dn_top100_mean": float(t_df["mt_dn_top100"].mean()),
        "mt_dn_all_mean": float(t_df["mt_dn_all"].mean()),
        "ribo_up_top100_mean": float(t_df["ribo_up_top100"].mean()),
        "ribo_dn_top100_mean": float(t_df["ribo_dn_top100"].mean()),
        "death_hits_top100_mean": float((t_df["death_up_top100"] + t_df["death_dn_top100"]).mean()),
        "prol_hits_top100_mean": float((t_df["prol_up_top100"] + t_df["prol_dn_top100"]).mean()),
    }

    # 3. Explain per-drug C1 = M - D drop on A549 (24 drugs)
    per_drug = pd.read_csv(ROOT / "results/EXPLORATORY_input_shift/analysis/EXPLORATORY_per_drug_metrics.csv")
    truth = pd.read_parquet(ROOT / "results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet")
    arm_m_set = set(g.upper() for g in json.loads((ROOT / "results/EXPLORATORY_input_shift/inputs/arm_M_profile.json").read_text())["source"])
    arm_d_set = set(g.upper() for g in json.loads((ROOT / "results/EXPLORATORY_input_shift/inputs/arm_D_profile.json").read_text())["source"])

    t_rows = []
    for tdrug, g in truth.groupby("tahoe_drug"):
        sig = g[g["padj"].notna() & (g["padj"] < 0.05) & g["log2FoldChange"].notna()]
        sig_genes = set(sig["gene_upper"])
        t_rows.append(
            dict(
                tahoe_drug=tdrug,
                n_sig_de=int(len(sig)),
                n_sig_up=int((sig["log2FoldChange"] > 0).sum()),
                n_sig_dn=int((sig["log2FoldChange"] < 0).sum()),
                median_abs_lfc_sig=float(sig["log2FoldChange"].abs().median()) if len(sig) else np.nan,
                sig_in_arm_M_frac=len(sig_genes & arm_m_set) / len(sig_genes) if len(sig_genes) else np.nan,
                sig_in_arm_D_frac=len(sig_genes & arm_d_set) / len(sig_genes) if len(sig_genes) else np.nan,
            )
        )
    truth_stats = pd.DataFrame(t_rows)

    arm_d_stats = (
        a_df[a_df["arm"] == "D"]
        .groupby("tahoe_drug", as_index=False)
        .agg(
            D_trunc=("truncated", "mean"),
            D_n_total=("n_total_unique", "mean"),
            D_mt_dn_top100=("mt_dn_top100", "mean"),
            D_mt_up_top100=("mt_up_top100", "mean"),
            D_ribo_top100=("ribo_up_top100", "mean"),
        )
    )
    arm_m_stats = (
        a_df[a_df["arm"] == "M"]
        .groupby("tahoe_drug", as_index=False)
        .agg(
            M_trunc=("truncated", "mean"),
            M_n_total=("n_total_unique", "mean"),
            M_mt_dn_top100=("mt_dn_top100", "mean"),
        )
    )

    c1_tbl = (
        per_drug.merge(truth_stats, on="tahoe_drug", how="left")
        .merge(arm_d_stats, on="tahoe_drug", how="left")
        .merge(arm_m_stats, on="tahoe_drug", how="left")
    )
    c1_tbl["delta_trunc_D_minus_M"] = c1_tbl["D_trunc"] - c1_tbl["M_trunc"]
    c1_tbl["delta_mt_dn_D_minus_M"] = c1_tbl["D_mt_dn_top100"] - c1_tbl["M_mt_dn_top100"]
    c1_tbl["delta_sig_in_source_M_minus_D"] = c1_tbl["sig_in_arm_M_frac"] - c1_tbl["sig_in_arm_D_frac"]

    c1_corrs = {}
    y = c1_tbl["diff_C1_M1"].to_numpy(float)
    for col in [
        "n_sig_de",
        "median_abs_lfc_sig",
        "G_M1",
        "M_M1",
        "sig_in_arm_M_frac",
        "sig_in_arm_D_frac",
        "delta_sig_in_source_M_minus_D",
        "D_mt_dn_top100",
        "delta_mt_dn_D_minus_M",
        "delta_trunc_D_minus_M",
        "D_n_total",
    ]:
        x = c1_tbl[col].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        r = spearmanr(x[ok], y[ok])
        c1_corrs[col] = {"rho": float(r.statistic), "p_two_sided": float(r.pvalue)}

    return {"a549_by_arm": a_arm_summary, "thyroid_full142": thy_summary, "c1_drop_correlates_24drugs": c1_corrs}, c1_tbl


def analyze_chemical_tanimoto(scorer) -> tuple[pd.DataFrame, dict]:
    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    def smiles_to_fp(smi):
        if not isinstance(smi, str) or not smi.strip() or smi.strip() == "-666":
            return None
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return None
        frags = Chem.GetMolFrags(m, asMols=True)
        f = max(frags, key=lambda x: x.GetNumHeavyAtoms())
        return fpgen.GetFingerprint(f)

    # Build reference Morgan fingerprints for Tahoe, L1000, and sci-Plex 3
    ref_fps = {"tahoe": [], "l1000": [], "sciplex3": []}
    ref_names = {"tahoe": [], "l1000": [], "sciplex3": []}

    t_meta = pd.read_parquet(ROOT / "data/seen_sets/tahoe_drug_metadata.parquet")
    t_meta = t_meta[t_meta["drug"] != "DMSO_TF"]
    for _, r in t_meta.iterrows():
        fp = smiles_to_fp(r["canonical_smiles"])
        if fp is not None:
            ref_fps["tahoe"].append(fp)
            ref_names["tahoe"].append(str(r["drug"]))

    for fn in ["l1000_p1_pert_info.txt.gz", "l1000_p2_pert_info.txt.gz"]:
        df = pd.read_csv(ROOT / "data/seen_sets" / fn, sep="\t", dtype=str)
        df = df[df["pert_type"] == "trt_cp"].drop_duplicates("canonical_smiles")
        for _, r in df.iterrows():
            fp = smiles_to_fp(r.get("canonical_smiles"))
            if fp is not None:
                ref_fps["l1000"].append(fp)
                ref_names["l1000"].append(str(r.get("pert_iname", "")))

    sc = pd.read_csv(ROOT / "data/seen_sets/sciplex3_hash_meta.txt.gz", sep="\t", dtype=str)
    sc = sc[(sc["vehicle"] != "TRUE") & sc["SMILES"].notna()].drop_duplicates("name")
    for _, r in sc.iterrows():
        fp = smiles_to_fp(r["SMILES"])
        if fp is not None:
            ref_fps["sciplex3"].append(fp)
            ref_names["sciplex3"].append(str(r["name"]))

    # Load 142 GDSC2 drugs from drug_panel.csv
    panel = pd.read_csv(ROOT / "drug_panel.csv")
    panel = panel[panel["gdsc_dataset"] == "GDSC2"].copy()

    # Load full-142 thyroid per-condition scores + GDSC sensitivity
    cond = pd.read_csv(ROOT / "results/full142_combined/scores_per_condition.csv")
    cond = cond[cond["drug_name"].astype(str) != "DMSO"].copy()
    cond["drug_id"] = cond["drug_id"].astype(int)
    gdsc_tidy = pd.read_csv(ROOT / "data/processed/gdsc85_thyroid13_panel158_sensitivity_tidy.csv")
    gdsc_tidy = gdsc_tidy[(gdsc_tidy["dataset"] == "GDSC2") & (gdsc_tidy["has_curve"] == 1)].copy()

    # Compute R=3 top-100 output Jaccard stability per (line, drug) from raw outputs
    raw_t = pd.concat(
        [
            pd.read_csv(ROOT / "results/tierA_runpod/cellgemma_raw_outputs.csv"),
            pd.read_csv(ROOT / "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"),
        ],
        ignore_index=True,
    )
    raw_t = raw_t[raw_t["drug_name"].astype(str) != "DMSO"].copy()
    top100_sets = {}
    for _, r in raw_t.iterrows():
        up, dn = scorer.parse(r["raw_text"])
        s = {f"+{g}" for g in up[:100]} | {f"-{g}" for g in dn[:100]}
        top100_sets.setdefault((r["model_id"], int(r["drug_id"])), []).append(s)

    stab_rows = []
    for (mid, did), sets in top100_sets.items():
        if len(sets) >= 2:
            js = [jaccard(sets[i], sets[j]) for i in range(len(sets)) for j in range(i + 1, len(sets))]
            stab_rows.append(dict(model_id=mid, drug_id=did, rep_jaccard_top100=float(np.nanmean(js))))
    stab_df = pd.DataFrame(stab_rows)

    cond = cond.merge(stab_df, on=["model_id", "drug_id"], how="left")
    cond_drug = (
        cond.groupby("drug_id", as_index=False)
        .agg(
            mean_S1=("S1", "mean"),
            abs_mean_S1=("S1", lambda x: float(abs(np.nanmean(x)))),
            mean_S1_sd=("S1_sd", "mean"),
            mean_rep_jaccard=("rep_jaccard_top100", "mean"),
            mean_S_len=("S_len", "mean"),
            mean_trunc=("frac_truncated", "mean"),
        )
        .rename(columns={"drug_id": "gdsc_drug_id"})
    )

    gdsc_drug = (
        gdsc_tidy.groupby("gdsc_drug_id", as_index=False)
        .agg(mean_thyroid_AUC=("AUC", "mean"))
    )

    # Also compute per-drug within-drug (across 13 lines) Spearman(S1, AUC)
    m_pair = cond.merge(
        gdsc_tidy[["depmap_model_id", "gdsc_drug_id", "AUC"]],
        left_on=["model_id", "drug_id"],
        right_on=["depmap_model_id", "gdsc_drug_id"],
        how="inner",
    )
    wd_rows = []
    for did, g in m_pair.groupby("gdsc_drug_id"):
        g = g.dropna(subset=["S1", "AUC"])
        if len(g) >= 5 and g["S1"].std() > 0 and g["AUC"].std() > 0:
            wd_rows.append(dict(gdsc_drug_id=int(did), within_drug_rho=float(spearmanr(g["S1"], g["AUC"]).statistic)))
        else:
            wd_rows.append(dict(gdsc_drug_id=int(did), within_drug_rho=np.nan))
    wd_df = pd.DataFrame(wd_rows)

    # Tanimoto per drug
    tan_rows = []
    for _, r in panel.iterrows():
        fp = smiles_to_fp(r["smiles"])
        row = dict(
            gdsc_drug_id=int(r["gdsc_drug_id"]),
            drug_name=str(r["drug_name"]),
            pathway_group=str(r["pathway_group"]),
            seen_tier=str(r["seen_tier"]),
            gdsc_max_conc_uM=float(r["gdsc_max_conc_uM"]) if pd.notna(r["gdsc_max_conc_uM"]) else np.nan,
        )
        for src in ("tahoe", "l1000", "sciplex3"):
            if fp is not None and ref_fps[src]:
                sims = DataStructs.BulkTanimotoSimilarity(fp, ref_fps[src])
                bi = int(np.argmax(sims))
                row[f"max_tan_{src}"] = float(sims[bi])
                row[f"nearest_{src}"] = ref_names[src][bi]
            else:
                row[f"max_tan_{src}"] = np.nan
                row[f"nearest_{src}"] = ""
        row["max_tan_singlecell"] = float(np.nanmax([row["max_tan_tahoe"], row["max_tan_sciplex3"]]))
        row["max_tan_any"] = float(np.nanmax([row["max_tan_tahoe"], row["max_tan_l1000"], row["max_tan_sciplex3"]]))
        tan_rows.append(row)

    tan_df = (
        pd.DataFrame(tan_rows)
        .merge(cond_drug, on="gdsc_drug_id", how="left")
        .merge(gdsc_drug, on="gdsc_drug_id", how="left")
        .merge(wd_df, on="gdsc_drug_id", how="left")
    )

    # Stratify per-line Spearman(S1, AUC) by Tanimoto similarity bins (exact/near >= 0.85, moderate 0.4-0.85, novel < 0.4)
    def bin_tan(v: float) -> str:
        if not np.isfinite(v):
            return "missing"
        if v >= 0.85:
            return "exact_or_near (>=0.85)"
        if v >= 0.40:
            return "moderate_analog (0.40-0.85)"
        return "structurally_novel (<0.40)"

    tan_df["tan_any_bin"] = tan_df["max_tan_any"].map(bin_tan)
    tan_df["tan_tahoe_bin"] = tan_df["max_tan_tahoe"].map(bin_tan)

    m_pair_tan = m_pair.merge(tan_df[["gdsc_drug_id", "tan_any_bin", "tan_tahoe_bin", "max_tan_any", "max_tan_tahoe"]], on="gdsc_drug_id", how="left")
    strat_results = {}
    for col_bin in ("tan_any_bin", "tan_tahoe_bin"):
        strat_results[col_bin] = {}
        for bname, g in m_pair_tan.groupby(col_bin):
            n_drugs = int(g["gdsc_drug_id"].nunique())
            line_rhos = []
            for lid, gl in g.groupby("model_id"):
                gl = gl.dropna(subset=["S1", "AUC"])
                if len(gl) >= 5 and gl["S1"].std() > 0 and gl["AUC"].std() > 0:
                    line_rhos.append(float(spearmanr(gl["S1"], gl["AUC"]).statistic))
            strat_results[col_bin][bname] = {
                "n_drugs": n_drugs,
                "mean_per_line_rho": float(np.mean(line_rhos)) if line_rhos else np.nan,
                "n_lines_negative": int(sum(r < 0 for r in line_rhos)),
                "n_lines_eval": len(line_rhos),
                "mean_rep_jaccard": float(tan_df.loc[tan_df[col_bin] == bname, "mean_rep_jaccard"].mean()),
                "mean_S1_sd": float(tan_df.loc[tan_df[col_bin] == bname, "mean_S1_sd"].mean()),
                "mean_abs_S1": float(tan_df.loc[tan_df[col_bin] == bname, "abs_mean_S1"].mean()),
            }

    tan_corrs = {}
    for xcol in ("max_tan_tahoe", "max_tan_any"):
        tan_corrs[xcol] = {}
        for ycol in ("mean_rep_jaccard", "mean_S1_sd", "abs_mean_S1", "mean_S_len", "within_drug_rho"):
            sub = tan_df[[xcol, ycol]].dropna()
            res = spearmanr(sub[xcol], sub[ycol])
            tan_corrs[xcol][ycol] = {"n": int(len(sub)), "rho": float(res.statistic), "p_two_sided": float(res.pvalue)}

    summary = {
        "n_ref_fps": {k: len(v) for k, v in ref_fps.items()},
        "n_panel_gdsc2_drugs": int(len(tan_df)),
        "tanimoto_correlations": tan_corrs,
        "stratified_by_tanimoto": strat_results,
    }
    return tan_df, summary


def main() -> None:
    verify_frozen()
    scorer = load_frozen_scorer()

    df_profiles, src_summary = analyze_source_profiles()
    out_summary, c1_tbl = analyze_outputs_and_c1_drivers(scorer)
    tan_df, tan_summary = analyze_chemical_tanimoto(scorer)

    df_profiles.to_csv(OUT_DIR / "EXPLORATORY_source_profile_mt_ribo.csv", index=False)
    c1_tbl.to_csv(OUT_DIR / "EXPLORATORY_a549_c1_drop_diagnostics.csv", index=False)
    tan_df.to_csv(OUT_DIR / "EXPLORATORY_thyroid142_tanimoto_diagnostics.csv", index=False)

    full_summary = {
        "label": "EXPLORATORY mechanistic diagnostics ($0 CPU-only; not pre-registered)",
        "source_profiles": src_summary,
        "output_composition_and_c1_drivers": out_summary,
        "chemical_tanimoto": tan_summary,
    }
    (OUT_DIR / "EXPLORATORY_mechanistic_summary.json").write_text(
        json.dumps(full_summary, indent=1) + "\n", encoding="utf-8"
    )
    print(json.dumps(full_summary, indent=1))


if __name__ == "__main__":
    main()
