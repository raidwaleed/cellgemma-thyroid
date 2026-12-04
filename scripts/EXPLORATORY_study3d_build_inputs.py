#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3D — STEP 1 (CPU-only, $0.00):
Build Real-Human-Patient CellGemma Follow-Up Prompts (242 bf16 generations,
<= $0.60 Runpod A100 cap, explicitly approved by Raidh Shaaz Waleed):

  Arm 1 (52 gens — FDA CDK4/6i Class Head-to-Head in 13 Real ATCs):
    DRUG_Abemaciclib, DRUG_Ribociclib (5.0 uM) paired directly against
    Study #3B DRUG_Palbociclib & DRUG_DMSO on the EXACT same 13 ATCs!
  Arm 2 (104 gens — Triple-Lock Epigenetic & MAPK/CDK4/6 Combos in 13 Real ATCs):
    COMBO_Tazemetostat_Decitabine_Vorinostat (PRC2i + DNMT1i + HDACi)
    COMBO_Dabrafenib_Trametinib_Tazemetostat (BRAF + MEK + EZH2i)
    COMBO_Palbociclib_Trametinib (CDK4/6i + MEKi)
    COMBO_Palbociclib_Dabrafenib_Trametinib (BRAF + MEK + CDK4/6i)
  Arm 3 (60 gens — Real Healthy Human Normal Thyroid Safety Controls):
    5 Primary Normal Thyroid Epithelial patients (NORM03/07/18/19/20, GSE193581)
    x 6 key conditions (DMSO, Palbociclib, Abemaciclib, Palbo+Taz, Dab+Tram,
    Taz+Decit+Vorin) -> direct ATC vs Healthy Thyroid safety specificity test!
  Arm 4 (26 gens — Dual PRC1+PRC2 Polycomb Lock Genetic Test in 13 Real ATCs):
    KO_CBX2_EZH2 (k562 CRISPRi dual knockdown) directly testing Study #3A's
    #1 CBX2 PRC1 + EZH2 PRC2 dual lock & Study #3C's KO_EZH2 EMT flag!

Zero bulk-to-single-cell domain shift: every Normal & ATC patient profile is
pseudobulked directly from raw single-cell UMI counts and normalized to exact
Table M.4 target library depths (tahoe=1,543; k562=12,142).
"""

from __future__ import annotations

import gzip
import json
import sys
import tarfile
import time
import zlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import SCRATCH_GEO
from scripts.EXPLORATORY_study3b_build_inputs import (
    DECODER_DIR,
    DRUG_SMILES as BASE_SMILES,
    PREAMBLE,
    TARGET_DEPTHS,
    load_13_real_atc_pseudobulks,
    sha256_file,
    topk_genes,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import PRIMARY_COHORT

SCRATCH_ROOT = SCRATCH_GEO.parent
STAGING_DIR = SCRATCH_ROOT / "study3d_runpod_staging"
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3d_class_safety_combos"

# Verified RDKit canonical isomeric SMILES (PubChem CID cross-checked)
DRUG_SMILES: dict[str, tuple[str, int]] = {
    **BASE_SMILES,
    "Abemaciclib": ("CCN1CCN(Cc2ccc(Nc3ncc(F)c(-c4cc(F)c5nc(C)n(C(C)C)c5c4)n3)nc2)CC1", 46220502),
    "Ribociclib": ("CN(C)C(=O)c1cc2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n1C1CCCC1", 44631912),
}


def load_5_real_normal_thyroid_pseudobulks() -> tuple[dict[str, dict[str, float]], list[dict[str, Any]]]:
    """Streams raw UMI counts across ALL annotated Normal thyroid epithelial cells (5 patients, GSE193581)."""
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    norm_specs = [sp for sp in PRIMARY_COHORT if sp["group"] == "Normal"]
    assert len(norm_specs) == 5

    counts: dict[str, dict[str, float]] = {}
    meta: list[dict[str, Any]] = []
    print("\n=== Streaming 5 GSE193581 Primary Healthy Normal Thyroid Epithelial Patients ===", flush=True)
    for sp in norm_specs:
        t0 = time.time()
        pid = sp["patient_id"]
        src = sp.get("source_sample", pid)
        tct = sp["target_celltype"]
        fpath = SCRATCH_GEO / "raw" / sp["umi_file"]
        gcounts: dict[str, float] = {}
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")
            bc_sample = ann["sample ID"].reindex(raw_bcs).values
            bc_ct = ann["celltype"].reindex(raw_bcs).values
            cols = np.array(
                [i for i, (s, c) in enumerate(zip(bc_sample, bc_ct)) if s == src and c == tct],
                dtype=np.int32,
            )
            assert len(cols) >= 20, f"Low normal thyrocytes for {pid}: {len(cols)}"
            tot_umi = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab].upper()
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                s = int(vals[cols].sum())
                if s > 0:
                    gcounts[gsym] = gcounts.get(gsym, 0.0) + float(s)
                    tot_umi += s
        counts[pid] = gcounts
        meta.append({
            "patient_id": pid,
            "hospital_cohort": "GSE193581_NormalThyroid",
            "tissue_group": "Normal",
            "n_malignant_cells": int(len(cols)),
            "total_raw_umi": int(tot_umi),
            "n_expressed_genes_raw": int(len(gcounts)),
        })
        print(f"  {pid:8s}: {len(cols):4d} normal thyrocytes | {tot_umi:10,d} raw UMI | {len(gcounts):5d} genes ({time.time()-t0:.1f}s)", flush=True)
    return counts, meta


def make_drug_cond(cid: str, label: str, names: list[str], conc: float, rationale: str, target_group: str) -> dict[str, Any]:
    blocks = []
    cids = []
    for nm in names:
        smi, pc = DRUG_SMILES[nm]
        blocks.append(f"Drug name: {nm}\nDrug SMILES: {smi}\nConcentration: {conc:g} uM")
        cids.append(pc)
    return {
        "cond_id": cid,
        "label": label,
        "modality": "drug_combo" if len(names) > 1 else "small_molecule",
        "decoder": "tahoe",
        "is_combo": len(names) > 1,
        "perturbation_text": "\n".join(blocks),
        "rationale": rationale,
        "pubchem_cids": cids,
        "batch_group": "short",
        "target_group": target_group,
    }


def main() -> None:
    STAGING_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    kg = json.load(open(DECODER_DIR / "kg_sentences.json", encoding="utf-8"))
    s3b_npz_path = SCRATCH_ROOT / "study3b_runpod_staging" / "study3b_patient_baselines.npz"
    s3b_man_path = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic" / "EXPLORATORY_study3b_grid_manifest.json"
    if s3b_npz_path.exists() and s3b_man_path.exists():
        s3b_npz = np.load(s3b_npz_path, allow_pickle=True)
        atc_meta = json.loads(s3b_man_path.read_text(encoding="utf-8"))["patients"]
        atc_counts = None
        print("=== Reusing verified Study #3B 13-ATC exact Table M.4 baselines (instant!) ===", flush=True)
    else:
        s3b_npz = None
        atc_counts, atc_meta = load_13_real_atc_pseudobulks()
    for pm in atc_meta:
        pm["tissue_group"] = "ATC"
    norm_counts, norm_meta = load_5_real_normal_thyroid_pseudobulks()

    all_meta = atc_meta + norm_meta
    assert len(all_meta) == 18

    # Build exact Table M.4 normalized profiles for tahoe (all 18 patients) and k562 (13 ATCs)
    dec_meta: dict[str, Any] = {}
    npz_payload: dict[str, Any] = {}
    patient_prompts_by_dec: dict[str, dict[str, tuple[str, str]]] = {}

    print("\n=== Building Exact Table M.4 Library-Depth-Normalized Profiles (18 Real Human Patients) ===", flush=True)
    for ds in ("tahoe", "k562"):
        depth = TARGET_DEPTHS[ds]
        md_raw = json.load(open(DECODER_DIR / "decoders" / ds / "mean_delta_global.json", encoding="utf-8"))
        genes = [g.upper() for g in md_raw.keys()]
        dvec = np.array([float(md_raw[k]) for k in md_raw.keys()], dtype=np.float32)
        g_to_idx = {g: i for i, g in enumerate(genes)}
        npz_payload[f"{ds}__genes"] = np.array(genes, dtype=object)
        npz_payload[f"{ds}__mean_delta"] = dvec
        patient_prompts_by_dec[ds] = {}

        sub_meta = all_meta if ds == "tahoe" else atc_meta
        for pm in sub_meta:
            pid = pm["patient_id"]
            if pm["tissue_group"] == "ATC" and s3b_npz is not None:
                ctrl = s3b_npz[f"{ds}__{pid}__ctrl"].astype(np.float32)
                base = s3b_npz[f"{ds}__{pid}__base"].astype(np.float32)
            else:
                raw = norm_counts[pid] if pm["tissue_group"] == "Normal" else atc_counts[pid]
                vec = np.zeros(len(genes), dtype=np.float64)
                for g, cnt in raw.items():
                    idx = g_to_idx.get(g)
                    if idx is not None:
                        vec[idx] += cnt
                tot = float(vec.sum())
                assert tot > 0, f"Zero UMI overlap for {pid} in {ds}"
                ctrl = np.log1p(vec / tot * depth).astype(np.float32)
                base = np.maximum(0.0, ctrl + dvec).astype(np.float32)
            chk_sum = float(np.expm1(ctrl.astype(np.float64)).sum())
            assert abs(chk_sum - depth) / depth < 1e-4

            src_str = topk_genes(ctrl, genes, k=1000)
            mg_str = topk_genes(base, genes, k=1000)
            patient_prompts_by_dec[ds][pid] = (src_str, mg_str)
            npz_payload[f"{ds}__{pid}__ctrl"] = ctrl
            npz_payload[f"{ds}__{pid}__base"] = base
        dec_meta[ds] = {"n_genes": len(genes), "target_depth": depth, "n_patients": len(sub_meta)}
        print(f"  {ds:6s}: depth={depth:7.1f} | n_genes={len(genes):5d} | patients={len(sub_meta)}", flush=True)

    baselines_npz = STAGING_DIR / "study3d_patient_baselines.npz"
    np.savez_compressed(baselines_npz, **npz_payload)

    # Build targeted 242-generation condition plan
    cond_specs: list[dict[str, Any]] = [
        # Arm 1: FDA CDK4/6i class head-to-head in 13 ATCs (52 gens)
        make_drug_cond("DRUG_Abemaciclib", "Abemaciclib", ["Abemaciclib"], 5.0, "FDA CDK4/6i #2 head-to-head vs Palbociclib in 13 ATCs", "ATC"),
        make_drug_cond("DRUG_Ribociclib", "Ribociclib", ["Ribociclib"], 5.0, "FDA CDK4/6i #3 head-to-head vs Palbociclib in 13 ATCs", "ATC"),
        # Arm 2: Triple-Lock Epigenetic & Clinical MAPK/CDK4/6 Combos in 13 ATCs (104 gens)
        make_drug_cond(
            "COMBO_Tazemetostat_Decitabine_Vorinostat", "Taz+Decit+Vorin",
            ["Tazemetostat", "Decitabine", "Vorinostat"], 5.0,
            "Triple Epigenetic Lock Breaker (EZH2i + DNMT1i + HDACi) targeting Study #3A PAX8 triple lock", "ATC",
        ),
        make_drug_cond(
            "COMBO_Dabrafenib_Trametinib_Tazemetostat", "Dab+Tram+Taz",
            ["Dabrafenib", "Trametinib", "Tazemetostat"], 5.0,
            "BRAF+MEK + EZH2i clinical redifferentiation triple therapy", "ATC",
        ),
        make_drug_cond(
            "COMBO_Palbociclib_Trametinib", "Palbo+Tram",
            ["Palbociclib", "Trametinib"], 5.0,
            "CDK4/6i + MEKi synergy test (pan-MHC-I + oncogenic suppression)", "ATC",
        ),
        make_drug_cond(
            "COMBO_Palbociclib_Dabrafenib_Trametinib", "Palbo+Dab+Tram",
            ["Palbociclib", "Dabrafenib", "Trametinib"], 5.0,
            "ATC standard-of-care BRAF+MEK + Palbociclib immune-priming triple", "ATC",
        ),
        # Arm 3: 5 Healthy Human Normal Thyroid Safety Controls (60 gens)
        make_drug_cond("DRUG_DMSO", "DMSO", ["DMSO"], 0.05, "Normal healthy thyroid vehicle control", "Normal"),
        make_drug_cond("DRUG_Palbociclib", "Palbociclib", ["Palbociclib"], 5.0, "Normal healthy thyroid safety specificity test for Palbociclib", "Normal"),
        make_drug_cond("DRUG_Abemaciclib", "Abemaciclib", ["Abemaciclib"], 5.0, "Normal healthy thyroid safety specificity test for Abemaciclib", "Normal"),
        make_drug_cond("COMBO_Palbociclib_Tazemetostat", "Palbo+Taz", ["Palbociclib", "Tazemetostat"], 5.0, "Normal healthy thyroid safety check for Palbo+Taz", "Normal"),
        make_drug_cond("COMBO_Dabrafenib_Trametinib", "Dab+Tram", ["Dabrafenib", "Trametinib"], 5.0, "Normal healthy thyroid safety check for Dab+Tram", "Normal"),
        make_drug_cond(
            "COMBO_Tazemetostat_Decitabine_Vorinostat", "Taz+Decit+Vorin",
            ["Tazemetostat", "Decitabine", "Vorinostat"], 5.0,
            "Normal healthy thyroid safety check for Triple Epigenetic combo", "Normal",
        ),
        # Arm 4: Dual PRC1+PRC2 Genetic Lock Test in 13 ATCs (26 gens)
        {
            "cond_id": "KO_CBX2_EZH2",
            "label": "CBX2+EZH2 KO",
            "modality": "crispri_combo",
            "decoder": "k562",
            "is_combo": True,
            "perturbation_text": f"Gene knockdown: {kg['CBX2'].strip()}\nGene knockdown: {kg['EZH2'].strip()}",
            "rationale": "Dual PRC1 (CBX2) + PRC2 (EZH2) genetic knockdown testing Study #3A dual Polycomb lock & KO_EZH2 EMT flag",
            "target_genes": ["CBX2", "EZH2"],
            "batch_group": "long",
            "target_group": "ATC",
        },
    ]

    REPS = 2
    BASE_SEED = 20261209
    prompts: list[dict[str, Any]] = []
    for rep in range(REPS):
        for cond in cond_specs:
            ds = cond["decoder"]
            p_list = atc_meta if cond["target_group"] == "ATC" else norm_meta
            for pm in p_list:
                pid = pm["patient_id"]
                src_str, mg_str = patient_prompts_by_dec[ds][pid]
                prompt_text = (
                    f"{PREAMBLE}\n\n"
                    f"{cond['perturbation_text']}\n\n"
                    f"Source: {src_str}\n\n"
                    f"Mean Global prediction: {mg_str}\n"
                    f"Target: "
                )
                row_id = f"{pid}__{cond['cond_id']}__r{rep}"
                seed = zlib.crc32(f"{BASE_SEED}|{row_id}".encode()) & 0x7FFFFFFF
                prompts.append({
                    "row_id": row_id,
                    "patient_id": pid,
                    "hospital_cohort": pm["hospital_cohort"],
                    "cond_id": cond["cond_id"],
                    "label": cond["label"],
                    "modality": cond["modality"],
                    "decoder": ds,
                    "is_combo": int(cond["is_combo"]),
                    "rep": rep,
                    "seed": seed,
                    "batch_group": cond["batch_group"],
                    "prompt_chars": len(prompt_text),
                    "prompt": prompt_text,
                })

    assert len(prompts) == 242, f"Expected 242 prompts, got {len(prompts)}"
    grp_order = {"short": 0, "medium": 1, "long": 2}
    prompts.sort(key=lambda r: (grp_order[r["batch_group"]], r["rep"], r["cond_id"], r["patient_id"]))

    prompts_jsonl = STAGING_DIR / "study3d_prompts.jsonl"
    with open(prompts_jsonl, "w", encoding="utf-8") as f:
        for row in prompts:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")

    worker_src = REPO_ROOT / "scripts" / "EXPLORATORY_study3d_runpod_worker.py"
    assert worker_src.exists(), f"Write {worker_src} before bundling"

    bundle_tgz = STAGING_DIR / "study3d_upload_bundle.tar.gz"
    with tarfile.open(bundle_tgz, "w:gz") as tf:
        tf.add(prompts_jsonl, arcname="study3d_prompts.jsonl")
        tf.add(worker_src, arcname="study3d_runpod_worker.py")

    manifest = {
        "study": "EXPLORATORY_study3d_class_safety_combos",
        "model_id": "google/cellgemma-e4b",
        "model_revision": "6212145e0131d3744171739ea5232afc6aaa7c76",
        "n_atc_patients": 13,
        "n_normal_patients": 5,
        "n_reps": REPS,
        "total_generations": len(prompts),
        "n_short": sum(1 for r in prompts if r["batch_group"] == "short"),
        "n_long": sum(1 for r in prompts if r["batch_group"] == "long"),
        "base_seed": BASE_SEED,
        "sampling": {"do_sample": True, "temperature": 0.7, "top_k": 64, "top_p": 0.95, "max_new_tokens": 1024},
        "patients": all_meta,
        "decoders": dec_meta,
        "conditions": [{k: v for k, v in c.items() if k != "perturbation_text"} for c in cond_specs],
        "artifacts": {
            "prompts_jsonl_sha256": sha256_file(prompts_jsonl),
            "worker_py_sha256": sha256_file(worker_src),
            "bundle_tgz_sha256": sha256_file(bundle_tgz),
            "bundle_tgz_bytes": bundle_tgz.stat().st_size,
            "baselines_npz_sha256": sha256_file(baselines_npz),
        },
    }
    manifest_path = OUT_DIR / "EXPLORATORY_study3d_grid_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print(f"\n[DONE] Built {len(prompts)} real-patient Study #3D prompts (216 short + 26 long -> 5 GPU calls)")
    print(f"  Bundle:   {bundle_tgz} ({bundle_tgz.stat().st_size / 1e6:.2f} MB, sha256={manifest['artifacts']['bundle_tgz_sha256'][:16]}...)")
    print(f"  Manifest: {manifest_path}")


if __name__ == "__main__":
    main()
