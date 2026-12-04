#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3B — STEP 1 (CPU-only, $0.00):
Build Full-Scope Real-Human-ATC-Patient CellGemma Prompts & Baselines Across
ALL 4 Perturbation Modalities (Drugs + Drug Combos, Single/Dual CRISPRi,
Single/Dual CRISPRa, Cytokines) for 13 Independent Primary Human ATC Patients
Across 2 Hospitals (8 GSE193581 ATC + 5 External MD Anderson GSE148673 ATC).

Zero bulk-to-single-cell domain shift: every patient's tumor profile is
pseudobulked directly from raw single-cell UMI counts of annotated malignant
cells, subsetted to each official CellGemma ExpressionDecoder's gene universe,
and normalized to the EXACT Table M.4 target library depth (tahoe=1,543;
k562=12,142; norman=12,441; parse=52,998) before natural log1p.

STRICTLY EXPLORATORY; zero Study #1 or Study #2 frozen files modified.
"""

from __future__ import annotations

import gzip
import hashlib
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

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import (
    EXTERNAL_ATC_FILES,
    SCRATCH_EXT,
    SCRATCH_GEO,
)
from scripts.STUDY2_alphagenome2_thyroid_patients import PRIMARY_COHORT

SCRATCH_ROOT = SCRATCH_GEO.parent
DECODER_DIR = SCRATCH_ROOT / "cellgemma_decoders"
STAGING_DIR = SCRATCH_ROOT / "study3b_runpod_staging"
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic"

# Official CellGemma preamble (word-for-word from google/cellgemma-e4b README.md)
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

# Exact Table M.4 target library sizes (verified against controls_sample.json)
TARGET_DEPTHS: dict[str, float] = {
    "tahoe": 1543.0,
    "k562": 12142.0,
    "norman": 12441.0,
    "parse": 52998.0,
}

# Verified RDKit canonical isomeric SMILES (PubChem CID cross-checked)
DRUG_SMILES: dict[str, tuple[str, int]] = {
    "Palbociclib": ("CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n(C2CCCC2)c1=O", 5330286),
    "Tazemetostat": ("CCN(c1cc(-c2ccc(CN3CCOCC3)cc2)cc(C(=O)NCc2c(C)cc(C)[nH]c2=O)c1C)C1CCOCC1", 66558664),
    "Decitabine": ("Nc1ncn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)n1", 451668),
    "Vorinostat": ("O=C(CCCCCCC(=O)Nc1ccccc1)NO", 5311),
    "Dabrafenib": ("CC(C)(C)c1nc(-c2cccc(NS(=O)(=O)c3c(F)cccc3F)c2F)c(-c2ccnc(N)n2)s1", 44462760),
    "Trametinib": ("CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1", 11707110),
    "Selumetinib": ("Cn1cnc2c(F)c(Nc3ccc(Br)cc3Cl)c(C(=O)NOCCO)cc21", 10127622),
    "DMSO": ("CS(C)=O", 679),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def topk_genes(vec: np.ndarray, genes: list[str], k: int = 1000) -> str:
    """Top-k genes > 0 sorted by value desc, gene symbol asc."""
    idx = np.lexsort((np.array(genes, dtype=object), -vec))
    chosen = [genes[i] for i in idx if vec[i] > 0.0][:k]
    return " ".join(chosen)


def load_13_real_atc_pseudobulks() -> tuple[dict[str, dict[str, float]], list[dict[str, Any]]]:
    """
    Streams raw UMI counts across ALL annotated malignant cells for all 13 real
    human ATC patients (8 GSE193581 + 5 External MD Anderson GSE148673).
    Returns:
      - patient_counts[pid]: dict[UPPER_GENE_SYMBOL -> raw summed UMI count]
      - patient_meta: list of patient metadata dicts
    """
    ann = pd.read_csv(SCRATCH_GEO / "GSE193581_celltype_annotation.txt.gz", sep="\t", index_col=0)
    atc_specs = [sp for sp in PRIMARY_COHORT if sp["group"] == "ATC"]
    assert len(atc_specs) == 8

    patient_counts: dict[str, dict[str, float]] = {}
    patient_meta: list[dict[str, Any]] = []

    print("=== Streaming 8 GSE193581 Primary Human ATC Patients (ALL malignant cells) ===", flush=True)
    for sp in atc_specs:
        t0 = time.time()
        pid = sp["patient_id"]
        src = sp.get("source_sample", pid)
        tct = sp["target_celltype"]
        fpath = SCRATCH_GEO / "raw" / sp["umi_file"]
        is_atc18 = "ATC18_UMI" in sp["umi_file"]
        gcounts: dict[str, float] = {}
        with gzip.open(fpath, "rt") as f:
            raw_bcs = f.readline().rstrip("\n").split("\t")
            mapped_bcs = [b.replace("ATC18_", "ATC18T_", 1) for b in raw_bcs] if is_atc18 else raw_bcs
            bc_sample = ann["sample ID"].reindex(mapped_bcs).values
            bc_ct = ann["celltype"].reindex(mapped_bcs).values
            cols = np.array(
                [i for i, (s, c) in enumerate(zip(bc_sample, bc_ct)) if s == src and c == tct],
                dtype=np.int32,
            )
            assert len(cols) >= 20, f"Low malignant cells for {pid}: {len(cols)}"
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
        patient_counts[pid] = gcounts
        patient_meta.append({
            "patient_id": pid,
            "hospital_cohort": "GSE193581_Lu2023",
            "n_malignant_cells": int(len(cols)),
            "total_raw_umi": int(tot_umi),
            "n_expressed_genes_raw": int(len(gcounts)),
        })
        print(f"  {pid:8s}: {len(cols):4d} malignant cells | {tot_umi:10,d} raw UMI | {len(gcounts):5d} genes ({time.time()-t0:.1f}s)", flush=True)

    print("\n=== Streaming 5 External MD Anderson GSE148673 ATC Patients (ALL consensus Tumor cells) ===", flush=True)
    for eid, fname in EXTERNAL_ATC_FILES:
        t0 = time.time()
        fpath = SCRATCH_EXT / fname
        gcounts = {}
        with gzip.open(fpath, "rt") as f:
            bcs = f.readline().rstrip("\n").split("\t")
            r_ck = f.readline().rstrip("\n").split("\t")[1:]
            r_cl = f.readline().rstrip("\n").split("\t")[1:]
            assert len(bcs) == len(r_ck) == len(r_cl)
            t_idx = np.array([i for i, (a, b) in enumerate(zip(r_ck, r_cl)) if a == "T" and b == "T"], dtype=np.int32)
            assert len(t_idx) >= 50, f"Low consensus tumor cells in {eid}: {len(t_idx)}"
            tot_umi = 0
            for line in f:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gsym = line[:tab].upper()
                vals = np.fromstring(line[tab + 1 :], dtype=np.int32, sep="\t")
                s = int(vals[t_idx].sum())
                if s > 0:
                    gcounts[gsym] = gcounts.get(gsym, 0.0) + float(s)
                    tot_umi += s
        patient_counts[eid] = gcounts
        patient_meta.append({
            "patient_id": eid,
            "hospital_cohort": "GSE148673_MDAnderson2021",
            "n_malignant_cells": int(len(t_idx)),
            "total_raw_umi": int(tot_umi),
            "n_expressed_genes_raw": int(len(gcounts)),
        })
        print(f"  {eid:8s}: {len(t_idx):4d} malignant cells | {tot_umi:10,d} raw UMI | {len(gcounts):5d} genes ({time.time()-t0:.1f}s)", flush=True)

    return patient_counts, patient_meta


def build_perturbation_panel(kg: dict[str, str]) -> list[dict[str, Any]]:
    """
    22 full-scope perturbations across ALL 4 CellGemma modalities, directly guided
    by Study #3A's epigenetic lock & 911-TF discoveries + Study #2B surfaceome.
    """
    panel: list[dict[str, Any]] = []

    # 1. Small molecules & combinatorial drug pairs (tahoe decoder)
    single_drugs = [
        ("DRUG_Palbociclib", "Palbociclib", 5.0, "CDK4/6i — MHC-I + GPNMB priming without PD-L1/CD47"),
        ("DRUG_Tazemetostat", "Tazemetostat", 5.0, "EZH2/PRC2i — Study #3A PAX8/FOXE1 H3K27me3 lock + PMC12834004"),
        ("DRUG_Decitabine", "Decitabine", 5.0, "DNMT1i — Study #3A 3.5x PAX8 WGBS methylation lock + NCT00085293"),
        ("DRUG_Vorinostat", "Vorinostat", 5.0, "HDACi — Study #3A -4.0 log2 PAX8 & -1.47 FOXE1 H3K27ac collapse"),
        ("DRUG_Dabrafenib", "Dabrafenib", 5.0, "BRAF V600Ei — FDA ATC standard of care"),
        ("DRUG_Trametinib", "Trametinib", 5.0, "MEK1/2i — FDA ATC standard of care"),
        ("DRUG_Selumetinib", "Selumetinib", 5.0, "MEK1/2i — Study #2B #1 TAP1 & clinical RAI redifferentiation"),
        ("DRUG_DMSO", "DMSO", 0.05, "Vehicle negative control"),
    ]
    for cid, dname, conc, rationale in single_drugs:
        smi, cid_pc = DRUG_SMILES[dname]
        ptext = f"Drug name: {dname}\nDrug SMILES: {smi}\nConcentration: {conc:g} uM"
        panel.append({
            "cond_id": cid,
            "label": dname,
            "modality": "small_molecule",
            "decoder": "tahoe",
            "is_combo": False,
            "perturbation_text": ptext,
            "rationale": rationale,
            "pubchem_cids": [cid_pc],
            "batch_group": "short",
        })

    # Combinatorial small-molecule therapies (CellGemma official multi-perturbation format)
    drug_combos = [
        ("COMBO_Dabrafenib_Trametinib", "Dabrafenib+Trametinib", ["Dabrafenib", "Trametinib"], 5.0, "FDA-approved BRAF+MEK ATC standard combo"),
        ("COMBO_Palbociclib_Tazemetostat", "Palbociclib+Tazemetostat", ["Palbociclib", "Tazemetostat"], 5.0, "Novel MHC-I priming + EZH2 redifferentiation combo"),
    ]
    for cid, lbl, names, conc, rationale in drug_combos:
        blocks = []
        cids = []
        for nm in names:
            smi, pc = DRUG_SMILES[nm]
            blocks.append(f"Drug name: {nm}\nDrug SMILES: {smi}\nConcentration: {conc:g} uM")
            cids.append(pc)
        panel.append({
            "cond_id": cid,
            "label": lbl,
            "modality": "drug_combo",
            "decoder": "tahoe",
            "is_combo": True,
            "perturbation_text": "\n".join(blocks),
            "rationale": rationale,
            "pubchem_cids": cids,
            "batch_group": "short",
        })

    # 2. Single & 2-gene combinatorial CRISPRi knockdowns (k562 decoder)
    crispri_specs = [
        ("KO_EZH2", "EZH2 KO", ["EZH2"], "PRC2 methyltransferase — Study #3A PAX8 lock & PLAUR/CD44 Polycomb eviction"),
        ("KO_CBX2", "CBX2 KO", ["CBX2"], "PRC1 chromobox — Study #3A #1 unbiased gained repressor at PAX8 & FOXE1"),
        ("KO_DNMT1", "DNMT1 KO", ["DNMT1"], "DNA methyltransferase — Study #3A 3.5x PAX8 WGBS lock"),
        ("KO_HDAC1", "HDAC1 KO", ["HDAC1"], "Histone deacetylase — Study #3A H3K27ac loss at PAX8/FOXE1/B2M"),
        ("KO_CDK4_CDK6", "CDK4+CDK6 KO", ["CDK4", "CDK6"], "2-gene CRISPRi genetic phenocopy check for Palbociclib"),
        ("KO_GABPA", "GABPA KO", ["GABPA"], "Study #3A #1 unbiased TERT C228T recruited TF across all 13 ATCs"),
        ("KO_MYC", "MYC KO", ["MYC"], "Study #3A top co-amplified TF at TERT C228T (rho=+0.896)"),
    ]
    for cid, lbl, genes, rationale in crispri_specs:
        blocks = []
        for g in genes:
            assert g in kg, f"Missing {g} in kg_sentences.json"
            blocks.append(f"Gene knockdown: {kg[g].strip()}")
        panel.append({
            "cond_id": cid,
            "label": lbl,
            "modality": "crispri_combo" if len(genes) > 1 else "crispri",
            "decoder": "k562",
            "is_combo": len(genes) > 1,
            "perturbation_text": "\n".join(blocks),
            "rationale": rationale,
            "target_genes": genes,
            "batch_group": "long" if len(genes) > 1 else "medium",
        })

    # 3. Single & 2-gene combinatorial CRISPRa lineage-TF activations (norman decoder)
    crispra_specs = [
        ("ACT_PAX8", "PAX8 Act", ["PAX8"], "Master thyroid TF #1 — tests lineage redifferentiation of SLC5A5/TG/TPO/TSHR"),
        ("ACT_PAX8_FOXE1", "PAX8+FOXE1 Act", ["PAX8", "FOXE1"], "2-gene combinatorial master thyroid TF activation"),
        ("ACT_NKX2_1", "NKX2-1 Act", ["NKX2-1"], "Master thyroid TF #3 — tests independent lineage restoration"),
    ]
    for cid, lbl, genes, rationale in crispra_specs:
        blocks = []
        for g in genes:
            assert g in kg, f"Missing {g} in kg_sentences.json"
            blocks.append(f"Gene activation: {kg[g].strip()}")
        panel.append({
            "cond_id": cid,
            "label": lbl,
            "modality": "crispra_combo" if len(genes) > 1 else "crispra",
            "decoder": "norman",
            "is_combo": len(genes) > 1,
            "perturbation_text": "\n".join(blocks),
            "rationale": rationale,
            "target_genes": genes,
            "batch_group": "medium",
        })

    # 4. Cytokines (parse decoder)
    cytokine_specs = [
        ("CYTO_IFNG", "IFN-gamma", "IFNG", "Positive control for MHC-I + PD-L1 (CD274) vs Palbociclib decoupling"),
        ("CYTO_TNF", "TNF-alpha", "TNF", "Inflammatory TME cytokine control"),
    ]
    for cid, lbl, gene, rationale in cytokine_specs:
        assert gene in kg, f"Missing {gene} in kg_sentences.json"
        panel.append({
            "cond_id": cid,
            "label": lbl,
            "modality": "cytokine",
            "decoder": "parse",
            "is_combo": False,
            "perturbation_text": kg[gene].strip(),
            "rationale": rationale,
            "target_genes": [gene],
            "batch_group": "medium",
        })

    return panel


def main() -> None:
    STAGING_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    kg = json.load(open(DECODER_DIR / "kg_sentences.json", encoding="utf-8"))
    patient_counts, patient_meta = load_13_real_atc_pseudobulks()
    panel = build_perturbation_panel(kg)

    # Load all 4 official decoders' gene universes and mean_delta_global vectors
    dec_meta: dict[str, dict[str, Any]] = {}
    npz_payload: dict[str, Any] = {}
    patient_prompts_by_dec: dict[str, dict[str, tuple[str, str]]] = {}

    print("\n=== Building Exact Table M.4 Library-Depth-Normalized Profiles for 4 Decoders ===", flush=True)
    for ds, depth in TARGET_DEPTHS.items():
        md_raw = json.load(open(DECODER_DIR / "decoders" / ds / "mean_delta_global.json", encoding="utf-8"))
        # Preserve deterministic sorted uppercase gene universe matching mean_delta_global keys
        genes = [g.upper() for g in md_raw.keys()]
        dvec = np.array([float(md_raw[k]) for k in md_raw.keys()], dtype=np.float32)
        g_to_idx = {g: i for i, g in enumerate(genes)}
        npz_payload[f"{ds}__genes"] = np.array(genes, dtype=object)
        npz_payload[f"{ds}__mean_delta"] = dvec
        patient_prompts_by_dec[ds] = {}

        overlaps = []
        jaccards = []
        for pm in patient_meta:
            pid = pm["patient_id"]
            raw = patient_counts[pid]
            vec = np.zeros(len(genes), dtype=np.float64)
            for g, cnt in raw.items():
                idx = g_to_idx.get(g)
                if idx is not None:
                    vec[idx] += cnt
            tot = float(vec.sum())
            assert tot > 0, f"Zero UMI overlap for {pid} in {ds}"
            ctrl = np.log1p(vec / tot * depth).astype(np.float32)
            base = np.maximum(0.0, ctrl + dvec).astype(np.float32)
            # Verify exact library depth check
            chk_sum = float(np.expm1(ctrl.astype(np.float64)).sum())
            assert abs(chk_sum - depth) / depth < 1e-4, f"Depth mismatch {chk_sum} vs {depth}"

            src_str = topk_genes(ctrl, genes, k=1000)
            mg_str = topk_genes(base, genes, k=1000)
            patient_prompts_by_dec[ds][pid] = (src_str, mg_str)
            npz_payload[f"{ds}__{pid}__ctrl"] = ctrl
            npz_payload[f"{ds}__{pid}__base"] = base
            s_set, m_set = set(src_str.split()), set(mg_str.split())
            overlaps.append(int((vec > 0).sum()))
            jaccards.append(len(s_set & m_set) / len(s_set | m_set))

        dec_meta[ds] = {
            "n_genes": len(genes),
            "target_depth": depth,
            "median_nonzero_genes": int(np.median(overlaps)),
            "mean_source_vs_meanglobal_jaccard": round(float(np.mean(jaccards)), 4),
        }
        print(f"  {ds:8s}: depth={depth:7.1f} | n_genes={len(genes):5d} | median nonzero={int(np.median(overlaps)):5d} | mean Src/MG Jaccard={np.mean(jaccards):.4f}", flush=True)

    baselines_npz = STAGING_DIR / "study3b_patient_baselines.npz"
    np.savez_compressed(baselines_npz, **npz_payload)

    # Build 572 prompts (22 perturbations x 13 real ATC patients x 2 stochastic replicates)
    REPS = 2
    BASE_SEED = 20261207
    prompts: list[dict[str, Any]] = []
    for rep in range(REPS):
        for cond in panel:
            ds = cond["decoder"]
            for pm in patient_meta:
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

    # Sort by batch_group then rep then cond_id so length-matched batches maximize GPU utilization
    grp_order = {"short": 0, "medium": 1, "long": 2}
    prompts.sort(key=lambda r: (grp_order[r["batch_group"]], r["rep"], r["cond_id"], r["patient_id"]))

    prompts_jsonl = STAGING_DIR / "study3b_prompts.jsonl"
    with open(prompts_jsonl, "w", encoding="utf-8") as f:
        for row in prompts:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")

    worker_src = REPO_ROOT / "scripts" / "EXPLORATORY_study3b_runpod_worker.py"
    assert worker_src.exists(), f"Write {worker_src} before bundling"

    # Package clean upload tarball (prompts + worker + manifest)
    bundle_tgz = STAGING_DIR / "study3b_upload_bundle.tar.gz"
    with tarfile.open(bundle_tgz, "w:gz") as tf:
        tf.add(prompts_jsonl, arcname="study3b_prompts.jsonl")
        tf.add(worker_src, arcname="study3b_runpod_worker.py")

    manifest = {
        "study": "EXPLORATORY_study3b_real_patient_cellgemma",
        "model_id": "google/cellgemma-e4b",
        "model_revision": "6212145e0131d3744171739ea5232afc6aaa7c76",
        "n_patients": len(patient_meta),
        "n_gse193581_atc": 8,
        "n_mdanderson_ext_atc": 5,
        "n_conditions": len(panel),
        "n_reps": REPS,
        "total_generations": len(prompts),
        "base_seed": BASE_SEED,
        "sampling": {"do_sample": True, "temperature": 0.7, "top_k": 64, "top_p": 0.95, "max_new_tokens": 1024},
        "patients": patient_meta,
        "decoders": dec_meta,
        "conditions": [{k: v for k, v in c.items() if k != "perturbation_text"} for c in panel],
        "artifacts": {
            "prompts_jsonl_sha256": sha256_file(prompts_jsonl),
            "worker_py_sha256": sha256_file(worker_src),
            "bundle_tgz_sha256": sha256_file(bundle_tgz),
            "bundle_tgz_bytes": bundle_tgz.stat().st_size,
            "baselines_npz_sha256": sha256_file(baselines_npz),
        },
    }
    manifest_path = OUT_DIR / "EXPLORATORY_study3b_grid_manifest.json"
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    print(f"\n[DONE] Built {len(prompts)} real-patient CellGemma prompts across {len(panel)} conditions x {len(patient_meta)} ATC patients x {REPS} reps")
    print(f"  Bundle:   {bundle_tgz} ({bundle_tgz.stat().st_size / 1e6:.2f} MB, sha256={manifest['artifacts']['bundle_tgz_sha256'][:16]}...)")
    print(f"  Manifest: {manifest_path}")


if __name__ == "__main__":
    main()
