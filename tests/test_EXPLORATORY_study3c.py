"""CPU unit tests for EXPLORATORY Study #3C (Reviewer-Proofing: Real Wet-Lab Tahoe-100M CDK4/6 class, TCGA-THCA 450K methylation, 3-hospital bulk ATC + MSKCC survival, unbiased Hallmark pathways, and 8-compartment AG2 blind-spot audit)."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd

OUT_DIR = Path("results/EXPLORATORY_study3c_reviewer_proofing")


def test_study3c_deepdive_and_robustness_complete() -> None:
    summ = json.loads((OUT_DIR / "EXPLORATORY_study3c_deepdive_summary.json").read_text())
    rob = summ["leave_out_atc14_robustness"]
    # Leave-out-ATC14 (n=12) must preserve headline Palbociclib pan-MHC-I and IDO1 decoupling
    assert rob["Palbo_vs_DMSO_HLA-A_noATC14"]["wilcoxon_p"] < 0.005
    assert rob["Palbo_vs_DMSO_HLA-C_noATC14"]["wilcoxon_p"] < 0.005
    assert rob["Palbo_vs_DMSO_B2M_noATC14"]["wilcoxon_p"] < 0.01
    assert rob["Palbo_vs_IFNG_IDO1_noATC14"]["wilcoxon_p"] < 0.05

    hm = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_hallmark_pathways.csv")
    pal_top = hm[hm["cond_id"] == "DRUG_Palbociclib"].sort_values("z_score", ascending=False).iloc[0]
    assert pal_top["hallmark"] == "INTERFERON_ALPHA_RESPONSE"
    assert pal_top["z_score"] > 15.0

    resp = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_per_patient_responders.csv")
    assert len(resp) == 13
    assert (resp["palbo_vsDMSO_MHCI4"] > 0).all()


def test_study3c_wetlab_and_multihospital_outputs_complete() -> None:
    tahoe = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_tahoe_wetlab_cdk46_summary.csv")
    assert set(["Palbociclib", "Abemaciclib", "Ribociclib"]).issubset(set(tahoe["drug"].unique()))

    tcga = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_tcga_thca_450k_methylation.csv")
    assert len(tcga) >= 15
    assert (tcga["n_patients"] >= 400).all()

    bulk = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_3hospital_bulk_atc_replication.csv")
    assert bulk["cohort"].nunique() == 3

    surv = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_clinical_survival.csv")
    assert len(surv) >= 10


def test_study3c_ag2_blindspot_audit_masked_and_complete() -> None:
    summ = json.loads((OUT_DIR / "EXPLORATORY_study3c_ag2_blindspot_summary.json").read_text())
    assert summ["ml_models_trained_on_ag2"] == 0
    assert summ["strictly_masked_13genes"] is True
    assert summ["n_states_total"] == 37

    surf8 = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_surfaceome_8compartments_epigenetics.csv")
    assert surf8["group"].nunique() == 8
    assert set(["Myeloid", "Endothelial", "T_cell", "Fibroblast", "ATC", "Ext_ATC"]).issubset(set(surf8["group"].unique()))

    tds = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_tg_tpo_tshr_epigenetic_lock.csv")
    assert len(tds) == 31 * 3
    assert tds["strictly_masked_13genes"].all()

    slc = pd.read_csv(OUT_DIR / "EXPLORATORY_study3c_slc5a5_rpl18a_hnue_audit.csv")
    assert len(slc) == 31 * 5
    assert "RPL18A_TSS_overlap_-12.1kb" in set(slc["element"].unique())


def test_study3c_figure_analysis_and_no_secrets() -> None:
    assert (OUT_DIR / "fig_study3c_wetlab_and_reviewer_proofing.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study3c_wetlab_and_reviewer_proofing.pdf").stat().st_size > 10_000
    assert (OUT_DIR / "ANALYSIS.md").stat().st_size > 2_000

    secrets: list[str] = []
    ag_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if len(ag_key) >= 12:
        secrets.append(ag_key)
    for cfg_path in [Path.home() / ".treg" / "config.json", Path.home() / ".runpod" / "config.toml"]:
        if cfg_path.exists():
            txt = cfg_path.read_text(errors="ignore")
            for tok in txt.replace('"', " ").replace("'", " ").replace("=", " ").split():
                if len(tok) >= 20 and any(tok.startswith(p) for p in ("rpa_", "treg_", "eyJ", "AIza")):
                    secrets.append(tok)
    for p in list(OUT_DIR.glob("*.json")) + list(OUT_DIR.glob("*.md")) + list(Path("scripts").glob("EXPLORATORY_study3c*.py")):
        txt = p.read_text(errors="ignore")
        for s in secrets:
            assert s not in txt, f"Leaked secret in {p}"
