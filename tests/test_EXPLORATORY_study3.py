"""CPU unit tests for EXPLORATORY Study #3 (Study #3A AG2 multi-omics, Option 2 Treg audit, Study #3B full-scope real-patient CellGemma)."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.EXPLORATORY_study3b_decode_and_analyse import ExpressionDecoder, parse_genes

OUT_DIR = Path("results/EXPLORATORY_study3_full_scope_multiomic")


def test_study3a_ag2_multiomic_outputs_complete_and_masked() -> None:
    summ = json.loads((OUT_DIR / "EXPLORATORY_study3a_summary.json").read_text())
    assert summ["ml_models_trained_on_ag2"] == 0
    assert summ["strictly_masked_9genes"] is True
    assert summ["n_human_states"] == 31

    epi = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_epigenetic_histone_meth_tf.csv")
    assert len(epi) == 31 * 10  # 31 states x 10 elements (8 promoters + 2 enhancers)
    assert epi["strictly_masked_9genes"].all()

    c3d = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_3d_contact_loops.csv")
    assert len(c3d) == 31 * 2

    sp = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_cd44v6_splicing.csv")
    assert len(sp) == 31 * 11

    tert = pd.read_csv(OUT_DIR / "EXPLORATORY_study3a_tert_c228t_tf_histone_meth.csv")
    assert len(tert) == 28
    assert tert["strictly_masked_9genes"].all()
    assert (tert["C228T_TF_GABPA"] > 0).all()

    assert (OUT_DIR / "fig_study3a_ag2_multiomic_epigenetics.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study3a_ag2_multiomic_epigenetics.pdf").stat().st_size > 10_000


def test_option2_treg_clinical_fda_patent_audit() -> None:
    treg = json.loads((OUT_DIR / "EXPLORATORY_treg_study3_clinical_fda_patent_audit.json").read_text())
    assert treg["n_calls"] == 13
    assert all(r["rc"] == 0 for r in treg["results"])


def test_stage2_expression_decoder_non_negative_bound() -> None:
    dec = ExpressionDecoder(input_dim=12, hidden_dims=[32, 32, 32]).eval()
    feats = torch.zeros((4, 12), dtype=torch.float32)
    ctrl = torch.tensor([0.0, 0.5, 2.0, 5.0], dtype=torch.float32)
    with torch.no_grad():
        deltas = dec(feats, ctrl).flatten().numpy()
    assert np.isfinite(deltas).all()
    assert (ctrl.numpy() + deltas >= -1e-5).all()

    up, dn = parse_genes("+HLA-C -MKI67 +B2M +HLA-C +UNKNOWN_GENE", {"HLA-C": 0, "MKI67": 1, "B2M": 2})
    assert up == ["HLA-C", "B2M"]
    assert dn == ["MKI67"]


def test_study3b_real_patient_cellgemma_outputs_complete() -> None:
    manifest = json.loads((OUT_DIR / "EXPLORATORY_study3b_grid_manifest.json").read_text())
    assert manifest["n_patients"] == 13
    assert manifest["n_gse193581_atc"] == 8
    assert manifest["n_mdanderson_ext_atc"] == 5
    assert manifest["total_generations"] == 572

    raw = pd.read_csv(OUT_DIR / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv")
    assert len(raw) == 572
    assert (raw["finite_ok"] == 1).all()
    assert raw["row_id"].nunique() == 572

    state = json.loads((OUT_DIR / "run_state.json").read_text())
    assert state["pod"]["pod_id"] == "[redacted]"
    assert state["pod_vs_local_sha256_match"] is True
    assert state["list_pods_after"] == "empty"
    assert state["cost"]["est_gpu_cost_from_wall_usd"] <= 1.50

    cond = pd.read_csv(OUT_DIR / "EXPLORATORY_study3b_condition_summary.csv")
    assert len(cond) == 22
    conc = pd.read_csv(OUT_DIR / "EXPLORATORY_study3b_hospital_concordance.csv")
    assert len(conc) == 22

    assert (OUT_DIR / "fig_study3b_real_patient_cellgemma.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study3b_real_patient_cellgemma.pdf").stat().st_size > 10_000
    assert (OUT_DIR / "ANALYSIS.md").stat().st_size > 2_000


def test_study3_no_leaked_secrets() -> None:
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
    paths = list(OUT_DIR.glob("*.json")) + list(OUT_DIR.glob("*.md")) + list(Path("scripts").glob("EXPLORATORY_study3*.py"))
    for p in paths:
        if not p.exists():
            continue
        txt = p.read_text(errors="ignore")
        for s in secrets:
            assert s not in txt, f"Leaked secret in {p}"
