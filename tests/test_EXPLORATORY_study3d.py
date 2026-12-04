"""CPU unit tests for EXPLORATORY Study #3D (FDA CDK4/6i class, Healthy Normal Thyroid safety controls, triple-lock & MAPK combos, dual CBX2+EZH2 KO)."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd

OUT_DIR = Path("results/EXPLORATORY_study3d_class_safety_combos")


def test_study3d_run_state_budget_and_sha_verified() -> None:
    st = json.loads((OUT_DIR / "run_state.json").read_text())
    assert st["pod"]["pod_id"] == "[redacted]"
    assert st["pod_vs_local_sha256_match"] is True
    assert st["rows_written"] == 242
    assert st["rows_expected"] == 242
    assert st["pod"]["all_finite_ok"] is True
    assert st["list_pods_after"] == "empty"
    assert st["cost"]["est_gpu_cost_from_wall_usd"] <= 0.60


def test_study3d_decoded_tables_and_figures_complete() -> None:
    raw = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_cellgemma_raw_outputs.csv")
    assert len(raw) == 242
    assert (raw["finite_ok"] == 1).all()

    atc = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_atc13_class_and_combos.csv")
    assert {"DRUG_Palbociclib", "DRUG_Abemaciclib", "DRUG_Ribociclib", "COMBO_Tazemetostat_Decitabine_Vorinostat", "KO_CBX2_EZH2"}.issubset(set(atc["cond_id"]))

    safe = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_normal_vs_atc_safety.csv")
    assert safe["cond_id"].nunique() == 5

    hm = pd.read_csv(OUT_DIR / "EXPLORATORY_study3d_hallmark_pathways.csv")
    assert {"ATC", "Normal"} == set(hm["tissue_group"].unique())

    assert (OUT_DIR / "fig_study3d_class_safety_combos.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study3d_class_safety_combos.pdf").stat().st_size > 10_000
    assert (OUT_DIR / "ANALYSIS.md").stat().st_size > 2_000


def test_study3d_no_leaked_secrets() -> None:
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
    for p in list(OUT_DIR.glob("*.json")) + list(OUT_DIR.glob("*.md")) + list(Path("scripts").glob("EXPLORATORY_study3d*.py")):
        txt = p.read_text(errors="ignore")
        for s in secrets:
            assert s not in txt, f"Leaked secret in {p}"
