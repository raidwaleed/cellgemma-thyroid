"""CPU unit tests for EXPLORATORY Study #4A (Unbiased Surfaceome & Logic Gates) and Study #4B (Non-Coding Regulatory Mutations)."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd

OUT_DIR = Path("results/EXPLORATORY_study4_bluesky_discovery")


def test_study4a_unbiased_surfaceome_and_ag2_complete() -> None:
    s4a = json.loads((OUT_DIR / "EXPLORATORY_study4a_summary.json").read_text())
    assert s4a["cost_usd"] == 0.0
    assert s4a["ml_models_trained_on_ag2"] == 0
    assert s4a["strictly_masked_ag2"] is True
    assert s4a["n_uniprot_surface_genes_scanned_91k"] >= 2500
    assert s4a["n_logic_gates_evaluated"] >= 1000

    all_s = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_unbiased_surfaceome_all.csv")
    assert {"CD276", "TPBG", "LY6K", "LGR5", "PLAUR", "GPNMB"}.issubset(set(all_s["gene"]))

    top = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_top35_5hospital_novelty.csv")
    assert {"TPBG", "LY6K", "CD276", "CDCP1"}.issubset(set(top["gene"]))

    gates = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_logic_gate_and_pairs.csv")
    assert {"SINGLE", "AND", "AND_NOT"} == set(gates["gate_type"].unique())

    ag2 = pd.read_csv(OUT_DIR / "EXPLORATORY_study4a_novel_targets_ag2_8comp.csv")
    assert (ag2["strictly_masked_all_targets"] == True).all()  # noqa: E712
    assert ag2["group"].nunique() == 8
    assert {"CD276", "TPBG", "LY6K"}.issubset(set(ag2["gene"].unique()))
    assert len(ag2) == ag2["gene"].nunique() * 37

    assert (OUT_DIR / "fig_study4a_unbiased_surfaceome.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study4a_unbiased_surfaceome.pdf").stat().st_size > 10_000


def test_study4b_noncoding_atlas_somatic_and_ag2_complete() -> None:
    s4b = json.loads((OUT_DIR / "EXPLORATORY_study4b_summary.json").read_text())
    assert s4b["cost_usd"] == 0.0
    assert s4b["ml_models_trained_on_ag2"] == 0
    assert s4b["strictly_masked_ag2"] is True
    assert s4b["n_atlas_saturation_snvs"] == 19500
    assert s4b["n_elements_scanned"] == 7
    assert s4b["n_real_human_promoter_variants_matched"] >= 3000

    som = pd.read_csv(OUT_DIR / "EXPLORATORY_study4b_823tumors_noncoding_atlas_scored.csv")
    assert {"TERT", "EIF1AX", "B2M", "CD276", "PTEN"}.issubset(set(som["gene"]))
    # Verify chrX EIF1AX X113_splice captured cleanly after chr23 -> chrX fix
    eif = som[som["gene"] == "EIF1AX"]
    assert len(eif) >= 5
    assert (eif["chrom"] == "chrX").all()
    assert (eif["atlas_splice_site_maxabs"] > 0.95).all()

    pc = pd.read_csv(OUT_DIR / "EXPLORATORY_study4b_patient_conditioned_variants.csv")
    assert (pc["strictly_masked_targets"] == True).all()  # noqa: E712
    assert pc["patient_id"].nunique() == 24
    assert len(pc) == pc["variant_label"].nunique() * 24

    assert (OUT_DIR / "fig_study4b_noncoding_regulatory.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study4b_noncoding_regulatory.pdf").stat().st_size > 10_000
    assert (OUT_DIR / "ANALYSIS.md").stat().st_size > 4_000


def test_study4_no_leaked_secrets() -> None:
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
    for p in (
        list(OUT_DIR.glob("*.json"))
        + list(OUT_DIR.glob("*.md"))
        + list(Path("scripts").glob("EXPLORATORY_study4*.py"))
        + [Path("scripts/EXPLORATORY_plot_study4.py")]
    ):
        txt = p.read_text(errors="ignore")
        for s in secrets:
            assert s not in txt, f"Leaked secret in {p}"
