"""CPU unit tests for Study #2 (Pre-registered): GSE193581 primary thyroid cancer x AlphaGenome 2 + Atlas."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scripts.STUDY2_alphagenome2_thyroid_patients import (
    ALL_PANEL_ENSGS,
    LOCKED_LOCI,
    mask_panel_genes,
)

OUT_DIR = Path("results/STUDY2_alphagenome2_thyroid_patients")


def test_prereg_and_study1_frozen_hashes_intact() -> None:
    # Study #1 frozen files 10/10 untouched
    for line in Path("FROZEN_SHA256SUMS.txt").read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        expected, rel = s.split(maxsplit=1)
        rel = rel.strip()
        actual = hashlib.sha256(Path(rel).read_bytes()).hexdigest()
        assert actual == expected, f"Study #1 frozen file changed: {rel}"

    # Study #2 locked pre-registration intact
    line2 = Path("notes/STUDY2_PREREG_SHA256.txt").read_text().strip()
    expected2, rel2 = line2.split()
    actual2 = hashlib.sha256(Path(rel2).read_bytes()).hexdigest()
    assert actual2 == expected2, f"Study #2 pre-registration changed: {rel2}"


def test_mask_panel_genes_zeroes_all_13_loci_and_preserves_other_genes() -> None:
    ensgs = [loc["ensembl_id"] for loc in LOCKED_LOCI] + ["ENSG00000000003", "ENSG00000000005"]
    X = sparse.csr_matrix(np.ones((5, len(ensgs)), dtype=np.int32) * 7)
    adata = ad.AnnData(X=X, var=pd.DataFrame(index=pd.Index(ensgs, name="ensembl_id")))
    masked, n_masked = mask_panel_genes(adata)
    assert n_masked == 13
    tmask = np.array([e in ALL_PANEL_ENSGS for e in masked.var_names])
    assert float(masked.X[:, tmask].sum()) == 0.0
    assert float(masked.X[:, ~tmask].sum()) == 5 * 2 * 7


def test_study2_outputs_complete_and_valid() -> None:
    summ = json.loads((OUT_DIR / "STUDY2_summary.json").read_text())
    assert summ["strictly_masked_13genes"] is True
    assert summ["ml_models_trained_on_ag2"] == 0
    assert summ["n_primary_patients"] == 19
    assert summ["n_fibroblast_controls"] == 4
    assert summ["n_bulk_atc_controls"] == 8

    inv = pd.read_csv(OUT_DIR / "STUDY2_cohort_inventory.csv")
    assert len(inv) == 23
    assert (inv["n_panel_genes_masked"] == 13).all()
    assert (inv["n_cells_total"] >= 20).all()

    loci = pd.read_csv(OUT_DIR / "STUDY2_aim2_loci_predictions.csv")
    assert len(loci) == 23 * 13
    assert loci["strictly_masked_13genes"].all()
    assert loci["ag2_sc_atac_prom_mean"].notna().all()

    tds = pd.read_csv(OUT_DIR / "STUDY2_aim2_patient_tds_composite.csv")
    assert len(tds) == 23
    assert (tds["n_tds_loci"] == 7).all()
    assert tds["TDS_SC_ATAC_Z"].notna().all()

    tert_pt = pd.read_csv(OUT_DIR / "STUDY2_aim3a_tert_c228t_patients.csv")
    assert len(tert_pt) == 23
    assert tert_pt["SC_ATAC_mean"].notna().all()

    tert_sat = pd.read_csv(OUT_DIR / "STUDY2_aim3b_atlas_tert_saturation.csv")
    assert len(tert_sat) >= 1400
    assert "chr5:1295113:G>A" in set(tert_sat["variant"])
    assert "chr5:1295135:G>A" in set(tert_sat["variant"])

    assert (OUT_DIR / "fig_study2_patient_progression.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study2_patient_progression.pdf").stat().st_size > 10_000
    assert (OUT_DIR / "ANALYSIS.md").stat().st_size > 1_000


def test_study2_no_leaked_secrets() -> None:
    secrets = []
    ag_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if len(ag_key) >= 12:
        secrets.append(ag_key)
    treg_cfg = Path.home() / ".treg" / "config.json"
    if treg_cfg.exists():
        raw = treg_cfg.read_text()
        try:
            d = json.loads(raw)
            for v in d.values():
                if isinstance(v, str) and len(v) >= 16 and ("treg_" in v or v.startswith("eyJ")):
                    secrets.append(v)
        except Exception:
            pass

    paths_to_scan = [
        Path("notes/PREREG_ALPHAGENOME2.md"),
        Path("notes/PAPER_DRAFT.md"),
        Path("scripts/STUDY2_alphagenome2_thyroid_patients.py"),
        Path("scripts/STUDY2_plot_patient_progression.py"),
    ] + [p for p in OUT_DIR.rglob("*") if p.is_file() and p.suffix in {".md", ".json", ".csv", ".txt"}]

    for p in paths_to_scan:
        txt = p.read_text(errors="ignore")
        for s in secrets:
            assert s not in txt, f"Secret leaked in {p}!"
