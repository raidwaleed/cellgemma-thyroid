"""CPU unit tests for EXPLORATORY Study #2B (external ATC replication, SLC5A5 enhancer scan, 91k-cell CAR-T surfaceome)."""

from __future__ import annotations

import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scripts.EXPLORATORY_study2b_enhancer_surfaceome_replication import mask_arbitrary_ensgs

OUT_DIR = Path("results/EXPLORATORY_study2b_enhancer_surfaceome_replication")


def test_mask_arbitrary_ensgs_zero_leakage() -> None:
    ensgs = ["ENSG00000136235", "ENSG00000090339", "ENSG00000000003"]
    X = sparse.csr_matrix(np.full((4, 3), 9, dtype=np.int32))
    a = ad.AnnData(X=X, var=pd.DataFrame(index=pd.Index(ensgs, name="ensembl_id")))
    m = mask_arbitrary_ensgs(a, {"ENSG00000136235", "ENSG00000090339"})
    assert float(m.X[:, :2].sum()) == 0.0
    assert float(m.X[:, 2].sum()) == 36.0


def test_study2b_outputs_complete_and_consistent() -> None:
    summ = json.loads((OUT_DIR / "EXPLORATORY_study2b_summary.json").read_text())
    assert summ["status"] == "EXPLORATORY_STUDY2B_ONLY"
    assert summ["ml_models_trained_on_ag2"] == 0

    ext_inv = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_ext_atc5_inventory.csv")
    assert len(ext_inv) == 5
    assert (ext_inv["n_consensus_tumor_cells"] >= 50).all()

    ext_loci = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_ext_atc5_13loci.csv")
    assert len(ext_loci) == 5 * 13
    assert ext_loci["strictly_masked_13genes"].all()

    slc_tiles = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_slc5a5_enhancer_tiles_512.csv")
    assert len(slc_tiles) == 512

    ti_df = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_surfaceome56_cellgemma_tahoe_drugs.csv")
    assert len(ti_df) == 56

    ag2_t5 = pd.read_csv(OUT_DIR / "EXPLORATORY_study2b_top5_cart_ag2_chromatin.csv")
    assert len(ag2_t5) == 37 * 5
    assert ag2_t5["strictly_masked_top5"].all()

    assert (OUT_DIR / "fig_study2b_replication_enhancer_surfaceome.png").stat().st_size > 20_000
    assert (OUT_DIR / "fig_study2b_replication_enhancer_surfaceome.pdf").stat().st_size > 10_000
    assert (OUT_DIR / "ANALYSIS.md").stat().st_size > 1_000


def test_study2b_no_leaked_secrets() -> None:
    secrets = []
    ag_key = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if len(ag_key) >= 12:
        secrets.append(ag_key)
    treg_cfg = Path.home() / ".treg" / "config.json"
    if treg_cfg.exists():
        try:
            d = json.loads(treg_cfg.read_text())
            for v in d.values():
                if isinstance(v, str) and len(v) >= 16 and ("treg_" in v or v.startswith("eyJ")):
                    secrets.append(v)
        except Exception:
            pass
    paths = [
        Path("scripts/EXPLORATORY_study2b_enhancer_surfaceome_replication.py"),
        Path("scripts/EXPLORATORY_plot_study2b.py"),
    ] + [p for p in OUT_DIR.rglob("*") if p.is_file() and p.suffix in {".md", ".json", ".csv", ".txt"}]
    for p in paths:
        txt = p.read_text(errors="ignore")
        for s in secrets:
            assert s not in txt, f"Secret leaked in {p}!"
