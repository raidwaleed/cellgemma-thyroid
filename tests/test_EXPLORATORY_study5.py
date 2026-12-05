"""CPU unit tests for EXPLORATORY Study #5 deep validation outputs, figure, and secret hygiene."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES_DIR = REPO / "results" / "EXPLORATORY_study5_deep_validation"


def test_study5a_summary_and_tables():
    summ_path = RES_DIR / "EXPLORATORY_study5a_summary.json"
    assert summ_path.exists()
    s = json.loads(summ_path.read_text())
    assert s["cost_usd"] == 0.0
    assert s["pillar1_hpa_ihc_sc81"]["n_targets"] == 14
    assert s["pillar2_gse250521_visium"]["n_visium_slices"] == 16
    assert s["pillar2_gse250521_visium"]["n_atc_spatial_spots"] == 10415

    # Verify Pillar 1 HPA safety table & key honest findings
    df_hpa = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_hpa_ihc_81celltype_safety.csv").set_index("gene")
    assert len(df_hpa) == 14
    assert df_hpa.loc["LY6K", "ihc_nonrepro_high"] == 0
    assert df_hpa.loc["LY6K", "ihc_nonrepro_medium"] == 0
    assert df_hpa.loc["LY6K", "ihc_nonrepro_not_detected"] == 63
    assert df_hpa.loc["TPBG", "sc81_cardiomyocytes"] < 1.0
    assert df_hpa.loc["TPBG", "ihc_nonrepro_high"] == 11  # honest RNA-vs-IHC discrepancy

    # Verify Pillar 2 Visium spatial progression & colocalization
    df_prog = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_visium16_progression_summary.csv").set_index("gene")
    assert df_prog.loc["PAX8", "log2fc_atc_vs_norm"] < -3.0
    assert df_prog.loc["EZH2", "log2fc_atc_vs_norm"] > 2.5
    assert df_prog.loc["TPBG", "log2fc_atc_vs_norm"] > 2.0
    assert df_prog.loc["LGR5", "atc_pct_spots"] < 1.0
    assert df_prog.loc["PTPRR", "atc_pct_spots"] < 1.0

    df_col = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_visium_atc_spatial_coloc.csv").set_index("gene")
    assert df_col.loc["LY6K", "tumor_over_fibro_ratio"] > 4.0
    assert df_col.loc["TPBG", "tumor_over_fibro_ratio"] > df_col.loc["CD276", "tumor_over_fibro_ratio"]

    df_gates = pd.read_csv(RES_DIR / "EXPLORATORY_study5a_visium_spatial_gates.csv").set_index("gate")
    assert df_gates.loc["OR-GATE: TPBG OR LY6K", "all4_atc_spots_pct"] > 50.0
    assert df_gates.loc["OR-GATE: TPBG OR CD276", "ATC4_pct"] > 30.0


def test_study5b_summary_compliance_and_tables():
    summ_path = RES_DIR / "EXPLORATORY_study5b_summary.json"
    assert summ_path.exists()
    s = json.loads(summ_path.read_text())
    assert s["cost_usd"] == 0.0
    assert s["ml_models_trained_on_ag2"] == 0
    assert s["strictly_masked_ag2"] is True

    # Pillar 3 Tahoe wetlab & CellGemma drug sequencing
    df_t = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_drug_sequencing_tahoe_wetlab.csv")
    assert len(df_t) == 154
    dec_ly6k = df_t[(df_t["drug"] == "Decitabine") & (df_t["conc_uM"] == 0.5) & (df_t["gene"] == "LY6K")].iloc[0]
    assert dec_ly6k["mean_log2fc"] > 0.8 and dec_ly6k["wilcoxon_p"] < 1e-4
    dab_tpbg = df_t[(df_t["drug"] == "Dabrafenib") & (df_t["conc_uM"] == 0.5) & (df_t["gene"] == "TPBG")].iloc[0]
    assert dab_tpbg["mean_log2fc"] > 0.3 and dab_tpbg["wilcoxon_p"] < 1e-4
    pano_tpbg = df_t[(df_t["drug"] == "Panobinostat") & (df_t["conc_uM"] == 0.5) & (df_t["gene"] == "TPBG")].iloc[0]
    assert pano_tpbg["mean_log2fc"] < -1.0

    # Pillar 4 Subtypes & 13-patient OR-gate coverage
    df_sub = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_genetic_subtypes.csv")
    myc_ly6k = df_sub[(df_sub["cohort"] == "GATCI_2024_ATC") & (df_sub["target"] == "LY6K") & (df_sub["driver"] == "MYC_8q24_amp")].iloc[0]
    assert myc_ly6k["odds_ratio"] > 100.0 and myc_ly6k["p_value"] < 1e-15

    df_cov = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_per_patient_coverage_orgates.csv")
    assert len(df_cov) == 13
    assert int((df_cov["OR_TPBG_or_CD276_pct"] >= 55.0).sum()) == 10

    # Pillar 5 Splicing & 24-patient promoter variants (strictly masked)
    df_spl = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_tpbg_ly6k_splicing.csv")
    assert df_spl["strictly_masked_3genes"].all()
    assert df_spl["patient_id"].nunique() == 24

    df_pv = pd.read_csv(RES_DIR / "EXPLORATORY_study5b_tpbg_ly6k_patient_variants.csv")
    assert df_pv["strictly_masked_3genes"].all()
    assert df_pv["patient_id"].nunique() == 24
    tpbg_v = df_pv[df_pv["gene"] == "TPBG"]
    assert (tpbg_v["top_lost_tf"] == "CBX2").all()
    atc_atac = tpbg_v[tpbg_v["group"].isin(["ATC", "Ext_ATC"])]["sc_atac"].mean()
    norm_atac = tpbg_v[tpbg_v["group"] == "Normal"]["sc_atac"].mean()
    assert atc_atac > 4.0 * norm_atac


def test_study5_figures_analysis_and_no_secrets():
    png = RES_DIR / "fig_study5_deep_validation.png"
    pdf = RES_DIR / "fig_study5_deep_validation.pdf"
    md = RES_DIR / "ANALYSIS.md"
    assert png.exists() and png.stat().st_size > 150_000
    assert pdf.exists() and pdf.stat().st_size > 50_000
    assert md.exists() and md.stat().st_size > 8_000

    # Secret hygiene check across Study 5 artifacts & scripts
    for p in list(RES_DIR.glob("*.json")) + list(RES_DIR.glob("*.md")) + [
        REPO / "scripts" / "EXPLORATORY_study5a_spatial_protein_safety.py",
        REPO / "scripts" / "EXPLORATORY_study5b_drugs_subtypes_splicing_promoters.py",
        REPO / "scripts" / "EXPLORATORY_plot_study5.py",
    ]:
        txt = p.read_text(errors="ignore")
        assert "AIza" not in txt
        assert "rpa_" not in txt
        assert "treg_live_" not in txt
