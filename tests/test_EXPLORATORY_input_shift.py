"""Synthetic unit tests for PRE-REGISTRATION III (notes/PREREG_INPUT_SHIFT.md).

Strictly uses SYNTHETIC truth and SYNTHETIC predictions only (never touches fetched Tahoe truth
or real model outputs). Also verifies that build_arm_d_from_depmap matches the frozen thyroid
step-2d output (ACH-000456 B-CPAP) bit-for-bit, and tests the GPU runner in CG_FAKE=1 CPU mode.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import EXPLORATORY_input_shift_analyse as A  # noqa: E402
import EXPLORATORY_input_shift_build_inputs as B  # noqa: E402


def _make_synthetic_truth(
    drug_names: list[str],
    n_genes: int = 500,
    n_sig_up: int = 120,
    n_sig_dn: int = 120,
) -> tuple[list[str], pd.DataFrame]:
    """Deterministic synthetic DE table for unit tests."""
    genes = [f"GENE{i:04d}" for i in range(n_genes)]
    rows = []
    half = n_genes // 2
    for d_idx, drug in enumerate(drug_names):
        # Rotate gene ordering slightly per drug so drugs aren't identical
        rot = (d_idx * 7) % n_genes
        g_rot = genes[rot:] + genes[:rot]
        # First half positive, descending magnitude; second half negative, most negative first
        for rank, g in enumerate(g_rot[:half]):
            lfc = float(half - rank) / 10.0  # strictly positive, strictly decreasing
            padj = 0.001 if rank < n_sig_up else 0.5
            rows.append(
                {
                    "tahoe_drug": drug,
                    "gene_name": g,
                    "gene_upper": g,
                    "log2FoldChange": lfc,
                    "padj": padj,
                    "baseMean": 100.0,
                }
            )
        for rank, g in enumerate(g_rot[half:]):
            lfc = -float(half - rank) / 10.0  # strictly negative, most negative first
            padj = 0.001 if rank < n_sig_dn else 0.5
            rows.append(
                {
                    "tahoe_drug": drug,
                    "gene_name": g,
                    "gene_upper": g,
                    "log2FoldChange": lfc,
                    "padj": padj,
                    "baseMean": 100.0,
                }
            )
    return genes, pd.DataFrame(rows)


def _interleave_text(ups: list[str], dns: list[str]) -> str:
    toks = []
    for i in range(max(len(ups), len(dns))):
        if i < len(ups):
            toks.append(f"+{ups[i]}")
        if i < len(dns):
            toks.append(f"-{dns[i]}")
    return " ".join(toks)


def test_parse_matches_frozen_scorer(monkeypatch):
    monkeypatch.chdir(ROOT)
    frozen_parse = A.load_frozen_parse()
    samples = [
        "+tp53 -MYC +TP53 -tp53 +ACTB junk - + -GAPDH +myc",
        "",
        "no signed tokens here at all",
        " ".join(f"+G{i} -H{i}" for i in range(150)),
    ]
    for s in samples:
        up, dn, pos = A.parse_with_positions(s, frozen_parse=frozen_parse)
        f_up, f_dn = frozen_parse(s)
        assert up == f_up
        assert dn == f_dn
        assert len(pos) == len(up) + len(dn)
    up, dn, pos = A.parse_with_positions(samples[0], frozen_parse=frozen_parse)
    # First occurrence wins: TP53 is + (pos 0), MYC is - (pos 1), ACTB is + (pos 2), GAPDH is - (pos 3)
    assert up == ["TP53", "ACTB"]
    assert dn == ["MYC", "GAPDH"]
    assert pos == {"TP53": 0, "MYC": 1, "ACTB": 2, "GAPDH": 3}


def test_perfect_opposite_and_reversed_predictions():
    genes, truth_df = _make_synthetic_truth(["DrugA"], n_genes=500, n_sig_up=120, n_sig_dn=120)
    tmap = A.build_drug_truth_map(truth_df, universe_set=set(genes))
    tr = tmap["DrugA"]
    assert tr.m3_eligible is True
    assert len(tr.meas_up) == 100 and len(tr.meas_dn) == 100

    # Perfect prediction: top 100 up in descending lfc order, top 100 down in ascending lfc order
    top_up = [f"GENE{i:04d}" for i in range(100)]
    top_dn = [f"GENE{250 + i:04d}" for i in range(100)]
    perf_text = _interleave_text(top_up, top_dn)
    up, dn, pos = A.parse_with_positions(perf_text)
    sc_perf = A.score_gene_lists(up, dn, pos, tr)
    assert sc_perf["scorable"] is True
    assert sc_perf["M1"] == pytest.approx(1.0)
    assert sc_perf["M2"] == pytest.approx(1.0, abs=1e-4)
    assert sc_perf["M3"] == pytest.approx(1.0)

    # Opposite sign prediction: flip + and -
    opp_text = _interleave_text(top_dn, top_up)
    up_o, dn_o, pos_o = A.parse_with_positions(opp_text)
    sc_opp = A.score_gene_lists(up_o, dn_o, pos_o, tr)
    assert sc_opp["scorable"] is True
    assert sc_opp["M1"] == pytest.approx(0.0)
    assert np.isnan(sc_opp["M2"])
    assert sc_opp["M3"] == pytest.approx(0.0)

    # Reversed rank order with correct signs: weakest of top-100 emitted first -> M1=1, M2=-1, M3=1
    rev_text = _interleave_text(list(reversed(top_up)), list(reversed(top_dn)))
    up_r, dn_r, pos_r = A.parse_with_positions(rev_text)
    sc_rev = A.score_gene_lists(up_r, dn_r, pos_r, tr)
    assert sc_rev["M1"] == pytest.approx(1.0)
    assert sc_rev["M2"] == pytest.approx(-1.0, abs=1e-4)
    assert sc_rev["M3"] == pytest.approx(1.0)


def test_random_prediction_converges_to_measured_base_rate():
    rng = np.random.default_rng(42)
    n_genes = 2000
    genes = [f"G{i:04d}" for i in range(n_genes)]

    # Case 1: 60% positive, 40% negative -> expected M1 = 0.5*(0.6 + 0.4) = 0.50
    lfcs_1 = np.concatenate([np.ones(1200) * 1.5, np.ones(800) * -1.5])
    df1 = pd.DataFrame({"tahoe_drug": "D1", "gene_upper": genes, "log2FoldChange": lfcs_1, "padj": 0.01})
    tr1 = A.build_drug_truth_map(df1)["D1"]

    # Case 2: 40% positive, 40% negative, 20% exact zero -> expected M1 = 0.5*(0.4 + 0.4) = 0.40
    lfcs_2 = np.concatenate([np.ones(800) * 1.5, np.ones(800) * -1.5, np.zeros(400)])
    df2 = pd.DataFrame({"tahoe_drug": "D2", "gene_upper": genes, "log2FoldChange": lfcs_2, "padj": 0.01})
    tr2 = A.build_drug_truth_map(df2)["D2"]

    m1_list_1, m1_list_2, m1_up_1, m1_dn_1 = [], [], [], []
    for _ in range(400):
        perm = rng.permutation(genes)
        up = perm[:100].tolist()
        dn = perm[100:200].tolist()
        pos = {g: i for i, g in enumerate(up + dn)}
        s1 = A.score_gene_lists(up, dn, pos, tr1)
        s2 = A.score_gene_lists(up, dn, pos, tr2)
        m1_list_1.append(s1["M1"])
        m1_up_1.append(s1["m1_up"])
        m1_dn_1.append(s1["m1_down"])
        m1_list_2.append(s2["M1"])

    assert np.mean(m1_up_1) == pytest.approx(0.60, abs=0.015)
    assert np.mean(m1_dn_1) == pytest.approx(0.40, abs=0.015)
    assert np.mean(m1_list_1) == pytest.approx(0.50, abs=0.01)
    assert np.mean(m1_list_2) == pytest.approx(0.40, abs=0.01)


def test_min_20_unscored_and_m3_eligibility():
    genes, truth_low = _make_synthetic_truth(["DrugLowSig"], n_genes=400, n_sig_up=50, n_sig_dn=15)
    tr_low = A.build_drug_truth_map(truth_low, universe_set=set(genes))["DrugLowSig"]
    assert tr_low.m3_eligible is False  # <20 qualifying down genes -> dropped from M3 only

    # Fewer than 20 up -> unscored
    up_19 = [f"GENE{i:04d}" for i in range(19)]
    dn_50 = [f"GENE{200 + i:04d}" for i in range(50)]
    sc_short = A.score_gene_lists(up_19, dn_50, {g: i for i, g in enumerate(up_19 + dn_50)}, tr_low)
    assert sc_short["scorable"] is False
    assert np.isnan(sc_short["M1"]) and np.isnan(sc_short["M2"]) and np.isnan(sc_short["M3"])

    # >=20 both directions on low-sig drug -> M1 & M2 scored, M3 NaN
    up_40 = [f"GENE{i:04d}" for i in range(40)]
    dn_40 = [f"GENE{200 + i:04d}" for i in range(40)]
    sc_ok = A.score_gene_lists(up_40, dn_40, {g: i for i, g in enumerate(up_40 + dn_40)}, tr_low)
    assert sc_ok["scorable"] is True
    assert sc_ok["M1"] == pytest.approx(1.0)
    assert np.isfinite(sc_ok["M2"])
    assert np.isnan(sc_ok["M3"])

    # Between 20 and 100 qualifying genes (45 up, 35 down): all qualifying used for M3
    _, truth_mid = _make_synthetic_truth(["DrugMid"], n_genes=400, n_sig_up=45, n_sig_dn=35)
    tr_mid = A.build_drug_truth_map(truth_mid)["DrugMid"]
    assert tr_mid.m3_eligible is True
    assert len(tr_mid.meas_up) == 45 and len(tr_mid.meas_dn) == 35
    up_45 = [f"GENE{i:04d}" for i in range(45)]
    dn_35 = [f"GENE{200 + i:04d}" for i in range(35)]
    sc_mid = A.score_gene_lists(up_45, dn_35, {g: i for i, g in enumerate(up_45 + dn_35)}, tr_mid)
    assert sc_mid["M3"] == pytest.approx(1.0)


def test_sign_flip_holm_and_section6_interpretation():
    pos24 = np.full(24, 0.10)
    res_pos = A.sign_flip_permutation_test(pos24, seed=A.SEED_C1, n_perm=10000)
    assert res_pos["delta"] == pytest.approx(0.10)
    assert res_pos["p_one_sided"] == pytest.approx(1.0 / 10001.0)
    assert res_pos["n_pos"] == 24 and res_pos["n_neg"] == 0

    neg24 = np.full(24, -0.10)
    res_neg = A.sign_flip_permutation_test(neg24, seed=A.SEED_C1, n_perm=10000)
    assert res_neg["delta"] == pytest.approx(-0.10)
    assert res_neg["p_one_sided"] == pytest.approx(1.0)

    # Reproducibility with exact seed
    mixed = np.linspace(-0.02, 0.05, 24)
    r1 = A.sign_flip_permutation_test(mixed, seed=A.SEED_V, n_perm=10000)
    r2 = A.sign_flip_permutation_test(mixed, seed=A.SEED_V, n_perm=10000)
    assert r1 == r2

    # Holm adjustment
    assert A.holm_adjust([0.01, 0.04]).tolist() == pytest.approx([0.02, 0.04])
    assert A.holm_adjust([0.04, 0.01]).tolist() == pytest.approx([0.04, 0.02])
    assert A.holm_adjust([0.03, 0.04]).tolist() == pytest.approx([0.06, 0.06])
    assert A.holm_adjust([0.6, 0.8]).tolist() == pytest.approx([1.0, 1.0])

    # All 5 rows of §6 + 0.02 negligible-size rule
    assert A.interpret_section6(False, True, False, 0.10, 0.00)["section6_row"] == 1
    assert A.interpret_section6(True, True, False, 0.10, 0.00)["code"] == "BULK_INPUT_DEGRADES"
    assert A.interpret_section6(True, False, True, 0.00, 0.10)["code"] == "EXACT_TRAINING_PROMPT_EFFECT"
    r4 = A.interpret_section6(True, True, True, 0.05, 0.05)
    assert r4["code"] == "BOTH_EFFECTS" and any("pipeline error" in n for n in r4["notes"])
    assert A.interpret_section6(True, False, False, 0.005, 0.005)["code"] == "NO_MEASURABLE_INPUT_SHIFT"
    r_neg = A.interpret_section6(True, True, False, 0.015, 0.00)
    assert r_neg["c1_negligible_size"] is True and any("negligible" in n for n in r_neg["notes"])


def test_full_synthetic_720_pipeline_and_completeness_guard():
    drugs = [f"SynthDrug_{i:02d}" for i in range(24)]
    genes, truth_df = _make_synthetic_truth(drugs, n_genes=600, n_sig_up=120, n_sig_dn=120)
    # Drug-independent Baseline G: assign fixed deltas unrelated to rotated drug truth
    rng = np.random.default_rng(123)
    delta_map = {g: float(v) for g, v in zip(genes, rng.normal(0.0, 0.05, size=len(genes)))}

    tmap = A.build_drug_truth_map(truth_df)

    def make_pred(drug: str, accuracy: float, draw_rng: np.random.Generator) -> str:
        tr = tmap[drug]
        pos_genes = [g for g, v in tr.lfc_map.items() if v > 0]
        neg_genes = [g for g, v in tr.lfc_map.items() if v < 0]
        n_right = int(round(100 * accuracy))
        n_wrong = 100 - n_right
        up = list(draw_rng.choice(pos_genes, n_right, replace=False)) + list(
            draw_rng.choice(neg_genes, n_wrong, replace=False)
        )
        dn = list(draw_rng.choice(neg_genes, n_right, replace=False)) + list(
            draw_rng.choice(pos_genes, n_wrong, replace=False)
        )
        return _interleave_text(up, dn)

    # Simulate §6 row 2: T ≈ 0.85, M ≈ 0.85, D ≈ 0.60, Baseline G ≈ 0.50
    rows = []
    for d_idx, drug in enumerate(drugs):
        for pidx in range(10):
            rows.append(
                {
                    "arm": "T",
                    "profile_idx": pidx,
                    "tahoe_drug": drug,
                    "gdsc_drug_id": 1000 + d_idx,
                    "panel_drug_name": drug,
                    "rep": 0,
                    "seed": 1,
                    "new_tokens": 400,
                    "finished_eos": 1,
                    "finite_ok": 1,
                    "raw_text": make_pred(drug, 0.85, rng),
                }
            )
        for rep in range(10):
            rows.append(
                {
                    "arm": "M",
                    "profile_idx": 0,
                    "tahoe_drug": drug,
                    "gdsc_drug_id": 1000 + d_idx,
                    "panel_drug_name": drug,
                    "rep": rep,
                    "seed": 2,
                    "new_tokens": 400,
                    "finished_eos": 1,
                    "finite_ok": 1,
                    "raw_text": make_pred(drug, 0.85, rng),
                }
            )
            rows.append(
                {
                    "arm": "D",
                    "profile_idx": 0,
                    "tahoe_drug": drug,
                    "gdsc_drug_id": 1000 + d_idx,
                    "panel_drug_name": drug,
                    "rep": rep,
                    "seed": 3,
                    "new_tokens": 400,
                    "finished_eos": 1,
                    "finite_ok": 1,
                    "raw_text": make_pred(drug, 0.60, rng),
                }
            )
    raw_df = pd.DataFrame(rows)
    assert len(raw_df) == 720

    per_gen, per_drug, summary = A.run_analysis(
        raw_df=raw_df,
        truth_df=truth_df,
        delta_map=delta_map,
        universe=genes,
        drugs_order=drugs,
        frozen_parse=None,
        require_complete=True,
    )
    assert len(per_gen) == 720
    assert len(per_drug) == 24
    assert summary["completeness"]["complete"] is True
    assert summary["tests_M1_primary"]["V_T_minus_G"]["passes"] is True
    assert summary["tests_M1_primary"]["C1_M_minus_D"]["supported"] is True
    assert summary["tests_M1_primary"]["C1_M_minus_D"]["delta"] == pytest.approx(0.25, abs=0.03)
    assert summary["tests_M1_primary"]["C2_T_minus_M"]["supported"] is False
    assert summary["section6_verdict"]["code"] == "BULK_INPUT_DEGRADES"
    # Verify M2/M3 contrasts have NO p-values
    assert "p_one_sided" not in summary["descriptive_contrasts_no_tests"]["M2"]["C1_M_minus_D"]
    assert "p_one_sided" not in summary["descriptive_contrasts_no_tests"]["M3"]["C1_M_minus_D"]

    # Dropping 1 row must fail completeness guard
    with pytest.raises(ValueError, match="Incomplete"):
        A.run_analysis(
            raw_df=raw_df.iloc[:-1].copy(),
            truth_df=truth_df,
            delta_map=delta_map,
            universe=genes,
            drugs_order=drugs,
            require_complete=True,
        )


def test_arm_d_matches_frozen_step2d_bcpap(tmp_path):
    """Prove build_arm_d_from_depmap matches frozen scripts/step2d_build_model_inputs.py bit-for-bit
    on real DepMap 26Q3 thyroid line ACH-000456 (B-CPAP), including raw 'SYMBOL (Entrez)' header parsing
    and IsDefaultEntryForModel == 'Yes' filtering."""
    ctl_path = ROOT / "data/cellgemma_assets/controls_sample.json"
    if not ctl_path.exists():
        pytest.skip("data/cellgemma_assets/controls_sample.json not fetched locally")
    _, universe, dvec, _ = B.load_tahoe_assets()
    ref_cols = B.load_reference_thyroid_gene_cols()

    # Load frozen B-CPAP output produced by scripts/step2d_build_model_inputs.py
    frozen_bcpap = json.loads((ROOT / "data/processed/cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json").read_text())

    # Construct a simulated raw DepMap 26Q3 CSV (with unnamed index, IsDefaultEntryForModel Yes/No decoy,
    # and 'SYMBOL (Entrez)' column names) from the committed thyroid 26Q3 expression row for ACH-000456
    thy = pd.read_csv(ROOT / "data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv")
    row = thy[thy["ModelID"] == "ACH-000456"].iloc[0]
    meta = {"ModelID", "CellLineName", "SangerModelID", "SequencingID", "ModelConditionID"}
    gene_cols = [c for c in thy.columns if c not in meta]

    # Build a 2-row DataFrame: one decoy with IsDefaultEntryForModel == "No" (all zeros), one real "Yes" row
    entrez_cols = [f"{g} ({1000 + i})" for i, g in enumerate(gene_cols)]
    sim_rows = [
        {
            "": "PR-DECOY",
            "SequencingID": "CDS-DECOY",
            "ModelConditionID": "MC-DECOY",
            "ModelID": "ACH-000456",
            "IsDefaultEntryForMC": "No",
            "IsDefaultEntryForModel": "No",
            **{ec: 0.0 for ec in entrez_cols},
        },
        {
            "": "PR-REAL",
            "SequencingID": row["SequencingID"],
            "ModelConditionID": row["ModelConditionID"],
            "ModelID": "ACH-000456",
            "IsDefaultEntryForMC": "Yes",
            "IsDefaultEntryForModel": "Yes",
            **{ec: float(row[g]) for g, ec in zip(gene_cols, entrez_cols)},
        },
    ]
    sim_csv = tmp_path / "BCPAP_26Q3_sim.csv"
    pd.DataFrame(sim_rows).to_csv(sim_csv, index=False)

    built = B.build_arm_d_from_depmap(
        sim_csv,
        universe=universe,
        dvec=dvec,
        model_id="ACH-000456",
        cell_line="B-CPAP",
        reference_gene_cols=ref_cols,
        require_default_flag=True,
    )
    assert built["source"] == frozen_bcpap["source"]
    assert built["mean_global"] == frozen_bcpap["mean_global"]
    assert built["n_rows_for_model_in_file"] == 2
    assert built["n_genes_in_tahoe_universe"] == 18937


def test_runpod_runner_fake_cpu_and_resume(tmp_path):
    """Test runpod/EXPLORATORY_run_input_shift_runpod.py in CG_FAKE=1 CPU mode (checkpoint + resume to 720)."""
    inputs_src = ROOT / "results/EXPLORATORY_input_shift/inputs"
    if not (inputs_src / "arm_T_profiles.json").exists():
        pytest.skip("Arm T/M inputs not built yet")

    sim_inputs = tmp_path / "inputs"
    shutil.copytree(inputs_src, sim_inputs)
    # Create a temporary dummy arm_D_profile.json ONLY inside tmp_path for CPU runner logic test
    m_prof = json.loads((sim_inputs / "arm_M_profile.json").read_text())
    m_prof["arm"] = "D"
    (sim_inputs / "arm_D_profile.json").write_text(json.dumps(m_prof))

    out_dir = tmp_path / "run_out"
    env = {**os.environ, "CG_FAKE": "1"}
    runner = ROOT / "runpod/EXPLORATORY_run_input_shift_runpod.py"

    # Run partial (--limit 100), then resume for full 720
    cmd1 = [
        sys.executable,
        "-I",
        str(runner),
        "--work",
        str(ROOT),
        "--inputs",
        str(sim_inputs),
        "--out-dir",
        str(out_dir),
        "--seqs-per-call",
        "48",
        "--limit",
        "100",
    ]
    subprocess.run(cmd1, cwd=str(ROOT), env=env, check=True)
    df_part = pd.read_csv(out_dir / "cellgemma_raw_outputs.csv")
    assert len(df_part) == 100

    cmd2 = [
        sys.executable,
        "-I",
        str(runner),
        "--work",
        str(ROOT),
        "--inputs",
        str(sim_inputs),
        "--out-dir",
        str(out_dir),
        "--seqs-per-call",
        "48",
    ]
    subprocess.run(cmd2, cwd=str(ROOT), env=env, check=True)
    df_full = pd.read_csv(out_dir / "cellgemma_raw_outputs.csv")
    drugs_order = pd.read_csv(sim_inputs / "drugs_24.csv").sort_values("tahoe_drug")["tahoe_drug"].tolist()
    comp = A.check_completeness(df_full, drugs_order)
    assert comp["complete"] is True
    assert comp["unique_present_in_grid"] == 720
    assert comp["n_duplicate_keys"] == 0
    # Verify all 240 Arm M and 240 Arm D slots have distinct slot_seeds
    assert df_full["slot_seed"].nunique() == 720
