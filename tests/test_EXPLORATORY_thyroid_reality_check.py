#!/usr/bin/env python3
"""Tests for the EXPLORATORY thyroid reality check (scripts/EXPLORATORY_thyroid_reality_check.py).

Protocol: notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md. These tests use SYNTHETIC measured data only (no real
GEO expression value is ever read) together with the existing, frozen CellGemma outputs. They never touch the network.

Covered:
  1. frozen checksums intact; no network; the fetch stage cannot see model outputs (blinding structure)
  2. statistics: moderated-t acceptance targets of protocol 5.5 (a lock condition), Spearman equivalence, ties,
     null calibration, exact chance tables, power table
  3. gates G0/G1/G2 and the decision table
  4. column assignment on the REAL GEO sample titles, parsing branches (array / counts / RPKM), mapping tables
  5. CellGemma side: frozen parse() equivalence, vote tensors, agreement with prelock_feasibility.json
  6. planted-signal end-to-end checks of analyse_pair, the aggregator, lock mechanism
  7. a full dry run (fetch + score) on fake files that mimic the four GEO files
"""
from __future__ import annotations

import ast
import gzip
import hashlib
import importlib.util
import inspect
import io
import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import special, stats

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "EXPLORATORY_thyroid_reality_check.py"


def _load():
    spec = importlib.util.spec_from_file_location("rc_mod", str(SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


rc = _load()

# Real GEO sample titles (labels only; read from the public GEO catalogue on 22 Dec 2026).
TITLES = {
    "GSE171483": {
        "GSM5226216": "BCPAP DMSO (1)", "GSM5226217": "BCPAP DMSO (2)", "GSM5226218": "BCPAP DMSO (3)",
        "GSM5226219": "BCPAP Dabrafenib 2uM (1)", "GSM5226220": "BCPAP Dabrafenib 2uM (2)",
        "GSM5226221": "BCPAP Dabrafenib 2uM (3)", "GSM5226222": "BCPAP Vemurafenib 20uM (1)",
        "GSM5226223": "BCPAP Vemurafenib 20uM (2)", "GSM5226224": "BCPAP Vemurafenib 20uM (3)"},
    "GSE217620": {
        "GSM6722721": "DMSO treatment replication 1", "GSM6722722": "DMSO treatment replication 2",
        "GSM6722723": "Niraparib treatment replication 1", "GSM6722724": "Niraparib treatment replication 2"},
    "GSE114069": {
        "GSM3132043": "TT 12h_0nM_1", "GSM3132044": "TT 12h_0nM_2", "GSM3132045": "TT 12h_10nM_1",
        "GSM3132046": "TT 12h_10nM_2", "GSM3132047": "TT 24h_0nM_1", "GSM3132048": "TT 24h_0nM_2",
        "GSM3132049": "TT 24h_10nM_1", "GSM3132050": "TT 24h_10nM_2", "GSM3132051": "MZ-CRC-1 12h_0nM_1",
        "GSM3132052": "MZ-CRC-1 12h_0nM_2", "GSM3132053": "MZ-CRC-1 12h_20nM_1", "GSM3132054": "MZ-CRC-1 12h_20nM_2",
        "GSM3132055": "MZ-CRC-1 24h_0nM_1", "GSM3132056": "MZ-CRC-1 24h_0nM_2", "GSM3132057": "MZ-CRC-1 24h_20nM_1",
        "GSM3132058": "MZ-CRC-1 24h_20nM_2"},
    "GSE178267": {
        "GSM5386737": "8505C-Par-UT-1", "GSM5386738": "8505C-Par-UT-2", "GSM5386739": "8505C-Par-Vem2uM-1",
        "GSM5386740": "8505C-Par-Vem2uM-2", "GSM5386741": "8505C-Vemr1-UT-1", "GSM5386742": "8505C-Vemr1-UT-2",
        "GSM5386743": "8505C-Vemr1-Vem2uM-1", "GSM5386744": "8505C-Vemr1-Vem2uM-2", "GSM5386745": "WRO-Par-UT-1",
        "GSM5386746": "WRO-Par-UT-2", "GSM5386747": "WRO-Par-Vem2uM-1", "GSM5386748": "WRO-Par-Vem2uM-2",
        "GSM5386749": "WRO-Vemr6-UT-1", "GSM5386750": "WRO-Vemr6-UT-2", "GSM5386751": "WRO-Vemr6-Vem2uM-1",
        "GSM5386752": "WRO-Vemr6-Vem2uM-2"},
}


@pytest.fixture(autouse=True)
def _no_network_and_fast_permutations(monkeypatch):
    import requests

    def boom(*a, **k):
        raise AssertionError("network access attempted in a unit test")

    monkeypatch.setattr(requests, "get", boom)
    monkeypatch.setattr(rc, "N_PERM", 200)


@pytest.fixture(scope="module")
def hg():
    return rc.Hgnc()


@pytest.fixture(scope="module")
def pred(hg):
    return rc.build_predictions(hg)


# ----------------------------------------------------------------------------------------------------------------------
# 1. integrity, no network, blinding structure
# ----------------------------------------------------------------------------------------------------------------------
def test_frozen_checksums_intact():
    lines = [ln for ln in (ROOT / "FROZEN_SHA256SUMS.txt").read_text(encoding="utf-8").strip().splitlines()
             if ln.strip() and not ln.strip().startswith("#")]
    assert len(lines) == 10
    for line in lines:
        exp, rel = line.split(None, 1)
        assert hashlib.sha256((ROOT / rel.strip()).read_bytes()).hexdigest() == exp, "Frozen file modified: " + rel


def test_file_names_carry_the_exploratory_label():
    assert "EXPLORATORY" in SCRIPT.name and "EXPLORATORY" in Path(__file__).name
    assert (ROOT / rc.PROTOCOL).read_text().lstrip().startswith("# EXPLORATORY")


def test_fetch_stage_cannot_see_model_outputs():
    src = inspect.getsource(rc.stage_fetch) + inspect.getsource(rc.parse_pair) + inspect.getsource(rc.assign_columns)
    for forbidden in ("RAW_OUTPUTS", "build_predictions", "cellgemma_raw_outputs", "pred["):
        assert forbidden not in src, forbidden


def test_score_stage_never_downloads():
    src = inspect.getsource(rc.stage_score) + inspect.getsource(rc.analyse_pair) + inspect.getsource(rc.run_scoring)
    assert "download(" not in src and "requests" not in src


# ----------------------------------------------------------------------------------------------------------------------
# 2. statistics
# ----------------------------------------------------------------------------------------------------------------------
def test_trigamma_inverse_roundtrip():
    for y in (0.3, 1.0, 2.5, 7.0, 40.0):
        assert abs(rc.trigamma_inverse(float(special.polygamma(1, y))) - y) / y < 1e-6


@pytest.mark.parametrize("nT", [2, 3])
def test_moderated_t_acceptance_targets(nT):
    """Protocol 5.5 / T3: known d0 = 4, s0^2 = 0.05; d0 within 20%, s0^2 within 10%, null var(z) within 10% of theory."""
    d0_true, s02_true, n_genes = 4.0, 0.05, 15000
    f = 2 * nT - 2
    expected_var = (d0_true + f) / (d0_true + f - 2)
    for seed in range(5):
        rng = np.random.default_rng(100 + seed)
        sigma2 = s02_true * d0_true / rng.chisquare(d0_true, n_genes)
        Y = rng.normal(0, 1, (n_genes, 2 * nT)) * np.sqrt(sigma2)[:, None] + rng.normal(8, 2, n_genes)[:, None]
        out = rc.moderated_t(Y, list(range(nT, 2 * nT)), list(range(nT)))
        assert abs(out["d0"] / d0_true - 1) < 0.20, ("d0", seed, out["d0"])
        assert abs(out["s02"] / s02_true - 1) < 0.10, ("s02", seed, out["s02"])
        assert abs(np.var(out["z"]) / expected_var - 1) < 0.10, ("var z", seed, np.var(out["z"]))


def test_moderated_t_reduces_to_ordinary_t_and_to_known_variance():
    rng = np.random.default_rng(5)
    Y = rng.normal(0, 1, (300, 7))
    tc, cc = [3, 4, 5, 6], [0, 1, 2]
    ordinary = stats.ttest_ind(Y[:, tc], Y[:, cc], axis=1, equal_var=True).statistic
    assert np.allclose(rc.moderated_t(Y, tc, cc, prior=(0.0, 1.0))["z"], ordinary, atol=1e-10)
    out = rc.moderated_t(Y, tc, cc, prior=(math.inf, 0.7))
    d = Y[:, tc].mean(1) - Y[:, cc].mean(1)
    assert np.allclose(out["z"], d / np.sqrt(0.7 * (1 / 4 + 1 / 3)), atol=1e-12)


def test_fit_f_dist_infinite_prior_df_when_variances_are_equal():
    s02, d0 = rc.fit_f_dist(np.full(500, 0.3), df1=4)
    # no spread -> d0 = infinity; s0^2 = exp(mean e) with e = log s^2 - psi(f/2) + log(f/2) (limma's fitFDist), which
    # corrects the known downward bias of log variances: 0.3 * (f/2) / exp(psi(f/2)) for f = 4
    assert math.isinf(d0) and abs(s02 - 0.3 * 2.0 / math.exp(float(special.digamma(2.0)))) < 1e-9


def test_rank_rows_unit_equals_spearman_with_ties_and_constant_rows():
    rng = np.random.default_rng(1)
    M = rng.integers(-3, 4, (8, 300)).astype(float)
    M[2] = 0.0
    v = rng.normal(size=300)
    got = rc.rank_rows_unit(M) @ rc.rank_vec_unit(v)
    for i in range(8):
        exp = 0.0 if i == 2 else stats.spearmanr(M[i], v).statistic
        assert abs(got[i] - exp) < 1e-12


def test_rank_is_pessimistic_for_ties():
    rho = np.array([0.5, 0.5, 0.2, 0.9, 0.0, 0.0])
    assert rc.rank_pessimistic(rho, 3) == 1
    assert rc.rank_pessimistic(rho, 0) == 3
    assert rc.rank_pessimistic(rho, 2) == 4
    assert rc.rank_pessimistic(rho, 4) == 6


def test_permutation_null_is_calibrated_for_exchangeable_drugs():
    rng = np.random.default_rng(3)
    Ru = rc.rank_rows_unit(rng.normal(size=(146, 800)))
    nr = rc.permutation_null_ranks(Ru, di=0, n=800, seed=11, n_perm=6000)
    rate = float((nr <= rc.TOP).mean())
    se = math.sqrt(14 / 146 * (1 - 14 / 146) / 6000)
    assert abs(rate - 14 / 146) < 4 * se, rate
    assert abs(nr.mean() - 73.5) < 2.0
    # same seed -> same numbers
    assert np.array_equal(nr[:50], rc.permutation_null_ranks(Ru, 0, 800, 11, n_perm=6000)[:50])


def test_exact_chance_tables_match_the_protocol():
    p0 = rc.TOP / 146
    assert rc.TOP == 14 and abs(p0 - 0.0959) < 5e-5
    assert abs(rc.binom_tail(3, 3, p0) - 0.00088) < 5e-6
    assert abs(rc.binom_tail(3, 2, p0) - 0.0258) < 5e-5
    assert abs(rc.binom_tail(3, 1, p0) - 0.261) < 5e-4
    assert abs(rc.binom_tail(2, 2, p0) - 0.00919) < 5e-6


def test_power_table_matches_the_protocol():
    def pass3(q): return rc.binom_tail(3, 3, q)
    def sug3(q): return rc.binom_tail(3, 2, q)
    def pass2(q): return rc.binom_tail(2, 2, q)
    expected = {0.3: (0.027, 0.216, 0.09), 0.5: (0.125, 0.500, 0.25), 0.7: (0.343, 0.784, 0.49), 0.9: (0.729, 0.972, 0.81)}
    for q, (a, b, c) in expected.items():
        assert abs(pass3(q) - a) < 5e-4 and abs(sug3(q) - b) < 5e-4 and abs(pass2(q) - c) < 5e-4


def test_poisson_binomial_and_exact_convolution_against_brute_force():
    import itertools
    ps = [0.1, 0.3, 0.6]
    for m in range(0, 4):
        brute = sum(math.prod(p if s else 1 - p for p, s in zip(ps, pat))
                    for pat in itertools.product([0, 1], repeat=3) if sum(pat) >= m)
        assert abs(rc.poisson_binomial_tail(ps, m) - brute) < 1e-12
    assert abs(rc.poisson_binomial_tail([0.2] * 3, 2) - rc.binom_tail(3, 2, 0.2)) < 1e-12
    N = 7
    for ranks in ([2], [2, 3], [1, 1, 4]):
        brute = np.mean([sum(c) <= sum(ranks) for c in itertools.product(range(1, N + 1), repeat=len(ranks))])
        assert abs(rc.exact_sum_rank_p(ranks, N) - brute) < 1e-12


def test_class_chances_match_the_protocol_and_hypergeometric():
    assert [round(rc.class_chance(a), 3) for a in (3, 4, 2)] == [0.263, 0.335, 0.183]
    for a in (2, 3, 4):
        assert abs(rc.class_chance(a) - (1 - stats.hypergeom.cdf(0, 146, a, 14))) < 1e-12


def test_verdict_table():
    expect = {(3, 3): "PASS", (3, 2): "SUGGESTIVE", (3, 1): "NOT SUPPORTED", (3, 0): "NOT SUPPORTED",
              (2, 2): "PASS", (2, 1): "NOT SUPPORTED", (2, 0): "NOT SUPPORTED",
              (1, 1): "NO VERDICT", (1, 0): "NO VERDICT", (0, 0): "NO VERDICT"}
    for (k, s), v in expect.items():
        assert rc.verdict(k, s) == v, (k, s)


# ----------------------------------------------------------------------------------------------------------------------
# 3. gates
# ----------------------------------------------------------------------------------------------------------------------
def _gene_z(neg: int, pos: int, absent: int = 0):
    genes = rc.MPAS[: neg + pos]
    z = pd.Series([-1.0] * neg + [1.0] * pos, index=genes)
    return z


def test_gate_g2_mpas_rule():
    assert rc.gate_mpas(_gene_z(7, 3))["ok"]                    # 7 of 10 = 70% passes
    assert not rc.gate_mpas(_gene_z(6, 4))["ok"]                # 60% fails
    assert rc.gate_mpas(_gene_z(5, 1))["ok"]                    # 5 of 6 = 83%
    assert not rc.gate_mpas(_gene_z(4, 2))["ok"]                # 4 of 6 = 67%
    g = rc.gate_mpas(_gene_z(5, 0))                             # only 5 present: fails by rule
    assert not g["ok"] and g["n_present"] == 5


def test_gate_g1_spearman_brown():
    rng = np.random.default_rng(2)
    shared = rng.normal(size=4000)

    def make(m, share):
        cols = [shared * share + rng.normal(size=4000) for _ in range(m)]          # per-replicate contrasts
        Y = np.zeros((4000, 2 * m))
        Y[:, m:] = np.column_stack(cols)                                           # treated = control(0) + contrast
        return Y

    r_hi, rsb_hi = rc.reliability(make(3, 1.5), [3, 4, 5], [0, 1, 2])
    assert rsb_hi >= rc.R_SB_MIN and abs(rsb_hi - 3 * r_hi / (1 + 2 * r_hi)) < 1e-12
    r_lo, rsb_lo = rc.reliability(make(2, 0.0), [2, 3], [0, 1])
    assert rsb_lo < rc.R_SB_MIN
    # formula: m = 2, r = 0.34 passes (0.5075), r = 0.33 does not (0.4962)
    assert 2 * 0.34 / 1.34 >= 0.5 > 2 * 0.33 / 1.33


# ----------------------------------------------------------------------------------------------------------------------
# 4. column assignment on the real GEO titles, parsing branches, mapping tables
# ----------------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("pid", list(rc.PAIRS))
def test_assign_columns_on_real_geo_titles(pid):
    cfg = rc.PAIRS[pid]
    titles = TITLES[cfg["series"]]
    ctrl, trt = rc.assign_columns(titles, cfg["ctrl"], cfg["trt"], cfg["m"])
    assert len(ctrl) == len(trt) == cfg["m"] and not set(ctrl) & set(trt)
    # replicate order 1..m and the right arm
    assert [titles[c].lower() for c in ctrl] == sorted(titles[c].lower() for c in ctrl)
    joined_ctrl, joined_trt = " | ".join(titles[c] for c in ctrl), " | ".join(titles[c] for c in trt)
    if pid == "P1":
        assert "DMSO" in joined_ctrl and "Dabrafenib" in joined_trt
    if pid == "S-b":
        assert "DMSO" in joined_ctrl and "Vemurafenib" in joined_trt
    if pid == "P2":
        assert "DMSO" in joined_ctrl and "Niraparib" in joined_trt
    if pid == "P3":
        assert all("TT 24h_0nM" in titles[c] for c in ctrl) and all("TT 24h_10nM" in titles[c] for c in trt)
    if pid == "S-c":
        assert all("TT 12h_0nM" in titles[c] for c in ctrl) and all("TT 12h_10nM" in titles[c] for c in trt)
    if pid == "S-a":
        assert all("8505C-Par-UT" in titles[c] for c in ctrl) and all("8505C-Par-Vem2uM" in titles[c] for c in trt)


def test_assign_columns_other_plausible_naming_styles():
    styles = [
        ["TT12h_0nM_1", "TT12h_0nM_2", "TT12h_10nM_1", "TT12h_10nM_2", "TT24h_0nM_1", "TT24h_0nM_2", "TT24h_10nM_1",
         "TT24h_10nM_2", "MZCRC1_24h_0nM_1", "MZCRC1_24h_10nM_1", "Length"],
        ["TT_24hr_0nM_rep1", "TT_24hr_0nM_rep2", "TT_24hr_10nM_rep1", "TT_24hr_10nM_rep2", "TT_12hr_0nM_rep1"],
        ["/data/bam/TT.24h.0nM.1.bam", "/data/bam/TT.24h.0nM.2.bam", "/data/bam/TT.24h.10nM.1.bam", "/data/bam/TT.24h.10nM.2.bam"],
    ]
    for names in styles:
        labels = dict(zip(names, names))                            # {column: label}
        c, t = rc.assign_columns(labels, rc.PAIRS["P3"]["ctrl"], rc.PAIRS["P3"]["trt"], 2)
        assert all("0nM" in x and "10nM" not in x and "24h" in x.lower().replace("hr", "h") for x in c), c
        assert all("10nM" in x and "24h" in x.lower().replace("hr", "h") for x in t), t
        assert c[0].endswith(("_1", "rep1", ".1.bam")) and c[1].endswith(("_2", "rep2", ".2.bam"))
    names = ["DMSO1", "DMSO2", "Nira1", "Nira2"]
    c, t = rc.assign_columns(dict(zip(names, names)), rc.PAIRS["P2"]["ctrl"], rc.PAIRS["P2"]["trt"], 2)
    assert c == ["DMSO1", "DMSO2"] and t == ["Nira1", "Nira2"]


@pytest.mark.parametrize("labels", [
    {"DMSO_1": 0, "DMSO_2": 0, "Niraparib_1": 0},                                   # a replicate is missing
    {"DMSO_1": 0, "DMSO_2": 0, "Niraparib_1": 0, "Niraparib_2": 0, "Niraparib_1b": 0, "x_Niraparib_1": 0},  # ambiguous
    {"a": 0, "b": 0, "c": 0, "d": 0},                                              # unrecognisable
    {"DMSO": 0, "DMSO_x": 0, "Niraparib": 0, "Niraparib_x": 0},                    # no replicate numbers
])
def test_assign_columns_refuses_to_guess(labels):
    with pytest.raises(rc.DataNotUsable):
        rc.assign_columns({k: k for k in labels}, rc.PAIRS["P2"]["ctrl"], rc.PAIRS["P2"]["trt"], 2)


def test_assign_columns_does_not_confuse_10nm_with_0nm():
    names = ["TT 24h_0nM_1", "TT 24h_0nM_2", "TT 24h_10nM_1", "TT 24h_10nM_2"]
    c, t = rc.assign_columns(dict(zip(names, names)), ["tt", "24h", "0nm"], ["tt", "24h", "10nm"], 2)
    assert c == ["TT 24h_0nM_1", "TT 24h_0nM_2"] and t == ["TT 24h_10nM_1", "TT 24h_10nM_2"]


def test_to_log2_formulas_and_guards():
    counts = pd.DataFrame({"a": [100, 0, 900], "b": [50, 50, 400]}, index=list("xyz"))
    out, branch = rc.to_log2(counts, "auto")
    assert branch == "counts_logcpm"
    lib = counts.sum().to_numpy()
    assert np.allclose(out.to_numpy(), np.log2((counts.to_numpy() + 0.5) / (lib + 1.0) * 1e6))
    rpkm = pd.DataFrame({"a": [0.0, 3.5], "b": [10.25, 0.1]})
    out2, branch2 = rc.to_log2(rpkm, "auto")
    assert branch2 == "rpkm_log2" and np.allclose(out2.to_numpy(), np.log2(rpkm.to_numpy() + 1))
    arr = pd.DataFrame(np.full((5, 2), 7.0))
    assert rc.to_log2(arr, "array")[1] == "array_log2"
    with pytest.raises(rc.DataNotUsable):
        rc.to_log2(pd.DataFrame(np.full((5, 2), 900.0)), "array")                  # counts presented as an array
    with pytest.raises(rc.DataNotUsable):
        rc.to_log2(pd.DataFrame([[-1.0, 2.0]]), "auto")


def test_collapse_by_symbol_keeps_highest_mean_and_drops_unmapped():
    Y = pd.DataFrame({"s1": [1.0, 5.0, 3.0, 9.0], "s2": [1.0, 5.0, 3.0, 9.0]}, index=["r1", "r2", "r3", "r4"])
    sym = pd.Series(["AAA", "AAA", "BBB", None], index=Y.index)
    out = rc.collapse_by_symbol(sym, Y)
    assert list(out.index) == ["AAA", "BBB"] and out.loc["AAA", "s1"] == 5.0


def test_hgnc_mapping_rules(tmp_path):
    f = tmp_path / "h.tsv"
    f.write_text("symbol\tprev_symbols\tentrez_id\tensembl_gene_id\n"
                 "NEW1\tOLD1|SHARED\t1\tENSG1\nNEW2\tSHARED\t2\tENSG2\nPlain\t\t3\tENSG3\nOLD3\t\t4\tENSG4\nNEW3\tOLD3\t5\tENSG5\n")
    h = rc.Hgnc(f)
    assert h.map_symbol("plain") == "Plain"                  # approved, case-insensitive
    assert h.map_symbol("OLD1") == "NEW1"                    # unique previous symbol
    assert h.map_symbol("SHARED") is None                    # previous symbol of two genes: ambiguous, dropped
    assert h.map_symbol("OLD3") == "OLD3"                    # an approved symbol wins over a previous symbol
    assert h.map_symbol("ALIAS") is None                     # aliases are never used
    assert h.entrez["2"] == "NEW2" and h.ensembl["ENSG3"] == "Plain"


def test_committed_mapping_tables():
    d = ROOT / "data" / "EXPLORATORY_thyroid_reality_check"
    hg_df = pd.read_csv(d / "hgnc_symbol_map.tsv", sep="\t", dtype=str).fillna("")
    assert len(hg_df) > 40000 and hg_df.symbol.is_unique and "TP53" in set(hg_df.symbol)
    pm = pd.read_csv(d / "gpl23159_probe_to_symbol.tsv", sep="\t", dtype=str)
    assert pm.cluster_id.is_unique and pm.symbol.isin(set(hg_df.symbol)).all()
    for g in rc.MPAS:
        assert (pm.symbol == g).sum() == 1, g
    src = (d / "MAPS_SOURCE.txt").read_text()
    for name in ("hgnc_symbol_map.tsv", "gpl23159_probe_to_symbol.tsv"):
        assert hashlib.sha256((d / name).read_bytes()).hexdigest() in src, name


# ----------------------------------------------------------------------------------------------------------------------
# 5. CellGemma side
# ----------------------------------------------------------------------------------------------------------------------
def _frozen_parse():
    tree = ast.parse((ROOT / "scripts" / "score_cellgemma_outputs.py").read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "parse")
    ns: dict = {}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), "frozen_parse", "exec"), ns)
    return ns["parse"]


def test_ordered_votes_reproduces_the_frozen_parse():
    parse = _frozen_parse()
    R = pd.read_csv(ROOT / rc.RAW_OUTPUTS[0], usecols=["raw_text"]).raw_text
    sample = R.sample(400, random_state=0).tolist() + ["+A -B +a -A ++C -- +D -D x +E", "nan", ""]
    for text in sample:
        up, dn = parse(text)
        v = rc.ordered_votes(text, lambda g: g)
        assert {g for g, s in v.items() if s > 0} == set(up) and {g for g, s in v.items() if s < 0} == set(dn), text[:80]


def test_ordered_votes_hgnc_mapping_first_listed_wins(tmp_path):
    f = tmp_path / "h.tsv"
    f.write_text("symbol\tprev_symbols\tentrez_id\tensembl_gene_id\nNEW1\tOLD1\t1\tE1\nB\t\t2\tE2\n")
    h = rc.Hgnc(f)
    v = rc.ordered_votes("+OLD1 -NEW1 +B +UNKNOWN", h.map_symbol)
    assert v == {"NEW1": 1.0, "B": 1.0}                      # first-listed raw symbol counts; unknown symbol dropped


def test_predictions_shape_and_vote_grid(pred):
    assert pred["n_generations"] == 5733 and pred["n_candidates"] == 146 and len(pred["lines"]) == 13
    assert len(pred["vocab"]) == 18152
    grid = {-1.0, -2 / 3, -1 / 3, 0.0, 1 / 3, 2 / 3, 1.0}
    P = pred["P"]["TT"]
    assert P.shape == (146, 18152)
    assert all(min(abs(float(x) - g) for g in grid) < 1e-6 for x in np.unique(P))
    assert "DMSO" not in pred["didx"] and pred["DMSO"]["TT"].shape == (18152,)
    for members in rc.SAME_TARGET.values():
        assert all(m in pred["didx"] for m in members)


def test_calls_agree_with_the_committed_feasibility_json(hg):
    """Genes called in at least one repeat (after HGNC mapping) must equal what the committed pre-lock file recorded."""
    pf = json.loads((ROOT / "results/EXPLORATORY_thyroid_reality_check/prelock_feasibility.json").read_text())
    pairs = pf["self_retrieval"]["pairs"]
    R = pd.concat([pd.read_csv(ROOT / p, usecols=["cell_line", "drug_name", "raw_text"]) for p in rc.RAW_OUTPUTS])
    for key, pid in (("B-CPAP x Dabrafenib", "P1"), ("CAL-62 x Niraparib", "P2"), ("TT x Dinaciclib", "P3"),
                     ("8505C x PLX-4720", "S-a"), ("B-CPAP x PLX-4720", "S-b")):
        c = rc.PAIRS[pid]
        sub = R[(R.cell_line == c["line"]) & (R.drug_name == c["drug"])]
        assert len(sub) == 3
        union = set().union(*[set(rc.ordered_votes(t, hg.map_symbol)) for t in sub.raw_text])
        assert len(union) == pairs[key]["genes_called_at_least_once_in_3_repeats"], key


# ----------------------------------------------------------------------------------------------------------------------
# 6. planted-signal checks, aggregator, lock mechanism
# ----------------------------------------------------------------------------------------------------------------------
def _synth_canon(rng, pred, pid, planted_sign=0.0, shared_sd=0.45, noise_sd=0.15, mpas=-1.5, n_genes=None, genes=None):
    cfg = rc.PAIRS[pid]
    m = cfg["m"]
    genes = list(genes if genes is not None else pred["vocab"])
    if n_genes:
        genes = genes[:n_genes]
    n = len(genes)
    base = rng.normal(7.0, 1.5, n)
    delta = rng.normal(0.0, shared_sd, n)
    if planted_sign:
        di = pred["didx"][cfg["drug"]]
        votes = pred["P"][cfg["line"]][di][[pred["vidx"][g] for g in genes]].astype(float)
        delta = delta + planted_sign * 1.0 * votes
    if cfg["braf"]:
        for g in rc.MPAS:
            if g in genes:
                i = genes.index(g)
                base[i], delta[i] = 12.0, mpas
    C = base[:, None] + rng.normal(0, noise_sd, (n, m))
    T = base[:, None] + delta[:, None] + rng.normal(0, noise_sd, (n, m))
    cols = ["C%d" % i for i in range(1, m + 1)] + ["T%d" % i for i in range(1, m + 1)]
    return pd.DataFrame(np.hstack([C, T]), index=genes, columns=cols)


def test_planted_signal_is_retrieved_with_all_gates_passing(pred):
    rng = np.random.default_rng(10)
    for pid in ("P1", "P2", "P3"):
        res, bundle = rc.analyse_pair(pid, rc.PAIRS[pid], _synth_canon(rng, pred, pid, +1.0), pred)
        assert res["informative"] and bundle is not None, res.get("status")
        assert res["rank"] <= 3 and res["success"] and res["secondary"]["S3_success"], (pid, res["rank"])
        assert res["gates"]["G0"]["ok"] and res["gates"]["G1"]["r_SB"] >= rc.R_SB_MIN
        assert 0.0 < res["secondary"]["S11_null_top14_rate"] < 0.4 and res["secondary"]["S11_perm_p_of_observed_rank"] < 0.1


def test_inverted_signal_fails_and_is_flagged(pred):
    rng = np.random.default_rng(11)
    res, _ = rc.analyse_pair("P2", rc.PAIRS["P2"], _synth_canon(rng, pred, "P2", -1.0), pred)
    assert res["informative"] and not res["success"] and res["inverted_bottom14"] and res["rank"] >= 133


def test_gate_failures_make_a_pair_uninformative(pred):
    rng = np.random.default_rng(12)
    res, b = rc.analyse_pair("P1", rc.PAIRS["P1"], _synth_canon(rng, pred, "P1", +1.0, mpas=+1.5), pred)
    assert not res["informative"] and b is None and "G2" in res["status"] and "rank" not in res
    res, b = rc.analyse_pair("P3", rc.PAIRS["P3"], _synth_canon(rng, pred, "P3", 0.0, shared_sd=0.0), pred)
    assert not res["informative"] and "G1" in res["status"] and res["gates"]["G1"]["r_SB"] < rc.R_SB_MIN
    res, b = rc.analyse_pair("P3", rc.PAIRS["P3"], _synth_canon(rng, pred, "P3", +1.0, n_genes=900), pred)
    assert not res["informative"] and "G0" in res["status"] and res["n_U"] < rc.MIN_U


def test_null_effects_with_passing_gates_succeed_at_about_the_chance_rate(pred):
    """A reproducible effect that has nothing to do with the predictions must reach the top 14 only ~10% of the time."""
    rng = np.random.default_rng(13)
    hits, trials = 0, 70
    for _ in range(trials):
        res, _ = rc.analyse_pair("P2", rc.PAIRS["P2"], _synth_canon(rng, pred, "P2", 0.0, shared_sd=0.6), pred)
        assert res["informative"]
        hits += bool(res["success"])
    assert hits / trials < 0.22, hits                          # 0.0959 expected; 22% is > 3.5 standard errors above


def _fake_result(pid, rank, informative=True, q=0.1):
    cfg = rc.PAIRS[pid]
    base = dict(pair=pid, tier=cfg["tier"], line=cfg["line"], drug=cfg["drug"], series=cfg["series"], note="", informative=informative,
                status="informative" if informative else "uninformative: failed G1")
    if informative:
        base.update(rank=rank, percentile=rank / 146, success=rank <= 14, rho_true=0.1, inverted_bottom14=False,
                    secondary={"S11_null_top14_rate": q})
    return base


@pytest.mark.parametrize("ranks,informative,verdict", [
    ((3, 9, 14), (1, 1, 1), "PASS"), ((3, 9, 15), (1, 1, 1), "SUGGESTIVE"), ((3, 40, 15), (1, 1, 1), "NOT SUPPORTED"),
    ((3, 9, 100), (1, 1, 0), "PASS"), ((3, 90, 100), (1, 1, 0), "NOT SUPPORTED"), ((3, 9, 100), (1, 0, 0), "NO VERDICT"),
    ((100, 90, 80), (0, 0, 0), "NO VERDICT")])
def test_run_scoring_aggregates_the_decision_rule(monkeypatch, pred, ranks, informative, verdict):
    results = {p: _fake_result(p, r, bool(i)) for p, r, i in zip(rc.PRIMARY, ranks, informative)}

    def fake_analyse(pid, cfg, canon, pr):
        r = results.get(pid) or _fake_result(pid, 50, False)
        return r, ({"rho": np.linspace(1, 0, 146), "class_members": []} if r["informative"] else None)

    monkeypatch.setattr(rc, "analyse_pair", fake_analyse)
    canons = {p: pd.DataFrame() for p in rc.PAIRS}
    res, summ, _ = rc.run_scoring(canons, pred)
    assert summ["verdict"] == verdict
    k = sum(informative)
    assert summ["k"] == k and summ["successes"] == sum(1 for p, i in zip(rc.PRIMARY, informative) if i and results[p]["success"])
    if k:
        assert abs(summ["S11_exact_chance_shuffled_null"] - rc.poisson_binomial_tail([0.1] * k, summ["successes"])) < 1e-12


def test_run_scoring_marks_missing_data_as_uninformative(pred):
    res, summ, _ = rc.run_scoring({p: None for p in rc.PAIRS}, pred, {"P2": {"reason": "download failed"}})
    assert summ["verdict"] == "NO VERDICT" and summ["k"] == 0
    assert "data not usable" in res["P2"]["status"] and "download failed" in res["P2"]["status"]


def test_verify_lock_detects_changes_and_missing_lock(tmp_path, monkeypatch):
    (tmp_path / "notes").mkdir()
    f = tmp_path / "a.txt"
    f.write_text("x")
    lock = tmp_path / "notes" / "LOCK.txt"
    lock.write_text("# comment\n%s  a.txt\n" % hashlib.sha256(b"x").hexdigest())
    monkeypatch.setattr(rc, "REPO", tmp_path)
    monkeypatch.setattr(rc, "LOCK_FILE", lock)
    assert rc.verify_lock() == (1, [])
    f.write_text("y")
    assert rc.verify_lock() == (1, ["a.txt"])
    f.unlink()
    assert rc.verify_lock()[1] == ["a.txt"]
    lock.unlink()
    n, bad = rc.verify_lock()
    assert n == 0 and "lock file missing" in bad[0]


def test_lock_state_requires_a_commit(tmp_path, monkeypatch):
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@example.org", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@example.org")

    def git(*a):
        subprocess.run(["git", "-C", str(tmp_path), *a], check=True, capture_output=True, env=env)

    git("init", "-q")
    (tmp_path / "notes").mkdir()
    lock = tmp_path / "notes" / "LOCK.txt"
    lock.write_text("x\n")
    monkeypatch.setattr(rc, "REPO", tmp_path)
    monkeypatch.setattr(rc, "LOCK_FILE", lock)
    assert rc.lock_state()["committed"] is False              # untracked
    git("add", "notes/LOCK.txt")
    git("commit", "-q", "-m", "lock")
    st = rc.lock_state()
    assert st["committed"] is True and st["commit"] == st["head"]
    lock.write_text("changed\n")
    assert rc.lock_state()["committed"] is False              # modified after commit


def test_main_refuses_without_a_lock_and_never_fetches(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(rc, "REPO", tmp_path)
    monkeypatch.setattr(rc, "LOCK_FILE", tmp_path / "missing_lock.txt")
    monkeypatch.setattr(rc, "stage_fetch", lambda *a, **k: (_ for _ in ()).throw(AssertionError("fetch must not run")))
    monkeypatch.setattr(rc, "stage_score", lambda *a, **k: (_ for _ in ()).throw(AssertionError("score must not run")))
    assert rc.main(["fetch"]) == 2 and rc.main(["score"]) == 2
    assert "REFUSING" in capsys.readouterr().out


def test_log_deviation_creates_header_and_appends(tmp_path, monkeypatch):
    monkeypatch.setattr(rc, "RES", tmp_path)
    rc.log_deviation("first")
    rc.log_deviation("second")
    text = (tmp_path / "DEVIATIONS.md").read_text()
    assert text.startswith("# Deviations log") and "first" in text and text.rstrip().endswith("second")


# ----------------------------------------------------------------------------------------------------------------------
# 7. full dry run on fake files that mimic the four GEO files (real sample titles, synthetic numbers)
# ----------------------------------------------------------------------------------------------------------------------
def _fake_world(pred, seed, drop=()):
    rng = np.random.default_rng(seed)
    probe = pd.read_csv(ROOT / "data/EXPLORATORY_thyroid_reality_check/gpl23159_probe_to_symbol.tsv", sep="\t", dtype=str)
    sym2cl = dict(zip(probe.symbol, probe.cluster_id))
    genes = [g for g in pred["vocab"] if g in sym2cl]
    genes = sorted(set(rng.choice(genes, 11000, replace=False).tolist()) | set(rc.MPAS))      # 60% of this must exceed G0's 5,000
    n = len(genes)
    gi = {g: i for i, g in enumerate(genes)}

    def votes(line, drug):
        di = pred["didx"][drug]
        return pred["P"][line][di][[pred["vidx"][g] for g in genes]].astype(float)

    def effect(line, drug, sign, braf):
        d = rng.normal(0, 0.5, n) + sign * votes(line, drug)
        if braf:
            for g in rc.MPAS:
                d[gi[g]] = -1.5
        return d

    def level(braf):
        b = rng.normal(7.0, 1.5, n)
        if braf:
            for g in rc.MPAS:
                b[gi[g]] = 12.0
        return b

    files = {}
    # GSE171483: array, B-CPAP, DMSO x3 / dabrafenib x3 / vemurafenib x3
    titles = TITLES["GSE171483"]
    b = level(True)
    eff = {"dab": effect("B-CPAP", "Dabrafenib", +1, True), "vem": effect("B-CPAP", "PLX-4720", +1, True)}
    cols = []
    for t in titles.values():
        d = eff["dab"] if "Dabrafenib" in t else eff["vem"] if "Vemurafenib" in t else 0.0
        cols.append(np.clip(b + d + rng.normal(0, 0.15, n), 2.0, 15.0))
    V = np.column_stack(cols)
    lines = ['!Series_title\t"synthetic"', "!Sample_title\t" + "\t".join('"%s"' % t for t in titles.values()),
             "!Sample_geo_accession\t" + "\t".join('"%s"' % g for g in titles), "!series_matrix_table_begin",
             '"ID_REF"\t' + "\t".join('"%s"' % g for g in titles)]
    lines += ['"%s"\t%s' % (sym2cl[g], "\t".join("%.4f" % x for x in V[i])) for i, g in enumerate(genes)]
    lines.append("!series_matrix_table_end")
    files["GSE171483_series_matrix.txt.gz"] = gzip.compress("\n".join(lines).encode())

    # GSE217620: counts xlsx; niraparib effect is INVERTED so that pair must fail
    lam = 2 ** rng.normal(5.5, 1.8, n)
    d_nira = effect("CAL-62", "Niraparib", -1, False)
    X = {"gene": genes}
    for name, d in (("DMSO1", 0), ("DMSO2", 0), ("Nira1", d_nira), ("Nira2", d_nira)):
        X[name] = rng.poisson(lam * 2.0 ** d)
    buf = io.BytesIO()
    pd.DataFrame(X).to_excel(buf, index=False)
    files["GSE217620_Cal62_Niraparib_counts.xlsx"] = buf.getvalue()

    # GSE114069: featureCounts text with a comment line; TT planted, MZ-CRC-1 random
    lam2 = 2 ** rng.normal(5.5, 1.8, n)
    d_tt = effect("TT", "Dinaciclib", +1, False)
    body = {"Geneid": genes, "Chr": ["1"] * n, "Start": [1] * n, "End": [2] * n, "Strand": ["+"] * n, "Length": [1000] * n}
    for t in TITLES["GSE114069"].values():
        d = d_tt if ("TT" in t and "10nM" in t) else 0.0
        body[t.replace(" ", "")] = rng.poisson(lam2 * 2.0 ** d)
    txt = "# Program:featureCounts v1.6; Command: synthetic\n" + pd.DataFrame(body).to_csv(sep="\t", index=False)
    files["GSE114069_FeatureCounts.txt.gz"] = gzip.compress(txt.encode())

    # GSE178267: RPKM, 8505C planted (stand-in), others random
    b2 = level(True)
    d_8505 = effect("8505C", "PLX-4720", +1, True)
    body = {"gene_name": genes}
    for t in TITLES["GSE178267"].values():
        d = d_8505 if t.startswith("8505C-Par-Vem2uM") else 0.0
        body[t] = np.maximum(2.0 ** np.clip(b2 + d + rng.normal(0, 0.15, n), 2, 15) - 1.0, 0.0)
    files["GSE178267_expression.8505C.xls.gz"] = gzip.compress(pd.DataFrame(body).to_csv(sep="\t", index=False).encode())

    def fake_downloader(url, dest):
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        if "acc.cgi" in url:
            acc = url.split("acc=")[1].split("&")[0]
            dest.write_text("\n".join("^SAMPLE = %s\n!Sample_title = %s" % (g, t) for g, t in TITLES[acc].items()))
            return
        name = Path(url).name
        if any(d in name for d in drop):
            raise rc.DataNotUsable("download failed (simulated)")
        dest.write_bytes(files[name])

    return fake_downloader


@pytest.fixture(scope="module")
def dry_run(hg, pred, tmp_path_factory):
    out = {}
    mp = pytest.MonkeyPatch()
    mp.setattr(rc, "N_PERM", 200)
    for tag, drop in (("full", ()), ("no_p2", ("Niraparib",))):
        base = tmp_path_factory.mktemp("dry_" + tag)
        cache, res = base / "cache", base / "res"
        fetch_report = rc.stage_fetch(hg, cache=cache, res_dir=res, downloader=_fake_world(pred, 77, drop), lock={"committed": True})
        scored = rc.stage_score(hg, cache=cache, res_dir=res)
        out[tag] = dict(cache=cache, res=res, fetch=fetch_report, scored=scored)
    mp.undo()
    return out


def test_dry_run_fetch_parses_every_file_and_assigns_columns(dry_run):
    rep = dry_run["full"]["fetch"]
    assert all(rep["pairs"][p]["status"] == "parsed" for p in rc.PAIRS), {p: rep["pairs"][p] for p in rc.PAIRS}
    assert rep["pairs"]["P1"]["scale_branch"] == "array_log2" and rep["pairs"]["P1"]["id_type"].startswith("array probe")
    assert rep["pairs"]["P2"]["scale_branch"] == "counts_logcpm" and rep["pairs"]["P3"]["scale_branch"] == "counts_logcpm"
    assert rep["pairs"]["S-a"]["scale_branch"] == "rpkm_log2"
    assert rep["pairs"]["P1"]["control_labels"] == ["BCPAP DMSO (1)", "BCPAP DMSO (2)", "BCPAP DMSO (3)"]
    assert rep["pairs"]["P3"]["treated_labels"] == ["TT24h_10nM_1", "TT24h_10nM_2"]
    assert rep["pairs"]["P2"]["treated_labels"] == ["Nira1", "Nira2"]
    assert rep["pairs"]["S-a"]["treated_labels"] == ["8505C-Par-Vem2uM-1", "8505C-Par-Vem2uM-2"]
    for acc in rc.DATASETS:
        assert len(rep["files"][acc]["sha256"]) == 64
    canon = pd.read_csv(dry_run["full"]["cache"] / "canon_P1.tsv.gz", sep="\t", index_col=0)
    assert list(canon.columns) == ["C1", "C2", "C3", "T1", "T2", "T3"] and canon.index.is_unique
    mp_genes = [g for g in rc.MPAS if g in canon.index]
    assert len(mp_genes) == 10 and ((canon.loc[mp_genes, ["T1", "T2", "T3"]].mean(axis=1) - canon.loc[mp_genes, ["C1", "C2", "C3"]].mean(axis=1)) < -1.0).all()


def test_dry_run_scores_and_writes_every_output(dry_run):
    sc, res = dry_run["full"]["scored"], dry_run["full"]["res"]
    summ = sc["primary_summary"]
    assert summ["k"] == 3 and summ["successes"] == 2 and summ["verdict"] == "SUGGESTIVE", sc["pairs"]
    assert sc["pairs"]["P1"]["success"] and sc["pairs"]["P3"]["success"] and not sc["pairs"]["P2"]["success"]
    assert sc["pairs"]["S-a"]["informative"] and sc["pairs"]["S-b"]["informative"] and sc["pairs"]["S-c"]["informative"]
    for fn in ("pair_results.json", "RESULTS_TABLES.md", "run_record.json", "fetch_report.json", "SCORING_DONE.json", "rho_P1.csv", "rho_Sa.csv"):
        assert (res / fn).exists(), fn
    rec = json.loads((res / "run_record.json").read_text())
    assert rec["verdict"] == "SUGGESTIVE" and len(rec["script_sha256"]) == 64 and rec["n_candidates"] == 146 and rec["fetch_pairs"]["P1"]["status"] == "parsed"
    assert set(rec["versions"]) == {"python", "numpy", "scipy", "pandas"} and rec["lock"]["committed"] is True
    md = (res / "RESULTS_TABLES.md").read_text()
    assert "SUGGESTIVE" in md and "S11" in md and "| P1 |" in md
    table = pd.read_csv(res / "rho_P1.csv")
    assert table.shape[0] == 146 and table.loc[table["is_true_drug"], "rank"].iloc[0] == sc["pairs"]["P1"]["rank"]


def test_dry_run_with_a_missing_primary_file_gives_a_two_pair_verdict(dry_run):
    rep = dry_run["no_p2"]["fetch"]
    assert rep["pairs"]["P2"]["status"] == "data not usable"
    summ = dry_run["no_p2"]["scored"]["primary_summary"]
    assert summ["k"] == 2 and summ["successes"] == 2 and summ["verdict"] == "PASS"
    assert "data not usable" in dry_run["no_p2"]["scored"]["pairs"]["P2"]["status"]
    q = summ["S11_null_top14_rate_by_pair"]
    assert abs(summ["S11_exact_chance_shuffled_null"] - q["P1"] * q["P3"]) < 1e-12


def test_scoring_runs_once_unless_a_logged_rerun_is_allowed(dry_run, hg, monkeypatch):
    monkeypatch.setattr(rc, "RES", dry_run["full"]["res"])
    with pytest.raises(SystemExit):
        rc.stage_score(hg, cache=dry_run["full"]["cache"], res_dir=dry_run["full"]["res"])
    again = rc.stage_score(hg, cache=dry_run["full"]["cache"], res_dir=dry_run["full"]["res"], allow_rerun="unit test")
    assert again["primary_summary"]["verdict"] == "SUGGESTIVE"
    assert "scoring re-run allowed: unit test" in (dry_run["full"]["res"] / "DEVIATIONS.md").read_text()


def test_dry_run_is_deterministic(dry_run, hg, monkeypatch):
    monkeypatch.setattr(rc, "RES", dry_run["full"]["res"])
    a = json.loads((dry_run["full"]["res"] / "pair_results.json").read_text())
    rc.stage_score(hg, cache=dry_run["full"]["cache"], res_dir=dry_run["full"]["res"], allow_rerun="determinism check")
    b = json.loads((dry_run["full"]["res"] / "pair_results.json").read_text())
    assert a == b


def test_score_refuses_to_use_its_single_run_without_a_fetch_report(hg, tmp_path):
    with pytest.raises(SystemExit):
        rc.stage_score(hg, cache=tmp_path / "c", res_dir=tmp_path / "r")
    assert not (tmp_path / "r" / "SCORING_DONE.json").exists()


def test_array_rows_with_missing_values_are_dropped_before_mapping(hg):
    probe = dict(pd.read_csv(ROOT / "data/EXPLORATORY_thyroid_reality_check/gpl23159_probe_to_symbol.tsv", sep="\t", dtype=str).to_numpy())
    cl = list(probe)[:6]
    titles = {"GSM1": "BCPAP DMSO (1)", "GSM2": "BCPAP DMSO (2)", "GSM3": "BCPAP DMSO (3)",
              "GSM4": "BCPAP Dabrafenib 2uM (1)", "GSM5": "BCPAP Dabrafenib 2uM (2)", "GSM6": "BCPAP Dabrafenib 2uM (3)"}
    df = pd.DataFrame(np.full((6, 6), 7.0), index=cl, columns=list(titles))
    df.iloc[2, 3] = np.nan                                   # one missing value in one used sample
    Yg, meta = rc.parse_pair("P1", rc.PAIRS["P1"], dict(df=df, titles=titles), hg, probe, None)
    assert probe[cl[2]] not in Yg.index and len(Yg) == len({probe[c] for c in cl}) - 1
