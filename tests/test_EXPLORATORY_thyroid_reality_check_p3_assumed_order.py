#!/usr/bin/env python3
"""Tests for the EXPLORATORY S12 sensitivity script (scripts/EXPLORATORY_thyroid_reality_check_p3_assumed_order.py).

SYNTHETIC data only (no real GEO expression value is read), plus the frozen CellGemma outputs; no network.
Covered: the layout check K0, the outcome-blind checks A1/A2 on ideal and broken structures, the descriptive combined
verdict, the guards (locked score first, locked files verified, run once), and end-to-end runs on fake files that mimic
the real dinaciclib count table ("Sample 1".."Sample 16", CRLF line ends) and its GEO catalogue.
"""
from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "EXPLORATORY_thyroid_reality_check_p3_assumed_order.py"


def _load():
    spec = importlib.util.spec_from_file_location("s12_mod", str(SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


s12 = _load()
rc = s12.rc

# Real GEO titles of GSE114069 in GSM order (GSM3132043 .. GSM3132058), read from the public catalogue on 22 Dec 2026.
REAL_TITLES = [
    "TT 12h_0nM_1", "TT 12h_0nM_2", "TT 12h_10nM_1", "TT 12h_10nM_2", "TT 24h_0nM_1", "TT 24h_0nM_2", "TT 24h_10nM_1",
    "TT 24h_10nM_2", "MZ-CRC-1 12h_0nM_1", "MZ-CRC-1 12h_0nM_2", "MZ-CRC-1 12h_20nM_1", "MZ-CRC-1 12h_20nM_2",
    "MZ-CRC-1 24h_0nM_1", "MZ-CRC-1 24h_0nM_2", "MZ-CRC-1 24h_20nM_1", "MZ-CRC-1 24h_20nM_2"]
SAMPLE_COLS = ["Sample %d" % i for i in range(1, 17)]


@pytest.fixture(autouse=True)
def _no_network_and_fast_permutations(monkeypatch):
    import requests

    def boom(*a, **k):
        raise AssertionError("network access attempted in a test")

    monkeypatch.setattr(requests, "get", boom)
    monkeypatch.setattr(requests, "head", boom)
    monkeypatch.setattr(rc, "N_PERM", 200)


@pytest.fixture(scope="module")
def hg():
    return rc.Hgnc()


@pytest.fixture(scope="module")
def pred(hg):
    return rc.build_predictions(hg)


# ----------------------------------------------------------------------------------------------------------------------
# synthetic worlds
# ----------------------------------------------------------------------------------------------------------------------
def _conditions(order):
    """The 16 samples as (block, hours, dose_on, rep) in the ASSUMED GSM order, or in a broken order."""
    base = [(b, t, d, r) for b in (0, 1) for t in (12, 24) for d in (0, 1) for r in (1, 2)]
    if order == "assumed":
        return base
    if order == "rep_first":                  # inside each block: rep 1 of the four conditions, then rep 2
        out = []
        for b in (0, 1):
            blk = [x for x in base if x[0] == b]
            out += [x for x in blk if x[3] == 1] + [x for x in blk if x[3] == 2]
        return out
    raise ValueError(order)


def _expression(rng, n, plant_votes=None, base_mean=8.0):
    """Mean log2 level per gene and condition effects (strong enough that replicates are each other's nearest neighbour)."""
    return dict(base=rng.normal(base_mean, 1.8, n), cell=rng.normal(0, 1.0, n), t24=rng.normal(0, 0.35, n),
                drug_tt=rng.normal(0, 0.5, n) + (0 if plant_votes is None else 1.0 * plant_votes),
                drug_mz=rng.normal(0, 0.5, n))


def _log2_matrix(rng, conds, e):
    cols = []
    for (b, t, d, r) in conds:
        m = e["base"] + (b == 1) * e["cell"] + (t == 24) * e["t24"] + d * (e["drug_mz"] if b == 1 else e["drug_tt"])
        cols.append(m)
    return np.column_stack(cols)


def _world(pred, seed, order="assumed", plant=True, shuffle_columns=False, n_genes=11000, col_names=None):
    """Returns (counts text bytes (gz), catalogue text, planted info)."""
    rng = np.random.default_rng(seed)
    genes = sorted(rng.choice(list(pred["vocab"]), n_genes, replace=False).tolist())
    gi = [pred["vidx"][g] for g in genes]
    votes = pred["P"]["TT"][pred["didx"]["Dinaciclib"]][gi].astype(float) if plant else None
    e = _expression(rng, len(genes), votes)
    conds = _conditions(order)
    L = _log2_matrix(rng, conds, e)
    depth = rng.uniform(0.85, 1.15, L.shape[1])
    counts = rng.poisson(2.0 ** L * depth)
    if shuffle_columns:
        counts = counts[:, rng.permutation(16)]
    names = col_names or SAMPLE_COLS
    lines = ["\t".join(["Geneid"] + names)]
    lines += ["\t".join([g] + [str(int(x)) for x in counts[i]]) for i, g in enumerate(genes)]
    data = gzip.compress(("\r\n".join(lines) + "\r\n").encode())
    cat = "\n".join("^SAMPLE = GSM%d\n!Sample_title = %s" % (3132043 + i, t) for i, t in enumerate(REAL_TITLES))
    return data, cat


def _write_cache(tmp, data, cat):
    cache = tmp / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    (cache / s12.DATA_FILE).write_bytes(data)
    (cache / (s12.SERIES + "_catalogue.txt")).write_text(cat)
    return cache


def _fake_locked(res, p1=(True, True, 0.093), p2=(True, False, 0.083), verdict="NOT SUPPORTED"):
    res.mkdir(parents=True, exist_ok=True)
    pairs = {}
    for pid, (inf, ok, rate) in (("P1", p1), ("P2", p2)):
        pairs[pid] = dict(informative=inf, success=ok, secondary=dict(S11_null_top14_rate=rate))
    (res / "pair_results.json").write_text(json.dumps(dict(pairs=pairs, primary_summary=dict(verdict=verdict))))
    (res / "SCORING_DONE.json").write_text("{}")


@pytest.fixture
def patched(monkeypatch, pred):
    monkeypatch.setattr(rc, "build_predictions", lambda hg: pred)


# ----------------------------------------------------------------------------------------------------------------------
# tests
# ----------------------------------------------------------------------------------------------------------------------
def test_expected_titles_equal_the_real_geo_listing_with_dose_10_for_tt_and_20_for_mz_crc_1():
    assert s12.EXPECTED_TITLES == REAL_TITLES and len(set(REAL_TITLES)) == 16
    assert all(t.startswith("TT ") and "20nM" not in t for t in REAL_TITLES[:8])
    assert all(t.startswith("MZ-CRC-1 ") and "10nM" not in t for t in REAL_TITLES[8:])


def test_script_cannot_download_and_does_not_edit_the_locked_script():
    src = SCRIPT.read_text()
    assert "import requests" not in src and "download(" not in src and "requests.get" not in src
    assert "write_text" in src and "LOCKED_SCRIPT.write" not in src


def test_k0_layout_accepts_the_real_layout_and_rejects_every_change():
    assert s12.check_layout(SAMPLE_COLS, REAL_TITLES)["ok"]
    assert s12.check_layout([c + "\r" for c in SAMPLE_COLS], REAL_TITLES)["ok"]            # stray CR from CRLF files
    assert not s12.check_layout(SAMPLE_COLS[:15], REAL_TITLES[:15])["ok"]                   # a column missing
    swapped = SAMPLE_COLS[:]
    swapped[3], swapped[4] = swapped[4], swapped[3]
    assert not s12.check_layout(swapped, REAL_TITLES)["ok"]                                  # column order changed
    assert not s12.check_layout(["TT_%d" % i for i in range(16)], REAL_TITLES)["columns_ok"]
    t2 = REAL_TITLES[:]
    t2[6], t2[7] = t2[7], t2[6]
    assert not s12.check_layout(SAMPLE_COLS, t2)["titles_ok"]                                # catalogue order changed
    assert not s12.check_layout(SAMPLE_COLS, REAL_TITLES[::-1])["ok"]


def test_block_checks_pass_on_the_assumed_structure_and_return_only_counts(pred):
    rng = np.random.default_rng(1)
    n = 3000
    e = _expression(rng, n)
    L = _log2_matrix(rng, _conditions("assumed"), e)
    Y = L + rng.normal(0, 0.08, L.shape)
    c = s12.block_checks(Y)
    assert c["A1_ok"] and c["A1_n_own_block_higher"] == 16
    assert c["A2_ok"] and c["A2_n_partner_nearest"] >= 14
    assert all(isinstance(v, (int, bool)) for v in c.values())                               # counts and booleans, no arrays


def test_block_checks_fail_when_columns_are_shuffled_across_blocks():
    rng = np.random.default_rng(2)
    e = _expression(rng, 3000)
    L = _log2_matrix(rng, _conditions("assumed"), e) + rng.normal(0, 0.08, (3000, 16))
    perm = np.random.default_rng(3).permutation(16)
    assert not np.array_equal(perm[:8] < 8, np.ones(8, bool))                                # the shuffle really mixes blocks
    c = s12.block_checks(L[:, perm])
    assert not c["A1_ok"]


def test_block_checks_fail_a2_when_replicates_are_not_adjacent():
    rng = np.random.default_rng(4)
    e = _expression(rng, 3000)
    L = _log2_matrix(rng, _conditions("rep_first"), e) + rng.normal(0, 0.08, (3000, 16))
    c = s12.block_checks(L)
    assert c["A1_ok"] and not c["A2_ok"] and c["A2_n_partner_nearest"] < s12.A2_MIN


@pytest.mark.parametrize("p1,p2,p3x,locked,expect_verdict,expect_diff", [
    ((True, True), (True, False), (True, True), "NOT SUPPORTED", "SUGGESTIVE", True),       # P3x rescues two of three
    ((True, True), (True, True), (True, False), "PASS", "SUGGESTIVE", True),                # locked PASS, P3x fails
    ((True, True), (True, True), (True, True), "PASS", "PASS", False),
    ((True, False), (True, False), (True, False), "NOT SUPPORTED", "NOT SUPPORTED", False),
    ((True, True), (False, False), (True, True), "NO VERDICT", "PASS", True),               # P2 uninformative: k = 2 with P3x
    ((True, True), (False, False), None, "NO VERDICT", "NO VERDICT", False),                # no P3x: nothing changes
])
def test_combine_verdicts_is_the_locked_table_applied_to_p1_p2_and_p3x(p1, p2, p3x, locked, expect_verdict, expect_diff):
    pairs = {"P1": dict(informative=p1[0], success=p1[1], secondary=dict(S11_null_top14_rate=0.093)),
             "P2": dict(informative=p2[0], success=p2[1], secondary=dict(S11_null_top14_rate=0.083))}
    x = None if p3x is None else dict(informative=p3x[0], success=p3x[1], secondary=dict(S11_null_top14_rate=0.129))
    r = s12.combine_verdicts(pairs, x, 146, locked)
    assert r["verdict"] == expect_verdict and r["differs_from_locked"] is expect_diff
    if r["k"] >= 1:
        assert 0 < r["nominal_chance"] <= 1 and 0 < r["S11_exact_chance"] <= 1


def test_run_refuses_before_the_locked_score_exists(tmp_path, hg):
    cache = _write_cache(tmp_path, *_world_small())
    with pytest.raises(SystemExit):
        s12.run(hg=hg, cache=cache, res_dir=tmp_path / "res", check_lock=False)


def _world_small():                                     # a tiny stand-in is enough for guard tests (never scored)
    return gzip.compress(b"Geneid\tSample 1\nA\t1\n"), "^SAMPLE = GSM3132043\n!Sample_title = TT 12h_0nM_1"


def test_run_refuses_when_locked_files_do_not_verify(tmp_path, hg, monkeypatch):
    cache = _write_cache(tmp_path, *_world_small())
    _fake_locked(tmp_path / "res")
    monkeypatch.setattr(rc, "verify_lock", lambda: (14, ["scripts/EXPLORATORY_thyroid_reality_check.py"]))
    with pytest.raises(SystemExit):
        s12.run(hg=hg, cache=cache, res_dir=tmp_path / "res")


def test_end_to_end_planted_signal_is_found_and_outputs_are_written(tmp_path, hg, pred, patched):
    data, cat = _world(pred, seed=11)
    cache, res = _write_cache(tmp_path, data, cat), tmp_path / "res"
    _fake_locked(res)
    locked_bytes = (res / "pair_results.json").read_bytes()
    out = s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False)
    assert out["status"] == "computed", out["status"]
    assert out["K0"]["ok"] and out["checks"]["A1_ok"] and out["checks"]["A2_ok"]
    for pid in ("P3x", "S-cx"):
        r = out["pairs"][pid]
        assert r["informative"] and r["success"] and r["rank"] <= 3, (pid, r.get("status"), r.get("rank"))
        assert r["tier"].startswith("sensitivity") and "ASSUMED COLUMN ORDER" in r["assumption"]
        assert r["parse"]["control_labels"][0].startswith("TT ") and "0nM" in r["parse"]["control_labels"][0]
        assert "10nM" in r["parse"]["treated_labels"][0]
        assert ("24h" if pid == "P3x" else "12h") in r["parse"]["treated_labels"][0]
    cd = out["combined_descriptive"]
    assert cd["locked_verdict"] == "NOT SUPPORTED" and cd["verdict"] == "SUGGESTIVE" and cd["differs_from_locked"]
    for name in ("SENSITIVITY_S12.json", "SENSITIVITY_S12.md", "SENSITIVITY_S12_DONE.json", "rho_P3x_assumed_order.csv", "rho_Scx_assumed_order.csv"):
        assert (res / name).exists(), name
    md = (res / "SENSITIVITY_S12.md").read_text()
    assert "ASSUMED COLUMN ORDER" in md and "Locked headline verdict" in md and "never replaces the locked verdict" in md
    assert (res / "pair_results.json").read_bytes() == locked_bytes                              # locked outputs untouched
    assert set(out["provenance"]) >= {"script_sha256", "locked_script_sha256", "data_file_sha256", "versions"}


def test_end_to_end_run_once_guard_and_logged_rerun(tmp_path, hg, pred, patched):
    data, cat = _world(pred, seed=12)
    cache, res = _write_cache(tmp_path, data, cat), tmp_path / "res"
    _fake_locked(res)
    s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False)
    with pytest.raises(SystemExit):
        s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False)
    s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False, allow_rerun="unit test")
    assert "S12 re-run allowed: unit test" in (res / "DEVIATIONS.md").read_text()


def test_end_to_end_is_deterministic(tmp_path, hg, pred, patched):
    data, cat = _world(pred, seed=13)
    outs = []
    for tag in ("a", "b"):
        base = tmp_path / tag
        cache, res = _write_cache(base, data, cat), base / "res"
        _fake_locked(res)
        outs.append(s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False))
    for pid in ("P3x", "S-cx"):
        a, b = outs[0]["pairs"][pid], outs[1]["pairs"][pid]
        assert a["rank"] == b["rank"] and a["secondary"]["S11_null_top14_rate"] == b["secondary"]["S11_null_top14_rate"]
        assert a["rho_true"] == b["rho_true"]


def test_end_to_end_shuffled_columns_stop_at_a1_and_score_nothing(tmp_path, hg, pred, patched):
    data, cat = _world(pred, seed=14, shuffle_columns=True)
    cache, res = _write_cache(tmp_path, data, cat), tmp_path / "res"
    _fake_locked(res)
    out = s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False)
    assert out["status"].startswith("assumed order not supported") and "A1" in out["status"]
    assert out["pairs"] == {} and "combined_descriptive" not in out
    assert not (res / "rho_P3x_assumed_order.csv").exists() and (res / "SENSITIVITY_S12.md").exists()


def test_end_to_end_replicate_first_order_stops_at_a2(tmp_path, hg, pred, patched):
    data, cat = _world(pred, seed=15, order="rep_first")
    cache, res = _write_cache(tmp_path, data, cat), tmp_path / "res"
    _fake_locked(res)
    out = s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False)
    assert out["status"].startswith("assumed order not supported") and "A2" in out["status"]
    assert out["pairs"] == {}


def test_end_to_end_unexpected_column_names_stop_at_k0(tmp_path, hg, pred, patched):
    data, cat = _world(pred, seed=16, col_names=["TT%d" % i for i in range(16)])
    cache, res = _write_cache(tmp_path, data, cat), tmp_path / "res"
    _fake_locked(res)
    out = s12.run(hg=hg, cache=cache, res_dir=res, check_lock=False)
    assert out["status"].startswith("assumed order not supported") and "K0" in out["status"]
    assert "checks" not in out and out["pairs"] == {}


def test_main_prints_no_expression_values(tmp_path, hg, pred, patched, capsys, monkeypatch):
    data, cat = _world(pred, seed=17)
    cache, res = _write_cache(tmp_path, data, cat), tmp_path / "res"
    _fake_locked(res)
    monkeypatch.setattr(rc, "CACHE", cache)
    monkeypatch.setattr(rc, "RES", res)
    monkeypatch.setattr(rc, "verify_lock", lambda: (14, []))
    monkeypatch.setattr(rc, "Hgnc", lambda *a, **k: hg)
    assert s12.main([]) == 0
    text = capsys.readouterr().out
    assert "S12 status: computed" in text and "A1_n_own_block_higher" in text
    assert not any(g in text for g in ("DUSP6", "TP53", "MYC"))                                  # no gene-level output
