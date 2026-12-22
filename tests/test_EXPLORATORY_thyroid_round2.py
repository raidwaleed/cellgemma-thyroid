#!/usr/bin/env python3
"""Tests for the EXPLORATORY thyroid reality check, ROUND 2 (scripts/EXPLORATORY_thyroid_round2.py and
runpod/EXPLORATORY_run_round2_runpod.py). Protocol: notes/EXPLORATORY_PROTOCOL_thyroid_round2.md.

These tests use SYNTHETIC measured data only (no real GEO expression value is ever read), the existing frozen CellGemma outputs,
and the CPU fake generator of the runner. They never touch the network and never write into the repository.

Covered:
  1. integrity (frozen files, Round 1 lock), file labels, no network, blinding structure of the stages
  2. the exact within-line pairing test: minimum p per configuration, brute-force equivalence, hub invariance, calibration
  3. the decision table (PASS / SUGGESTIVE / NOT SUPPORTED / NO VERDICT) and the percentile definition
  4. model side: new vote vectors, the G-gen drift gate (pass, wrong drug, drift, incomplete)
  5. gates and planted signals on synthetic measured data; secondary endpoints; leave-one-pair-out
  6. the manifest, the 13-condition table, the structure table and the class lists agree with each other and the repo
  7. a full dry run of the score stage on synthetic files, and its safety rails (runs once, needs G-gen, needs the lock)
  8. the generation runner: plan mode, fake-generator run, columns, resume
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import math
import os
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "EXPLORATORY_thyroid_round2.py"
RUNNER = ROOT / "runpod" / "EXPLORATORY_run_round2_runpod.py"


def _load():
    spec = importlib.util.spec_from_file_location("r2_mod", str(SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["r2_mod"] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


r2 = _load()
R1 = r2.R1


@pytest.fixture(autouse=True)
def _no_network_and_fast_permutations(monkeypatch):
    import requests

    def boom(*a, **k):
        raise AssertionError("network access attempted in a unit test")

    monkeypatch.setattr(requests, "get", boom)
    monkeypatch.setattr(r2, "N_PERM", 200)


@pytest.fixture(scope="module")
def hg():
    return R1.Hgnc()


@pytest.fixture(scope="module")
def pred(hg):
    return R1.build_predictions(hg)


@pytest.fixture(scope="module")
def specs():
    return r2.load_manifest()


# ----------------------------------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------------------------------
_APPROVED: list = []


def _scramble(text, shift: int = 997) -> str:
    """Relabel every called gene by a shift through the sorted list of approved HGNC symbols (sign kept): the result has the donor's
    sparsity and size but a gene set that is unlike any panel drug's. Each new drug gets its own shift, so the fake new drugs are also
    unlike each other (otherwise their shared relabelled 'template' would make them rank first under each other's responses)."""
    if not _APPROVED:
        _APPROVED.extend(sorted(R1.Hgnc().approved))
    idx = {g: i for i, g in enumerate(_APPROVED)}
    out = []
    for t in str(text).split():
        g = t[1:].upper() if len(t) > 1 and t[0] in "+-" else None
        out.append(t[0] + _APPROVED[(idx[g] + shift) % len(_APPROVED)] if g in idx else t)
    return " ".join(out)


def fake_new_csv(tmp_path: Path, mode: str = "same") -> Path:
    """39 generations (13 conditions x 3 repeats) assembled from EXISTING outputs. mode 'same': bridging conditions use the very same
    drug's rows (G-gen must pass), the 10 others borrow other panel drugs' rows under the new names; 'wrong': bridging conditions
    use unrelated drugs; 'drift': 'same' but called genes doubled; 'nocap': 'same' but no generation stops at the token cap."""
    R = pd.concat([pd.read_csv(ROOT / p) for p in R1.RAW_OUTPUTS], ignore_index=True)
    cond = r2.read_conditions()
    excl = {"DMSO", "Dabrafenib", "NU7441", "Trametinib", "PD0325901", "Selumetinib", "Refametinib", "SB590885", "PLX-4720"}
    names = [d for d in sorted(set(R.drug_name)) if d not in excl]
    borrow, wrong = names[:10], names[60:63]            # deterministic: borrowed rows stand in for the new drugs; 'wrong' = unrelated drugs
    assert len(borrow) == 10 and len(wrong) == 3
    out, bi, ni = [], 0, 0
    for r in cond.itertuples():
        if r.role == "bridging":
            src = r.drug if mode != "wrong" else wrong[bi]
            bi += 1
            lab, did = r.drug, None
        else:
            src, lab, did = borrow[ni], r.drug, "R2_" + r.drug.upper()
            ni += 1
        rows = R[(R.cell_line == r.line) & (R.drug_name == src)].sort_values("rep").copy()
        assert len(rows) == 3
        rows["drug_name"] = lab
        if did:
            rows["drug_id"] = did
            rows["raw_text"] = rows.raw_text.map(lambda t, k=ni: _scramble(t, 997 + 1301 * k))   # unlike every panel drug and every other new drug
        out.append(rows)
    X = pd.concat(out, ignore_index=True)
    if mode == "drift":
        X["n_up"], X["n_down"] = X.n_up * 2, X.n_down * 2
    if mode == "nocap":
        X["finished_eos"] = 1
    p = tmp_path / "new_runs.csv"
    X.to_csv(p, index=False)
    return p


def synth_canon(pred, vec=None, m=3, effect=0.6, bg=0.4, noise=0.3, seed=0, mpas_down=False):
    """Genes x [C1..Cm, T1..Tm] log2 matrix over the real model vocabulary. If vec is given, the treatment effect on every gene
    carries effect * vec (the true drug's own mean vote vector), on top of a replicate-shared background shift."""
    rng = np.random.default_rng(seed)
    genes = pred["vocab"]
    G = len(genes)
    base, shift = rng.normal(8, 2, G), rng.normal(0, bg, G)
    for g in R1.MPAS:                                   # the ten MAPK output genes are well expressed (so gate G2 can be evaluated)
        if g in pred["vidx"]:
            base[pred["vidx"][g]] = 13.0
    C = base[:, None] + rng.normal(0, noise, (G, m))
    T = base[:, None] + shift[:, None] + rng.normal(0, noise, (G, m))
    if vec is not None:
        T = T + effect * np.asarray(vec, float)[:, None]
    cols = ["C%d" % i for i in range(1, m + 1)] + ["T%d" % i for i in range(1, m + 1)]
    df = pd.DataFrame(np.hstack([C, T]), index=genes, columns=cols)
    if mpas_down:
        for g in R1.MPAS:
            if g in df.index:
                df.loc[g, ["T%d" % i for i in range(1, m + 1)]] -= 3.0
    return df


def true_vector(pred, newv, line, drug):
    if drug in pred["didx"]:
        return pred["P"][line][pred["didx"][drug]].astype(float)
    return np.asarray(newv[(line, drug)], float)


def spec_with_m(specs, key):
    return dict(specs[key])


# ----------------------------------------------------------------------------------------------------------------------
# 1. integrity, labels, no network, blinding structure
# ----------------------------------------------------------------------------------------------------------------------
def test_frozen_checksums_intact():
    lines = [ln for ln in (ROOT / "FROZEN_SHA256SUMS.txt").read_text(encoding="utf-8").strip().splitlines()
             if ln.strip() and not ln.strip().startswith("#")]
    assert len(lines) == 10
    for line in lines:
        exp, rel = line.split(None, 1)
        assert hashlib.sha256((ROOT / rel.strip()).read_bytes()).hexdigest() == exp, "Frozen file modified: " + rel


def test_round1_lock_still_intact():
    n, bad = R1.verify_lock()
    assert n == 14 and bad == []


def test_file_names_carry_the_exploratory_label():
    for p in (SCRIPT, RUNNER, Path(__file__), ROOT / "notes" / "EXPLORATORY_PROTOCOL_thyroid_round2.md"):
        assert "EXPLORATORY" in p.name
    assert "EXPLORATORY" in (SCRIPT.read_text().splitlines()[1])
    assert "EXPLORATORY" in RUNNER.read_text().split('"""')[1]


def test_no_secrets_or_personal_strings_in_new_files():
    bad = ("@gmail", "password", "api_key", "apikey", "token=", "raidwaleed")
    for p in (SCRIPT, RUNNER):
        t = p.read_text().lower()
        for w in bad:
            assert w not in t.replace("raidwaleed/cellgemma-thyroid", ""), (p.name, w)


def _called_names(fn):
    return {n.id for n in ast.walk(fn) if isinstance(n, ast.Name)} | {n.attr for n in ast.walk(fn) if isinstance(n, ast.Attribute)}


def test_fetch_stage_cannot_see_model_outputs():
    """Blinding structure: the fetch stage and the fetch branch of main() never reference model outputs, vote vectors or G-gen results."""
    tree = ast.parse(SCRIPT.read_text())
    forbidden = {"build_predictions", "RAW_OUTPUTS", "NEW_CSV", "build_new_vectors", "ggen_report", "pct_for", "analyse_response", "run_scoring"}
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "stage_fetch")
    assert not (_called_names(fn) & forbidden)


def test_no_fetch_or_scoring_report_exists_before_the_lock_and_the_go():
    """The readers are written (tests in test_EXPLORATORY_thyroid_round2_readers.py use temporary folders only); nothing may have
    produced a fetch report, a scoring marker or a run record in the real results folder before the lock commit and Raidh's go."""
    for name in ("fetch_report.json", "SCORING_DONE.json", "run_record.json", "pair_results.json"):
        assert not (ROOT / "results" / "EXPLORATORY_thyroid_round2" / name).exists(), name


def test_stage_score_needs_fetch_and_ggen_reports(tmp_path, hg):
    with pytest.raises(SystemExit) as e:
        r2.stage_score(hg, cache=tmp_path, res_dir=tmp_path)
    assert "fetch" in str(e.value)
    (tmp_path / "fetch_report.json").write_text(json.dumps(dict(pairs={})))
    with pytest.raises(SystemExit) as e:
        r2.stage_score(hg, cache=tmp_path, res_dir=tmp_path)
    assert "G-gen" in str(e.value)


def test_main_refuses_without_a_lock(capsys, monkeypatch, tmp_path):
    monkeypatch.setattr(r2, "LOCK_FILE", tmp_path / "missing_lock.txt")
    assert r2.main(["verify-lock"]) == 2
    assert r2.main(["score"]) == 2
    assert "REFUSING" in capsys.readouterr().out


def test_ggen_and_fetch_refuse_without_a_committed_lock(capsys, monkeypatch):
    """Even when every locked file matches its hash, the stages that evaluate new model outputs (ggen) or download measured files (fetch)
    refuse unless the lock file itself is committed; fetch also needs the committed G-gen report. --no-lock-check logs a deviation."""
    calls = []
    monkeypatch.setattr(r2, "verify_lock", lambda *a, **k: (20, []))                                    # hashes match ...
    monkeypatch.setattr(r2, "git_state", lambda *a, **k: {"committed": False, "porcelain": "?? lock"})  # ... but nothing is committed
    monkeypatch.setattr(R1, "Hgnc", lambda: object())
    monkeypatch.setattr(r2, "stage_ggen", lambda hg, **k: calls.append("ggen"))
    monkeypatch.setattr(r2, "stage_fetch", lambda hg, **k: calls.append("fetch"))
    monkeypatch.setattr(r2, "log_deviation", lambda msg, *a, **k: calls.append("deviation: " + msg))
    assert r2.main(["ggen"]) == 2 and r2.main(["fetch"]) == 2
    assert capsys.readouterr().out.count("REFUSING") == 2 and calls == []
    assert r2.main(["ggen", "--no-lock-check", "unit test"]) == 0
    assert calls[0].startswith("deviation: ggen without a committed lock") and calls[-1] == "ggen"
    monkeypatch.setattr(r2, "git_state", lambda *a, **k: {"committed": True, "porcelain": ""})
    calls.clear()
    assert r2.main(["fetch"]) == 0 and calls == ["fetch"]


def test_verify_lock_detects_modification(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("x")
    lock = tmp_path / "lock.txt"
    lock.write_text("%s  a.txt\n" % hashlib.sha256(b"x").hexdigest())
    assert r2.verify_lock(lock, tmp_path) == (1, [])
    f.write_text("y")
    assert r2.verify_lock(lock, tmp_path) == (1, ["a.txt"])


# ----------------------------------------------------------------------------------------------------------------------
# 2. the exact pairing test
# ----------------------------------------------------------------------------------------------------------------------
def diag_mat(n, hi=Fraction(1, 146), lo=Fraction(100, 146)):
    return [[hi if a == b else lo for b in range(n)] for a in range(n)]


@pytest.mark.parametrize("cfg,p", [((4, 4), Fraction(1, 576)), ((3, 4), Fraction(1, 144)), ((3, 3), Fraction(1, 36)),
                                   ((4,), Fraction(1, 24)), ((3,), Fraction(1, 6))])
def test_minimum_p_matches_the_protocol(cfg, p):
    ex = r2.exact_pairing_p([diag_mat(n) for n in cfg])
    assert ex["p"] == p and ex["count"] == 1 and ex["total"] == math.prod(math.factorial(n) for n in cfg)


def test_exact_p_equals_brute_force_with_ties():
    rng = np.random.default_rng(5)
    for _ in range(25):
        n1, n2 = rng.integers(2, 5), rng.integers(2, 5)
        mats = [[[Fraction(int(rng.integers(1, 6)), 7) for _ in range(n)] for _ in range(n)] for n in (n1, n2)]   # many ties
        obs = sum(M[b][b] for M in mats for b in range(len(M)))
        cnt = tot = 0
        for s1 in itertools.permutations(range(n1)):
            for s2 in itertools.permutations(range(n2)):
                t = sum(mats[0][s1[b]][b] for b in range(n1)) + sum(mats[1][s2[b]][b] for b in range(n2))
                tot += 1
                cnt += t <= obs
        ex = r2.exact_pairing_p(mats)
        assert (ex["count"], ex["total"], ex["p"]) == (cnt, tot, Fraction(cnt, tot))


def test_hub_rows_and_easy_columns_change_nothing():
    """Adding any drug-level effect (row) and response-level effect (column) leaves the null and the observed total shifted by the same
    constant, so p is unchanged. This is why a 'hub' drug or an 'easy' response cannot create a signal."""
    rng = np.random.default_rng(9)
    for _ in range(20):
        n = 4
        M = [[int(rng.integers(0, 100)) for _ in range(n)] for _ in range(n)]
        a, b = rng.integers(-50, 50, n), rng.integers(-50, 50, n)
        M2 = [[M[i][j] + int(a[i]) + int(b[j]) for j in range(n)] for i in range(n)]
        assert r2.exact_pairing_p([M])["p"] == r2.exact_pairing_p([M2])["p"]


def test_null_calibration_of_the_pairing_test():
    """With responses unrelated to drugs (random matrices with strong row and column effects) p is uniform-ish and P(p <= .05) <= .05."""
    rng = np.random.default_rng(11)
    ps = []
    for _ in range(2500):
        mats = []
        for n in (4, 4):
            row, col = rng.normal(0, 3, n), rng.normal(0, 3, n)
            mats.append([[Fraction(int(round(1000 * (rng.normal() + row[a] + col[b])))) for b in range(n)] for a in range(n)])
        ps.append(float(r2.exact_pairing_p(mats)["p"]))
    ps = np.array(ps)
    assert (ps <= 0.05).mean() <= 0.05 + 3 * math.sqrt(0.05 * 0.95 / len(ps))
    assert (ps <= 0.01).mean() <= 0.01 + 3 * math.sqrt(0.01 * 0.99 / len(ps))
    assert 0.45 <= ps.mean() <= 0.60                      # discrete test: slightly above 0.5 because ties and the identity count


def test_single_line_and_three_line_shapes():
    assert r2.exact_pairing_p([diag_mat(3), diag_mat(3), diag_mat(2)])["total"] == 6 * 6 * 2
    with pytest.raises(AssertionError):
        r2.exact_pairing_p([[[Fraction(1)] * 2] * 3])        # not square


# ----------------------------------------------------------------------------------------------------------------------
# 3. decision table and percentile definition
# ----------------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("n_by,p,g,want", [
    ({"a": 4, "b": 4}, Fraction(1, 576), True, "PASS"),
    ({"a": 4, "b": 4}, Fraction(5, 576), True, "PASS"),             # 0.0087 <= 0.01
    ({"a": 4, "b": 4}, Fraction(6, 576), True, "SUGGESTIVE"),       # 0.0104 > 0.01
    ({"a": 4, "b": 4}, Fraction(28, 576), True, "SUGGESTIVE"),      # 0.0486 <= 0.05
    ({"a": 4, "b": 4}, Fraction(29, 576), True, "NOT SUPPORTED"),   # 0.0503 > 0.05
    ({"a": 3, "b": 4}, Fraction(1, 144), True, "PASS"),
    ({"a": 3, "b": 3}, Fraction(1, 36), True, "SUGGESTIVE"),        # PASS unreachable with 3 + 3
    ({"a": 4}, Fraction(1, 24), True, "SUGGESTIVE"),                # single line of 4: best SUGGESTIVE
    ({"a": 3}, Fraction(1, 6), True, "NO VERDICT"),                 # smallest p 0.17
    ({"a": 2, "b": 2}, None, True, "NO VERDICT"),
    ({"a": 4, "b": 2}, Fraction(1, 24), True, "SUGGESTIVE"),        # line b (2) is not in the test; line a alone
    ({"a": 4, "b": 4}, Fraction(1, 576), False, "NO VERDICT"),      # G-gen failed
    ({}, None, True, "NO VERDICT"),
])
def test_decision_table(n_by, p, g, want):
    assert r2.decide(n_by, p, g)[0] == want


def test_pass_needs_both_lines_and_four_responses():
    """PASS is reachable only when the smallest possible p is <= 0.01: that needs a product of factorials >= 100."""
    for n_by in ({"a": 3, "b": 3}, {"a": 4}, {"a": 3}):
        total = math.prod(math.factorial(n) for n in n_by.values())
        assert Fraction(1, total) > Fraction(1, 100)
    for n_by in ({"a": 4, "b": 4}, {"a": 3, "b": 4}):
        total = math.prod(math.factorial(n) for n in n_by.values())
        assert Fraction(1, total) <= Fraction(1, 100)


def test_percentile_definition_panel_and_new_drug(pred):
    rho = np.linspace(0.5, -0.5, 146)                  # panel drug i has rank i+1 (no ties)
    bundle = dict(rho=rho, cols=[0, 1, 2], zr=np.array([1.0, 0.0, 0.0]))
    d5 = pred["drugs"][4]
    pct, rank, _ = r2.pct_for(d5, "8505C", bundle, pred, {})
    assert rank == 5 and pct == Fraction(5, 146)       # (1 + 4 others at least as high) / (145 + 1)
    tied = rho.copy()
    tied[6] = tied[4]                                  # a tie against the drug counts against it
    _, rank_t, _ = r2.pct_for(d5, "8505C", dict(bundle, rho=tied), pred, {})
    assert rank_t == 6
    # new drug: percentile among 146 panel drugs with denominator 147; vector concentrated on gene 0 gives rho = +1 vs z ranks
    v = np.zeros(len(pred["vocab"]))
    v[[0, 1, 2]] = [1.0, -1.0, 0.0]
    newv = {("8505C", "Foo"): v}
    zr = R1.rank_vec_unit(np.array([3.0, 1.0, 2.0]))
    b = dict(rho=np.full(146, 0.2), cols=[0, 1, 2], zr=zr)
    pct_n, rank_n, rv = r2.pct_for("Foo", "8505C", b, pred, newv)
    assert rv == pytest.approx(1.0) and rank_n == 1 and pct_n == Fraction(1, 147)
    b2 = dict(b, rho=np.full(146, 2.0))                # every panel drug scores higher
    assert r2.pct_for("Foo", "8505C", b2, pred, newv)[0] == Fraction(147, 147)


def test_percentile_is_exact_fraction_so_ties_across_denominators_compare_exactly():
    assert Fraction(2, 146) != Fraction(2, 147)
    assert Fraction(146, 146) == Fraction(147, 147) == 1


# ----------------------------------------------------------------------------------------------------------------------
# 4. model side: new vectors and the G-gen drift gate
# ----------------------------------------------------------------------------------------------------------------------
def test_new_vectors_reproduce_existing_vote_vectors(tmp_path, hg, pred):
    csvp = fake_new_csv(tmp_path)
    newv, outside = r2.build_new_vectors(hg, pred, csvp)
    assert len(newv) == 13 and outside >= 0                       # the 10 relabelled new drugs may call genes outside the vocabulary
    for line, drug in (("8505C", "Dabrafenib"), ("8505C", "NU7441"), ("CAL-62", "Dabrafenib")):
        np.testing.assert_allclose(newv[(line, drug)], pred["P"][line][pred["didx"][drug]].astype(float), atol=1e-6)


def test_new_vectors_demand_exactly_three_repeats(tmp_path, hg, pred):
    X = pd.read_csv(fake_new_csv(tmp_path))
    p = tmp_path / "short.csv"
    X.iloc[:-1].to_csv(p, index=False)
    with pytest.raises(AssertionError):
        r2.build_new_vectors(hg, pred, p)


def test_ggen_passes_when_new_runs_equal_existing(tmp_path, hg, pred):
    rep = r2.ggen_report(hg, pred, fake_new_csv(tmp_path))
    assert rep["ok"] and rep["complete_13_conditions"] and rep["n_new_generations"] == 39
    assert [c["rank"] for c in rep["bridging"]] == [1, 1, 1]
    assert rep["called_genes"]["within_25pct"] and rep["token_cap_share"]["within_25pct"]


def test_ggen_fails_when_bridging_conditions_hold_other_drugs(tmp_path, hg, pred):
    rep = r2.ggen_report(hg, pred, fake_new_csv(tmp_path, "wrong"))
    assert not rep["ok"] and not rep["rank_criterion_ok"] and rep["n_bridging_rank_ok"] < 2


def test_ggen_fails_on_called_gene_drift(tmp_path, hg, pred):
    rep = r2.ggen_report(hg, pred, fake_new_csv(tmp_path, "drift"))
    assert not rep["ok"] and not rep["called_genes"]["within_25pct"]


def test_ggen_fails_when_no_generation_hits_the_token_cap(tmp_path, hg, pred):
    rep = r2.ggen_report(hg, pred, fake_new_csv(tmp_path, "nocap"))
    assert not rep["ok"] and not rep["token_cap_share"]["within_25pct"]


def test_ggen_fails_when_a_condition_is_missing(tmp_path, hg, pred):
    X = pd.read_csv(fake_new_csv(tmp_path))
    p = tmp_path / "incomplete.csv"
    X[~((X.cell_line == "B-CPAP") & (X.drug_name == "Y15"))].to_csv(p, index=False)
    rep = r2.ggen_report(hg, pred, p)
    assert not rep["ok"] and not rep["complete_13_conditions"]


def test_ggen_one_of_three_is_not_enough(tmp_path, hg, pred):
    """Two of three bridging combinations must rank in the top 14: make exactly one combination wrong."""
    X = pd.read_csv(fake_new_csv(tmp_path))
    R = pd.concat([pd.read_csv(ROOT / p) for p in R1.RAW_OUTPUTS], ignore_index=True)
    unrelated = sorted(set(R.drug_name) - {"DMSO", "Dabrafenib", "NU7441", "Trametinib", "PD0325901", "Selumetinib", "Refametinib", "SB590885", "PLX-4720"})[60]
    sel = (X.cell_line == "8505C") & (X.drug_name == "Dabrafenib")
    other = R[(R.cell_line == "8505C") & (R.drug_name == unrelated)].sort_values("rep")
    for col in ("raw_text", "n_up", "n_down", "new_tokens", "finished_eos"):
        X.loc[sel, col] = other[col].to_numpy()
    p = tmp_path / "one_wrong.csv"
    X.to_csv(p, index=False)
    rep = r2.ggen_report(hg, pred, p)
    assert rep["n_bridging_rank_ok"] == 2 and rep["rank_criterion_ok"]
    X2 = X.copy()
    sel2 = (X2.cell_line == "CAL-62") & (X2.drug_name == "Dabrafenib")
    other2 = R[(R.cell_line == "CAL-62") & (R.drug_name == unrelated)].sort_values("rep")
    for col in ("raw_text", "n_up", "n_down", "new_tokens", "finished_eos"):
        X2.loc[sel2, col] = other2[col].to_numpy()
    p2 = tmp_path / "two_wrong.csv"
    X2.to_csv(p2, index=False)
    assert r2.ggen_report(hg, pred, p2)["n_bridging_rank_ok"] == 1 and not r2.ggen_report(hg, pred, p2)["ok"]


def test_ggen_noise_check_script_agrees_with_the_gate(tmp_path, hg, pred):
    """The committed model-only noise check (scripts/..._ggen_noise_check.py) uses the gate's tolerance, the gate's reference
    outputs and the 13-condition plan's line mix; a small rerun reproduces the committed reference numbers."""
    spec = importlib.util.spec_from_file_location("r2_noise_check", str(ROOT / "scripts" / "EXPLORATORY_thyroid_round2_ggen_noise_check.py"))
    nc = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(nc)
    assert nc.TOL == r2.GGEN_TOL and nc.RAW_OUTPUTS == [str(x) for x in R1.RAW_OUTPUTS]
    res = nc.run(n_draws=300, seed=3)
    assert res["conditions_per_line"] == {"8505C": 5, "B-CPAP": 2, "CAL-62": 6} and res["n_generations_per_draw"] == 39
    assert res["reference"]["n_generations"] == 1314 and res["n_false_alarms"]["either"] == 0
    rep = r2.ggen_report(hg, pred, fake_new_csv(tmp_path))
    assert rep["called_genes"]["existing_mean"] == pytest.approx(res["reference"]["mean_called_genes"])
    assert rep["token_cap_share"]["existing"] == pytest.approx(res["reference"]["token_cap_share"])
    assert rep["called_genes"]["n_existing"] == res["reference"]["n_generations"]
    saved = json.loads((ROOT / "results" / "EXPLORATORY_thyroid_round2" / "ggen_noise_check.json").read_text())
    assert saved["n_draws"] == 20000 and saved["reference"] == res["reference"] and saved["raw_output_sha256"] == res["raw_output_sha256"]


def test_stage_ggen_writes_reports(tmp_path, hg, pred):
    res = tmp_path / "res"
    rep = r2.stage_ggen(hg, res_dir=res, new_csv=fake_new_csv(tmp_path), pred=pred)
    assert rep["ok"] and (res / "ggen_report.json").exists() and "PASS" in (res / "GGEN_REPORT.md").read_text()
    with pytest.raises(SystemExit):
        r2.stage_ggen(hg, res_dir=res, new_csv=tmp_path / "does_not_exist.csv", pred=pred)


def test_unit_rank_safe_constant_vector():
    assert not np.any(r2.unit_rank_safe(np.zeros(10)))
    v = r2.unit_rank_safe(np.array([3.0, 1.0, 2.0, 2.0]))
    assert abs(float(np.linalg.norm(v)) - 1.0) < 1e-12 and abs(float(v.sum())) < 1e-12


# ----------------------------------------------------------------------------------------------------------------------
# 5. gates, planted signals, secondary endpoints, leave-one-pair-out
# ----------------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def newv13(tmp_path_factory, hg, pred):
    p = fake_new_csv(tmp_path_factory.mktemp("newcsv"))
    nv, _ = r2.build_new_vectors(hg, pred, p)
    return nv


def test_planted_signal_ranks_first_for_panel_and_new_drugs(pred, specs, newv13):
    for key, line, drug in (("A3", "8505C", "NU7441"), ("B5", "8505C", "Auranofin"), ("B1", "CAL-62", "THZ531")):
        spec = spec_with_m(specs, key)
        v = true_vector(pred, newv13, line, drug)
        res, b = r2.analyse_response(key, spec, synth_canon(pred, v, m=spec["m"], seed=1), pred, newv13)
        assert res["informative"] and res["rank"] == 1, (key, res["rank"])
        assert res["true_scores"][drug]["pct_exact"] in ("1/146", "1/147")


def test_new_drug_percentile_uses_147_and_panel_drug_146(pred, specs, newv13):
    spec = spec_with_m(specs, "B5")
    res, _ = r2.analyse_response("B5", spec, synth_canon(pred, true_vector(pred, newv13, "8505C", "Auranofin"), m=spec["m"], seed=2), pred, newv13)
    assert res["true_scores"]["Auranofin"]["pct_exact"] == "1/147"
    spec = spec_with_m(specs, "A3")
    res, _ = r2.analyse_response("A3", spec, synth_canon(pred, true_vector(pred, newv13, "8505C", "NU7441"), m=spec["m"], seed=3), pred, newv13)
    assert res["true_scores"]["NU7441"]["pct_exact"] == "1/146"


def test_null_response_gives_scattered_ranks(pred, specs, newv13):
    ranks = []
    for k in range(8):
        spec = spec_with_m(specs, "A3")
        res, _ = r2.analyse_response("A3", spec, synth_canon(pred, None, m=spec["m"], seed=100 + k), pred, newv13)
        assert res["informative"]
        ranks.append(res["rank"])
    assert min(ranks) > 1 and max(ranks) > 40 and 20 < np.mean(ranks) < 120


def test_gate_g0_too_few_genes(pred, specs, newv13):
    spec = spec_with_m(specs, "A3")
    c = synth_canon(pred, None, m=spec["m"], seed=1).iloc[:4000]          # 60% of 4000 = 2400 < 5000
    res, b = r2.analyse_response("A3", spec, c, pred, newv13)
    assert not res["informative"] and "G0" in res["status"] and b is None
    res2, _ = r2.analyse_response("A3", spec, c.iloc[:5], pred, newv13)
    assert "too few genes" in res2["status"]


def test_gate_g1_unreliable_contrast(pred, specs, newv13):
    spec = spec_with_m(specs, "A3")
    c = synth_canon(pred, None, m=spec["m"], bg=0.0, noise=1.0, seed=4)     # no replicate-shared effect: contrasts are noise
    res, b = r2.analyse_response("A3", spec, c, pred, newv13)
    assert not res["informative"] and "G1" in res["status"] and res["gates"]["G1"]["r_SB"] < 0.5


def test_gate_g2_applies_to_braf_and_mek_pairs_only(pred, specs, newv13):
    for key, line, drug in (("A1", "8505C", "Dabrafenib"), ("B6", "8505C", "U0126"), ("B7", "CAL-62", "U0126")):
        spec = spec_with_m(specs, key)
        assert spec["g2"]
        v = true_vector(pred, newv13, line, drug)
        bad, _ = r2.analyse_response(key, spec, synth_canon(pred, v, m=spec["m"], seed=5, mpas_down=False), pred, newv13)
        good, b = r2.analyse_response(key, spec, synth_canon(pred, v, m=spec["m"], seed=5, mpas_down=True), pred, newv13)
        assert (not bad["informative"] and "G2" in bad["status"]) or bad["gates"]["G2"]["frac_down"] >= 0.7
        assert good["informative"] and good["gates"]["G2"]["ok"]
    assert not any(specs[k]["g2"] for k in specs if specs[k]["pair"] not in ("A1", "B6", "B7"))


def test_secondary_endpoints_content(pred, specs, newv13):
    spec = spec_with_m(specs, "B6")                 # new drug U0126: S3 MEK class, S10, no S9
    res, b = r2.analyse_response("B6", spec, synth_canon(pred, true_vector(pred, newv13, "8505C", "U0126"), m=spec["m"], seed=6, mpas_down=True), pred, newv13)
    sec = r2.secondary_for_response(spec, res, b, pred, newv13, seed=1)
    assert sec["S3_class"] == "MEK" and sec["S3_members"] == list(r2.CLASSES["MEK"]) and sec["S3_chance"] == pytest.approx(R1.class_chance(4))
    assert "S9_line_rank" not in sec and set(sec["S10_mpas"]) == set(R1.MPAS)
    ent = sec["per_drug"]["U0126"]
    assert ent["rank"] == 1 and ent["N"] == 147 and ent["S1_top14"] and not ent["S4_inverted_bottom14"]
    assert 0.0 <= ent["S11_null_top14_rate"] <= 0.3
    spec = spec_with_m(specs, "A1")                 # panel drug: S9 line retrieval and S3 BRAF class
    res, b = r2.analyse_response("A1", spec, synth_canon(pred, true_vector(pred, newv13, "8505C", "Dabrafenib"), m=spec["m"], seed=7, mpas_down=True), pred, newv13)
    sec = r2.secondary_for_response(spec, res, b, pred, newv13, seed=2)
    assert sec["S3_class"] == "BRAF" and sec["S3_best_class_rank"] == 1 and sec["S9_line_rank"] == 1 and sec["per_drug"]["Dabrafenib"]["N"] == 146
    for k in ("S5_DMSO_position", "S5_mean_template_position"):
        assert 1 <= sec[k] <= 147


def test_s11_panel_and_new_null_agree_with_round1_logic(pred):
    Ru = R1.rank_rows_unit(pred["P"]["8505C"][:, :3000].astype(float))
    a = R1.permutation_null_ranks(Ru, 7, 3000, seed=1, n_perm=300)
    # the new-drug version applied to a panel drug's own row differs only by counting the drug itself among the 146
    ru_new = Ru[7]
    b = r2.null_ranks_new(np.delete(Ru, 7, axis=0), ru_new, 3000, seed=1, n_perm=300)
    assert a.shape == b.shape and np.all(b >= 1) and np.all(b <= 146)


def _plant_all(pred, specs, newv, keys=None, effect=0.6):
    out = {}
    for k, sp in specs.items():
        if keys is not None and k not in keys:
            continue
        v = true_vector(pred, newv, sp["line"], sp["true"][0])
        out[k] = synth_canon(pred, v, m=sp["m"], effect=effect, seed=abs(hash(k)) % 1000, mpas_down=sp["g2"])
    return out


def test_perfect_signal_everywhere_gives_pass(pred, specs, newv13):
    canons = _plant_all(pred, specs, newv13)
    results, prim, bundles = r2.run_scoring(canons, specs, pred, newv13, True)
    assert prim["verdict"] == "PASS" and prim["p"] == Fraction(1, 576) and prim["n_repairings_total"] == 576
    assert prim["n_informative_by_line"] == {"8505C": 4, "CAL-62": 4}
    assert prim["S1_n_top14"] == 8 and prim["S1_n_informative"] == 8
    for line, d in prim["per_line"].items():
        diag = [d["pct_matrix_float"][i][i] for i in range(4)]
        assert max(diag) <= 1 / 146 + 1e-12 + (1 / 147 - 1 / 146 if False else 0) or max(diag) <= 1 / 146 + 1e-9
    assert set(prim["S8_leave_one_pair_out"]) == set(k for k in specs if r2.is_primary(specs[k]))
    # removing a pair leaves 3 + 4: still PASS; every leave-one-out p is 1/144
    assert all(v["verdict"] == "PASS" and v["p"] == Fraction(1, 144) for v in prim["S8_leave_one_pair_out"].values())


def test_g_gen_failure_turns_a_perfect_signal_into_no_verdict(pred, specs, newv13):
    canons = _plant_all(pred, specs, newv13)
    _, prim, _ = r2.run_scoring(canons, specs, pred, newv13, False)
    assert prim["verdict"] == "NO VERDICT" and "G-gen" in prim["reason"]


def test_unusable_files_shrink_the_test(pred, specs, newv13):
    canons = _plant_all(pred, specs, newv13)
    for k in ("A1", "B5"):                                   # 8505C keeps only 2 informative primary responses
        canons[k] = None
    results, prim, _ = r2.run_scoring(canons, specs, pred, newv13, True, {"A1": dict(reason="missing file"), "B5": dict(reason="no map")})
    assert results["A1"]["status"].startswith("uninformative: data not usable") and not results["A1"]["informative"]
    assert prim["lines_in_test"] == ["CAL-62"] and prim["p"] == Fraction(1, 24) and prim["verdict"] == "SUGGESTIVE"
    for k in ("B1", "B3"):                                   # CAL-62 drops to 2: no line qualifies
        canons[k] = None
    _, prim2, _ = r2.run_scoring(canons, specs, pred, newv13, True)
    assert prim2["verdict"] == "NO VERDICT" and prim2["lines_in_test"] == []


def test_failed_gate_removes_a_response_from_the_primary(pred, specs, newv13):
    canons = _plant_all(pred, specs, newv13)
    canons["B3"] = synth_canon(pred, None, m=specs["B3"]["m"], bg=0.0, noise=1.0, seed=9)    # G1 fails
    results, prim, _ = r2.run_scoring(canons, specs, pred, newv13, True)
    assert not results["B3"]["informative"] and prim["n_informative_by_line"] == {"8505C": 4, "CAL-62": 3}
    assert prim["p"] == Fraction(1, 144) and prim["verdict"] == "PASS"


def test_drug_hubness_cannot_fake_a_pass(pred, specs, newv13):
    """Every response is built from ONE drug's vector (a 'hub'): all drugs' percentiles then move together with that response, and the
    diagonal gains nothing over the off-diagonal, so the verdict is not PASS."""
    canons = {}
    hub = true_vector(pred, newv13, "8505C", "Dabrafenib")
    for k, sp in specs.items():
        hv = pred["P"][sp["line"]][pred["didx"]["Dabrafenib"]].astype(float)
        canons[k] = synth_canon(pred, hv, m=sp["m"], seed=abs(hash(k)) % 1000, mpas_down=sp["g2"])
    _, prim, _ = r2.run_scoring(canons, specs, pred, newv13, True)
    assert prim["verdict"] in ("NOT SUPPORTED", "SUGGESTIVE") and prim["p"] > Fraction(1, 100)


def test_pipeline_null_calibration(pred, specs, newv13):
    ps = []
    for sim in range(14):
        canons = {k: synth_canon(pred, None, m=sp["m"], seed=1000 + 20 * sim + i, mpas_down=sp["g2"])
                  for i, (k, sp) in enumerate(specs.items()) if r2.is_primary(sp)}
        res, bund = {}, {}
        for k, c in canons.items():
            res[k], bund[k] = r2.analyse_response(k, specs[k], c, pred, newv13)
        assert all(r["informative"] for r in res.values())
        ps.append(float(r2.primary_test(res, bund, pred, newv13, True)["p"]))
    ps = np.array(ps)
    assert (ps <= 0.05).sum() <= 3 and 0.25 <= ps.mean() <= 0.75


# ----------------------------------------------------------------------------------------------------------------------
# 6. manifest, condition table, structure table, classes
# ----------------------------------------------------------------------------------------------------------------------
def test_manifest_shape(specs):
    prim = sorted(k for k, s in specs.items() if r2.is_primary(s))
    assert prim == ["A1", "A3", "B1", "B3", "B4", "B5", "B6", "B7"]
    assert sorted(set(s["line"] for k, s in specs.items() if r2.is_primary(s))) == ["8505C", "CAL-62"]
    for line in ("8505C", "CAL-62"):
        assert sum(1 for k in prim if specs[k]["line"] == line) == 4
    assert len(specs) == 17
    for k, s in specs.items():
        assert len(s["control"]) == len(s["treated"]) == s["m"] >= 2
        assert not set(s["control"]) & set(s["treated"]) and len(set(s["control"] + s["treated"])) == 2 * s["m"]
        assert all(g.startswith("GSM") for g in s["control"] + s["treated"])
    secondary = sorted(k for k, s in specs.items() if s["tier"] == "secondary" and s["variant"] == "primary")
    assert secondary == ["A2", "B10", "B2", "B8", "B9"]
    assert sorted(k for k in specs if ":" in k) == ["A3:sensitivity", "B1:sensitivity", "B8:sensitivity", "B9:sensitivity"]


def test_treated_samples_are_never_shared_and_shared_controls_stay_within_one_experiment(specs):
    """Treated samples belong to exactly one response. Control samples may be shared only by responses of the same series and line
    (GSE190711: one DMSO control group serves U0126 and DEL-22379 in each cell line), never across lines or series."""
    treated, controls = {}, {}
    for k, s in specs.items():
        if ":" in k:
            continue
        for g in s["treated"]:
            assert g not in treated, (g, k, treated.get(g))
            treated[g] = k
        for g in s["control"]:
            controls.setdefault(g, set()).add((s["series"], s["line"]))
    assert not set(treated) & set(controls)
    assert all(len(v) == 1 for v in controls.values())
    shared = sorted(k for k, s in specs.items() if ":" not in k for g in s["control"] if sum(g in t["control"] for t in specs.values() if ":" not in t["key"]) > 1)
    assert sorted(set(shared)) == ["B6", "B7", "B8", "B9"]


def test_every_true_drug_has_a_prediction_source(pred, specs):
    cond = r2.read_conditions()
    new_pairs = {(r.line, r.drug) for r in cond.itertuples() if r.drug_source == "new"}
    for k, s in specs.items():
        for d in s["true"]:
            if d in pred["didx"]:
                assert s["line"] in pred["lines"]
            else:
                assert (s["line"], d) in new_pairs, (k, s["line"], d)


def test_condition_table_agrees_with_structure_table_and_panel(pred):
    cond = r2.read_conditions()
    assert list(cond.role.value_counts().reindex(["primary", "secondary", "bridging"])) == [6, 4, 3]
    smi = pd.read_csv(r2.NEW_SMILES, sep="\t")
    assert set(cond[cond.drug_source == "new"].drug) == set(smi.drug) and len(smi) == 7
    assert not set(smi.drug) & set(pred["drugs"])
    br = cond[cond.role == "bridging"]
    assert set(br.drug) <= set(pred["drugs"]) and all(br.drug_source == "panel")
    assert set(cond.line) == {"8505C", "CAL-62", "B-CPAP"} and not cond.duplicated(["line", "drug"]).any()
    for p in smi.model_smiles:
        assert isinstance(p, str) and len(p) >= 4


def test_structure_report_has_no_problems():
    rep = json.loads((r2.DATA / "new_drug_smiles_report.json").read_text())
    assert rep["problems"] == [] and rep["nu7441_equals_ku57788"]["ok"]


def test_class_lists_have_outputs_in_both_lines(pred):
    for members in r2.CLASSES.values():
        for d in members:
            assert d in pred["didx"]
    assert "CI-1040" not in pred["didx"] and "Vemurafenib" not in pred["didx"]
    assert r2.CLASSES["MEK"] == ("PD0325901", "Trametinib", "Selumetinib", "Refametinib")
    assert r2.CLASSES["BRAF"] == ("Dabrafenib", "SB590885", "PLX-4720")


def test_constants_match_the_protocol_text():
    t = (ROOT / "notes" / "EXPLORATORY_PROTOCOL_thyroid_round2.md").read_text()
    assert r2.TOP == 14 and r2.MIN_LINE_N == 3 and r2.P_PASS == Fraction(1, 100) and r2.P_SUGG == Fraction(1, 20)
    assert r2.GGEN_TOL == 0.25 and r2.GGEN_MIN_RANK_OK == 2 and r2.R_SB_MIN == 0.5 and r2.MIN_U == 5000 and r2.KEEP_FRAC == 0.6
    for needle in ("1/576", "(1 + c) / (M + 1)", "within 25%", "at least 2 of the 3 bridging", "p at most 0.01", "p at most 0.05", "NO VERDICT"):
        assert needle in t, needle


# ----------------------------------------------------------------------------------------------------------------------
# 7. dry run of the score stage on synthetic files, and its safety rails
# ----------------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def dry_run_dirs(tmp_path_factory, hg, pred):
    base = tmp_path_factory.mktemp("dry")
    csvp = fake_new_csv(base)
    res, cache = base / "res", base / "cache"
    cache.mkdir()
    res.mkdir()
    newv, _ = r2.build_new_vectors(hg, pred, csvp)
    sp = r2.load_manifest()
    canons = _plant_all(pred, sp, newv)
    for k, c in canons.items():
        c.to_csv(cache / ("canon_%s.tsv.gz" % k.replace(":", "_")), sep="\t")
    r2.stage_ggen(hg, res_dir=res, new_csv=csvp, pred=pred)
    (res / "fetch_report.json").write_text(json.dumps(dict(files={}, pairs={k: dict(status="parsed") for k in sp}, lock=None)))
    return dict(base=base, csv=csvp, res=res, cache=cache)


def test_score_stage_dry_run_end_to_end(dry_run_dirs, hg):
    d = dry_run_dirs
    out = r2.stage_score(hg, cache=d["cache"], res_dir=d["res"], new_csv=d["csv"])
    assert out["primary"]["verdict"] == "PASS"
    for name in ("pair_results.json", "RESULTS_TABLES.md", "run_record.json", "SCORING_DONE.json", "percentile_matrix_8505C.csv",
                 "percentile_matrix_CAL62.csv", "rho_A1.csv"):
        assert (d["res"] / name).exists(), name
    txt = (d["res"] / "RESULTS_TABLES.md").read_text()
    assert "Primary test" in txt and "S12" in txt and "Round 1" in txt
    rec = json.loads((d["res"] / "run_record.json").read_text())
    assert rec["verdict"] == "PASS" and rec["ggen_ok"] and len(rec["script_sha256"]) == 64 and rec["round1_script_sha256"] == R1.sha256_file(Path(R1.__file__))
    pr = json.loads((d["res"] / "pair_results.json").read_text())
    assert pr["primary"]["p"] == "1/576" and len(pr["responses"]) == 17
    pm = pd.read_csv(d["res"] / "percentile_matrix_8505C.csv", index_col=0)
    assert pm.shape == (4, 4) and all(pm.values[i, i] == pm.values.min(axis=0)[i] for i in range(4))


def test_score_stage_runs_only_once(dry_run_dirs, hg):
    d = dry_run_dirs
    with pytest.raises(SystemExit) as e:
        r2.stage_score(hg, cache=d["cache"], res_dir=d["res"], new_csv=d["csv"])
    assert "allow-rerun" in str(e.value)
    r2.stage_score(hg, cache=d["cache"], res_dir=d["res"], new_csv=d["csv"], allow_rerun="unit test of the logging")
    assert "scoring re-run allowed" in (d["res"] / "DEVIATIONS.md").read_text()


def test_score_stage_refuses_when_new_outputs_changed_after_ggen(tmp_path, dry_run_dirs, hg):
    d = dry_run_dirs
    res = tmp_path / "res"
    shutil.copytree(d["res"], res)
    (res / "SCORING_DONE.json").unlink()
    changed = tmp_path / "changed.csv"
    X = pd.read_csv(d["csv"])
    X.loc[0, "n_up"] += 1
    X.to_csv(changed, index=False)
    with pytest.raises(SystemExit) as e:
        r2.stage_score(hg, cache=d["cache"], res_dir=res, new_csv=changed)
    assert "rerun the ggen stage" in str(e.value)


def test_score_stage_records_a_failed_ggen_as_no_verdict(tmp_path, dry_run_dirs, hg, pred):
    d = dry_run_dirs
    res = tmp_path / "res"
    shutil.copytree(d["res"], res)
    (res / "SCORING_DONE.json").unlink()
    bad = fake_new_csv(tmp_path / "x" if (tmp_path / "x").mkdir() is None else tmp_path, "drift")
    r2.stage_ggen(hg, res_dir=res, new_csv=bad, pred=pred)
    out = r2.stage_score(hg, cache=d["cache"], res_dir=res, new_csv=bad)
    assert out["primary"]["verdict"] == "NO VERDICT" and "G-gen" in out["primary"]["reason"]


def test_git_state_reports_untracked_file_as_uncommitted(tmp_path):
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    f = tmp_path / "x.txt"
    f.write_text("a")
    st = r2.git_state(f, tmp_path)
    assert not st["committed"]
    subprocess.run(["git", "-C", str(tmp_path), "-c", "user.email=t@example.com", "-c", "user.name=t", "add", "x.txt"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "-c", "user.email=t@example.com", "-c", "user.name=t", "commit", "-q", "-m", "x"], check=True)
    assert r2.git_state(f, tmp_path)["committed"]
    f.write_text("b")
    assert not r2.git_state(f, tmp_path)["committed"]


# ----------------------------------------------------------------------------------------------------------------------
# 8. the generation runner (CPU only)
# ----------------------------------------------------------------------------------------------------------------------
def _run_runner(work: Path, *args, fake=False):
    env = dict(os.environ)
    if fake:
        env["CG_FAKE"] = "1"
    return subprocess.run([sys.executable, "-I", str(RUNNER), "--work", str(work), *args], capture_output=True, text=True, env=env,
                          timeout=600, cwd=str(work))


@pytest.fixture(scope="module")
def runner_work(tmp_path_factory):
    w = tmp_path_factory.mktemp("runner")
    shutil.copy(ROOT / "run_bundle.zip", w / "run_bundle.zip")
    return w


def test_runner_plan_mode_checks_bridging_prompts(runner_work):
    r = _run_runner(runner_work, "--plan")
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-800:]
    out = r.stdout
    assert "bridging prompts identical to the originals: True" in out and "conditions: 13 | generations: 39" in out
    assert out.count("identical to the original run's prompt: True") == 3 and out.count("prompt: None") == 10


def test_runner_fake_run_writes_39_rows_with_the_frozen_columns_and_resumes(runner_work):
    r = _run_runner(runner_work, fake=True)
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-800:]
    f = runner_work / "EXPLORATORY_round2" / "shards" / "shard_00.n01.csv"
    X = pd.read_csv(f)
    old = pd.read_csv(ROOT / "results" / "tierA_runpod" / "cellgemma_raw_outputs.csv", nrows=2)
    assert list(X.columns) == list(old.columns) and len(X) == 39
    assert X.groupby(["cell_line", "drug_name"]).ngroups == 13 and set(X.groupby(["cell_line", "drug_name"]).size()) == {3}
    assert set(X.conc_uM.astype(float)) == {5.0} and set(X.run_id) == {"EXPLORATORY_round2"}
    assert sorted(X[X.drug_name.isin(["Dabrafenib", "NU7441"])].drug_id.astype(str).unique()) == ["1038", "1373"]
    assert sorted(X[X.drug_name == "Auranofin"].drug_id.unique()) == ["R2_AURANOFIN"]
    # resume: drop the last 6 rows, rerun, only those are regenerated
    lines = f.read_text().splitlines(keepends=True)
    f.write_text("".join(lines[:-6]))
    r2_ = _run_runner(runner_work, fake=True)
    assert r2_.returncode == 0 and "todo: 2 conditions" in r2_.stdout
    assert len(pd.read_csv(f)) == 39
    st = json.loads((runner_work / "EXPLORATORY_round2" / "shards" / "shard_00.n01.state.json").read_text()) \
        if (runner_work / "EXPLORATORY_round2" / "shards" / "shard_00.n01.state.json").exists() else None
    if st is not None:
        assert st.get("complete") is True and len(st["prompt_sha256"]) == 13


def test_runner_fake_rows_are_parseable_by_the_analysis_builder(runner_work, hg, pred):
    f = runner_work / "EXPLORATORY_round2" / "shards" / "shard_00.n01.csv"
    if not f.exists():
        _run_runner(runner_work, fake=True)
    newv, outside = r2.build_new_vectors(hg, pred, f)
    assert len(newv) == 13 and all(v.shape == (len(pred["vocab"]),) for v in newv.values())


def test_runner_never_changes_the_frozen_settings():
    t = RUNNER.read_text()
    for needle in ("C.CONC_UM", "C.batch_seed", "C.generate_batched", "rc.build_prompt", "rc.wrap_turn", "C.verify_bundle", "C.import_frozen"):
        assert needle in t, needle
    for forbidden in ("temperature=", "max_new_tokens=", "top_k", "manual_seed"):
        assert forbidden not in t.replace("top_k 64", ""), forbidden
