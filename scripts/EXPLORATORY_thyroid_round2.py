#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2: analysis script  (LOCKED: hashes in notes/EXPLORATORY_thyroid_round2_LOCK_SHA256.txt; the measured-file readers were tested on made-up files only).

Protocol (read it first): notes/EXPLORATORY_PROTOCOL_thyroid_round2.md  (every number below comes from it).
Question: for the drug that was really applied in a public thyroid-cell-line experiment, does CellGemma's predicted response
(5 uM) match THAT measured response better than it matches the other responses of the same cell line?  The primary test is a
within-line pairing test (exact, no random numbers) that is robust to "hub" drugs and "easy" responses.

Stages:
  verify-lock  Check the sha256 of every locked file (notes/EXPLORATORY_thyroid_round2_LOCK_SHA256.txt).
  ggen         MODEL-ONLY drift gate (G-gen): are the 13 newly generated conditions comparable to the existing outputs?
               Uses no measured data. Its report must be committed before `fetch` may run.
  fetch        Download the public GEO files (hash-checked against the structure look), read each response's samples through
               the locked tables data/EXPLORATORY_thyroid_round2/measured_files.tsv and sample_column_map.tsv, and write a
               canonical log2 matrix per response to the cache. Prints structure only, never expression values, never reads
               any CellGemma output.
  score        Gates, primary test, secondary endpoints, verdict. Runs ONCE; a second run needs --allow-rerun "reason".
Every stage that touches data refuses to run unless the locked files still match the lock (--no-lock-check "reason"
overrides and is logged).

Run:  python3 -I scripts/EXPLORATORY_thyroid_round2.py ggen | fetch | score | verify-lock
"""
from __future__ import annotations

import argparse, ast, csv, gzip, hashlib, importlib.util, io, itertools, json, math, os, re, subprocess, sys, tarfile
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]


def _load_round1():
    """The Round 1 script (locked, tested) supplies the shared statistics and the frozen vote-vector rules."""
    p = REPO / "scripts" / "EXPLORATORY_thyroid_reality_check.py"
    spec = importlib.util.spec_from_file_location("exploratory_round1_helpers", str(p))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


R1 = _load_round1()

RES = REPO / "results" / "EXPLORATORY_thyroid_round2"
DATA = REPO / "data" / "EXPLORATORY_thyroid_round2"
CACHE = Path(os.environ.get("CELLGEMMA_CACHE_DIR", REPO / ".cache")) / "thyroid_round2"
LOCK_FILE = REPO / "notes" / "EXPLORATORY_thyroid_round2_LOCK_SHA256.txt"
PROTOCOL = "notes/EXPLORATORY_PROTOCOL_thyroid_round2.md"
NEW_COND = DATA / "new_run_conditions.tsv"
NEW_SMILES = DATA / "new_drug_smiles.tsv"
NEW_CSV = RES / "new_runs" / "cellgemma_raw_outputs_round2.csv"
R1_RESULTS = REPO / "results" / "EXPLORATORY_thyroid_reality_check" / "pair_results.json"

TOP = R1.TOP                      # 14
MIN_U, KEEP_FRAC, R_SB_MIN = R1.MIN_U, R1.KEEP_FRAC, R1.R_SB_MIN
MPAS = R1.MPAS
SEED = R1.SEED                    # 20261222 (S11 only; the primary endpoint uses no random numbers)
N_PERM = R1.N_PERM                # 10000
MIN_LINE_N = 3                    # a line needs >= 3 informative primary responses to enter the primary test
P_PASS, P_SUGG = Fraction(1, 100), Fraction(1, 20)
GGEN_MIN_RANK_OK = 2              # of 3 bridging combinations, the old vector must rank in the top 14
GGEN_TOL = 0.25                   # mean called genes and token-cap share within 25% (relative) of the existing outputs
N_REPEATS = 3

# Model-side facts per pair. `true` = drug name(s) given to the model (A2 is a two-drug combination: scored once per drug, S6).
# g2 = the MAPK-output gate G2 applies (A1 BRAF inhibitor; B6, B7 MEK inhibitor). klass = same-target class for S3 (fixed at lock).
PAIR_INFO = {
    "A1": dict(true=["Dabrafenib"], g2=True, klass="BRAF"),
    "A2": dict(true=["Dabrafenib", "Trametinib"], g2=False, klass=None),
    "A3": dict(true=["NU7441"], g2=False, klass=None),
    "B1": dict(true=["THZ531"], g2=False, klass=None),
    "B2": dict(true=["THZ1"], g2=False, klass=None),
    "B3": dict(true=["THZ1"], g2=False, klass=None),
    "B4": dict(true=["Erianin"], g2=False, klass=None),
    "B5": dict(true=["Auranofin"], g2=False, klass=None),
    "B6": dict(true=["U0126"], g2=True, klass="MEK"),
    "B7": dict(true=["U0126"], g2=True, klass="MEK"),
    "B8": dict(true=["DEL-22379"], g2=False, klass=None),
    "B9": dict(true=["DEL-22379"], g2=False, klass=None),
    "B10": dict(true=["Y15"], g2=False, klass=None),
}
CLASSES = {"BRAF": ("Dabrafenib", "SB590885", "PLX-4720"), "MEK": ("PD0325901", "Trametinib", "Selumetinib", "Refametinib")}


class DataNotUsable(Exception):
    pass


# ----------------------------------------------------------------------------------------------------------------------
# small utilities
# ----------------------------------------------------------------------------------------------------------------------
sha256_file = R1.sha256_file
now_wita = R1.now_wita


def jdump(obj, path: Path) -> None:
    def default(o):
        if isinstance(o, Fraction):
            return str(o)
        if hasattr(o, "item"):
            return o.item()
        if isinstance(o, (set, tuple)):
            return list(o)
        return str(o)
    Path(path).write_text(json.dumps(obj, indent=2, default=default))


def manifest_path(res_dir: Path | None = None) -> Path:
    res_dir = Path(res_dir or RES)
    final = res_dir / "pair_manifest.tsv"
    return final if final.exists() else res_dir / "pair_manifest_DRAFT.tsv"


def load_manifest(path: Path | None = None) -> dict:
    """{response key: spec}. Key = pair id, or 'pair:variant' for a sensitivity arm. Replicate i of control pairs with replicate i of treated."""
    m = pd.read_csv(path or manifest_path(), sep="\t", dtype=str)
    out = {}
    for (pair, variant), g in m.groupby(["pair", "variant"], sort=False):
        ctrl = g[g.arm == "control"].assign(r=lambda d: d.replicate.astype(int)).sort_values("r")
        trt = g[g.arm == "treated"].assign(r=lambda d: d.replicate.astype(int)).sort_values("r")
        assert len(ctrl) == len(trt) >= 2, (pair, variant)
        assert list(ctrl.r) == list(range(1, len(ctrl) + 1)) and list(trt.r) == list(range(1, len(trt) + 1))
        info = PAIR_INFO[pair]
        for col in ("tier", "cls", "series", "line"):
            assert g[col].nunique() == 1, (pair, variant, col)
        key = pair if variant == "primary" else "%s:%s" % (pair, variant)
        out[key] = dict(key=key, pair=pair, variant=variant, tier=g.tier.iloc[0], cls=g.cls.iloc[0], series=g.series.iloc[0],
                        line=g.line.iloc[0], drug_label=g.drug.iloc[0], control=list(ctrl.gsm), treated=list(trt.gsm),
                        titles={r.gsm: r.title for r in g.itertuples()}, m=len(ctrl), dose_time=g.dose_time.iloc[0],
                        true=list(info["true"]), g2=bool(info["g2"]), klass=info["klass"])
    return out


def is_primary(spec: dict) -> bool:
    return spec["tier"] == "primary" and spec["variant"] == "primary"


def read_conditions() -> pd.DataFrame:
    c = pd.read_csv(NEW_COND, sep="\t", dtype=str)
    assert list(c.columns) == ["line", "drug", "role", "drug_source"] and len(c) == 13
    return c


# ----------------------------------------------------------------------------------------------------------------------
# model side: vote vectors of the newly generated conditions (same frozen rules as Round 1) and the drift gate G-gen
# ----------------------------------------------------------------------------------------------------------------------
def build_new_vectors(hg, pred: dict, csv_path: Path | None = None):
    """{(line, drug): mean vote vector over the Round 1 model vocabulary}, plus the number of called genes outside it.
    Frozen parse rules + HGNC mapping via Round 1's `ordered_votes`; mean over exactly 3 repeats. Genes that only the
    new outputs call (not in the vocabulary built from the existing outputs) are ignored and counted."""
    R = pd.read_csv(csv_path or NEW_CSV, usecols=["cell_line", "drug_name", "conc_uM", "rep", "raw_text"])
    assert (R.conc_uM.astype(float) == 5.0).all(), "all new generations must be at 5 uM"
    assert R.groupby(["cell_line", "drug_name"]).size().eq(N_REPEATS).all(), "each condition needs exactly 3 repeats"
    assert R.groupby(["cell_line", "drug_name"]).rep.nunique().eq(N_REPEATS).all()
    memo: dict = {}

    def mp(g):
        if g not in memo:
            memo[g] = hg.map_symbol(g)
        return memo[g]

    out, outside = {}, 0
    for (line, drug), grp in R.groupby(["cell_line", "drug_name"]):
        v = np.zeros(len(pred["vocab"]), np.float64)
        for text in grp.raw_text:
            for g, s in R1.ordered_votes(text, mp).items():
                j = pred["vidx"].get(g)
                if j is None:
                    outside += 1
                else:
                    v[j] += s / N_REPEATS
        out[(line, drug)] = v
    return out, outside


def unit_rank_safe(v) -> np.ndarray:
    """Centred average ranks of a vector, unit length; an all-equal vector (no calls) has correlation 0 with everything."""
    v = np.asarray(v, np.float64)
    if float(np.ptp(v)) == 0.0:
        return np.zeros_like(v)
    return R1.rank_vec_unit(v)


def ggen_report(hg, pred: dict, new_csv: Path | None = None, conds: pd.DataFrame | None = None) -> dict:
    """Protocol 7.5. Uses model outputs only. Passes if (a) all 13 conditions x 3 repeats are present, (b) for at least 2 of the 3
    bridging combinations the existing vector of the same drug ranks in the top 14 of the 146 existing vectors of that line when
    compared (Spearman over the model vocabulary) with the new 3-repeat mean vector, and (c) the mean number of called genes
    and (d) the share of generations that stop at the token cap are each within 25% (relative) of the existing outputs of
    the same lines (panel drugs only, DMSO excluded)."""
    new_csv = Path(new_csv or NEW_CSV)
    conds = read_conditions() if conds is None else conds
    newv, outside = build_new_vectors(hg, pred, new_csv)
    expected = {(r.line, r.drug) for r in conds.itertuples()}
    complete = set(newv) == expected
    combos = []
    for r in conds[conds.role == "bridging"].itertuples():
        if (r.line, r.drug) not in newv:
            combos.append(dict(line=r.line, drug=r.drug, rank=None, ok=False, missing=True))
            continue
        P = pred["P"][r.line].astype(np.float64)
        rho = R1.rank_rows_unit(P) @ unit_rank_safe(newv[(r.line, r.drug)])
        rank = R1.rank_pessimistic(rho, pred["didx"][r.drug])
        combos.append(dict(line=r.line, drug=r.drug, rank=int(rank), ok=bool(rank <= TOP), missing=False,
                           n_genes_called_in_vocabulary=int((newv[(r.line, r.drug)] != 0).sum())))
    n_rank_ok = sum(c["ok"] for c in combos)
    new = pd.read_csv(new_csv, usecols=["cell_line", "drug_name", "n_up", "n_down", "finished_eos"])
    old = pd.concat([pd.read_csv(REPO / p, usecols=["cell_line", "drug_name", "n_up", "n_down", "finished_eos"])
                     for p in R1.RAW_OUTPUTS], ignore_index=True)
    old = old[old.cell_line.isin(set(new.cell_line)) & (old.drug_name != "DMSO")]
    called_new, called_old = float((new.n_up + new.n_down).mean()), float((old.n_up + old.n_down).mean())
    cap_new, cap_old = float((new.finished_eos == 0).mean()), float((old.finished_eos == 0).mean())
    called_ok = bool(abs(called_new - called_old) <= GGEN_TOL * called_old + 1e-12)
    cap_ok = bool(abs(cap_new - cap_old) <= GGEN_TOL * cap_old + 1e-12)
    rank_ok = bool(n_rank_ok >= GGEN_MIN_RANK_OK)
    ok = bool(complete and len(new) == len(conds) * N_REPEATS and rank_ok and called_ok and cap_ok)
    return dict(ok=ok, checked_at=now_wita(), complete_13_conditions=bool(complete), n_new_generations=int(len(new)),
                bridging=combos, n_bridging_rank_ok=int(n_rank_ok), rank_criterion_ok=rank_ok,
                called_genes=dict(new_mean=called_new, existing_mean=called_old, within_25pct=called_ok, n_existing=int(len(old))),
                token_cap_share=dict(new=cap_new, existing=cap_old, within_25pct=cap_ok),
                new_calls_outside_model_vocabulary=int(outside), new_csv=str(Path(new_csv).name), new_csv_sha256=sha256_file(new_csv))


def stage_ggen(hg, res_dir: Path | None = None, new_csv: Path | None = None, pred: dict | None = None) -> dict:
    new_csv = Path(new_csv or NEW_CSV)
    if not new_csv.exists():
        raise SystemExit("no new CellGemma outputs at %s: generate them first (needs an approved quote)." % new_csv)
    res_dir = Path(res_dir or RES)
    res_dir.mkdir(parents=True, exist_ok=True)
    rep = ggen_report(hg, pred or R1.build_predictions(hg), new_csv)
    jdump(rep, res_dir / "ggen_report.json")
    lines = ["# G-gen report (model outputs only; no measured data)", "",
             "- verdict: **%s**  (checked %s)" % ("PASS" if rep["ok"] else "FAIL: new runs not comparable", rep["checked_at"]),
             "- all 13 conditions x 3 repeats present: %s (%d generations)" % (rep["complete_13_conditions"], rep["n_new_generations"]),
             "- bridging combinations (existing vector of the same drug must rank in the top 14 of 146; need %d of 3):" % GGEN_MIN_RANK_OK]
    for c in rep["bridging"]:
        lines.append("  - %s x %s: rank %s -> %s" % (c["line"], c["drug"], c.get("rank"), "ok" if c["ok"] else "NOT ok"))
    cg, ct = rep["called_genes"], rep["token_cap_share"]
    lines += ["- mean called genes per generation: new %.1f vs existing %.1f (%d generations): within 25%%: %s" % (
        cg["new_mean"], cg["existing_mean"], cg["n_existing"], cg["within_25pct"]),
        "- share of generations stopping at the token cap: new %.3f vs existing %.3f: within 25%%: %s" % (ct["new"], ct["existing"], ct["within_25pct"]),
        "- calls outside the model vocabulary (ignored): %d" % rep["new_calls_outside_model_vocabulary"],
        "- new outputs file sha256: %s" % rep["new_csv_sha256"], ""]
    (res_dir / "GGEN_REPORT.md").write_text("\n".join(lines))
    print("\n".join(lines))
    return rep


# ----------------------------------------------------------------------------------------------------------------------
# primary statistic: percentiles, exact within-line pairing test, decision rule (protocol 6.3 to 6.6)
# ----------------------------------------------------------------------------------------------------------------------
def pct_for(drug: str, line: str, bundle: dict, pred: dict, newv: dict):
    """(percentile as an exact Fraction, rank, rho) of `drug`'s predicted vector among the 146 panel drugs for one measured response.
    pct = (1 + c) / (M + 1), c = number of OTHER panel drugs with rho at least as high (ties count against the drug);
    M = 145 for a panel drug (itself one of the 146), 146 for a new drug. Lower is better."""
    rho = bundle["rho"]
    if drug in pred["didx"]:
        di = pred["didx"][drug]
        rank = R1.rank_pessimistic(rho, di)
        return Fraction(rank, len(pred["drugs"])), int(rank), float(rho[di])
    v = np.asarray(newv[(line, drug)], np.float64)[bundle["cols"]]
    rv = float((R1.rank_rows_unit(v[None, :]) @ bundle["zr"])[0]) if float(np.ptp(v)) > 0 else 0.0
    rank = 1 + int((rho >= rv).sum())
    return Fraction(rank, len(pred["drugs"]) + 1), int(rank), rv


def exact_pairing_p(mats: list) -> dict:
    """One square matrix per qualifying line, M[a][b] = percentile of true drug a under response b (the real pairing is a == b).
    Null: every way of assigning each line's true drugs to its responses (n_L! per line, product over lines). Exact one-sided p =
    share of joint re-pairings whose total T is at most the observed T (the identity is one of them). No random numbers."""
    dists = []
    for M in mats:
        n = len(M)
        assert all(len(row) == n for row in M)
        dists.append([sum(M[s[b]][b] for b in range(n)) for s in itertools.permutations(range(n))])
    obs = sum(sum(M[b][b] for b in range(len(M))) for M in mats)
    joint = [0 * obs]
    for vals in dists:
        joint = [x + y for x in joint for y in vals]
    cnt = sum(1 for x in joint if x <= obs)
    return dict(T_obs=obs, count=cnt, total=len(joint), p=Fraction(cnt, len(joint)))


def decide(n_by_line: dict, p: Fraction | None, ggen_ok: bool) -> tuple[str, str]:
    """Protocol 6.6, fixed in advance."""
    q = {l: n for l, n in n_by_line.items() if n >= MIN_LINE_N}
    reasons = []
    if not q:
        reasons.append("no line has at least 3 informative primary responses")
    else:
        total = math.prod(math.factorial(n) for n in q.values())
        if Fraction(1, total) > P_SUGG:
            reasons.append("the smallest possible p (1/%d) exceeds 0.05" % total)
    if not ggen_ok:
        reasons.append("G-gen failed: new runs not comparable")
    if reasons:
        return "NO VERDICT", "; ".join(reasons)
    assert p is not None
    if p <= P_PASS:
        return "PASS", "exact p = %s <= 0.01" % p
    if p <= P_SUGG:
        return "SUGGESTIVE", "exact p = %s <= 0.05" % p
    return "NOT SUPPORTED", "exact p = %s > 0.05" % p


def primary_test(results: dict, bundles: dict, pred: dict, newv: dict, ggen_ok: bool, exclude=()) -> dict:
    by_line: dict = {}
    for key, r in results.items():
        if r.get("is_primary") and r.get("informative") and key not in exclude:
            by_line.setdefault(r["line"], []).append(key)
    counts = {l: len(ks) for l, ks in by_line.items()}
    mats, detail = [], {}
    for line, ks in sorted(by_line.items()):
        if len(ks) < MIN_LINE_N:
            continue
        ks = sorted(ks)
        drugs = [results[k]["true"][0] for k in ks]
        assert len(set(drugs)) == len(drugs), "a line's primary responses must have distinct drugs"
        M = [[pct_for(d, line, bundles[kb], pred, newv)[0] for kb in ks] for d in drugs]
        mats.append(M)
        detail[line] = dict(responses=ks, drugs=drugs, n=len(ks), T_obs=sum(M[b][b] for b in range(len(ks))),
                            pct_matrix=[[str(x) for x in row] for row in M],
                            pct_matrix_float=[[float(x) for x in row] for row in M])
    ex = exact_pairing_p(mats) if mats else None
    verdict, reason = decide(counts, ex["p"] if ex else None, ggen_ok)
    return dict(verdict=verdict, reason=reason, n_informative_by_line=counts, lines_in_test=sorted(detail), per_line=detail,
                T_obs=(ex["T_obs"] if ex else None), n_repairings_total=(ex["total"] if ex else None),
                n_repairings_at_most_observed=(ex["count"] if ex else None), p=(ex["p"] if ex else None), ggen_ok=ggen_ok)


# ----------------------------------------------------------------------------------------------------------------------
# one measured response: gates, then scores (protocol 5 and 6)
# ----------------------------------------------------------------------------------------------------------------------
def analyse_response(key: str, spec: dict, canon: pd.DataFrame, pred: dict, newv: dict):
    """Gates first; scores only if every gate passes. canon: genes x [C1..Cm, T1..Tm], log2 scale, HGNC symbols as index."""
    m = spec["m"]
    C = ["C%d" % i for i in range(1, m + 1)]
    T = ["T%d" % i for i in range(1, m + 1)]
    res = dict(key=key, pair=spec["pair"], variant=spec["variant"], tier=spec["tier"], line=spec["line"], drug=spec["drug_label"],
               series=spec["series"], true=spec["true"], is_primary=is_primary(spec), dose_time=spec["dose_time"])
    genes = [g for g in canon.index if g in pred["vidx"]]
    Y = canon.loc[genes, C + T]
    mean = Y.mean(axis=1).to_numpy()
    order = sorted(range(len(genes)), key=lambda i: (-mean[i], genes[i]))
    n_keep = int(KEEP_FRAC * len(genes) + 0.5)
    U = sorted(genes[i] for i in order[:n_keep])
    res.update(n_genes_in_model_vocabulary=len(genes), n_U=len(U))
    g0 = dict(ok=bool(len(U) >= MIN_U), n_U=len(U))
    if len(U) < 10:
        res.update(informative=False, gates=dict(G0=g0), status="uninformative: G0 (too few genes)")
        return res, None
    Yu = Y.loc[U].to_numpy(float)
    cC, cT = list(range(m)), list(range(m, 2 * m))
    mt = R1.moderated_t(Yu, cT, cC)
    z = pd.Series(mt["z"], index=U)
    r, rsb = R1.reliability(Yu, cT, cC)
    g1 = dict(ok=bool(rsb >= R_SB_MIN), r_mean=r, r_SB=rsb)
    g2 = R1.gate_mpas(z) if spec["g2"] else None
    res.update(gates=dict(G0=g0, G1=g1, G2=g2, G3=dict(ok=True)))
    failed = [n for n, g in (("G0", g0), ("G1", g1), ("G2", g2)) if g is not None and not g["ok"]]
    res["informative"] = not failed
    if failed:
        res["status"] = "uninformative: failed " + ", ".join(failed)
        return res, None
    res["status"] = "informative"
    P = pred["P"][spec["line"]]
    cols = [pred["vidx"][g] for g in U]
    PU = P[:, cols].astype(np.float64)
    zr = R1.rank_vec_unit(z.to_numpy())
    Ru = R1.rank_rows_unit(PU)
    rho = Ru @ zr
    bundle = dict(rho=rho, z=z, U=U, cols=cols, zr=zr, Ru=Ru, PU=PU, line=spec["line"], key=key)
    tru = {}
    for name in spec["true"]:
        pct, rank, rt = pct_for(name, spec["line"], bundle, pred, newv)
        tru[name] = dict(rank=rank, pct=float(pct), pct_exact=str(pct), rho=rt, is_panel_drug=name in pred["didx"])
    res["true_scores"] = tru
    first = spec["true"][0]
    res.update(rank=tru[first]["rank"], percentile=tru[first]["pct"])
    return res, bundle


def null_ranks_new(Ru: np.ndarray, ru_new: np.ndarray, n: int, seed: int, n_perm: int | None = None, chunk: int = 400) -> np.ndarray:
    """S11 for a drug that is not in the panel: shuffle z's gene order; rank of the new drug's vector among the 146 panel vectors
    (1 + number of panel drugs with rho at least as high)."""
    n_perm = N_PERM if n_perm is None else n_perm
    rng = np.random.default_rng(seed)
    c = np.arange(1, n + 1, dtype=float)
    c -= c.mean()
    c /= np.linalg.norm(c)
    out = np.empty(n_perm, dtype=np.int64)
    for s0 in range(0, n_perm, chunk):
        k = min(chunk, n_perm - s0)
        Z = c[rng.permuted(np.tile(np.arange(n), (k, 1)), axis=1)].T
        rho = Ru @ Z
        rn = ru_new @ Z
        out[s0:s0 + k] = 1 + (rho >= rn[None, :]).sum(axis=0)
    return out


def secondary_for_response(spec: dict, res: dict, bundle: dict, pred: dict, newv: dict, seed: int) -> dict:
    """Descriptive endpoints S1, S3, S4, S5, S9, S10, S11 for one informative response (protocol 8)."""
    line, rho, PU, zr, Ru = spec["line"], bundle["rho"], bundle["PU"], bundle["zr"], bundle["Ru"]
    sec: dict = {"per_drug": {}}
    n_u = len(bundle["U"])
    for name in spec["true"]:
        pct, rank, rt = pct_for(name, line, bundle, pred, newv)
        n_eff = len(pred["drugs"]) + (0 if name in pred["didx"] else 1)
        ent = dict(rank=rank, N=n_eff, pct=float(pct), rho=rt, S1_top14=bool(rank <= TOP), S4_inverted_bottom14=bool(rank >= n_eff - TOP + 1))
        if name in pred["didx"]:
            nr = R1.permutation_null_ranks(Ru, pred["didx"][name], n_u, seed, N_PERM)
        else:
            v = np.asarray(newv[(line, name)], np.float64)[bundle["cols"]]
            ru_new = R1.rank_rows_unit(v[None, :])[0]
            nr = null_ranks_new(Ru, ru_new, n_u, seed, N_PERM)
        ent.update(S11_null_top14_rate=float((nr <= TOP).mean()), S11_null_mean_rank=float(nr.mean()),
                   S11_perm_p_of_observed_rank=float((1 + (nr <= rank).sum()) / (len(nr) + 1)), S11_n_perm=int(len(nr)), S11_seed=int(seed))
        sec["per_drug"][name] = ent
    if spec["klass"]:
        members = [d for d in CLASSES[spec["klass"]] if d in pred["didx"]]
        best = min(R1.rank_pessimistic(rho, pred["didx"][d]) for d in members)
        sec.update(S3_class=spec["klass"], S3_members=members, S3_best_class_rank=int(best), S3_success=bool(best <= TOP),
                   S3_chance=R1.class_chance(len(members), len(pred["drugs"])))
    for nm, vec in (("S5_DMSO", pred["DMSO"][line][bundle["cols"]].astype(np.float64)), ("S5_mean_template", PU.mean(axis=0))):
        rv = float((R1.rank_rows_unit(vec[None, :]) @ zr)[0])
        pos = 1 + int((rho > rv).sum())
        sec[nm + "_position"], sec[nm + "_flag_generic"] = pos, bool(pos <= TOP)
    first = spec["true"][0]
    if first in pred["didx"]:                      # S9 line retrieval for panel drugs (A1, A3)
        di = pred["didx"][first]
        rows = np.vstack([pred["P"][l][di, bundle["cols"]].astype(np.float64) for l in pred["lines"]])
        rho_lines = R1.rank_rows_unit(rows) @ zr
        li = pred["lines"].index(line)
        sec["S9_line_rank"] = int(R1.rank_pessimistic(rho_lines, li))
        sec["S9_success_top2_of_13"] = bool(sec["S9_line_rank"] <= 2)
    if spec["g2"]:                                 # S10 MAPK genes
        if first in pred["didx"]:
            vecfun = lambda g: float(pred["P"][line][pred["didx"][first], pred["vidx"][g]])
        else:
            vecfun = lambda g: float(newv[(line, first)][pred["vidx"][g]])
        sec["S10_mpas"] = {g: dict(mean_vote=(vecfun(g) if g in pred["vidx"] else None),
                                   z=(float(bundle["z"][g]) if g in bundle["z"].index else None)) for g in MPAS}
    return sec


# ----------------------------------------------------------------------------------------------------------------------
# scoring of all responses, S8 leave-one-pair-out, S12 pooled table
# ----------------------------------------------------------------------------------------------------------------------
def run_scoring(canons: dict, specs: dict, pred: dict, newv: dict, ggen_ok: bool, fetch_status: dict | None = None):
    results, bundles = {}, {}
    for idx, (key, spec) in enumerate(sorted(specs.items())):
        c = canons.get(key)
        if c is None:
            why = (fetch_status or {}).get(key, {}).get("reason", "no parsed data")
            results[key] = dict(key=key, pair=spec["pair"], variant=spec["variant"], tier=spec["tier"], line=spec["line"],
                                drug=spec["drug_label"], series=spec["series"], true=spec["true"], is_primary=is_primary(spec),
                                informative=False, gates=dict(G3=dict(ok=False, reason=why)),
                                status="uninformative: data not usable / G3 (%s)" % why)
            continue
        res, bundle = analyse_response(key, spec, c, pred, newv)
        if bundle is not None:
            res["secondary"] = secondary_for_response(spec, res, bundle, pred, newv, SEED + 17 * (idx + 1))
            bundles[key] = bundle
        results[key] = res
    prim = primary_test(results, bundles, pred, newv, ggen_ok)
    prim["S8_leave_one_pair_out"] = {k: {kk: v for kk, v in primary_test(results, bundles, pred, newv, ggen_ok, exclude=(k,)).items()
                                         if kk in ("verdict", "reason", "p", "n_informative_by_line")}
                                     for k in sorted(results) if results[k].get("is_primary") and results[k].get("informative")}
    prim["S1_top14_primary"] = {k: dict(rank=results[k]["rank"], top14=bool(results[k]["rank"] <= TOP),
                                        luck_rate=results[k]["secondary"]["per_drug"][results[k]["true"][0]]["S11_null_top14_rate"])
                                for k in sorted(results) if results[k].get("is_primary") and results[k].get("informative")}
    s1 = prim["S1_top14_primary"]
    if s1:
        k_inf, k_succ = len(s1), sum(v["top14"] for v in s1.values())
        prim["S1_n_informative"], prim["S1_n_top14"] = k_inf, k_succ
        prim["S1_exact_chance_of_this_or_better"] = R1.poisson_binomial_tail([v["luck_rate"] for v in s1.values()], k_succ)
    return results, prim, bundles


def write_tables_md(results: dict, prim: dict, path: Path) -> None:
    f = lambda x, nd=3: "n/a" if x is None else ("%." + str(nd) + "f") % x
    L = ["# EXPLORATORY thyroid reality check, ROUND 2: result tables (generated by the script)", "",
         "## Primary test", "", "- verdict: **%s** (%s)" % (prim["verdict"], prim["reason"]),
         "- informative primary responses by line: %s" % json.dumps(prim["n_informative_by_line"]),
         "- observed T = %s; exact p = %s (%s of %s re-pairings have T at most the observed value); G-gen ok: %s" % (
             f(float(prim["T_obs"])) if prim["T_obs"] is not None else "n/a", prim["p"], prim["n_repairings_at_most_observed"],
             prim["n_repairings_total"], prim["ggen_ok"]), ""]
    for line, d in prim["per_line"].items():
        L += ["### %s: percentile of each true drug (rows) under each measured response (columns); diagonal = the primary terms" % line, "",
              "| true drug | " + " | ".join(d["responses"]) + " |", "|---|" + "---|" * len(d["responses"])]
        for a, row in zip(d["drugs"], d["pct_matrix_float"]):
            L.append("| %s | %s |" % (a, " | ".join(f(x) for x in row)))
        L.append("")
    L += ["## Every response", "", "| key | tier | variant | line | drug | status | rank of true drug (of 146 or 147) | percentile |", "|---|---|---|---|---|---|---|---|"]
    for k in sorted(results):
        r = results[k]
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s |" % (k, r["tier"], r["variant"], r["line"], r["drug"], r["status"],
                                                               r.get("rank", "n/a"), f(r.get("percentile"))))
    if R1_RESULTS.exists():
        r1 = json.loads(R1_RESULTS.read_text())["pairs"]
        L += ["", "## S12 pooled descriptive table with Round 1 (no pooled p-value)", "", "| study | pair | line | drug | status | rank of 146 |", "|---|---|---|---|---|---|"]
        for k, r in r1.items():
            L.append("| Round 1 | %s | %s | %s | %s | %s |" % (k, r["line"], r["drug"], r["status"], r.get("rank", "n/a")))
        for k in sorted(results):
            r = results[k]
            if r["tier"] == "primary" and r["variant"] == "primary":
                L.append("| Round 2 | %s | %s | %s | %s | %s |" % (k, r["line"], r["drug"], r["status"], r.get("rank", "n/a")))
    Path(path).write_text("\n".join(L) + "\n")


# ----------------------------------------------------------------------------------------------------------------------
# lock, logs, stages
# ----------------------------------------------------------------------------------------------------------------------
def verify_lock(lock_file: Path | None = None, repo: Path = REPO):
    """Returns (n_files, mismatches). Later lines for the same path override earlier ones (amendments)."""
    lock_file = Path(lock_file or LOCK_FILE)
    if not lock_file.exists():
        return 0, ["lock file missing: " + lock_file.name]
    want = {}
    for line in lock_file.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            h, _, p = line.partition("  ")
            want[p.strip()] = h.strip()
    bad = [p for p, h in want.items() if not (repo / p).exists() or sha256_file(repo / p) != h]
    return len(want), bad


def git_state(path: Path, repo: Path = REPO) -> dict:
    """Is this file tracked and unmodified (committed)? Reports its last commit and the current HEAD (for the run record)."""
    rel = str(Path(path).resolve().relative_to(repo.resolve()))

    def git(*args):
        return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True, timeout=60).stdout.strip()

    porcelain = git("status", "--porcelain", "--", rel)
    last = git("log", "-n1", "--format=%H %cI", "--", rel)
    return dict(file=rel, committed=bool(last) and not porcelain, porcelain=porcelain,
                commit=last.split(" ")[0] if last else None, commit_time=last.split(" ")[1] if last else None, head=git("rev-parse", "HEAD"))


def log_deviation(text: str, res_dir: Path | None = None) -> None:
    res_dir = Path(res_dir or RES)
    res_dir.mkdir(parents=True, exist_ok=True)
    f = res_dir / "DEVIATIONS.md"
    if not f.exists():
        f.write_text("# Deviations log: EXPLORATORY thyroid reality check, Round 2\n\nOne entry per change after the lock commit "
                     "(time in WITA, what, why, and whether any CellGemma-vs-measured score existed at that time).\n\n")
    with open(f, "a") as fh:
        fh.write("- %s: %s\n" % (now_wita(), text))


# ----------------------------------------------------------------------------------------------------------------------
# measured files: locked lookup tables, readers, and the fetch stage (only structure is ever printed; no model output is touched)
# ----------------------------------------------------------------------------------------------------------------------
MEASURED_FILES = DATA / "measured_files.tsv"
SAMPLE_MAP = DATA / "sample_column_map.tsv"
ENSG_RE = r"^ENSG\d{11}(?:\.\d+)?$"
PLACEHOLDER_IDS = {"", "-", "na", "n/a", "nan", "none", "null"}
MIN_ID_SHARE = 0.7                       # share of real (non-placeholder) IDs that must look like the declared ID type
MIN_MAPPED = 0.30                        # share of real IDs that must map to an HGNC symbol (Round 1 rule)
MAX_MEMBER_BYTES = 300 << 20             # decompressed size cap per tar member
ROW_TOLERANCE = 0.005                    # a table may differ from the structure look's row count by at most 0.5% (spreadsheet padding)
NOT_ATTEMPTED = "not attempted: this series was not part of the approved structure look, so it has no reader in this round"


def load_measured_files(path: Path | None = None) -> dict:
    """{(series, file): rule} from the locked table (hash, size, shape, ID column and parse, scale branch, responses served)."""
    t = pd.read_csv(path or MEASURED_FILES, sep="\t", dtype=str).fillna("")
    out = {}
    for r in t.itertuples(index=False):
        k = (r.series, r.file)
        assert k not in out, k
        out[k] = r._asdict()
    return out


def load_sample_map(path: Path | None = None) -> dict:
    """{(file, gsm): row} from the locked table: the exact column label or tar member that holds each GEO sample."""
    t = pd.read_csv(path or SAMPLE_MAP, sep="\t", dtype=str).fillna("")
    out = {}
    for r in t.itertuples(index=False):
        k = (r.file, r.gsm)
        assert k not in out, k
        out[k] = r._asdict()
    return out


def rule_for_key(measured: dict, key: str):
    hits = [r for r in measured.values() if key in r["serves"].split(",")]
    assert len(hits) <= 1, "response %s is served by two files" % key
    return hits[0] if hits else None


def _download_capped(url: str, dest: Path, max_bytes: int) -> None:
    """Streaming download that stops if the file is larger than announced (the expected size comes from the locked table)."""
    import requests
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for i in range(4):
        try:
            n = 0
            with requests.get(url, stream=True, timeout=180) as r:
                r.raise_for_status()
                with open(dest, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        n += len(chunk)
                        if n > max_bytes:
                            raise DataNotUsable("download is larger than the %d bytes recorded in the structure look" % max_bytes)
                        f.write(chunk)
            return
        except DataNotUsable:
            raise
        except Exception as e:
            last = e
            import time
            time.sleep(2 ** (i + 1))
    raise DataNotUsable("download failed: %s" % type(last).__name__)


def _gunzip_capped(raw: bytes, cap: int = MAX_MEMBER_BYTES) -> bytes:
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as g:
        out = g.read(cap + 1)
    if len(out) > cap:
        raise DataNotUsable("decompressed size above the cap")
    return out


def read_source(path: Path, rule: dict, smap: dict):
    """A measured file as a DataFrame (text or xlsx) or, for a tar archive, {member name: two-column DataFrame}. The shape is compared
    with the structure look; nothing is extracted to disk."""
    kind, fname = rule["kind"], rule["file"]
    if kind == "tar":
        wanted = {r["label"]: r for (f, _), r in smap.items() if f == fname}
        out = {}
        with tarfile.open(path) as tf:
            files = {m.name: m for m in tf.getmembers() if m.isfile()}
            for name, r in sorted(wanted.items()):
                if name not in files:
                    raise DataNotUsable("G3: archive member %s is missing" % name)
                raw = tf.extractfile(files[name]).read(MAX_MEMBER_BYTES + 1)
                if len(raw) > MAX_MEMBER_BYTES:
                    raise DataNotUsable("archive member above the size cap")
                if raw[:2] == b"\x1f\x8b":
                    raw = _gunzip_capped(raw)
                df = pd.read_csv(io.BytesIO(raw), sep="\t", low_memory=False)
                if r["n_rows"] and len(df) != int(r["n_rows"]):
                    raise DataNotUsable("member %s has %d data rows, the structure look saw %s" % (name, len(df), r["n_rows"]))
                if df.shape[1] != 2:
                    raise DataNotUsable("member %s has %d columns, expected 2" % (name, df.shape[1]))
                out[name] = df
        return out
    if kind == "xlsx":
        df = pd.read_excel(path, sheet_name=rule["sheet"], engine="openpyxl")
    elif kind == "text":
        df = R1.read_text_table(path)
    else:
        raise DataNotUsable("unknown file kind %r" % kind)
    n_rows, n_cols = int(rule["n_rows"]), int(rule["n_cols"])
    if df.shape[1] != n_cols or abs(len(df) - n_rows) > max(1, ROW_TOLERANCE * n_rows):
        raise DataNotUsable("table is %d rows x %d columns, the structure look saw %d x %d" % (len(df), df.shape[1], n_rows, n_cols))
    return df


def parse_ids(ids: pd.Series, id_parse: str, hg):
    """IDs -> approved HGNC symbols (Round 1 rules). Returns (symbols aligned to ids, description of the ID type, mapped share of real IDs).
    'composite_ensembl': a cell such as 'ENSG...,GENE,type'; the comma token position that holds Ensembl IDs is found from the data.
    Placeholder IDs ('-', empty, NA) are not counted, neither for the ID-type check nor for the mapped share."""
    ids = ids.astype(str).str.strip()
    idtype = None
    if id_parse == "composite_ensembl":
        parts = ids.str.split(",", expand=True)
        real0 = ~ids.str.lower().isin(PLACEHOLDER_IDS)
        shares = [parts[j].fillna("").astype(str).str.strip().str.match(ENSG_RE)[real0].mean() if real0.any() else 0.0 for j in range(parts.shape[1])]
        j = int(np.argmax(shares))
        if shares[j] < MIN_ID_SHARE:
            raise DataNotUsable("no comma-separated token position holds Ensembl gene IDs (best share %.2f)" % shares[j])
        ids = parts[j].fillna("").astype(str).str.strip()
        idtype, id_parse = "composite cell, Ensembl gene ID in token %d" % j, "ensembl"
    real = ~ids.str.lower().isin(PLACEHOLDER_IDS)
    if not real.any():
        raise DataNotUsable("no usable IDs")
    if id_parse == "ensembl":
        share = float(ids[real].str.match(ENSG_RE).mean())
        if share < MIN_ID_SHARE:
            raise DataNotUsable("only %.0f%% of the IDs look like Ensembl gene IDs" % (100 * share))
        sym = ids.str.replace(r"\.\d+$", "", regex=True).map(hg.ensembl)
        idtype = idtype or "Ensembl gene ID"
    elif id_parse == "symbol":
        sym = ids.map(hg.map_symbol)
        idtype = "gene symbol"
    else:
        raise DataNotUsable("unknown id_parse %r" % id_parse)
    cov = float(sym[real].notna().mean())
    if cov < MIN_MAPPED:
        raise DataNotUsable("only %.1f%% of the real IDs could be mapped to HGNC symbols (%s)" % (100 * cov, idtype))
    return sym, idtype, cov


def _unique_keys(ids: pd.Series) -> pd.Series:
    """Row keys that stay unique when an ID repeats inside one per-sample file: ID, then '#', then the occurrence number."""
    s = ids.astype(str)
    return s + "#" + s.groupby(s).cumcount().astype(str)


def build_canon(key: str, spec: dict, rule: dict, source, smap: dict, hg):
    """One response's canonical matrix: genes (HGNC symbols) x [C1..Cm, T1..Tm], log2 scale (Round 1 branches). Every manifest sample
    must be mapped to a column or member of the file (G3); a failure raises DataNotUsable and nothing is guessed."""
    m, fname = spec["m"], rule["file"]
    gsms = spec["control"] + spec["treated"]
    rows = []
    for g in gsms:
        r = smap.get((fname, g))
        if r is None:
            raise DataNotUsable("G3: sample %s has no entry in the sample map for %s" % (g, fname))
        rows.append(r)
    labels = [r["label"] for r in rows]
    if len(set(labels)) != len(labels):
        raise DataNotUsable("G3: two samples of this response map to the same column")
    if rule["kind"] == "tar":
        cols, idvals, n_bad, n_tot = [], {}, 0, 0
        for g, lab in zip(gsms, labels):
            df = source.get(lab)
            if df is None:
                raise DataNotUsable("G3: archive member %s was not read" % lab)
            idc = rule["id_column"]
            if idc not in df.columns:
                raise DataNotUsable("member %s has no column %r" % (lab, idc))
            valcol = [c for c in df.columns if c != idc]
            if len(valcol) != 1:
                raise DataNotUsable("member %s: cannot tell which column holds the values" % lab)
            keys = _unique_keys(df[idc])
            vals = pd.to_numeric(df[valcol[0]], errors="coerce")
            n_bad, n_tot = n_bad + int(vals.isna().sum()), n_tot + int(len(vals))
            cols.append(pd.Series(vals.to_numpy(), index=keys.to_numpy(), name=g))
            idvals.update(dict(zip(keys, df[idc].astype(str))))
        X = pd.concat(cols, axis=1, join="outer")             # a gene missing from one sample's file counts as 0 in that sample
        ids = pd.Series([idvals[k] for k in X.index], index=X.index)
        n_rows_in_file = int(max(len(c) for c in cols))
        bad_share = n_bad / max(1, n_tot)
    else:
        df = source
        cols_present = list(df.columns)
        for lab in labels:
            if cols_present.count(lab) != 1:
                raise DataNotUsable("G3: column %r is not present exactly once" % lab)
        if rule["id_column"] == "@0":
            ids = df.iloc[:, 0]
        elif rule["id_column"] in cols_present:
            ids = df[rule["id_column"]]
        else:
            raise DataNotUsable("ID column %r not found" % rule["id_column"])
        X = df[labels].apply(pd.to_numeric, errors="coerce")
        n_rows_in_file = int(len(df))
        X.columns = gsms
        bad_share = float(X.isna().to_numpy().mean())
    if bad_share > 0.05:
        raise DataNotUsable("more than 5% non-numeric or missing values in the assigned columns")
    X = X.fillna(0.0)
    if rule["scale"] == "counts":
        v = X.to_numpy(float)
        if not np.all(np.abs(v - np.round(v)) < 1e-9):
            raise DataNotUsable("a counts file holds values that are not whole numbers")
    Ylog, branch = R1.to_log2(X, rule["scale"])
    sym, idtype, cov = parse_ids(ids, rule["id_parse"], hg)
    Yg = R1.collapse_by_symbol(sym, Ylog)
    Yg.columns = ["C%d" % i for i in range(1, m + 1)] + ["T%d" % i for i in range(1, m + 1)]
    meta = dict(key=key, series=spec["series"], file=fname, id_type=idtype, scale_branch=branch, n_rows_in_file=n_rows_in_file,
                mapped_fraction=round(cov, 3), n_genes_after_collapse=int(len(Yg)), control_labels=labels[:m], treated_labels=labels[m:])
    return Yg, meta


def stage_fetch(hg, cache: Path | None = None, res_dir: Path | None = None, downloader=None, lock: dict | None = None,
                measured_path: Path | None = None, map_path: Path | None = None, manifest: Path | None = None) -> dict:
    cache, res_dir = Path(cache or CACHE), Path(res_dir or RES)
    downloader = downloader or _download_capped
    cache.mkdir(parents=True, exist_ok=True)
    res_dir.mkdir(parents=True, exist_ok=True)
    measured, smap, specs = load_measured_files(measured_path), load_sample_map(map_path), load_manifest(manifest)
    report = dict(fetched_at=now_wita(), lock=lock, files={}, pairs={})
    sources = {}
    for (series, fname), rule in sorted(measured.items()):
        tag = "%s/%s" % (series, fname)
        fpath = cache / "files" / series / fname
        try:
            if not fpath.exists():
                fpath.parent.mkdir(parents=True, exist_ok=True)
                part = fpath.with_name(fname + ".part")
                downloader(rule["url"], part, int(rule["bytes"]))
                part.replace(fpath)
            digest, size = sha256_file(fpath), fpath.stat().st_size
            if digest != rule["sha256"] or size != int(rule["bytes"]):
                raise DataNotUsable("the file differs from the one inspected in the structure look (sha256 or size)")
            src = read_source(fpath, rule, smap)
            sources[(series, fname)] = src
            shape = ("%d members" % len(src)) if isinstance(src, dict) else "%d rows x %d columns" % src.shape
            report["files"][tag] = dict(url=rule["url"], bytes=size, sha256=digest, status="ok", shape=shape)
            print("%s: %d bytes, sha256 matches the structure look, %s" % (tag, size, shape))
        except Exception as e:
            report["files"][tag] = dict(url=rule["url"], status="unusable", reason="%s: %s" % (type(e).__name__, str(e)[:200]))
            print("%s: UNUSABLE (%s: %s)" % (tag, type(e).__name__, str(e)[:160]))
    for key, spec in sorted(specs.items()):
        rule = rule_for_key(measured, key)
        try:
            if rule is None:
                report["pairs"][key] = dict(status="data not usable", reason=NOT_ATTEMPTED)
                print("%s: %s" % (key, NOT_ATTEMPTED))
                continue
            src = sources.get((rule["series"], rule["file"]))
            if src is None:
                raise DataNotUsable("its data file is unusable (%s)" % report["files"][rule["series"] + "/" + rule["file"]].get("reason", "?"))
            Yg, meta = build_canon(key, spec, rule, src, smap, hg)
            Yg.to_csv(cache / ("canon_%s.tsv.gz" % key.replace(":", "_")), sep="\t")
            report["pairs"][key] = dict(status="parsed", **meta)
            print("%s: parsed. control=%s treated=%s | %s | branch=%s | %d genes (mapped %.1f%% of real IDs)" % (
                key, meta["control_labels"], meta["treated_labels"], meta["id_type"], meta["scale_branch"], meta["n_genes_after_collapse"],
                100 * meta["mapped_fraction"]))
        except (DataNotUsable, R1.DataNotUsable, ValueError, KeyError) as e:
            report["pairs"][key] = dict(status="data not usable", reason="%s: %s" % (type(e).__name__, str(e)[:300]))
            print("%s: DATA NOT USABLE (%s)" % (key, str(e)[:200]))
    (res_dir / "fetch_report.json").write_text(json.dumps(report, indent=2))
    return report


def stage_score(hg, cache: Path | None = None, res_dir: Path | None = None, new_csv: Path | None = None, manifest: Path | None = None,
                allow_rerun: str | None = None) -> dict:
    res_dir, cache = Path(res_dir or RES), Path(cache or CACHE)
    res_dir.mkdir(parents=True, exist_ok=True)
    done = res_dir / "SCORING_DONE.json"
    if done.exists() and not allow_rerun:
        raise SystemExit("scoring already ran (%s). A second run needs --allow-rerun \"reason\"." % done.name)
    if allow_rerun:
        log_deviation("scoring re-run allowed: " + allow_rerun, res_dir)
    if not (res_dir / "fetch_report.json").exists():
        raise SystemExit("no fetch_report.json: run the fetch stage first (scoring is allowed to run only once).")
    gpath = res_dir / "ggen_report.json"
    if not gpath.exists():
        raise SystemExit("no ggen_report.json: the model-only G-gen gate must be run (and committed) before scoring.")
    new_csv = Path(new_csv or NEW_CSV)
    ggen = json.loads(gpath.read_text())
    if ggen.get("new_csv_sha256") != sha256_file(new_csv):
        raise SystemExit("the new CellGemma outputs changed after the G-gen report was made: rerun the ggen stage.")
    fr = json.loads((res_dir / "fetch_report.json").read_text())
    status = fr.get("pairs", {})
    specs = load_manifest(manifest)
    canons = {}
    for key in specs:
        f = cache / ("canon_%s.tsv.gz" % key.replace(":", "_"))
        canons[key] = pd.read_csv(f, sep="\t", index_col=0) if (f.exists() and status.get(key, {}).get("status") == "parsed") else None
    pred = R1.build_predictions(hg)
    newv, outside = build_new_vectors(hg, pred, new_csv)
    results, prim, bundles = run_scoring(canons, specs, pred, newv, bool(ggen["ok"]), status)
    for key, b in bundles.items():
        pd.DataFrame(dict(drug=pred["drugs"], rho=b["rho"], rank=[1 + int((b["rho"] > x).sum()) for x in b["rho"]])
                     ).sort_values("rank").to_csv(res_dir / ("rho_%s.csv" % key.replace(":", "_").replace("-", "")), index=False)
    for line, d in prim["per_line"].items():
        pd.DataFrame(d["pct_matrix_float"], index=d["drugs"], columns=d["responses"]).to_csv(
            res_dir / ("percentile_matrix_%s.csv" % line.replace("-", "")))
    out = dict(responses=results, primary=prim)
    jdump(out, res_dir / "pair_results.json")
    write_tables_md(results, prim, res_dir / "RESULTS_TABLES.md")
    rec = dict(scored_at=now_wita(), script_sha256=sha256_file(Path(__file__)), round1_script_sha256=sha256_file(Path(R1.__file__)),
               protocol_sha256=sha256_file(REPO / PROTOCOL), hgnc_map_sha256=hg.sha256, new_csv_sha256=sha256_file(new_csv),
               ggen_report_sha256=sha256_file(gpath), ggen_ok=bool(ggen["ok"]), new_drug_smiles_sha256=sha256_file(NEW_SMILES),
               conditions_sha256=sha256_file(NEW_COND), manifest_sha256=sha256_file(Path(manifest or manifest_path())),
               cellgemma_inputs={p: sha256_file(REPO / p) for p in R1.RAW_OUTPUTS + [R1.PANEL_CSV]}, raw_files=fr.get("files"),
               fetch_pairs=fr.get("pairs"), lock=fr.get("lock"), versions=R1.pkg_versions(), n_generations_existing=pred["n_generations"],
               vocabulary_size=len(pred["vocab"]), new_calls_outside_vocabulary=outside, verdict=prim["verdict"])
    jdump(rec, res_dir / "run_record.json")
    done.write_text(json.dumps(dict(scored_at=rec["scored_at"], script_sha256=rec["script_sha256"], verdict=prim["verdict"])))
    print("\nVERDICT: %s  (%s)" % (prim["verdict"], prim["reason"]))
    for k in sorted(results):
        r = results[k]
        print("  %-14s %-9s %-7s %-14s %s | rank %s" % (k, r["tier"], r["line"], r["drug"][:14], r["status"], r.get("rank", "n/a")))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="stage", required=True)
    for name in ("ggen", "fetch", "score", "verify-lock"):
        p = sub.add_parser(name)
        if name != "verify-lock":
            p.add_argument("--no-lock-check", metavar="REASON")
        if name == "score":
            p.add_argument("--allow-rerun", metavar="REASON")
    a = ap.parse_args(argv)
    n, bad = verify_lock()
    if a.stage == "verify-lock":
        print("locked files: %d; mismatches: %s" % (n, bad or "none"))
        return 0 if not bad else 2
    if bad:
        if not a.no_lock_check:
            print("REFUSING: locked files changed or lock missing: %s\nUse --no-lock-check \"reason\" only for a logged deviation." % bad)
            return 2
        log_deviation("lock check skipped (%s); mismatches: %s" % (a.no_lock_check, bad))
    hg = R1.Hgnc()
    if a.stage == "ggen":
        lk = git_state(LOCK_FILE)
        if not lk["committed"]:
            if not a.no_lock_check:
                print("REFUSING: the lock file must be committed before any new CellGemma output is evaluated (git: %r)." % lk["porcelain"])
                return 2
            log_deviation("ggen without a committed lock (%s)" % a.no_lock_check)
        stage_ggen(hg)
    elif a.stage == "fetch":
        lk, gg = git_state(LOCK_FILE), git_state(RES / "ggen_report.json")
        if not lk["committed"] or not gg["committed"]:
            if not a.no_lock_check:
                print("REFUSING: the lock file and the committed G-gen report must both exist before any measured file is downloaded "
                      "(lock committed: %s; G-gen report committed: %s)." % (lk["committed"], gg["committed"]))
                return 2
            log_deviation("fetch without a committed lock / G-gen report (%s)" % a.no_lock_check)
        stage_fetch(hg, lock=dict(lock=lk, ggen=gg))
    else:
        stage_score(hg, allow_rerun=a.allow_rerun)
    return 0


if __name__ == "__main__":
    sys.exit(main())
