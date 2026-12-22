#!/usr/bin/env python3
"""EXPLORATORY sensitivity analysis S12 of the thyroid reality check: TT x dinaciclib under an ASSUMED column order.

Why this exists. The dinaciclib count table (GSE114069_FeatureCounts.txt.gz) names its sample columns "Sample 1" to
"Sample 16", and no public record says which column is which sample. The locked protocol (5.1) therefore treats the
pairs P3 and S-c as "data not usable" (no guessing), and the locked verdict is computed without them. This script, which
was defined and committed BEFORE any score existed (results/EXPLORATORY_thyroid_reality_check/DEVIATIONS.md, Entry 1),
asks what P3 and S-c would show IF column "Sample k" is the k-th sample of the GEO listing (GSM3132043 .. GSM3132058).
It never changes the locked verdict.

What it does, in order:
  0. refuses to run unless the locked files verify, the locked `score` stage has already run, and it has not run before;
  1. K0 layout check: 16 columns "Sample 1".."Sample 16" and the 16 catalogue titles in the expected order;
  2. A1 (cell-line blocks) and A2 (replicate pairing): outcome-blind checks that use no CellGemma prediction and no
     treated-versus-control contrast and print only PASS/FAIL and counts;
  3. only if K0, A1 and A2 all pass: renames the columns to the catalogue titles and scores P3 (24 h) and S-c (12 h)
     with the SAME locked code (gates, rank among the same 146 candidates, secondary endpoints, same seeds);
  4. writes results/EXPLORATORY_thyroid_reality_check/SENSITIVITY_S12.{json,md} with the locked verdict first and the
     descriptive three-pair verdict "as if P3x counted as P3" next to it.

Run (from the repository root, after the locked score stage):
    python3 -I scripts/EXPLORATORY_thyroid_reality_check_p3_assumed_order.py [--allow-rerun "reason"]
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
LOCKED_SCRIPT = REPO / "scripts" / "EXPLORATORY_thyroid_reality_check.py"
SERIES = "GSE114069"
DATA_FILE = "GSE114069_FeatureCounts.txt.gz"

ASSUMPTION = ("ASSUMED COLUMN ORDER: column 'Sample k' of the dinaciclib count table is the k-th sample of the GEO listing "
              "(GSM3132043 .. GSM3132058). This is an assumption, not a documented fact; the checks below test the "
              "cell-line blocks and the replicate pairing only, not which replicate pair is treated.")

TT_TITLES = ["TT 12h_0nM_1", "TT 12h_0nM_2", "TT 12h_10nM_1", "TT 12h_10nM_2",
             "TT 24h_0nM_1", "TT 24h_0nM_2", "TT 24h_10nM_1", "TT 24h_10nM_2"]
MZ_TITLES = ["MZ-CRC-1 12h_0nM_1", "MZ-CRC-1 12h_0nM_2", "MZ-CRC-1 12h_20nM_1", "MZ-CRC-1 12h_20nM_2",
             "MZ-CRC-1 24h_0nM_1", "MZ-CRC-1 24h_0nM_2", "MZ-CRC-1 24h_20nM_1", "MZ-CRC-1 24h_20nM_2"]
EXPECTED_TITLES = TT_TITLES + MZ_TITLES
A2_MIN = 12              # A2: at least this many of the 16 samples must have their assumed replicate as nearest neighbour
RELABEL = {"P3": "P3x", "S-c": "S-cx"}


def load_locked():
    spec = importlib.util.spec_from_file_location("rc_locked", str(LOCKED_SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


rc = load_locked()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------------------
# outcome-blind checks (pure functions)
# ----------------------------------------------------------------------------------------------------------------------
def check_layout(sample_cols, titles_in_gsm_order) -> dict:
    """K0: the 16 sample columns are named 'Sample 1'..'Sample 16' in that order, and the catalogue lists exactly the
    expected 16 titles in GSM order."""
    cols = [str(c).strip() for c in sample_cols]
    cols_ok = cols == ["Sample %d" % i for i in range(1, 17)]
    titles_ok = list(titles_in_gsm_order) == EXPECTED_TITLES
    return dict(ok=bool(cols_ok and titles_ok), columns_ok=bool(cols_ok), titles_ok=bool(titles_ok),
                n_columns=len(cols), n_titles=len(list(titles_in_gsm_order)))


def block_checks(Y: np.ndarray) -> dict:
    """Y: genes x 16 matrix of log-CPM; columns 0-7 = assumed TT block, 8-15 = assumed MZ-CRC-1 block.
    A1: every sample has a higher mean correlation with the other samples of its own block than with the other block
        (genes in the top half by mean level, each gene centred across the 16 samples). Required: 16 of 16.
    A2: within each block separately (same genes, centred across the block's 8 samples) the most correlated other
        sample is the assumed replicate (0-1, 2-3, 4-5, 6-7 inside the block). Required: at least A2_MIN of 16.
    Returns counts and booleans only."""
    Y = np.asarray(Y, dtype=float)
    assert Y.shape[1] == 16
    gm = Y.mean(axis=1)
    Z = Y[gm >= np.median(gm)]
    Zc = Z - Z.mean(axis=1, keepdims=True)
    R = np.corrcoef(Zc.T)
    own_higher = 0
    for i in range(16):
        own = list(range(0, 8)) if i < 8 else list(range(8, 16))
        oth = list(range(8, 16)) if i < 8 else list(range(0, 8))
        r_own = float(np.mean([R[i, j] for j in own if j != i]))
        r_oth = float(np.mean([R[i, j] for j in oth]))
        own_higher += int(r_own > r_oth)
    partner = 0
    for b0 in (0, 8):
        Zb = Z[:, b0:b0 + 8]
        Zbc = Zb - Zb.mean(axis=1, keepdims=True)
        Rb = np.corrcoef(Zbc.T)
        np.fill_diagonal(Rb, -np.inf)
        for i in range(8):
            partner += int(int(np.argmax(Rb[i])) == (i ^ 1))
    return dict(n_genes_used=int(len(Z)), A1_n_own_block_higher=int(own_higher), A1_ok=bool(own_higher == 16),
                A2_n_partner_nearest=int(partner), A2_min_required=A2_MIN, A2_ok=bool(partner >= A2_MIN))


def combine_verdicts(pairs: dict, p3x: dict | None, N: int, locked_verdict: str) -> dict:
    """Descriptive only: the locked decision table applied as if P3x counted as the third primary pair."""
    inf = [p for p in ("P1", "P2") if pairs.get(p, {}).get("informative")]
    succ = [p for p in inf if pairs[p].get("success")]
    rates = [pairs[p]["secondary"]["S11_null_top14_rate"] for p in inf]
    if p3x and p3x.get("informative"):
        inf.append("P3x")
        rates.append(p3x["secondary"]["S11_null_top14_rate"])
        if p3x.get("success"):
            succ.append("P3x")
    k, s = len(inf), len(succ)
    v = rc.verdict(k, s)
    return dict(informative=inf, successful=succ, k=k, successes=s, verdict=v,
                nominal_chance=(rc.binom_tail(k, s, rc.TOP / N) if k >= 1 else None),
                S11_exact_chance=(rc.poisson_binomial_tail(rates, s) if k >= 1 else None),
                locked_verdict=locked_verdict, differs_from_locked=bool(v != locked_verdict))


# ----------------------------------------------------------------------------------------------------------------------
# run
# ----------------------------------------------------------------------------------------------------------------------
def run(hg=None, cache: Path | None = None, res_dir: Path | None = None, allow_rerun: str | None = None,
        check_lock: bool = True) -> dict:
    cache = Path(cache) if cache else rc.CACHE
    res_dir = Path(res_dir) if res_dir else rc.RES
    done = res_dir / "SENSITIVITY_S12_DONE.json"
    if done.exists() and not allow_rerun:
        raise SystemExit("S12 already ran (%s). A second run needs --allow-rerun \"reason\"." % done.name)
    if check_lock:
        n, bad = rc.verify_lock()
        if bad:
            raise SystemExit("REFUSING: locked files changed or lock missing: %s" % bad)
    if not (res_dir / "SCORING_DONE.json").exists() or not (res_dir / "pair_results.json").exists():
        raise SystemExit("REFUSING: run the locked score stage first; S12 is defined to run after it.")
    if allow_rerun:
        with open(res_dir / "DEVIATIONS.md", "a") as fh:
            fh.write("- %s: S12 re-run allowed: %s\n" % (rc.now_wita(), allow_rerun))
    locked = json.loads((res_dir / "pair_results.json").read_text())
    pairs = locked["pairs"]
    locked_verdict = locked["primary_summary"]["verdict"]
    hg = hg or rc.Hgnc()
    fpath, cpath = cache / DATA_FILE, cache / (SERIES + "_catalogue.txt")
    out = dict(name="S12 sensitivity (EXPLORATORY): dinaciclib pairs under an assumed column order",
               assumption=ASSUMPTION, run_at=rc.now_wita(), locked_verdict=locked_verdict, pairs={}, status=None)

    df = rc.read_text_table(fpath)
    cat = rc.parse_catalogue(cpath.read_text(errors="replace"))
    gsm = sorted(cat, key=lambda g: int(g[3:]))
    titles = [cat[g] for g in gsm]
    idcol = rc.pick_id_column(df)
    sample_cols = [c for c in df.columns if c != idcol]
    out["K0"] = check_layout(sample_cols, titles)
    out["id_column"] = str(idcol)
    if not out["K0"]["ok"]:
        out["status"] = "assumed order not supported by the data: K0 layout check failed"
    else:
        X = df[sample_cols].apply(pd.to_numeric, errors="coerce")
        if X.isna().to_numpy().mean() > 0.05:
            out["status"] = "assumed order not supported by the data: more than 5% non-numeric values"
        else:
            Y, _ = rc.to_log2(X.fillna(0.0), "counts")
            out["checks"] = block_checks(Y.to_numpy())
            if not out["checks"]["A1_ok"]:
                out["status"] = "assumed order not supported by the data: A1 (cell-line blocks) failed"
            elif not out["checks"]["A2_ok"]:
                out["status"] = "assumed order not supported by the data: A2 (replicate pairing) failed"
    if out["status"] is None:
        renamed = df.rename(columns={c: t for c, t in zip(sample_cols, titles)})
        canons, metas = {}, {}
        for pid in ("P3", "S-c"):
            try:
                canons[pid], metas[pid] = rc.parse_pair(pid, rc.PAIRS[pid], dict(df=renamed, titles={}), hg, None, None)
            except rc.DataNotUsable as e:
                out["pairs"][RELABEL[pid]] = dict(pair=RELABEL[pid], informative=False, status="data not usable: %s" % str(e)[:250])
        pred = rc.build_predictions(hg)
        N = len(pred["drugs"])
        for pid, canon in canons.items():
            res, bundle = rc.analyse_pair(pid, rc.PAIRS[pid], canon, pred)
            res["pair"], res["tier"], res["assumption"], res["parse"] = RELABEL[pid], "sensitivity (assumed order)", ASSUMPTION, metas[pid]
            out["pairs"][RELABEL[pid]] = res
            if bundle is not None:
                pd.DataFrame(dict(drug=pred["drugs"], rho=bundle["rho"],
                                  rank=[1 + int((bundle["rho"] > x).sum()) for x in bundle["rho"]],
                                  is_true_drug=[d == rc.PAIRS[pid]["drug"] for d in pred["drugs"]])
                             ).sort_values("rank").to_csv(res_dir / ("rho_%s_assumed_order.csv" % RELABEL[pid].replace("-", "")), index=False)
        out["status"] = "computed"
        out["combined_descriptive"] = combine_verdicts(pairs, out["pairs"].get("P3x"), N, locked_verdict)
    out["provenance"] = dict(script_sha256=sha256_file(Path(__file__)), locked_script_sha256=sha256_file(LOCKED_SCRIPT),
                             data_file_sha256=sha256_file(fpath), catalogue_sha256=sha256_file(cpath),
                             lock=rc.lock_state(), versions=rc.pkg_versions())
    dump = lambda o: o.item() if hasattr(o, "item") else str(o)
    (res_dir / "SENSITIVITY_S12.json").write_text(json.dumps(out, indent=2, default=dump))
    write_md(out, res_dir / "SENSITIVITY_S12.md")
    done.write_text(json.dumps(dict(run_at=out["run_at"], status=out["status"], script_sha256=out["provenance"]["script_sha256"])))
    return out


def write_md(out: dict, path: Path) -> None:
    f = rc.fmt
    L = ["# S12 sensitivity (EXPLORATORY): dinaciclib pairs under an ASSUMED column order", "",
         "**" + ASSUMPTION + "**", "",
         "Locked headline verdict (computed without P3 and S-c, which are 'data not usable' under protocol 5.1): **%s**" % out["locked_verdict"], "",
         "Checks (outcome-blind; counts only): K0 layout ok = %s" % out["K0"]["ok"]]
    c = out.get("checks")
    if c:
        L.append("A1 cell-line blocks: %d of 16 samples closer to their own block (16 required) -> %s. "
                 "A2 replicate pairing: %d of 16 samples have their assumed replicate as nearest neighbour (%d required) -> %s. "
                 "Genes used: %d." % (c["A1_n_own_block_higher"], "PASS" if c["A1_ok"] else "FAIL", c["A2_n_partner_nearest"],
                                      c["A2_min_required"], "PASS" if c["A2_ok"] else "FAIL", c["n_genes_used"]))
    L += ["", "Status: **%s**" % out["status"], ""]
    if out["pairs"]:
        L += ["| Pair | Informative | Gates | Rank of dinaciclib (of 146) | Top 14? | Same-target class best rank | S11 luck rate (shuffled z) |", "|---|---|---|---|---|---|---|"]
        for pid in ("P3x", "S-cx"):
            r = out["pairs"].get(pid)
            if not r:
                continue
            g = r.get("gates", {})
            gs = ", ".join("%s %s" % (k, "ok" if (v or {}).get("ok") else "FAIL") for k, v in g.items() if v is not None) or "n/a"
            sec = r.get("secondary", {})
            L.append("| %s | %s | %s | %s | %s | %s | %s |" % (pid, r.get("informative"), gs, r.get("rank", "n/a"), r.get("success", "n/a"),
                                                              sec.get("S3_best_class_rank", "n/a"), f(sec.get("S11_null_top14_rate"))))
    cd = out.get("combined_descriptive")
    if cd:
        L += ["", "Descriptive three-pair verdict, as if P3x counted as P3: **%s** (k = %d informative, %d successes; nominal chance of this or better %s; "
              "chance with the shuffled-z rates %s). Differs from the locked verdict: **%s**." % (
                  cd["verdict"], cd["k"], cd["successes"], f(cd["nominal_chance"], 4), f(cd["S11_exact_chance"], 4),
                  "YES" if cd["differs_from_locked"] else "no")]
    L += ["", "This table never replaces the locked verdict. The checks cannot show which replicate pair is treated; that rests on the GEO listing order."]
    path.write_text("\n".join(L) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--allow-rerun", metavar="REASON")
    a = ap.parse_args(argv)
    out = run(allow_rerun=a.allow_rerun)
    print("S12 status:", out["status"])
    print("K0 layout:", out["K0"])
    if out.get("checks"):
        print("checks:", out["checks"])
    for pid, r in out["pairs"].items():
        print("  %-5s informative=%s status=%s rank=%s" % (pid, r.get("informative"), r.get("status"), r.get("rank", "n/a")))
    if out.get("combined_descriptive"):
        print("combined (descriptive):", out["combined_descriptive"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
