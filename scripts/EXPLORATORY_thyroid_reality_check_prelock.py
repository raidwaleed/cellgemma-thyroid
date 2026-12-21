#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check: PRE-LOCK feasibility checks, CellGemma side ONLY.

Uses NO measured (real) expression data of any kind. It reads the frozen CellGemma raw outputs and one public HGNC
symbol table, and reports:
  (1) how many called gene symbols map to current HGNC symbols (feeds the gene-mapping rule), and
  (2) a "self-retrieval ceiling": can the model's own repeats identify a drug among the 146 candidates in the same
      line? (a loose reference only; real measured responses are richer than one generated gene list).
Belongs to notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md (DRAFT).
Run from anywhere:  python3 -I scripts/EXPLORATORY_thyroid_reality_check_prelock.py --hgnc PATH_TO_hgnc_complete_set.txt
"""
import argparse, ast, hashlib, json, platform, time
from pathlib import Path
import numpy as np, pandas as pd, scipy
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[1]
RAW = ["results/tierA_runpod/cellgemma_raw_outputs.csv", "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"]
TOP = 14                                   # success = rank <= 14 of 146 candidates (top 10%)
PRIMARY = [("B-CPAP", "Dabrafenib"), ("CAL-62", "Niraparib"), ("TT", "Dinaciclib")]
SECONDARY = [("8505C", "PLX-4720"), ("B-CPAP", "PLX-4720")]   # stand-ins for vemurafenib (not in the panel)
MPAS = ["PHLDA1", "SPRY2", "SPRY4", "DUSP4", "DUSP6", "CCND1", "EPHA2", "EPHA4", "ETV4", "ETV5"]  # Wagle 2018, Methods


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frozen_parse():
    """Load the frozen `parse` function from scripts/score_cellgemma_outputs.py WITHOUT running the rest of that file."""
    tree = ast.parse((REPO / "scripts/score_cellgemma_outputs.py").read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "parse")
    ns = {}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), "frozen_parse", "exec"), ns)
    return ns["parse"]


def rowz(M):
    """Rows -> mid-ranks (ties averaged), centred, unit length. Dot products of these rows are Spearman correlations."""
    Rk = rankdata(M, axis=1, method="average")
    Rk = Rk - Rk.mean(axis=1, keepdims=True)
    n = np.linalg.norm(Rk, axis=1, keepdims=True)
    n[n == 0] = np.inf                      # constant row (no calls) -> correlation 0
    return (Rk / n).astype(np.float32)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hgnc", required=True)
    ap.add_argument("--out", default="results/EXPLORATORY_thyroid_reality_check/prelock_feasibility.json")
    a = ap.parse_args()
    t0 = time.time()
    parse = frozen_parse()
    panel = pd.read_csv(REPO / "drug_panel.csv").drop_duplicates("drug_name")
    cols = ["cell_line", "drug_name", "conc_uM", "rep", "raw_text"]
    R = pd.concat([pd.read_csv(REPO / p, usecols=cols) for p in RAW], ignore_index=True)
    assert R.conc_uM.nunique() == 1 and float(R.conc_uM.iloc[0]) == 5.0
    n_rows_all = len(R)
    R = R[R.drug_name.isin(set(panel.drug_name))].reset_index(drop=True)      # drops the DMSO control rows
    R["k"] = R.groupby(["cell_line", "drug_name"]).cumcount()
    assert R.groupby(["cell_line", "drug_name"]).size().eq(3).all()
    parsed = [parse(t) for t in R.raw_text]
    vocab = sorted({g for up, dn in parsed for g in up + dn})
    idx = {g: i for i, g in enumerate(vocab)}
    V = len(vocab)

    # ---- (1) gene-symbol mapping coverage -------------------------------------------------------------------------
    H = pd.read_csv(a.hgnc, sep="\t", dtype=str, usecols=["symbol", "alias_symbol", "prev_symbol", "status"])
    H = H[H.status == "Approved"]
    approved = {s.upper(): s for s in H.symbol}

    def multi(col):
        m = {}
        for sym, vals in zip(H.symbol, H[col].fillna("")):
            for v in vals.split("|"):
                if v:
                    m.setdefault(v.upper(), set()).add(sym)
        return m

    prev, alias = multi("prev_symbol"), multi("alias_symbol")
    cls = {}
    for g in vocab:
        if g in approved:
            cls[g] = "approved"
        elif g in prev and len(prev[g]) == 1:
            cls[g] = "previous_symbol_unique"
        elif g in alias and len(alias[g]) == 1 and g not in prev:
            cls[g] = "alias_unique"
        elif g in prev or g in alias:
            cls[g] = "ambiguous"
        else:
            cls[g] = "unmatched"
    n_calls = {g: 0 for g in vocab}
    for up, dn in parsed:
        for g in up + dn:
            n_calls[g] += 1
    tot_calls = sum(n_calls.values())
    mapping = {}
    for c in ["approved", "previous_symbol_unique", "alias_unique", "ambiguous", "unmatched"]:
        gs = [g for g in vocab if cls[g] == c]
        mapping[c] = dict(distinct_symbols=len(gs), share_of_distinct=round(len(gs) / V, 4),
                          share_of_all_calls=round(sum(n_calls[g] for g in gs) / tot_calls, 4),
                          examples=gs[:6])

    # ---- (2) self-retrieval ceiling -------------------------------------------------------------------------------
    rng = np.random.default_rng(20261222)
    per_line, primary_out, null_hits, null_n = {}, {}, 0, 0
    for line in sorted(R.cell_line.unique()):
        sub = R[R.cell_line == line]
        drugs = sorted(sub.drug_name.unique())
        di = {d: i for i, d in enumerate(drugs)}
        D = len(drugs)
        G = np.zeros((D, 3, V), np.float32)
        for i in sub.index:
            up, dn = parsed[i]
            d, k = di[R.at[i, "drug_name"]], int(R.at[i, "k"])
            for g in up:
                G[d, k, idx[g]] = 1.0
            for g in dn:
                G[d, k, idx[g]] = -1.0
        ranks = []
        for r in range(3):
            real = G[:, r, :]                                   # one held-out generation per drug
            cand = (G.sum(axis=1) - real) / 2.0                 # the other two generations, averaged
            Sm = rowz(real) @ rowz(cand).T
            diag = np.diag(Sm)
            ranks.append(1 + (Sm > diag[:, None]).sum(axis=1))
            perm = rng.permutation(D)                           # null check: pair each real with a RANDOM drug's candidate
            dnull = Sm[np.arange(D), perm]
            rk_null = 1 + (Sm > dnull[:, None]).sum(axis=1)
            null_hits += int((rk_null <= TOP).sum()); null_n += D
        ranks = np.array(ranks)                                 # (3, D)
        per_line[line] = dict(n_drugs=D, top14_rate=round(float((ranks <= TOP).mean()), 4),
                              median_rank=float(np.median(ranks)))
        for (l, d) in PRIMARY + SECONDARY:
            if l == line:
                veclen = int((np.abs(G[di[d]]).sum(axis=0) > 0).sum())
                primary_out[f"{l} x {d}"] = dict(tier="primary" if (l, d) in PRIMARY else "secondary (stand-in drug)", rank_when_each_repeat_is_held_out=[int(x) for x in ranks[:, di[d]]],
                                                 genes_called_at_least_once_in_3_repeats=veclen,
                                                 line_top14_rate=per_line[line]["top14_rate"])
                if l == "B-CPAP":
                    gi = [(g, g in idx) for g in MPAS]
                    presence = {}
                    for g in MPAS:
                        presence[g] = dict(in_model_vocabulary=g in idx,
                                           hgnc_class=cls.get(g),
                                           repeats_calling_it_at_all=int((np.abs(G[di[d], :, idx[g]]) > 0).sum()) if g in idx else 0)
                    primary_out[f"{l} x {d}"]["mpas_genes_presence_not_direction"] = presence

    rates = [v["top14_rate"] for v in per_line.values()]
    out = dict(
        what="PRE-LOCK feasibility, CellGemma side only; no measured expression data used",
        generated=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()) + " UTC",
        inputs=dict(raw_rows_all=n_rows_all, rows_used_without_DMSO=len(R), lines=len(per_line),
                    drugs=int(R.drug_name.nunique()), generations_per_pair=3, conc_uM=5.0,
                    vocabulary_genes_called_at_least_once=V, total_gene_calls=tot_calls,
                    sha256={p: sha256(REPO / p) for p in RAW + ["drug_panel.csv"]},
                    hgnc_file_sha256=sha256(a.hgnc), hgnc_approved_symbols=len(approved)),
        gene_symbol_mapping=mapping,
        self_retrieval=dict(rule="hold out one generation per drug as pseudo-response; candidates = mean of the other two "
                                 "generations of every drug in the same line; Spearman; success = rank <= 14 of 146",
                            chance_top14=round(TOP / 146, 4),
                            null_check_top14_rate=round(null_hits / null_n, 4), null_check_trials=null_n,
                            across_lines=dict(mean_top14_rate=round(float(np.mean(rates)), 4),
                                              min=round(float(min(rates)), 4), max=round(float(max(rates)), 4)),
                            per_line=per_line, pairs=primary_out),
        environment=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                         pandas=pd.__version__, seconds=round(time.time() - t0, 1)))
    outp = REPO / a.out
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text(json.dumps(out, indent=2))
    print(json.dumps({k: out[k] for k in ["inputs", "gene_symbol_mapping"]}, indent=1)[:3500])
    sr = out["self_retrieval"]
    print("\nSELF-RETRIEVAL  chance=%.4f  null-check=%.4f (n=%d)  across-lines mean=%.3f range %.3f-%.3f" % (
        sr["chance_top14"], sr["null_check_top14_rate"], sr["null_check_trials"],
        sr["across_lines"]["mean_top14_rate"], sr["across_lines"]["min"], sr["across_lines"]["max"]))
    for l, v in sr["per_line"].items():
        print("  %-11s top14=%.3f  median rank=%5.1f" % (l, v["top14_rate"], v["median_rank"]))
    print("\nPAIRS")
    for k, v in sr["pairs"].items():
        print("  %-26s %-26s ranks when each repeat is held out: %s | genes called: %d | line top14 rate %.3f" % (k, v["tier"], v["rank_when_each_repeat_is_held_out"], v["genes_called_at_least_once_in_3_repeats"], v["line_top14_rate"]))
    print("\nwrote", outp, "in", out["environment"]["seconds"], "s")


if __name__ == "__main__":
    main()
