#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2: PRE-LOCK feasibility checks, CellGemma side ONLY.

Uses NO measured (real) expression data of any kind. It reads only the frozen CellGemma raw outputs
(results/tierA_runpod and results/rest_gdsc2_runpod) and reports, for the three cell lines that Round 2 uses
(8505C, CAL-62, B-CPAP):

  (1) self-retrieval: can the model's own held-out repeat pick out the same drug among the 146 panel drugs, with
      the RAW Spearman score (as in Round 1) and with the TEMPLATE-ADJUSTED score (each candidate's mean vote vector
      minus the line's all-drug mean vote vector, so that a "generic" prediction scores about zero)?
      A third variant also STANDARDISES each candidate's score by how that candidate scores against the other drugs'
      predictions in the same line ("adjusted_standardised": (score - mean)/SD over the other 145 candidates).
  (2) hubness: how often does each candidate land in the top 14 for the held-out generations of OTHER drugs
      (all three variants)? A drug that is "everyone's best match" is a hub.
  (3) for the two class-A pairs of Round 2 (8505C x Dabrafenib, 8505C x NU7441) and one bridging combination
      (CAL-62 x Dabrafenib): the rank when each repeat is held out, genes called, and the shuffled-z luck rate
      (how often the true drug reaches the top 14 when the measured response is replaced by a random gene order);
  (4) presence and mean vote of the 10 MPAS genes for 8505C x Dabrafenib (a property of the model output only).

Belongs to notes/EXPLORATORY_PROTOCOL_thyroid_round2.md (written before the lock). Run from anywhere:
    python3 -I scripts/EXPLORATORY_thyroid_round2_prelock.py
"""
import argparse, ast, hashlib, json, platform, time
from pathlib import Path
import numpy as np, pandas as pd, scipy
from scipy.stats import rankdata, skew

REPO = Path(__file__).resolve().parents[1]
RAW = ["results/tierA_runpod/cellgemma_raw_outputs.csv", "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"]
TOP = 14                                         # success = rank <= 14 (top 10% of 146)
LINES = ["8505C", "CAL-62", "B-CPAP"]
PAIRS = [("8505C", "Dabrafenib", "A1 (class A, primary pair)"),
         ("8505C", "NU7441", "A3 (class A, primary pair; KU-57788 is a literature name for NU7441)"),
         ("CAL-62", "Dabrafenib", "bridging control only (panel drug regenerated to check run-to-run drift)")]
MPAS = ["PHLDA1", "SPRY2", "SPRY4", "DUSP4", "DUSP6", "CCND1", "EPHA2", "EPHA4", "ETV4", "ETV5"]  # Wagle 2018, Methods
SEED = 20261222
N_SHUFFLE = 6000
KEEP_FRAC = 0.60


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frozen_parse():
    """Load the frozen `parse` from scripts/score_cellgemma_outputs.py WITHOUT running the rest of that file."""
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
    n[n == 0] = np.inf                           # constant row (no calls) -> correlation 0
    return (Rk / n).astype(np.float32)


def build_line(R, parsed, idx, V, line):
    sub = R[R.cell_line == line]
    drugs = sorted(sub.drug_name.unique())
    di = {d: i for i, d in enumerate(drugs)}
    G = np.zeros((len(drugs), 3, V), np.float32)
    for i in sub.index:
        up, dn = parsed[i]
        d, k = di[R.at[i, "drug_name"]], int(R.at[i, "k"])
        for g in up:
            G[d, k, idx[g]] = 1.0
        for g in dn:
            G[d, k, idx[g]] = -1.0
    return drugs, di, G


def ref_stats(Cmat):
    """Per-candidate mean and SD of its Spearman similarity to the OTHER candidates' vote vectors (a model-only
    reference set of 'typical responses'); rows of Cmat are candidates."""
    Rz = rowz(Cmat)
    Sc = Rz @ Rz.T
    D = Sc.shape[0]
    off = ~np.eye(D, dtype=bool)
    mu = np.array([Sc[i][off[i]].mean() for i in range(D)])
    sd = np.array([Sc[i][off[i]].std() for i in range(D)])
    sd[sd == 0] = np.inf
    return mu, sd


VARIANTS = ("raw", "adjusted", "adjusted_standardised")


def self_retrieval(G, drugs):
    """Hold out one generation per drug; candidates = mean of the other two generations of every drug (same line)."""
    D = G.shape[0]
    res = {}
    for var in VARIANTS:
        diag_ranks = np.zeros((3, D), int)
        hub = np.zeros(D)
        for r in range(3):
            real = G[:, r, :]
            cand = (G.sum(axis=1) - real) / 2.0
            if var != "raw":
                cand = cand - cand.mean(axis=0, keepdims=True)
            S = rowz(real) @ rowz(cand).T                         # (pseudo-response j, candidate i)
            if var == "adjusted_standardised":
                mu, sd = ref_stats(cand)
                S = (S - mu[None, :]) / sd[None, :]
            RK = rankdata(-S, axis=1, method="max")                # pessimistic rank of candidate i for response j
            diag_ranks[r] = np.diag(RK).astype(int)
            hit = RK <= TOP
            np.fill_diagonal(hit, False)                           # leave out the true drug itself
            hub += hit.sum(axis=0)
        order = np.argsort(-hub)
        res[var] = dict(
            top14_rate=round(float((diag_ranks <= TOP).mean()), 4),
            median_rank=float(np.median(diag_ranks)),
            diag_ranks=diag_ranks,
            hub=dict(mean_top14_appearances=round(float(hub.mean()), 1), max=int(hub.max()),
                     p99=round(float(np.percentile(hub, 99)), 1), skewness=round(float(skew(hub)), 2),
                     top3=[(drugs[i], int(hub[i])) for i in order[:3]]))
    return res


def shuffle_null(G, di_true, vocab_n, rng, var):
    """Share of random-gene-order 'measured responses' for which the true drug reaches rank <= 14 (pessimistic ties)."""
    P = G.mean(axis=1)                                             # (D, V) 3-repeat mean votes
    if var != "raw":
        P = P - P.mean(axis=0, keepdims=True)
    U = np.sort(rng.choice(vocab_n, size=int(round(KEEP_FRAC * vocab_n)), replace=False))
    Rz = rowz(P[:, U])                                             # (D, |U|)
    if var == "adjusted_standardised":
        mu, sd = ref_stats(P[:, U])
    n = len(U)
    c = np.arange(n, dtype=np.float32) - (n - 1) / 2.0
    c /= np.linalg.norm(c)
    hits = tot = 0
    chunk = 500
    for _ in range(N_SHUFFLE // chunk):
        Zc = rng.permuted(np.tile(c, (chunk, 1)), axis=1)
        S = Zc @ Rz.T                                              # (chunk, D)
        if var == "adjusted_standardised":
            S = (S - mu[None, :]) / sd[None, :]
        own = S[:, di_true]
        rk = (S >= own[:, None]).sum(axis=1)
        hits += int((rk <= TOP).sum()); tot += chunk
    return round(hits / tot, 4), n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/EXPLORATORY_thyroid_round2/prelock_feasibility.json")
    a = ap.parse_args()
    t0 = time.time()
    parse = frozen_parse()
    panel = pd.read_csv(REPO / "drug_panel.csv").drop_duplicates("drug_name")
    cols = ["cell_line", "drug_name", "conc_uM", "rep", "raw_text"]
    R = pd.concat([pd.read_csv(REPO / p, usecols=cols) for p in RAW], ignore_index=True)
    assert R.conc_uM.nunique() == 1 and float(R.conc_uM.iloc[0]) == 5.0
    R = R[R.drug_name.isin(set(panel.drug_name))].reset_index(drop=True)         # drops the DMSO control rows
    R["k"] = R.groupby(["cell_line", "drug_name"]).cumcount()
    assert R.groupby(["cell_line", "drug_name"]).size().eq(3).all()
    parsed = [parse(t) for t in R.raw_text]
    vocab = sorted({g for up, dn in parsed for g in up + dn})
    idx = {g: i for i, g in enumerate(vocab)}
    V = len(vocab)
    rng = np.random.default_rng(SEED)

    per_line, pairs_out = {}, {}
    for line in LINES:
        drugs, di, G = build_line(R, parsed, idx, V, line)
        sr = self_retrieval(G, drugs)
        per_line[line] = dict(n_drugs=len(drugs),
                              **{f"{k}": {kk: vv for kk, vv in v.items() if kk != "diag_ranks"} for k, v in sr.items()})
        for (l, d, why) in PAIRS:
            if l != line:
                continue
            i = di[d]
            entry = dict(role=why,
                         genes_called_at_least_once_in_3_repeats=int((np.abs(G[i]).sum(axis=0) > 0).sum()),
                         genes_with_nonzero_3_repeat_mean=int((np.abs(G[i].mean(axis=0)) > 1e-9).sum()))
            for name in VARIANTS:
                entry[f"rank_when_each_repeat_is_held_out_{name}"] = [int(x) for x in sr[name]["diag_ranks"][:, i]]
                rate, nU = shuffle_null(G, i, V, rng, var=name)
                entry[f"shuffled_z_luck_rate_top14_{name}"] = rate
            entry["shuffled_z_gene_set_size"] = nU
            if (l, d) == ("8505C", "Dabrafenib"):
                entry["mpas_genes"] = {g: dict(in_vocabulary=g in idx,
                                               repeats_calling_it=int((np.abs(G[i, :, idx[g]]) > 0).sum()) if g in idx else 0,
                                               mean_vote_over_3_repeats=round(float(G[i, :, idx[g]].mean()), 3) if g in idx else None)
                                       for g in MPAS}
            pairs_out[f"{l} x {d}"] = entry

    out = dict(
        what="ROUND 2 PRE-LOCK feasibility, CellGemma side only; no measured expression data used",
        generated=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()) + " UTC",
        inputs=dict(rows_used_without_DMSO=len(R), vocabulary_genes_called_at_least_once=V, generations_per_pair=3, conc_uM=5.0,
                    sha256={p: sha256(REPO / p) for p in RAW + ["drug_panel.csv"]}),
        rule=dict(retrieval="hold out one generation per drug as pseudo-response; candidates = mean of the other two generations "
                            "of every drug in the same line; Spearman over the whole called-gene vocabulary; rank = number of candidates "
                            "scoring at least as high (ties against the true drug); success = rank <= 14 of 146; chance 0.0959",
                  adjusted="candidate vote vector minus the line's mean over all 146 candidate vote vectors (per gene) before ranking",
                  adjusted_standardised="adjusted score, then (score - mean)/SD where mean and SD are that candidate's Spearman similarity to the OTHER 145 candidates' adjusted vote vectors in the same line",
                  hubness="for each candidate: in how many of the other drugs' held-out generations (146 drugs x 3 repeats, minus itself) "
                          "it lands in the top 14; with no hubness every candidate would sit near the mean",
                  shuffle=f"{N_SHUFFLE} random gene orders of a stand-in response over a random {int(KEEP_FRAC*100)}% of the vocabulary; "
                          "seed 20261222; rank of the true drug's 3-repeat mean vector"),
        per_line=per_line, pairs=pairs_out,
        environment=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__,
                         seconds=round(time.time() - t0, 1)))
    outp = REPO / a.out
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text(json.dumps(out, indent=2))
    print("PER LINE (chance top-14 = %.4f)" % (TOP / 146))
    for l, v in per_line.items():
        for name in VARIANTS:
            x = v[name]
            print(f"  {l:7s} {name:21s} self-retrieval top14={x['top14_rate']:.3f} median rank={x['median_rank']:5.1f} | hubness mean={x['hub']['mean_top14_appearances']} "
                  f"max={x['hub']['max']} p99={x['hub']['p99']} skew={x['hub']['skewness']} top3={x['hub']['top3']}")
    print("\nPAIRS")
    for k, v in pairs_out.items():
        print(f"  {k} [{v['role']}]")
        print(f"     genes called>=1 repeat {v['genes_called_at_least_once_in_3_repeats']}, nonzero in 3-repeat mean {v['genes_with_nonzero_3_repeat_mean']}")
        for name in VARIANTS:
            print(f"     {name:22s} ranks when each repeat held out {v[f'rank_when_each_repeat_is_held_out_{name}']}  shuffled-z luck rate {v[f'shuffled_z_luck_rate_top14_{name}']}")
        if "mpas_genes" in v:
            print("     MPAS:", {g: (m['repeats_calling_it'], m['mean_vote_over_3_repeats']) for g, m in v["mpas_genes"].items()})
    print("\nwrote", outp, "in", out["environment"]["seconds"], "s")


if __name__ == "__main__":
    main()
