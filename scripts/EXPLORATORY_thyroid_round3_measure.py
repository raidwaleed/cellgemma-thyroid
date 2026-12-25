"""In-memory Round 3 measurement QC and rank calculations. No fetch, data-file or score entry point.

Only for synthetic checks until qualification and committed model-only capture.
A separate study reader must attest sample identities, original headers, units
and provenance. This module never guesses a sample, exposure or probe map.
"""
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import EXPLORATORY_thyroid_round2 as r2
import EXPLORATORY_thyroid_round3 as lock
from EXPLORATORY_thyroid_round3_stats import require

r1 = r2.R1


def assignment(cid, samples, columns, mode, labels=None):
    """Return exact column groups in the frozen biological replicate order or None for G3."""
    selected = [s for s in samples if s["id"] == cid]
    m = len(selected)//2
    require(m >= 2 and [s["arm"] for s in selected] == ["control"]*m + ["treated"]*m,
            "Missing or disordered sample manifest")
    ids = [s["identifier"] for s in selected]
    require(len(set(ids)) == 2*m, "Invalid sample manifest")
    require(mode in {"runs", "samples", "labels"}, "Specify a source type")
    if mode == "runs":
        groups = [s["sequencing_runs"].split("|") for s in selected]
    elif mode == "labels":
        if not labels or set(labels) != set(ids):
            return None
        groups = [[labels[i]] for i in ids]
    else:
        groups = [[i] for i in ids]
    used = [j for group in groups for j in group]
    if (any(not isinstance(j, str) or not j.strip() for j in used) or
            len(set(used)) != len(used) or len(set(columns)) != len(columns) or
            set(used) != set(columns)):
        return None
    return groups


def canonical(frame, groups, scale, id_kind, hg):
    """Use an already subset, gene-indexed table. Merge split runs on integer counts only."""
    require(scale in {"counts","rpkm","array"}, "Need the prespecified scale")
    require(groups and len(groups) % 2 == 0 and all(groups), "Incomplete sample assignment")
    cols = [j for group in groups for j in group]
    require(len(set(cols)) == len(cols) == len(frame.columns) and set(cols) == set(frame.columns),
            "Column assignment differs")
    require(scale == "counts" or all(len(group) == 1 for group in groups),
            "Cannot pool normalized technical replicates")
    x = frame[cols].apply(pd.to_numeric, errors="coerce")
    missing = float(x.isna().to_numpy().mean())
    require(missing <= 0.05, "Too many missing measurements")
    x = x.fillna(0.0).astype(float)
    a = x.to_numpy()
    require(np.isfinite(a).all(), "Nonfinite measurements")
    if scale == "counts":
        require((a >= 0).all() and (a == np.round(a)).all() and (a.sum(axis=0) > 0).all(),
                "Invalid raw counts")
    merged = pd.concat([x[group].sum(axis=1) for group in groups], axis=1)
    m = len(groups)//2
    merged.columns = [f"{arm}{i+1}" for arm in "CT" for i in range(m)]
    y, branch = r1.to_log2(merged, scale)
    ids = pd.Series(frame.index, dtype="object")
    symbols, _, coverage = r2.parse_ids(ids, id_kind, hg)
    canon = r1.collapse_by_symbol(symbols, y)
    return canon, dict(technical_columns=len(cols), cultures=len(groups), scale=branch,
                       missing_fraction=missing, mapped_fraction=float(coverage), genes=len(canon))


def response(canon, vidx):
    """Evaluate G0 and G1 without receiving predictions, rank information or overlap."""
    m = len(canon.columns)//2
    require(m >= 2 and list(canon.columns) == [f"{arm}{i+1}" for arm in "CT" for i in range(m)]
            and canon.index.is_unique and np.isfinite(canon.to_numpy(float)).all(), "Invalid canonical matrix")
    genes = [g for g in canon.index if g in vidx]
    mean = canon.loc[genes].mean(axis=1).to_numpy()
    order = sorted(range(len(genes)), key=lambda i: (-mean[i], genes[i]))
    keep = sorted(genes[i] for i in order[:int(r2.KEEP_FRAC * len(genes) + 0.5)])
    qc = dict(in_vocabulary=len(genes), retained=len(keep))
    if len(keep) < r2.MIN_U:
        return "G0_FAIL", qc, None
    y = canon.loc[keep].to_numpy(float)
    ctrl, trt = list(range(m)), list(range(m,2*m))
    if any(np.ptp(y[:,j] - y[:,i]) == 0 for i,j in zip(ctrl,trt)):
        return "G1_FAIL", dict(qc, reason="constant replicate contrast"), None
    r, sb = r1.reliability(y, trt, ctrl)
    require(np.isfinite([r, sb]).all(), "Undefined reliability")
    qc.update(r_mean=r, r_SB=sb)
    if sb < r2.R_SB_MIN:
        return "G1_FAIL", qc, None
    z = r1.moderated_t(y, trt, ctrl)["z"]
    require(np.isfinite(z).all() and np.ptp(z) > 0, "Undefined moderated response")
    return "PASS", qc, ([vidx[g] for g in keep], z)


def evaluate(cid, samples, frame, mode, scale, id_kind, hg, vidx, labels=None):
    groups = assignment(cid, samples, list(frame.columns), mode, labels)
    if groups is None:
        return "G3_FAIL", dict(reason="ambiguous or missing replicate mapping"), None
    canon, source = canonical(frame, groups, scale, id_kind, hg)
    gate, qc, data = response(canon, vidx)
    return gate, dict(qc, source=source, assignment=groups), data


def spearman_ranks(predictions, z, targets):
    """Compare each requested row to 146 panel rows. Preserve exact ties by integer arithmetic.

    Doubled centred midranks are integers. The norm of the response is common to every row.
    Comparing signed squared correlations avoids a different last bit for equal correlations.
    As in Round 2, a constant prediction has zero correlation.
    """
    y = np.asarray(z, float)
    x = np.asarray(predictions, float)
    n = len(y)
    require(x.ndim == 2 and x.shape[1] == n and x.shape[0] >= 146 and y.shape == (n,)
            and 1 < n <= 100000 and np.isfinite(x).all() and np.isfinite(y).all() and np.ptp(y) > 0,
            "Invalid correlation input")
    rows = (2*rankdata(x, axis=1, method="average") - n - 1).astype(np.int64)
    target = (2*rankdata(y, method="average") - n - 1).astype(np.int64)
    norms = np.einsum("ij,ij->i", rows, rows)
    dot = rows @ target
    # Each dot product fits int64 for the bound on n. Use Python integers for cross products.
    scores = [(int(d)*abs(int(d)), max(1,int(s))) for d,s in zip(dot,norms)]
    out = {}
    for cid, idx in targets.items():
        require(0 <= idx < len(scores), "Unknown prediction")
        a, b = scores[idx]
        out[cid] = 1 + sum(u*b >= a*v for i,(u,v) in enumerate(scores[:146]) if i != idx)
    return out


def rank_matrices(cases, responses, hist, new):
    """Rows are predictions and columns are measurements. Never use new bridges as historical decoys."""
    require(set(cases) == set(responses), "Missing or unexpected measurement decision")
    drugs = hist["drugs"]
    require(len(set(drugs)) == len(drugs) == 146 and
            hist["didx"] == {d:i for i,d in enumerate(drugs)}, "Historical panel mismatch")
    by_line = defaultdict(list)
    for cid, case in cases.items():
        result, _, data = responses[cid]
        require(result in {"G3_FAIL", "G0_FAIL", "G1_FAIL", "PASS"} and
                (data is not None) == (result == "PASS"), "Inconsistent measurement decision")
        if result == "PASS":
            by_line[case["line"]].append(cid)
    matrices = {}
    for line, ids in by_line.items():
        if len(ids) < 3:
            continue
        require(line in {"TPC-1","KHM-5M","CAL-62"}, "Unexpected cell line")
        panel = hist["P"][line] if line == "CAL-62" else np.stack([new[line,d] for d in drugs])
        require(panel.shape == (146, len(hist["vidx"])), "Invalid panel shape")
        targets, extra = {}, []
        for cid in ids:
            drug = cases[cid]["drug"]
            if drug in hist["didx"]:
                targets[cid] = hist["didx"][drug]
            else:
                targets[cid] = 146 + len(extra)
                extra.append(new[line,drug])
            require(int(cases[cid]["panel_size"]) == 146 + (targets[cid] >= 146), "Panel size mismatch")
        predictions = np.vstack([panel, *extra])
        matrix = {cid:{} for cid in ids}
        for measured in ids:
            cols, z = responses[measured][2]
            require(len(cols) == len(set(cols)) == len(z) and min(cols) >= 0 and max(cols) < panel.shape[1],
                    "Invalid gene positions")
            for cid, rank in spearman_ranks(predictions[:,cols], z, targets).items():
                matrix[cid][measured] = rank
        matrices[line] = matrix
    return matrices
