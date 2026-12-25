"""Round 3 baseline and historical input checks. No treatment files or model calls."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import zipfile
from collections import defaultdict

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import EXPLORATORY_thyroid_round3 as lock
from EXPLORATORY_thyroid_round3_stats import require

DELTA_SHA = "a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407"
CONTROL_SHA = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
UNIVERSE_SHA = "78c8ea7421ed1c3bb8a3cce5529205477792c34be001dc87250f504cf1205c92"
DEPMAP_SHA = "d85180e2826b3f88683cf4d665ca243753ec2285c4d6fcfbfe3949f56877a987"
ARCHIVE = "data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv"
TPC = (
    ("GSM10024758", "SAMN62929560", "SRX35108270", "SRR40517085"),
    ("GSM10024759", "SAMN62929559", "SRX35108271", "SRR40517084"),
    ("GSM10024760", "SAMN62929558", "SRX35108272", "SRR40517083"),
)


def checked(path, digest):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == digest, f"File differs: {path.name}")
    return raw


def universe(delta_path, control_path=None):
    """The decoder object covers 19,720 symbols. Also check the large control asset when available."""
    d = lock.decode(checked(delta_path, DELTA_SHA))
    names = [k.upper() for k in d]
    require(len(set(names)) == len(names) == 19720, "Duplicate or missing genes")
    digest = lock.sha(("\n".join(sorted(names)) + "\n").encode())
    require(digest == UNIVERSE_SHA, "Unexpected gene universe")
    if control_path is not None:
        g = lock.decode(checked(control_path, CONTROL_SHA))["tahoe"]["genes"]
        require(sorted(x.upper() for x in g) == sorted(names), "Control gene set differs")
    delta = np.asarray(list(d.values()), dtype=np.float64)
    require(np.isfinite(delta).all(), "Invalid global delta")
    return names, delta


def build_lists(names, delta, linear_tpm):
    x = np.asarray(linear_tpm, dtype=np.float64)
    require(x.shape == delta.shape == (len(names),) and len(set(names)) == len(names), "Gene axis mismatch")
    require(np.isfinite(x).all() and (x >= 0).all() and 0 < x.sum() < np.inf, "Invalid linear TPM")
    src = np.log1p(x / x.sum() * 1543.0)
    mean = np.maximum(0, src + delta)
    def top(v):
        require(np.isfinite(v).all() and (v > 0).sum() >= 1000, "Fewer than 1000 positive genes")
        order = np.lexsort((np.asarray(names, dtype=object), -v))
        return [names[i] for i in order[:1000]]
    return {"source": top(src), "mean_global": top(mean)}


def archived():
    with zipfile.ZipFile(ROOT / "run_bundle.zip") as z:
        profiles = [lock.decode(z.read(r["member"])) for r in lock.rows("references.tsv")]
    require(len(profiles) == 13, "Missing historical profiles")
    return {p["cell_line"]: p for p in profiles}


def replay(names, delta, expression):
    """Rebuild from linear TPM using the precise archived feature names, without re-annotating DepMap."""
    import pandas as pd
    frame = pd.read_csv(io.BytesIO(checked(expression, DEPMAP_SHA))).set_index("ModelID")
    require(frame.index.is_unique and len(set(names) & set(frame.columns)) == 18937, "DepMap coverage changed")
    x = frame.reindex(columns=names, fill_value=0)
    for line, p in archived().items():
        values = x.loc[p["model_id"]].to_numpy(dtype=np.float64)
        built = build_lists(names, delta, np.exp2(values) - 1)
        for k, genes in built.items():
            require(genes == p[k], f"{line} {k} differs")
    return {"universe": len(names), "in_depmap": 18937, "profiles": 13, "ordered_lists_matched": 26}


def exact_tpc_columns(header):
    # Secondary code suggests TPC1R1 through TPC1R3. Never match sample10 by position.
    cleaned = [re.sub("[^A-Z0-9]", "", h.upper()) for h in header]
    out = []
    for i, ids in enumerate(TPC, 1):
        accepted = set(ids) | {f"TPC1{s}{i}" for s in ("", "R", "REP", "BIOREP", "CELLSBIOREP")}
        hits = [name for name, check in zip(header, cleaned) if check in accepted]
        require(len(hits) == 1, f"Unknown or duplicated TPC-1 replicate {i}")
        out.append(hits[0])
    return out


def linear_means(records, names, hg, kind, columns, review_genes=()):
    """Map IDs and sum duplicate mapped TPM within each sample, then average linear TPM equally."""
    require(kind in {"ensembl", "symbol", "entrez"} and columns > 0, "Missing identifier or sample definition")
    output = np.zeros((len(names), columns), dtype=np.float64)
    # Some frozen decoder labels predate HGNC renaming. Do not count a gene twice.
    lookup = defaultdict(list)
    for i, name in enumerate(names):
        symbol = hg.map_symbol(name)
        if symbol:
            lookup[symbol].append(i)
    review = defaultdict(list)
    totals = np.zeros(columns, dtype=np.float64)
    n_rows = 0
    counts = defaultdict(int)
    for gene, fields in records:
        require(gene and len(fields) == columns, "Empty ID or missing sample")
        values = np.asarray(fields, dtype=np.float64)
        require(np.isfinite(values).all() and (values >= 0).all(), "Invalid TPM in sample")
        totals += values
        n_rows += 1
        if kind == "ensembl":
            # Remove only numeric version suffixes, leaving PAR and nonstandard IDs separate.
            symbol = hg.ensembl.get(re.sub(r"\.[0-9]+$", "", gene))
        elif kind == "entrez":
            symbol = hg.entrez.get(gene)
        else:
            symbol = hg.map_symbol(gene)
        if not symbol:
            counts["unmapped"] += 1
            continue
        if symbol in review_genes:
            review[symbol].append(values)
        hits = lookup.get(symbol, [])
        if not hits:
            counts["outside_decoder"] += 1
            continue
        if len(hits) > 1:
            hits = [i for i in hits if names[i] == symbol.upper()]
            require(len(hits) == 1, "Ambiguous mapping into decoder")
        output[hits[0]] += values
        counts["mapped"] += 1
    require(np.isfinite(totals).all() and (totals > 0).all(), "Bad or empty TPM column")
    require((output.sum(axis=0) > 0).all(), "Empty mapped column")
    qc = dict(rows=n_rows, row_counts=dict(counts), sums=totals.tolist(),
              in_universe=output.sum(axis=0).tolist(), positive_genes=(output > 0).sum(axis=0).tolist())
    if review_genes:
        require(columns > 1, "Multiple samples required for review SD")
        qc["review_genes"] = {}
        for gene in review_genes:
            rows = review[gene]
            summary = dict(mapped_rows=len(rows))
            # Preserve the distinction between an unmapped gene and a measured zero.
            if rows:
                v = np.sum(rows, axis=0)
                summary.update(mean_tpm=float(v.mean()), sample_sd=float(v.std(ddof=1)))
            qc["review_genes"][gene] = summary
    if columns > 1:
        z = np.log1p(output)
        require((z.std(axis=0) > 0).all(), "Constant sample")
        qc["log1p_correlations"] = np.corrcoef(z.T).tolist()
        qc["identical_pairs"] = [[a, b] for a in range(columns) for b in range(a)
                                 if np.array_equal(output[:, a], output[:, b])]
    return output.mean(axis=1), qc


def inspect_tpc(path, names, delta):
    """Read only the named untreated candidate matrix. Return QC and hashes, never a qualified baseline."""
    from EXPLORATORY_thyroid_reality_check import Hgnc
    require(path.name == "GSE346114_RSEM_gene_TPM.csv.gz", "Only the GSE346114 baseline file is accepted")
    require(path.stat().st_size <= 12 * 1024**2, "Unexpected GSE346114 file size")
    source = path.read_bytes()
    with gzip.GzipFile(fileobj=io.BytesIO(source)) as stream:
        raw = stream.read(64 * 1024**2 + 1)
    require(len(raw) <= 64 * 1024**2, "Unexpected decompressed size")
    table = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    headers = next(table)
    require(len(headers) == len(set(headers)) >= 13 and "gene_id" in headers, "GSE346114 headers")
    labels = exact_tpc_columns(headers)
    pos = [headers.index(h) for h in labels]
    def selected():
        for row in table:
            require(len(row) == len(headers), "Ragged baseline row")
            yield row[headers.index("gene_id")].strip(), [row[i] for i in pos]
    mean, qc = linear_means(selected(), names, Hgnc(), "ensembl", 3,
                            review_genes=("GPNMB", "TIMP3", "ADAM10", "BCL2L1", "PVR"))
    built = build_lists(names, delta, mean)
    return dict(status="REVIEW ONLY", matrix_sha256=lock.sha(source), columns=labels, qc=qc,
                gene_list_hashes={k:lock.sha(("\n".join(v)+"\n").encode()) for k,v in built.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--delta", required=True, type=Path)
    p.add_argument("--controls", type=Path)
    p.add_argument("--expression", type=Path)
    p.add_argument("--tpc", type=Path)
    args = p.parse_args()
    lock.lock_digest()
    names, delta = universe(args.delta, args.controls)
    check = {"archived": replay(names, delta, args.expression) if args.expression else None,
             "tpc": inspect_tpc(args.tpc, names, delta) if args.tpc else None,
             "controls_file_compared": args.controls is not None}
    print(json.dumps(check, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
