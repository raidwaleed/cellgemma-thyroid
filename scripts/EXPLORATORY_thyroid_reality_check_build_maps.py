#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check: build the two small mapping tables (ANNOTATION ONLY; no expression data).

  1) data/EXPLORATORY_thyroid_reality_check/hgnc_symbol_map.tsv
        symbol, prev_symbols (pipe-separated), entrez_id, ensembl_gene_id   (HGNC "Approved" genes only)
  2) data/EXPLORATORY_thyroid_reality_check/gpl23159_probe_to_symbol.tsv
        Clariom S transcript-cluster ID -> one HGNC approved symbol
        Rule: for each cluster take every "RefSeq" entry of its assignment text, read the LAST parenthesised token of the
        entry's description (e.g. "... dual specificity phosphatase 6 (DUSP6), transcript variant 1, mRNA." -> DUSP6), map
        it to an approved symbol (approved first, else a unique HGNC previous symbol), and keep the cluster only if all its
        RefSeq entries agree on exactly one symbol. Clusters with none or with several different symbols are dropped.
  3) data/EXPLORATORY_thyroid_reality_check/MAPS_SOURCE.txt  (inputs' sha256, counts, date)

Inputs (not committed): the HGNC complete-set TSV, and the GPL23159 platform table as a SOFT text file WITHOUT sample
sections (GEO page acc.cgi?acc=GPL23159&targ=self&form=text&view=full).
Run: python3 -I scripts/EXPLORATORY_thyroid_reality_check_build_maps.py --hgnc FILE --gpl FILE
"""
import argparse, hashlib, re, time
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "EXPLORATORY_thyroid_reality_check"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_hgnc(path):
    H = pd.read_csv(path, sep="\t", dtype=str, usecols=["symbol", "prev_symbol", "entrez_id", "ensembl_gene_id", "status"])
    H = H[H.status == "Approved"].copy()
    H["prev_symbols"] = H["prev_symbol"].fillna("")
    out = H[["symbol", "prev_symbols", "entrez_id", "ensembl_gene_id"]].fillna("").sort_values("symbol")
    return out.reset_index(drop=True)


class Mapper:
    """approved (case-insensitive) first, else a UNIQUE previous symbol, else None. Aliases are never used."""
    def __init__(self, hg):
        self.approved = {}
        for s in hg.symbol:
            self.approved.setdefault(s.upper(), set()).add(s)
        self.prev = {}
        for s, pv in zip(hg.symbol, hg.prev_symbols):
            for p in pv.split("|"):
                if p:
                    self.prev.setdefault(p.upper(), set()).add(s)
        self.collisions = sum(len(v) > 1 for v in self.approved.values())

    def __call__(self, token):
        t = str(token).strip().upper()
        a = self.approved.get(t)
        if a is not None:
            return next(iter(a)) if len(a) == 1 else None
        p = self.prev.get(t)
        if p is not None and len(p) == 1:
            return next(iter(p))
        return None


def refseq_symbols(assignment):
    syms = set()
    for entry in str(assignment).split(" /// "):
        f = entry.split(" // ")
        if len(f) >= 3 and f[1].strip() == "RefSeq":
            m = re.findall(r"\(([^()]+)\)", f[2])
            if m:
                syms.add(m[-1].strip())
    return syms


def build_gpl(path, mapper):
    cols, inside, rows = None, False, []
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("^SAMPLE"):
            raise SystemExit("input contains sample sections: refuse (annotation only)")
        if line.startswith("!platform_table_begin"):
            inside = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if inside:
            t = line.rstrip("\n").split("\t")
            if cols is None:
                cols = t
            else:
                rows.append(t)
    stats = dict(clusters=len(rows), no_refseq=0, unmapped_only=0, ambiguous=0, kept=0)
    keep = []
    for r in rows:
        syms = refseq_symbols(r[-1])
        if not syms:
            stats["no_refseq"] += 1
            continue
        mapped = {mapper(s) for s in syms}
        if None in mapped:
            mapped.discard(None)
            if not mapped:
                stats["unmapped_only"] += 1
                continue
        if len(mapped) != 1:
            stats["ambiguous"] += 1
            continue
        keep.append((r[0], next(iter(mapped))))
        stats["kept"] += 1
    df = pd.DataFrame(keep, columns=["cluster_id", "symbol"])
    return df, stats, cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hgnc", required=True)
    ap.add_argument("--gpl", required=True)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    hg = build_hgnc(a.hgnc)
    hg.to_csv(OUT / "hgnc_symbol_map.tsv", sep="\t", index=False)
    mapper = Mapper(hg)
    gpl, st, cols = build_gpl(a.gpl, mapper)
    gpl.to_csv(OUT / "gpl23159_probe_to_symbol.tsv", sep="\t", index=False)
    lines = [
        "Sources and counts for the two mapping tables (annotation only; no expression data). Built "
        + time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()) + " by scripts/EXPLORATORY_thyroid_reality_check_build_maps.py",
        "HGNC complete set: sha256 %s ; approved symbols kept: %d ; upper-case collisions among approved symbols: %d" % (sha256(a.hgnc), len(hg), mapper.collisions),
        "GPL23159 platform table (GEO, platform section only): sha256 %s ; columns %s" % (sha256(a.gpl), cols),
        "GPL23159 clusters: %(clusters)d ; no RefSeq entry: %(no_refseq)d ; RefSeq symbol(s) not in HGNC: %(unmapped_only)d ; "
        "several different approved symbols: %(ambiguous)d ; kept with exactly one symbol: %(kept)d" % st,
        "Distinct approved symbols reachable from the array: %d" % gpl.symbol.nunique(),
        "Output sha256: hgnc_symbol_map.tsv %s ; gpl23159_probe_to_symbol.tsv %s" % (sha256(OUT / "hgnc_symbol_map.tsv"), sha256(OUT / "gpl23159_probe_to_symbol.tsv")),
    ]
    (OUT / "MAPS_SOURCE.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
