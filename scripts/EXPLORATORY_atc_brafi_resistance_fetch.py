#!/usr/bin/env python3
"""EXPLORATORY - BRAF/MEK-inhibitor resistance in thyroid-cancer cell lines: download the public GEO files named in
notes/PREREG_ATC_BRAFI_RESISTANCE.md into data/atc_brafi_resistance/<series>/ and verify their sha256.

Files already present with a matching hash are not downloaded again. A file whose hash differs is reported (not silently kept).
Hashes below were recorded at preparation (the three GSE178267 files are byte-identical to the copies already used by the
patient-expression track).  The reviewer re-checks them at freeze.

Run:  python3 -I scripts/EXPLORATORY_atc_brafi_resistance_fetch.py [--verify-only] [--root data/atc_brafi_resistance]
"""
import argparse
import hashlib
import os
import sys
import urllib.request

B = "https://ftp.ncbi.nlm.nih.gov/geo/series"
FILES = [
    # (relative path, url, sha256)
    ("GSE178267/GSE178267_expression.8505C.xls.gz", B + "/GSE178nnn/GSE178267/suppl/GSE178267_expression.8505C.xls.gz",
     "b301e639a9978b7f76da23816304ca086d3129c34d0951fb96c6a49511ef6728"),
    ("GSE178267/GSE178267_expression.WRO.xls.gz", B + "/GSE178nnn/GSE178267/suppl/GSE178267_expression.WRO.xls.gz",
     "a1fba5c6fa83daf589d4cc72248a13bfddf7fcaf2e883e7525858cd513757137"),
    ("GSE178267/GSE178267_series_matrix.txt.gz", B + "/GSE178nnn/GSE178267/matrix/GSE178267_series_matrix.txt.gz",
     "91f08efb4316b2f1bc820a0aec2fc2925de7f7cd094e346616f92cf63dc58f9c"),
    ("GSE327924/GSE327924_RSEM.tsv.gz", B + "/GSE327nnn/GSE327924/suppl/GSE327924_RSEM.tsv.gz",
     "31f5bc4242156ea6320aa5de831a841ab052639300e3a1f454de88cbb976ca15"),
    ("GSE327924/GSE327924_series_matrix.txt.gz", B + "/GSE327nnn/GSE327924/matrix/GSE327924_series_matrix.txt.gz",
     "1f0bc35fa7bf19dff69e418d1eb9f9e801afd9b2e5c6927e29b9898af8d7dab3"),
    ("GSE286108/GSE286108_Gene_count_C.csv.gz", B + "/GSE286nnn/GSE286108/suppl/GSE286108_Gene_count_C.csv.gz",
     "8ffece2e9f56fe96adfc12b2e11b94d4a1ba03529cc560bd7b489bf6bf87a8ac"),
    ("GSE286108/GSE286108_Gene_count_DT.csv.gz", B + "/GSE286nnn/GSE286108/suppl/GSE286108_Gene_count_DT.csv.gz",
     "52f355844a58cbb13b4ac286866a780c1af3dc559f763b324909d2b97f200a72"),
    ("GSE286108/GSE286108_series_matrix.txt.gz", B + "/GSE286nnn/GSE286108/matrix/GSE286108_series_matrix.txt.gz",
     "4e1c7ea4937159e87f4cff0074691d01707673d33395d102ed53578dc339d095"),
]
# The authors' own differential-expression files (GSE286108_DESeq2_*.csv.gz) are deliberately NOT fetched: the analysis recomputes
# everything from counts / FPKM, and their results are not to be looked at before the design is frozen.


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="data/atc_brafi_resistance")
    ap.add_argument("--verify-only", action="store_true")
    a = ap.parse_args()
    bad = 0
    for rel, url, want in FILES:
        path = os.path.join(a.root, rel)
        if os.path.exists(path) and sha(path) == want:
            print("OK     ", rel)
            continue
        if a.verify_only:
            print("MISSING/DIFFERENT", rel)
            bad += 1
            continue
        os.makedirs(os.path.dirname(path), exist_ok=True)
        print("fetch  ", url, flush=True)
        urllib.request.urlretrieve(url, path)
        got = sha(path)
        print("       sha256", "OK" if got == want else "DIFFERENT (%s)" % got)
        bad += got != want
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
