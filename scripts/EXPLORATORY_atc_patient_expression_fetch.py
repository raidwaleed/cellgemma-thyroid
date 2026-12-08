#!/usr/bin/env python3
"""EXPLORATORY - ATC patient-expression validation layer: download the public, open-access, de-identified GEO / HPA files named in
notes/PREREG_ATC_PATIENT_EXPRESSION.md into data/patient_expression/<dir>/ and verify their sha256 (the values recorded at preparation).
Files already present with a matching hash are not downloaded again.  Run:  python3 -I scripts/EXPLORATORY_atc_patient_expression_fetch.py [--verify-only]
The GPL570 platform table is a live-generated GEO text view; if its hash differs, the run is not byte-identical (the mapping may still be equivalent)."""
import argparse, hashlib, os, sys, urllib.request

FILES = [
    ("GSE126698/GSE126698_DE_Thyroid_totalRNA_ATC_others_all.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126698/suppl/GSE126698_DE_Thyroid_totalRNA_ATC_others_all.csv.gz",
     "84b85227227de286eb5098ebf2b8d4d2e96489ba0cfc66b6ada0d491c505081f"),
    ("GSE126698/GSE126698_DE_Thyroid_totalRNA_all.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126698/suppl/GSE126698_DE_Thyroid_totalRNA_all.csv.gz",
     "1702841ec76d62b17bb579d215f555099885b3313244c9d8472cd9574203cc24"),
    ("GSE126698/GSE126698_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126698/matrix/GSE126698_series_matrix.txt.gz",
     "d33247697af180f079de5226147257f777d1b10b0c9dd02173359bb52f3c8a75"),
    ("GSE178267/GSE178267_expression.8505C.xls.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178267/suppl/GSE178267_expression.8505C.xls.gz",
     "b301e639a9978b7f76da23816304ca086d3129c34d0951fb96c6a49511ef6728"),
    ("GSE178267/GSE178267_expression.WRO.xls.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178267/suppl/GSE178267_expression.WRO.xls.gz",
     "a1fba5c6fa83daf589d4cc72248a13bfddf7fcaf2e883e7525858cd513757137"),
    ("GSE178267/GSE178267_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178267/matrix/GSE178267_series_matrix.txt.gz",
     "91f08efb4316b2f1bc820a0aec2fc2925de7f7cd094e346616f92cf63dc58f9c"),
    ("GSE193581/GSE193581_ATC_cell_line_bulk_count.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193581/suppl/GSE193581_ATC_cell_line_bulk_count.txt.gz",
     "9a4c7b458e92592db20667edc5168c05b28c525fbdd925257675115ed76180c6"),
    ("GSE193581/GSE193581_RAW.tar",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193581/suppl/GSE193581_RAW.tar",
     "0e401bf15bad060fac9f645e1c22a2279bcd59b35879c47dcf48e4a7781f4311"),
    ("GSE193581/GSE193581_celltype_annotation.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193581/suppl/GSE193581_celltype_annotation.txt.gz",
     "3e8545b07386e0339ef3694ea2617b5d0c054ca61f8e1c8ae7bf5ce721a849b0"),
    ("GSE193581/GSE193581_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193581/matrix/GSE193581_series_matrix.txt.gz",
     "0f9c3c2a25a262293d8ebff751ee34db4ba0133014f95e76cbd5ea4baea0188b"),
    ("GSE232237/GSE232237_RAW.tar",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232237/suppl/GSE232237_RAW.tar",
     "ea883b6435bd4df77d19fcd4bd0fc41cf4970d5748367a1e01663ec29bc03671"),
    ("GSE232237/GSE232237_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232237/matrix/GSE232237_series_matrix.txt.gz",
     "b46d80b1d0075cf55b41b0cc5e84304aff49d1b7ffbb6807b379691eea82cb52"),
    ("GSE33630/GSE33630_clinical-annotation.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33630/suppl/GSE33630_clinical-annotation.txt.gz",
     "02f6f32853fbe81e1e80b18a275fa1e4661658539516b9237fd02387eed659d8"),
    ("GSE33630/GSE33630_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33630/matrix/GSE33630_series_matrix.txt.gz",
     "5934e01a1c2a600d8ce7f318c6d75954161b7d58ad37777314408968787c3537"),
    ("GSE53072/GSE53072_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53072/matrix/GSE53072_series_matrix.txt.gz",
     "11453ff054d4b75813912cd25209ab7b33c314c057153d7e9d9cf52be89c14b6"),
    ("GSE65144/GSE65144_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65144/matrix/GSE65144_series_matrix.txt.gz",
     "9c81963b5e006a9699976184527b8eb159c031c601a12801cdcd601065937d8d"),
    ("GSE76039/GSE76039_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76039/matrix/GSE76039_series_matrix.txt.gz",
     "b5c5d68fd23e1f4f9b637a4261551cf4f74cd9918a6e6e66cc6b688fd39a4af0"),
    ("gpl570/GPL570.soft.txt",
     "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=full",
     "4bd2256fae7fe004b609b700612c631a7353b3d8a3ec84c7b5ca6714e71e5f72"),
    ("hpa_v25/rna_tissue_consensus.tsv.zip",
     "https://v25.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
     "b001903da23f802c8dfbd1b6b3a8c20b831fedd4932f4bb721b06622d83ae60b"),
]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="data/patient_expression")
    ap.add_argument("--verify-only", action="store_true")
    a = ap.parse_args()
    bad = 0
    for rel, url, want in FILES:
        path = os.path.join(a.root, rel)
        if os.path.exists(path) and sha(path) == want:
            print("OK     ", rel); continue
        if a.verify_only:
            print("MISSING/DIFFERENT", rel); bad += 1; continue
        os.makedirs(os.path.dirname(path), exist_ok=True)
        print("fetch  ", url, flush=True)
        urllib.request.urlretrieve(url, path)
        got = sha(path)
        print("       sha256", "OK" if got == want else "DIFFERENT (%s)" % got)
        bad += got != want
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
