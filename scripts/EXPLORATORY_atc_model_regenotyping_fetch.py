#!/usr/bin/env python3
"""EXPLORATORY ATC model re-genotyping: SPEC and data fetching, implementing notes/PREREG_ATC_MODEL_REGENOTYPING.md.

Descriptive resource. Not medical advice. Re-genotypes ATC-labelled authenticated cell-line donors that the ATC gap map left UNKNOWN,
using one additional open source (Sanger Cell Model Passports downloads). Landa et al. 2019 (MSK-IMPACT on 60 thyroid lines) is NOT
fetched: its supplementary tables sit behind bot gates and cannot be downloaded by a script (prereg section 2).

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only; no network; writes only into DIR (default: temp dir)
  --check                     network + header checks, BLINDED: reachability, file sizes, column headers, thyroid line-name lists,
                              gene-panel lists (set of symbols over ALL models). It never reads a genotype value of CDKN2A, MTAP,
                              SWI/SNF genes, MMR genes or EIF1AX (or msi_status / mutational_burden) for any thyroid line.
  --run --prereg-sha256 HEX   the real download. Refuses unless HEX equals the sha256 of notes/PREREG_ATC_MODEL_REGENOTYPING.md AND
                              appears in notes/PREREG_ATC_MODEL_REGENOTYPING.sha256.txt. Saves each file with UTC time and sha256
                              under data/atc_model_regenotyping_raw/<UTC stamp>/ (git-excluded; refuses otherwise).

Run with:  python3 -I scripts/EXPLORATORY_atc_model_regenotyping_fetch.py --check
Any edit of the SPEC after the freeze voids the freeze.
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW_ROOT = os.path.join(ROOT, "data", "atc_model_regenotyping_raw")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_MODEL_REGENOTYPING.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_MODEL_REGENOTYPING.sha256.txt")

CMP_BASE = "https://cog.sanger.ac.uk/cmp/download/"
# SPEC: files to fetch (always-latest links on https://cellmodelpassports.sanger.ac.uk/downloads, listed there on 14 Dec 2026).
# The very large per-gene WES/WGS copy-number files are NOT used (cnv_summary is the preregistered copy-number input).
FILES = [
    dict(label="model_list", name="model_list_latest.csv.gz"),
    dict(label="model_dataset_availability", name="model_dataset_availability_latest.csv.gz"),
    dict(label="cnv_summary", name="cnv_summary_latest.csv.gz"),
    dict(label="mutations_summary", name="mutations_summary_latest.csv.gz"),
    dict(label="driver_genes", name="driver_genes_latest.csv"),
]
EXPECTED_HEADERS = {
    "model_list": ["model_id", "model_name", "tissue", "cancer_type_detail", "mutation_data", "cnv_data", "msi_status"],
    "model_dataset_availability": ["dataset_id", "model_id", "name", "source", "id", "model_name"],
    "cnv_summary": ["model_name", "model_id", "symbol", "gene_id", "total_copy_number", "cn_category", "source", "data_type"],
    "mutations_summary": ["model_id", "gene_symbol", "model_name", "protein_mutation", "type", "coding", "effect", "cancer_driver",
                          "data_type"],
    "driver_genes": ["symbol"],
}
# Genes and columns that must never be read as values for thyroid lines before the freeze.
BLINDED_GENES = {"CDKN2A", "MTAP", "ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1", "MLH1", "MSH2", "MSH6", "PMS2", "EIF1AX"}
BLINDED_COLUMNS = {"msi_status", "mutational_burden", "cn_category", "total_copy_number", "protein_mutation", "effect", "type",
                   "cdna_mutation", "rna_mutation", "vaf"}
THYROID_TISSUE = "thyroid"
LANDA = dict(doi="10.1158/1078-0432.CCR-18-2953", pmid="30737244", pmc="PMC6522280",
             status="NOT FETCHED: supplementary files are behind bot gates; owner must download manually (prereg section 2)")


def now_utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(block)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def spec_sha256():
    blob = json.dumps(dict(files=FILES, headers=EXPECTED_HEADERS, genes=sorted(BLINDED_GENES), cols=sorted(BLINDED_COLUMNS)),
                      sort_keys=True).encode()
    return sha256_bytes(blob)


def norm(s):
    """Same normalisation as the gap map (build script `norm`), after dropping a trailing bracketed Cellosaurus qualifier."""
    s = re.sub(r"\s*\[[^\]]*\]\s*$", "", str(s))
    return re.sub(r"[^A-Z0-9]", "", s.upper())


# ----------------------------------------------------------------------------------------------
# network
# ----------------------------------------------------------------------------------------------
def http_get(url, rng=None, timeout=300):
    req = urllib.request.Request(url, headers={"User-Agent": "generic-research-client"})
    if rng:
        req.add_header("Range", rng)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.status, dict(r.headers), r.read()


def http_head(url, timeout=60):
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "generic-research-client"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.status, dict(r.headers)


# ----------------------------------------------------------------------------------------------
# BLINDED readers
# ----------------------------------------------------------------------------------------------
def gz_first_line(blob):
    """First line of a gzip stream from its first bytes (works on a truncated range)."""
    d = zlib.decompressobj(31)
    txt = d.decompress(blob).decode("utf-8", "replace")
    return txt.split("\n", 1)[0].strip()


def open_text(path):
    return gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, "rt", newline="")


def project(reader, cols):
    """Yield dicts holding ONLY the requested columns. Refuses blinded columns (the guard that makes --check blind)."""
    bad = set(cols) & BLINDED_COLUMNS
    if bad:
        raise ValueError(f"blinded column requested: {sorted(bad)}")
    for r in reader:
        yield {c: r.get(c, "") for c in cols}


def header_of(path):
    with open_text(path) as f:
        return next(csv.reader(f))


def thyroid_lines(model_list_path):
    """Names, tissue labels and data-availability flags only (never msi_status or mutational_burden)."""
    cols = ["model_id", "model_name", "tissue", "cancer_type_detail", "mutation_data", "cnv_data"]
    with open_text(model_list_path) as f:
        rows = [r for r in project(csv.DictReader(f), cols) if r["tissue"].strip().lower() == THYROID_TISSUE]
    return rows


def scan_names_and_panel(path, name_col, gene_col):
    """Set of model names and set of gene symbols over ALL models (a gene-panel list; no per-model, per-gene value is kept)."""
    names, genes = set(), set()
    with open_text(path) as f:
        for r in project(csv.DictReader(f), [name_col, gene_col]):
            names.add(r[name_col])
            genes.add(r[gene_col])
    return names, genes


def panel_report(genes):
    return {g: (g in genes) for g in sorted(BLINDED_GENES)}


# ----------------------------------------------------------------------------------------------
# --check
# ----------------------------------------------------------------------------------------------
def do_check():
    ok_all = True
    print(f"SPEC sha256: {spec_sha256()}")
    work = tempfile.mkdtemp(prefix="atcregeno_check_")
    paths = {}
    for fl in FILES:
        url = CMP_BASE + fl["name"]
        try:
            st, hd = http_head(url)
            size = hd.get("Content-Length") or hd.get("content-length")
            print(f"{fl['label']}: HTTP {st}, {size} bytes, {hd.get('Last-Modified', '')}")
        except Exception as e:  # noqa: BLE001
            print(f"{fl['label']}: HEAD FAILED {e}")
            ok_all = False
            continue
        # headers: first 64 KB only for compressed files; the small files are downloaded whole below
        try:
            if fl["name"].endswith(".gz"):
                _, _, blob = http_get(url, rng="bytes=0-65535")
                hdr = gz_first_line(blob).split(",")
            else:
                _, _, blob = http_get(url)
                hdr = blob.decode("utf-8", "replace").split("\n", 1)[0].strip().split(",")
        except Exception as e:  # noqa: BLE001
            print(f"  header fetch FAILED {e}")
            ok_all = False
            continue
        miss = [c for c in EXPECTED_HEADERS[fl["label"]] if c not in hdr]
        print(f"  header ({len(hdr)} columns), expected columns missing: {miss}")
        ok_all &= not miss
    # name lists and panel lists: whole files, but only the projected name and gene columns are touched
    for label, name_col, gene_col in [("mutations_summary", "model_name", "gene_symbol"), ("cnv_summary", "model_name", "symbol")]:
        fl = next(x for x in FILES if x["label"] == label)
        try:
            _, _, blob = http_get(CMP_BASE + fl["name"])
        except Exception as e:  # noqa: BLE001
            print(f"{label}: download FAILED {e}")
            ok_all = False
            continue
        p = os.path.join(work, fl["name"])
        open(p, "wb").write(blob)
        names, genes = scan_names_and_panel(p, name_col, gene_col)
        print(f"{label}: {len(blob)} bytes, {len(names)} models, {len(genes)} genes on the panel; blinded-gene panel coverage "
              f"(global list): {panel_report(genes)}")
        paths[label] = (names, genes)
    try:
        _, _, blob = http_get(CMP_BASE + "model_list_latest.csv.gz")
        p = os.path.join(work, "model_list.csv.gz")
        open(p, "wb").write(blob)
        th = thyroid_lines(p)
        print(f"model_list: {len(th)} thyroid-tissue models (names and availability flags only):")
        for r in sorted(th, key=lambda x: x["model_name"]):
            has = [n for n in ("mutations_summary", "cnv_summary") if r["model_name"] in paths.get(n, (set(),))[0]]
            print(f"  {r['model_name']} | {r['cancer_type_detail']} | mutation_data={r['mutation_data']} cnv_data={r['cnv_data']} | "
                  f"present in: {','.join(has) or '-'}")
    except Exception as e:  # noqa: BLE001
        print(f"model_list FAILED {e}")
        ok_all = False
    print("Landa 2019 (not fetched):", json.dumps(LANDA))
    print("CHECK", "OK" if ok_all else "FAILED")
    return 0 if ok_all else 1


# ----------------------------------------------------------------------------------------------
# --run
# ----------------------------------------------------------------------------------------------
def prereg_hash_ok(h, prereg=PREREG, shafile=PREREG_SHA):
    if not os.path.exists(prereg) or not os.path.exists(shafile):
        return False
    return bool(h) and sha256_file(prereg) == h and h in open(shafile).read().split()


class Recorder:
    def __init__(self, outdir):
        self.dir = outdir
        os.makedirs(outdir, exist_ok=True)
        self.manifest = os.path.join(outdir, "manifest.jsonl")

    def save(self, label, url, status, content, filename):
        with open(os.path.join(self.dir, filename), "wb") as f:
            f.write(content)
        rec = dict(file=filename, label=label, url=url, utc=now_utc(), http=status, bytes=len(content), sha256=sha256_bytes(content))
        with open(self.manifest, "a") as f:
            f.write(json.dumps(rec) + "\n")
        return rec


def do_run(h):
    if not prereg_hash_ok(h):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_MODEL_REGENOTYPING.md and appear in "
                 "notes/PREREG_ATC_MODEL_REGENOTYPING.sha256.txt")
    if subprocess.run(["git", "-C", ROOT, "check-ignore", "-q", "data/atc_model_regenotyping_raw/x"]).returncode != 0:
        sys.exit("refusing to run: data/atc_model_regenotyping_raw/ is not git-excluded")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    outdir = os.path.join(RAW_ROOT, stamp)
    rec = Recorder(outdir)
    with open(os.path.join(outdir, "RUN_INFO.json"), "w") as f:
        json.dump(dict(snapshot_utc=now_utc(), prereg_sha256=h, spec_sha256=spec_sha256(),
                       script_sha256=sha256_file(os.path.abspath(__file__)), landa=LANDA), f, indent=2)
    bad = 0
    for fl in FILES:
        url = CMP_BASE + fl["name"]
        st, _, blob = http_get(url)
        r = rec.save(fl["label"], url, st, blob, fl["name"])
        print(f"saved {r['file']} {r['bytes']} bytes sha256 {r['sha256'][:12]}")
        p = os.path.join(outdir, fl["name"])
        miss = [c for c in EXPECTED_HEADERS[fl["label"]] if c not in header_of(p)]
        if miss or st != 200:
            print(f"  PROBLEM: HTTP {st}, missing columns {miss}")
            bad += 1
    print(f"raw directory: data/atc_model_regenotyping_raw/{stamp}")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------
# --selftest
# ----------------------------------------------------------------------------------------------
def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    ok("norm strips bracket qualifier and punctuation", norm("MB-1 [Human thyroid carcinoma]") == "MB1" and norm("TT2609-C02") == "TT2609C02")
    ok("spec hash is stable", spec_sha256() == spec_sha256())
    ml = os.path.join(outdir, "ml.csv")
    with open(ml, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model_id", "model_name", "tissue", "cancer_type_detail", "mutation_data", "cnv_data", "msi_status", "mutational_burden"])
        w.writerow(["SIDM1", "LINE-A", "Thyroid", "Anaplastic Thyroid Carcinoma", "True", "True", "MSI", "999"])
        w.writerow(["SIDM2", "LINE-B", "Lung", "x", "True", "True", "MSS", "1"])
    th = thyroid_lines(ml)
    ok("thyroid_lines returns only the thyroid line", [r["model_name"] for r in th] == ["LINE-A"])
    ok("thyroid_lines never exposes msi_status or mutational_burden", set(th[0]) == {"model_id", "model_name", "tissue", "cancer_type_detail", "mutation_data", "cnv_data"})
    try:
        list(project(csv.DictReader(io.StringIO("a,msi_status\n1,MSI\n")), ["a", "msi_status"]))
        ok("project refuses a blinded column", False)
    except ValueError:
        ok("project refuses a blinded column", True)
    cn = os.path.join(outdir, "cnv.csv.gz")
    with gzip.open(cn, "wt", newline="") as f:
        f.write("model_name,model_id,symbol,gene_id,total_copy_number,cn_category,source,data_type\n"
                "LINE-A,SIDM1,CDKN2A,1,0,Deletion,Sanger,WES\nLINE-A,SIDM1,TP53,2,2,Neutral,Sanger,WES\n")
    names, genes = scan_names_and_panel(cn, "model_name", "symbol")
    ok("scan returns names and a panel set only", names == {"LINE-A"} and genes == {"CDKN2A", "TP53"})
    rep = panel_report(genes)
    ok("panel report is presence only", rep["CDKN2A"] is True and rep["MTAP"] is False)
    import random
    rnd = random.Random(1)
    big = "model_name,model_id,symbol\n" + "".join(f"L{rnd.random()},S{rnd.random()},G{rnd.random()}\n" for _ in range(5000))
    blob = gzip.compress(big.encode())
    ok("gz_first_line reads the header from a truncated range", gz_first_line(blob[:400]) == "model_name,model_id,symbol" or gz_first_line(blob[:400]).startswith("model_name,model_id,symbol"))
    ok("header_of", "cn_category" in header_of(cn))
    p, s = os.path.join(outdir, "p.md"), os.path.join(outdir, "p.sha256.txt")
    open(p, "w").write("x")
    hh = sha256_file(p)
    open(s, "w").write(hh + "\n")
    ok("hash gate accepts matching hash", prereg_hash_ok(hh, p, s))
    ok("hash gate rejects wrong or missing hash", not prereg_hash_ok("0" * 64, p, s) and not prereg_hash_ok(None, p, s))
    r = Recorder(os.path.join(outdir, "raw"))
    m = r.save("t", "u", 200, b"abc", "t.bin")
    ok("recorder stores file, utc and sha256", m["sha256"] == sha256_bytes(b"abc") and os.path.exists(os.path.join(r.dir, "t.bin")) and m["utc"].endswith("Z"))
    ok("expected headers cover every file", set(EXPECTED_HEADERS) == {x["label"] for x in FILES})
    print("SELFTEST", "OK" if not fails else f"FAILED: {fails}")
    return 0 if not fails else 1


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    a = ap.parse_args()
    if a.selftest is not None:
        sys.exit(selftest(a.selftest or tempfile.mkdtemp(prefix="atcregeno_fetch_selftest_")))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256))


if __name__ == "__main__":
    main()
