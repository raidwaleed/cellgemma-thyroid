#!/usr/bin/env python3
"""EXPLORATORY (Round 2 of the thyroid reality check). HEADER-ONLY STRUCTURE LOOK: protocol task P4 under decision D4,
which Raidh approved on 22 December 2026 by replying "Read file headers".

What it does. For the nine supplementary data files of the seven series of the eight primary pairs (FILES below) it
  1. (`list`) reads the public GEO directory listings and prints file names and sizes only;
  2. (`look`) downloads each file into its own new, empty directory under .cache/ (git-ignored), checks size caps while
     streaming, and records ONLY: file name, size, sha256, container type, member file names, table shapes, column names
     (labels), an ID-type classification of the first column, how many numeric columns hold only whole numbers, and how
     every manifest sample would be matched to a column or member file (by GSM accession, then by sample title).

What it never does. It never prints, stores or returns a data value. Every string that reaches the screen or the report goes
through `safe_label()`, which blanks anything that parses as a number; everything else it reports is a count, a share of
entries, a shape, a yes/no flag or a character-class pattern of an ID. An error inside the analysis of a file is reported by its
exception type only, because error messages can quote data. Downloaded files are untrusted: each sits in its own new
directory, nothing is extracted to disk, sizes are capped, and this script is meant to run as `python3 -I`.

Usage (from the repository root):
  python3 -I scripts/EXPLORATORY_thyroid_round2_structure_look.py list
  python3 -I scripts/EXPLORATORY_thyroid_round2_structure_look.py look [--reuse-cache]
Output: results/EXPLORATORY_thyroid_round2/structure_look_report.json and STRUCTURE_LOOK.md (also printed).
"""
from __future__ import annotations

import argparse
import collections
import gzip
import hashlib
import io
import json
import re
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
RES = REPO / "results" / "EXPLORATORY_thyroid_round2"
MANIFEST = RES / "pair_manifest.tsv" if (RES / "pair_manifest.tsv").exists() else RES / "pair_manifest_DRAFT.tsv"     # renamed at the lock
HGNC_MAP = REPO / "data" / "EXPLORATORY_thyroid_reality_check" / "hgnc_symbol_map.tsv"
CACHE = REPO / ".cache" / "thyroid_round2" / "structure_look"
BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/suppl/"

# the data files named in the GEO catalogue (candidate-search note); the `list` stage confirms the names against GEO
FILES = {
    "GSE327924": ["GSE327924_RSEM.tsv.gz"],
    "GSE319513": ["GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx",
                  "GSE319513_KU_48HVSCON_48H_Gene_differential_expression.xlsx"],
    "GSE266999": ["GSE266999_RAW.tar"],
    "GSE190711": ["GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx"],
    "GSE137697": ["GSE137697_RAW.tar"],
    "GSE120176": ["GSE120176_RAW.tar"],
    "GSE299493": ["GSE299493_TPM.txt.gz", "GSE299493_raw_counts.txt.gz"],
}
MAX_FILE_BYTES = 100 << 20          # a file larger than this is not downloaded (the listed files total about 34 MB)
MAX_TOTAL_BYTES = 250 << 20
MAX_DECOMPRESSED = 300 << 20        # decompressed size cap per table or member
MAX_LABELS_JSON = 400               # labels kept per table in the report
MAX_LABELS_SHOWN = 50
MAX_CELLS = 12_000_000              # spreadsheet cells analysed per sheet


class TooLarge(Exception):
    pass


# ----------------------------------------------------------------------------------------------------------------------
# the output filter
# ----------------------------------------------------------------------------------------------------------------------
def safe_label(x, limit: int = 80) -> str:
    """A label that is safe to print: control characters removed, whitespace collapsed, cut at `limit`, and anything that
    parses as a number (also nan, inf) replaced by a placeholder, so no data value can pass through a label."""
    s = re.sub(r"[\x00-\x1f\x7f]", " ", str(x))
    s = re.sub(r"\s+", " ", s).strip()
    if s == "":
        return "<empty>"
    try:
        float(s.replace(",", ""))
        return "<numeric label>"
    except ValueError:
        pass
    return s if len(s) <= limit else s[:limit] + "..."


def is_num(x) -> bool:
    if x is None or isinstance(x, bool):
        return False
    if isinstance(x, (int, float, np.integer, np.floating)):
        return not (isinstance(x, float) and np.isnan(x))
    try:
        float(str(x).strip().replace(",", ""))
        return str(x).strip() != ""
    except ValueError:
        return False


def frac(x: float) -> float:
    return round(float(x), 2)


# ----------------------------------------------------------------------------------------------------------------------
# profiles of one table (never values)
# ----------------------------------------------------------------------------------------------------------------------
_ID_PATTERNS = {
    "ensembl_gene": r"^ENSG\d{11}$",
    "ensembl_gene_versioned": r"^ENSG\d{11}\.\d+$",
    "ensembl_composite": r"^ENSG\d{11}(?:\.\d+)?[_|:\-].+$",
    "symbol_then_ensembl": r"^[A-Za-z0-9\-\.@]+[_|:]ENSG\d{11}",
    "ensembl_transcript": r"^ENST\d{11}",
    "numeric_id": r"^\d{1,9}$",
    "symbol_like": r"^[A-Za-z][A-Za-z0-9\-\.@]*$",
}


def id_shape(x: str) -> str:
    """Character-class pattern of an ID: letter runs become a, digit runs become d, punctuation stays (ENSG0001.5,ABC1 -> ad.d,ad)."""
    return re.sub(r"\d+", "d", re.sub(r"[A-Za-z]+", "a", x))[:24]


def id_profile(values, hgnc_upper: set, hgnc_prev_upper: set) -> dict:
    s = pd.Series([str(v).strip() for v in values], dtype=str)
    n = int(len(s))
    out = dict(n=n, n_unique=int(s.nunique()), n_empty=int((s == "").sum()))
    if n == 0:
        return out
    for k, pat in _ID_PATTERNS.items():
        out[k] = frac(s.str.match(pat).mean())
    up = s.str.upper()
    out["hgnc_approved_symbol"] = frac(up.isin(hgnc_upper).mean())
    out["hgnc_approved_or_previous"] = frac((up.isin(hgnc_upper) | up.isin(hgnc_prev_upper)).mean())
    tokens = up.str.split(r"[_|:,;\s]", regex=True)
    out["some_token_is_hgnc_symbol"] = frac(tokens.map(lambda t: any(x in hgnc_upper for x in t)).mean())
    shapes = collections.Counter(id_shape(v) for v in s)
    out["shapes_top"] = [[sh, frac(c / n)] for sh, c in shapes.most_common(5)]
    return out


def is_numeric_column(col: pd.Series) -> bool:
    nonempty = col[~(col.isna() | (col.astype(str).str.strip() == ""))]
    return len(nonempty) > 0 and bool(pd.to_numeric(nonempty, errors="coerce").notna().mean() >= 0.95)


def find_id_column(body: pd.DataFrame) -> int:
    """The first column that is not numeric (a per-sample file may hold its value column first and the symbol second); else column 0."""
    for j in range(min(body.shape[1], 6)):
        if not is_numeric_column(body.iloc[:, j]):
            return j
    return 0


def text_column_profiles(body: pd.DataFrame, labels: list, skip: int, hgnc_upper: set, hgnc_prev_upper: set, limit: int = 4) -> list:
    """Shares for the other non-numeric columns among the first six (for example a gene-name column next to an Ensembl ID column)."""
    out = []
    for j in range(min(body.shape[1], 6)):
        if j == skip or is_numeric_column(body.iloc[:, j]) or len(out) >= limit:
            continue
        p = id_profile(body.iloc[:, j].tolist(), hgnc_upper, hgnc_prev_upper)
        out.append(dict(index=int(j), label=safe_label(labels[j]) if j < len(labels) else "?",
                        **{k: p.get(k) for k in ("n", "n_unique", "n_empty", "ensembl_gene", "ensembl_gene_versioned", "symbol_like",
                                                 "hgnc_approved_symbol", "hgnc_approved_or_previous", "some_token_is_hgnc_symbol", "shapes_top")}))
    return out


def numeric_profile(body: pd.DataFrame, labels: list, skip: int = 0) -> dict:
    """Which columns other than the ID column are numeric, and whether each holds only whole numbers. Values stay inside."""
    num_whole, num_frac, non_num = [], [], []
    ncols = min(body.shape[1], MAX_LABELS_JSON + 1)
    for j in [x for x in range(ncols) if x != skip]:
        col = body.iloc[:, j]
        nonempty = col[~(col.isna() | (col.astype(str).str.strip() == ""))]
        lab = labels[j] if j < len(labels) else "col%d" % j
        if len(nonempty) == 0:
            non_num.append(lab)
            continue
        v = pd.to_numeric(nonempty, errors="coerce")
        if v.notna().mean() < 0.95:
            non_num.append(lab)
            continue
        a = v.dropna().to_numpy(float)
        (num_whole if bool(np.all(np.isfinite(a)) and np.all(a == np.floor(a))) else num_frac).append(lab)
    return dict(columns_checked=int(max(0, ncols - 1)), n_numeric=len(num_whole) + len(num_frac), n_all_whole_numbers=len(num_whole),
                n_with_non_whole_numbers=len(num_frac), non_numeric_columns=[safe_label(x) for x in non_num[:MAX_LABELS_SHOWN]],
                n_non_numeric=len(non_num),
                columns_with_non_whole_numbers=[safe_label(x) for x in num_frac[:MAX_LABELS_SHOWN]])


def table_record(body: pd.DataFrame, labels: list, hgnc_upper: set, hgnc_prev_upper: set, **extra) -> dict:
    rec = dict(n_rows=int(body.shape[0]), n_cols=int(body.shape[1]), n_labels=len(labels),
               labels=[safe_label(x) for x in labels[:MAX_LABELS_JSON]],
               labels_truncated=bool(len(labels) > MAX_LABELS_JSON), **extra)
    idc = find_id_column(body) if body.shape[1] else 0
    rec["id_column_index"] = int(idc)
    rec["id_column_label"] = safe_label(labels[idc]) if idc < len(labels) else "?"
    rec["first_column_ids"] = id_profile(body.iloc[:, idc].tolist(), hgnc_upper, hgnc_prev_upper) if body.shape[1] else {}
    rec["other_text_columns"] = text_column_profiles(body, labels, idc, hgnc_upper, hgnc_prev_upper) if body.shape[1] > 1 else []
    rec["numeric_profile"] = numeric_profile(body, labels, skip=idc) if body.shape[1] > 1 else {}
    rec["_raw_labels"] = [str(x) for x in labels]            # used for matching; removed before anything is written
    return rec


# ----------------------------------------------------------------------------------------------------------------------
# readers by container type
# ----------------------------------------------------------------------------------------------------------------------
def read_capped(fh, cap: int = MAX_DECOMPRESSED) -> bytes:
    data = fh.read(cap + 1)
    if len(data) > cap:
        raise TooLarge("decompressed size above the cap")
    return data


def sniff_kind(head: bytes) -> str:
    if head[:2] == b"\x1f\x8b":
        return "gzip"
    if head[:4] == b"PK\x03\x04":
        return "zip/xlsx"
    if head[:8] == bytes.fromhex("D0CF11E0A1B11AE1"):
        return "ole2/xls"
    if head[:5] == b"%PDF-":
        return "pdf"
    if b"\x00" in head[:4096]:
        return "binary"
    return "text"


def analyse_text_table(data: bytes, hgnc_upper: set, hgnc_prev_upper: set) -> dict:
    text = data[: 1 << 20].decode("utf-8-sig", errors="replace")
    lines = text.splitlines()
    n_comment = 0
    while n_comment < len(lines) and lines[n_comment].startswith("#"):
        n_comment += 1
    body_lines = [ln for ln in lines[n_comment:] if ln.strip() != ""]
    if len(body_lines) < 2:
        return dict(kind="text", usable=False, note="fewer than 2 non-comment lines")
    best = None
    for d in ("\t", ",", ";", "|"):
        counts = [ln.count(d) + 1 for ln in body_lines[1:60]]
        fields, freq = collections.Counter(counts).most_common(1)[0]
        if fields >= 2 and freq / len(counts) >= 0.8:
            key = (round(freq / len(counts), 2), {"\t": 3, ",": 2, ";": 1, "|": 0}[d])
            if best is None or key > best[0]:
                best = (key, d, fields)
    if best is None:
        return dict(kind="text", usable=False, note="no consistent delimiter among tab, comma, semicolon, pipe")
    _, delim, nf = best
    first, second = body_lines[0].split(delim), body_lines[1].split(delim)
    shift = nf - len(first)
    non_num_first = [j for j, x in enumerate(first) if not is_num(x)]
    num_second = {j for j, x in enumerate(second) if is_num(x)}
    has_header = shift in (0, 1) and any((j + shift) in num_second for j in non_num_first)
    # the width is fixed to the modal field count of the data lines, so a header with one field fewer (R's write.table) cannot
    # make the parser drop the data lines as "bad lines"
    df = pd.read_csv(io.BytesIO(data), sep=delim, dtype=str, header=None, names=list(range(nf)), skiprows=n_comment, engine="c",
                     on_bad_lines="skip", keep_default_na=False, encoding_errors="replace")
    if has_header:
        hdr = [str(x) for x in df.iloc[0].tolist()]
        labels = (["<row names>"] + hdr[: nf - 1]) if shift == 1 else hdr
        body = df.iloc[1:].reset_index(drop=True)
    else:
        labels, body = ["col%d" % j for j in range(df.shape[1])], df
    delim_name = {"\t": "tab", ",": "comma", ";": "semicolon", "|": "pipe"}[delim]
    rec = table_record(body, labels, hgnc_upper, hgnc_prev_upper, kind="text", usable=True, delimiter=delim_name,
                       has_header_row=bool(has_header), header_one_field_short=bool(shift == 1), n_comment_lines=int(n_comment))
    if not has_header:
        rec["labels"], rec["labels_note"] = [], "no header row: the first line is data, so nothing is shown"
        rec["_raw_labels"] = []
    return rec


def analyse_xlsx(data: bytes, hgnc_upper: set, hgnc_prev_upper: set) -> dict:
    import openpyxl
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    sheets = []
    for ws in wb.worksheets:
        rows_iter = ws.iter_rows(values_only=True)
        buf = []
        for row in rows_iter:
            buf.append(list(row))
            if len(buf) >= 30:
                break
        header_idx = None
        for i in range(len(buf) - 1):
            cells = [c for c in buf[i] if c is not None and str(c).strip() != ""]
            nxt = [c for c in buf[i + 1] if c is not None and str(c).strip() != ""]
            if len(cells) >= 3 and not any(is_num(c) for c in cells) and any(is_num(c) for c in nxt):
                header_idx = i
                break
        rest = []
        total_cells = 0
        for row in rows_iter:
            rest.append(list(row))
            total_cells += len(row)
            if total_cells > MAX_CELLS:
                break
        allrows = buf + rest
        if header_idx is None:
            sheets.append(dict(name=safe_label(ws.title), kind="xlsx-sheet", usable=False, note="no header row found in the first 30 rows",
                               n_rows_read=len(allrows)))
            continue
        labels = [("" if c is None else str(c)) for c in allrows[header_idx]]
        while labels and labels[-1].strip() == "":
            labels.pop()
        width = len(labels)
        body = pd.DataFrame([(r + [None] * width)[:width] for r in allrows[header_idx + 1:]], dtype=object)
        rec = table_record(body, labels, hgnc_upper, hgnc_prev_upper, kind="xlsx-sheet", usable=True, sheet=safe_label(ws.title),
                           header_row_1based=int(header_idx + 1), truncated_at_cells=bool(total_cells > MAX_CELLS))
        sheets.append(rec)
    wb.close()
    return dict(kind="xlsx", usable=any(s.get("usable") for s in sheets), n_sheets=len(sheets), sheets=sheets)


def analyse_blob(data: bytes, name: str, hgnc_upper: set, hgnc_prev_upper: set) -> dict:
    """Analyse one file's bytes (a downloaded file or a tar member). Never returns data values."""
    kind = sniff_kind(data[:4096])
    if kind == "gzip":
        inner = read_capped(gzip.GzipFile(fileobj=io.BytesIO(data)))
        out = analyse_blob(inner, name, hgnc_upper, hgnc_prev_upper)
        out["container"] = "gzip > " + out.get("container", out.get("kind", "?"))
        return out
    if kind == "zip/xlsx":
        out = analyse_xlsx(data, hgnc_upper, hgnc_prev_upper)
        out["container"] = "xlsx"
        return out
    if kind == "ole2/xls":
        try:
            import xlrd  # noqa: F401
            return dict(kind="xls", usable=False, container="legacy .xls (OLE2)", note="xlrd is installed but no reader is written for .xls")
        except ImportError:
            return dict(kind="xls", usable=False, container="legacy .xls (OLE2)", note="needs xlrd, which is not installed: nothing was read")
    if kind in ("pdf", "binary"):
        return dict(kind=kind, usable=False, container=kind, note="not a text table")
    out = analyse_text_table(data, hgnc_upper, hgnc_prev_upper)
    out["container"] = "text"
    return out


def analyse_file(path: Path, hgnc_upper: set, hgnc_prev_upper: set) -> dict:
    with open(path, "rb") as fh:
        head = fh.read(4096)
    if path.suffix.lower() == ".tar" or (head[257:262] == b"ustar"):
        members = []
        with tarfile.open(path, "r:*") as tf:
            for m in tf.getmembers():
                if not m.isfile():
                    continue
                base = Path(m.name).name
                rec = dict(name=safe_label(base, 120), _raw_name=base, size=int(m.size),
                           gsm=(re.search(r"GSM\d+", base).group(0) if re.search(r"GSM\d+", base) else None))
                if m.size > MAX_DECOMPRESSED:
                    rec["error"] = "member above the size cap: not read"
                else:
                    try:
                        rec["analysis"] = analyse_blob(tf.extractfile(m).read(), base, hgnc_upper, hgnc_prev_upper)
                    except Exception as e:                          # only the type: messages can quote data
                        rec["error"] = type(e).__name__
                members.append(rec)
        return dict(kind="tar", container="tar", usable=any("analysis" in m for m in members), n_members=len(members), members=members)
    if path.stat().st_size > MAX_FILE_BYTES:
        raise TooLarge("file above the size cap")
    return analyse_blob(path.read_bytes(), path.name, hgnc_upper, hgnc_prev_upper)


# ----------------------------------------------------------------------------------------------------------------------
# matching manifest samples to columns or member files
# ----------------------------------------------------------------------------------------------------------------------
def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())


_LIB_PREFIX = re.compile(r"^\s*library name\s*:\s*", re.I)


def _desc_parts(description) -> list[str]:
    """GEO's public sample description(s), '|'-separated in the manifest, normalised; a leading 'Library name:' is dropped."""
    parts = [_norm(_LIB_PREFIX.sub("", p)) for p in str(description or "").split("|")]
    return [p for p in parts if p]


def match_samples(samples: list[dict], labels: list[str]) -> list[dict]:
    """samples: dicts with gsm, title and optionally description (GEO's public sample description(s), '|'-separated, for example a
    library name). Returns one dict per sample with the matched label (or None) and the rule. The rules are tried in this order and
    the first one that finds any label decides (one label = matched, several = ambiguous):
      'gsm'                  the accession is part of the label;
      'title'                the title equals the label after dropping case and punctuation;
      'description'          a description part (4+ characters) equals the label after the same clean-up;
      'contains'             title and label contain one another (4+ characters each);
      'description-contains' a description part (6+ characters) and a label (6+ characters) contain one another.
    A label claimed by two samples is ambiguous for both. Anonymous labels such as 'Sample 1' are never matched by position."""
    nl = [_norm(x) for x in labels]
    out = []
    for s in samples:
        nt = _norm(s["title"])
        parts = _desc_parts(s.get("description", ""))
        stages = (
            ("gsm", lambda i, x: s["gsm"].lower() in labels[i].lower()),
            ("title", lambda i, x: bool(x) and x == nt),
            ("description", lambda i, x: len(x) >= 4 and x in parts),
            ("contains", lambda i, x: len(x) >= 4 and len(nt) >= 4 and (nt in x or x in nt)),
            ("description-contains", lambda i, x: len(x) >= 6 and any(len(p) >= 6 and (p in x or x in p) for p in parts)),
        )
        hit, rule = [], "none"
        for name, test in stages:
            h = [i for i, x in enumerate(nl) if test(i, x)]
            if h:
                hit, rule = h, name
                break
        if len(hit) == 1:
            out.append(dict(gsm=s["gsm"], title=safe_label(s["title"], 120), label=hit[0], rule=rule))
        else:
            out.append(dict(gsm=s["gsm"], title=safe_label(s["title"], 120), label=None, rule="ambiguous" if hit else "none", n_candidates=len(hit)))
    claimed = collections.Counter(o["label"] for o in out if o["label"] is not None)
    for o in out:
        if o["label"] is not None and claimed[o["label"]] > 1:
            o["rule"] = "ambiguous (label claimed by %d samples)" % claimed[o["label"]]
            o["label"] = None
    for o in out:
        if o["label"] is not None:
            o["label"] = safe_label(labels[o["label"]], 120)
    return out


def load_manifest(path: Path = MANIFEST) -> pd.DataFrame:
    m = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    m["key"] = [p if v == "primary" else "%s:%s" % (p, v) for p, v in zip(m.pair, m.variant)]
    return m


def matchings_for(rec: dict, series: str, manifest: pd.DataFrame) -> list[dict]:
    """Match every sample of `series` in the manifest against the label sets of one analysed file (one result per table or member set)."""
    sub = manifest[manifest.series == series].drop_duplicates("gsm")
    samples = [dict(gsm=r.gsm, title=r.title, description=getattr(r, "description", "")) for r in sub.itertuples()]
    label_sets = []
    if rec.get("kind") == "tar":
        label_sets.append(("tar members", [m["_raw_name"] for m in rec["members"]]))
    elif rec.get("kind") == "xlsx":
        for sh in rec["sheets"]:
            if sh.get("usable"):
                label_sets.append(("sheet " + sh["sheet"], sh["_raw_labels"]))
    elif rec.get("usable") and rec.get("_raw_labels"):
        label_sets.append(("table columns", rec["_raw_labels"]))
    out = []
    for name, labels in label_sets:
        res = match_samples(samples, labels)
        by_gsm = {r["gsm"]: r for r in res}
        per_key = {}
        for k, g in manifest[manifest.series == series].groupby("key"):
            ctl, trt = g[g.arm == "control"].gsm.tolist(), g[g.arm == "treated"].gsm.tolist()
            per_key[k] = dict(control_matched="%d/%d" % (sum(by_gsm[x]["label"] is not None for x in ctl), len(ctl)),
                              treated_matched="%d/%d" % (sum(by_gsm[x]["label"] is not None for x in trt), len(trt)),
                              all_matched=bool(all(by_gsm[x]["label"] is not None for x in ctl + trt)),
                              rules=sorted({by_gsm[x]["rule"] for x in ctl + trt}))
        n_label_used = len({r["label"] for r in res if r["label"] is not None})
        out.append(dict(label_set=name, n_labels=len(labels), n_labels_matched_to_a_sample=n_label_used, samples=res, per_response=per_key))
    return out


# ----------------------------------------------------------------------------------------------------------------------
# network
# ----------------------------------------------------------------------------------------------------------------------
def listing(series: str, tries: int = 3) -> list[dict]:
    import requests
    url = BASE_URL % (series[:6], series)
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, timeout=60)
            r.raise_for_status()
            break
        except Exception as e:
            last = type(e).__name__
            time.sleep(2 ** (i + 1))
    else:
        raise RuntimeError("listing failed: %s" % last)
    text = re.sub(r"<[^>]*>", " ", r.text)
    rows = []
    for m in re.finditer(r"(\S+)\s+(\d{4}-\d{2}-\d{2})\s+(\d{2}:\d{2})\s+([\d.]+[KMG]?)", text):
        size = m.group(4)
        mult = {"K": 1 << 10, "M": 1 << 20, "G": 1 << 30}.get(size[-1], 1)
        rows.append(dict(name=m.group(1), date=m.group(2), size_text=size, approx_bytes=int(float(size.rstrip("KMG")) * mult)))
    return rows


def fetch_file(url: str, dest: Path, cap: int = MAX_FILE_BYTES, tries: int = 3) -> dict:
    """Download to `dest` (its directory must be new), streaming, with a size cap; returns size and sha256."""
    import requests
    last = None
    for i in range(tries):
        try:
            with requests.get(url, stream=True, timeout=180) as r:
                r.raise_for_status()
                clen = int(r.headers.get("Content-Length", "0") or 0)
                if clen > cap:
                    raise TooLarge("announced size above the cap")
                h, n = hashlib.sha256(), 0
                with open(dest, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        n += len(chunk)
                        if n > cap:
                            raise TooLarge("download above the cap")
                        h.update(chunk)
                        f.write(chunk)
            return dict(size=n, sha256=h.hexdigest())
        except TooLarge:
            raise
        except Exception as e:
            last = type(e).__name__
            time.sleep(2 ** (i + 1))
    raise RuntimeError("download failed: %s" % last)


# ----------------------------------------------------------------------------------------------------------------------
# the look
# ----------------------------------------------------------------------------------------------------------------------
def load_hgnc() -> tuple[set, set]:
    df = pd.read_csv(HGNC_MAP, sep="\t", dtype=str).fillna("")
    up = set(df.symbol.str.upper())
    prev = {p.upper() for pv in df.prev_symbols for p in pv.split("|") if p}
    return up, prev


def run_look(files: dict = FILES, fetcher=fetch_file, cache: Path = CACHE, manifest: pd.DataFrame | None = None,
             hgnc=None, reuse: bool = False, sleep: float = 0.5) -> dict:
    manifest = load_manifest() if manifest is None else manifest
    hgnc_upper, hgnc_prev = hgnc if hgnc is not None else load_hgnc()
    report = dict(created=time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), files=[])
    total = 0
    for series, names in files.items():
        for k, name in enumerate(names):
            d = cache / ("%s__%d" % (series, k))
            dest = d / name
            rec = dict(series=series, file=name, url=(BASE_URL % (series[:6], series)) + name)
            try:
                if reuse and dest.exists():
                    h = hashlib.sha256(dest.read_bytes()).hexdigest()
                    rec.update(size=dest.stat().st_size, sha256=h, reused=True)
                else:
                    d.mkdir(parents=True, exist_ok=False)          # each file in its own new, empty directory
                    rec.update(fetcher(rec["url"], dest))
                    time.sleep(sleep)
                total += rec["size"]
                if total > MAX_TOTAL_BYTES:
                    raise TooLarge("total download above the cap")
                a = analyse_file(dest, hgnc_upper, hgnc_prev)
                rec["analysis"] = a
                rec["matching"] = matchings_for(a, series, manifest)
            except Exception as e:                                  # only the type: messages can quote data
                rec["error"] = type(e).__name__
            report["files"].append(rec)
    return report


def strip_private(o):
    """Remove the raw-label helper fields before anything is written."""
    if isinstance(o, dict):
        return {k: strip_private(v) for k, v in o.items() if not k.startswith("_raw")}
    if isinstance(o, list):
        return [strip_private(x) for x in o]
    return o


def _shown(labels: list, limit: int = MAX_LABELS_SHOWN) -> str:
    if len(labels) <= limit:
        return ", ".join(labels)
    return ", ".join(labels[: limit - 10]) + ", ... (%d more) ..., " % (len(labels) - limit) + ", ".join(labels[-10:])


def _table_md(t: dict, indent: str = "  ") -> list[str]:
    if not t.get("usable"):
        return [indent + "- not usable as a table: %s" % t.get("note", "?")]
    ids, npf = t.get("first_column_ids", {}), t.get("numeric_profile", {})
    L = [indent + "- shape: %d data rows x %d columns%s%s" % (t["n_rows"], t["n_cols"],
                                                              "; delimiter %s" % t["delimiter"] if "delimiter" in t else "",
                                                              "; header row %d" % t["header_row_1based"] if "header_row_1based" in t else
                                                              ("; header row present" if t.get("has_header_row") else "; NO header row"))]
    if t.get("labels"):
        L.append(indent + "- column names (%d): %s" % (t["n_labels"], _shown(t["labels"])))
    if ids:
        L.append(indent + "- ID column (index %d, named %s): %d entries, %d distinct; share of entries that look like: Ensembl gene %s, Ensembl gene with version %s, "
                 "Ensembl with a suffix %s, symbol-then-Ensembl %s, whole-number ID %s, gene-symbol-like %s; share that is an approved HGNC symbol %s "
                 "(approved or previous %s; some part of a composite %s); character-class patterns %s"
                 % (t.get("id_column_index", 0), t.get("id_column_label", "?"), ids["n"], ids["n_unique"], ids.get("ensembl_gene"), ids.get("ensembl_gene_versioned"), ids.get("ensembl_composite"),
                    ids.get("symbol_then_ensembl"), ids.get("numeric_id"), ids.get("symbol_like"), ids.get("hgnc_approved_symbol"),
                    ids.get("hgnc_approved_or_previous"), ids.get("some_token_is_hgnc_symbol"),
                    "; ".join("%s %s" % (a, b) for a, b in ids.get("shapes_top", []))))
    for oc in t.get("other_text_columns", []):
        L.append(indent + "- other text column (index %d, named %s): %d entries, %d distinct; Ensembl gene %s, with version %s, gene-symbol-like %s; "
                 "approved HGNC symbol %s (approved or previous %s; some part of a composite %s); patterns %s"
                 % (oc["index"], oc["label"], oc["n"], oc["n_unique"], oc.get("ensembl_gene"), oc.get("ensembl_gene_versioned"), oc.get("symbol_like"),
                    oc.get("hgnc_approved_symbol"), oc.get("hgnc_approved_or_previous"), oc.get("some_token_is_hgnc_symbol"),
                    "; ".join("%s %s" % (a, b) for a, b in oc.get("shapes_top", [])[:3])))
    if npf:
        L.append(indent + "- numeric columns: %d of %d checked (whole numbers only: %d; with non-whole numbers: %d); non-numeric columns (%d): %s"
                 % (npf["n_numeric"], npf["columns_checked"], npf["n_all_whole_numbers"], npf["n_with_non_whole_numbers"], npf["n_non_numeric"],
                    _shown(npf["non_numeric_columns"], 20)))
    return L


def to_markdown(report: dict) -> str:
    L = ["# EXPLORATORY structure look at the measured data files (P4; no data value is printed or stored)", "",
         "Created %s. Approved by Raidh on 22 December 2026 (reply \"Read file headers\"). Everything below is a file name, size, shape, "
         "label, share of entries or yes/no flag; numeric-looking labels are blanked." % report["created"], "",
         "| series | file | bytes | sha256 | container |", "|---|---|---|---|---|"]
    for f in report["files"]:
        a = f.get("analysis", {})
        L.append("| %s | %s | %s | `%s` | %s |" % (f["series"], f["file"], f.get("size", "-"), f.get("sha256", "-")[:16] + ("..." if f.get("sha256") else ""),
                                                   a.get("container", "ERROR " + f.get("error", "?") if "error" in f else "?")))
    for f in report["files"]:
        L += ["", "## %s / %s" % (f["series"], f["file"])]
        if "error" in f:
            L.append("- **error while handling this file: %s** (details withheld on purpose)" % f["error"])
            continue
        a = f["analysis"]
        if a["kind"] == "tar":
            L.append("- tar archive with %d member files" % a["n_members"])
            groups = collections.OrderedDict()
            for m in a["members"]:
                if "analysis" in m and m["analysis"].get("usable"):
                    t = m["analysis"]
                    npf = t.get("numeric_profile", {})
                    key = (t["n_cols"], t.get("has_header_row"), t.get("id_column_index"), npf.get("n_all_whole_numbers"),
                           npf.get("n_with_non_whole_numbers"), npf.get("n_non_numeric"), t.get("delimiter"))
                    groups.setdefault(key, []).append(m)
                else:
                    L.append("  - member %s (%d bytes): %s" % (m["name"], m["size"], m.get("error", m.get("analysis", {}).get("note", "not analysed"))))
            for key, ms in groups.items():
                L.append("  - %d member(s) share one structure (columns, header, ID column and whole-number pattern); each: file (bytes, data rows, column names):" % len(ms))
                for m in ms:
                    L.append("    - %s (%d bytes, %d rows, columns: %s)" % (m["name"], m["size"], m["analysis"]["n_rows"], ", ".join(m["analysis"]["labels"]) or "no header"))
                L += _table_md(ms[0]["analysis"], "    ")
                L.append("    - (the ID-column and numeric lines above are those of the first member listed)")
        elif a["kind"] == "xlsx":
            L.append("- Excel workbook with %d sheet(s)" % a["n_sheets"])
            for s in a["sheets"]:
                L.append("  - sheet %s" % s.get("sheet", s.get("name")))
                L += _table_md(s, "    ")
        else:
            L.append("- container: %s" % a.get("container", a.get("kind")))
            L += _table_md(a)
        for mt in f.get("matching", []):
            L += ["", "  Matching of the manifest's samples against %s (%d labels; %d matched to a manifest sample):"
                  % (mt["label_set"], mt["n_labels"], mt["n_labels_matched_to_a_sample"])]
            for k, v in mt["per_response"].items():
                L.append("  - response %s: controls %s, treated %s%s; rules %s" % (k, v["control_matched"], v["treated_matched"],
                                                                                    "" if v["all_matched"] else " **NOT all matched**", ", ".join(v["rules"])))
            L.append("  - sample to label: " + "; ".join("%s (%s) -> %s [%s]" % (s["gsm"], s["title"], s["label"] or "none", s["rule"]) for s in mt["samples"]))
    return "\n".join(L) + "\n"


def cmd_list() -> int:
    ok = True
    for series, names in FILES.items():
        rows = listing(series)
        have = {r["name"]: r for r in rows}
        print("%s: %s" % (series, "; ".join("%s (%s)" % (r["name"], r["size_text"]) for r in rows)))
        for n in names:
            if n not in have:
                ok = False
                print("   MISSING from the listing: %s" % n)
        time.sleep(0.5)
    return 0 if ok else 1


def cmd_look(reuse: bool) -> int:
    report = strip_private(run_look(reuse=reuse))
    RES.mkdir(parents=True, exist_ok=True)
    (RES / "structure_look_report.json").write_text(json.dumps(report, indent=1) + "\n")
    md = to_markdown(report)
    (RES / "STRUCTURE_LOOK.md").write_text(md)
    print(md)
    return 0 if all("error" not in f for f in report["files"]) else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    lk = sub.add_parser("look")
    lk.add_argument("--reuse-cache", action="store_true")
    a = ap.parse_args(argv)
    return cmd_list() if a.cmd == "list" else cmd_look(a.reuse_cache)


if __name__ == "__main__":
    sys.exit(main())
