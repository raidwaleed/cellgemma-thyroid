#!/usr/bin/env python3
"""Tests for scripts/EXPLORATORY_thyroid_round2_structure_look.py (Round 2, protocol P4 under decision D4).

The central property: whatever the files contain, nothing the script prints or writes may contain a data value. Every test file is
synthetic and carries SENTINEL numbers (7654321, 3.14159265, 2718281.828, 1234.5678); the tests assert that none of them (nor any
long decimal) appears in the report, its JSON, or the printed text. No network is used: downloads are replaced by a copy from a
temporary directory, and `requests.get` is blocked.
"""
from __future__ import annotations

import gzip
import importlib.util
import io
import json
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "EXPLORATORY_thyroid_round2_structure_look.py"


def _load():
    spec = importlib.util.spec_from_file_location("sl_mod", str(SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["sl_mod"] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


sl = _load()
SENTINELS = ["7654321", "3.14159265", "2718281", "1234.5678", "314159265"]
HG = ({"TSPAN6", "TNMD", "DPM1", "SCYL3"}, {"OLDNAME1"})


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    import requests

    def boom(*a, **k):
        raise AssertionError("network access attempted in a unit test")

    monkeypatch.setattr(requests, "get", boom)


def gz(text: str) -> bytes:
    return gzip.compress(text.encode())


def assert_no_values(*objs):
    blob = " ".join(json.dumps(o, default=str) if not isinstance(o, str) else o for o in objs)
    for s in SENTINELS:
        assert s not in blob, "a data value leaked: " + s
    assert not re.search(r"\d+\.\d{3,}", blob), "a long decimal appears in the output"


def rsem_text(shift_header: bool = False) -> str:
    hdr = ["ctl_1", "ctl_2", "trt_1", "trt_2"]
    head = "\t".join((["gene_id"] if not shift_header else []) + hdr)
    rows = ["ENSG00000000003\t5\t7\t7654321\t3.14159265", "ENSG00000000005\t0\t2\t8\t2718281.828", "ENSG00000000419\t11\t12\t13\t1234.5678"]
    return head + "\n" + "\n".join(rows) + "\n"


# ----------------------------------------------------------------------------------------------------------------------
def test_safe_label_blanks_every_number_like_string():
    for x in ["12", "3.5", "1e5", "-0.2", "nan", "inf", " 7,654,321 ", "+4", ".5", "NaN", "Infinity", "7654321"]:
        assert sl.safe_label(x) == "<numeric label>", x
    assert sl.safe_label("Sample 1") == "Sample 1"
    assert sl.safe_label("KU_24h_1.5") == "KU_24h_1.5"
    assert sl.safe_label("a\x00b\tc\n d") == "a b c d"
    assert sl.safe_label("") == "<empty>" and sl.safe_label(None) == "None"
    assert sl.safe_label("x" * 200, 20) == "x" * 20 + "..."


def test_text_table_with_header_gives_shape_labels_ids_and_flags_only():
    t = sl.analyse_text_table(rsem_text().encode(), *HG)
    assert t["usable"] and t["has_header_row"] and t["delimiter"] == "tab" and not t["header_one_field_short"]
    assert (t["n_rows"], t["n_cols"]) == (3, 5)
    assert t["labels"] == ["gene_id", "ctl_1", "ctl_2", "trt_1", "trt_2"]
    ids = t["first_column_ids"]
    assert ids["n"] == 3 and ids["n_unique"] == 3 and ids["ensembl_gene"] == 1.0 and ids["hgnc_approved_symbol"] == 0.0
    npf = t["numeric_profile"]
    assert npf["n_numeric"] == 4 and npf["n_all_whole_numbers"] == 3 and npf["n_with_non_whole_numbers"] == 1
    assert npf["columns_with_non_whole_numbers"] == ["trt_2"] and npf["n_non_numeric"] == 0
    assert_no_values(t)
    assert "_raw_labels" in t and sl.strip_private(t).get("_raw_labels") is None


def test_header_one_field_short_like_r_write_table():
    t = sl.analyse_text_table(rsem_text(shift_header=True).replace("ENSG00000000003\t", "ENSG00000000003\t", 1).encode(), *HG)
    assert t["usable"] and t["has_header_row"] and t["header_one_field_short"]
    assert t["labels"][0] == "<row names>" and t["labels"][1:] == ["ctl_1", "ctl_2", "trt_1", "trt_2"] and t["n_cols"] == 5


def test_headerless_per_sample_file_shows_no_labels():
    txt = "ENSG00000000003\t7654321\nENSG00000000005\t0\nENSG00000000419\t12\n__no_feature\t4\n"
    t = sl.analyse_text_table(txt.encode(), *HG)
    assert t["usable"] and not t["has_header_row"] and t["labels"] == [] and t["n_cols"] == 2 and t["n_rows"] == 4
    assert t["numeric_profile"]["n_all_whole_numbers"] == 1
    assert_no_values(t)


def test_per_sample_file_with_header_and_comment_lines():
    txt = "# Program:featureCounts v2\n# second comment line 7654321\nGeneid\tChr\tStart\tcounts\nENSG1\tchr1\t11869\t5\nENSG2\tchr1\t14404\t7\n"
    t = sl.analyse_text_table(txt.encode(), *HG)
    assert t["usable"] and t["has_header_row"] and t["n_comment_lines"] == 2 and t["labels"] == ["Geneid", "Chr", "Start", "counts"]
    assert t["numeric_profile"]["non_numeric_columns"] == ["Chr"] and t["numeric_profile"]["n_all_whole_numbers"] == 2
    assert_no_values(t)


def test_numeric_looking_header_labels_are_blanked():
    txt = "gene\t1\t2.5\tctl_a\nENSG1\t5\t6\t7\nENSG2\t8\t9\t10\n"
    t = sl.analyse_text_table(txt.encode(), *HG)
    assert t["has_header_row"] and t["labels"] == ["gene", "<numeric label>", "<numeric label>", "ctl_a"]


def test_symbol_ids_and_composites_are_classified():
    txt = "gene\ta\tb\nTSPAN6\t1\t2\nTNMD\t3\t4\nOLDNAME1\t5\t6\nENSG00000000003_DPM1\t7\t8\n"
    ids = sl.analyse_text_table(txt.encode(), *HG)["first_column_ids"]
    assert ids["hgnc_approved_symbol"] == 0.5 and ids["hgnc_approved_or_previous"] == 0.75 and ids["some_token_is_hgnc_symbol"] == 0.75        # OLDNAME1 is only a previous symbol
    assert ids["ensembl_composite"] == 0.25 and ids["symbol_like"] == 0.75


def test_unusable_text_is_reported_not_read():
    assert not sl.analyse_text_table(b"just one line\n", *HG)["usable"]
    assert not sl.analyse_text_table(b"a b c\nd e f\ng h i\n", *HG)["usable"]            # no tab, comma, semicolon or pipe


def test_xlsx_header_is_found_below_title_rows_and_values_stay_inside():
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Sheet one"
    ws.append(["A title cell only"])
    ws.append([])
    ws.append(["gene_id", "gene_name", "S_ctl_1", "S_trt_1", "log2FC", "padj"])
    ws.append(["ENSG00000000003", "TSPAN6", 7654321, 12, 3.14159265, 0.0001])
    ws.append(["ENSG00000000005", "TNMD", 5, 2718281, 1234.5678, 0.5])
    ws2 = wb.create_sheet("Notes only")
    ws2.append(["free text", None])
    buf = io.BytesIO()
    wb.save(buf)
    out = sl.analyse_blob(buf.getvalue(), "x.xlsx", *HG)
    assert out["kind"] == "xlsx" and out["n_sheets"] == 2 and out["usable"]
    s = out["sheets"][0]
    assert s["usable"] and s["sheet"] == "Sheet one" and s["header_row_1based"] == 3 and (s["n_rows"], s["n_cols"]) == (2, 6)
    assert s["labels"] == ["gene_id", "gene_name", "S_ctl_1", "S_trt_1", "log2FC", "padj"]
    assert s["numeric_profile"]["n_all_whole_numbers"] == 2 and s["numeric_profile"]["non_numeric_columns"] == ["gene_name"]
    assert not out["sheets"][1]["usable"]
    assert_no_values(sl.strip_private(out))


def test_legacy_xls_is_reported_not_read():
    out = sl.analyse_blob(bytes.fromhex("D0CF11E0A1B11AE1") + b"\x00" * 600 + b"7654321", "old.xls", *HG)
    assert not out["usable"] and "legacy .xls" in out["container"]
    assert_no_values(out)


def test_binary_and_pdf_are_not_tables():
    assert sl.analyse_blob(b"%PDF-1.4 7654321", "a.pdf", *HG)["usable"] is False
    assert sl.analyse_blob(b"\x00\x01\x02" * 100, "a.bin", *HG)["usable"] is False


def test_gzip_wrapper_is_unwrapped_and_labelled():
    out = sl.analyse_blob(gz(rsem_text()), "x.tsv.gz", *HG)
    assert out["container"].startswith("gzip > ") and out["usable"] and out["n_cols"] == 5


def test_read_capped_raises_above_the_cap():
    assert sl.read_capped(io.BytesIO(b"x" * 10), 10) == b"x" * 10
    with pytest.raises(sl.TooLarge):
        sl.read_capped(io.BytesIO(b"x" * 11), 10)


# ----------------------------------------------------------------------------------------------------------------------
# matching
# ----------------------------------------------------------------------------------------------------------------------
def test_match_by_gsm_then_title_then_contains_and_never_by_position():
    samples = [dict(gsm="GSM1", title="8505c_ctrl_rep1"), dict(gsm="GSM2", title="8505c_ctrl_rep2"), dict(gsm="GSM3", title="8505c_trt_rep1")]
    r = sl.match_samples(samples, ["GSM1_x.txt.gz", "8505C ctrl rep2", "xx_8505c_trt_rep1_yy", "other"])
    assert [(x["label"], x["rule"]) for x in r] == [("GSM1_x.txt.gz", "gsm"), ("8505C ctrl rep2", "title"), ("xx_8505c_trt_rep1_yy", "contains")]
    r2 = sl.match_samples(samples, ["Sample 1", "Sample 2", "Sample 3"])                     # anonymous columns: no guess
    assert all(x["label"] is None and x["rule"] == "none" for x in r2)


def test_ambiguous_and_doubly_claimed_labels_are_not_matched():
    samples = [dict(gsm="GSM1", title="ctrl_1"), dict(gsm="GSM2", title="ctrl_1x")]
    r = sl.match_samples(samples, ["a_ctrl_1_b", "a_ctrl_1x_b"])
    # 'ctrl_1' is contained in both labels: ambiguous; 'ctrl_1x' is contained in one only
    assert r[0]["label"] is None and r[0]["rule"] == "ambiguous" and r[1]["label"] == "a_ctrl_1x_b"
    r2 = sl.match_samples([dict(gsm="GSM1", title="same"), dict(gsm="GSM2", title="same")], ["same"])
    assert all(x["label"] is None and x["rule"].startswith("ambiguous") for x in r2)


# ----------------------------------------------------------------------------------------------------------------------
# end to end with a fake fetcher and synthetic files
# ----------------------------------------------------------------------------------------------------------------------
def synth_files(tmp_path: Path) -> dict:
    src = tmp_path / "src"
    src.mkdir()
    (src / "S1_RSEM.tsv.gz").write_bytes(gz(rsem_text().replace("ctl_1", "GSM1001_ctl1").replace("ctl_2", "GSM1002_ctl2").replace("trt_1", "GSM1003_trt1").replace("trt_2", "GSM1004_trt2")))
    with tarfile.open(src / "S2_RAW.tar", "w") as tf:
        for g, hdr in (("GSM2001", False), ("GSM2002", False), ("GSM2003", True), ("GSM2004", True)):
            body = ("gene\tcount\n" if hdr else "") + "ENSG1\t7654321\nENSG2\t5\nENSG3\t0\n"
            data = gz(body)
            ti = tarfile.TarInfo("%s_sample_%s.txt.gz" % (g, g[-1]))
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["gene", "ctl_a", "ctl_b", "trt_a", "trt_b"])
    ws.append(["ENSG1", 7654321, 2, 3, 4.5])
    ws.append(["ENSG2", 1, 2, 3, 2718281.828])
    wb.save(src / "S3_norm.xlsx")
    (src / "S4_anon.tsv.gz").write_bytes(gz("gene\tSample 1\tSample 2\tSample 3\tSample 4\nENSG1\t1\t2\t3\t4\nENSG2\t5\t6\t7\t8\n"))
    (src / "S5_old.xls").write_bytes(bytes.fromhex("D0CF11E0A1B11AE1") + b"\x00" * 100)
    return dict(files={"S1": ["S1_RSEM.tsv.gz"], "S2": ["S2_RAW.tar"], "S3": ["S3_norm.xlsx"], "S4": ["S4_anon.tsv.gz"], "S5": ["S5_old.xls"]}, src=src)


def synth_manifest() -> pd.DataFrame:
    rows = []
    def add(series, pair, gsms_titles):
        for arm, g, t in gsms_titles:
            rows.append(dict(pair=pair, variant="primary", series=series, arm=arm, gsm=g, title=t))
    add("S1", "P1", [("control", "GSM1001", "x ctl1"), ("control", "GSM1002", "x ctl2"), ("treated", "GSM1003", "x trt1"), ("treated", "GSM1004", "x trt2")])
    add("S2", "P2", [("control", "GSM2001", "c1"), ("control", "GSM2002", "c2"), ("treated", "GSM2003", "t1"), ("treated", "GSM2004", "t2")])
    add("S3", "P3", [("control", "GSM3001", "ctl_a"), ("control", "GSM3002", "ctl_b"), ("treated", "GSM3003", "trt_a"), ("treated", "GSM3004", "trt_b")])
    add("S4", "P4", [("control", "GSM4001", "ctl one"), ("control", "GSM4002", "ctl two"), ("treated", "GSM4003", "trt one"), ("treated", "GSM4004", "trt two")])
    m = pd.DataFrame(rows)
    m["key"] = m.pair
    return m


def fake_fetcher_for(src: Path):
    def fetcher(url, dest, cap=None):
        import shutil
        shutil.copy(src / Path(url).name, dest)
        return dict(size=dest.stat().st_size, sha256="0" * 64)
    return fetcher


def test_run_look_end_to_end_and_nothing_leaks(tmp_path):
    s = synth_files(tmp_path)
    report = sl.strip_private(sl.run_look(files=s["files"], fetcher=fake_fetcher_for(s["src"]), cache=tmp_path / "cache", manifest=synth_manifest(), hgnc=HG, sleep=0))
    md = sl.to_markdown(report)
    js = json.dumps(report)
    assert_no_values(md, js)
    by = {f["series"]: f for f in report["files"]}
    assert all("error" not in f for f in report["files"])
    # S1: columns carry GSM accessions: every sample matched by 'gsm'
    m1 = by["S1"]["matching"][0]
    assert m1["per_response"]["P1"]["all_matched"] and m1["per_response"]["P1"]["rules"] == ["gsm"]
    # S2: tar members matched by GSM; two structures (headerless and with header)
    a2 = by["S2"]["analysis"]
    assert a2["kind"] == "tar" and a2["n_members"] == 4 and by["S2"]["matching"][0]["per_response"]["P2"]["all_matched"]
    assert sorted(m["analysis"]["has_header_row"] for m in a2["members"]) == [False, False, True, True]
    # S3: titles equal the column names
    assert by["S3"]["matching"][0]["per_response"]["P3"]["all_matched"] and by["S3"]["matching"][0]["per_response"]["P3"]["rules"] == ["title"]
    # S4: anonymous columns: nothing matched, no guess
    m4 = by["S4"]["matching"][0]
    assert not m4["per_response"]["P4"]["all_matched"] and m4["per_response"]["P4"]["control_matched"] == "0/2" and m4["n_labels_matched_to_a_sample"] == 0
    # S5: legacy xls: not read
    assert by["S5"]["analysis"]["usable"] is False and "matching" in by["S5"] and by["S5"]["matching"] == []
    assert "NOT all matched" in md and "NO header row" in md and "Excel workbook" in md and "tar archive with 4 member files" in md


def test_each_file_goes_into_its_own_new_directory_and_rerun_needs_reuse(tmp_path):
    s = synth_files(tmp_path)
    files = {"S1": ["S1_RSEM.tsv.gz"], "S3": ["S3_norm.xlsx"]}
    cache = tmp_path / "cache"
    r1 = sl.run_look(files=files, fetcher=fake_fetcher_for(s["src"]), cache=cache, manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert all("error" not in f for f in r1["files"])
    assert sorted(p.name for p in cache.iterdir()) == ["S1__0", "S3__0"]
    assert [p.name for p in (cache / "S1__0").iterdir()] == ["S1_RSEM.tsv.gz"]
    r2 = sl.run_look(files=files, fetcher=fake_fetcher_for(s["src"]), cache=cache, manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert [f["error"] for f in r2["files"]] == ["FileExistsError", "FileExistsError"]                     # never reuse a directory silently
    r3 = sl.run_look(files=files, fetcher=fake_fetcher_for(s["src"]), cache=cache, manifest=synth_manifest(), hgnc=HG, reuse=True, sleep=0)
    assert all("error" not in f and f.get("reused") for f in r3["files"])


def test_two_files_of_one_series_get_two_directories(tmp_path):
    s = synth_files(tmp_path)
    (s["src"] / "S1_second.tsv.gz").write_bytes((s["src"] / "S1_RSEM.tsv.gz").read_bytes())
    cache = tmp_path / "cache"
    sl.run_look(files={"S1": ["S1_RSEM.tsv.gz", "S1_second.tsv.gz"]}, fetcher=fake_fetcher_for(s["src"]), cache=cache, manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert sorted(p.name for p in cache.iterdir()) == ["S1__0", "S1__1"]


def test_errors_are_reported_by_type_only(tmp_path, monkeypatch):
    s = synth_files(tmp_path)

    def exploding(path, *a, **k):
        raise ValueError("could not convert string to float: '7654321.3.14159265'")

    monkeypatch.setattr(sl, "analyse_file", exploding)
    rep = sl.run_look(files={"S1": ["S1_RSEM.tsv.gz"]}, fetcher=fake_fetcher_for(s["src"]), cache=tmp_path / "c", manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert rep["files"][0]["error"] == "ValueError"
    md = sl.to_markdown(rep)
    assert "details withheld" in md
    assert_no_values(md, json.dumps(rep))


def test_a_corrupt_xlsx_is_an_error_type_not_a_message(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    (src / "bad.xlsx").write_bytes(b"PK\x03\x04" + b"SENTINEL 7654321 3.14159265" * 20)
    rep = sl.run_look(files={"S": ["bad.xlsx"]}, fetcher=fake_fetcher_for(src), cache=tmp_path / "c", manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert set(rep["files"][0]) >= {"error"} and rep["files"][0]["error"] in ("BadZipFile", "InvalidFileException", "KeyError", "ValueError", "OSError")
    assert_no_values(sl.to_markdown(rep), json.dumps(rep))


def test_files_above_the_size_cap_are_not_read(tmp_path, monkeypatch):
    s = synth_files(tmp_path)
    monkeypatch.setattr(sl, "MAX_FILE_BYTES", 50)
    rep = sl.run_look(files={"S1": ["S1_RSEM.tsv.gz"]}, fetcher=fake_fetcher_for(s["src"]), cache=tmp_path / "c", manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert rep["files"][0]["error"] == "TooLarge"
    monkeypatch.setattr(sl, "MAX_FILE_BYTES", 100 << 20)
    monkeypatch.setattr(sl, "MAX_TOTAL_BYTES", 10)
    rep = sl.run_look(files={"S1": ["S1_RSEM.tsv.gz"]}, fetcher=fake_fetcher_for(s["src"]), cache=tmp_path / "c2", manifest=synth_manifest(), hgnc=HG, sleep=0)
    assert rep["files"][0]["error"] == "TooLarge"


class _FakeResp:
    def __init__(self, body: bytes, clen=None, status=200):
        self._b, self.status_code = body, status
        self.headers = {"Content-Length": str(len(body) if clen is None else clen)}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError("http %d" % self.status_code)

    def iter_content(self, n):
        for i in range(0, len(self._b), n):
            yield self._b[i:i + n]

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def test_fetch_file_streams_hashes_and_enforces_the_cap(tmp_path, monkeypatch):
    import hashlib
    import requests
    body = b"abc" * 1000
    monkeypatch.setattr(requests, "get", lambda *a, **k: _FakeResp(body))
    d = tmp_path / "d"
    d.mkdir()
    out = sl.fetch_file("https://example.org/x", d / "x", cap=10_000)
    assert out == dict(size=3000, sha256=hashlib.sha256(body).hexdigest()) and (d / "x").read_bytes() == body
    monkeypatch.setattr(requests, "get", lambda *a, **k: _FakeResp(body, clen=10 ** 9))
    with pytest.raises(sl.TooLarge):
        sl.fetch_file("https://example.org/x", d / "y", cap=10_000)
    monkeypatch.setattr(requests, "get", lambda *a, **k: _FakeResp(body, clen=0))             # no announced size: the running count stops it
    with pytest.raises(sl.TooLarge):
        sl.fetch_file("https://example.org/x", d / "z", cap=1000)


def test_listing_parser_reads_names_and_sizes(monkeypatch):
    import requests
    html = ('<html><title>Index of /geo/series/GSE327nnn/GSE327924/suppl</title><pre>Name  Last modified  Size  <hr>'
            '<a href="/geo/series/GSE327nnn/GSE327924/">Parent Directory</a>   -\n'
            '<a href="GSE327924_RSEM.tsv.gz">GSE327924_RSEM.tsv.gz</a>        2026-04-13 14:24  1.4M\n'
            '<a href="filelist.txt">filelist.txt</a>        2024-10-24 11:28  579\n</pre></html>')

    class R:
        text = html

        def raise_for_status(self):
            pass
    monkeypatch.setattr(requests, "get", lambda *a, **k: R())
    rows = sl.listing("GSE327924")
    assert [(r["name"], r["size_text"]) for r in rows] == [("GSE327924_RSEM.tsv.gz", "1.4M"), ("filelist.txt", "579")]
    assert rows[0]["approx_bytes"] == int(1.4 * (1 << 20)) and rows[1]["approx_bytes"] == 579


def test_the_catalogue_file_list_and_manifest_agree():
    m = sl.load_manifest()
    for series in sl.FILES:
        assert series in set(m.series), series
    prim = m[m.variant == "primary"]
    assert set(sl.FILES) <= set(prim.series) | set(m.series)
    assert sorted(sl.FILES) == ["GSE120176", "GSE137697", "GSE190711", "GSE266999", "GSE299493", "GSE319513", "GSE327924"]
    assert sum(len(v) for v in sl.FILES.values()) == 9 and sl.MAX_FILE_BYTES <= (100 << 20)
    assert all(n.startswith(s + "_") for s, ns in sl.FILES.items() for n in ns)


def test_script_text_has_no_unfiltered_print_of_data():
    """Static check: the only print calls are in cmd_list and cmd_look, which print the markdown report or listing names."""
    import ast
    tree = ast.parse(SCRIPT.read_text())
    where = {fn.name for fn in ast.walk(tree) if isinstance(fn, ast.FunctionDef)
             for n in ast.walk(fn) if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "print"}
    assert where <= {"cmd_list", "cmd_look"}


# ----------------------------------------------------------------------------------------------------------------------
# added after the first real look: ID column choice, composites, other text columns, description matching, grouped members
# ----------------------------------------------------------------------------------------------------------------------
def test_id_shape_turns_letters_into_a_and_digits_into_d_in_that_order():
    assert sl.id_shape("ENSG00000223972.5,DDX11L1,transcribed_unprocessed_pseudogene") == "ad.d,adad,a_a_a"
    assert sl.id_shape("85-3_1") == "d-d_d" and sl.id_shape("MB_01_S1_001") == "a_d_ad_d" and sl.id_shape("-") == "-"


def test_value_column_first_and_symbol_second_picks_the_symbol_as_the_id_column():
    txt = "DMSO rep1\tSymbol\n7654321\tTSPAN6\n5\tTNMD\n0\tDPM1\n12\tSCYL3\n"
    t = sl.analyse_text_table(txt.encode(), *HG)
    assert t["usable"] and t["id_column_index"] == 1 and t["id_column_label"] == "Symbol"
    assert t["first_column_ids"]["hgnc_approved_symbol"] == 1.0
    assert t["numeric_profile"]["n_numeric"] == 1 and t["numeric_profile"]["n_all_whole_numbers"] == 1 and t["numeric_profile"]["non_numeric_columns"] == []
    assert_no_values(t)


def test_comma_separated_composites_count_as_containing_a_symbol():
    txt = "id\ta\tb\nENSG00000000003.14,TSPAN6,protein_coding\t1\t2\nENSG00000000005.6,TNMD,protein_coding\t3\t4\n"
    ids = sl.analyse_text_table(txt.encode(), *HG)["first_column_ids"]
    assert ids["some_token_is_hgnc_symbol"] == 1.0 and ids["hgnc_approved_symbol"] == 0.0
    assert sorted(x[0] for x in ids["shapes_top"]) == ["ad.d,a,a_a", "ad.d,ad,a_a"]          # TSPAN6 has a digit, TNMD has none


def test_other_text_columns_are_profiled_next_to_the_id_column():
    txt = "gene_id\tGeneName\ts1\ts2\nENSG00000000003.14\tTSPAN6\t1.5\t2.5\nENSG00000000005.6\tTNMD\t3\t4\nENSG00000000419.12\tOLDNAME1\t5\t6\n"
    t = sl.analyse_text_table(txt.encode(), *HG)
    assert t["id_column_index"] == 0 and t["first_column_ids"]["ensembl_gene_versioned"] == 1.0
    oc = t["other_text_columns"]
    assert len(oc) == 1 and oc[0]["index"] == 1 and oc[0]["label"] == "GeneName"
    assert oc[0]["hgnc_approved_symbol"] == 0.67 and oc[0]["hgnc_approved_or_previous"] == 1.0
    md = "\n".join(sl._table_md(t))
    assert "other text column (index 1, named GeneName)" in md and "ID column (index 0, named gene_id)" in md
    assert_no_values(t, md)


def test_description_matches_a_library_name_but_only_when_the_title_does_not():
    samples = [dict(gsm="GSM9001", title="8505c_vehicle_1", description="Library name: MB_01_S1_001"),
               dict(gsm="GSM9002", title="8505c_vehicle_2", description="Library name: MB_02_S2_001"),
               dict(gsm="GSM9003", title="8505c_drug_1", description="Library name: MB_10_S10_001")]
    labels = ["gene_id", "GeneName", "MB_01_S1_001", "MB_02_S2_001", "MB_10_S10_001", "MB_11_S11_001"]
    r = sl.match_samples(samples, labels)
    assert [(x["label"], x["rule"]) for x in r] == [("MB_01_S1_001", "description"), ("MB_02_S2_001", "description"), ("MB_10_S10_001", "description")]
    # a short code in the description (CAL62-0E-1) against a longer column name (Cal62_0E_1 TPM): the description sits inside the label
    s2 = [dict(gsm="GSM1", title="CAL62 cells,DMSO,48h,rep1", description="CAL62-0E-1"), dict(gsm="GSM2", title="CAL62 cells,Erianin 50nM,48h,rep1", description="CAL62-50E-1")]
    r2 = sl.match_samples(s2, ["Ensemble", "Cal62_0E_1 TPM", "Cal62_50E_1 TPM"])
    assert [(x["label"], x["rule"]) for x in r2] == [("Cal62_0E_1 TPM", "description-contains"), ("Cal62_50E_1 TPM", "description-contains")]
    # two description lines (GEO's 'Library name: Sample1' and the study's own code): each is tried, the code finds the column
    s2b = [dict(gsm="GSM1", title="CAL62 cells,DMSO,48h,rep1", description="Library name: Sample1 | CAL62-0E-1")]
    assert sl.match_samples(s2b, ["Ensemble", "Cal62_0E_1 TPM", "Cal62_50E_1 TPM"])[0]["label"] == "Cal62_0E_1 TPM"
    # the title rule still wins when both would work, and a description that fits two labels is ambiguous
    s3 = [dict(gsm="GSM1", title="ctl_a", description="Library name: ctl_a")]
    assert sl.match_samples(s3, ["ctl_a", "x"])[0]["rule"] == "title"
    s4 = [dict(gsm="GSM1", title="zzz", description="sample abc123")]             # 'abc123' and 'eabc123' both sit inside 'sampleabc123'
    r4 = sl.match_samples(s4, ["abc123", "eabc123"])
    assert r4[0]["label"] is None and r4[0]["rule"] == "ambiguous"
    r5 = sl.match_samples(s4, ["abc123", "other"])                                # one label fits: matched
    assert r5[0]["label"] == "abc123" and r5[0]["rule"] == "description-contains"
    # an exact description beats a longer label that merely contains it (Sample 1 versus Sample 10)
    s6 = [dict(gsm="GSM1", title="x1", description="Library name: Sample 10")]
    r6 = sl.match_samples(s6, ["Sample 1", "Sample 10"])
    assert r6[0]["label"] == "Sample 10" and r6[0]["rule"] == "description"
    s7 = [dict(gsm="GSM1", title="x1", description="Library name: Sample 1"), dict(gsm="GSM2", title="x2", description="Library name: Sample 10")]
    assert [x["label"] for x in sl.match_samples(s7, ["Sample 1", "Sample 10"])] == ["Sample 1", "Sample 10"]


def test_a_missing_description_never_matches_anything():
    r = sl.match_samples([dict(gsm="GSM1", title="zzz")], ["MB_01_S1_001", "x"])
    assert r[0]["label"] is None and r[0]["rule"] == "none"
    r = sl.match_samples([dict(gsm="GSM1", title="zzz", description="")], ["MB_01_S1_001", "x"])
    assert r[0]["label"] is None


def test_tar_members_with_one_structure_are_listed_with_their_own_column_names():
    s = synth_files(Path(__import__("tempfile").mkdtemp()))
    report = sl.strip_private(sl.run_look(files={"S2": s["files"]["S2"]}, fetcher=fake_fetcher_for(s["src"]), cache=Path(__import__("tempfile").mkdtemp()) / "c",
                                          manifest=synth_manifest(), hgnc=HG, sleep=0))
    md = sl.to_markdown(report)
    assert md.count("GSM2001_sample_1.txt.gz (") == 1 and "columns: " in md and "share one structure" in md
    assert_no_values(md, json.dumps(report))
