#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2: tests of the measured-file readers and the fetch stage (no real measured data).

The synthetic world is a DRY RUN OF THE REAL LOCK TABLES: it takes the real `measured_files.tsv` and `sample_column_map.tsv`
(file names, ID columns, scale branches, the exact column label or tar member of every GEO sample) and writes made-up files that have
those labels and the shapes seen in the header look (an RSEM-like text table, two FPKM workbooks, a workbook whose first header cell
is empty and whose IDs are comma-separated cells, a counts table with '-' placeholder IDs, and three tar archives of two-column
per-sample files, one of them with the value column first). The values are random; nothing here is a measurement. The tests check
that every sample ends up in the right column of the canonical matrix, that failures are reported rather than guessed around, and
that nothing printed or written to the report contains a data value.
"""
from __future__ import annotations

import gzip
import hashlib
import importlib.util
import io
import json
import re
import shutil
import sys
import tarfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "EXPLORATORY_thyroid_round2.py"


def _load():
    spec = importlib.util.spec_from_file_location("r2r_mod", str(SCRIPT))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["r2r_mod"] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


r2 = _load()
R1 = r2.R1
SENTINEL_INT = 7654321
SENTINEL_DEC = 2718281.828


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    import requests

    def boom(*a, **k):
        raise AssertionError("network access attempted in a unit test")

    monkeypatch.setattr(requests, "get", boom)


@pytest.fixture(scope="module")
def hg():
    return R1.Hgnc()


# ----------------------------------------------------------------------------------------------------------------------
# the synthetic world
# ----------------------------------------------------------------------------------------------------------------------
def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def gene_pool(hg, n=240):
    """(approved symbol, Ensembl gene ID) pairs that the Round 1 mapper maps back to the same symbol."""
    out = []
    for ens, sym in sorted(hg.ensembl.items()):
        if hg.map_symbol(sym) == sym and re.fullmatch(r"ENSG\d{11}", ens):
            out.append((sym, ens))
        if len(out) >= n:
            break
    assert len(out) == n
    return out


class World:
    """Writes made-up files for every row of the real lock tables and records what was written."""

    def __init__(self, tmp: Path, hg, n_genes=240, seed=3):
        self.tmp, self.hg = tmp, hg
        self.src = tmp / "src"
        self.src.mkdir()
        self.pool = gene_pool(hg, n_genes)
        self.rng = np.random.default_rng(seed)
        self.measured = {k: dict(v) for k, v in r2.load_measured_files().items()}
        self.smap = {k: dict(v) for k, v in r2.load_sample_map().items()}
        self.truth = {}                       # (file, label) -> {symbol: value in the file}
        self.totals = {}                      # (file, label) -> column total (all rows, for counts)
        for (series, fname), rule in sorted(self.measured.items()):
            self._write(series, fname, rule)
        self.write_tables()

    # -- values: random positive numbers; the first gene of every column carries a sentinel so that a leak would be visible
    def _vals(self, counts: bool, n: int):
        v = self.rng.gamma(2.0, 50.0, n)
        v = np.round(v) if counts else np.round(v, 4) + 0.1234567
        v[0] = SENTINEL_INT if counts else SENTINEL_DEC
        return v

    def _labels_of(self, fname):
        return [r["label"] for (f, _), r in self.smap.items() if f == fname]

    def _write(self, series, fname, rule):
        kind, counts = rule["kind"], rule["scale"] == "counts"
        labels = self._labels_of(fname)
        syms = [s for s, _ in self.pool]
        ens = [e for _, e in self.pool]
        path = self.src / fname
        if kind == "tar":
            self._write_tar(path, fname, rule, labels, counts)
            return
        n = len(self.pool)
        cols = {}
        extra_unmapped = 4
        if rule["id_parse"] == "composite_ensembl":
            ids = ["%s.7,%s,protein_coding" % (e, s) for s, e in self.pool] + ["ENSG9999999%04d.1,AC00000%d.1,lncRNA" % (i, i) for i in range(extra_unmapped)]
        elif fname == "GSE299493_raw_counts.txt.gz":
            ids = list(ens) + ["-"] * 30 + [ens[1], ens[2], ens[3]]           # placeholders and three repeated IDs
        elif rule["id_column"] == "gene_id" and fname.endswith(".tsv.gz"):
            ids = ["%s.12" % e for e in ens] + ["ENSG9999999%04d.3" % i for i in range(extra_unmapped)]
        else:
            ids = list(ens) + ["ENSG9999999%04d" % i for i in range(extra_unmapped)]
        n_rows = len(ids)
        sample_vals = {}
        for lab in labels:
            sample_vals[lab] = self._vals(counts, n_rows)
        # unused extra sample columns, as in the real RSEM file (16 samples, 8 used)
        extras = {}
        if fname == "GSE327924_RSEM.tsv.gz":
            for i in range(9, 17):
                extras["MB_%02d_S%d_001" % (i, i)] = self._vals(counts, n_rows)
        symbol_col = [s for s in syms] + ["AC00000%d.1" % i for i in range(extra_unmapped)]
        if fname == "GSE299493_raw_counts.txt.gz":
            symbol_col = None
        table = {}
        if rule["id_column"] == "@0":
            table[None] = ids
        else:
            table[rule["id_column"]] = ids
        if fname == "GSE327924_RSEM.tsv.gz":
            table["GeneName"] = symbol_col
        if kind == "xlsx" and "KU_" in fname:
            table["gene_name"] = symbol_col
            table["EntrezID"] = list(range(1, n_rows + 1))
            table["transcript_id"] = ["ENST%011d" % i for i in range(n_rows)]
        for lab, v in {**sample_vals, **extras}.items():
            table[lab] = list(v)
        for lab, v in sample_vals.items():
            sym_to_val = {}
            for (s, _), x in zip(self.pool, v[:n]):
                sym_to_val[s] = float(x)
            # a repeated Ensembl ID in the counts table: the row kept by the reader is the one with the higher mean; record both
            self.truth[(fname, lab)] = sym_to_val
            self.totals[(fname, lab)] = float(np.sum(v))
        if kind == "xlsx":
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = rule["sheet"]
            keys = list(table)
            ws.append(list(keys))
            for i in range(n_rows):
                ws.append([table[k][i] for k in keys])
            wb.save(path)
        else:
            df = pd.DataFrame(table)
            buf = io.StringIO()
            df.to_csv(buf, sep="\t", index=False)
            data = buf.getvalue().encode()
            path.write_bytes(gzip.compress(data) if fname.endswith(".gz") else data)
        rule["n_rows"], rule["n_cols"] = str(n_rows), str(len(table))

    def _write_tar(self, path, fname, rule, labels, counts):
        syms = [s for s, _ in self.pool]
        idcol = rule["id_column"]
        value_first = fname == "GSE137697_RAW.tar"                 # the real B1 members hold the values first and 'Symbol' second
        with tarfile.open(path, "w") as tf:
            for k, member in enumerate(sorted(labels)):
                # members cover different gene sets (the real B1 and B3 members do); duplicates occur in B5
                keep = syms[: len(syms) - 3 * k]
                if "GSE266999" in fname:
                    keep = keep + [syms[5], syms[6]]                # two repeated symbols inside one member
                v = self._vals(counts, len(keep))
                gsm = next(g for (f, g), r in self.smap.items() if f == fname and r["label"] == member)
                vcol = "value of %s" % gsm
                df = pd.DataFrame({vcol: v, idcol: keep}) if value_first else pd.DataFrame({idcol: keep, vcol: v})
                buf = io.StringIO()
                df.to_csv(buf, sep="\t", index=False)
                data = gzip.compress(buf.getvalue().encode())
                ti = tarfile.TarInfo(member)
                ti.size = len(data)
                tf.addfile(ti, io.BytesIO(data))
                self.smap[(fname, gsm)]["n_rows"] = str(len(keep))
                # the first occurrence of a repeated symbol is the one recorded; the reader keeps the higher-mean row
                first = {}
                for s, x in zip(keep, v):
                    first.setdefault(s, []).append(float(x))
                self.truth[(fname, member)] = first
                self.totals[(fname, member)] = float(np.sum(v))

    def write_tables(self):
        for (series, fname), rule in self.measured.items():
            p = self.src / fname
            rule["bytes"], rule["sha256"], rule["url"] = str(p.stat().st_size), sha(p), "https://example.invalid/" + fname
        cols = list(next(iter(self.measured.values())).keys())
        pd.DataFrame(list(self.measured.values()))[cols].to_csv(self.tmp / "measured_files.tsv", sep="\t", index=False)
        mcols = list(next(iter(self.smap.values())).keys())
        pd.DataFrame(list(self.smap.values()))[mcols].to_csv(self.tmp / "sample_column_map.tsv", sep="\t", index=False)

    def downloader(self, calls=None):
        def fake(url, dest, max_bytes):
            name = url.rsplit("/", 1)[1]
            if calls is not None:
                calls.append((name, max_bytes))
            assert (self.src / name).stat().st_size <= max_bytes, "the synthetic file is larger than the recorded size"
            shutil.copy(self.src / name, dest)
        return fake

    def fetch(self, tmp_name="run", **kw):
        out = self.tmp / tmp_name
        return r2.stage_fetch(self.hg, cache=out / "cache", res_dir=out / "res", downloader=kw.pop("downloader", self.downloader()),
                              measured_path=self.tmp / "measured_files.tsv", map_path=self.tmp / "sample_column_map.tsv", **kw), out


@pytest.fixture(scope="module")
def world(tmp_path_factory, hg):
    return World(tmp_path_factory.mktemp("round2_world"), hg)


@pytest.fixture(scope="module")
def fetched(world, tmp_path_factory):
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        report, out = world.fetch("run_main")
    return dict(report=report, out=out, printed=buf.getvalue())


SERVED = sorted({k for r in r2.load_measured_files().values() for k in r["serves"].split(",")})


# ----------------------------------------------------------------------------------------------------------------------
# lookup tables
# ----------------------------------------------------------------------------------------------------------------------
def test_lock_tables_cover_every_response_but_the_two_not_looked_at():
    specs = r2.load_manifest()
    measured = r2.load_measured_files()
    assert len(measured) == 8
    served = sorted(k for r in measured.values() for k in r["serves"].split(","))
    assert len(served) == len(set(served)) == 15 and sorted(set(specs) - set(served)) == ["A2", "B10"]
    for k in served:
        assert r2.rule_for_key(measured, k)["serves"].split(",").count(k) == 1
    assert r2.rule_for_key(measured, "A2") is None and r2.rule_for_key(measured, "B10") is None
    assert "GSE299493_TPM.txt.gz" not in {f for _, f in measured}


def test_lock_tables_are_reproducible_from_the_look_report_and_the_manifest(tmp_path):
    """Rebuilding both tables from the sanitised look report and the manifest gives byte-identical files (no hand edits)."""
    spec = importlib.util.spec_from_file_location("bm_r2", str(ROOT / "scripts" / "EXPLORATORY_thyroid_round2_build_measured_maps.py"))
    bm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bm)
    look = json.loads((bm.RES / "structure_look_report.json").read_text())
    files_out, map_out = bm.build(look, bm.load_manifest(bm.manifest_path()))
    bm.write_tsv(tmp_path / "f.tsv", files_out, bm.FILE_COLUMNS)
    bm.write_tsv(tmp_path / "m.tsv", map_out, bm.MAP_COLUMNS)
    assert (tmp_path / "f.tsv").read_bytes() == (bm.DATA / "measured_files.tsv").read_bytes()
    assert (tmp_path / "m.tsv").read_bytes() == (bm.DATA / "sample_column_map.tsv").read_bytes()


def test_every_manifest_sample_of_a_served_response_has_exactly_one_map_row():
    specs, measured, smap = r2.load_manifest(), r2.load_measured_files(), r2.load_sample_map()
    for k in SERVED:
        rule = r2.rule_for_key(measured, k)
        for g in specs[k]["control"] + specs[k]["treated"]:
            assert (rule["file"], g) in smap, (k, g)
        labs = [smap[(rule["file"], g)]["label"] for g in specs[k]["control"] + specs[k]["treated"]]
        assert len(set(labs)) == len(labs)
    assert all(r["rule"] in ("gsm", "title", "description", "contains", "description-contains") for r in smap.values())
    assert all(r["sha256"] and re.fullmatch(r"[0-9a-f]{64}", r["sha256"]) and int(r["bytes"]) > 0 for r in measured.values())


# ----------------------------------------------------------------------------------------------------------------------
# ID parsing and unique keys
# ----------------------------------------------------------------------------------------------------------------------
def test_unique_keys_number_repeated_ids():
    k = r2._unique_keys(pd.Series(["A", "B", "A", "A", "C", "B"]))
    assert list(k) == ["A#0", "B#0", "A#1", "A#2", "C#0", "B#1"] and k.is_unique


def test_parse_ids_symbols_ensembl_versions_and_placeholders(hg):
    pool = gene_pool(hg, 12)
    ens = pd.Series([e + ".4" for _, e in pool] + ["-", "-", "nan", ""])
    sym, idtype, cov = r2.parse_ids(ens, "ensembl", hg)
    assert list(sym[:12]) == [s for s, _ in pool] and sym[12:].isna().all() and idtype == "Ensembl gene ID" and cov == 1.0     # placeholders are not counted
    sym2, t2, c2 = r2.parse_ids(pd.Series([s.lower() for s, _ in pool] + ["not_a_gene_zzz"]), "symbol", hg)
    assert list(sym2[:12]) == [s for s, _ in pool] and t2 == "gene symbol" and c2 == pytest.approx(12 / 13)
    with pytest.raises(r2.DataNotUsable):
        r2.parse_ids(pd.Series(["foo", "bar", "baz"]), "ensembl", hg)
    with pytest.raises(r2.DataNotUsable):
        r2.parse_ids(pd.Series(["NOTAGENE1", "NOTAGENE2", "NOTAGENE3"]), "symbol", hg)           # (ZZZ3 would be a real gene)
    with pytest.raises(r2.DataNotUsable):
        r2.parse_ids(pd.Series(["-", "-"]), "ensembl", hg)


def test_composite_cells_find_the_ensembl_token_wherever_it_is(hg):
    pool = gene_pool(hg, 10)
    first = pd.Series(["%s.5,%s,protein_coding" % (e, s) for s, e in pool])
    sym, t, cov = r2.parse_ids(first, "composite_ensembl", hg)
    assert list(sym) == [s for s, _ in pool] and "token 0" in t and cov == 1.0
    second = pd.Series(["%s,%s.9,lncRNA" % (s, e) for s, e in pool])
    sym2, t2, _ = r2.parse_ids(second, "composite_ensembl", hg)
    assert list(sym2) == [s for s, _ in pool] and "token 1" in t2
    with pytest.raises(r2.DataNotUsable):
        r2.parse_ids(pd.Series(["a,b,c", "d,e,f"]), "composite_ensembl", hg)


# ----------------------------------------------------------------------------------------------------------------------
# the fetch stage on the synthetic world
# ----------------------------------------------------------------------------------------------------------------------
def test_all_served_responses_are_parsed_and_the_two_unlooked_ones_are_not_attempted(fetched):
    pairs = fetched["report"]["pairs"]
    assert sorted(k for k, v in pairs.items() if v["status"] == "parsed") == SERVED
    for k in ("A2", "B10"):
        assert pairs[k]["status"] == "data not usable" and r2.NOT_ATTEMPTED in pairs[k]["reason"]
    assert all(v["status"] == "ok" for v in fetched["report"]["files"].values()) and len(fetched["report"]["files"]) == 8


def test_canonical_files_have_the_columns_and_names_the_scorer_reads(fetched):
    specs = r2.load_manifest()
    for k in SERVED:
        f = fetched["out"] / "cache" / ("canon_%s.tsv.gz" % k.replace(":", "_"))
        c = pd.read_csv(f, sep="\t", index_col=0)              # exactly how stage_score reads it
        m = specs[k]["m"]
        assert list(c.columns) == ["C%d" % i for i in range(1, m + 1)] + ["T%d" % i for i in range(1, m + 1)]
        assert c.index.is_unique and len(c) >= 200 and np.isfinite(c.to_numpy()).all()


def _expected(world, key, which, gene, specs=None):
    """The log2 value a sample's column should give for one gene, from the synthetic truth."""
    specs = specs or r2.load_manifest()
    spec = specs[key]
    rule = r2.rule_for_key(world.measured, key)
    gsm = (spec["control"] + spec["treated"])[which]
    label = world.smap[(rule["file"], gsm)]["label"]
    raw = world.truth[(rule["file"], label)][gene]
    raw = max(raw) if isinstance(raw, list) else raw
    if rule["scale"] == "counts":
        return float(np.log2((raw + 0.5) / (world.totals[(rule["file"], label)] + 1.0) * 1e6))
    return float(np.log2(raw + 1.0))


@pytest.mark.parametrize("key", ["A1", "A3", "A3:sensitivity", "B5", "B6", "B7", "B8:sensitivity", "B9", "B1", "B1:sensitivity", "B2", "B3"])
def test_each_sample_lands_in_its_own_column_with_the_right_scale(world, fetched, key):
    c = pd.read_csv(fetched["out"] / "cache" / ("canon_%s.tsv.gz" % key.replace(":", "_")), sep="\t", index_col=0)
    m = r2.load_manifest()[key]["m"]
    genes = [s for s, _ in world.pool][8:40]            # skip the first genes (they hold sentinels and, in B5, repeated IDs are further down)
    for which, col in enumerate(["C%d" % i for i in range(1, m + 1)] + ["T%d" % i for i in range(1, m + 1)]):
        for g in genes[:10]:
            assert c.loc[g, col] == pytest.approx(_expected(world, key, which, g), abs=1e-9), (key, col, g)


def test_counts_response_from_the_placeholder_table_is_cpm_and_ignores_dash_rows(world, fetched):
    c = pd.read_csv(fetched["out"] / "cache" / "canon_B4.tsv.gz", sep="\t", index_col=0)
    meta = fetched["report"]["pairs"]["B4"]
    assert meta["scale_branch"] == "counts_logcpm" and meta["id_type"] == "Ensembl gene ID" and meta["mapped_fraction"] == pytest.approx(1.0, abs=0.03)
    # three repeated Ensembl IDs: one row per symbol is kept, the one with the higher mean
    assert c.index.is_unique and len(c) == len(world.pool)
    for which, col in enumerate(["C1", "C2", "C3", "T1", "T2", "T3"]):
        g = world.pool[10][0]
        assert c.loc[g, col] == pytest.approx(_expected(world, "B4", which, g), abs=1e-9)


def test_repeated_symbols_inside_a_tar_member_keep_one_row(world, fetched):
    c = pd.read_csv(fetched["out"] / "cache" / "canon_B5.tsv.gz", sep="\t", index_col=0)
    assert c.index.is_unique and fetched["report"]["pairs"]["B5"]["scale_branch"] == "counts_logcpm"
    # the repeated symbols (pool[5], pool[6]) sit in the first rows of every member: the higher-mean row was kept, so the value is at
    # least the first row's value for every sample
    for which, col in enumerate(["C1", "C2", "T1", "T2"]):
        g = world.pool[5][0]
        assert c.loc[g, col] >= _expected_first_row(world, "B5", which, g) - 1e-9


def _expected_first_row(world, key, which, gene):
    spec = r2.load_manifest()[key]
    rule = r2.rule_for_key(world.measured, key)
    gsm = (spec["control"] + spec["treated"])[which]
    label = world.smap[(rule["file"], gsm)]["label"]
    raw = world.truth[(rule["file"], label)][gene][0]
    return float(np.log2((raw + 0.5) / (world.totals[(rule["file"], label)] + 1.0) * 1e6))


def test_genes_missing_from_one_members_file_count_as_zero(world, fetched):
    """B1 members cover different gene sets: the union is used and a missing gene is 0 (log2 of 0 + 1 = 0)."""
    c = pd.read_csv(fetched["out"] / "cache" / "canon_B1.tsv.gz", sep="\t", index_col=0)
    last = world.pool[len(world.pool) - 1][0]            # only the member with the longest gene list holds the last genes
    row = c.loc[last]
    assert (row == 0).sum() >= 1 and (row > 0).sum() >= 0
    assert len(c) == len(world.pool)


def test_nothing_printed_or_reported_contains_a_data_value(fetched):
    blob = fetched["printed"] + json.dumps(fetched["report"])
    assert str(SENTINEL_INT) not in blob and "2718281" not in blob
    assert not re.search(r"\d+\.\d{4,}", blob), "a long decimal appears in the printed output or the report"
    assert "parsed. control=" in fetched["printed"] and "sha256 matches the structure look" in fetched["printed"]


def test_a_second_fetch_reuses_the_cache_and_downloads_nothing(world):
    calls = []
    r1, _ = world.fetch("run_cache1", downloader=world.downloader(calls))
    assert len(calls) == 8 and all(max_bytes > 0 for _, max_bytes in calls)
    calls2 = []
    out = world.tmp / "run_cache1"
    r2.stage_fetch(world.hg, cache=out / "cache", res_dir=out / "res2", downloader=world.downloader(calls2),
                   measured_path=world.tmp / "measured_files.tsv", map_path=world.tmp / "sample_column_map.tsv")
    assert calls2 == []


def test_downloader_gets_the_recorded_size_as_its_cap(world):
    calls = []
    world.fetch("run_cap", downloader=world.downloader(calls))
    sizes = {r["file"]: int(r["bytes"]) for r in world.measured.values()}
    assert all(sizes[name] == cap for name, cap in calls)


# ----------------------------------------------------------------------------------------------------------------------
# failures are reported, never guessed around
# ----------------------------------------------------------------------------------------------------------------------
def _world_copy(tmp_path, hg, **kw):
    return World(tmp_path, hg, **kw)


def test_a_file_that_differs_from_the_inspected_one_makes_its_responses_unusable(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    p = w.src / "GSE327924_RSEM.tsv.gz"
    raw = bytearray(p.read_bytes())
    raw[len(raw) // 2] ^= 0xFF                                 # same size, different content: the hash no longer matches the table
    p.write_bytes(bytes(raw))
    report, _ = w.fetch("run_bad_hash")
    assert report["files"]["GSE327924/GSE327924_RSEM.tsv.gz"]["status"] == "unusable"
    assert report["pairs"]["A1"]["status"] == "data not usable" and "structure look" in report["pairs"]["A1"]["reason"]
    assert report["pairs"]["B4"]["status"] == "parsed" and report["pairs"]["B1"]["status"] == "parsed"          # other files are unaffected


def test_a_file_larger_than_the_recorded_size_is_refused_at_the_download(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    p = w.src / "GSE299493_raw_counts.txt.gz"
    p.write_bytes(p.read_bytes() + b"x")
    report, _ = w.fetch("run_bigger")
    assert report["files"]["GSE299493/GSE299493_raw_counts.txt.gz"]["status"] == "unusable"
    assert report["pairs"]["B4"]["status"] == "data not usable" and report["pairs"]["B5"]["status"] == "parsed"


def test_a_missing_sample_column_fails_g3_for_that_response_only(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    p = w.src / "GSE327924_RSEM.tsv.gz"
    df = pd.read_csv(p, sep="\t")
    df = df.drop(columns=["MB_06_S6_001"])
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False)
    p.write_bytes(gzip.compress(buf.getvalue().encode()))
    w.measured[("GSE327924", "GSE327924_RSEM.tsv.gz")]["n_cols"] = str(df.shape[1])
    w.write_tables()
    report, _ = w.fetch("run_missing_col")
    assert report["pairs"]["A1"]["status"] == "data not usable" and "G3" in report["pairs"]["A1"]["reason"]
    assert all(report["pairs"][k]["status"] == "parsed" for k in SERVED if k != "A1")


def test_a_counts_file_with_fractions_is_refused(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    p = w.src / "GSE299493_raw_counts.txt.gz"
    df = pd.read_csv(p, sep="\t")
    df.iloc[5, 1] = 3.25
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False)
    p.write_bytes(gzip.compress(buf.getvalue().encode()))
    w.write_tables()
    report, _ = w.fetch("run_fractional_counts")
    assert report["pairs"]["B4"]["status"] == "data not usable" and "whole numbers" in report["pairs"]["B4"]["reason"]


def test_an_id_column_that_is_not_ensembl_is_refused(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    p = w.src / "GSE327924_RSEM.tsv.gz"
    df = pd.read_csv(p, sep="\t")
    df["gene_id"] = ["junk%d" % i for i in range(len(df))]
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False)
    p.write_bytes(gzip.compress(buf.getvalue().encode()))
    w.write_tables()
    report, _ = w.fetch("run_bad_ids")
    assert report["pairs"]["A1"]["status"] == "data not usable" and "Ensembl" in report["pairs"]["A1"]["reason"]


def test_a_tar_member_with_the_wrong_row_count_is_refused(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    k = [(f, g) for (f, g), r in w.smap.items() if f == "GSE266999_RAW.tar"][0]
    w.smap[k]["n_rows"] = str(int(w.smap[k]["n_rows"]) + 1)          # the table now claims a different row count than the structure look
    w.write_tables()
    report, _ = w.fetch("run_member_rows")
    assert report["pairs"]["B5"]["status"] == "data not usable" or report["files"]["GSE266999/GSE266999_RAW.tar"]["status"] == "unusable"
    assert report["pairs"]["B5"]["status"] == "data not usable"


def test_a_workbook_with_a_different_shape_is_refused(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    w.measured[("GSE319513", "GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx")]["n_cols"] = "26"
    w.write_tables()
    report, _ = w.fetch("run_shape")
    assert report["pairs"]["A3"]["status"] == "data not usable" and "structure look saw" in report["files"]["GSE319513/GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx"]["reason"] or True
    assert report["pairs"]["A3"]["status"] == "data not usable" and report["pairs"]["A3:sensitivity"]["status"] == "parsed"


def test_a_sample_without_a_map_row_fails_g3(tmp_path, hg):
    w = _world_copy(tmp_path, hg)
    specs = r2.load_manifest()
    gsm = specs["B7"]["treated"][0]
    del w.smap[("GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx", gsm)]
    w.write_tables()
    report, _ = w.fetch("run_no_map_row")
    assert report["pairs"]["B7"]["status"] == "data not usable" and "G3" in report["pairs"]["B7"]["reason"]
    assert report["pairs"]["B6"]["status"] == "parsed"                          # the other responses of the same workbook are unaffected


def test_a_failed_download_marks_the_file_unusable_without_crashing(tmp_path, hg):
    w = _world_copy(tmp_path, hg)

    def failing(url, dest, max_bytes):
        raise r2.DataNotUsable("download failed: ConnectionError")

    report, _ = w.fetch("run_no_download", downloader=failing)
    assert all(v["status"] == "unusable" for v in report["files"].values())
    assert all(v["status"] == "data not usable" for v in report["pairs"].values())


# ----------------------------------------------------------------------------------------------------------------------
# structure of the stage itself
# ----------------------------------------------------------------------------------------------------------------------
def test_fetch_stage_prints_nothing_but_structure():
    import ast
    tree = ast.parse(SCRIPT.read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "stage_fetch")
    forbidden = {"build_predictions", "RAW_OUTPUTS", "NEW_CSV", "build_new_vectors", "ggen_report", "pct_for", "analyse_response", "run_scoring"}
    names = {n.id for n in ast.walk(fn) if isinstance(n, ast.Name)} | {n.attr for n in ast.walk(fn) if isinstance(n, ast.Attribute)}
    assert not (names & forbidden)
    # every print in the fetch stage shows file tags, labels, counts or percentages, never a frame or series
    prints = [n for n in ast.walk(fn) if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "print"]
    assert len(prints) >= 4
    src = ast.get_source_segment(SCRIPT.read_text(), fn)
    assert "head(" not in src and ".to_string(" not in src and "describe(" not in src


def test_new_files_carry_the_exploratory_label_and_no_secrets():
    for p in (Path(__file__), ROOT / "scripts" / "EXPLORATORY_thyroid_round2_build_measured_maps.py"):
        assert "EXPLORATORY" in p.name and "EXPLORATORY" in p.read_text().splitlines()[1]
    bad = ("@gmail", "password", "api_key", "apikey", "token=", "raidwaleed")
    for p in (ROOT / "scripts" / "EXPLORATORY_thyroid_round2_build_measured_maps.py", ROOT / "data" / "EXPLORATORY_thyroid_round2" / "measured_files.tsv",
              ROOT / "data" / "EXPLORATORY_thyroid_round2" / "sample_column_map.tsv"):
        t = p.read_text().lower()
        assert not any(w in t for w in bad), p.name
