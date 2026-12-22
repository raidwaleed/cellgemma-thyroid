#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2 DRAFT: build the two lookup tables that the fetch stage uses to read the measured files.
No data value is read here: the input is the sanitised structure-look report (file names, sizes, hashes, shapes, column names) plus
the pair manifest (GEO sample labels).

  data/EXPLORATORY_thyroid_round2/measured_files.tsv      one row per measured file that the analysis reads: where it is, its size and
                                                          sha256 as seen in the structure look, its shape, and the reading rules
                                                          (ID column, how IDs become gene symbols, scale branch) written below in FILE_RULES.
  data/EXPLORATORY_thyroid_round2/sample_column_map.tsv   one row per (file, GEO sample): the exact column label (or tar member) that
                                                          holds that sample, and the rule that found it in the structure look.

The reading rules are decisions made from the header look and written down here before any value is analysed:
  * ID column: named explicitly, or position 0 when the header cell is empty.
  * id_parse: 'symbol' (HGNC approved or unique previous symbol, as Round 1), 'ensembl' (strip the version, map through the HGNC table),
    'composite_ensembl' (a comma-separated 'Ensembl ID, gene name, type' cell; the Ensembl token is used).
  * scale: 'counts' (whole numbers; log2 of counts per million with the +0.5 offset, Round 1) or 'rpkm' (anything else; log2(x + 1)),
    pinned from the look's whole-number flags. The fetch stage refuses a 'counts' file that is not whole numbers.
The TPM table of GSE299493 is deliberately not used (the raw counts table of the same samples is the primary input).

Run:  python3 -I scripts/EXPLORATORY_thyroid_round2_build_measured_maps.py
"""
import csv
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RES = REPO / "results" / "EXPLORATORY_thyroid_round2"
DATA = REPO / "data" / "EXPLORATORY_thyroid_round2"

FILE_RULES = {
    ("GSE327924", "GSE327924_RSEM.tsv.gz"): dict(kind="text", id_column="gene_id", id_parse="ensembl", scale="rpkm", serves=["A1"]),
    ("GSE319513", "GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx"): dict(kind="xlsx", id_column="gene_id", id_parse="ensembl", scale="rpkm", serves=["A3"]),
    ("GSE319513", "GSE319513_KU_48HVSCON_48H_Gene_differential_expression.xlsx"): dict(kind="xlsx", id_column="gene_id", id_parse="ensembl", scale="rpkm", serves=["A3:sensitivity"]),
    ("GSE266999", "GSE266999_RAW.tar"): dict(kind="tar", id_column="Gene symbol", id_parse="symbol", scale="counts", serves=["B5"]),
    ("GSE190711", "GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx"): dict(kind="xlsx", id_column="@0", id_parse="composite_ensembl", scale="rpkm",
                                                                       serves=["B6", "B7", "B8", "B8:sensitivity", "B9", "B9:sensitivity"]),
    ("GSE137697", "GSE137697_RAW.tar"): dict(kind="tar", id_column="Symbol", id_parse="symbol", scale="rpkm", serves=["B1", "B1:sensitivity"]),
    ("GSE120176", "GSE120176_RAW.tar"): dict(kind="tar", id_column="gene", id_parse="symbol", scale="rpkm", serves=["B2", "B3"]),
    ("GSE299493", "GSE299493_raw_counts.txt.gz"): dict(kind="text", id_column="Ensemble", id_parse="ensembl", scale="counts", serves=["B4"]),
}
NOT_LOOKED_AT = ["A2", "B10"]          # GSE286108 and GSE55603 were not part of the approved structure look: no reader, not run in this round

FILE_COLUMNS = ["series", "file", "url", "bytes", "sha256", "kind", "sheet", "n_rows", "n_cols", "id_column", "id_parse", "scale", "serves"]
MAP_COLUMNS = ["series", "file", "gsm", "title", "label", "rule", "n_rows", "used_by"]


def load_manifest(path: Path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    for r in rows:
        r["key"] = r["pair"] if r["variant"] == "primary" else "%s:%s" % (r["pair"], r["variant"])
    return rows


def build(look: dict, manifest: list[dict]):
    by_file = {(f["series"], f["file"]): f for f in look["files"]}
    keys_all = sorted({r["key"] for r in manifest})
    served = [k for rule in FILE_RULES.values() for k in rule["serves"]]
    assert len(served) == len(set(served)), "a response is served by two files"
    assert sorted(served + NOT_LOOKED_AT) == keys_all, ("responses not covered", sorted(set(keys_all) ^ set(served + NOT_LOOKED_AT)))
    files_out, map_out = [], []
    for (series, fname), rule in FILE_RULES.items():
        rec = by_file.get((series, fname))
        assert rec is not None, "file not in the structure look: %s" % fname
        a = rec["analysis"]
        assert a.get("usable"), fname
        if rule["kind"] == "xlsx":
            assert a["n_sheets"] == 1, "workbook with several sheets: " + fname
            tab = a["sheets"][0]
            sheet = tab["sheet"]
        else:
            tab, sheet = a, ""
        n_rows, n_cols = (tab["n_rows"], tab["n_cols"]) if rule["kind"] != "tar" else ("", "")
        if rule["kind"] != "tar":
            labels = tab["labels"]
            if rule["id_column"] != "@0":
                assert rule["id_column"] in labels, (fname, rule["id_column"])
            else:
                assert tab["id_column_index"] == 0
        files_out.append(dict(series=series, file=fname, url=rec["url"], bytes=rec["size"], sha256=rec["sha256"], kind=rule["kind"], sheet=sheet,
                              n_rows=n_rows, n_cols=n_cols, id_column=rule["id_column"], id_parse=rule["id_parse"], scale=rule["scale"],
                              serves=",".join(rule["serves"])))
        # every manifest sample of every response this file serves must be matched, exactly once, in this file
        need = {}
        for r in manifest:
            if r["key"] in rule["serves"]:
                assert r["series"] == series, (r["key"], series)
                need.setdefault(r["gsm"], []).append(r["key"])
        found = {}
        for m in rec["matching"]:
            for s in m["samples"]:
                if s["label"] is not None and s["gsm"] in need:
                    assert s["gsm"] not in found, "sample matched twice: " + s["gsm"]
                    found[s["gsm"]] = s
        missing = sorted(set(need) - set(found))
        assert not missing, "samples without a column or member in %s: %s" % (fname, missing)
        member_rows = {}
        if rule["kind"] == "tar":
            member_rows = {m["name"]: m["analysis"]["n_rows"] for m in a["members"] if m.get("analysis", {}).get("usable")}
        titles = {r["gsm"]: r["title"] for r in manifest}
        for gsm in sorted(need):
            s = found[gsm]
            map_out.append(dict(series=series, file=fname, gsm=gsm, title=titles[gsm], label=s["label"], rule=s["rule"],
                                n_rows=member_rows.get(s["label"], ""), used_by=",".join(sorted(set(need[gsm])))))
    labels_seen = {}
    for m in map_out:
        k = (m["file"], m["label"])
        assert k not in labels_seen, "one label serves two samples: %r" % (k,)
        labels_seen[k] = m["gsm"]
    return files_out, map_out


def manifest_path() -> Path:
    """The final manifest name once it exists (it is renamed at the lock), else the draft; same rule as the analysis script."""
    final = RES / "pair_manifest.tsv"
    return final if final.exists() else RES / "pair_manifest_DRAFT.tsv"


def write_tsv(path: Path, rows: list[dict], cols: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    look = json.loads((RES / "structure_look_report.json").read_text())
    manifest = load_manifest(manifest_path())
    files_out, map_out = build(look, manifest)
    write_tsv(DATA / "measured_files.tsv", files_out, FILE_COLUMNS)
    write_tsv(DATA / "sample_column_map.tsv", map_out, MAP_COLUMNS)
    print("wrote %d file rows and %d sample rows" % (len(files_out), len(map_out)))
    for f in files_out:
        print("  %-9s %-62s %-5s id=%-12s %-18s scale=%-6s serves %s" % (f["series"], f["file"][:62], f["kind"], f["id_column"], f["id_parse"], f["scale"], f["serves"]))


if __name__ == "__main__":
    main()
