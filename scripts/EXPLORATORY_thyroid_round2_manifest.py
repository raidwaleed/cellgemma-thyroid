#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2 DRAFT: build the pair manifest (which GEO sample is control or treated)
from the public GEO SAMPLE LABELS only. No expression value of any kind is read.

Input: one GEO "brief" sample-record text file per series (public catalogue text: titles, characteristics, file names),
saved as <soft-dir>/<GSE>.gsm.txt. Only the fields title, accession, characteristics and the library description are
used; submitter contact fields in those files are never read or written.
Each pair lists its control and treated GSM accessions explicitly; the script asserts that every title matches the
expected pattern, so a wrong assignment stops the script.
Output: results/EXPLORATORY_thyroid_round2/pair_manifest_DRAFT.tsv (+ .sources.json with the sha256 of each label file).
Run:  python3 -I scripts/EXPLORATORY_thyroid_round2_manifest.py --soft-dir <dir with GSE*.gsm.txt>
"""
import argparse, csv, hashlib, json, re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
KEEP = ("title", "geo_accession", "characteristics_ch1", "description")


def rng(first, n):
    p, num = first[:3], int(first[3:])
    return [f"{p}{num + i}" for i in range(n)]


def L(*a):
    return [x for g in a for x in (g if isinstance(g, list) else [g])]


# variant "primary" = the arm chosen by the dose/time rule (closest to 5 uM on a log scale, ties -> higher; closest to 24 h,
# ties -> earlier); variant "sensitivity" = the other dose/time arm of the same series, reported descriptively.
PAIRS = [
    dict(id="A1", tier="primary", cls="A", gse="GSE327924", line="8505C", drug="Dabrafenib", variant="primary",
         dose_time="dose and time NOT in GEO and not stated in the paper's Methods (Results not read); control cells carry a control shRNA",
         ctrl=rng("GSM9668717", 4), trt=rng("GSM9668721", 4), ctrl_re=r"8505c_shCtrl_Vehicle_\d", trt_re=r"8505c_shCtrl\+dabrafenib_\d"),
    dict(id="A3", tier="primary", cls="A", gse="GSE319513", line="8505C", drug="NU7441 (named KU-57788 in the series)", variant="primary",
         dose_time="20 uM, 24 h", ctrl=rng("GSM9518966", 3), trt=rng("GSM9518960", 3), ctrl_re=r"CON_24H\d", trt_re=r"KU_24H\d"),
    dict(id="A3", tier="primary", cls="A", gse="GSE319513", line="8505C", drug="NU7441 (named KU-57788 in the series)", variant="sensitivity",
         dose_time="20 uM, 48 h", ctrl=rng("GSM9518969", 3), trt=rng("GSM9518963", 3), ctrl_re=r"CON_48H\d", trt_re=r"KU_48H\d"),
    dict(id="B1", tier="primary", cls="B", gse="GSE137697", line="CAL-62", drug="THZ531", variant="primary",
         dose_time="400 nM, 6 h (closest to 5 uM)", ctrl=rng("GSM4085080", 2), trt=rng("GSM4085084", 2),
         ctrl_re=r"CAL-62_DMSO rep\d", trt_re=r"CAL-62_400 nM THZ531 rep\d"),
    dict(id="B1", tier="primary", cls="B", gse="GSE137697", line="CAL-62", drug="THZ531", variant="sensitivity",
         dose_time="100 nM, 6 h", ctrl=rng("GSM4085080", 2), trt=rng("GSM4085082", 2),
         ctrl_re=r"CAL-62_DMSO rep\d", trt_re=r"CAL-62_100 nM THZ531 rep\d"),
    dict(id="B2", tier="secondary", cls="B", gse="GSE120176", line="B-CPAP", drug="THZ1", variant="primary",
         dose_time="100 nM, 6 h (stated in the GEO sample treatment-protocol text)",
         ctrl=rng("GSM3395257", 2), trt=rng("GSM3395259", 2), ctrl_re=r"BCPAP_DMSO_rep\d", trt_re=r"BCPAP_THZ1_rep\d"),
    dict(id="B3", tier="primary", cls="B", gse="GSE120176", line="CAL-62", drug="THZ1", variant="primary",
         dose_time="100 nM, 6 h (as B2)", ctrl=rng("GSM3395261", 2), trt=rng("GSM3395263", 2),
         ctrl_re=r"CAL_62_DMSO_rep\d", trt_re=r"CAL_62_THZ1_rep\d"),
    dict(id="B4", tier="primary", cls="B", gse="GSE299493", line="CAL-62", drug="Erianin", variant="primary",
         dose_time="50 nM, 48 h", ctrl=rng("GSM9039776", 3), trt=rng("GSM9039779", 3),
         ctrl_re=r"CAL62 cells,DMSO,48h,rep\d", trt_re=r"CAL62 cells,Erianin 50nM,48h,rep\d"),
    dict(id="B5", tier="primary", cls="B", gse="GSE266999", line="8505C", drug="Auranofin", variant="primary",
         dose_time="3 uM (GEO text); time NOT in GEO or in the paper's Methods", ctrl=rng("GSM8257966", 2), trt=rng("GSM8257964", 2),
         ctrl_re=r"8505c-cont-\d", trt_re=r"8505c- 3.M-\d"),
    dict(id="B6", tier="primary", cls="B", gse="GSE190711", line="8505C", drug="U0126", variant="primary",
         dose_time="10 uM (the paper's Methods state a final concentration of 10 uM; the GEO labels write mM, a typo), 24 h (GEO text)", ctrl=["GSM5729443", "GSM5729451"], trt=["GSM5729446", "GSM5729454"],
         ctrl_re=r"8505c cells_DMSO-treated_Rep\d", trt_re=r"8505c cells_U0126-treated_Rep\d"),
    dict(id="B7", tier="primary", cls="B", gse="GSE190711", line="CAL-62", drug="U0126", variant="primary",
         dose_time="10 uM (as B6), 24 h (GEO text)", ctrl=["GSM5729447", "GSM5729455"], trt=["GSM5729450", "GSM5729458"],
         ctrl_re=r"CAL62 cells_DMSO-treated_Rep\d", trt_re=r"CAL62 cells_U0126-treated_Rep\d"),
    dict(id="B8", tier="secondary", cls="B", gse="GSE190711", line="8505C", drug="DEL-22379", variant="primary",
         dose_time="10 uM (labels write mM), 24 h (closest to 5 uM)", ctrl=["GSM5729443", "GSM5729451"], trt=["GSM5729445", "GSM5729453"],
         ctrl_re=r"8505c cells_DMSO-treated_Rep\d", trt_re=r"8505c cells_10mM-DEL-22379-treated_Rep\d"),
    dict(id="B8", tier="secondary", cls="B", gse="GSE190711", line="8505C", drug="DEL-22379", variant="sensitivity",
         dose_time="1 uM (labels write mM), 24 h", ctrl=["GSM5729443", "GSM5729451"], trt=["GSM5729444", "GSM5729452"],
         ctrl_re=r"8505c cells_DMSO-treated_Rep\d", trt_re=r"8505c cells_1mM-DEL-22379-treated_Rep\d"),
    dict(id="B9", tier="secondary", cls="B", gse="GSE190711", line="CAL-62", drug="DEL-22379", variant="primary",
         dose_time="10 uM (labels write mM), 24 h", ctrl=["GSM5729447", "GSM5729455"], trt=["GSM5729449", "GSM5729457"],
         ctrl_re=r"CAL62 cells_DMSO-treated_Rep\d", trt_re=r"CAL62 cells_10mM-DEL-22379-treated_Rep\d"),
    dict(id="B9", tier="secondary", cls="B", gse="GSE190711", line="CAL-62", drug="DEL-22379", variant="sensitivity",
         dose_time="1 uM (labels write mM), 24 h", ctrl=["GSM5729447", "GSM5729455"], trt=["GSM5729448", "GSM5729456"],
         ctrl_re=r"CAL62 cells_DMSO-treated_Rep\d", trt_re=r"CAL62 cells_1mM-DEL-22379-treated_Rep\d"),
    dict(id="B10", tier="secondary", cls="B", gse="GSE55603", line="B-CPAP", drug="Y15", variant="primary",
         dose_time="10 uM, 24 h", ctrl=rng("GSM1340079", 2), trt=rng("GSM1340081", 2),
         ctrl_re=r"BCPAP untreated #\d", trt_re=r"BCPAP 10 um Y15 #\d"),
    dict(id="A2", tier="secondary", cls="A", gse="GSE286108", line="8505C", drug="Dabrafenib + Trametinib (combination)", variant="primary",
         dose_time="10 uM + 10 nM, 4 days (the GEO text reads '10M'; uM is my reading); the control is DMSO at day 0 (not time-matched)", ctrl=rng("GSM8717840", 3), trt=rng("GSM8717843", 3),
         ctrl_re=r"C_NTC_0\d", trt_re=r"DT_NTC_0\d"),
]


def read_labels(path):
    rows, cur = {}, None
    for ln in Path(path).read_text(errors="replace").splitlines():
        if ln.startswith("^SAMPLE"):
            cur = {}
            continue
        m = re.match(r"!Sample_(\w+) = ?(.*)", ln)
        if m and m.group(1) in KEEP:
            if m.group(1) == "geo_accession":
                rows[m.group(2).strip()] = cur
            cur.setdefault(m.group(1), []).append(m.group(2).strip())
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--soft-dir", required=True)
    ap.add_argument("--out", default="results/EXPLORATORY_thyroid_round2/pair_manifest_DRAFT.tsv")
    a = ap.parse_args()
    soft = Path(a.soft_dir)
    labels, srcs = {}, {}
    for gse in sorted({p["gse"] for p in PAIRS}):
        f = soft / f"{gse}.gsm.txt"
        labels[gse] = read_labels(f)
        srcs[gse] = hashlib.sha256(f.read_bytes()).hexdigest()
    out_rows = []
    for p in PAIRS:
        for arm, ids, rx in (("control", p["ctrl"], p["ctrl_re"]), ("treated", p["trt"], p["trt_re"])):
            for i, gsm in enumerate(ids, 1):
                rec = labels[p["gse"]].get(gsm)
                assert rec is not None, f"{p['id']}: {gsm} not found in {p['gse']}"
                title = rec["title"][0]
                assert re.fullmatch(rx, title), f"{p['id']} {arm}: title {title!r} does not match {rx!r}"
                out_rows.append(dict(pair=p["id"], tier=p["tier"], cls=p["cls"], variant=p["variant"], series=p["gse"], line=p["line"],
                                     drug=p["drug"], arm=arm, replicate=i, gsm=gsm, title=title, dose_time=p["dose_time"],
                                     description=" | ".join(x for x in rec.get("description", []) if x)))
    n_ctrl = {(p["id"], p["variant"]): len(p["ctrl"]) for p in PAIRS}
    n_trt = {(p["id"], p["variant"]): len(p["trt"]) for p in PAIRS}
    # a sample may not be both control and treated in one pair
    for p in PAIRS:
        assert not set(p["ctrl"]) & set(p["trt"]), p["id"]
    outp = REPO / a.out
    outp.parent.mkdir(parents=True, exist_ok=True)
    with open(outp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)
    side = dict(what="sha256 of the GEO sample-label text files used (public catalogue text; no expression data)", files=srcs,
                n_rows=len(out_rows), n_pair_variants=len(PAIRS))
    Path(str(outp).replace(".tsv", ".sources.json")).write_text(json.dumps(side, indent=2))
    print(f"wrote {outp} ({len(out_rows)} sample rows, {len(PAIRS)} pair variants); all titles matched their patterns")
    for p in PAIRS:
        print(f"  {p['id']:3s} {p['tier']:9s} {p['variant']:11s} {p['gse']} {p['line']:7s} {p['drug'][:34]:34s} {n_ctrl[(p['id'], p['variant'])]} control vs {n_trt[(p['id'], p['variant'])]} treated | {p['dose_time'][:70]}")


if __name__ == "__main__":
    main()
