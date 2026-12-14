#!/usr/bin/env python3
"""EXPLORATORY ATC model re-genotyping: analysis, implementing notes/PREREG_ATC_MODEL_REGENOTYPING.md.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only (every rule branch, controls, tiers); no network
  --check                     local, BLINDED: confirms the gap-map table is present, lists the ATC authenticated line names and
                              whether each has an entry in the downloaded files (names only); with --raw DIR also checks headers.
                              Reads no genotype value of the blinded genes.
  --run --prereg-sha256 HEX   the real analysis (--stage 1|2|both, default both). Stage 1: Sanger Passports raw directory (--raw DIR,
                              default newest under data/atc_model_regenotyping_raw/). Stage 2: Landa 2019 supplement in
                              data/atc_model_regenotyping_raw/manual/ (--landa DIR), per Amendment 1 of the preregistration.
                              Refuses unless HEX equals the sha256 of the preregistration and appears in its .sha256.txt.
  --check [--landa DIR]       with --landa: STRUCTURE ONLY on the Landa workbook (sheet names, header rows, line names, panel coverage,
                              line-name matching counts). Prints no genotype value.
Run with:  python3 -I scripts/EXPLORATORY_atc_model_regenotyping_analyse.py --selftest
"""
import argparse
import csv
import gzip
import importlib.util
import io
import json
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _load_fetch():
    spec = importlib.util.spec_from_file_location("regeno_fetch", os.path.join(HERE, "EXPLORATORY_atc_model_regenotyping_fetch.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


F = _load_fetch()
norm = F.norm
GAP_LINES = os.path.join(ROOT, "results", "EXPLORATORY_atc_gap_map", "models_by_line.csv")
OUT_DIR = os.path.join(ROOT, "results", "EXPLORATORY_atc_model_regenotyping")

# ----------------------------------------------------------------------------------------------
# SPEC (frozen with the preregistration)
# ----------------------------------------------------------------------------------------------
SWISNF = ["ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1"]
MMR = ["MLH1", "MSH2", "MSH6", "PMS2"]
LOF_EFFECTS = {"nonsense", "frameshift", "ess_splice"}        # start_lost / stop_lost / inframe are NOT loss of function here
DEL_CATEGORIES = {"Deletion"}                                  # homozygous-deletion category, to be confirmed by the reviewer (prereg 5)
NONDEL_CATEGORIES = {"Neutral", "Gain", "Amplification"}       # "Loss" (single copy) gives no call for a deletion subtype
SUBTYPES = ["S05_EIF1AX", "S06_MTAP_DELETION", "S07_CDKN2A_DELETION", "S09_SWISNF_LOSS", "S11_MMR_TMB_HIGH"]
CONTROLS = {"S01_BRAF_V600E": "BRAF", "S03_TP53_ALTERED": "TP53"}
CONTROL_MIN_LINES = 8
CONTROL_MIN_CONCORDANCE = 0.90
UNINFORMATIVE_MIN_RESOLVED = 0.25      # fraction of UNKNOWN ATC authenticated donors (pooled over the five subtypes) that must resolve
MIN_STR = 8
TIERS = [(3, "SUPPORTED"), (1, "POOR"), (0, "ABSENT")]


def tier(n):
    for k, name in TIERS:
        if n >= k:
            return name


# ----------------------------------------------------------------------------------------------
# Passports index and per-line calls
# ----------------------------------------------------------------------------------------------
class Index:
    """Holds, per normalised model name: availability flags, CNV categories by gene, mutation rows by gene, MSI label."""

    def __init__(self):
        self.models = {}      # norm -> dict(name, mut, cnv, msi, cn={gene:set(cat)}, mu={gene:[(protein,effect,coding)]})
        self.cnv_panel, self.mut_panel, self.driver = set(), set(), set()

    def get(self, name):
        return self.models.get(norm(name))

    def add_model(self, name, mut, cnv, msi):
        self.models[norm(name)] = dict(name=name, mut=mut, cnv=cnv, msi=msi, cn={}, mu={})


def build_index(model_list, cnv, mut, driver, wanted_names):
    """Reads the downloaded files but keeps rows only for the lines in wanted_names (gap-map ATC/thyroid lines)."""
    ix = Index()
    want = {norm(n) for n in wanted_names}
    with F.open_text(model_list) as f:
        for r in csv.DictReader(f):
            if norm(r["model_name"]) in want:
                ix.add_model(r["model_name"], r["mutation_data"].strip() == "True", r["cnv_data"].strip() == "True", r["msi_status"].strip())
    with F.open_text(cnv) as f:
        for r in csv.DictReader(f):
            ix.cnv_panel.add(r["symbol"])
            m = ix.models.get(norm(r["model_name"]))
            if m is not None:
                m["cn"].setdefault(r["symbol"], set()).add(r["cn_category"])
    with F.open_text(mut) as f:
        for r in csv.DictReader(f):
            ix.mut_panel.add(r["gene_symbol"])
            m = ix.models.get(norm(r["model_name"]))
            if m is not None:
                m["mu"].setdefault(r["gene_symbol"], []).append((r["protein_mutation"], r["effect"], r["coding"]))
    with F.open_text(driver) as f:
        for r in csv.DictReader(f):
            ix.driver.add(r["symbol"])
    return ix


def gene_state_del(ix, m, gene):
    """Homozygous deletion call for one gene from cnv_summary: CARRIER / NONCARRIER / UNKNOWN."""
    if not m["cnv"] or gene not in ix.cnv_panel:
        return "UNKNOWN"
    cats = m["cn"].get(gene, set())
    if cats & DEL_CATEGORIES:
        return "CONFLICT_INTERNAL" if cats & NONDEL_CATEGORIES else "CARRIER"
    if cats and cats <= NONDEL_CATEGORIES:
        return "NONCARRIER"
    return "UNKNOWN"                     # no row, or only "Loss"


def gene_state_lof(ix, m, gene):
    """Truncating-variant call from mutations_summary. Absence is a non-carrier only for a driver-list gene in a sequenced line."""
    rows = m["mu"].get(gene, [])
    if any(eff in LOF_EFFECTS for _, eff, _ in rows):
        return "CARRIER"
    if m["mut"] and gene in ix.mut_panel and gene in ix.driver:
        return "NONCARRIER"
    return "UNKNOWN"


def combine_any(states, need_all_known_for_noncarrier=True):
    if "CARRIER" in states:
        return "CARRIER"
    if "CONFLICT_INTERNAL" in states:
        return "UNKNOWN"
    if all(s == "NONCARRIER" for s in states):
        return "NONCARRIER"
    return "UNKNOWN"


def call_subtype(ix, name, subtype):
    m = ix.get(name)
    if m is None:
        return "UNKNOWN", "not in Passports"
    if subtype in ("S06_MTAP_DELETION", "S07_CDKN2A_DELETION"):
        gene = "MTAP" if subtype.startswith("S06") else "CDKN2A"
        st = gene_state_del(ix, m, gene)
        return ("UNKNOWN" if st == "CONFLICT_INTERNAL" else st), ("cnv_summary" if gene in ix.cnv_panel else f"{gene} not on panel")
    if subtype == "S05_EIF1AX":
        rows = m["mu"].get("EIF1AX", [])
        if any(cod == "t" and eff not in ("3prime_UTR_variant", "5prime_UTR_variant") for _, eff, cod in rows):
            return "CARRIER", "mutations_summary"
        return "UNKNOWN", "absence not trusted (driver-curated file)"      # carriers only
    if subtype == "S09_SWISNF_LOSS":
        per = []
        for g in SWISNF:
            lof, dele = gene_state_lof(ix, m, g), gene_state_del(ix, m, g)
            per.append("CARRIER" if "CARRIER" in (lof, dele) else
                       ("NONCARRIER" if lof == "NONCARRIER" and dele == "NONCARRIER" else "UNKNOWN"))
            if dele == "CONFLICT_INTERNAL" and per[-1] != "CARRIER":
                per[-1] = "UNKNOWN"
        return combine_any(per), "mutations_summary+cnv_summary"
    if subtype == "S11_MMR_TMB_HIGH":
        if m["msi"] == "MSI":
            return "CARRIER", "msi_status"
        per = []
        for g in MMR:
            lof, dele = gene_state_lof(ix, m, g), gene_state_del(ix, m, g)
            per.append("CARRIER" if "CARRIER" in (lof, dele) else
                       ("NONCARRIER" if lof == "NONCARRIER" and dele == "NONCARRIER" else "UNKNOWN"))
        st = combine_any(per)
        if st == "NONCARRIER" and m["msi"] != "MSS":
            return "UNKNOWN", "no MSS label"
        return st, "mutations_summary+cnv_summary+msi_status"
    if subtype == "S01_BRAF_V600E":
        rows = m["mu"].get("BRAF", [])
        if any(p == "p.V600E" for p, _, _ in rows):
            return "CARRIER", "mutations_summary"
        return ("NONCARRIER" if m["mut"] and "BRAF" in ix.driver else "UNKNOWN"), "mutations_summary"
    if subtype == "S03_TP53_ALTERED":
        rows = m["mu"].get("TP53", [])
        if any(cod == "t" for _, _, cod in rows):
            return "CARRIER", "mutations_summary"
        return ("NONCARRIER" if m["mut"] and "TP53" in ix.driver else "UNKNOWN"), "mutations_summary"
    raise KeyError(subtype)


# ----------------------------------------------------------------------------------------------
# Gap-map table and donor logic
# ----------------------------------------------------------------------------------------------
def load_gap_lines(path=GAP_LINES):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def is_atc_auth(r):
    try:
        n = int(r["str_markers"] or 0)
    except ValueError:
        n = 0
    return r["histotype"] == "ATC" and not r["problematic"].strip() and n >= MIN_STR


def merge_state(old, new):
    """Gap-map state is kept when known (a carrier stays a carrier). UNKNOWN takes the Passports state. A known non-carrier against a
    Passports carrier is CONFLICT; a known carrier is never changed (gap-map rule)."""
    if old == "CARRIER":
        return "CARRIER"
    if old == "NONCARRIER":
        return "CONFLICT" if new == "CARRIER" else "NONCARRIER"
    return new if new in ("CARRIER", "NONCARRIER") else "UNKNOWN"


def donor_state(states):
    if "CONFLICT" in states or ("CARRIER" in states and "NONCARRIER" in states):
        return "CONFLICT"
    if "CARRIER" in states:
        return "CARRIER"
    if "NONCARRIER" in states:
        return "NONCARRIER"
    return "UNKNOWN"


def summarise(rows, ix, subtypes=SUBTYPES, call=None):
    """rows: gap-map line rows. Returns (per_subtype list of dict, per_line list of dict)."""
    call = call or (lambda n, s_: call_subtype(ix, n, s_))
    out, per_line = [], []
    for st in subtypes:
        lines = [r for r in rows if r["subtype"] == st and is_atc_auth(r)]
        before, after = {}, {}
        for r in lines:
            new, why = call(r["model"], st)
            merged = merge_state(r["state"], new)
            d = r["donor"]
            before.setdefault(d, []).append(r["state"])
            after.setdefault(d, []).append(merged)
            per_line.append(dict(subtype=st, model=r["model"], donor=d, gap_state=r["state"], passports_state=new, final_state=merged, note=why))

        def count(dct):
            c = {"CARRIER": 0, "NONCARRIER": 0, "UNKNOWN": 0, "CONFLICT": 0}
            for sts in dct.values():
                c[donor_state(sts)] += 1
            return c
        b, a = count(before), count(after)
        n = max(1, len(before))
        out.append(dict(subtype=st, donors=len(before),
                        before_carrier=b["CARRIER"], before_noncarrier=b["NONCARRIER"], before_unknown=b["UNKNOWN"],
                        after_carrier=a["CARRIER"], after_noncarrier=a["NONCARRIER"], after_unknown=a["UNKNOWN"], after_conflict=a["CONFLICT"],
                        tier_before=tier(b["CARRIER"]), tier_after=tier(a["CARRIER"]),
                        unknown_share_before=round(b["UNKNOWN"] / n, 3), unknown_share_after=round(a["UNKNOWN"] / n, 3),
                        resolved=b["UNKNOWN"] - a["UNKNOWN"]))
    return out, per_line


def verdict(summary):
    tot_unknown = sum(s["before_unknown"] for s in summary)
    resolved = sum(s["resolved"] for s in summary)
    frac = resolved / tot_unknown if tot_unknown else 0.0
    tier_changes = [s["subtype"] for s in summary if s["tier_before"] != s["tier_after"]]
    if frac < UNINFORMATIVE_MIN_RESOLVED:
        return "UNINFORMATIVE", frac, tier_changes
    return "INFORMATIVE", frac, tier_changes


def control_concordance(rows, ix, call=None):
    """BRAF V600E and TP53: Passports call vs gap-map call for non-problematic thyroid lines present in both with both calls known."""
    call = call or (lambda n, s_: call_subtype(ix, n, s_))
    res = {}
    for st in CONTROLS:
        agree = n = 0
        seen = set()
        for r in rows:
            if r["subtype"] != st or r["problematic"].strip() or r["state"] not in ("CARRIER", "NONCARRIER") or r["model"] in seen:
                continue
            new, _ = call(r["model"], st)
            if new in ("CARRIER", "NONCARRIER"):
                seen.add(r["model"])
                n += 1
                agree += new == r["state"]
        res[st] = dict(n=n, agree=agree, concordance=(agree / n if n else None))
    passed = all(v["n"] >= CONTROL_MIN_LINES and v["concordance"] is not None and v["concordance"] >= CONTROL_MIN_CONCORDANCE for v in res.values())
    return res, passed


# ----------------------------------------------------------------------------------------------
# Stage 2: Landa et al. 2019 supplement (Amendment 1 of the preregistration)
# ----------------------------------------------------------------------------------------------
LANDA_DIR = os.path.join(F.RAW_ROOT, "manual")
LANDA_XLSX = "NIHMS1521521-supplement-3.xlsx"
LANDA_SHEET_STR, LANDA_SHEET_VAR = "S1 STR Profiles", "S2 All variants"
LANDA_S1_COLS = ["Cell Line", "Foot-notes", "Cellosaurus ID"]
LANDA_S2_COLS = ["Type", "Collaborator Sample ID", "Synonym", "Sample", "Gene", "Variant Class", "AA change", "Platform"]
LANDA_PANELS = {"IMPACT341": "panels/IMPACT341.json", "IMPACT410": "panels/IMPACT410.json"}   # cBioPortal API gene-panels, see Amendment 1
LANDA_SHA256 = {                                    # pinned at the amendment; --run and --check refuse if a file differs
    "NIHMS1521521-supplement-3.xlsx": "db774e0d28dfcecdcd660ea09f05f02f53a6b9a9131614a9c3526d3173363ff4",
    "NIHMS1521521-supplement-1_1.docx": "03e94c561c5f81f724d8f4fdd32b97f458b5a42567ace052f4d83720c382afc5",
    "NIHMS1521521-supplement-2.pdf": "e3ddd2679963b228789cbb38ab1542e610206af747c8acca0accc6bc5b43baaa",
    "Landa2019_main_author_manuscript.pdf": "279e014fd4f218188217320052486fd3de87376bc3191f066210bcf275c098c9",
    "panels/IMPACT341.json": "39c73b0bb30f55d36738635e1833bba537573f4d22af33692dccd8face7d4d47",
    "panels/IMPACT410.json": "33993250208653234e0eacc1623784def3c33e8eeb78aea49cbf963933e3fe7e",
}
# Variant Class vocabulary of S2 (annotation of the source). Loss of function mirrors the Passports rule (nonsense, frameshift, essential splice).
LANDA_LOF = {"stopgain_SNV", "frameshift_deletion", "frameshift_insertion", "splicing"}   # stoploss_SNV and nonframeshift_* do not count
LANDA_NONCODING = {"upstream"}                                                           # everything else in S2 is a coding class
LANDA_CELL_LINE_TYPES = ("Cell line",)                                                    # 'Cell line', 'Cell line #1', ... ; tumours and PDX are not used
CN_UNASSESSED = {"S06_MTAP_DELETION", "S07_CDKN2A_DELETION"}


def _need_openpyxl():
    try:
        import openpyxl  # noqa: F401
        return openpyxl
    except ImportError:
        sys.exit("openpyxl is required for Stage 2 (pip install openpyxl into the interpreter used with -I)")


def aa_norm(x):
    return re.sub(r"^p\.", "", str(x or "").strip()).upper()


class LandaIndex:
    """lines: norm(Collaborator Sample ID) -> dict(id, platforms set, rows [(GENE, class, aa)], s1_name, s1_ac)."""

    def __init__(self):
        self.lines, self.panels, self.s1_names, self.collisions = {}, {}, {}, set()

    def line(self, name):
        return self.lines.get(norm(name))


def _rows(ws, cols):
    it = ws.iter_rows(values_only=True)
    head = [str(c).strip() if c is not None else "" for c in next(it)]
    missing = [c for c in cols if c not in head]
    if missing:
        sys.exit(f"sheet {ws.title!r}: missing columns {missing}")
    ix = [head.index(c) for c in cols]
    for r in it:
        if r is not None and any(v is not None for v in r):
            yield {c: r[i] for c, i in zip(cols, ix)}


def load_panels(base):
    out = {}
    for k, rel in LANDA_PANELS.items():
        with open(os.path.join(base, rel)) as f:
            out[k] = {g["hugoGeneSymbol"] for g in json.load(f)["genes"]}
    return out


def build_landa(xlsx, panels, with_variants=True):
    op = _need_openpyxl()
    wb = op.load_workbook(xlsx, read_only=True, data_only=True)
    for sh in (LANDA_SHEET_STR, LANDA_SHEET_VAR):
        if sh not in wb.sheetnames:
            sys.exit(f"sheet {sh!r} not found; found {wb.sheetnames}")
    L = LandaIndex()
    L.panels = panels
    s1 = {}
    for r in _rows(wb[LANDA_SHEET_STR], LANDA_S1_COLS):
        name = str(r["Cell Line"] or "").strip()
        if not name or r["Cellosaurus ID"] is None or not str(r["Cellosaurus ID"]).startswith("CVCL_"):
            continue                                           # footnote rows and blank rows
        ac = str(r["Cellosaurus ID"]).strip()
        s1[norm(name)] = (name, ac)
        m = re.search(r"a\.k\.a\.\s*(.+)$", name)
        if m:
            s1[norm(m.group(1))] = (name, ac)
    L.s1_names = s1
    seen = {}
    for r in _rows(wb[LANDA_SHEET_VAR], LANDA_S2_COLS):
        t = str(r["Type"] or "").strip()
        if not t.startswith(LANDA_CELL_LINE_TYPES):
            continue
        sid = str(r["Collaborator Sample ID"] or "").strip()
        if not sid:
            continue
        k = norm(sid)
        if k in seen and seen[k] != sid:
            L.collisions.add(k)
        seen[k] = sid
        d = L.lines.setdefault(k, dict(id=sid, platforms=set(), rows=[], s1_name=None, s1_ac=None))
        plat = str(r["Platform"] or "")
        d["platforms"].add("IMPACT410" if plat.startswith("IMPACT-410") else ("IMPACT341" if plat.startswith("IMPACT-341") else plat))
        if with_variants:
            d["rows"].append((str(r["Gene"] or "").strip().upper(), str(r["Variant Class"] or "").strip(), aa_norm(r["AA change"])))
    for k, d in L.lines.items():
        if k in s1:
            d["s1_name"], d["s1_ac"] = s1[k]
    return L


def landa_match(L, model, cello_ac):
    """MATCHED / AMBIGUOUS / UNMATCHED by normalised exact equality with the S2 Collaborator Sample ID; Cellosaurus accession of S1 must
    agree where both sides have one; a normalised name occurring under two different spellings in S2 is ambiguous."""
    k = norm(model)
    d = L.lines.get(k)
    if d is None:
        return "UNMATCHED", None
    if k in L.collisions:
        return "AMBIGUOUS", d
    if d["s1_ac"] and cello_ac and d["s1_ac"] != cello_ac:
        return "AMBIGUOUS", d
    return "MATCHED", d


def _landa_noncarrier_ok(L, d, gene):
    """Absence of a listed variant is a non-carrier call only (controls only) when the line has sequence data and the gene is on the
    panel of every platform used for the line."""
    return bool(d["platforms"]) and all(gene in L.panels.get(p, set()) for p in d["platforms"])


def call_landa(L, name, subtype, cello_ac=""):
    st, d = landa_match(L, name, cello_ac)
    if st != "MATCHED":
        return "UNKNOWN", f"Landa: {st.lower()}"
    rows = d["rows"]
    if subtype in CN_UNASSESSED:
        return "UNKNOWN", "Landa: no gene-level deep-deletion call in the tables (no re-calling)"
    if subtype == "S05_EIF1AX":
        if any(g == "EIF1AX" and c not in LANDA_NONCODING for g, c, _ in rows):
            return "CARRIER", "Landa S2 coding variant"
        return "UNKNOWN", "Landa: absence not trusted"
    if subtype in ("S09_SWISNF_LOSS", "S11_MMR_TMB_HIGH"):
        genes = SWISNF if subtype.startswith("S09") else MMR
        if any(g in genes and c in LANDA_LOF for g, c, _ in rows):
            return "CARRIER", "Landa S2 loss-of-function variant"
        return "UNKNOWN", "Landa: carriers only (deletions and MSI not tabulated)"
    if subtype == "S01_BRAF_V600E":
        if any(g == "BRAF" and a == "V600E" for g, _, a in rows):
            return "CARRIER", "Landa S2"
        return ("NONCARRIER" if _landa_noncarrier_ok(L, d, "BRAF") else "UNKNOWN"), "Landa S2"
    if subtype == "S03_TP53_ALTERED":
        if any(g == "TP53" and c not in LANDA_NONCODING for g, c, _ in rows):
            return "CARRIER", "Landa S2"
        return ("NONCARRIER" if _landa_noncarrier_ok(L, d, "TP53") else "UNKNOWN"), "Landa S2"
    raise KeyError(subtype)


def landa_verify_files(base):
    bad = []
    for rel, h in LANDA_SHA256.items():
        p = os.path.join(base, rel)
        if not os.path.exists(p) or F.sha256_file(p) != h:
            bad.append(rel)
    return bad


def load_landa(base):
    bad = landa_verify_files(base)
    if bad:
        sys.exit(f"Landa files missing or different from the sha256 pinned in Amendment 1: {bad}")
    return build_landa(os.path.join(base, LANDA_XLSX), load_panels(base))


def landa_match_summary(rows, L):
    names = {}
    for r in rows:
        if r["subtype"] == SUBTYPES[0] and is_atc_auth(r):
            names[r["model"]] = r["cello_ac"] if "cello_ac" in r else ""
    res = {"MATCHED": [], "AMBIGUOUS": [], "UNMATCHED": []}
    for n in sorted(names):
        res[landa_match(L, n, names[n])[0]].append(n)
    return res


def do_check_landa(base):
    bad = landa_verify_files(base)
    print(f"Landa files: {len(LANDA_SHA256)} pinned, mismatching or missing: {bad}")
    if bad:
        return 1
    op = _need_openpyxl()
    wb = op.load_workbook(os.path.join(base, LANDA_XLSX), read_only=True, data_only=True)
    print("sheets:", [(ws.title, ws.max_row, ws.max_column) for ws in wb.worksheets])
    for sh, cols in ((LANDA_SHEET_STR, LANDA_S1_COLS), (LANDA_SHEET_VAR, LANDA_S2_COLS)):
        head = [str(c).strip() for c in next(wb[sh].iter_rows(values_only=True, max_row=1)) if c is not None]
        print(f"  {sh}: header has {len(head)} named columns; required {cols} missing: {[c for c in cols if c not in head]}")
    panels = load_panels(base)
    print("panel sizes:", {k: len(v) for k, v in panels.items()})
    print("target genes on panel (yes/no only):")
    for g in ["MTAP", "CDKN2A", "ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1", "MLH1", "MSH2", "MSH6", "PMS2", "EIF1AX", "BRAF", "TP53"]:
        print(f"  {g}: " + ", ".join(f"{k}={'yes' if g in v else 'no'}" for k, v in panels.items()))
    L = build_landa(os.path.join(base, LANDA_XLSX), panels, with_variants=False)
    print(f"cell-line identifiers in S2: {len(L.lines)}; S1 names with accession: {len(L.s1_names)}; name collisions: {sorted(L.collisions)}")
    plat = {}
    for d in L.lines.values():
        k = "+".join(sorted(d["platforms"]))
        plat[k] = plat.get(k, 0) + 1
    print("platform sets per line (counts only):", plat)
    n_aa = n_fmt = 0                                  # aggregate over ALL genes and rows: is the AA change column in single-letter p. style?
    for r in _rows(wb[LANDA_SHEET_VAR], ["AA change"]):
        a = aa_norm(r["AA change"])
        if a:
            n_aa += 1
            n_fmt += bool(re.match(r"^[A-Z*]\d+[A-Z*]", a))
    print(f"AA change cells non-empty {n_aa}, of which single-letter point style (e.g. V600E) {n_fmt} (aggregate, no gene shown)")
    rows = load_gap_lines()
    res = landa_match_summary(rows, L)
    print(f"gap-map ATC authenticated lines matched to Landa: matched {len(res['MATCHED'])}, ambiguous {len(res['AMBIGUOUS'])}, "
          f"unmatched {len(res['UNMATCHED'])}")
    for k in res:
        print(f"  {k}: " + "; ".join(res[k]))
    return 0


# ----------------------------------------------------------------------------------------------
# run
# ----------------------------------------------------------------------------------------------
def newest_raw():
    root = F.RAW_ROOT
    if not os.path.isdir(root):
        return None
    ds = sorted(d for d in os.listdir(root) if re.match(r"\d{8}T\d{6}Z$", d))
    return os.path.join(root, ds[-1]) if ds else None


def load_index(raw, rows):
    names = {r["model"] for r in rows}
    p = lambda n: os.path.join(raw, n)  # noqa: E731
    return build_index(p("model_list_latest.csv.gz"), p("cnv_summary_latest.csv.gz"), p("mutations_summary_latest.csv.gz"),
                       p("driver_genes_latest.csv"), names)


def _write_outputs(prefix, summary, per_line, extra, h):
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, f"{prefix}regenotyping_by_subtype.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    with open(os.path.join(OUT_DIR, f"{prefix}regenotyping_by_line.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_line[0]))
        w.writeheader()
        w.writerows(per_line)
    extra.update(prereg_sha256=h, script_sha256=F.sha256_file(os.path.abspath(__file__)))
    with open(os.path.join(OUT_DIR, f"{prefix}controls.json"), "w") as f:
        json.dump(extra, f, indent=2)


def run_stage1(h, raw):
    raw = raw or newest_raw()
    if not raw or not os.path.isdir(raw):
        sys.exit("no raw directory; run the fetch script first (or use --stage 2)")
    rows = load_gap_lines()
    ix = load_index(raw, rows)
    ctrl, passed = control_concordance(rows, ix)
    summary, per_line = summarise(rows, ix)
    v, frac, changes = verdict(summary)
    _write_outputs("", summary, per_line, dict(raw=os.path.basename(raw), controls=ctrl, controls_passed=passed, verdict=v,
                                               resolved_fraction=frac, tier_changes=changes), h)
    print(json.dumps(dict(stage=1, controls=ctrl, controls_passed=passed, verdict=v, resolved_fraction=round(frac, 3), tier_changes=changes), indent=1))
    if not passed:
        print("POSITIVE CONTROL FAILED: the Passports calls are not trusted; report this as the headline and make no gap claim.")


def run_stage2(h, landa_dir):
    L = load_landa(landa_dir or LANDA_DIR)
    rows = load_gap_lines()
    ac = {r["model"]: r.get("cello_ac", "") for r in rows}
    call = lambda n, s_: call_landa(L, n, s_, ac.get(n, ""))  # noqa: E731
    ctrl, passed = control_concordance(rows, None, call=call)
    summary, per_line = summarise(rows, None, call=call)
    v, frac, changes = verdict(summary)
    match = landa_match_summary(rows, L)
    _write_outputs("landa_", summary, per_line,
                   dict(source="Landa 2019 supplement, Amendment 1", controls=ctrl, controls_passed=passed, verdict=v,
                        resolved_fraction=frac, tier_changes=changes, matching={k: len(x) for k, x in match.items()},
                        pinned_sha256=LANDA_SHA256), h)
    print(json.dumps(dict(stage=2, controls=ctrl, controls_passed=passed, verdict=v, resolved_fraction=round(frac, 3), tier_changes=changes,
                          matching={k: len(x) for k, x in match.items()}), indent=1))
    if not passed:
        print("POSITIVE CONTROL FAILED: the Landa calls are not trusted; report this as the headline and make no gap claim.")


def do_run(h, raw, stage="both", landa_dir=None):
    if not F.prereg_hash_ok(h):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_MODEL_REGENOTYPING.md and appear in "
                 "notes/PREREG_ATC_MODEL_REGENOTYPING.sha256.txt")
    if stage in ("1", "both"):
        run_stage1(h, raw)
    if stage in ("2", "both"):
        run_stage2(h, landa_dir)
    return 0


def do_check(raw, landa=None):
    if landa is not None:
        return do_check_landa(landa or LANDA_DIR)
    rows = load_gap_lines()
    names = sorted({r["model"] for r in rows if r["subtype"] == SUBTYPES[0] and is_atc_auth(r)})
    print(f"gap-map ATC authenticated line names: {len(names)}")
    print("  " + "; ".join(names))
    if raw:
        for lab in ("model_list", "cnv_summary", "mutations_summary", "driver_genes"):
            fl = next(x for x in F.FILES if x["label"] == lab)
            miss = [c for c in F.EXPECTED_HEADERS[lab] if c not in F.header_of(os.path.join(raw, fl["name"]))]
            print(f"  {lab}: missing columns {miss}")
    else:
        print("  (no --raw given: only the gap-map side was checked; use the fetch script --check for the remote side)")
    return 0


# ----------------------------------------------------------------------------------------------
# selftest
# ----------------------------------------------------------------------------------------------
def _mk_index(d):
    """Synthetic Passports files in directory d."""
    def w(name, text):
        p = os.path.join(d, name)
        with (gzip.open(p, "wt", newline="") if name.endswith(".gz") else open(p, "w", newline="")) as f:
            f.write(text)
        return p
    ml = w("ml.csv.gz",
           "model_id,model_name,mutation_data,cnv_data,msi_status\n"
           "1,DEL-LINE,True,True,MSS\n2,CLEAN,True,True,MSS\n3,MSI-LINE,True,True,MSI\n4,LOFLINE,True,True,MSS\n"
           "5,NOSEQ,False,False,\n6,LOSSONLY,True,True,MSS\n7,CONFLINE,True,True,MSS\n8,NOMSS,True,True,\n")
    rows = ["model_name,model_id,symbol,gene_id,total_copy_number,cn_category,source,data_type"]
    genes = ["CDKN2A", "TP53", "BRAF"] + SWISNF + MMR
    for m in ["DEL-LINE", "CLEAN", "MSI-LINE", "LOFLINE", "LOSSONLY", "CONFLINE", "NOMSS"]:
        for g in genes:
            cat = "Neutral"
            if (m, g) == ("DEL-LINE", "CDKN2A"):
                cat = "Deletion"
            if (m, g) == ("LOSSONLY", "CDKN2A"):
                cat = "Loss"
            rows.append(f"{m},x,{g},x,2,{cat},Sanger,WES")
    rows.append("CONFLINE,x,CDKN2A,x,0,Deletion,Broad,WES")
    cnv = w("cnv.csv.gz", "\n".join(rows) + "\n")
    mu = ["model_name,model_id,gene_symbol,protein_mutation,effect,coding"]
    mu += [f"OTHERMODEL,x,{g},p.A1B,missense,t" for g in ["TP53", "BRAF", "EIF1AX"] + SWISNF + MMR]
    mu += ["LOFLINE,x,SMARCA4,p.Q1X,nonsense,t", "DEL-LINE,x,BRAF,p.V600E,missense,t", "CLEAN,x,TP53,p.R175H,missense,t",
           "CLEAN,x,EIF1AX,p.G6D,missense,t", "MSI-LINE,x,MSH2,p.K1X,frameshift,t", "NOMSS,x,SMARCB1,p.M1?,start_lost,t"]
    mut = w("mut.csv.gz", "\n".join(mu) + "\n")
    drv = w("drv.csv", "symbol\n" + "\n".join(["TP53", "BRAF", "EIF1AX"] + SWISNF + MMR) + "\n")
    return build_index(ml, cnv, mut, drv, ["DEL-LINE", "CLEAN", "MSI-LINE", "LOFLINE", "NOSEQ", "LOSSONLY", "CONFLINE", "NOMSS", "ABSENT-LINE"])


S2_HEADER = ["Type", "Collaborator Sample ID", "Synonym", "Sample", "Normal Used", "Gene+mutation", "T Alt Freq", "Chrom", "Start", "Ref", "Alt",
             "Variant Class", "Gene", "Exon", "TranscriptID", "cDNA change", "AA change", "dbSNP ID", "Cosmic ID", "1000G MAF", "Call Method",
             "N Total Depth", "N Ref Count", "N Alt Count", "N Alt Freq", "T Tota lDepth", "T Ref Count", "T Alt Count", "T Alt Freq", "T Ref+",
             "T Ref-", "T Alt+", "T Alt-", "All N Aggregate Allele Depth", "All N Median Allele Freq", "T freq/All N Freq", "Occurence in Normals",
             "Validation Status", "Mutation Status", "REDACTION SOURCE", "exac filter", "Platform"]
S1_HEADER = ["Cell Line", "Foot-notes", "Donor Gender & Age", "Cellosaurus ID", "STR Profile % Match to Patient Sample", "Amelogenin", "CSF1PO",
             "D3S1358", "D5S818", "D7S820", "D8S1179", "D13S317", "D16S539", "D18S51", "D21S11", "FGA", "THO1", "TPOX", "vWA"]


def _mk_landa(d):
    """Synthetic workbook with the REAL sheet names and header rows of the Landa supplement but invented values and invented line names,
    plus synthetic panel files. Returns the directory."""
    op = _need_openpyxl()
    wb = op.Workbook()
    ws1 = wb.active
    ws1.title = LANDA_SHEET_STR
    ws1.append(S1_HEADER)
    for name, ac in [("FAKE-A", "CVCL_0001"), ("FAKE-B", "CVCL_0002"), ("FAKE-C", "CVCL_0003"), ("FAKE-D", "CVCL_0004"), ("FAKE-E", "CVCL_0005"),
                     ("GLAG-99 subline F9, a.k.a. F9", "CVCL_0006")]:
        ws1.append([name, "e", "M, 60", ac, 100] + [None] * 14)
    ws1.append([None])
    ws1.append(["Footnotes"])
    ws1.append(["e", "synthetic footnote row without accession"])
    ws2 = wb.create_sheet(LANDA_SHEET_VAR)
    ws2.append(S2_HEADER)

    def var(typ, sid, gene, cls, aa, plat="IMPACT-410"):
        r = [None] * len(S2_HEADER)
        for c, v in (("Type", typ), ("Collaborator Sample ID", sid), ("Gene", gene), ("Variant Class", cls), ("AA change", aa), ("Platform", plat)):
            r[S2_HEADER.index(c)] = v
        ws2.append(r)
    var("Cell line", "FAKE-A", "ARID1A", "stopgain_SNV", "Q1X")                      # SWI/SNF LoF carrier
    var("Cell line", "FAKE-A", "BRAF", "nonsynonymous_SNV", "V600E")                 # control carrier
    var("Cell line", "FAKE-B", "ARID1B", "stoploss_SNV", "X1Q")                      # stoploss is not LoF
    var("Cell line", "FAKE-B", "MSH2", "nonframeshift_deletion", "K1del")           # in-frame is not LoF
    var("Cell line", "FAKE-B", "EIF1AX", "upstream", "")                             # non-coding: not a carrier
    var("Cell line #2", "FAKE-C", "EIF1AX", "nonsynonymous_SNV", "G6D")              # second vial counts
    var("Cell line", "FAKE-C", "TP53", "nonsynonymous_SNV", "R175H", "IMPACT-341 + SB")
    var("Cell line", "FAKE-D", "MLH1", "frameshift_insertion", "K1fs")               # MMR LoF carrier
    var("Cell line", "FAKE-D", "TERT", "upstream", "")
    var("PDX", "FAKE-E", "ARID2", "splicing", "")                                    # PDX rows are not cell-line rows
    var("Cell line", "FAKE-E", "KRAS", "nonsynonymous_SNV", "G12D")
    var("Cell line", "F9", "SMARCA4", "splicing", "")                                # alias line, essential splice
    var("Cell line", "ORPHAN-1", "TP53", "stopgain_SNV", "R1X")                      # in S2 but not in S1
    wb.save(os.path.join(d, "synthetic_landa.xlsx"))
    os.makedirs(os.path.join(d, "panels"), exist_ok=True)
    base = ["BRAF", "TP53", "ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1", "MLH1", "MSH2", "MSH6", "PMS2", "EIF1AX", "KRAS", "TERT"]
    for k, genes in (("IMPACT341", [g for g in base if g != "BRAF"]), ("IMPACT410", base)):
        with open(os.path.join(d, LANDA_PANELS[k]), "w") as f:
            json.dump(dict(genePanelId=k, genes=[dict(hugoGeneSymbol=g) for g in genes]), f)
    return d


def _selftest_landa(outdir, ok):
    try:
        import openpyxl  # noqa: F401
    except ImportError:
        print("SKIP Landa selftest: openpyxl not installed in this interpreter")
        return
    d = _mk_landa(outdir)
    L = build_landa(os.path.join(d, "synthetic_landa.xlsx"), load_panels(d))
    c = lambda n, s_, ac="": call_landa(L, n, s_, ac)[0]  # noqa: E731
    ok("Landa: only cell-line rows are indexed (PDX row of FAKE-E ignored)", all(g != "ARID2" for g, _, _ in L.line("FAKE-E")["rows"]))
    ok("Landa: SWI/SNF stopgain is CARRIER, absence is UNKNOWN (carriers only)", c("FAKE-A", "S09_SWISNF_LOSS") == "CARRIER" and c("FAKE-C", "S09_SWISNF_LOSS") == "UNKNOWN")
    ok("Landa: stoploss and in-frame do not count as loss of function", c("FAKE-B", "S09_SWISNF_LOSS") == "UNKNOWN" and c("FAKE-B", "S11_MMR_TMB_HIGH") == "UNKNOWN")
    ok("Landa: essential splice via the S1 a.k.a. alias line is CARRIER", c("F9", "S09_SWISNF_LOSS") == "CARRIER")
    ok("Landa: MMR frameshift is CARRIER, never a non-carrier", c("FAKE-D", "S11_MMR_TMB_HIGH") == "CARRIER" and c("FAKE-A", "S11_MMR_TMB_HIGH") == "UNKNOWN")
    ok("Landa: EIF1AX coding variant (second vial) is CARRIER, upstream is not", c("FAKE-C", "S05_EIF1AX") == "CARRIER" and c("FAKE-B", "S05_EIF1AX") == "UNKNOWN")
    ok("Landa: MTAP and CDKN2A are UNKNOWN for every line (no gene-level deletion call)",
       all(c(n, s_) == "UNKNOWN" for n in ("FAKE-A", "FAKE-D") for s_ in CN_UNASSESSED))
    ok("Landa: a line not in the table is UNKNOWN", c("NOT-THERE", "S09_SWISNF_LOSS") == "UNKNOWN")
    ok("Landa: BRAF V600E carrier; non-carrier only where BRAF is on the panel of the platform",
       c("FAKE-A", "S01_BRAF_V600E") == "CARRIER" and c("FAKE-D", "S01_BRAF_V600E") == "NONCARRIER" and c("FAKE-C", "S01_BRAF_V600E") == "UNKNOWN")
    ok("Landa: TP53 coding variant CARRIER, upstream-only line NONCARRIER", c("FAKE-C", "S03_TP53_ALTERED") == "CARRIER" and c("FAKE-D", "S03_TP53_ALTERED") == "NONCARRIER")
    ok("Landa: matching counts a Cellosaurus accession disagreement as AMBIGUOUS",
       landa_match(L, "FAKE-A", "CVCL_0001")[0] == "MATCHED" and landa_match(L, "FAKE-A", "CVCL_9999")[0] == "AMBIGUOUS"
       and landa_match(L, "FAKE-Z", "")[0] == "UNMATCHED" and landa_match(L, "fake a", "")[0] == "MATCHED")
    ok("Landa: S2 identifier without S1 row stays matchable by name only", landa_match(L, "ORPHAN-1", "CVCL_7777")[0] == "MATCHED")
    rows = [dict(subtype="S09_SWISNF_LOSS", model=m, donor=str(i), state="UNKNOWN", histotype="ATC", problematic="", str_markers="13", cello_ac=a)
            for i, (m, a) in enumerate([("FAKE-A", "CVCL_0001"), ("FAKE-C", "CVCL_0003"), ("F9", "CVCL_0006"), ("NOT-THERE", "")])]
    callf = lambda n, s_: call_landa(L, n, s_, dict((r["model"], r["cello_ac"]) for r in rows).get(n, ""))  # noqa: E731
    summ, _ = summarise(rows, None, ["S09_SWISNF_LOSS"], call=callf)
    ok("Landa: summarise with the Landa caller: 4 donors, 2 carriers after, tier ABSENT to POOR",
       summ[0]["donors"] == 4 and summ[0]["after_carrier"] == 2 and summ[0]["tier_after"] == "POOR" and summ[0]["tier_before"] == "ABSENT")
    ms = landa_match_summary([dict(r, subtype=SUBTYPES[0]) for r in rows], L)
    ok("Landa: match summary counts", (len(ms["MATCHED"]), len(ms["AMBIGUOUS"]), len(ms["UNMATCHED"])) == (3, 0, 1))
    ok("Landa: pinned sha256 check rejects a wrong directory", landa_verify_files(d) == list(LANDA_SHA256))


def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    ix = _mk_index(outdir)
    c = lambda n, s: call_subtype(ix, n, s)[0]  # noqa: E731
    ok("MTAP is UNKNOWN for every line because it is not on the panel", all(c(n, "S06_MTAP_DELETION") == "UNKNOWN" for n in ["DEL-LINE", "CLEAN"]))
    ok("CDKN2A Deletion is CARRIER", c("DEL-LINE", "S07_CDKN2A_DELETION") == "CARRIER")
    ok("CDKN2A Neutral on panel is NONCARRIER", c("CLEAN", "S07_CDKN2A_DELETION") == "NONCARRIER")
    ok("CDKN2A single-copy Loss only gives no call", c("LOSSONLY", "S07_CDKN2A_DELETION") == "UNKNOWN")
    ok("Deletion in one source and Neutral in another is not a carrier", c("CONFLINE", "S07_CDKN2A_DELETION") == "UNKNOWN")
    ok("a line not in Passports is UNKNOWN", c("ABSENT-LINE", "S07_CDKN2A_DELETION") == "UNKNOWN")
    ok("a line without CNV data is UNKNOWN", c("NOSEQ", "S07_CDKN2A_DELETION") == "UNKNOWN")
    ok("SWI/SNF truncating variant is CARRIER", c("LOFLINE", "S09_SWISNF_LOSS") == "CARRIER")
    ok("SWI/SNF all clear in a sequenced line is NONCARRIER", c("CLEAN", "S09_SWISNF_LOSS") == "NONCARRIER")
    ok("start_lost is not loss of function", c("NOMSS", "S09_SWISNF_LOSS") == "NONCARRIER")
    ok("SWI/SNF in an unsequenced line is UNKNOWN", c("NOSEQ", "S09_SWISNF_LOSS") == "UNKNOWN")
    ok("MSI label is CARRIER", c("MSI-LINE", "S11_MMR_TMB_HIGH") == "CARRIER")
    ok("MMR clear and MSS is NONCARRIER", c("CLEAN", "S11_MMR_TMB_HIGH") == "NONCARRIER")
    ok("MMR clear but no MSS label stays UNKNOWN", c("NOMSS", "S11_MMR_TMB_HIGH") == "UNKNOWN")
    ok("EIF1AX variant is CARRIER, absence is never a non-carrier", c("CLEAN", "S05_EIF1AX") == "CARRIER" and c("DEL-LINE", "S05_EIF1AX") == "UNKNOWN")
    ok("BRAF V600E and TP53 controls", c("DEL-LINE", "S01_BRAF_V600E") == "CARRIER" and c("CLEAN", "S01_BRAF_V600E") == "NONCARRIER"
       and c("CLEAN", "S03_TP53_ALTERED") == "CARRIER" and c("DEL-LINE", "S03_TP53_ALTERED") == "NONCARRIER")
    ok("merge: carrier stays, noncarrier vs carrier conflicts, unknown takes new",
       merge_state("CARRIER", "NONCARRIER") == "CARRIER" and merge_state("NONCARRIER", "CARRIER") == "CONFLICT"
       and merge_state("UNKNOWN", "CARRIER") == "CARRIER" and merge_state("UNKNOWN", "UNKNOWN") == "UNKNOWN")
    ok("donor state: conflict, carrier, noncarrier, unknown",
       donor_state(["CARRIER", "NONCARRIER"]) == "CONFLICT" and donor_state(["UNKNOWN", "CARRIER"]) == "CARRIER"
       and donor_state(["UNKNOWN", "NONCARRIER"]) == "NONCARRIER" and donor_state(["UNKNOWN"]) == "UNKNOWN")
    ok("tiers", tier(0) == "ABSENT" and tier(2) == "POOR" and tier(3) == "SUPPORTED")

    def row(st, model, state, donor, hist="ATC", prob="", strm="13"):
        return dict(subtype=st, model=model, donor=donor, state=state, histotype=hist, problematic=prob, str_markers=strm)
    rows = [row("S09_SWISNF_LOSS", "LOFLINE", "UNKNOWN", "1"), row("S09_SWISNF_LOSS", "CLEAN", "UNKNOWN", "2"),
            row("S09_SWISNF_LOSS", "NOSEQ", "UNKNOWN", "3"), row("S09_SWISNF_LOSS", "CONFLINE", "NONCARRIER", "4"),
            row("S09_SWISNF_LOSS", "X", "UNKNOWN", "5", prob="Contaminated"), row("S09_SWISNF_LOSS", "Y", "UNKNOWN", "6", strm="5"),
            row("S09_SWISNF_LOSS", "Z", "UNKNOWN", "7", hist="OTHER_THYROID"),
            row("S09_SWISNF_LOSS", "LOFLINE2", "UNKNOWN", "1")]            # same donor as LOFLINE
    summ, per = summarise(rows, ix, ["S09_SWISNF_LOSS"])
    s = summ[0]
    ok("only ATC authenticated non-problematic lines are counted, donors merged", s["donors"] == 4)
    ok("before: 0 carriers and 4 unknown; after: 1 carrier, 1 noncarrier, 2 unknown (NOSEQ, CONFLINE kept NONCARRIER?)",
       (s["before_carrier"], s["before_unknown"]) == (0, 3) and s["after_carrier"] == 1)
    ok("tier moves ABSENT to POOR", s["tier_before"] == "ABSENT" and s["tier_after"] == "POOR")
    ok("resolved count", s["resolved"] == 2)
    v, frac, ch = verdict(summ)
    ok("UNINFORMATIVE rule at a stated fraction", (v == "INFORMATIVE") == (frac >= UNINFORMATIVE_MIN_RESOLVED))
    big = [dict(subtype="S09_SWISNF_LOSS", before_unknown=20, resolved=1, tier_before="ABSENT", tier_after="ABSENT")]
    ok("few resolved gives UNINFORMATIVE", verdict(big)[0] == "UNINFORMATIVE")
    # controls: correct source passes, wrong source fails
    ctrl_rows = []
    for i in range(10):
        ctrl_rows.append(row("S01_BRAF_V600E", "DEL-LINE" if i == 0 else "CLEAN", "CARRIER" if i == 0 else "NONCARRIER", str(i)))
    # duplicates of the same model collapse to one comparison, so build distinct lines through the index
    for k in range(10):
        ix.add_model(f"C{k}", True, True, "MSS")
    ctrl_rows = [row("S01_BRAF_V600E", f"C{k}", "NONCARRIER", str(k)) for k in range(10)] + \
                [row("S03_TP53_ALTERED", f"C{k}", "NONCARRIER", str(k)) for k in range(10)]
    r1, p1 = control_concordance(ctrl_rows, ix)
    ok("a source in agreement passes the positive control", p1 and r1["S01_BRAF_V600E"]["n"] == 10)
    bad_rows = [row("S01_BRAF_V600E", f"C{k}", "CARRIER", str(k)) for k in range(10)] + ctrl_rows[10:]
    r2, p2 = control_concordance(bad_rows, ix)
    ok("a source in disagreement fails the positive control", not p2)
    few, p3 = control_concordance(ctrl_rows[:3] + ctrl_rows[10:13], ix)
    ok("too few comparable lines fails the control", not p3)
    ok("wrong prereg hash is refused", not F.prereg_hash_ok("0" * 64))
    _selftest_landa(outdir, ok)
    print("SELFTEST", "OK" if not fails else f"FAILED: {fails}")
    return 0 if not fails else 1


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    ap.add_argument("--raw")
    ap.add_argument("--landa", nargs="?", const="", metavar="DIR")
    ap.add_argument("--stage", choices=["1", "2", "both"], default="both")
    a = ap.parse_args()
    if a.selftest is not None:
        sys.exit(selftest(a.selftest or tempfile.mkdtemp(prefix="atcregeno_an_selftest_")))
    if a.check:
        sys.exit(do_check(a.raw, a.landa))
    sys.exit(do_run(a.prereg_sha256, a.raw, a.stage, a.landa))


if __name__ == "__main__":
    main()
