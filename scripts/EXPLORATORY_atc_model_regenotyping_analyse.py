#!/usr/bin/env python3
"""EXPLORATORY ATC model re-genotyping: analysis, implementing notes/PREREG_ATC_MODEL_REGENOTYPING.md.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only (every rule branch, controls, tiers); no network
  --check                     local, BLINDED: confirms the gap-map table is present, lists the ATC authenticated line names and
                              whether each has an entry in the downloaded files (names only); with --raw DIR also checks headers.
                              Reads no genotype value of the blinded genes.
  --run --prereg-sha256 HEX   the real analysis on a raw directory (--raw DIR, default: newest under data/atc_model_regenotyping_raw/).
                              Refuses unless HEX equals the sha256 of the preregistration and appears in its .sha256.txt.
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


def summarise(rows, ix, subtypes=SUBTYPES):
    """rows: gap-map line rows. Returns (per_subtype list of dict, per_line list of dict)."""
    out, per_line = [], []
    for st in subtypes:
        lines = [r for r in rows if r["subtype"] == st and is_atc_auth(r)]
        before, after = {}, {}
        for r in lines:
            new, why = call_subtype(ix, r["model"], st)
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


def control_concordance(rows, ix):
    """BRAF V600E and TP53: Passports call vs gap-map call for non-problematic thyroid lines present in both with both calls known."""
    res = {}
    for st in CONTROLS:
        agree = n = 0
        seen = set()
        for r in rows:
            if r["subtype"] != st or r["problematic"].strip() or r["state"] not in ("CARRIER", "NONCARRIER") or r["model"] in seen:
                continue
            new, _ = call_subtype(ix, r["model"], st)
            if new in ("CARRIER", "NONCARRIER"):
                seen.add(r["model"])
                n += 1
                agree += new == r["state"]
        res[st] = dict(n=n, agree=agree, concordance=(agree / n if n else None))
    passed = all(v["n"] >= CONTROL_MIN_LINES and v["concordance"] is not None and v["concordance"] >= CONTROL_MIN_CONCORDANCE for v in res.values())
    return res, passed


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


def do_run(h, raw):
    if not F.prereg_hash_ok(h):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_MODEL_REGENOTYPING.md and appear in "
                 "notes/PREREG_ATC_MODEL_REGENOTYPING.sha256.txt")
    raw = raw or newest_raw()
    if not raw or not os.path.isdir(raw):
        sys.exit("no raw directory; run the fetch script first")
    rows = load_gap_lines()
    ix = load_index(raw, rows)
    ctrl, passed = control_concordance(rows, ix)
    summary, per_line = summarise(rows, ix)
    v, frac, changes = verdict(summary)
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, "regenotyping_by_subtype.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    with open(os.path.join(OUT_DIR, "regenotyping_by_line.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_line[0]))
        w.writeheader()
        w.writerows(per_line)
    with open(os.path.join(OUT_DIR, "controls.json"), "w") as f:
        json.dump(dict(raw=os.path.basename(raw), controls=ctrl, controls_passed=passed, verdict=v, resolved_fraction=frac,
                       tier_changes=changes, prereg_sha256=h, script_sha256=F.sha256_file(os.path.abspath(__file__))), f, indent=2)
    print(json.dumps(dict(controls=ctrl, controls_passed=passed, verdict=v, resolved_fraction=round(frac, 3), tier_changes=changes), indent=1))
    if not passed:
        print("POSITIVE CONTROL FAILED: the Passports calls are not trusted; report this as the headline and make no gap claim.")
    return 0


def do_check(raw):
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
    a = ap.parse_args()
    if a.selftest is not None:
        sys.exit(selftest(a.selftest or tempfile.mkdtemp(prefix="atcregeno_an_selftest_")))
    if a.check:
        sys.exit(do_check(a.raw))
    sys.exit(do_run(a.prereg_sha256, a.raw))


if __name__ == "__main__":
    main()
