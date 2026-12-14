#!/usr/bin/env python3
"""EXPLORATORY ATC basket enrolment: coding sheets, agreement, result tables and controls (notes/PREREG_ATC_BASKET_ENROLMENT.md).

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use. No clinician has reviewed any part of it.
Registry results are sponsor-chosen summaries; a missing thyroid row is not proof that no thyroid patient was enrolled.
No network access in this script.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only (extraction, statistics, agreement, population, groups, controls, informativeness
                              gate, staging end to end); writes only into DIR
  --check                     local-only: gap-map inputs load, counts of CLOSED candidate trials by final eligibility group
                              (status and codes only; no results information), regexes compile; no raw snapshot is read
  --run --prereg-sha256 HEX [--raw DIR]
                              refuses unless HEX equals the sha256 of notes/PREREG_ATC_BASKET_ENROLMENT.md and appears in
                              notes/PREREG_ATC_BASKET_ENROLMENT.sha256.txt. Reads the snapshot written by
                              EXPLORATORY_atc_basket_enrolment_fetch.py --run (latest under data/atc_basket_enrolment_raw/ unless --raw).
                              Stage 1: extracts the evidence packets and writes the BLANK coding sheets (coder columns empty,
                                       rows shuffled with a fixed seed), then stops.
                              Stage 2 (both coder files filled): validates codes, computes agreement, writes the adjudication list.
                              Stage 3 (adjudication list filled): writes the final codes and the result tables and controls.
                              Ambiguous results text is never decided automatically.

Run with:  python3 -I scripts/EXPLORATORY_atc_basket_enrolment_build.py --check
"""
import argparse
import csv
import importlib.util
import json
import math
import os
import random
import re
import statistics
import sys
import tempfile
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


FE = _load("basketfetch", "EXPLORATORY_atc_basket_enrolment_fetch.py")

OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_basket_enrolment")
RAW_ROOT = FE.RAW_ROOT
PREREG, PREREG_SHA = FE.PREREG, FE.PREREG_SHA

# ----------------------------------------------------------------------------------------------
# Frozen constants (pre-registration sections 5 to 9)
# ----------------------------------------------------------------------------------------------
CFG = dict(
    SEED=20261214,
    BOOT=2000,
    KAPPA_MIN=0.70,
    MIN_ASSESSABLE_SB=25,        # primary quantity is uninformative below this many assessable SB (no CATCHALL) trials
    MIN_ONCOLOGY_SB=25,          # not-assessable share is uninformative below this many oncology SB (no CATCHALL) trials with results
    POS_MIN_N=4, POS_MIN_PROP=0.50,       # positive control: thyroid-named trials
    NEG_MIN_N=10, NEG_MAX_PROP=0.05,      # negative control: closed-list / explicitly excluded trials
)
CODES = ["THYROID_ENROLLED_N", "THYROID_MENTIONED_NO_N", "BREAKDOWN_NO_THYROID", "BREAKDOWN_OTHER_AMBIGUOUS", "NO_TUMOUR_BREAKDOWN", "NOT_ONCOLOGY_NA"]
ENR, MEN, BND, AMB, NOB, NON = CODES
HISTOLOGIES = ["", "ATC", "NON_ATC_THYROID", "UNSPECIFIED_THYROID", "MIXED"]
FLAGS = ["LISTED_ZERO", "FALSE_POSITIVE_HITS_ONLY", "SINGLE_TUMOUR_STATED", "N_CONFLICT", "HEME_ONLY", "HEALTHY_VOLUNTEERS",
         "NO_PARTICIPANT_DATA", "ATC_NOT_SEPARATED", "PACKET_INCOMPLETE"]
GROUPS = ["TN", "SB", "SB+CATCHALL", "TX", "TX_NEG", "TX_X3", "ND"]      # TX_NEG and TX_X3 are subsets of TX
CODER_COLS = ["code", "thyroid_n", "atc_n", "histology", "flag", "note"]

# ----------------------------------------------------------------------------------------------
# Recall aids (coders decide; a hit is never a code)
# ----------------------------------------------------------------------------------------------
STRONG_RE = re.compile(r"thyro|\bATC\b|\bPDTC\b|\bDTC\b|\bPTC\b|\bFTC\b|\bMTC\b|\bRAI[- ]?(refractory|R)\b|\bRAIR\b|radio-?iodine|radioactive iodine", re.I)
WEAK_RE = re.compile(r"anaplastic|papillary|follicular|medullary|h[uü]rthle|oncocytic|undifferentiated|poorly differentiated|differentiated (carcinoma|cancer)", re.I)
FP_RE = re.compile(r"thyroid[- ](stimulating|function|hormone|peroxidase|disease|dysfunction|disorder|stimulat)|\bTSH\b|hypothyroid|hyperthyroid|thyroiditis|thyroxine|"
                   r"thyrotropin|thyrotox|anti-?thyroid|\bT[34]\b|free T4", re.I)
ATC_RE = re.compile(r"anaplastic[^.;|]{0,40}thyroid|thyroid[^.;|]{0,40}anaplastic|undifferentiated[^.;|]{0,30}thyroid|\bATC\b", re.I)
TUMOUR_RE = re.compile(r"tumou?r|cancer|carcinoma|neoplas|malignan|lymphoma|leuk[a]?emia|melanoma|sarcoma|glioma|blastoma|myeloma|NSCLC|SCLC|histolog|primary site|"
                       r"site of (disease|origin|primary)|diagnosis|indication|lung|breast|colorectal|colon|rectal|ovar|prostat|pancrea|gastric|stomach|oesophag|esophag|"
                       r"hepat|liver|biliar|cholangio|renal|kidney|bladder|urothel|cervi|endometri|head and neck|nasopharyn|brain|mesothelioma|GIST|neuroendocrine|thyro", re.I)
DEMOG_RE = re.compile(r"^\s*(age|sex|gender|race|ethnic|region of enrol|country|height|weight|body|bmi|ecog|performance|karnofsky|smok|geographic)", re.I)
DEDICATED_RE = re.compile(r"thyroid", re.I)


def _s(x):
    return x if isinstance(x, str) else ""


def _flat(x, n=400):
    return re.sub(r"\s+", " ", _s(x)).strip()[:n]


# ----------------------------------------------------------------------------------------------
# Statistics (same definitions as the gap-map build script)
# ----------------------------------------------------------------------------------------------
def _cdf(k, n, p):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))


def clopper_pearson(k, n, alpha=0.05):
    """Exact two-sided binomial interval. (nan, nan) when n == 0."""
    if n == 0:
        return (float("nan"), float("nan"))

    def bis(pred):
        lo, hi = 0.0, 1.0
        for _ in range(80):
            mid = (lo + hi) / 2
            if pred(mid):
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    lo = 0.0 if k == 0 else bis(lambda p: 1 - _cdf(k - 1, n, p) < alpha / 2)
    hi = 1.0 if k == n else bis(lambda p: _cdf(k, n, p) > alpha / 2)
    return (lo, hi)


def cohen_kappa(x, y):
    assert len(x) == len(y) and x
    n = len(x)
    cats = sorted(set(x) | set(y))
    po = sum(a == b for a, b in zip(x, y)) / n
    pe = sum((x.count(c) / n) * (y.count(c) / n) for c in cats)
    return 1.0 if pe == 1 else (po - pe) / (1 - pe)


def kappa_ci(x, y, B, seed):
    rng = random.Random(seed)
    n, ks = len(x), []
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        ks.append(cohen_kappa([x[i] for i in idx], [y[i] for i in idx]))
    ks.sort()
    return ks[int(0.025 * B)], ks[int(0.975 * B) - 1]


def write_csv(path, rows, cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = cols or (list(rows[0].keys()) if rows else [])
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


# ----------------------------------------------------------------------------------------------
# Gap-map inputs and eligibility groups
# ----------------------------------------------------------------------------------------------
def elig_group(code, flag):
    """Final gap-map eligibility code and flag -> analysis group (a trial belongs to exactly one of TN, SB, SB+CATCHALL, TX, ND)."""
    if code == "TN":
        return "TN"
    if code == "SB":
        return "SB+CATCHALL" if flag == "CATCHALL" else "SB"
    if code == "TX":
        return "TX"
    return "ND"


def memberships(code, flag):
    """Groups a trial counts in: its own plus the control subsets of TX (TX_NEG = explicit exclusion or closed list; TX_X3 = non-anaplastic thyroid only)."""
    g = elig_group(code, flag)
    out = [g]
    if g == "TX" and flag in ("X1_EXPLICIT", "X2_CLOSED_LIST"):
        out.append("TX_NEG")
    if g == "TX" and flag == "X3_NONATC_THYROID_ONLY":
        out.append("TX_X3")
    return out


def load_gap_inputs(cand_csv=FE.CAND_CSV, elig_csv=FE.ELIG_CSV, match_csv=FE.MATCH_CSV):
    status = {}
    for r in read_csv(cand_csv):
        status.setdefault(r["nct"], r["status"])
    elig = {r["nct"]: (r["code"], r["flag"]) for r in read_csv(elig_csv)}
    match = {}
    for r in read_csv(match_csv):
        cur = match.get(r["nct"], "NONE")
        match[r["nct"]] = "FULL" if "FULL" in (cur, r["code"]) else "PARTIAL" if "PARTIAL" in (cur, r["code"]) else "NONE"
    return status, elig, match


def local_closed_counts(status, elig, match):
    """Counts of CLOSED candidate trials (gap-map snapshot status, not open) by group. Status and codes only: no outcome information."""
    out = {}
    for label, pred in [("closed", lambda n: True), ("closed_matched", lambda n: match.get(n, "NONE") != "NONE"),
                        ("completed_matched", lambda n: match.get(n, "NONE") != "NONE" and status[n] == "COMPLETED"),
                        ("completed_or_terminated_matched", lambda n: match.get(n, "NONE") != "NONE" and status[n] in ("COMPLETED", "TERMINATED"))]:
        c = Counter()
        for n, st in status.items():
            if st in FE.OPEN_STATUSES or n not in elig or not pred(n):
                continue
            c[elig_group(*elig[n])] += 1
            for g in memberships(*elig[n])[1:]:
                c[g] += 1
        out[label] = {g: c.get(g, 0) for g in GROUPS}
    return out


# ----------------------------------------------------------------------------------------------
# Extraction of the evidence packet from ONE record (pure function; unit-tested on synthetic records)
# ----------------------------------------------------------------------------------------------
def scan(text):
    m = STRONG_RE.search(text or "")
    if m:
        return "STRONG", m.group(0)
    m = WEAK_RE.search(text or "")
    if m:
        return "WEAK", m.group(0)
    return None


def gmap(groups):
    return {g.get("id"): _s(g.get("title")) for g in groups or []}


def _vals(measurements, gt):
    return "; ".join(f"{x.get('groupId')}({gt.get(x.get('groupId'), '?')[:28]})={x.get('value', '')}" for x in measurements or [])


def render_measure(m, gt, only_class=None, only_cat=None, cap=6000):
    unit = _s(m.get("unitOfMeasure"))
    lines = [f"MEASURE: {_flat(m.get('title'), 200)} [{_s(m.get('paramType'))}; {unit}]" + (f" :: {_flat(m.get('description'), 300)}" if m.get("description") else "")]
    for d in m.get("denoms") or []:
        lines.append("  DENOM (" + _s(d.get("units")) + "): " + _vals(d.get("counts"), gt))
    for c in m.get("classes") or []:
        if only_class is not None and c is not only_class:
            continue
        lines.append(f"  CLASS: {_flat(c.get('title'), 160) or '(untitled)'}")
        for d in c.get("denoms") or []:
            lines.append("    CLASS DENOM (" + _s(d.get("units")) + "): " + _vals(d.get("counts"), gt))
        for cat in c.get("categories") or []:
            if only_cat is not None and cat is not only_cat:
                continue
            lines.append(f"    CAT: {_flat(cat.get('title'), 160) or '(untitled)'} :: " + _vals(cat.get("measurements"), gt))
    t = "\n".join(lines)
    return t if len(t) <= cap else t[:cap] + f"\n  [... {len(t) - cap} characters cut from this measure]"


def label_line(m, limit=40):
    cl = [_flat(c.get("title"), 80) for c in m.get("classes") or [] if c.get("title")]
    ct = [_flat(k.get("title"), 80) for c in m.get("classes") or [] for k in c.get("categories") or [] if k.get("title")]
    cut = lambda xs: " | ".join(xs[:limit]) + (f" | [... {len(xs) - limit} more]" if len(xs) > limit else "")
    return f"- {_flat(m.get('title'), 160)} [{_s(m.get('paramType'))}; {_s(m.get('unitOfMeasure'))}]" + (f" CLASSES: {cut(cl)}" if cl else "") + (f" CATEGORIES: {cut(ct)}" if ct else "")


def extract_packet(study):
    """Structured fields searched (pre-registration section 4): results groups (participant flow, baseline, outcome, adverse-event groups)
    titles and descriptions, period titles, baseline measure / class / category titles, outcome measure titles and descriptions, outcome
    class / category titles, and the protocol arm-group labels and descriptions. Adverse-event TERMS and free-text limitations are NOT searched."""
    p = study.get("protocolSection") or {}
    rs = study.get("resultsSection") or {}
    bl = rs.get("baselineCharacteristicsModule") or {}
    pf = rs.get("participantFlowModule") or {}
    oc = (rs.get("outcomeMeasuresModule") or {}).get("outcomeMeasures") or []
    ae = (rs.get("adverseEventsModule") or {}).get("eventGroups") or []
    arms = (p.get("armsInterventionsModule") or {}).get("armGroups") or []
    bgt = gmap(bl.get("groups"))
    hits, tum = [], []

    def add(section, path, text, ctx):
        s = scan(text)
        if s:
            hits.append(dict(section=section, path=path, strength=s[0], term=s[1], fp_hint=bool(FP_RE.search(text)), atc_hint=bool(ATC_RE.search(text)),
                             text=_flat(text), context=ctx()))

    def tumour(path, text):
        if TUMOUR_RE.search(text or ""):
            tum.append(f"{path} :: {_flat(text, 120)}")

    def flow_counts(gid):
        out = []
        for per in pf.get("periods") or []:
            for ms in per.get("milestones") or []:
                for a in ms.get("achievements") or []:
                    if a.get("groupId") == gid:
                        out.append(f"{_s(per.get('title'))}/{_s(ms.get('type'))}={a.get('numSubjects', '')}")
        return "; ".join(out)

    # participant flow
    for g in pf.get("groups") or []:
        for k in ("title", "description"):
            add("flow", f"flow.group[{g.get('id')}].{k}", _s(g.get(k)), lambda g=g: f"FLOW GROUP {g.get('id')} '{_flat(g.get('title'), 200)}': {_flat(g.get('description'), 500)} || counts: {flow_counts(g.get('id'))}")
        tumour(f"flow.group[{g.get('id')}]", _s(g.get("title")))
    for per in pf.get("periods") or []:
        add("flow", f"flow.period.title", _s(per.get("title")), lambda per=per: f"FLOW PERIOD '{_flat(per.get('title'), 200)}'")
    # baseline
    for g in bl.get("groups") or []:
        for k in ("title", "description"):
            add("baseline", f"baseline.group[{g.get('id')}].{k}", _s(g.get(k)),
                lambda g=g: f"BASELINE GROUP {g.get('id')} '{_flat(g.get('title'), 200)}': {_flat(g.get('description'), 500)} || denominators: "
                            + "; ".join(f"{_s(d.get('units'))}={c.get('value')}" for d in bl.get("denoms") or [] for c in d.get("counts") or [] if c.get("groupId") == g.get("id")))
        tumour(f"baseline.group[{g.get('id')}]", _s(g.get("title")))
    for mi, m in enumerate(bl.get("measures") or []):
        mt = _flat(m.get("title"), 80)
        for k in ("title", "description"):
            add("baseline", f"baseline.measure[{mi}] '{mt}'.{k}", _s(m.get(k)), lambda m=m: render_measure(m, bgt))
        tumour(f"baseline.measure[{mi}].title", _s(m.get("title")))
        for ci, c in enumerate(m.get("classes") or []):
            add("baseline", f"baseline.measure[{mi}] '{mt}' > class '{_flat(c.get('title'), 60)}'", _s(c.get("title")), lambda m=m, c=c: render_measure(m, bgt, only_class=c))
            tumour(f"baseline.measure[{mi}] '{mt}' > class", _s(c.get("title")))
            for cat in c.get("categories") or []:
                add("baseline", f"baseline.measure[{mi}] '{mt}' > class '{_flat(c.get('title'), 40)}' > category '{_flat(cat.get('title'), 60)}'", _s(cat.get("title")),
                    lambda m=m, c=c, cat=cat: render_measure(m, bgt, only_class=c, only_cat=cat))
                tumour(f"baseline.measure[{mi}] '{mt}' > category", _s(cat.get("title")))
    # outcomes
    for oi, o in enumerate(oc):
        ogt = gmap(o.get("groups"))
        ot = _flat(o.get("title"), 80)
        for k in ("title", "description"):
            add("outcome", f"outcome[{oi}] '{ot}'.{k}", _s(o.get(k)),
                lambda o=o, ogt=ogt: f"OUTCOME [{_s(o.get('type'))}] {_flat(o.get('title'), 200)} || groups: " + " | ".join(f"{i} '{t[:60]}'" for i, t in ogt.items())
                                     + " || denominators: " + "; ".join(_vals(d.get("counts"), ogt) for d in o.get("denoms") or []))
        tumour(f"outcome[{oi}].title", _s(o.get("title")))
        for g in o.get("groups") or []:
            for k in ("title", "description"):
                add("outcome", f"outcome[{oi}] '{ot}' > group[{g.get('id')}].{k}", _s(g.get(k)),
                    lambda g=g, o=o, ogt=ogt: f"OUTCOME GROUP {g.get('id')} '{_flat(g.get('title'), 200)}': {_flat(g.get('description'), 500)} || outcome '{_flat(o.get('title'), 120)}' denominators: "
                                              + "; ".join(_vals(d.get("counts"), ogt) for d in o.get("denoms") or []))
            tumour(f"outcome[{oi}] group[{g.get('id')}]", _s(g.get("title")))
        for c in o.get("classes") or []:
            add("outcome", f"outcome[{oi}] '{ot}' > class '{_flat(c.get('title'), 60)}'", _s(c.get("title")), lambda o=o, c=c, ogt=ogt: render_measure(o, ogt, only_class=c))
            tumour(f"outcome[{oi}] '{ot}' > class", _s(c.get("title")))
            for cat in c.get("categories") or []:
                add("outcome", f"outcome[{oi}] '{ot}' > category '{_flat(cat.get('title'), 60)}'", _s(cat.get("title")), lambda o=o, c=c, cat=cat, ogt=ogt: render_measure(o, ogt, only_class=c, only_cat=cat))
                tumour(f"outcome[{oi}] '{ot}' > category", _s(cat.get("title")))
    # adverse-event groups (titles and descriptions only)
    for g in ae:
        for k in ("title", "description"):
            add("adverse_event_group", f"ae.group[{g.get('id')}].{k}", _s(g.get(k)), lambda g=g: f"AE GROUP {g.get('id')} '{_flat(g.get('title'), 200)}': {_flat(g.get('description'), 500)}")
    # protocol arm groups
    for a in arms:
        for k in ("label", "description"):
            add("protocol_arm", f"protocol.armGroup '{_flat(a.get('label'), 60)}'.{k}", _s(a.get(k)),
                lambda a=a: f"ARM '{_flat(a.get('label'), 200)}' [{_s(a.get('type'))}]: {_flat(a.get('description'), 600)}")

    # packet sections ------------------------------------------------------------------
    cap = lambda t, n: t if len(t) <= n else t[:n] + f"\n[... {len(t) - n} characters cut; regex hits are never cut]"
    blabels = "\n".join(label_line(m) for m in bl.get("measures") or []) or "(no baseline measures)"
    btables = "\n".join(render_measure(m, bgt) for m in bl.get("measures") or [] if not DEMOG_RE.search(_s(m.get("title")))) or "(none beyond demographic measures)"
    bgroups = "\n".join(f"{g.get('id')}: {_flat(g.get('title'), 160)} :: {_flat(g.get('description'), 300)}" for g in bl.get("groups") or []) or "(none)"
    bden = "\n".join(f"{_s(d.get('units'))}: " + _vals(d.get("counts"), bgt) for d in bl.get("denoms") or [])
    fgroups = "\n".join(f"{g.get('id')}: {_flat(g.get('title'), 160)} :: {_flat(g.get('description'), 300)}" for g in pf.get("groups") or [])
    fcounts = "\n".join(f"{_s(per.get('title'))} / {_s(ms.get('type'))}: " + "; ".join(f"{a.get('groupId')}={a.get('numSubjects', '')}" for a in ms.get("achievements") or [])
                        for per in pf.get("periods") or [] for ms in per.get("milestones") or [])
    def olabel(o):
        lab = [_flat(c.get("title"), 50) for c in o.get("classes") or [] if c.get("title")] + [_flat(k.get("title"), 50) for c in o.get("classes") or [] for k in c.get("categories") or [] if k.get("title")]
        return (f"- [{_s(o.get('type'))}] {_flat(o.get('title'), 160)} || GROUPS: " + " | ".join(_flat(g.get("title"), 60) for g in o.get("groups") or [])
                + (" || CLASS/CATEGORY LABELS: " + " | ".join(lab[:40]) + (f" | [... {len(lab) - 40} more]" if len(lab) > 40 else "") if lab else ""))
    olabels = "\n".join(olabel(o) for o in oc) or "(no outcome measures)"
    armtxt = "\n".join(f"{_flat(a.get('label'), 160)} [{_s(a.get('type'))}]: {_flat(a.get('description'), 400)}" for a in arms)
    hit_txt = "\n\n".join(f"H{i:02d} [{h['strength']}{'; FP-HINT' if h['fp_hint'] else ''}{'; ATC-HINT' if h['atc_hint'] else ''}] {h['section']} :: {h['path']} :: matched '{h['term']}'\n{h['context']}"
                          for i, h in enumerate(hits, 1)) or "(no regex hit in any searched field)"
    return dict(
        n_hits_strong=sum(h["strength"] == "STRONG" for h in hits), n_hits_weak=sum(h["strength"] == "WEAK" for h in hits),
        n_hits_strong_not_fp_hint=sum(h["strength"] == "STRONG" and not h["fp_hint"] for h in hits),
        atc_hint=any(h["atc_hint"] for h in hits), has_flow=bool(pf.get("groups")), has_baseline=bool(bl.get("measures")), has_outcomes=bool(oc),
        n_tumour_label_paths=len(tum), tumour_label_candidates="\n".join(tum[:80]) + (f"\n[... {len(tum) - 80} more]" if len(tum) > 80 else ""),
        regex_hits=hit_txt,
        baseline_groups=bgroups + ("\n" + bden if bden else ""), baseline_labels=cap(blabels, 12000), baseline_tables=cap(btables, 20000),
        flow=cap((fgroups + "\n" + fcounts).strip() or "(no participant flow)", 8000), outcome_labels=cap(olabels, 12000), arm_groups=cap(armtxt or "(none)", 6000))


def sheet_row(study, light):
    p = study.get("protocolSection") or {}
    pk = extract_packet(study)
    return dict(nct=light["nct"], brief_title=_s((p.get("identificationModule") or {}).get("briefTitle")),
                conditions="; ".join((p.get("conditionsModule") or {}).get("conditions") or []), overall_status=light["status"],
                enrolment=light["enrolment"], enrolment_type=light["enrolment_type"], **pk)


def is_dedicated(study):
    p = study.get("protocolSection") or {}
    return bool(DEDICATED_RE.search(" ".join(((p.get("conditionsModule") or {}).get("conditions") or []) + [_s((p.get("identificationModule") or {}).get("briefTitle"))])))


# ----------------------------------------------------------------------------------------------
# Coding sheets, validation, agreement
# ----------------------------------------------------------------------------------------------
def make_coding_sheet(path, rows):
    """Shuffled (seeded) blank sheet. Coder columns are empty; neither coder sees eligibility group, match, subtype, drug or the other coder."""
    rng = random.Random(CFG["SEED"])
    rows = [dict(r) for r in rows]
    rows.sort(key=lambda r: r["nct"])
    rng.shuffle(rows)
    for i, r in enumerate(rows, 1):
        r["row_id"] = f"R{i:04d}"
        for c in CODER_COLS:
            r[c] = ""
    cols = ["row_id"] + [k for k in rows[0].keys() if k != "row_id"] if rows else []
    write_csv(path, rows, cols)
    return rows


def _int_or_none(x):
    x = (x or "").strip()
    if x == "":
        return None
    return int(x) if re.fullmatch(r"\d+", x) else "BAD"


def validate_code_row(r):
    """Returns a list of problems for one coder or final row (empty list = valid)."""
    bad = []
    code, tn, an, hi = (r.get("code") or "").strip(), _int_or_none(r.get("thyroid_n")), _int_or_none(r.get("atc_n")), (r.get("histology") or "").strip()
    flags = [f for f in re.split(r"[;,\s]+", (r.get("flag") or "").strip()) if f]
    if code not in CODES:
        bad.append(f"code {code!r} not in the list")
    if tn == "BAD" or an == "BAD":
        bad.append("thyroid_n and atc_n must be non-negative integers or blank")
    if hi not in HISTOLOGIES:
        bad.append(f"histology {hi!r} not allowed")
    for f in flags:
        if f not in FLAGS:
            bad.append(f"flag {f!r} not allowed")
    if code == ENR:
        if tn in (None, "BAD") or tn < 1:
            bad.append("THYROID_ENROLLED_N needs thyroid_n >= 1")
        if hi == "":
            bad.append("THYROID_ENROLLED_N needs a histology")
        if isinstance(tn, int) and isinstance(an, int) and an > tn:
            bad.append("atc_n exceeds thyroid_n")
    elif code in CODES:
        if tn not in (None,) and not (code == BND and tn == 0 and "LISTED_ZERO" in flags):
            bad.append("thyroid_n must be blank unless code is THYROID_ENROLLED_N (or 0 with LISTED_ZERO under BREAKDOWN_NO_THYROID)")
        if an is not None or hi != "":
            bad.append("atc_n and histology must be blank unless code is THYROID_ENROLLED_N")
    return bad


def norm_row(r):
    return (r.get("code", "").strip(), (r.get("thyroid_n") or "").strip(), (r.get("atc_n") or "").strip(), (r.get("histology") or "").strip())


def merge_coders(A, B):
    b = {r["nct"]: r for r in B}
    out = []
    for r in A:
        if r["nct"] not in b:
            raise ValueError(f"{r['nct']} missing from coder B")
        m = dict(nct=r["nct"], row_id=r.get("row_id", ""))
        for f in CODER_COLS:
            m[f + "_A"], m[f + "_B"] = (r.get(f) or "").strip(), (b[r["nct"]].get(f) or "").strip()
        out.append(m)
    if len(out) != len(B):
        raise ValueError("coder files hold different numbers of rows")
    return out


def agreement(merged):
    ca, cb = [m["code_A"] for m in merged], [m["code_B"] for m in merged]
    k = cohen_kappa(ca, cb)
    lo, hi = kappa_ci(ca, cb, CFG["BOOT"], CFG["SEED"])
    both_enr = [m for m in merged if m["code_A"] == ENR and m["code_B"] == ENR]
    dis = [m for m in merged if norm_row({c: m[c + "_A"] for c in CODER_COLS}) != norm_row({c: m[c + "_B"] for c in CODER_COLS})]
    return dict(n=len(merged), pct_agreement_code=sum(a == b for a, b in zip(ca, cb)) / len(ca), kappa=k, kappa_ci95=[lo, hi], kappa_min_pre_registered=CFG["KAPPA_MIN"],
                n_both_enrolled=len(both_enr), pct_exact_agreement_thyroid_n_given_both_enrolled=(sum(m["thyroid_n_A"] == m["thyroid_n_B"] for m in both_enr) / len(both_enr)) if both_enr else None,
                n_rows_to_adjudicate=len(dis)), dis


# ----------------------------------------------------------------------------------------------
# Quantities (pure; unit-tested)
# ----------------------------------------------------------------------------------------------
def q_block(trials):
    """trials: dicts with code, thyroid_n (int or None), atc_n (int or None) for ONE group. Primary quantities of pre-registration section 7."""
    c = Counter(t["code"] for t in trials)
    n_coded = len(trials)
    n_onc = n_coded - c[NON]
    k = c[ENR]
    n_a = k + c[BND]
    k_atc = sum(1 for t in trials if t["code"] == ENR and (t.get("atc_n") or 0) >= 1)
    wide = n_a + c[AMB] + c[MEN]
    ci = lambda a, b: clopper_pearson(a, b)
    f = lambda a, b: (a / b) if b else float("nan")
    tn = [t["thyroid_n"] for t in trials if t["code"] == ENR and isinstance(t.get("thyroid_n"), int)]
    return dict(n_coded=n_coded, **{f"n_{x}": c[x] for x in CODES}, n_oncology=n_onc, n_assessable=n_a,
                k_thyroid=k, prop_thyroid=f(k, n_a), thyroid_ci_lo=ci(k, n_a)[0], thyroid_ci_hi=ci(k, n_a)[1],
                k_atc=k_atc, prop_atc=f(k_atc, n_a), atc_ci_lo=ci(k_atc, n_a)[0], atc_ci_hi=ci(k_atc, n_a)[1],
                k_no_breakdown=c[NOB], prop_no_breakdown=f(c[NOB], n_onc), no_breakdown_ci_lo=ci(c[NOB], n_onc)[0], no_breakdown_ci_hi=ci(c[NOB], n_onc)[1],
                k_not_assessable_wide=c[NOB] + c[AMB] + c[MEN], prop_not_assessable_wide=f(c[NOB] + c[AMB] + c[MEN], n_onc),
                prop_thyroid_all_oncology=f(k, n_onc), all_oncology_ci_lo=ci(k, n_onc)[0], all_oncology_ci_hi=ci(k, n_onc)[1],
                bound_low=f(k, wide), bound_high=f(k + c[AMB] + c[MEN], wide),
                sum_thyroid_n=sum(tn), median_thyroid_n=statistics.median(tn) if tn else float("nan"), max_thyroid_n=max(tn) if tn else float("nan"))


def evaluate_controls(blocks, trials):
    """blocks: {group: q_block}; trials: coded trial dicts with group memberships, code, dedicated. Returns list of (control, rule, observed, status)."""
    out = []
    b = blocks.get("TN")
    if b is None or b["n_assessable"] < CFG["POS_MIN_N"]:
        out.append(("C1 positive: thyroid-named trials show thyroid participants", f"n_assessable >= {CFG['POS_MIN_N']} and proportion >= {CFG['POS_MIN_PROP']}",
                    f"n_assessable={b['n_assessable'] if b else 0}", "NOT_EVALUABLE"))
    else:
        out.append(("C1 positive: thyroid-named trials show thyroid participants", f"proportion >= {CFG['POS_MIN_PROP']} (n_assessable >= {CFG['POS_MIN_N']})",
                    f"{b['k_thyroid']}/{b['n_assessable']}", "PASS" if b["prop_thyroid"] >= CFG["POS_MIN_PROP"] else "FAIL"))
    b = blocks.get("TX_NEG")
    if b is None or b["n_assessable"] < CFG["NEG_MIN_N"]:
        out.append(("C2 negative: explicit-exclusion and closed-list trials show no thyroid participants", f"n_assessable >= {CFG['NEG_MIN_N']} and proportion <= {CFG['NEG_MAX_PROP']}",
                    f"n_assessable={b['n_assessable'] if b else 0}", "NOT_EVALUABLE"))
    else:
        out.append(("C2 negative: explicit-exclusion and closed-list trials show no thyroid participants", f"proportion <= {CFG['NEG_MAX_PROP']} (n_assessable >= {CFG['NEG_MIN_N']})",
                    f"{b['k_thyroid']}/{b['n_assessable']}", "PASS" if b["prop_thyroid"] <= CFG["NEG_MAX_PROP"] else "FAIL"))
    ded = [t for t in trials if t.get("dedicated")]
    if not ded:
        out.append(("C3 dedicated-thyroid trials never coded as a breakdown without thyroid", "codes in {ENROLLED, MENTIONED, NO_TUMOUR_BREAKDOWN}", "no dedicated-thyroid trial in the coded set", "NOT_EVALUABLE"))
    else:
        bad = [t["nct"] for t in ded if t["code"] not in (ENR, MEN, NOB)]
        out.append(("C3 dedicated-thyroid trials never coded as a breakdown without thyroid", "codes in {ENROLLED, MENTIONED, NO_TUMOUR_BREAKDOWN}", f"{len(ded)} trials; contradictions: {','.join(bad) or 'none'}", "FAIL" if bad else "PASS"))
    return out


def informativeness(blocks, controls, kappa):
    sb = blocks.get("SB") or {}
    reasons, level = [], "INFORMATIVE"
    if sb.get("n_assessable", 0) < CFG["MIN_ASSESSABLE_SB"]:
        level = "UNINFORMATIVE"
        reasons.append(f"fewer than {CFG['MIN_ASSESSABLE_SB']} assessable SB (no CATCHALL) trials ({sb.get('n_assessable', 0)}): the prevalence of thyroid participants is not estimated")
    if sb.get("n_oncology", 0) < CFG["MIN_ONCOLOGY_SB"]:
        level = "UNINFORMATIVE"
        reasons.append(f"fewer than {CFG['MIN_ONCOLOGY_SB']} oncology SB (no CATCHALL) trials with posted results ({sb.get('n_oncology', 0)}): the not-assessable share is not estimated")
    if any(c[3] == "FAIL" for c in controls):
        level = "UNINFORMATIVE"
        reasons.append("a control FAILED: the detector is not validated and the result must not be interpreted")
    elif any(c[3] == "NOT_EVALUABLE" for c in controls):
        reasons.append("a control was NOT EVALUABLE: the detector is unvalidated for that purpose; report the primary quantity with this label")
        level = level if level == "UNINFORMATIVE" else "INFORMATIVE_BUT_DETECTOR_UNVALIDATED"
    if kappa is not None and kappa < CFG["KAPPA_MIN"]:
        reasons.append(f"agreement kappa {kappa:.3f} is below the pre-registered {CFG['KAPPA_MIN']}: report prominently")
    return level, reasons


# ----------------------------------------------------------------------------------------------
# Raw snapshot loading
# ----------------------------------------------------------------------------------------------
def read_manifest(rawdir):
    return [json.loads(x) for x in open(os.path.join(rawdir, "manifest.jsonl"))]


def latest_raw(arg=None):
    if arg:
        return arg
    runs = sorted(d for d in os.listdir(RAW_ROOT) if os.path.exists(os.path.join(RAW_ROOT, d, "manifest.jsonl"))) if os.path.isdir(RAW_ROOT) else []
    if not runs:
        sys.exit("no raw snapshot under data/atc_basket_enrolment_raw/; run the fetch script --run first")
    return os.path.join(RAW_ROOT, runs[-1])


def load_snapshot(rawdir):
    man = read_manifest(rawdir)
    light, res = {}, {}
    for m in man:
        for lab, dest in (("ct_light_c", light), ("ct_results_c", res)):
            if m["label"].startswith(lab):
                for s in json.load(open(os.path.join(rawdir, m["file"]))).get("studies", []):
                    dest[s["protocolSection"]["identificationModule"]["nctId"]] = s
    info = json.load(open(os.path.join(rawdir, "RUN_INFO.json")))
    pop = json.load(open(os.path.join(rawdir, "POPULATION.json")))
    return info, light, res, pop


# ----------------------------------------------------------------------------------------------
# Staged run
# ----------------------------------------------------------------------------------------------
def stage_run(rawdir, outdir, cand_csv=FE.CAND_CSV, elig_csv=FE.ELIG_CSV, match_csv=FE.MATCH_CSV, log=print):
    coding = os.path.join(outdir, "coding")
    info, light, res, pop = load_snapshot(rawdir)
    status, elig, match = load_gap_inputs(cand_csv, elig_csv, match_csv)
    lsum = {n: FE.light_summary(s) for n, s in light.items()}
    population = sorted(pop["population"])
    rows = [sheet_row(res[n], lsum[n]) for n in population if n in res]
    final_p = os.path.join(coding, "enrolment_final.csv")
    pa, pb = os.path.join(coding, "enrolment_coderA.csv"), os.path.join(coding, "enrolment_coderB.csv")
    adj_p = os.path.join(coding, "enrolment_adjudication_list.csv")
    kappa = None
    if not os.path.exists(final_p):
        if not (os.path.exists(pa) and os.path.exists(pb)):
            blank = make_coding_sheet(os.path.join(coding, "enrolment_sheet_template.csv"), rows)
            cols = ["row_id"] + [k for k in blank[0].keys() if k != "row_id"] if blank else []
            for who, p in (("A", pa), ("B", pb)):
                if not os.path.exists(p):
                    write_csv(p, blank, cols)
            log(f"STAGE 1: wrote {len(blank)} evidence packets as blank coding sheets (coderA/coderB copies, shuffled, coder columns empty). "
                f"Fill {', '.join(CODER_COLS)} independently from the packet text only, then re-run.")
            return 0
        A, B = read_csv(pa), read_csv(pb)
        merged = merge_coders(A, B)
        bad = [(m["nct"], who, validate_code_row({c: m[c + "_" + who] for c in CODER_COLS})) for m in merged for who in "AB"]
        bad = [b for b in bad if b[2]]
        empty = [m for m in merged if not m["code_A"] or not m["code_B"]]
        if empty:
            log(f"STAGE 2: {len(empty)} rows have an empty code from a coder; finish coding first.")
            return 0
        if bad:
            log(f"STAGE 2: {len(bad)} coder rows fail validation; first: {bad[0]}. Fix and re-run.")
            write_csv(os.path.join(coding, "enrolment_validation_problems.csv"), [dict(nct=a, coder=b, problems="; ".join(c)) for a, b, c in bad])
            return 0
        ag, dis = agreement(merged)
        json.dump(ag, open(os.path.join(coding, "enrolment_agreement.json"), "w"), indent=2)
        kappa = ag["kappa"]
        log(f"STAGE 2: n={ag['n']} agreement {ag['pct_agreement_code']:.3f} kappa {ag['kappa']:.3f} [{ag['kappa_ci95'][0]:.3f}, {ag['kappa_ci95'][1]:.3f}] rows to adjudicate {len(dis)}"
            + ("; kappa BELOW the pre-registered minimum: report prominently and re-code after a manual addendum" if ag["kappa"] < CFG["KAPPA_MIN"] else ""))
        if not os.path.exists(adj_p):
            write_csv(adj_p, [dict(m, final_code="", final_thyroid_n="", final_atc_n="", final_histology="", final_flag="", adjudication_note="") for m in dis])
        adj = {r["nct"]: r for r in read_csv(adj_p)}
        need = [n for n in (m["nct"] for m in dis) if not (adj.get(n) or {}).get("final_code", "").strip()]
        if need:
            log(f"STAGE 2: fill final_* columns for {len(need)} rows in {os.path.basename(adj_p)} (adjudicator uses the written rules only), then re-run.")
            return 0
        fin = []
        for m in merged:
            if m["nct"] in adj:
                a = adj[m["nct"]]
                r = dict(nct=m["nct"], code=a["final_code"].strip(), thyroid_n=a["final_thyroid_n"].strip(), atc_n=a["final_atc_n"].strip(), histology=a["final_histology"].strip(), flag=a["final_flag"].strip())
            else:
                r = dict(nct=m["nct"], code=m["code_A"], thyroid_n=m["thyroid_n_A"], atc_n=m["atc_n_A"], histology=m["histology_A"], flag=m["flag_A"])
            pr = validate_code_row(r)
            if pr:
                log(f"STAGE 2: final row {m['nct']} invalid: {pr}")
                return 0
            fin.append(r)
        write_csv(final_p, fin, ["nct", "code", "thyroid_n", "atc_n", "histology", "flag"])
        log(f"STAGE 2: wrote {os.path.basename(final_p)} ({len(fin)} rows)")
    else:
        ag_p = os.path.join(coding, "enrolment_agreement.json")
        kappa = json.load(open(ag_p))["kappa"] if os.path.exists(ag_p) else None
    return final_stage(info, light, res, lsum, pop, status, elig, match, outdir, kappa, log)


def _t(x):
    x = (x or "").strip()
    return int(x) if x.isdigit() else None


def coded_trials(codes, groups_src, lsum, res, match):
    """Join coded rows to gap-map group, match, status and the dedicated-thyroid flag."""
    out = []
    for n, r in codes.items():
        g = groups_src.get(n)
        if g is None:
            continue
        out.append(dict(nct=n, code=r["code"], thyroid_n=_t(r.get("thyroid_n")), atc_n=_t(r.get("atc_n")), histology=r.get("histology", ""), flag=r.get("flag", ""),
                        elig_code=g[0], elig_flag=g[1], groups=memberships(*g), status=lsum[n]["status"], enrolment=lsum[n]["enrolment"],
                        match=match.get(n, "NONE"), dedicated=is_dedicated(res[n]) if n in res else False))
    return out


def blocks_for(trials):
    return {g: q_block([t for t in trials if g in t["groups"]]) for g in GROUPS}


def final_stage(info, light, res, lsum, pop, status, elig, match, outdir, kappa, log=print):
    coding = os.path.join(outdir, "coding")
    fin = {r["nct"]: r for r in read_csv(os.path.join(coding, "enrolment_final.csv"))}
    trials = coded_trials(fin, elig, lsum, res, match)
    blocks = blocks_for(trials)
    # funnel (first-class): every candidate trial, closed at the new snapshot, matched, results posted, coded
    fun = []
    for g in GROUPS:
        ns = [n for n, e in elig.items() if g in memberships(*e)]
        closed = [n for n in ns if n in lsum and lsum[n]["status"] not in FE.OPEN_STATUSES and lsum[n]["status"] not in FE.EXCLUDED_STATUSES]
        cm = [n for n in closed if match.get(n, "NONE") != "NONE"]
        fun.append(dict(group=g, n_candidates=len(ns), n_not_returned_by_registry=sum(1 for n in ns if n not in lsum), n_closed_not_withdrawn=len(closed), n_closed_matched=len(cm),
                        n_results_posted=sum(1 for n in cm if lsum[n]["has_results"]), n_coded=blocks[g]["n_coded"],
                        share_results_posted=(sum(1 for n in cm if lsum[n]["has_results"]) / len(cm)) if cm else float("nan")))
    write_csv(os.path.join(outdir, "funnel_by_group.csv"), fun)
    qrows = [dict(group=g, **b) for g, b in blocks.items()]
    write_csv(os.path.join(outdir, "quantities_by_group.csv"), qrows)
    # sensitivities for the primary quantity
    def sens(name, ts):
        b = q_block([t for t in ts if "SB" in t["groups"]])
        return dict(scenario=name, n_oncology=b["n_oncology"], n_assessable=b["n_assessable"], k_thyroid=b["k_thyroid"], prop_thyroid=b["prop_thyroid"], ci_lo=b["thyroid_ci_lo"], ci_hi=b["thyroid_ci_hi"],
                    k_atc=b["k_atc"], prop_no_breakdown=b["prop_no_breakdown"], bound_low=b["bound_low"], bound_high=b["bound_high"])
    srows = [sens("final codes (primary)", trials), sens("COMPLETED trials only", [t for t in trials if t["status"] == "COMPLETED"]),
             sens("FULL genotype match only", [t for t in trials if t["match"] == "FULL"]), sens("SB trials with enrolment >= 10 (actual)", [t for t in trials if (t["enrolment"] or 0) >= 10])]
    for who in "AB":
        p = os.path.join(coding, f"enrolment_coder{who}.csv")
        if os.path.exists(p):
            cod = {r["nct"]: dict(code=r["code"].strip(), thyroid_n=r["thyroid_n"], atc_n=r["atc_n"], histology=r["histology"], flag=r["flag"]) for r in read_csv(p) if r["code"].strip() in CODES}
            srows.append(sens(f"coder {who} alone", coded_trials(cod, elig, lsum, res, match)))
    write_csv(os.path.join(outdir, "sensitivity_primary_SB.csv"), srows)
    ctl = evaluate_controls(blocks, trials)
    write_csv(os.path.join(outdir, "controls.csv"), [dict(control=a, rule=b, observed=c, status=d) for a, b, c, d in ctl])
    write_csv(os.path.join(outdir, "trial_level_results.csv"), [dict(nct=t["nct"], group="|".join(t["groups"]), status=t["status"], enrolment=t["enrolment"], match=t["match"], code=t["code"],
                                                                     thyroid_n=t["thyroid_n"], atc_n=t["atc_n"], histology=t["histology"], flag=t["flag"], dedicated_thyroid=t["dedicated"]) for t in sorted(trials, key=lambda t: t["nct"])])
    write_csv(os.path.join(outdir, "tx_negative_control_hits_for_review.csv"), [dict(nct=t["nct"], elig=t["elig_code"] + " " + t["elig_flag"], code=t["code"], thyroid_n=t["thyroid_n"], flag=t["flag"])
                                                                                 for t in trials if "TX_NEG" in t["groups"] and t["code"] in (ENR, MEN)])
    level, reasons = informativeness(blocks, ctl, kappa)
    json.dump(dict(level=level, reasons=reasons, snapshot_utc=info.get("snapshot_utc"), kappa=kappa), open(os.path.join(outdir, "informativeness.json"), "w"), indent=2)
    for a, b, c, d in ctl:
        log(f"{d}: {a} ({b}); observed {c}")
    sb = blocks["SB"]
    log(f"PRIMARY (SB without CATCHALL): thyroid participants in {sb['k_thyroid']}/{sb['n_assessable']} assessable trials, exact 95% [{sb['thyroid_ci_lo']:.3f}, {sb['thyroid_ci_hi']:.3f}]; "
        f"no tumour-type breakdown in {sb['k_no_breakdown']}/{sb['n_oncology']} oncology trials with results, exact 95% [{sb['no_breakdown_ci_lo']:.3f}, {sb['no_breakdown_ci_hi']:.3f}]")
    log(f"VERDICT: {level}" + ("".join("\n  - " + r for r in reasons)))
    return 0


def do_run(h, raw):
    if not FE.F.prereg_hash_ok(h, PREREG, PREREG_SHA):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_BASKET_ENROLMENT.md and appear in notes/PREREG_ATC_BASKET_ENROLMENT.sha256.txt")
    return stage_run(latest_raw(raw), OUT)


# ----------------------------------------------------------------------------------------------
# --check (local only)
# ----------------------------------------------------------------------------------------------
def do_check():
    bad = []

    def rep(name, ok, detail=""):
        print(("PASS " if ok else "FAIL ") + name + (" :: " + detail if detail else ""))
        if not ok:
            bad.append(name)

    rep("gap-map inputs present", all(os.path.exists(p) for p in (FE.CAND_CSV, FE.ELIG_CSV, FE.MATCH_CSV)))
    status, elig, match = load_gap_inputs()
    rep("every candidate trial has a final eligibility code", set(status) <= set(elig), f"{len(status)} candidate trials")
    rep("every code and flag pair maps to a group", all(elig_group(*e) in GROUPS for e in elig.values()))
    print("CLOSED candidate trials by final eligibility group (gap-map snapshot status; status and codes only, no results information):")
    for label, cnt in local_closed_counts(status, elig, match).items():
        print(f"  {label}: " + ", ".join(f"{g}={cnt[g]}" for g in GROUPS))
    rep("regexes compile", all(isinstance(x, re.Pattern) for x in (STRONG_RE, WEAK_RE, FP_RE, ATC_RE, TUMOUR_RE, DEMOG_RE)))
    rep("coder columns and code list as pre-registered", CODES == [ENR, MEN, BND, AMB, NOB, NON] and len(CODES) == 6)
    print("no raw snapshot and no results section was read; no network access in this script")
    print("ALL CHECKS PASSED" if not bad else "SOME CHECKS FAILED")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------
# --selftest (synthetic fixtures; no network)
# ----------------------------------------------------------------------------------------------
def _cat(title, vals):
    return {"title": title, "measurements": [{"groupId": g, "value": str(v)} for g, v in vals.items()]}


def synth(nct, status="COMPLETED", enrol=40, measures=None, groups=None, outcomes=None, flow_groups=None, arms=None, conditions=None, title="A study of drug X", results=True):
    groups = groups if groups is not None else [{"id": "BG000", "title": "All participants", "description": "everyone"}]
    s = {"protocolSection": {"identificationModule": {"nctId": nct, "briefTitle": title}, "statusModule": {"overallStatus": status},
                             "conditionsModule": {"conditions": conditions or ["Neoplasms"]}, "designModule": {"enrollmentInfo": {"count": enrol, "type": "ACTUAL"}},
                             "armsInterventionsModule": {"armGroups": arms or [{"label": "Arm 1", "type": "EXPERIMENTAL", "description": "drug X"}]}}, "hasResults": results}
    if results:
        s["resultsSection"] = {"participantFlowModule": {"groups": flow_groups or [{"id": "FG000", "title": "All participants", "description": ""}],
                                                         "periods": [{"title": "Overall Study", "milestones": [{"type": "STARTED", "achievements": [{"groupId": "FG000", "numSubjects": str(enrol)}]}]}]},
                               "baselineCharacteristicsModule": {"groups": groups, "denoms": [{"units": "Participants", "counts": [{"groupId": groups[0]["id"], "value": str(enrol)}]}],
                                                                 "measures": measures or []},
                               "outcomeMeasuresModule": {"outcomeMeasures": outcomes or []},
                               "adverseEventsModule": {"eventGroups": [{"id": "EG000", "title": "All participants", "description": ""}]}}
    return s


def _sex():
    return {"title": "Sex: Female, Male", "paramType": "COUNT_OF_PARTICIPANTS", "unitOfMeasure": "Participants",
            "classes": [{"categories": [_cat("Female", {"BG000": 20}), _cat("Male", {"BG000": 20})]}]}


def _site(cats):
    return {"title": "Primary tumour site", "paramType": "COUNT_OF_PARTICIPANTS", "unitOfMeasure": "Participants", "classes": [{"categories": [_cat(t, {"BG000": n}) for t, n in cats]}]}


def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    # statistics against reference values (exact binomial)
    lo, hi = clopper_pearson(0, 10)
    ok("Clopper-Pearson 0/10 upper = 0.3085", lo == 0.0 and abs(hi - 0.30850) < 5e-5)
    lo, hi = clopper_pearson(5, 10)
    ok("Clopper-Pearson 5/10 = (0.1871, 0.8129)", abs(lo - 0.18709) < 5e-5 and abs(hi - 0.81291) < 5e-5)
    lo, hi = clopper_pearson(10, 10)
    ok("Clopper-Pearson 10/10 lower = 0.6915", hi == 1.0 and abs(lo - 0.69150) < 5e-5)
    ok("Clopper-Pearson n=0 is nan", all(math.isnan(x) for x in clopper_pearson(0, 0)))
    ok("zero events in 25 trials excludes 13.7% (the pre-registered minimum n)", abs(clopper_pearson(0, 25)[1] - 0.1372) < 2e-3)
    ok("kappa: identical = 1, chance-level ~ 0", cohen_kappa(list("aabb"), list("aabb")) == 1.0 and abs(cohen_kappa(list("aabb"), list("abab"))) < 1e-9)
    ok("kappa interval is seeded", kappa_ci(list("aabbab" * 5), list("aabbbb" * 5), 200, 1) == kappa_ci(list("aabbab" * 5), list("aabbbb" * 5), 200, 1))
    # groups
    ok("group mapping", [elig_group(*x) for x in [("TN", ""), ("SB", ""), ("SB", "CATCHALL"), ("TX", "X2_CLOSED_LIST"), ("ND", "ND2_CONFLICT")]] == ["TN", "SB", "SB+CATCHALL", "TX", "ND"])
    ok("TX control subsets", memberships("TX", "X1_EXPLICIT") == ["TX", "TX_NEG"] and memberships("TX", "X2_CLOSED_LIST") == ["TX", "TX_NEG"]
       and memberships("TX", "X3_NONATC_THYROID_ONLY") == ["TX", "TX_X3"] and memberships("TX", "X4_PAEDIATRIC_ONLY") == ["TX"] and memberships("SB", "") == ["SB"])
    # extraction on synthetic records
    s_tn = synth("NCT90000001", measures=[_sex(), _site([("Thyroid cancer", 5), ("Lung", 10), ("Colorectal", 25)])])
    s_amb = synth("NCT90000002", measures=[_sex(), _site([("Lung", 10), ("Colorectal", 8), ("Other", 22)])])
    s_nob = synth("NCT90000003", measures=[_sex(), {"title": "Age, Continuous", "paramType": "MEAN", "unitOfMeasure": "years", "classes": [{"categories": [_cat("", {"BG000": 61})]}]}])
    s_bnd = synth("NCT90000004", measures=[_site([("Lung", 15), ("Breast", 10), ("Colorectal", 15)])])
    s_men = synth("NCT90000005", groups=[{"id": "BG000", "title": "Cohort 4: other solid tumours including thyroid", "description": "pooled"}])
    s_fp = synth("NCT90000006", outcomes=[{"type": "SECONDARY", "title": "Change in thyroid stimulating hormone", "description": "TSH level", "groups": [{"id": "OG000", "title": "All", "description": ""}],
                                           "denoms": [{"units": "Participants", "counts": [{"groupId": "OG000", "value": "40"}]}], "classes": [{"categories": [_cat("", {"OG000": 1.2})]}]}])
    s_atc = synth("NCT90000007", measures=[{"title": "Disease type", "paramType": "COUNT_OF_PARTICIPANTS", "unitOfMeasure": "Participants",
                                            "classes": [{"title": "Anaplastic thyroid carcinoma", "categories": [_cat("Yes", {"BG000": 3})]}]}])
    s_arm = synth("NCT90000008", arms=[{"label": "Thyroid cohort", "type": "EXPERIMENTAL", "description": "RAI-refractory DTC"}])
    s_non = synth("NCT90000009", conditions=["Psoriasis"], measures=[_sex()])
    s_noresults = synth("NCT90000010", results=False)
    P = {n: extract_packet(s) for n, s in [("tn", s_tn), ("amb", s_amb), ("nob", s_nob), ("bnd", s_bnd), ("men", s_men), ("fp", s_fp), ("atc", s_atc), ("arm", s_arm), ("non", s_non)]}
    ok("thyroid category in a baseline measure is a STRONG hit with its count shown", P["tn"]["n_hits_strong"] == 1 and "Thyroid cancer" in P["tn"]["regex_hits"] and "BG000(All participants)=5" in P["tn"]["regex_hits"])
    ok("'Other' residual category produces no hit (the coder must judge it) but is listed in the tables", P["amb"]["n_hits_strong"] == 0 and "Other" in P["amb"]["baseline_tables"])
    ok("age/sex-only trial: no tumour label candidates, demographic table not repeated", P["nob"]["n_tumour_label_paths"] == 0 and "Female" not in P["nob"]["baseline_tables"] and "Sex: Female, Male" in P["nob"]["baseline_labels"])
    ok("tumour-type baseline measure is a tumour label candidate", P["bnd"]["n_tumour_label_paths"] >= 1 and "Breast" in P["bnd"]["baseline_tables"])
    ok("group title naming thyroid is a hit", P["men"]["n_hits_strong"] >= 1 and "including thyroid" in P["men"]["regex_hits"])
    ok("thyroid-stimulating-hormone outcome is flagged FP-HINT, not dropped", P["fp"]["n_hits_strong"] >= 1 and P["fp"]["n_hits_strong_not_fp_hint"] == 0 and "FP-HINT" in P["fp"]["regex_hits"])
    ok("anaplastic thyroid class title sets the ATC hint", P["atc"]["atc_hint"] and "ATC-HINT" in P["atc"]["regex_hits"])
    ok("protocol arm group label and RAI/DTC abbreviations are searched", P["arm"]["n_hits_strong"] >= 1 and "protocol_arm" in P["arm"]["regex_hits"])
    ok("non-oncology record has no hit", P["non"]["n_hits_strong"] == 0 and P["non"]["n_hits_weak"] == 0 and P["non"]["regex_hits"].startswith("(no regex hit"))
    ok("module presence flags", P["tn"]["has_flow"] and P["tn"]["has_baseline"] and not P["tn"]["has_outcomes"] and P["fp"]["has_outcomes"])
    ok("adverse-event TERMS are not searched (only groups)", scan("hypothyroidism") is not None and extract_packet(synth("NCT90000011"))["n_hits_strong"] == 0)
    ok("dedicated-thyroid detector reads conditions and title", is_dedicated(synth("N1", conditions=["Anaplastic Thyroid Cancer"])) and is_dedicated(synth("N2", title="Thyroid carcinoma study")) and not is_dedicated(s_tn))
    ok("a record with no results section yields an empty packet without error", extract_packet(s_noresults)["regex_hits"].startswith("(no regex hit") and not extract_packet(s_noresults)["has_baseline"])
    long_s = synth("NCT90000012", measures=[_site([(f"Tumour type {i}", 1) for i in range(300)]), _site([("Thyroid", 4)])])
    pk = extract_packet(long_s)
    ok("long tables are cut in the table section but the regex hit is never cut", "characters cut" in pk["baseline_tables"] + pk["baseline_labels"] and "Thyroid" in pk["regex_hits"])
    # sheets
    rows = [dict(nct=f"NCT9000{i:04d}", brief_title="t", x="y") for i in range(30)]
    p1, p2 = os.path.join(outdir, "s1.csv"), os.path.join(outdir, "s2.csv")
    r1, r2 = make_coding_sheet(p1, rows), make_coding_sheet(p2, rows)
    ok("sheet shuffle is deterministic and not sorted", [r["nct"] for r in r1] == [r["nct"] for r in r2] and [r["nct"] for r in r1] != sorted(r["nct"] for r in r1))
    ok("coder columns are blank in the sheet", all(r[c] == "" for r in read_csv(p1) for c in CODER_COLS))
    # validation
    v = validate_code_row
    ok("validator accepts THYROID_ENROLLED_N with n and histology", v(dict(code=ENR, thyroid_n="3", atc_n="1", histology="MIXED")) == [])
    ok("validator rejects enrolled without n, without histology, atc_n > n, bad flag, thyroid_n on other codes",
       all(v(r) for r in [dict(code=ENR, histology="ATC"), dict(code=ENR, thyroid_n="2"), dict(code=ENR, thyroid_n="2", atc_n="3", histology="ATC"),
                          dict(code=NOB, flag="FOO"), dict(code=NOB, thyroid_n="2"), dict(code="MAYBE")]))
    ok("validator allows an explicit zero only as BREAKDOWN_NO_THYROID with LISTED_ZERO", v(dict(code=BND, thyroid_n="0", flag="LISTED_ZERO")) == [] and v(dict(code=BND, thyroid_n="0")) != [])
    # agreement
    A = [dict(nct=f"N{i}", row_id=f"R{i}", code=c, thyroid_n=n, atc_n="", histology=("ATC" if c == ENR else ""), flag="", note="") for i, (c, n) in enumerate([(ENR, "3"), (ENR, "5"), (BND, ""), (NOB, ""), (NOB, ""), (AMB, ""), (NON, ""), (MEN, "")])]
    Bc = [dict(r) for r in A]
    Bc[1]["thyroid_n"] = "4"
    Bc[3]["code"] = AMB
    ag, dis = agreement(merge_coders(A, Bc))
    ok("agreement flags code and thyroid_n differences for adjudication", ag["n_rows_to_adjudicate"] == 2 and sorted(m["nct"] for m in dis) == ["N1", "N3"]
       and abs(ag["pct_agreement_code"] - 7 / 8) < 1e-12 and ag["pct_exact_agreement_thyroid_n_given_both_enrolled"] == 0.5)
    try:
        merge_coders(A, Bc[:-1])
        ok("merge refuses mismatched coder files", False)
    except ValueError:
        ok("merge refuses mismatched coder files", True)
    # quantities
    T = lambda code, n=None, a=None: dict(code=code, thyroid_n=n, atc_n=a)
    sb = [T(ENR, 3, 1)] * 2 + [T(ENR, 1, 0)] + [T(BND)] * 7 + [T(AMB)] * 2 + [T(MEN)] + [T(NOB)] * 5 + [T(NON)] * 2
    b = q_block(sb)
    ok("q_block counts: assessable = enrolled + clean breakdown; ATC numerator; oncology excludes NOT_ONCOLOGY",
       b["n_assessable"] == 10 and b["k_thyroid"] == 3 and b["k_atc"] == 2 and b["n_oncology"] == 18 and b["n_coded"] == 20 and b["sum_thyroid_n"] == 7 and b["median_thyroid_n"] == 3)
    ok("q_block intervals and bounds", abs(b["prop_thyroid"] - 0.3) < 1e-12 and abs(b["thyroid_ci_lo"] - clopper_pearson(3, 10)[0]) < 1e-12
       and abs(b["prop_no_breakdown"] - 5 / 18) < 1e-12 and abs(b["bound_low"] - 3 / 13) < 1e-12 and abs(b["bound_high"] - 6 / 13) < 1e-12 and abs(b["prop_not_assessable_wide"] - 8 / 18) < 1e-12)
    ok("q_block on an empty group does not crash", math.isnan(q_block([])["prop_thyroid"]))
    # controls and verdicts
    def tr(code, groups, dedicated=False, n=None):
        return dict(nct="N", code=code, thyroid_n=n, atc_n=None, groups=groups, dedicated=dedicated)
    good = [tr(ENR, ["TN"], n=2)] * 3 + [tr(BND, ["TN"])] + [tr(BND, ["TX", "TX_NEG"])] * 12 + [tr(ENR, ["SB"], n=1)] * 3 + [tr(BND, ["SB"])] * 25
    bl = blocks_for([dict(t, groups=t["groups"]) for t in good])
    ctl = evaluate_controls(bl, good)
    ok("controls pass on a correct synthetic set", [c[3] for c in ctl][:2] == ["PASS", "PASS"] and ctl[2][3] == "NOT_EVALUABLE")
    bad_tn = [tr(BND, ["TN"])] * 5 + [tr(ENR, ["TN"], n=1)]
    ok("positive control FAILS when thyroid-named trials mostly show no thyroid", evaluate_controls(blocks_for(bad_tn), bad_tn)[0][3] == "FAIL")
    bad_tx = [tr(ENR, ["TX", "TX_NEG"], n=1)] * 2 + [tr(BND, ["TX", "TX_NEG"])] * 10
    ok("negative control FAILS when closed-list trials show thyroid participants", evaluate_controls(blocks_for(bad_tx), bad_tx)[1][3] == "FAIL")
    few = [tr(BND, ["TN"])] * 2
    ok("controls NOT_EVALUABLE with too few trials", evaluate_controls(blocks_for(few), few)[0][3] == "NOT_EVALUABLE" and evaluate_controls(blocks_for(few), few)[1][3] == "NOT_EVALUABLE")
    ded_bad = [tr(BND, ["TN"], dedicated=True)]
    ok("dedicated-thyroid trial coded BREAKDOWN_NO_THYROID is a contradiction", evaluate_controls(blocks_for(ded_bad), ded_bad)[2][3] == "FAIL")
    ded_ok = [tr(NOB, ["TN"], dedicated=True), tr(ENR, ["TN"], dedicated=True, n=5)]
    ok("dedicated-thyroid trials with no breakdown or with thyroid pass", evaluate_controls(blocks_for(ded_ok), ded_ok)[2][3] == "PASS")
    lvl, rs = informativeness(bl, ctl, 0.9)
    ok("informativeness: enough SB trials but dedicated control not evaluable -> informative but unvalidated detector", lvl == "INFORMATIVE_BUT_DETECTOR_UNVALIDATED")
    small = [tr(BND, ["SB"])] * 24
    ok("informativeness: 24 assessable SB trials is UNINFORMATIVE", informativeness(blocks_for(small), [("c", "r", "o", "PASS")], 0.9)[0] == "UNINFORMATIVE")
    ok("informativeness: a failed control is UNINFORMATIVE", informativeness(bl, [("c", "r", "o", "FAIL")], 0.9)[0] == "UNINFORMATIVE")
    ok("informativeness: low kappa is reported", any("kappa" in r for r in informativeness(bl, [("c", "r", "o", "PASS")], 0.5)[1]))
    # local counts
    st = {"N1": "COMPLETED", "N2": "RECRUITING", "N3": "TERMINATED", "N4": "COMPLETED"}
    el = {"N1": ("SB", ""), "N2": ("SB", ""), "N3": ("TX", "X1_EXPLICIT"), "N4": ("TN", "")}
    mt = {"N1": "FULL", "N3": "PARTIAL", "N4": "NONE"}
    lc = local_closed_counts(st, el, mt)
    ok("local closed counts exclude open trials and respect the match filter", lc["closed"]["SB"] == 1 and lc["closed"]["TN"] == 1 and lc["closed"]["TX_NEG"] == 1
       and lc["closed_matched"]["TN"] == 0 and lc["closed_matched"]["TX"] == 1 and lc["completed_matched"]["TX"] == 0)
    # end-to-end staging on synthetic snapshot
    ok("selftest does not write into the results directory", not os.path.abspath(outdir).startswith(OUT))
    raw, gdir, odir = (os.path.join(outdir, x) for x in ("raw", "gap", "out"))
    os.makedirs(raw), os.makedirs(gdir)
    spec = [("T01", "TN", "", "FULL", s_tn), ("T02", "SB", "", "FULL", s_amb), ("T03", "SB", "", "PARTIAL", s_nob), ("T04", "SB", "", "FULL", s_bnd), ("T05", "SB", "CATCHALL", "FULL", s_men),
            ("T06", "TX", "X2_CLOSED_LIST", "FULL", s_fp), ("T07", "TX", "X1_EXPLICIT", "FULL", s_non), ("T08", "SB", "", "FULL", s_atc)]
    studies, light_studies = {}, {}
    for i, (_t_, code, flag, mc, st_) in enumerate(spec):
        n = f"NCT9100000{i + 1}"
        s2 = json.loads(json.dumps(st_))
        s2["protocolSection"]["identificationModule"]["nctId"] = n
        studies[n] = s2
        light_studies[n] = {k: v for k, v in s2.items() if k != "resultsSection"}
    open_trial = synth("NCT91000099", status="RECRUITING")
    light_studies["NCT91000099"] = open_trial
    nr = synth("NCT91000098", results=False)
    light_studies["NCT91000098"] = nr
    cand_rows = [dict(subtype="S01", nct=n, status=light_studies[n]["protocolSection"]["statusModule"]["overallStatus"], verified="2026-01", phases="PHASE2", agents="x", title="t") for n in light_studies]
    elig_rows = [dict(nct=f"NCT9100000{i + 1}", code=c, flag=f) for i, (_a, c, f, _m, _s2) in enumerate(spec)] + [dict(nct="NCT91000099", code="SB", flag=""), dict(nct="NCT91000098", code="SB", flag="")]
    match_rows = [dict(nct=f"NCT9100000{i + 1}", subtype="S01", code=m, flag="") for i, (_a, _c, _f, m, _s2) in enumerate(spec)] + [dict(nct="NCT91000099", subtype="S01", code="FULL", flag=""), dict(nct="NCT91000098", subtype="S01", code="FULL", flag="")]
    cc, ec, mc_ = (os.path.join(gdir, x) for x in ("cand.csv", "elig.csv", "match.csv"))
    write_csv(cc, cand_rows), write_csv(ec, elig_rows), write_csv(mc_, match_rows)
    FE_sum = {n: FE.light_summary(s) for n, s in light_studies.items()}
    matched = {r["nct"] for r in match_rows if r["code"] in ("FULL", "PARTIAL")}
    popn = sorted(n for n, x in FE_sum.items() if FE.in_population(x, matched))
    ok("population on the synthetic snapshot: closed, results posted, matched; open and no-results trials excluded", popn == sorted(studies) and "NCT91000099" not in popn and "NCT91000098" not in popn)
    man = []
    for lab, dd in (("ct_light_c001", light_studies), ("ct_results_c001", studies)):
        json.dump({"studies": list(dd.values())}, open(os.path.join(raw, lab), "w"))
        man.append(dict(file=lab, label=lab, url="x", utc="2026-12-20T00:00:00Z", http=200, bytes=1, sha256="0"))
    open(os.path.join(raw, "manifest.jsonl"), "w").write("\n".join(json.dumps(m) for m in man) + "\n")
    json.dump(dict(snapshot_utc="2026-12-20T00:00:00Z"), open(os.path.join(raw, "RUN_INFO.json"), "w"))
    json.dump(dict(population=popn, not_returned=[]), open(os.path.join(raw, "POPULATION.json"), "w"))
    logs = []
    lg = logs.append
    stage_run(raw, odir, cc, ec, mc_, lg)
    tpl = read_csv(os.path.join(odir, "coding", "enrolment_sheet_template.csv"))
    ok("stage 1 writes blank, shuffled sheets for the population only", len(tpl) == len(popn) and all(r["code"] == "" for r in tpl) and "STAGE 1" in logs[-1]
       and os.path.exists(os.path.join(odir, "coding", "enrolment_coderA.csv")) and not os.path.exists(os.path.join(odir, "coding", "enrolment_final.csv")))
    ok("sheet carries no eligibility group, match, subtype or drug column", not ({"elig_code", "group", "match", "subtype", "agents", "eligibility"} & set(tpl[0].keys())))
    # synthetic coders
    truth = {}
    for i, (_a, c, f, _m, st_) in enumerate(spec):
        truth[f"NCT9100000{i + 1}"] = {0: (ENR, "5", "", "UNSPECIFIED_THYROID"), 1: (AMB, "", "", ""), 2: (NOB, "", "", ""), 3: (BND, "", "", ""), 4: (MEN, "", "", ""),
                                       5: (BND, "0", "", ""), 6: (NON, "", "", ""), 7: (ENR, "3", "3", "ATC")}[i]
    def fill(path, tweak=None):
        rows_ = read_csv(path)
        for r in rows_:
            code, n_, a_, h_ = truth[r["nct"]]
            r.update(code=code, thyroid_n=n_, atc_n=a_, histology=h_, flag=("LISTED_ZERO" if n_ == "0" else ""), note="")
            if tweak:
                tweak(r)
        write_csv(path, rows_, list(rows_[0].keys()))
    fill(os.path.join(odir, "coding", "enrolment_coderA.csv"))
    fill(os.path.join(odir, "coding", "enrolment_coderB.csv"), lambda r: r.update(code=BND, thyroid_n="", atc_n="", histology="", flag="") if r["nct"] == "NCT91000002" else None)
    stage_run(raw, odir, cc, ec, mc_, lg)
    adj = read_csv(os.path.join(odir, "coding", "enrolment_adjudication_list.csv"))
    ok("stage 2 lists exactly the disagreement for adjudication and stops", len(adj) == 1 and adj[0]["nct"] == "NCT91000002" and not os.path.exists(os.path.join(odir, "coding", "enrolment_final.csv"))
       and os.path.exists(os.path.join(odir, "coding", "enrolment_agreement.json")))
    adj[0].update(final_code=AMB, final_thyroid_n="", final_atc_n="", final_histology="", final_flag="", adjudication_note="Other category present")
    write_csv(os.path.join(odir, "coding", "enrolment_adjudication_list.csv"), adj)
    stage_run(raw, odir, cc, ec, mc_, lg)
    fin = {r["nct"]: r for r in read_csv(os.path.join(odir, "coding", "enrolment_final.csv"))}
    ok("stage 3 writes final codes from agreed rows plus adjudication", len(fin) == len(popn) and fin["NCT91000002"]["code"] == AMB and fin["NCT91000001"]["code"] == ENR and fin["NCT91000001"]["thyroid_n"] == "5")
    qr = {r["group"]: r for r in read_csv(os.path.join(odir, "quantities_by_group.csv"))}
    ok("result table: SB (no CATCHALL) = T02, T03, T04, T08 -> 1 thyroid in 2 assessable, 1 no-breakdown in 4 oncology",
       qr["SB"]["n_coded"] == "4" and qr["SB"]["k_thyroid"] == "1" and qr["SB"]["n_assessable"] == "2" and qr["SB"]["k_no_breakdown"] == "1" and qr["SB"]["k_atc"] == "1" and qr["SB+CATCHALL"]["n_THYROID_MENTIONED_NO_N"] == "1")
    ok("result table: TN and TX groups and the TX_NEG subset", qr["TN"]["k_thyroid"] == "1" and qr["TX"]["n_coded"] == "2" and qr["TX_NEG"]["n_coded"] == "2" and qr["TX_NEG"]["n_NOT_ONCOLOGY_NA"] == "1")
    fun = {r["group"]: r for r in read_csv(os.path.join(odir, "funnel_by_group.csv"))}
    ok("funnel counts the open and no-results trials as candidates but not as coded", fun["SB"]["n_candidates"] == "6" and fun["SB"]["n_closed_matched"] == "5" and fun["SB"]["n_results_posted"] == "4" and fun["SB"]["n_coded"] == "4")
    inf = json.load(open(os.path.join(odir, "informativeness.json")))
    ok("verdict on the tiny synthetic set is UNINFORMATIVE (below the pre-registered n)", inf["level"] == "UNINFORMATIVE" and any("fewer than 25" in r for r in inf["reasons"]))
    ok("sensitivity table includes each coder alone", {r["scenario"] for r in read_csv(os.path.join(odir, "sensitivity_primary_SB.csv"))} >= {"coder A alone", "coder B alone", "COMPLETED trials only"})
    ok("negative-control review file is written", os.path.exists(os.path.join(odir, "tx_negative_control_hits_for_review.csv")))
    # hash gate refuses
    try:
        do_run("0" * 64, None)
        ok("run refuses a wrong hash", False)
    except SystemExit:
        ok("run refuses a wrong hash", True)
    print("SELFTEST " + ("FAILED: " + "; ".join(fails) if fails else "PASSED"))
    return 1 if fails else 0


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
        d = a.selftest or tempfile.mkdtemp(prefix="atcbasket_build_selftest_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("self-test must not write into the results directory")
        sys.exit(selftest(d))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256, a.raw))


if __name__ == "__main__":
    main()
