#!/usr/bin/env python3
"""EXPLORATORY ATC trials stopped: data fetching, implementing notes/PREREG_ATC_TRIALS_STOPPED.md.

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use.
Registry "why stopped" text is short, sponsor-written and often vague.

Question: why do interventional treatment trials in anaplastic thyroid cancer (ATC) end early? This script only DOWNLOADS the
registry records (ClinicalTrials.gov API v2, public, no key, zero cost). Nothing is coded or counted here beyond the population rule.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only; no network; writes only into DIR (default: temp dir)
  --check                     schema and query-shape checks on UNRELATED trials only (psoriasis). A guard refuses any URL or
                              parameter that contains a thyroid term, an ATC term or a term of the comparison tumour, so no
                              thyroid or comparison-tumour record (and no why-stopped text of one) can be fetched in this mode.
  --run --prereg-sha256 HEX   the real fetch. Refuses unless HEX equals the sha256 of notes/PREREG_ATC_TRIALS_STOPPED.md AND
                              appears in notes/PREREG_ATC_TRIALS_STOPPED.sha256.txt, and refuses if the raw directory or the
                              coding directory is not git-excluded. Saves every raw response (UTC time, sha256) under
                              data/atc_trials_stopped_raw/<UTC stamp>/.

Run with:  python3 -I scripts/EXPLORATORY_atc_trials_stopped_fetch.py --check
Any edit after the freeze voids the freeze.
"""
import argparse
import datetime
import importlib.util
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import time
import urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW_ROOT = os.path.join(ROOT, "data", "atc_trials_stopped_raw")
CODING_REL = "results/EXPLORATORY_atc_trials_stopped/coding"
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_TRIALS_STOPPED.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_TRIALS_STOPPED.sha256.txt")


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


F = _load("gapfetch", "EXPLORATORY_atc_gap_map_fetch.py")   # frozen gap-map helpers: curl wrapper, Recorder, hash gate, sha256
CT_BASE = F.CT_BASE

# ----------------------------------------------------------------------------------------------
# Frozen constants (pre-registration sections 3, 4 and 5)
# ----------------------------------------------------------------------------------------------
SEED = 20261214
CLOSED = ["COMPLETED", "TERMINATED", "WITHDRAWN", "SUSPENDED"]     # the denominator of quantity 1
STOPPED = ["TERMINATED", "WITHDRAWN", "SUSPENDED"]                 # the numerator of quantity 1
SOURCE_ADV = "AREA[StudyType]INTERVENTIONAL"                       # the only server-side filter; everything else is local and counted
PAGE = 1000
CHUNK = 100
SAMPLE_N = 200                                                     # comparison tumour: random sample of the closed treatment trials

FIELDS = ("NCTId|OrgStudyId|BriefTitle|OfficialTitle|Condition|OverallStatus|WhyStopped|StartDate|PrimaryCompletionDate|CompletionDate|"
          "EnrollmentInfo|Phase|DesignPrimaryPurpose|StudyType|LeadSponsorClass|LocationCountry|HasResults|StatusVerifiedDate|LastUpdatePostDate")
LIGHT_FIELDS = "NCTId|BriefTitle|OfficialTitle|Condition|OverallStatus|DesignPrimaryPurpose|StudyType"   # no why-stopped text before sampling

# Population A and B (thyroid): two source queries, union, then local classification (the exact strings are part of the freeze)
THYROID_COND = ('"thyroid cancer" OR "thyroid carcinoma" OR "thyroid neoplasms" OR "thyroid neoplasm" OR "thyroid tumor" OR "thyroid malignancy" OR '
                '"anaplastic thyroid" OR "undifferentiated thyroid" OR "differentiated thyroid" OR "papillary thyroid" OR "follicular thyroid" OR "medullary thyroid"')
THYROID_TITLE = "thyroid"
# Comparison C: one rare, aggressive solid tumour chosen before any query (justification in the pre-registration). The reviewer may change it
# BEFORE freezing by editing COMP_* only; COMP_BAN feeds the blindness guard.
COMP_NAME = "biliary tract cancer (cholangiocarcinoma, bile duct and gallbladder cancer)"
COMP_COND = ('"cholangiocarcinoma" OR "biliary tract cancer" OR "bile duct cancer" OR "gallbladder cancer" OR "biliary tract neoplasms" OR "bile duct neoplasms"')
COMP_TITLE = '"cholangiocarcinoma" OR "biliary tract cancer" OR "bile duct cancer" OR "gallbladder cancer"'
COMP_BAN = r"cholangio|biliary|bile[ -]duct|gall ?bladder|\bBTC\b"
COMP_RE = re.compile(r"cholangiocarcinoma|bile[ -]duct[^.;|]{0,20}(cancer|carcinoma|neoplasm|tumou?r|malignan)|"
                     r"biliary[^.;|]{0,25}(cancer|carcinoma|neoplasm|tumou?r|malignan|adenocarcinoma)|gall ?bladder[^.;|]{0,20}(cancer|carcinoma|neoplasm|adenocarcinoma)|\bBTC\b", re.I)

# Local classification of the thyroid records (applied to conditions, brief title and official title, joined with ' | ' so that
# a pattern never spans two fields; keywords and descriptions are NOT searched)
THYROID_RE = re.compile(r"thyroid", re.I)
ATC_RE = re.compile(r"anaplastic[^.;|]{0,40}thyroid|thyroid[^.;|]{0,40}anaplastic|undifferentiated[^.;|]{0,30}thyroid|thyroid[^.;|]{0,30}undifferentiated", re.I)
ATC_ACRONYM_RE = re.compile(r"\bATC\b")                  # counts only when the text also contains 'thyroid'
THYCA_RE = re.compile(r"thyroid[^.;|]{0,40}(cancer|carcinoma|neoplasm|tumou?r|malignan|adenocarcinoma)|(cancer|carcinoma|neoplasm|tumou?r|malignan)[^.;|]{0,40}thyroid|"
                      r"\b(DTC|PTC|MTC|PDTC)\b|radio-?iodine[- ]refractory|\bRAI[- ]refractory|papillary thyroid|medullary thyroid|follicular thyroid|differentiated thyroid", re.I)
BANNED = re.compile(r"thyroid|anaplastic|undifferentiated|\bATC\b|" + COMP_BAN, re.I)


def now_utc():
    return F.now_utc()


def chunks(xs, n):
    return [xs[i:i + n] for i in range(0, len(xs), n)]


class Guard:
    """Blocks any request that contains a thyroid, ATC or comparison-tumour term unless real=True (set only by a verified --run)."""
    def __init__(self, real=False):
        self.real = real

    def check(self, url, params=None, body=None):
        if self.real:
            return
        text = urllib.parse.unquote_plus(url + " " + json.dumps(params or {}) + " " + json.dumps(body or {}))
        m = BANNED.search(text)
        if m:
            raise RuntimeError(f"guard: thyroid / ATC / comparison-tumour queries are not allowed outside --run (matched {m.group(0)!r})")


def http(guard, url, params=None, **kw):
    guard.check(url, params)
    return F.http(F.Guard(real=True), url, params, **kw)   # the gap-map guard is bypassed on purpose: ours blocks a different term list


# ----------------------------------------------------------------------------------------------
# Query construction (pure; used by --check with unrelated terms and by --run with the frozen terms)
# ----------------------------------------------------------------------------------------------
def list_params(cond=None, titles=None, fields=FIELDS, page_size=PAGE, token=None, statuses=None):
    p = {"filter.advanced": SOURCE_ADV, "fields": fields, "pageSize": str(page_size), "countTotal": "true", "format": "json"}
    if cond:
        p["query.cond"] = cond
    if titles:
        p["query.titles"] = titles
    if statuses:
        p["filter.overallStatus"] = "|".join(statuses)
    if token:
        p["pageToken"] = token
    return p


def ids_params(ids, fields=FIELDS):
    return {"filter.ids": "|".join(ids), "fields": fields, "pageSize": str(len(ids)), "format": "json"}


def list_all(guard, rec, label, cond=None, titles=None, fields=FIELDS, page_size=PAGE, statuses=None, max_pages=60, pause=0.3, real=False):
    """Follows nextPageToken. Returns (studies, totalCount). Every page is saved when rec is not None."""
    token, out, total, n = None, [], None, 0
    while True:
        params = list_params(cond, titles, fields, page_size, token, statuses)
        status, content, full = (F.http(F.Guard(real=True), CT_BASE + "/studies", params) if real else http(guard, CT_BASE + "/studies", params))
        n += 1
        if rec is not None:
            rec.save(f"{label}_p{n:03d}", full, status, content)
        if status != 200:
            raise RuntimeError(f"ClinicalTrials.gov HTTP {status} for {label} page {n}")
        d = json.loads(content)
        total = d.get("totalCount", total)
        out += d.get("studies", [])
        token = d.get("nextPageToken")
        if not token or n >= max_pages:
            if token:
                raise RuntimeError(f"{label}: more than {max_pages} pages; refusing to truncate silently")
            return out, total
        time.sleep(pause)


# ----------------------------------------------------------------------------------------------
# Record parsing (pure; unit-tested)
# ----------------------------------------------------------------------------------------------
def _s(x):
    return x if isinstance(x, str) else ""


def parse_date(s):
    """'YYYY', 'YYYY-MM' or 'YYYY-MM-DD' -> (year, month or None); (None, None) when absent or unreadable."""
    m = re.fullmatch(r"(\d{4})(?:-(\d{2}))?(?:-\d{2})?", (s or "").strip())
    if not m:
        return (None, None)
    mo = int(m.group(2)) if m.group(2) else None
    return (int(m.group(1)), mo if mo and 1 <= mo <= 12 else None)


def months_between(a, b):
    """Whole calendar months from date string a to date string b; None unless both have month precision."""
    (y1, m1), (y2, m2) = parse_date(a), parse_date(b)
    if None in (y1, m1, y2, m2):
        return None
    return (y2 - y1) * 12 + (m2 - m1)


def record_text(study):
    p = study.get("protocolSection") or {}
    idm = p.get("identificationModule") or {}
    return " | ".join(list((p.get("conditionsModule") or {}).get("conditions") or []) + [_s(idm.get("briefTitle")), _s(idm.get("officialTitle"))])


def trial_row(study):
    """The flat record used by every analysis step. Nothing is imputed; absent values stay None or ''."""
    p = study.get("protocolSection") or {}
    idm, st, des = p.get("identificationModule") or {}, p.get("statusModule") or {}, p.get("designModule") or {}
    sp, loc = p.get("sponsorCollaboratorsModule") or {}, (p.get("contactsLocationsModule") or {}).get("locations") or []
    en, dstr = des.get("enrollmentInfo") or {}, lambda k: st.get(k) or {}
    conds = (p.get("conditionsModule") or {}).get("conditions") or []
    countries = {_s(x.get("country")).strip() for x in loc if _s(x.get("country")).strip()}
    return dict(nct=idm.get("nctId"), org_study_id=_s((idm.get("orgStudyIdInfo") or {}).get("id")), brief_title=_s(idm.get("briefTitle")),
                official_title=_s(idm.get("officialTitle")), conditions=" ; ".join(conds), n_conditions=len(conds),
                status=st.get("overallStatus"), why_stopped=_s(st.get("whyStopped")),
                start_date=_s(dstr("startDateStruct").get("date")), start_type=_s(dstr("startDateStruct").get("type")),
                primary_completion_date=_s(dstr("primaryCompletionDateStruct").get("date")), primary_completion_type=_s(dstr("primaryCompletionDateStruct").get("type")),
                completion_date=_s(dstr("completionDateStruct").get("date")), completion_type=_s(dstr("completionDateStruct").get("type")),
                enrolment=en.get("count") if isinstance(en.get("count"), int) else None, enrolment_type=_s(en.get("type")),
                phases="|".join(des.get("phases") or []), study_type=_s(des.get("studyType")),
                primary_purpose=_s((des.get("designInfo") or {}).get("primaryPurpose")),
                lead_sponsor_class=_s((sp.get("leadSponsor") or {}).get("class")), n_sites=len(loc), n_countries=len(countries),
                has_results=study.get("hasResults") is True, verified=_s(st.get("statusVerifiedDate")),
                last_update=_s(dstr("lastUpdatePostDateStruct").get("date")))


def classify_thyroid(study):
    """'A' (names anaplastic or undifferentiated thyroid cancer in conditions or a title), 'B' (names thyroid cancer, not ATC), or None."""
    t = record_text(study)
    if ATC_RE.search(t) or (ATC_ACRONYM_RE.search(t) and THYROID_RE.search(t)):
        return "A"
    return "B" if THYCA_RE.search(t) else None


def in_comparator(study):
    return bool(COMP_RE.search(record_text(study)))


def is_treatment(row):
    return row["primary_purpose"] == "TREATMENT"


def comparator_sample(frame_ids, seed=SEED, n=SAMPLE_N):
    """Fixed-seed random sample of the sorted frame (all of it when the frame is not larger than n). Sorted output."""
    ids = sorted(set(frame_ids))
    if len(ids) <= n:
        return ids
    return sorted(random.Random(seed).sample(ids, n))


def population_summary(rows_by_group):
    """Funnel counts per group from trial rows (dict group -> list of rows)."""
    out = {}
    for g, rows in rows_by_group.items():
        tr = [r for r in rows if is_treatment(r)]
        out[g] = dict(n_fetched_and_classified=len(rows), n_treatment=len(tr), n_not_treatment=len(rows) - len(tr),
                      n_closed=sum(r["status"] in CLOSED for r in tr), n_stopped=sum(r["status"] in STOPPED for r in tr),
                      n_stopped_with_text=sum(r["status"] in STOPPED and bool(r["why_stopped"].strip()) for r in tr))
    return out


# ----------------------------------------------------------------------------------------------
# Schema expectations (learned from out-of-set unrelated trials and from the v2 metadata endpoint)
# ----------------------------------------------------------------------------------------------
def metadata_pieces(meta):
    pieces, paths = set(), []

    def walk(nodes, prefix=""):
        for n in nodes:
            path = (prefix + "." + n["name"]) if prefix else n["name"]
            pieces.add(n.get("piece"))
            paths.append(path)
            walk(n.get("children") or [], path)
    walk(meta)
    return pieces, paths


def history_paths(paths):
    """Fields that would hold earlier versions of a record. 'versionHolder' is the data snapshot date of the whole database, not a record history."""
    return [p for p in paths if re.search(r"histor|revision|previous|archive|version", p, re.I) and not p.endswith("miscInfoModule.versionHolder")]


# ----------------------------------------------------------------------------------------------
# --check
# ----------------------------------------------------------------------------------------------
def git_excluded(rel):
    return subprocess.run(["git", "-C", ROOT, "check-ignore", "-q", rel]).returncode == 0


def do_check():
    g = Guard(False)
    ok_all = True

    def rep(name, ok, detail=""):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("PASS " if ok else "FAIL ") + name + (" :: " + detail if detail else ""))

    for name, kw in [("thyroid term", dict(params={"query.cond": "anaplastic thyroid"})), ("ATC acronym", dict(params={"query.titles": "ATC"})),
                     ("comparison tumour term", dict(params={"query.cond": "cholangiocarcinoma"})), ("comparison tumour term in titles", dict(params={"query.titles": "gallbladder cancer"}))]:
        try:
            g.check(CT_BASE + "/studies", **kw)
            rep(f"guard blocks a {name}", False)
        except RuntimeError:
            rep(f"guard blocks a {name}", True)
    try:
        g.check(CT_BASE + "/studies", list_params(cond="psoriasis", fields=FIELDS))
        rep("guard allows the unrelated probe query with the real field list", True)
    except RuntimeError:
        rep("guard allows the unrelated probe query with the real field list", False)
    s, c, _ = http(g, CT_BASE + "/version")
    rep("ClinicalTrials.gov /version", s == 200 and b"dataTimestamp" in c, json.loads(c).get("dataTimestamp", "") if s == 200 else f"HTTP {s}")
    # metadata: every requested piece exists; the API exposes no history of the record
    s, c, _ = http(g, CT_BASE + "/studies/metadata")
    if s == 200:
        pieces, paths = metadata_pieces(json.loads(c))
        want = set(FIELDS.split("|")) | set(LIGHT_FIELDS.split("|"))
        rep("every requested field piece exists in the v2 metadata", want <= pieces, "missing: " + ",".join(sorted(want - pieces)) if not want <= pieces else f"{len(want)} pieces")
        hp = history_paths(paths)
        rep("v2 metadata exposes no history / version field (quantity 3: the original enrolment target is not recoverable; no history scraping)", not hp,
            "history-like fields: " + ",".join(hp) if hp else f"{len(paths)} fields scanned")
    else:
        rep("v2 metadata reachable", False, f"HTTP {s}")
    # query shape on unrelated trials: cond + titles, status filter, two pages, full field list
    p = list_params(cond='"psoriasis" OR "plaque psoriasis"', fields=FIELDS, page_size=20, statuses=CLOSED)
    s, c, full = http(g, CT_BASE + "/studies", p)
    d = json.loads(c) if s == 200 else {}
    studies = d.get("studies", [])
    rep("listing with cond, source filter, status filter and the real field list", s == 200 and len(studies) == 20 and "nextPageToken" in d, f"HTTP {s}; {len(studies)} records; total {d.get('totalCount')}")
    if d.get("nextPageToken"):
        s2, c2, _ = http(g, CT_BASE + "/studies", list_params(cond='"psoriasis" OR "plaque psoriasis"', fields=FIELDS, page_size=20, statuses=CLOSED, token=d["nextPageToken"]))
        d2 = json.loads(c2) if s2 == 200 else {}
        rep("pagination with pageToken returns different records", s2 == 200 and {x["protocolSection"]["identificationModule"]["nctId"] for x in d2.get("studies", [])}.isdisjoint(
            {x["protocolSection"]["identificationModule"]["nctId"] for x in studies}) and len(d2.get("studies", [])) > 0)
    s3, c3, _ = http(g, CT_BASE + "/studies", list_params(titles="psoriasis", fields=LIGHT_FIELDS, page_size=5))
    rep("title query with the light field list", s3 == 200 and len(json.loads(c3).get("studies", [])) == 5 if s3 == 200 else False, f"HTTP {s3}")
    rows = [trial_row(x) for x in studies]
    rep("trial_row parses every probe record (status, enrolment count, purpose, sponsor class)",
        rows and all(r["nct"] and r["status"] in CLOSED and r["primary_purpose"] in ("TREATMENT", "PREVENTION", "DIAGNOSTIC", "SUPPORTIVE_CARE", "BASIC_SCIENCE",
                                                                                      "HEALTH_SERVICES_RESEARCH", "SCREENING", "OTHER", "") for r in rows),
        f"{len(rows)} records; with why-stopped text {sum(bool(r['why_stopped']) for r in rows)}; with enrolment {sum(r['enrolment'] is not None for r in rows)}; "
        f"with start date {sum(bool(r['start_date']) for r in rows)}; with listed locations {sum(r['n_sites'] > 0 for r in rows)}")
    # the real chunk size on filter.ids
    ids = []
    pp = list_params(cond="psoriasis", fields="NCTId", page_size=CHUNK, statuses=CLOSED)
    s4, c4, _ = http(g, CT_BASE + "/studies", pp)
    if s4 == 200:
        ids = [x["protocolSection"]["identificationModule"]["nctId"] for x in json.loads(c4).get("studies", [])]
    if len(ids) == CHUNK:
        s5, c5, full5 = http(g, CT_BASE + "/studies", ids_params(ids))
        got = json.loads(c5).get("studies", []) if s5 == 200 else []
        rep(f"filter.ids with {CHUNK} ids and the real field list", s5 == 200 and len(got) == CHUNK, f"HTTP {s5}; {len(got)} records; url length {len(full5)}")
    else:
        rep(f"filter.ids with {CHUNK} ids (not enough unrelated ids returned to test)", False, f"{len(ids)} ids")
    # sampling mechanics
    fr = ids[:] if ids else []
    rep("comparator sampling is deterministic and sorted", comparator_sample(fr, SEED, 30) == comparator_sample(fr, SEED, 30) == sorted(comparator_sample(fr, SEED, 30)) and len(comparator_sample(fr, SEED, 30)) == min(30, len(set(fr))))
    print(f"INFO raw directory git-excluded: {git_excluded('data/atc_trials_stopped_raw/x')}; coding directory git-excluded: {git_excluded(CODING_REL + '/x')} "
          f"(both required by --run; add 'data/atc_trials_stopped_raw/' and '{CODING_REL}/' to .git/info/exclude)")
    print("INFO no thyroid, ATC or comparison-tumour query was run in --check; only unrelated psoriasis records were fetched")
    print("ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED")
    return 0 if ok_all else 1


# ----------------------------------------------------------------------------------------------
# --run
# ----------------------------------------------------------------------------------------------
def do_run(h):
    if not F.prereg_hash_ok(h, PREREG, PREREG_SHA):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_TRIALS_STOPPED.md and appear in notes/PREREG_ATC_TRIALS_STOPPED.sha256.txt")
    for rel in ("data/atc_trials_stopped_raw/x", CODING_REL + "/x"):
        if not git_excluded(rel):
            sys.exit(f"refusing to run: {os.path.dirname(rel)}/ is not git-excluded")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    outdir = os.path.join(RAW_ROOT, stamp)
    rec = F.Recorder(outdir)
    with open(os.path.join(outdir, "RUN_INFO.json"), "w") as f:
        json.dump(dict(snapshot_utc=now_utc(), prereg_sha256=h, script_sha256=F.sha256_file(os.path.abspath(__file__)), seed=SEED, sample_n=SAMPLE_N,
                       fields=FIELDS, light_fields=LIGHT_FIELDS, thyroid_cond=THYROID_COND, thyroid_title=THYROID_TITLE, comp_name=COMP_NAME,
                       comp_cond=COMP_COND, comp_title=COMP_TITLE, source_filter=SOURCE_ADV), f, indent=2)
    s, c, full = F.http(F.Guard(real=True), CT_BASE + "/version")
    rec.save("ct_version", full, s, c)
    # 1. thyroid universe: conditions query and title query, full fields (why-stopped included), union by NCT id
    univ, totals = {}, {}
    for lab, kw in (("ct_thy_cond", dict(cond=THYROID_COND)), ("ct_thy_title", dict(titles=THYROID_TITLE))):
        studies, total = list_all(None, rec, lab, real=True, **kw)
        totals[lab] = dict(returned=len(studies), totalCount=total)
        for x in studies:
            univ[x["protocolSection"]["identificationModule"]["nctId"]] = x
    groups = {n: classify_thyroid(x) for n, x in univ.items()}
    groups = {n: g for n, g in groups.items() if g}
    rows = {g: [trial_row(univ[n]) for n in sorted(groups) if groups[n] == g] for g in ("A", "B")}
    # 2. comparison tumour: light listing (no why-stopped text), local frame, fixed-seed sample, full fields for the sample only
    clist = {}
    for lab, kw in (("ct_comp_cond", dict(cond=COMP_COND)), ("ct_comp_title", dict(titles=COMP_TITLE))):
        studies, total = list_all(None, rec, lab, fields=LIGHT_FIELDS, real=True, **kw)
        totals[lab] = dict(returned=len(studies), totalCount=total)
        for x in studies:
            clist[x["protocolSection"]["identificationModule"]["nctId"]] = x
    frame_all = sorted(n for n, x in clist.items() if in_comparator(x))
    lrows = {n: trial_row(clist[n]) for n in frame_all}
    frame = [n for n in frame_all if is_treatment(lrows[n]) and lrows[n]["status"] in CLOSED]
    sample = comparator_sample(frame)
    csamp = {}
    for i, ch in enumerate(chunks(sample, CHUNK), 1):
        s, c, full = F.http(F.Guard(real=True), CT_BASE + "/studies", ids_params(ch))
        rec.save(f"ct_comp_sample_c{i:03d}", full, s, c, note=f"{len(ch)} ids")
        if s != 200:
            raise RuntimeError(f"ClinicalTrials.gov HTTP {s} for the comparison sample chunk {i}")
        for x in json.loads(c).get("studies", []):
            csamp[x["protocolSection"]["identificationModule"]["nctId"]] = x
        time.sleep(0.3)
    rows["C"] = [trial_row(csamp[n]) for n in sample if n in csamp]
    pop = dict(groups=groups, comparator_listed=len(clist), comparator_matching_text=len(frame_all), comparator_frame_closed_treatment=frame, comparator_sample=sample,
               comparator_sample_not_returned=[n for n in sample if n not in csamp], source_totals=totals, funnel=population_summary(rows),
               rule=dict(closed=CLOSED, stopped=STOPPED, seed=SEED, sample_n=SAMPLE_N))
    with open(os.path.join(outdir, "POPULATION.json"), "w") as f:
        json.dump(pop, f, indent=1)
    print(f"thyroid universe {len(univ)} records; classified A {len(rows['A'])}, B {len(rows['B'])}; comparison tumour listed {len(clist)}, matching text {len(frame_all)}, "
          f"closed treatment frame {len(frame)}, sample {len(sample)}, returned {len(csamp)}")
    for g, v in pop["funnel"].items():
        print(f"  {g}: " + ", ".join(f"{k}={x}" for k, x in v.items()))
    print("RAW DATA SAVED:", outdir)
    return 0


# ----------------------------------------------------------------------------------------------
# --selftest (synthetic fixtures; no network)
# ----------------------------------------------------------------------------------------------
def synth_study(nct, conds, title="A study", status="TERMINATED", why="", start="2015-03", pcd="2016-09", enrol=7, etype="ACTUAL", purpose="TREATMENT",
                phases=("PHASE2",), cls="OTHER", locs=("United States", "United States", "Canada"), off="", results=False):
    return {"protocolSection": {
        "identificationModule": {"nctId": nct, "orgStudyIdInfo": {"id": "ORG-" + nct[-3:]}, "briefTitle": title, "officialTitle": off},
        "statusModule": {"overallStatus": status, "whyStopped": why, "statusVerifiedDate": "2020-01", "startDateStruct": {"date": start},
                         "primaryCompletionDateStruct": {"date": pcd}, "completionDateStruct": {"date": pcd}, "lastUpdatePostDateStruct": {"date": "2020-02-01"}},
        "sponsorCollaboratorsModule": {"leadSponsor": {"class": cls}}, "conditionsModule": {"conditions": list(conds)},
        "designModule": {"studyType": "INTERVENTIONAL", "phases": list(phases), "designInfo": {"primaryPurpose": purpose}, "enrollmentInfo": {"count": enrol, "type": etype}},
        "contactsLocationsModule": {"locations": [{"country": c} for c in locs]}}, "hasResults": results}


def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    G = Guard(False)
    for name, kw in [("thyroid", {"query.cond": "Thyroid Cancer"}), ("ATC", {"query.titles": "ATC"}), ("anaplastic", {"query.cond": "Anaplastic carcinoma"}),
                     ("undifferentiated", {"query.cond": "undifferentiated"}), ("cholangiocarcinoma", {"query.cond": "Cholangiocarcinoma"}),
                     ("biliary", {"query.titles": "biliary tract"}), ("bile duct", {"query.cond": "bile duct"}), ("gallbladder", {"query.cond": "Gall bladder cancer"})]:
        try:
            G.check(CT_BASE + "/studies", kw)
            ok(f"guard blocks {name}", False)
        except RuntimeError:
            ok(f"guard blocks {name}", True)
    try:
        G.check(CT_BASE + "/studies", list_params(cond="psoriasis", titles="psoriasis", statuses=CLOSED))
        ok("guard allows psoriasis with the real field list and statuses", True)
    except RuntimeError:
        ok("guard allows psoriasis with the real field list and statuses", False)
    for q in (THYROID_COND, THYROID_TITLE, COMP_COND, COMP_TITLE):
        ok("the frozen real query strings are blocked outside --run: " + q[:30], bool(BANNED.search(q)))
    G.real = True
    G.check(CT_BASE + "/studies", {"query.cond": THYROID_COND})
    ok("guard off in real mode", True)
    # params
    p = list_params(cond="x", titles="y", statuses=CLOSED, token="T", page_size=7)
    ok("list_params", p["filter.advanced"] == SOURCE_ADV and p["filter.overallStatus"] == "COMPLETED|TERMINATED|WITHDRAWN|SUSPENDED" and p["pageToken"] == "T" and p["pageSize"] == "7"
       and p["query.cond"] == "x" and p["query.titles"] == "y" and "filter.overallStatus" not in list_params(cond="x"))
    ok("ids_params", ids_params(["NCT1", "NCT2"])["filter.ids"] == "NCT1|NCT2" and ids_params(["NCT1", "NCT2"])["pageSize"] == "2")
    ok("chunks", chunks(list(range(7)), 3) == [[0, 1, 2], [3, 4, 5], [6]])
    ok("WhyStopped and the closed statuses are in the frozen lists", "WhyStopped" in FIELDS and "WhyStopped" not in LIGHT_FIELDS and set(STOPPED) < set(CLOSED) and CLOSED == ["COMPLETED", "TERMINATED", "WITHDRAWN", "SUSPENDED"])
    # dates
    ok("parse_date", parse_date("2015-03") == (2015, 3) and parse_date("2015") == (2015, None) and parse_date("2015-03-20") == (2015, 3) and parse_date("") == (None, None) and parse_date("2015-13") == (2015, None))
    ok("months_between", months_between("2015-03", "2016-09") == 18 and months_between("2015-03", "2015-03") == 0 and months_between("2015", "2016-09") is None
       and months_between("2016-01-31", "2015-12-01") == -1 and months_between("", "2015-01") is None)
    # classification
    A1 = synth_study("NCT00000001", ["Anaplastic Thyroid Cancer"])
    A2 = synth_study("NCT00000002", ["Solid Tumors", "ATC", "Thyroid"], title="Basket")
    A3 = synth_study("NCT00000003", ["Carcinoma"], title="Undifferentiated carcinoma of the thyroid gland")
    A4 = synth_study("NCT00000004", ["Thyroid Cancer"], off="Trial in thyroid cancer, including anaplastic subtype")
    B1 = synth_study("NCT00000005", ["Papillary Thyroid Cancer"])
    B2 = synth_study("NCT00000006", ["Differentiated Thyroid Carcinoma", "Radioiodine-refractory"])
    B3 = synth_study("NCT00000007", ["MTC"], title="Selpercatinib in medullary thyroid cancer")
    N1 = synth_study("NCT00000008", ["Graves Disease"], title="Antithyroid drug course")
    N2 = synth_study("NCT00000009", ["Anaplastic Large Cell Lymphoma"])
    N3 = synth_study("NCT00000010", ["Hypothyroidism"], title="Levothyroxine dosing")
    N4 = synth_study("NCT00000011", ["Lung Cancer", "Thyroid Eye Disease"], title="Two unrelated conditions")
    N5 = synth_study("NCT00000012", ["Prostate Cancer"], title="ATC code trial")       # ATC acronym without thyroid: not ATC
    N6 = synth_study("NCT00000013", ["Anaplastic Astrocytoma"], title="A glioma study of thyroid hormone use")   # patterns must not span fields
    ok("ATC: anaplastic/undifferentiated thyroid in conditions or titles", [classify_thyroid(x) for x in (A1, A3)] == ["A", "A"])
    ok("ATC acronym counts only together with 'thyroid'", classify_thyroid(A2) == "A" and classify_thyroid(N5) is None)
    ok("a trial naming thyroid cancer generally (officialTitle mentions anaplastic subtype) is ATC by the title rule", classify_thyroid(A4) == "A")
    ok("B: thyroid cancer not ATC", [classify_thyroid(x) for x in (B1, B2, B3)] == ["B", "B", "B"])
    ok("non-malignant thyroid and anaplastic lymphoma are not classified", [classify_thyroid(x) for x in (N1, N2, N3, N4)] == [None] * 4)
    ok("patterns do not span two fields", classify_thyroid(N6) is None)
    ok("record_text joins fields with a separator", " | " in record_text(A1))
    # comparator
    C1 = synth_study("NCT00000020", ["Cholangiocarcinoma"])
    C2 = synth_study("NCT00000021", ["Biliary Tract Neoplasms"], title="Gemcitabine in biliary tract cancer")
    C3 = synth_study("NCT00000022", ["Biliary Atresia"], title="Kasai procedure")
    C4 = synth_study("NCT00000023", ["Gallbladder Cancer"])
    C5 = synth_study("NCT00000024", ["Bile Duct Stones"], title="ERCP")
    ok("comparator text rule includes the tumour and excludes benign biliary disease", [in_comparator(x) for x in (C1, C2, C4)] == [True] * 3 and [in_comparator(x) for x in (C3, C5, A1)] == [False] * 3)
    ids = [f"NCT{i:08d}" for i in range(1, 501)]
    s1, s2 = comparator_sample(ids), comparator_sample(list(reversed(ids)))
    ok("sample: fixed seed, order-independent, sorted, size 200, subset", s1 == s2 and s1 == sorted(s1) and len(s1) == SAMPLE_N and set(s1) <= set(ids))
    ok("sample: a small frame is taken whole", comparator_sample(ids[:50]) == ids[:50])
    ok("sample: a different seed gives a different sample", comparator_sample(ids, SEED + 1) != s1)
    # trial_row
    r = trial_row(synth_study("NCT00000030", ["Anaplastic Thyroid Cancer", "x"], why="Slow accrual", enrol=3, results=True))
    ok("trial_row fields", r["nct"] == "NCT00000030" and r["why_stopped"] == "Slow accrual" and r["enrolment"] == 3 and r["enrolment_type"] == "ACTUAL" and r["n_sites"] == 3 and r["n_countries"] == 2
       and r["n_conditions"] == 2 and r["lead_sponsor_class"] == "OTHER" and r["primary_purpose"] == "TREATMENT" and r["has_results"] is True and r["phases"] == "PHASE2"
       and r["start_date"] == "2015-03" and r["primary_completion_date"] == "2016-09")
    r2 = trial_row({"protocolSection": {"identificationModule": {"nctId": "NCT00000031"}, "statusModule": {"overallStatus": "WITHDRAWN"}}})
    ok("trial_row tolerates a minimal record (nothing imputed)", r2["enrolment"] is None and r2["why_stopped"] == "" and r2["n_sites"] == 0 and r2["start_date"] == "" and r2["primary_purpose"] == "" and not r2["has_results"])
    ok("is_treatment", is_treatment(r) and not is_treatment(r2))
    # funnel
    rows = {"A": [trial_row(A1), trial_row(synth_study("NCT00000040", ["x"], status="RECRUITING")), trial_row(synth_study("NCT00000041", ["x"], purpose="DIAGNOSTIC")),
                  trial_row(synth_study("NCT00000042", ["x"], status="WITHDRAWN", why="  "))]}
    A1w = synth_study("NCT00000043", ["x"], status="TERMINATED", why="slow")
    rows["A"].append(trial_row(A1w))
    f = population_summary(rows)["A"]
    ok("funnel counts", f == dict(n_fetched_and_classified=5, n_treatment=4, n_not_treatment=1, n_closed=3, n_stopped=3, n_stopped_with_text=1))
    # metadata helpers
    meta = [{"name": "protocolSection", "piece": "ProtocolSection", "children": [{"name": "statusModule", "piece": "StatusModule", "children": [{"name": "whyStopped", "piece": "WhyStopped"}]}]}]
    pcs, paths = metadata_pieces(meta)
    ok("metadata_pieces and history detection", "WhyStopped" in pcs and paths[-1] == "protocolSection.statusModule.whyStopped" and history_paths(paths) == []
       and history_paths(paths + ["x.versionHolder"]) == ["x.versionHolder"]
       and history_paths(["derivedSection.miscInfoModule.versionHolder", "a.historyOfChanges"]) == ["a.historyOfChanges"])
    # hash gate (gap-map implementation tested on a temporary file)
    pm, ps = os.path.join(outdir, "p.md"), os.path.join(outdir, "p.sha256.txt")
    open(pm, "w").write("draft")
    hh = F.sha256_file(pm)
    ok("hash gate refuses when the sha file is absent", not F.prereg_hash_ok(hh, pm, ps))
    open(ps, "w").write(hh + "\n")
    ok("hash gate accepts a matching hash and refuses a wrong one", F.prereg_hash_ok(hh, pm, ps) and not F.prereg_hash_ok("0" * 64, pm, ps))
    open(pm, "w").write("edited")
    ok("hash gate refuses after the file is edited", not F.prereg_hash_ok(hh, pm, ps))
    ok("paths point at this pre-registration", PREREG.endswith("PREREG_ATC_TRIALS_STOPPED.md") and PREREG_SHA.endswith("PREREG_ATC_TRIALS_STOPPED.sha256.txt")
       and RAW_ROOT.endswith(os.path.join("data", "atc_trials_stopped_raw")))
    print("SELFTEST " + ("FAILED: " + "; ".join(fails) if fails else "PASSED"))
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    a = ap.parse_args()
    if a.selftest is not None:
        sys.exit(selftest(a.selftest or tempfile.mkdtemp(prefix="atcstopped_fetch_selftest_")))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256))


if __name__ == "__main__":
    main()
