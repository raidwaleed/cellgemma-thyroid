#!/usr/bin/env python3
"""EXPLORATORY ATC basket enrolment: data fetching, implementing notes/PREREG_ATC_BASKET_ENROLMENT.md.

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use.
Registry results are sponsor-chosen summaries, not a census of who was enrolled.

Question: among closed gap-map candidate trials with results posted on ClinicalTrials.gov, how many report thyroid or ATC
participants? This script only DOWNLOADS the structured records. Nothing is coded or counted here.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only; no network; writes only into DIR (default: temp dir)
  --check                     schema reachability on OUT-OF-SET, UNRELATED trials only (psoriasis). A guard refuses any URL that
                              contains a thyroid term, a listed agent name, or the NCT id of any gap-map candidate trial, so no
                              candidate record and no results section of a candidate can be fetched in this mode.
  --run --prereg-sha256 HEX   the real fetch. Refuses unless HEX equals the sha256 of notes/PREREG_ATC_BASKET_ENROLMENT.md AND
                              appears in notes/PREREG_ATC_BASKET_ENROLMENT.sha256.txt, and refuses if the raw directory is not
                              git-excluded. Step 1: light record (status, hasResults, enrolment) for every candidate NCT.
                              Step 2: full results section for the pre-registered population only.
                              Saves every raw response (UTC timestamp, sha256) under data/atc_basket_enrolment_raw/<UTC stamp>/.

Run with:  python3 -I scripts/EXPLORATORY_atc_basket_enrolment_fetch.py --check
Any edit after the freeze voids the freeze.
"""
import argparse
import csv
import datetime
import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GAP = os.path.join(ROOT, "results", "EXPLORATORY_atc_gap_map")
CAND_CSV = os.path.join(GAP, "trial_candidates_internal.csv")
ELIG_CSV = os.path.join(GAP, "coding_final", "eligibility_final.csv")
MATCH_CSV = os.path.join(GAP, "coding_final", "match_final.csv")
RAW_ROOT = os.path.join(ROOT, "data", "atc_basket_enrolment_raw")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_BASKET_ENROLMENT.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_BASKET_ENROLMENT.sha256.txt")


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


F = _load("gapfetch", "EXPLORATORY_atc_gap_map_fetch.py")   # frozen gap-map fetch helpers (http wrapper, recorder, hash gate, agent list)

CT_BASE = F.CT_BASE
OPEN_STATUSES = F.OPEN_STATUSES
# ----------------------------------------------------------------------------------------------
# Frozen constants (pre-registration sections 3 and 4)
# ----------------------------------------------------------------------------------------------
INCLUDE_UNMATCHED = False        # population = candidate trials with a FULL or PARTIAL genotype-match row (gap-map final coding)
EXCLUDED_STATUSES = {"WITHDRAWN"}  # withdrawn trials enrol nobody; they cannot carry results
LIGHT_FIELDS = "NCTId|HasResults|OverallStatus|StatusVerifiedDate|BriefTitle|Condition|EnrollmentInfo"
RESULT_FIELDS = LIGHT_FIELDS + "|ArmsInterventionsModule|ResultsSection"
CHUNK_LIGHT = 100
CHUNK_RESULTS = 10
# fixed out-of-set, unrelated probes used by --check (psoriasis trials with posted results; confirmed absent from the gap-map candidate set)
PROBE_IDS = ["NCT00156247", "NCT01707043"]
PROBE_LIST_COND = "psoriasis"


def now_utc():
    return F.now_utc()


# ----------------------------------------------------------------------------------------------
# Inputs (local gap-map files only)
# ----------------------------------------------------------------------------------------------
def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def candidate_ncts(path=CAND_CSV):
    return sorted({r["nct"] for r in read_csv(path)})


def matched_ncts(path=MATCH_CSV):
    return {r["nct"] for r in read_csv(path) if r["code"] in ("FULL", "PARTIAL")}


def ids_params(ids, fields, page_size=None):
    return {"filter.ids": "|".join(ids), "fields": fields, "pageSize": str(page_size or len(ids)), "format": "json"}


def chunks(xs, n):
    return [xs[i:i + n] for i in range(0, len(xs), n)]


class Guard:
    """Blocks any request that contains a thyroid term, a listed agent name or a gap-map candidate NCT id unless real=True
    (only set by a verified --run)."""
    def __init__(self, real=False, candidates=()):
        self.real = real
        self.cands = set(candidates)

    def check(self, url, params=None, body=None):
        if self.real:
            return
        text = urllib.parse.unquote_plus(url + " " + json.dumps(params or {}) + " " + json.dumps(body or {}))
        m = F.BANNED.search(text)
        if m:
            raise RuntimeError(f"guard: thyroid/agent query not allowed outside --run (matched {m.group(0)!r})")
        for n in re.findall(r"NCT\d{8}", text):
            if n in self.cands:
                raise RuntimeError(f"guard: {n} is a gap-map candidate trial; its record may not be fetched outside --run")


def http(guard, url, params=None, **kw):
    guard.check(url, params)
    return F.http(F.Guard(real=True), url, params, **kw)   # the gap-map guard is bypassed on purpose: ours is stricter (adds NCT ids)


def parse_studies(content):
    d = json.loads(content)
    return d.get("studies", []), d


# ----------------------------------------------------------------------------------------------
# Schema expectations for the results section (learned from out-of-set unrelated trials)
# ----------------------------------------------------------------------------------------------
def results_schema_report(study):
    """Which structural pieces the extraction relies on are present in one record. Returns dict piece -> bool."""
    rs = study.get("resultsSection") or {}
    pf = rs.get("participantFlowModule") or {}
    bl = rs.get("baselineCharacteristicsModule") or {}
    om = (rs.get("outcomeMeasuresModule") or {}).get("outcomeMeasures") or []
    ae = (rs.get("adverseEventsModule") or {}).get("eventGroups") or []
    meas = bl.get("measures") or []
    cat0 = None
    for m in meas:
        for c in m.get("classes") or []:
            for cat in c.get("categories") or []:
                cat0 = cat
                break
    p = study.get("protocolSection") or {}
    return {
        "hasResults": study.get("hasResults") is True,
        "protocol.designModule.enrollmentInfo.count": isinstance((p.get("designModule") or {}).get("enrollmentInfo", {}).get("count"), int),
        "protocol.armsInterventionsModule.armGroups": bool((p.get("armsInterventionsModule") or {}).get("armGroups")),
        "flow.groups[id,title]": bool(pf.get("groups")) and all("id" in g and "title" in g for g in pf["groups"]),
        "flow.periods[].milestones[].achievements[groupId,numSubjects]": any(
            "groupId" in a and "numSubjects" in a
            for per in pf.get("periods") or [] for ms in per.get("milestones") or [] for a in ms.get("achievements") or []),
        "baseline.groups[id,title]": bool(bl.get("groups")) and all("id" in g and "title" in g for g in bl["groups"]),
        "baseline.denoms[].counts[groupId,value]": any("groupId" in c and "value" in c for d in bl.get("denoms") or [] for c in d.get("counts") or []),
        "baseline.measures[].classes[].categories[].measurements[groupId,value]": bool(cat0) and all("groupId" in x and "value" in x for x in cat0.get("measurements") or []) and bool(cat0.get("measurements")),
        "outcome.outcomeMeasures[].groups[id,title]": bool(om) and any(o.get("groups") for o in om),
        "outcome.outcomeMeasures[].classes[].categories[].measurements": any(
            cat.get("measurements") for o in om for c in o.get("classes") or [] for cat in c.get("categories") or []),
        "adverseEvents.eventGroups[id,title]": bool(ae) and all("id" in g and "title" in g for g in ae),
    }


def pooled_schema_problems(reports):
    """A piece is a problem when it is absent from EVERY probe record (records legitimately differ in which modules they hold)."""
    return [k for k in (reports[0] if reports else {}) if not any(r.get(k) for r in reports)]


# ----------------------------------------------------------------------------------------------
# Population (pre-registration section 3). Pure function; unit-tested.
# ----------------------------------------------------------------------------------------------
def light_summary(study):
    p = study.get("protocolSection") or {}
    st = p.get("statusModule") or {}
    return dict(nct=(p.get("identificationModule") or {}).get("nctId"), status=st.get("overallStatus"),
                verified=st.get("statusVerifiedDate", ""), has_results=study.get("hasResults") is True,
                enrolment=((p.get("designModule") or {}).get("enrollmentInfo") or {}).get("count"),
                enrolment_type=((p.get("designModule") or {}).get("enrollmentInfo") or {}).get("type"))


def in_population(light, matched, include_unmatched=INCLUDE_UNMATCHED):
    """Closed (not open for accrual, not withdrawn), results posted, and matched in the gap-map coding unless include_unmatched."""
    return (light["has_results"] and light["status"] not in OPEN_STATUSES and light["status"] not in EXCLUDED_STATUSES
            and (light["nct"] in matched or include_unmatched))


# ----------------------------------------------------------------------------------------------
# --check
# ----------------------------------------------------------------------------------------------
def do_check():
    cands = candidate_ncts() if os.path.exists(CAND_CSV) else []
    g = Guard(False, cands)
    ok_all, info = True, []

    def rep(name, ok, detail=""):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("PASS " if ok else "FAIL ") + name + (" :: " + detail if detail else ""))

    rep("local inputs present (candidate list, eligibility_final, match_final)", all(os.path.exists(p) for p in (CAND_CSV, ELIG_CSV, MATCH_CSV)),
        f"{len(cands)} candidate NCT ids, {len(matched_ncts()) if cands else 0} matched")
    # guard
    for name, kw in [("thyroid term", dict(params={"query.cond": "anaplastic thyroid"})), ("listed agent", dict(params={"query.intr": "dabrafenib"})),
                     ("candidate NCT id", dict(params={"filter.ids": cands[0] if cands else "NCT00000000"}))]:
        try:
            g.check(CT_BASE + "/studies", **kw)
            rep(f"guard blocks a {name}", False)
        except RuntimeError:
            rep(f"guard blocks a {name}", True)
    try:
        g.check(CT_BASE + "/studies", {"filter.ids": "|".join(PROBE_IDS)})
        rep("guard allows the unrelated probe ids", not (set(PROBE_IDS) & set(cands)))
    except RuntimeError:
        rep("guard allows the unrelated probe ids", False)
    rep("probe ids are not gap-map candidates", not (set(PROBE_IDS) & set(cands)))
    # network
    s, c, _ = http(g, CT_BASE + "/version")
    rep("ClinicalTrials.gov /version", s == 200 and b"dataTimestamp" in c, json.loads(c).get("dataTimestamp", "") if s == 200 else f"HTTP {s}")
    # listing of unrelated completed trials with results: hasResults filter and the chunk size used by the real fetch
    p = {"query.cond": PROBE_LIST_COND, "filter.overallStatus": "COMPLETED", "filter.advanced": "AREA[StudyType]INTERVENTIONAL AND AREA[HasResults]true",
         "pageSize": str(CHUNK_LIGHT), "fields": "NCTId", "format": "json"}
    s, c, _ = http(g, CT_BASE + "/studies", p)
    ids = []
    if s == 200:
        ids = [x["protocolSection"]["identificationModule"]["nctId"] for x in json.loads(c).get("studies", [])]
        ids = [i for i in ids if i not in set(cands)]
    rep(f"AREA[HasResults] filter works (unrelated condition '{PROBE_LIST_COND}')", s == 200 and len(ids) >= 2, f"{len(ids)} ids")
    if len(ids) >= CHUNK_LIGHT:
        s, c, full = http(g, CT_BASE + "/studies", ids_params(ids[:CHUNK_LIGHT], LIGHT_FIELDS))
        got = parse_studies(c)[0] if s == 200 else []
        lights = [light_summary(x) for x in got]
        rep(f"filter.ids with {CHUNK_LIGHT} ids and light fields", s == 200 and len(got) == CHUNK_LIGHT and all(x["has_results"] for x in lights) and all(x["status"] for x in lights),
            f"HTTP {s}; returned {len(got)}; url length {len(full)}")
    else:
        rep(f"filter.ids with {CHUNK_LIGHT} ids (not enough unrelated ids returned to test the chunk size)", False, f"{len(ids)} ids")
    # results structure on the two fixed probes
    s, c, _ = http(g, CT_BASE + "/studies", ids_params(PROBE_IDS, RESULT_FIELDS))
    got = parse_studies(c)[0] if s == 200 else []
    rep("filter.ids with RESULT_FIELDS returns protocol pieces and resultsSection", s == 200 and len(got) == len(PROBE_IDS) and all("resultsSection" in x for x in got), f"HTTP {s}; {len(got)} records")
    reps = [results_schema_report(x) for x in got]
    bad = pooled_schema_problems(reps)
    rep("results structure pieces used by the extraction are present", not bad, "absent from every probe: " + ",".join(bad) if bad else f"{len(reps[0])} pieces checked")
    print("INFO records fetched with a results section in --check: " + ", ".join(PROBE_IDS) + " (psoriasis; none is a gap-map candidate)")
    print(f"INFO raw directory git-excluded: {subprocess.run(['git', '-C', ROOT, 'check-ignore', '-q', 'data/atc_basket_enrolment_raw/x']).returncode == 0}"
          " (required by --run; add 'data/atc_basket_enrolment_raw/' to .git/info/exclude)")
    print("ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED")
    return 0 if ok_all else 1


# ----------------------------------------------------------------------------------------------
# --run
# ----------------------------------------------------------------------------------------------
def fetch_chunks(guard, rec, label, ids, fields, size, pause=0.3):
    got = {}
    for i, ch in enumerate(chunks(ids, size), 1):
        status, content, full = F.http(F.Guard(real=True), CT_BASE + "/studies", ids_params(ch, fields))
        rec.save(f"{label}_c{i:03d}", full, status, content, note=f"{len(ch)} ids")
        if status != 200:
            raise RuntimeError(f"ClinicalTrials.gov HTTP {status} for {label} chunk {i}")
        for s in json.loads(content).get("studies", []):
            got[s["protocolSection"]["identificationModule"]["nctId"]] = s
        time.sleep(pause)
    return got


def do_run(h):
    if not F.prereg_hash_ok(h, PREREG, PREREG_SHA):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_BASKET_ENROLMENT.md and appear in "
                 "notes/PREREG_ATC_BASKET_ENROLMENT.sha256.txt")
    if subprocess.run(["git", "-C", ROOT, "check-ignore", "-q", "data/atc_basket_enrolment_raw/x"]).returncode != 0:
        sys.exit("refusing to run: data/atc_basket_enrolment_raw/ is not git-excluded")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    outdir = os.path.join(RAW_ROOT, stamp)
    rec = F.Recorder(outdir)
    cands, matched = candidate_ncts(), matched_ncts()
    with open(os.path.join(outdir, "RUN_INFO.json"), "w") as f:
        json.dump(dict(snapshot_utc=now_utc(), prereg_sha256=h, script_sha256=F.sha256_file(os.path.abspath(__file__)), n_candidates=len(cands),
                       n_matched=len(matched & set(cands)), include_unmatched=INCLUDE_UNMATCHED, light_fields=LIGHT_FIELDS, result_fields=RESULT_FIELDS), f, indent=2)
    s, c, full = F.http(F.Guard(real=True), CT_BASE + "/version")
    rec.save("ct_version", full, s, c)
    light = fetch_chunks(None, rec, "ct_light", cands, LIGHT_FIELDS, CHUNK_LIGHT)
    summ = {n: light_summary(x) for n, x in light.items()}
    missing = [n for n in cands if n not in summ]
    pop = sorted(n for n, x in summ.items() if in_population(x, matched))
    print(f"candidates {len(cands)}; returned {len(summ)}; not returned {len(missing)}; with results {sum(x['has_results'] for x in summ.values())}; "
          f"population (closed, results posted, matched) {len(pop)}")
    with open(os.path.join(outdir, "POPULATION.json"), "w") as f:
        json.dump(dict(population=pop, not_returned=missing, rule=dict(include_unmatched=INCLUDE_UNMATCHED, excluded_statuses=sorted(EXCLUDED_STATUSES),
                                                                           open_statuses=OPEN_STATUSES)), f, indent=1)
    res = fetch_chunks(None, rec, "ct_results", pop, RESULT_FIELDS, CHUNK_RESULTS)
    lost = [n for n in pop if n not in res or "resultsSection" not in res[n]]
    print(f"results sections fetched {len(res)} of {len(pop)}; missing a resultsSection: {len(lost)}")
    print("RAW DATA SAVED:", outdir)
    return 0


# ----------------------------------------------------------------------------------------------
# --selftest (synthetic fixtures; no network)
# ----------------------------------------------------------------------------------------------
def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    G = Guard(False, ["NCT09999991"])
    for name, kw in [("thyroid", {"params": {"query.cond": "Thyroid Cancer"}}), ("ATC", {"params": {"query.term": "ATC"}}), ("agent", {"params": {"query.intr": "larotrectinib"}}),
                     ("candidate id in params", {"params": {"filter.ids": "NCT00156247|NCT09999991"}}), ("candidate id in url", {"url": CT_BASE + "/studies/NCT09999991"})]:
        try:
            G.check(kw.get("url", CT_BASE + "/studies"), kw.get("params"))
            ok(f"guard blocks {name}", False)
        except RuntimeError:
            ok(f"guard blocks {name}", True)
    try:
        G.check(CT_BASE + "/studies", {"filter.ids": "NCT00156247|NCT01707043", "fields": RESULT_FIELDS, "query.cond": "psoriasis"})
        ok("guard allows unrelated ids, the real field list and psoriasis", True)
    except RuntimeError:
        ok("guard allows unrelated ids, the real field list and psoriasis", False)
    G.real = True
    G.check(CT_BASE + "/studies", {"filter.ids": "NCT09999991"})
    ok("guard off in real mode", True)
    ok("chunks", chunks(list(range(7)), 3) == [[0, 1, 2], [3, 4, 5], [6]])
    p = ids_params(["NCT1", "NCT2"], LIGHT_FIELDS)
    ok("ids_params", p["filter.ids"] == "NCT1|NCT2" and p["pageSize"] == "2" and p["fields"] == LIGHT_FIELDS)
    ok("result fields include the results section and arm groups", "ResultsSection" in RESULT_FIELDS and "ArmsInterventionsModule" in RESULT_FIELDS)
    # population
    mk = lambda n, st, hr: {"protocolSection": {"identificationModule": {"nctId": n}, "statusModule": {"overallStatus": st, "statusVerifiedDate": "2026-01"},
                                                "designModule": {"enrollmentInfo": {"count": 40, "type": "ACTUAL"}}}, "hasResults": hr}
    L = {n: light_summary(mk(n, st, hr)) for n, st, hr in [("NCT1", "COMPLETED", True), ("NCT2", "COMPLETED", False), ("NCT3", "RECRUITING", True),
                                                              ("NCT4", "TERMINATED", True), ("NCT5", "ACTIVE_NOT_RECRUITING", True), ("NCT6", "WITHDRAWN", True)]}
    matched = {"NCT1", "NCT2", "NCT3", "NCT4", "NCT6"}
    pop = sorted(n for n, x in L.items() if in_population(x, matched))
    ok("population = closed + results + matched + not withdrawn", pop == ["NCT1", "NCT4"])
    ok("include_unmatched widens the population", sorted(n for n, x in L.items() if in_population(x, matched, True)) == ["NCT1", "NCT4", "NCT5"])
    ok("light summary reads enrolment", L["NCT1"]["enrolment"] == 40 and L["NCT1"]["enrolment_type"] == "ACTUAL")
    # schema report
    good = {"hasResults": True, "protocolSection": {"designModule": {"enrollmentInfo": {"count": 3}}, "armsInterventionsModule": {"armGroups": [{"label": "a"}]}},
            "resultsSection": {"participantFlowModule": {"groups": [{"id": "FG000", "title": "A"}], "periods": [{"milestones": [{"type": "STARTED", "achievements": [{"groupId": "FG000", "numSubjects": "3"}]}]}]},
                               "baselineCharacteristicsModule": {"groups": [{"id": "BG000", "title": "A"}], "denoms": [{"counts": [{"groupId": "BG000", "value": "3"}]}],
                                                                 "measures": [{"title": "x", "classes": [{"categories": [{"title": "t", "measurements": [{"groupId": "BG000", "value": "3"}]}]}]}]},
                               "outcomeMeasuresModule": {"outcomeMeasures": [{"groups": [{"id": "OG000", "title": "A"}], "classes": [{"categories": [{"measurements": [{"groupId": "OG000", "value": "1"}]}]}]}]},
                               "adverseEventsModule": {"eventGroups": [{"id": "EG000", "title": "A"}]}}}
    r = results_schema_report(good)
    ok("schema report: complete record has every piece", all(r.values()))
    thin = {"hasResults": True, "protocolSection": {}, "resultsSection": {"participantFlowModule": {}}}
    ok("schema pooled problems: a piece absent from every record is reported, one present in any is not",
       pooled_schema_problems([results_schema_report(thin)]) != [] and pooled_schema_problems([results_schema_report(thin), r]) == [])
    # hash gate (reused gap-map implementation, tested against a temporary file)
    pm, ps = os.path.join(outdir, "p.md"), os.path.join(outdir, "p.sha256.txt")
    open(pm, "w").write("draft")
    hh = F.sha256_file(pm)
    ok("hash gate refuses when sha file is absent", not F.prereg_hash_ok(hh, pm, ps))
    open(ps, "w").write(hh + "\n")
    ok("hash gate accepts a matching hash and refuses a wrong one", F.prereg_hash_ok(hh, pm, ps) and not F.prereg_hash_ok("0" * 64, pm, ps))
    open(pm, "w").write("edited")
    ok("hash gate refuses after the file is edited", not F.prereg_hash_ok(hh, pm, ps))
    ok("paths point at the new pre-registration, not the gap-map one", PREREG.endswith("PREREG_ATC_BASKET_ENROLMENT.md") and "atc_basket_enrolment_raw" in RAW_ROOT)
    # real-input sanity (local files only, no results information)
    if os.path.exists(CAND_CSV):
        c = candidate_ncts()
        ok("candidate list loads and has no duplicates", len(c) == len(set(c)) and len(c) > 1000 and all(re.fullmatch(r"NCT\d{8}", x) for x in c))
        ok("fixed probe ids are not candidates", not (set(PROBE_IDS) & set(c)))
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
        sys.exit(selftest(a.selftest or tempfile.mkdtemp(prefix="atcbasket_fetch_selftest_")))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256))


if __name__ == "__main__":
    main()
