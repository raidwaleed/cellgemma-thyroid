#!/usr/bin/env python3
"""EXPLORATORY ATC gap map: SPEC and data fetching, implementing notes/PREREG_ATC_GAP_MAP.md.

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use.
Registry text is not evidence that a thyroid patient was ever enrolled.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only; no network; writes only into DIR (default: temp dir)
  --check                     network + local metadata checks: sources reachable, response schemas as expected, no real
                              subtype query (a guard refuses any URL that contains a thyroid term or a listed agent name)
  --run --prereg-sha256 HEX   the real fetch. Refuses unless HEX equals the sha256 of notes/PREREG_ATC_GAP_MAP.md AND the
                              content of notes/PREREG_ATC_GAP_MAP.sha256.txt. Saves every raw response (with UTC timestamp
                              and sha256) under data/atc_gap_map_raw/<UTC stamp>/ (git-excluded).

Run with:  python3 -I scripts/EXPLORATORY_atc_gap_map_fetch.py --check
The SPEC below (subtypes, agent lists, biomarker regexes, approval candidates) is the frozen specification; the build script
imports it. Any edit after the freeze voids the freeze.
"""
import argparse
import datetime
import hashlib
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
RAW_ROOT = os.path.join(ROOT, "data", "atc_gap_map_raw")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_GAP_MAP.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_GAP_MAP.sha256.txt")
COHORT_DIR = os.path.join(ROOT, "data", "cbioportal_atc_cohorts")

CT_BASE = "https://clinicaltrials.gov/api/v2"
CELLO_BASE = "https://api.cellosaurus.org"
FDA_BASE = "https://api.fda.gov/drug/label.json"
CBIO_BASE = "https://www.cbioportal.org/api"
CIVIC_URL = "https://civicdb.org/api/graphql"
ONCOKB_INFO = "https://www.oncokb.org/api/v1/info"
PDCM_URL = "https://www.cancermodels.org/api/model_metadata"
MSK_STUDY = "thyroid_mskcc_2016"

# Registry statuses. OPEN = can enrol now. ACTIVE_NOT_RECRUITING is ongoing but closed to accrual: NOT open.
OPEN_STATUSES = ["RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION"]
PHASES_OK = {"PHASE1", "PHASE2", "PHASE3", "PHASE4"}      # EARLY_PHASE1 and NA are excluded locally
CT_ANCHOR_COND = '"anaplastic thyroid" OR "thyroid cancer" OR "thyroid carcinoma"'
CT_FILTER_ADV = "AREA[StudyType]INTERVENTIONAL"
STALE_MONTHS = 24

# ----------------------------------------------------------------------------------------------
# SPEC. One entry per subtype, fixed by rule (pre-registration section 2). Agents are written down BEFORE any trial query.
# agents: (name used as query.intr, mechanism). bio: recall-filter regex over the whole registry record (coders decide the
# match). approved: (generic name for the label query, role). Multi-target kinase inhibitors (cabozantinib, lenvatinib,
# vandetanib, sorafenib) and downstream mTOR inhibitors are NOT genotype-selected agents and are deliberately not listed.
# ----------------------------------------------------------------------------------------------
SUBTYPES = [
    dict(id="S01_BRAF_V600E", name="BRAF V600E", patient="BRAF_V600E", depmap="BRAF_V600E", cello="BRAF_V600E",
         agents=[("dabrafenib", "BRAF inhibitor"), ("vemurafenib", "BRAF inhibitor"), ("encorafenib", "BRAF inhibitor"),
                 ("plixorafenib", "BRAF inhibitor (paradox breaker)"), ("trametinib", "MEK inhibitor partner"),
                 ("binimetinib", "MEK inhibitor partner"), ("cobimetinib", "MEK inhibitor partner")],
         bio=r"V600|BRAF[ -]?mut|BRAF[ -]?positive",
         approved=["dabrafenib", "trametinib", "encorafenib", "vemurafenib", "binimetinib", "cobimetinib"]),
    dict(id="S02_RAS_HOTSPOT", name="RAS hotspot (K/N/HRAS codon 12, 13, 61)", patient="RAS_HOTSPOT", depmap="RAS_HOT", cello="RAS_HOTSPOT",
         agents=[("sotorasib", "KRAS G12C inhibitor"), ("adagrasib", "KRAS G12C inhibitor"), ("divarasib", "KRAS G12C inhibitor"),
                 ("olomorasib", "KRAS G12C inhibitor"), ("glecirasib", "KRAS G12C inhibitor"), ("fulzerasib", "KRAS G12C inhibitor"),
                 ("garsorasib", "KRAS G12C inhibitor"), ("elironrasib", "RAS(ON) G12C inhibitor"), ("RMC-6291", "RAS(ON) G12C inhibitor"),
                 ("zoldonrasib", "RAS(ON) G12D inhibitor"), ("RMC-9805", "RAS(ON) G12D inhibitor"),
                 ("daraxonrasib", "pan-RAS(ON) inhibitor"), ("RMC-6236", "pan-RAS(ON) inhibitor"),
                 ("avutometinib", "RAF/MEK clamp"), ("tunlametinib", "MEK inhibitor"), ("binimetinib", "MEK inhibitor"),
                 ("trametinib", "MEK inhibitor")],
         bio=r"\b[KNH]?RAS\b|KRAS|NRAS|HRAS|RAS[ -]?mut|G12|Q61",
         approved=["sotorasib", "adagrasib", "avutometinib", "binimetinib", "trametinib"]),
    dict(id="S03_TP53_ALTERED", name="TP53 altered", patient="TP53_ANY_NONSYN", depmap="TP53", cello="TP53",
         agents=[("rezatapopt", "p53 Y220C reactivator"), ("PC14586", "p53 Y220C reactivator"), ("eprenetapopt", "mutant p53 refolding"),
                 ("APR-246", "mutant p53 refolding"), ("azenosertib", "WEE1 inhibitor"), ("adavosertib", "WEE1 inhibitor")],
         bio=r"TP53|\bp53\b", approved=[]),
    dict(id="S04_TERT_PROMOTER", name="TERT promoter mutation", patient="TERT_PROMOTER", depmap="TERT_PROM", cello="TERT_PROMOTER",
         agents=[("imetelstat", "telomerase inhibitor"), ("UV1", "TERT peptide vaccine"), ("tertomotide", "TERT peptide vaccine"),
                 ("GV1001", "TERT peptide vaccine"), ("Vx-001", "TERT peptide vaccine"), ("INO-1400", "TERT DNA vaccine"),
                 ("GX301", "TERT peptide vaccine")],
         bio=r"TERT|telomerase", approved=["imetelstat"]),
    dict(id="S05_EIF1AX", name="EIF1AX mutation", patient="EIF1AX_MUT", depmap="EIF1AX", cello="EIF1AX",
         agents=[], bio=r"EIF1AX", approved=[]),
    dict(id="S06_MTAP_DELETION", name="MTAP homozygous deletion", patient="MTAP_HOMDEL", depmap="MTAP_DEL", cello="MTAP_DEL",
         agents=[("vopimetostat", "MTA-cooperative PRMT5 inhibitor"), ("TNG462", "MTA-cooperative PRMT5 inhibitor"),
                 ("AMG 193", "MTA-cooperative PRMT5 inhibitor"), ("BMS-986504", "MTA-cooperative PRMT5 inhibitor"),
                 ("MRTX1719", "MTA-cooperative PRMT5 inhibitor"), ("AZD3470", "MTA-cooperative PRMT5 inhibitor"),
                 ("IDE892", "MTA-cooperative PRMT5 inhibitor"), ("onametostat", "PRMT5 inhibitor"),
                 ("JNJ-64619178", "PRMT5 inhibitor"), ("GSK3326595", "PRMT5 inhibitor"), ("PF-06939999", "PRMT5 inhibitor"),
                 ("IDE397", "MAT2A inhibitor"), ("AG-270", "MAT2A inhibitor")],
         bio=r"MTAP|methylthioadenosine", approved=[]),
    dict(id="S07_CDKN2A_DELETION", name="CDKN2A homozygous deletion", patient="CDKN2A_HOMDEL", depmap="CDKN2A_DEL", cello="CDKN2A_DEL",
         agents=[("palbociclib", "CDK4/6 inhibitor"), ("ribociclib", "CDK4/6 inhibitor"), ("abemaciclib", "CDK4/6 inhibitor"),
                 ("dalpiciclib", "CDK4/6 inhibitor"), ("lerociclib", "CDK4/6 inhibitor"), ("atirmociclib", "CDK4-selective inhibitor")],
         bio=r"CDKN2A|\bp16\b|CDK4/6[^.\n]{0,40}(alteration|pathway)|cell[ -]cycle[^.\n]{0,30}alteration",
         approved=["palbociclib", "ribociclib", "abemaciclib"]),
    dict(id="S08_PI3K_AXIS", name="PI3K axis (PIK3CA hotspot or PTEN loss)", patient="PI3K_AXIS", depmap="PI3K_AXIS", cello="PI3K_AXIS",
         agents=[("alpelisib", "PI3K-alpha inhibitor"), ("inavolisib", "PI3K-alpha inhibitor"), ("RLY-2608", "mutant-selective PI3K-alpha inhibitor"),
                 ("STX-478", "mutant-selective PI3K-alpha inhibitor"), ("LY4064809", "mutant-selective PI3K-alpha inhibitor"),
                 ("gedatolisib", "PI3K/mTOR inhibitor"), ("copanlisib", "pan-PI3K inhibitor"), ("buparlisib", "pan-PI3K inhibitor"),
                 ("capivasertib", "AKT inhibitor"), ("ipatasertib", "AKT inhibitor")],
         bio=r"PIK3CA|PTEN|AKT1|PI3K|phosphatidylinositol", approved=["alpelisib", "inavolisib", "capivasertib"]),
    dict(id="S09_SWISNF_LOSS", name="SWI/SNF loss", patient="SWISNF_LOSS", depmap="SWISNF_LOSS", cello="SWISNF_LOSS",
         agents=[("tazemetostat", "EZH2 inhibitor"), ("tulmimetostat", "EZH2 inhibitor"), ("valemetostat", "EZH2/EZH1 inhibitor"),
                 ("ceralasertib", "ATR inhibitor"), ("camonsertib", "ATR inhibitor"), ("tuvusertib", "ATR inhibitor"),
                 ("PRT3789", "SMARCA2 degrader"), ("FHD-286", "BRG1/BRM ATPase inhibitor"), ("FHD-909", "SMARCA2 inhibitor")],
         bio=r"SMARCB1|INI1|SMARCA4|BRG1|ARID1[AB]|ARID2|PBRM1|SWI/SNF|BAF complex", approved=["tazemetostat"]),
    dict(id="S10_NF2_LOSS", name="NF2 loss", patient="NF2_LOSS", depmap="NF2_LOSS", cello="NF2_LOSS",
         agents=[("VT3989", "TEAD palmitoylation inhibitor"), ("VT-3989", "TEAD palmitoylation inhibitor"), ("IK-930", "TEAD inhibitor"),
                 ("IAG933", "YAP-TEAD interaction inhibitor"), ("ISM6331", "pan-TEAD inhibitor"), ("BPI-460372", "TEAD inhibitor"),
                 ("TEAD inhibitor", "TEAD inhibitor (generic term)"), ("defactinib", "FAK inhibitor")],
         bio=r"\bNF2\b|merlin|LATS[12]|\bYAP|\bTAZ\b|Hippo", approved=[]),
    dict(id="S11_MMR_TMB_HIGH", name="MMR deficiency / MSI-high / TMB-high", patient="MMR_OR_TMBH", depmap="MMR_OR_TMBH", cello="MMR_OR_TMBH",
         agents=[("pembrolizumab", "PD-1 inhibitor"), ("dostarlimab", "PD-1 inhibitor"), ("nivolumab", "PD-1 inhibitor"),
                 ("cemiplimab", "PD-1 inhibitor"), ("retifanlimab", "PD-1 inhibitor"), ("tislelizumab", "PD-1 inhibitor"),
                 ("toripalimab", "PD-1 inhibitor"), ("sintilimab", "PD-1 inhibitor"), ("camrelizumab", "PD-1 inhibitor"),
                 ("penpulimab", "PD-1 inhibitor"), ("serplulimab", "PD-1 inhibitor"), ("zimberelimab", "PD-1 inhibitor"),
                 ("atezolizumab", "PD-L1 inhibitor"), ("durvalumab", "PD-L1 inhibitor"), ("avelumab", "PD-L1 inhibitor"),
                 ("cadonilimab", "PD-1/CTLA-4 bispecific"), ("ipilimumab", "CTLA-4 inhibitor")],
         bio=r"MSI-?H|microsatellite[ -]instab|dMMR|mismatch[ -]repair|MMR[ -]defici|\bTMB\b|mutational burden|hypermutat",
         approved=["pembrolizumab", "dostarlimab", "nivolumab", "retifanlimab"]),
    dict(id="S12_NTRK_FUSION", name="NTRK1/2/3 fusion", patient="NTRK_FUSION", depmap=None, cello="NTRK_FUSION",
         agents=[("larotrectinib", "TRK inhibitor"), ("entrectinib", "TRK/ROS1/ALK inhibitor"), ("repotrectinib", "TRK/ROS1/ALK inhibitor"),
                 ("selitrectinib", "next-generation TRK inhibitor"), ("zurletrectinib", "next-generation TRK inhibitor"),
                 ("taletrectinib", "ROS1/TRK inhibitor")],
         bio=r"NTRK|\bTRK\b|TRK[ABC]", approved=["larotrectinib", "entrectinib", "repotrectinib"]),
    dict(id="S13_RET_FUSION", name="RET fusion", patient="RET_FUSION", depmap=None, cello="RET_FUSION",
         agents=[("selpercatinib", "selective RET inhibitor"), ("pralsetinib", "selective RET inhibitor"),
                 ("vepafestinib", "selective RET inhibitor"), ("zeteletinib", "selective RET inhibitor")],
         bio=r"\bRET\b", approved=["selpercatinib", "pralsetinib"]),
    dict(id="S14_ALK_FUSION", name="ALK fusion", patient="ALK_FUSION", depmap=None, cello="ALK_FUSION",
         agents=[("crizotinib", "ALK inhibitor"), ("alectinib", "ALK inhibitor"), ("brigatinib", "ALK inhibitor"),
                 ("lorlatinib", "ALK inhibitor"), ("ceritinib", "ALK inhibitor"), ("ensartinib", "ALK inhibitor"),
                 ("iruplinalkib", "ALK inhibitor"), ("envonalkib", "ALK inhibitor"), ("neladalkib", "ALK inhibitor"),
                 ("NVL-655", "ALK inhibitor")],
         bio=r"\bALK\b|EML4", approved=["crizotinib", "alectinib", "brigatinib", "lorlatinib", "ceritinib"]),
]
SUBTYPE_BY_ID = {s["id"]: s for s in SUBTYPES}
CONTROLS = dict(
    positive_approved_thyroid=["S01_BRAF_V600E"],            # label names ATC with BRAF V600E: must be treatable-now
    positive_tumour_agnostic=["S12_NTRK_FUSION", "S13_RET_FUSION"],
    approved_elsewhere_only=["S14_ALK_FUSION"],              # must NOT be treatable-now (labels name other tumours only)
    negative=["S05_EIF1AX", "S04_TERT_PROMOTER"],            # no genotype-selected trial expected; EIF1AX has an empty agent list
)
ALL_AGENTS = sorted({a for s in SUBTYPES for a, _ in s["agents"]} | {a for s in SUBTYPES for a in s["approved"]})
BANNED = re.compile("thyroid|anaplastic|\\bATC\\b|" + "|".join(re.escape(a) for a in ALL_AGENTS), re.I)


def now_utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def spec_sha256():
    """Hash of the specification (subtypes, agents, regexes, constants) so the build script can record which SPEC was used."""
    blob = json.dumps(dict(subtypes=SUBTYPES, controls=CONTROLS, open=OPEN_STATUSES, phases=sorted(PHASES_OK),
                           anchor=CT_ANCHOR_COND, adv=CT_FILTER_ADV, stale=STALE_MONTHS), sort_keys=True).encode()
    return sha256_bytes(blob)


class Guard:
    """Blocks any request containing a thyroid term or a listed agent name unless real=True (only set by a verified --run)."""
    def __init__(self, real=False):
        self.real = real

    def check(self, url, params=None, body=None):
        if self.real:
            return
        text = urllib.parse.unquote_plus(url + " " + json.dumps(params or {}) + " " + json.dumps(body or {}))
        m = BANNED.search(text)
        if m:
            raise RuntimeError(f"guard: a real subtype/thyroid query is not allowed outside --run (matched {m.group(0)!r})")


def http(guard, url, params=None, body=None, accept="application/json", timeout=180, allow=False):
    """curl wrapper. Returns (status:int, content:bytes, final_url)."""
    if not allow:
        guard.check(url, params, body)      # allow=True only for cBioPortal study-id metadata calls (the study ids contain 'thyroid')
    full = url + (("?" + urllib.parse.urlencode(params, quote_via=urllib.parse.quote)) if params else "")
    out = tempfile.NamedTemporaryFile(delete=False)
    out.close()
    cmd = ["curl", "-s", "-L", "-m", str(timeout), "-H", "Accept: " + accept, "-o", out.name, "-w", "%{http_code}"]
    if body is not None:
        cmd += ["-X", "POST", "-H", "Content-Type: application/json", "-d", json.dumps(body)]
    r = subprocess.run(cmd + [full], capture_output=True, text=True)
    try:
        content = open(out.name, "rb").read()
    finally:
        os.unlink(out.name)
    try:
        status = int(r.stdout.strip())
    except ValueError:
        status = 0
    return status, content, full


class Recorder:
    """Saves each raw response with UTC timestamp and sha256; appends to manifest.jsonl."""
    def __init__(self, outdir):
        self.dir = outdir
        os.makedirs(outdir, exist_ok=True)
        self.manifest = os.path.join(outdir, "manifest.jsonl")
        self.n = 0

    def save(self, label, url, status, content, note=None):
        self.n += 1
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", label)[:120]
        fn = f"{self.n:04d}_{safe}"
        with open(os.path.join(self.dir, fn), "wb") as f:
            f.write(content)
        rec = dict(file=fn, label=label, url=url, utc=now_utc(), http=status, bytes=len(content), sha256=sha256_bytes(content))
        if note:
            rec["note"] = note
        with open(self.manifest, "a") as f:
            f.write(json.dumps(rec) + "\n")
        return fn


# ----------------------------------------------------------------------------------------------
# ClinicalTrials.gov v2 helpers
# ----------------------------------------------------------------------------------------------
def ct_params(intr=None, cond=None, statuses=None, page_token=None, page_size=1000):
    p = {"filter.advanced": CT_FILTER_ADV, "countTotal": "true", "pageSize": str(page_size), "format": "json"}
    if intr:
        p["query.intr"] = intr
    if cond:
        p["query.cond"] = cond
    if statuses:
        p["filter.overallStatus"] = "|".join(statuses)
    if page_token:
        p["pageToken"] = page_token
    return p


def ct_fetch_all(guard, rec, label, intr=None, cond=None, statuses=None, pause=0.3, max_pages=50):
    token, pages, total = None, 0, None
    while True:
        params = ct_params(intr, cond, statuses, token)
        status, content, full = http(guard, CT_BASE + "/studies", params)
        rec.save(f"{label}_p{pages + 1}", full, status, content)
        if status != 200:
            raise RuntimeError(f"ClinicalTrials.gov HTTP {status} for {label}")
        d = json.loads(content)
        total = d.get("totalCount", total)
        pages += 1
        token = d.get("nextPageToken")
        if not token or pages >= max_pages:
            break
        time.sleep(pause)
    return pages, total


def ct_schema_problems(study):
    need = [("protocolSection", "identificationModule", "nctId"), ("protocolSection", "statusModule", "overallStatus"),
            ("protocolSection", "statusModule", "statusVerifiedDate"), ("protocolSection", "conditionsModule", "conditions"),
            ("protocolSection", "eligibilityModule", "eligibilityCriteria"), ("protocolSection", "designModule", "phases"),
            ("protocolSection", "armsInterventionsModule", "interventions"), ("protocolSection", "designModule", "studyType")]
    bad = []
    for path in need:
        d = study
        for k in path:
            if not isinstance(d, dict) or k not in d:
                bad.append(".".join(path))
                break
            d = d[k]
    return bad


# ----------------------------------------------------------------------------------------------
# Cellosaurus TSV helpers
# ----------------------------------------------------------------------------------------------
CELLO_FIELDS = "id,ac,sy,ca,sx,ag,di,derived-from-site,sv,str,cc,dr,ox,oi,hi,misspelling"
CELLO_THYROID_Q = "ox:9606 AND (derived-from-site:thyroid OR di:thyroid)"


def parse_cello_tsv(text):
    """Returns (numFound or None, header list, list of dict rows). Comment lines start with '##'."""
    n, header, rows = None, None, []
    for line in text.splitlines():
        if line.startswith("##"):
            m = re.search(r"numFound:\s*(\d+)", line)
            if m:
                n = int(m.group(1))
            continue
        if not line.strip():
            continue
        parts = line.split("\t")
        if header is None:
            header = parts
            continue
        parts += [""] * (len(header) - len(parts))
        rows.append(dict(zip(header, parts)))
    return n, header, rows


def cello_fetch_all(guard, rec, label, q, rows=500, pause=0.3, max_pages=200):
    start, got, total = 0, 0, None
    while True:
        params = {"q": q, "rows": str(rows), "start": str(start), "fields": CELLO_FIELDS, "format": "tsv"}
        status, content, full = http(guard, CELLO_BASE + "/search/cell-line", params, accept="text/tab-separated-values")
        rec.save(f"{label}_start{start}", full, status, content)
        if status != 200:
            raise RuntimeError(f"Cellosaurus HTTP {status}")
        n, header, rr = parse_cello_tsv(content.decode("utf-8", "replace"))
        total = n if n is not None else total
        got += len(rr)
        start += rows
        if len(rr) < rows or got >= (total or 0) or start // rows >= max_pages:
            break
        time.sleep(pause)
    return got, total


# ----------------------------------------------------------------------------------------------
# --check
# ----------------------------------------------------------------------------------------------
def do_check():
    g = Guard(real=False)
    results, ok_all = [], True

    def rep(name, ok, detail=""):
        nonlocal ok_all
        ok_all &= bool(ok)
        results.append((name, bool(ok), detail))
        print(("PASS " if ok else "FAIL ") + name + (" :: " + detail if detail else ""))

    # guard itself
    try:
        g.check(CT_BASE + "/studies", {"query.intr": "dabrafenib", "query.cond": "anaplastic thyroid"})
        rep("guard blocks thyroid/agent queries", False)
    except RuntimeError:
        rep("guard blocks thyroid/agent queries", True)

    # ClinicalTrials.gov: unrelated condition and an agent that is in no subtype list
    s, c, _ = http(g, CT_BASE + "/version")
    rep("ClinicalTrials.gov /version", s == 200 and b"dataTimestamp" in c,
        json.loads(c).get("dataTimestamp", "") if s == 200 else f"HTTP {s}")
    s, c, full = http(g, CT_BASE + "/studies", ct_params(intr="imatinib", cond="leukemia", statuses=OPEN_STATUSES, page_size=2))
    if s == 200:
        d = json.loads(c)
        bad = ct_schema_problems(d["studies"][0]) if d.get("studies") else ["no studies returned"]
        rep("ClinicalTrials.gov studies schema (query.intr, filter.advanced, filter.overallStatus, countTotal, nextPageToken)",
            not bad and "totalCount" in d, "missing: " + ",".join(bad) if bad else f"totalCount={d.get('totalCount')}; nextPageToken={'yes' if d.get('nextPageToken') else 'no'}")
    else:
        rep("ClinicalTrials.gov studies", False, f"HTTP {s}")

    # Cellosaurus
    s, c, _ = http(g, CELLO_BASE + "/release-info")
    rel = ""
    if s == 200:
        try:
            h = json.loads(c)["Cellosaurus"]["header"]["release"]
            rel = f"version {h.get('version')} updated {h.get('updated')}"
        except Exception:
            s = 0
    rep("Cellosaurus release-info", s == 200, rel or f"HTTP {s}")
    s, c, _ = http(g, CELLO_BASE + "/search/cell-line", {"q": "ox:9606 AND derived-from-site:skin AND di:melanoma", "rows": "3", "fields": CELLO_FIELDS, "format": "tsv"},
                   accept="text/tab-separated-values")
    n, header, rows = parse_cello_tsv(c.decode("utf-8", "replace")) if s == 200 else (None, None, [])
    want = CELLO_FIELDS.split(",")
    rep("Cellosaurus TSV search: fields and numFound", s == 200 and header == want and n is not None and len(rows) > 0,
        f"header ok={header == want}; numFound={n}")
    s, c, _ = http(g, CELLO_BASE + "/search/cell-line", {"q": "ac:CVCL_0372", "fields": "id,ac,cc", "format": "tsv"}, accept="text/tab-separated-values")
    n, header, rows = parse_cello_tsv(c.decode("utf-8", "replace")) if s == 200 else (None, None, [])
    flagged = bool(rows) and "Problematic cell line" in rows[0].get("cc", "")
    rep("Cellosaurus problematic-line flag detectable (known HeLa derivative CVCL_0372 must be flagged)", flagged,
        (rows[0].get("cc", "")[:80] if rows else f"HTTP {s}"))

    # openFDA (agent that is in no list)
    s, c, _ = http(g, FDA_BASE, {"search": 'openfda.generic_name:"imatinib"', "limit": "1"})
    if s == 200:
        r0 = json.loads(c)["results"][0]
        miss = [k for k in ("indications_and_usage", "effective_time", "set_id", "openfda") if k not in r0]
        rep("openFDA drug label schema", not miss, "missing: " + ",".join(miss) if miss else f"effective_time={r0['effective_time']}")
    else:
        rep("openFDA drug label", False, f"HTTP {s}")

    # cBioPortal (already used by the patient layer): structural-variant profile of the MSK cohort, schema via an empty fetch
    s, c, _ = http(g, f"{CBIO_BASE}/molecular-profiles/{MSK_STUDY}_structural_variants", allow=True)
    rep("cBioPortal MSK structural-variant profile exists", s == 200 and b"STRUCTURAL_VARIANT" in c, f"HTTP {s}")
    s, c, _ = http(g, CBIO_BASE + "/structural-variant/fetch",
                   body={"sampleMolecularIdentifiers": [{"sampleId": "NO_SUCH_SAMPLE", "molecularProfileId": f"{MSK_STUDY}_structural_variants"}]}, allow=True)
    rep("cBioPortal structural-variant/fetch endpoint answers", s == 200 and c.strip().startswith(b"["), f"HTTP {s}")
    s, c, _ = http(g, f"{CBIO_BASE}/molecular-profiles/thyroid_gatci_2024_structural_variants", allow=True)
    rep("GATCI has no structural-variant profile (fusions not assessable there)", s != 200, f"HTTP {s}")

    # supplementary / optional sources
    s, c, _ = http(g, CIVIC_URL, body={"query": '{ gene(entrezSymbol:"BRAF"){ id name } }'})
    rep("CIViC public GraphQL reachable (cross-check only; not used for classification)", s == 200 and b'"gene"' in c, f"HTTP {s}")
    s, c, _ = http(g, ONCOKB_INFO)
    rep("OncoKB /info reachable (biomarker-drug lists need a token: NOT used)", s == 200, f"HTTP {s}")
    s, c, _ = http(g, PDCM_URL, {"limit": "1"})
    pdcm_ok = s == 200 and c.strip()[:1] in (b"[", b"{")
    print(("INFO " if True else "") + f"PDX/organoid catalogue (CancerModels.Org API) {'reachable' if pdcm_ok else 'NOT reachable'} (HTTP {s}); "
          "the frozen model layer is cell lines only either way")

    # local files
    for rel_, cols in [("data/depmap_24q4_Model/Model.csv", ["ModelID", "PatientID", "CellLineName", "StrippedCellLineName", "OncotreeLineage", "OncotreeCode", "RRID", "COSMICID"]),
                       ("data/depmap_24q4_OmicsSomaticMutations/OmicsSomaticMutations.csv", ["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "VepImpact", "Hotspot", "LikelyLoF", "Pos"]),
                       ("results/EXPLORATORY_atc_genotype_dependencies/design_inputs/patient_level_calls.csv", ["study", "group", "patient", "BRAF_V600E", "RAS_HOTSPOT", "TP53_ANY_NONSYN", "MTAP_HOMDEL", "EIF1AX_MUT"])]:
        p = os.path.join(ROOT, rel_)
        if not os.path.exists(p):
            rep("local file " + rel_, False, "missing")
            continue
        with open(p) as f:
            hdr = f.readline().rstrip("\n").split(",")
        miss = [c for c in cols if c not in hdr]
        rep("local file " + rel_, not miss, "missing columns: " + ",".join(miss) if miss else "")
    p = os.path.join(ROOT, "data/depmap_24q4_OmicsCNGene/OmicsCNGene.csv")
    rep("local file data/depmap_24q4_OmicsCNGene/OmicsCNGene.csv", os.path.exists(p))
    for st in (MSK_STUDY, "thyroid_gatci_2024"):
        for part in ("clin_sample", "mut", "cna", "genepanel"):
            q = os.path.join(COHORT_DIR, f"{st}_{part}.json")
            if not os.path.exists(q):
                rep("cBioPortal cache " + os.path.basename(q), False, "missing (run the cohort script --fetch)")
    rep("panel file present", os.path.exists(os.path.join(COHORT_DIR, "panel_IMPACT341.json")))

    # repository hygiene
    r = subprocess.run(["git", "-C", ROOT, "check-ignore", "-q", "data/atc_gap_map_raw/x"])
    rep("raw directory is git-excluded", r.returncode == 0, "add 'data/atc_gap_map_raw/' to .git/info/exclude" if r.returncode else "")
    rep("preregistration file present", os.path.exists(PREREG), PREREG)
    print(f"SPEC sha256: {spec_sha256()}")
    print(f"SPEC: {len(SUBTYPES)} subtypes, {sum(len(s['agents']) for s in SUBTYPES)} agent entries; no real subtype query was issued")
    print("ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED")
    return 0 if ok_all else 1


# ----------------------------------------------------------------------------------------------
# --run
# ----------------------------------------------------------------------------------------------
def prereg_hash_ok(h, prereg=PREREG, shafile=PREREG_SHA):
    if not os.path.exists(prereg) or not os.path.exists(shafile):
        return False
    return bool(h) and sha256_file(prereg) == h and h in open(shafile).read().split()


def msk_atc_samples():
    clin = json.load(open(os.path.join(COHORT_DIR, f"{MSK_STUDY}_clin_sample.json")))
    by = {}
    for x in clin:
        by.setdefault(x["sampleId"], {})[x["clinicalAttributeId"]] = x["value"]
    return sorted(s for s, v in by.items() if v.get("ONCOTREE_CODE") == "THAP")


def do_run(h):
    if not prereg_hash_ok(h):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_GAP_MAP.md and appear in "
                 "notes/PREREG_ATC_GAP_MAP.sha256.txt")
    if subprocess.run(["git", "-C", ROOT, "check-ignore", "-q", "data/atc_gap_map_raw/x"]).returncode != 0:
        sys.exit("refusing to run: data/atc_gap_map_raw/ is not git-excluded")
    g = Guard(real=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    outdir = os.path.join(RAW_ROOT, stamp)
    rec = Recorder(outdir)
    with open(os.path.join(outdir, "RUN_INFO.json"), "w") as f:
        json.dump(dict(snapshot_utc=now_utc(), prereg_sha256=h, spec_sha256=spec_sha256(), script_sha256=sha256_file(os.path.abspath(__file__))), f, indent=2)
    s, c, full = http(g, CT_BASE + "/version")
    rec.save("ct_version", full, s, c)
    # 1. trials: one query per agent, all statuses (status is classified locally)
    for st in SUBTYPES:
        for agent, _mech in st["agents"]:
            pages, total = ct_fetch_all(g, rec, f"ct_{st['id']}_{agent}", intr=f'"{agent}"')
            print(f"{st['id']} {agent}: totalCount={total} pages={pages}")
    # 2. anchor: every OPEN thyroid-named interventional trial (audit for agents missing from the lists; never classifies by itself)
    pages, total = ct_fetch_all(g, rec, "ct_anchor_thyroid_open", cond=CT_ANCHOR_COND, statuses=OPEN_STATUSES)
    print(f"anchor thyroid open: totalCount={total}")
    # 3. approved agents: FDA label text
    for generic in sorted({a for st in SUBTYPES for a in st["approved"]}):
        s, c, full = http(g, FDA_BASE, {"search": f'openfda.generic_name:"{generic}"', "limit": "10"})
        rec.save(f"fda_label_{generic}", full, s, c)
        print(f"FDA label {generic}: HTTP {s}")
        time.sleep(0.3)
    # 4. Cellosaurus: release and all human thyroid-derived lines
    s, c, full = http(g, CELLO_BASE + "/release-info")
    rec.save("cellosaurus_release", full, s, c)
    got, total = cello_fetch_all(g, rec, "cellosaurus_thyroid", CELLO_THYROID_Q)
    print(f"Cellosaurus thyroid lines: got {got} of {total}")
    # 5. structural variants in the MSK ATC samples (fusion subtypes; GATCI has no SV profile)
    ids = msk_atc_samples()
    body = {"sampleMolecularIdentifiers": [{"sampleId": i, "molecularProfileId": f"{MSK_STUDY}_structural_variants"} for i in ids]}
    s, c, full = http(g, CBIO_BASE + "/structural-variant/fetch", body=body)
    rec.save("cbioportal_msk_atc_structural_variants", full, s, c, note=f"{len(ids)} ATC sample ids")
    print(f"cBioPortal SV: HTTP {s}")
    # 6. PDX/organoid catalogue probe (status only)
    s, c, full = http(g, PDCM_URL, {"limit": "1"})
    rec.save("pdcm_probe", full, s, c)
    print(f"PDCM probe HTTP {s}")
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

    # guard
    G = Guard(False)
    for bad in ({"query.intr": "dabrafenib"}, {"query.cond": "Anaplastic Thyroid Carcinoma"}, {"q": "di:thyroid"}, {"query.term": "ATC"}):
        try:
            G.check(CT_BASE + "/studies", bad)
            ok(f"guard blocks {bad}", False)
        except RuntimeError:
            ok(f"guard blocks {bad}", True)
    try:
        G.check(CT_BASE + "/studies", {"query.cond": "melanoma", "query.term": "BRAF"})
        ok("guard allows an unrelated melanoma/BRAF query", True)
    except RuntimeError:
        ok("guard allows an unrelated melanoma/BRAF query", False)
    G.real = True
    G.check(CT_BASE + "/studies", {"query.intr": "dabrafenib"})
    ok("guard off in real mode", True)
    # SPEC consistency
    ids = [s["id"] for s in SUBTYPES]
    ok("subtype ids unique", len(ids) == len(set(ids)))
    ok("every control subtype exists", all(i in SUBTYPE_BY_ID for v in CONTROLS.values() for i in v))
    ok("EIF1AX negative control has an empty agent list", SUBTYPE_BY_ID["S05_EIF1AX"]["agents"] == [])
    ok("all biomarker regexes compile", all(re.compile(s["bio"], re.I) for s in SUBTYPES))
    ok("fusion subtypes have no DepMap call (Cellosaurus only)", all(SUBTYPE_BY_ID[i]["depmap"] is None for i in ("S12_NTRK_FUSION", "S13_RET_FUSION", "S14_ALK_FUSION")))
    ok("spec hash is stable", spec_sha256() == spec_sha256())
    # CT.gov param building and schema test
    p = ct_params(intr='"x"', statuses=OPEN_STATUSES, page_token="T")
    ok("ct params", p["filter.overallStatus"] == "RECRUITING|NOT_YET_RECRUITING|ENROLLING_BY_INVITATION" and p["pageToken"] == "T" and p["query.intr"] == '"x"')
    good = {"protocolSection": {"identificationModule": {"nctId": "NCT0"}, "statusModule": {"overallStatus": "RECRUITING", "statusVerifiedDate": "2026-01"},
                                "conditionsModule": {"conditions": []}, "eligibilityModule": {"eligibilityCriteria": ""},
                                "designModule": {"phases": [], "studyType": "INTERVENTIONAL"}, "armsInterventionsModule": {"interventions": []}}}
    ok("ct schema check passes on a complete record", ct_schema_problems(good) == [])
    bad = json.loads(json.dumps(good))
    del bad["protocolSection"]["statusModule"]["statusVerifiedDate"]
    ok("ct schema check reports a missing field", ct_schema_problems(bad) == ["protocolSection.statusModule.statusVerifiedDate"])
    # Cellosaurus TSV parser
    tsv = "##   response.numFound: 2\nid\tac\tcc\nKB\tCVCL_0372\tProblematic cell line: Contaminated.\nX\tCVCL_0001\t\n"
    n, hdr, rows = parse_cello_tsv(tsv)
    ok("cellosaurus tsv parse", n == 2 and hdr == ["id", "ac", "cc"] and rows[0]["cc"].startswith("Problematic") and rows[1]["cc"] == "")
    # prereg hash gate (temporary files)
    pm, ps = os.path.join(outdir, "p.md"), os.path.join(outdir, "p.sha256.txt")
    open(pm, "w").write("draft")
    hh = sha256_file(pm)
    ok("hash gate refuses when sha file is absent", not prereg_hash_ok(hh, pm, ps))
    open(ps, "w").write(hh + "\n")
    ok("hash gate accepts a matching hash", prereg_hash_ok(hh, pm, ps))
    ok("hash gate refuses a wrong hash", not prereg_hash_ok("0" * 64, pm, ps))
    open(pm, "w").write("edited")
    ok("hash gate refuses after the file is edited", not prereg_hash_ok(hh, pm, ps))
    # recorder
    r = Recorder(os.path.join(outdir, "raw"))
    fn = r.save("lab el/1", "http://x", 200, b"abc")
    m = json.loads(open(r.manifest).readline())
    ok("recorder stores file, utc and sha256", m["sha256"] == sha256_bytes(b"abc") and os.path.exists(os.path.join(r.dir, fn)) and m["utc"].endswith("Z"))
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
        d = a.selftest or tempfile.mkdtemp(prefix="atcgap_fetch_selftest_")
        sys.exit(selftest(d))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256))


if __name__ == "__main__":
    main()
