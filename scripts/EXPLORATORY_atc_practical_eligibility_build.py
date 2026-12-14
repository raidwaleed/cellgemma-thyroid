#!/usr/bin/env python3
"""EXPLORATORY ATC practical eligibility: coder sheets, validation, agreement, adjudication list, tables and controls
(notes/PREREG_ATC_PRACTICAL_ELIGIBILITY.md).

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use. No clinician has reviewed any part of it.
Registry eligibility text is what a sponsor wrote on the snapshot date (8 Dec 2026); it says nothing about what a site actually does.
No network access in this script. It reads only local gap-map files; no new fetch is needed.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only (statistics, validators, conversions, controls, composite, sampling, staging end to
                              end); writes only into DIR
  --check                     local-only: gap-map inputs load; counts of unique trials in scope and in the comparison pool; the sample is
                              disjoint from the scope; text is present (length only; no eligibility text is printed or tabulated)
  --run --prereg-sha256 HEX [--round N]
                              refuses unless HEX equals the sha256 of notes/PREREG_ATC_PRACTICAL_ELIGIBILITY.md and appears in
                              notes/PREREG_ATC_PRACTICAL_ELIGIBILITY.sha256.txt; refuses stage 1 unless the coding directory is git-excluded.
                              Stage 1 (no coder files yet): writes the BLANK shuffled coder sheets (scope trials + comparison sample + 5
                                       synthetic control texts, indistinguishable to the coder) and the internal key files, then stops.
                              Stage 2 (both coder files filled): strips and scores the controls, validates every row, computes agreement,
                                       runs the grounding checks, writes the adjudication list (disagreements and failed grounding checks).
                              Stage 3 (adjudication list filled): writes the final codes, the tables, the controls and the verdict.
                              --round 2 is the single permitted recode (files with suffix _round2), after a dated manual addendum.
                              Ambiguous text is never decided automatically.

Run with:  python3 -I scripts/EXPLORATORY_atc_practical_eligibility_build.py --check
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import statistics
import sys
import tempfile
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GAP = os.path.join(ROOT, "results", "EXPLORATORY_atc_gap_map")
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_practical_eligibility")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_PRACTICAL_ELIGIBILITY.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_PRACTICAL_ELIGIBILITY.sha256.txt")
CODING_REL = "results/EXPLORATORY_atc_practical_eligibility/coding/"
OPEN_STATUSES = {"RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION"}
SNAPSHOT = "8 Dec 2026"


class Paths:
    def __init__(self, list_csv=None, cand_csv=None, elig_csv=None, match_csv=None, text_csv=None):
        self.list_csv = list_csv or os.path.join(GAP, "sensitivity", "open_eligible_trials_by_subtype.csv")
        self.cand_csv = cand_csv or os.path.join(GAP, "trial_candidates_internal.csv")
        self.elig_csv = elig_csv or os.path.join(GAP, "coding_final", "eligibility_final.csv")
        self.match_csv = match_csv or os.path.join(GAP, "coding_final", "match_final.csv")
        self.text_csv = text_csv or os.path.join(GAP, "coding", "eligibility_coderA.csv")   # only nct, title, conditions, ages, texts are read


# ----------------------------------------------------------------------------------------------
# Frozen constants (pre-registration sections 4 to 9)
# ----------------------------------------------------------------------------------------------
CFG = dict(
    SEED=20261214,
    BOOT=2000,
    KAPPA_MIN=0.60,            # reliability floor for every item (kappa for categories, exact agreement for numbers)
    MIN_TRIALS=30,             # unique in-scope trials with eligibility text coded; below this the analysis is UNINFORMATIVE
    CONTROL_MIN_RIGHT=4,       # of 5 synthetic controls, fully right on the primary items, per coder
    MAX_ROUND=2,
)
ENUM = {
    "ecog_ceiling": ["0", "1", "2", "3PLUS", "NOT_STATED"],
    "swallow": ["REQUIRED", "TUBE_ALLOWED", "NOT_STATED", "NOT_APPLICABLE"],
    "cns": ["EXCLUDED", "ALLOWED_IF_TREATED_STABLE", "ALLOWED", "NOT_STATED"],
    "prior_therapy": ["REQUIRED", "NOT_REQUIRED", "NOT_STATED"],
    "recist": ["YES", "NO", "NOT_STATED"],
    "airway_vessel": ["EXCLUDED", "NOT_STATED"],
}
NUMERIC = {"washout_longest_days": 3650, "washout_shortest_days": 3650, "life_expectancy_weeks": 1040}
ITEMS = ["ecog_ceiling", "swallow", "cns", "washout_longest_days", "washout_shortest_days", "prior_therapy", "recist",
         "life_expectancy_weeks", "airway_vessel"]
PRIMARY_ITEMS = ["ecog_ceiling", "swallow", "cns", "washout_longest_days", "airway_vessel"]     # scored on the synthetic controls
CODER_COLS = ITEMS + ["flag", "note"]
FLAGS = ["MULTI_COHORT", "KPS_CONVERTED", "ECOG_KPS_CONFLICT", "HALF_LIFE_CLAUSE", "HALF_LIFE_ONLY", "WHICHEVER_SHORTER", "WHICHEVER_LONGER",
         "SYMPTOMATIC_ONLY", "LEPTOMENINGEAL_ONLY", "CNS_REQUIRED", "NO_STANDARD_ALTERNATIVE", "MEASURABLE_OR_EVALUABLE", "NON_RECIST_MEASURABLE",
         "AIRWAY", "VESSEL", "GI_ABSORPTION_ONLY", "TEXT_EMPTY_OR_TRUNCATED", "GROUNDING_OVERRIDE"]
GROUPS = ["IN_SCOPE_ALL", "IN_SCOPE_TN", "IN_SCOPE_SB", "COMPARISON"]
CONTROL_PREFIX = "NCT099999"

# ----------------------------------------------------------------------------------------------
# Conversion helpers (the manual's rules in executable form; used for the control key and unit-tested)
# ----------------------------------------------------------------------------------------------
DAYS_PER = {"day": 1, "week": 7, "month": 30, "year": 365}


def to_days(n, unit):
    """Washout interval to days: week = 7, month = 30, year = 365. Hours are rounded UP to whole days (24 h = 1 day)."""
    if unit.startswith("hour"):
        return int(math.ceil(n / 24.0))
    return int(n * DAYS_PER[unit.rstrip("s")])


def to_weeks(n, unit):
    """Life expectancy to whole weeks, rounded to nearest (half up): day / 7, month * 52 / 12, year * 52."""
    w = {"day": n / 7.0, "week": float(n), "month": n * 52 / 12.0, "year": n * 52.0}[unit.rstrip("s")]
    return int(math.floor(w + 0.5))


def kps_to_ecog_ceiling(min_kps):
    """Ceiling implied by a MINIMUM Karnofsky score (ECOG bands: 0 = 90-100, 1 = 70-80, 2 = 50-60, 3 = 30-40, 4 = 10-20)."""
    if min_kps >= 90:
        return "0"
    if min_kps >= 70:
        return "1"
    if min_kps >= 50:
        return "2"
    return "3PLUS"


# ----------------------------------------------------------------------------------------------
# Recall and grounding aids (a hit is never a code; hard grounding checks only test that a coded value has SOME textual basis)
# ----------------------------------------------------------------------------------------------
SWALLOW_RE = re.compile(r"swallow|\boral|by mouth|tablet|capsule|\bpills?\b|dysphag|gastrostomy|feeding[- ]tube|tube[- ]feeding|enteral|nasogastric|\bPEG\b|deglut", re.I)
ROUTE_RE = re.compile(r"intravenous|infusion|\bIV\b|subcutaneous|intratumou?r|intramuscular|intravesical|injection|radiotherapy|radiation|CAR-?T|vaccine|cell therapy|antibody|\w+mab\b|conjugate", re.I)
ECOG_RE = re.compile(r"ecog|eastern cooperative|karnofsky|\bkps\b|zubrod|who performance|performance (status|score)|lansky", re.I)
CNS_RE = re.compile(r"brain|\bcns\b|central nervous|intracranial|leptomening|cerebral", re.I)
TIME_RE = re.compile(r"\d+\s*[- ]?(day|week|wk|month|hour|d\b)|half-?li(fe|ves)|no (minimum )?washout", re.I)
PRIOR_RE = re.compile(r"prior|previous|progress|refractory|relaps|standard|naive|exhaust|intoler|line of|lines of|failed", re.I)
RECIST_RE = re.compile(r"recist|measurable|target lesion|evaluable", re.I)
LIFE_RE = re.compile(r"life expectancy|survival|expected to live|expectancy|prognosis", re.I)
AIRWAY_RE = re.compile(r"trache|airway|stridor|laryn|bronch|vessel|arter|carotid|aort|vena cava|encas|invad|invasion|compress", re.I)
SW_NEG_RE = re.compile(r"(unable|inability|cannot|can't|difficulty|not able)[^.;\n]{0,60}(swallow|oral)|swallow[^.;\n]{0,40}(unable|inability|difficult)", re.I)
ECOG_NUM_RE = re.compile(r"(ecog|karnofsky|\bkps\b|performance)[^.\n]{0,50}\d", re.I)
AIRWAY_SOFT_RE = re.compile(r"tracheostomy|stridor|airway", re.I)
LIFE_NUM_RE = re.compile(r"(life expectancy|expected survival|expected to live)[^.\n]{0,50}\d", re.I)


def _s(x):
    return x if isinstance(x, str) else ""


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


def sha256_file(path, block=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def prereg_hash_ok(h, prereg=PREREG, shafile=PREREG_SHA):
    if not os.path.exists(prereg) or not os.path.exists(shafile):
        return False
    return bool(h) and sha256_file(prereg) == h and h in open(shafile).read().split()


def git_excluded(rel, exclude_file=None):
    """True if the repository's .git/info/exclude lists the directory (the coding sheets contain registry text)."""
    exclude_file = exclude_file or os.path.join(ROOT, ".git", "info", "exclude")
    if not os.path.exists(exclude_file):
        return False
    want = rel.strip("/")
    for ln in open(exclude_file):
        ln = ln.strip().lstrip("/").rstrip("/")
        if ln and not ln.startswith("#") and ln == want:
            return True
    return False


# ----------------------------------------------------------------------------------------------
# Statistics (same definitions as the other EXPLORATORY build scripts)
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
    return ks[int(0.025 * B)], ks[min(B - 1, int(0.975 * B))]


def prop(k, n):
    lo, hi = clopper_pearson(k, n)
    return dict(k=k, n=n, share=(k / n) if n else float("nan"), ci_lo=lo, ci_hi=hi)


def num_summary(vals):
    v = sorted(vals)
    if not v:
        return dict(n=0, median="", q1="", q3="", min="", max="")
    q = statistics.quantiles(v, n=4, method="inclusive") if len(v) >= 2 else [v[0]] * 3
    return dict(n=len(v), median=statistics.median(v), q1=q[0], q3=q[2], min=v[0], max=v[-1])


# ----------------------------------------------------------------------------------------------
# Inputs, scope, comparison pool and sample
# ----------------------------------------------------------------------------------------------
def load_inputs(P):
    lst = read_csv(P.list_csv)
    status = {}
    for r in read_csv(P.cand_csv):
        status.setdefault(r["nct"], r["status"])
    elig = {r["nct"]: (r["code"], r["flag"]) for r in read_csv(P.elig_csv)}
    match, subtypes = {}, set()
    for r in read_csv(P.match_csv):
        subtypes.add(r["subtype"])
        cur = match.get(r["nct"], "NONE")
        match[r["nct"]] = "FULL" if "FULL" in (cur, r["code"]) else "PARTIAL" if "PARTIAL" in (cur, r["code"]) else "NONE"
    scope_sub = defaultdict(set)            # nct -> subtypes
    scope_elig = {}                         # nct -> TN / SB (gap-map eligibility code)
    for r in lst:
        scope_sub[r["nct"]].add(r["subtype"])
        scope_elig[r["nct"]] = r["eligibility_code"]
        subtypes.add(r["subtype"])
    texts = {}
    if os.path.exists(P.text_csv):
        for r in read_csv(P.text_csv):
            texts[r["nct"]] = dict(brief_title=r.get("brief_title", ""), conditions=r.get("conditions", ""), min_age=r.get("min_age", ""),
                                   max_age=r.get("max_age", ""), std_ages=r.get("std_ages", ""),
                                   inclusion_text=r.get("inclusion_text", ""), exclusion_text=r.get("exclusion_text", ""))
    return dict(list_rows=lst, status=status, elig=elig, match=match, subtypes=sorted(subtypes), scope_sub=dict(scope_sub),
                scope_elig=scope_elig, texts=texts)


def has_text(t):
    return bool(t and (_s(t.get("inclusion_text")).strip() or _s(t.get("exclusion_text")).strip()))


def comparison_pool(inp):
    """Open (snapshot status) trials with a FULL or PARTIAL genotype match, coded TX with the closed-list flag X2_CLOSED_LIST, with text,
    not in scope. X1_EXPLICIT is not used (the single-histology exclusion ambiguity of corrections entry C-7)."""
    scope = set(inp["scope_sub"])
    return sorted(n for n, st in inp["status"].items()
                  if st in OPEN_STATUSES and inp["elig"].get(n) == ("TX", "X2_CLOSED_LIST") and inp["match"].get(n, "NONE") != "NONE"
                  and n not in scope and (not inp["texts"] or has_text(inp["texts"].get(n))))


def comparison_sample(pool, n, seed=CFG["SEED"]):
    return sorted(random.Random(seed).sample(sorted(pool), min(n, len(pool))))


def group_of(nct, inp, comp):
    if nct in inp["scope_sub"]:
        return "IN_SCOPE_TN" if inp["scope_elig"][nct] == "TN" else "IN_SCOPE_SB"
    return "COMPARISON" if nct in comp else "OTHER"


# ----------------------------------------------------------------------------------------------
# Synthetic hidden positive controls (script-generated; expected answers known by construction)
# ----------------------------------------------------------------------------------------------
def _ctl(i, title, cond, ages, incl, excl, exp):
    return dict(nct=f"{CONTROL_PREFIX}{i:02d}", brief_title=title, conditions=cond, min_age=ages[0], max_age=ages[1], std_ages=ages[2],
                inclusion_text="Inclusion Criteria:\n\n" + incl, exclusion_text="Exclusion Criteria:\n\n" + excl, expected=exp)


CONTROLS = [
    # 1: intravenous-only agent: swallowing is never mentioned, so it must NOT be coded REQUIRED; the route is in the title -> NOT_APPLICABLE
    _ctl(1, "A Phase 1 Study of ABC-101, an Intravenous Antibody-Drug Conjugate, in Adults With Advanced Solid Tumors", "Advanced Solid Tumors",
         ("18 Years", "", "ADULT; OLDER_ADULT"),
         "* Histologically confirmed advanced or metastatic solid tumor that has progressed on, or is intolerant of, standard therapy\n"
         "* At least one measurable lesion per RECIST 1.1\n* ECOG performance status of 0 or 1\n* Life expectancy of at least 12 weeks\n"
         "* At least 21 days since last cytotoxic chemotherapy, 28 days since last immunotherapy, and 14 days since last radiotherapy\n"
         "* Adequate organ function\n",
         "* Active untreated brain metastases. Participants with treated brain metastases that are stable for at least 4 weeks off steroids may enrol\n"
         "* Pregnant or breastfeeding\n* Known hypersensitivity to any component of the study drug\n",
         dict(ecog_ceiling="1", swallow="NOT_APPLICABLE", cns="ALLOWED_IF_TREATED_STABLE", washout_longest_days=str(to_days(28, "day")),
              washout_shortest_days="14", prior_therapy="REQUIRED", recist="YES", life_expectancy_weeks="12", airway_vessel="NOT_STATED")),
    # 2: oral capsule, Karnofsky given, swallowing required, any brain metastases excluded, airway and vessel exclusion, half-life clause with a number
    _ctl(2, "Study of XYZ-202 Capsules in Participants With Advanced Solid Tumors", "Solid Tumor",
         ("18 Years", "", "ADULT; OLDER_ADULT"),
         "* Advanced solid tumor; previously treated and treatment-naive participants may enrol\n* Evaluable disease; measurable disease is not required\n"
         "* Karnofsky performance status of at least 60%\n* Able to swallow capsules\n* Expected survival of at least 3 months\n"
         "* At least 14 days or 5 half-lives, whichever is longer, since the last systemic anticancer therapy\n",
         "* Known brain metastases of any kind\n* Tracheostomy, or tumor compressing or invading the trachea or a major blood vessel\n"
         "* Pregnant or breastfeeding\n",
         dict(ecog_ceiling=kps_to_ecog_ceiling(60), swallow="REQUIRED", cns="EXCLUDED", washout_longest_days="14", washout_shortest_days="14",
              prior_therapy="NOT_REQUIRED", recist="NO", life_expectancy_weeks=str(to_weeks(3, "month")), airway_vessel="EXCLUDED")),
    # 3: feeding tube explicitly allowed, ECOG 0-3, brain metastases allowed, airway compromise exclusion, weeks converted to days
    _ctl(3, "A Study of DEF-303 Tablets for Advanced Cancers", "Neoplasms",
         ("18 Years", "", "ADULT; OLDER_ADULT"),
         "* Histologically confirmed advanced cancer\n* Measurable disease per RECIST version 1.1\n* ECOG performance status 0 to 3\n"
         "* Participants who cannot swallow tablets may receive the study drug through a gastrostomy or nasogastric tube\n"
         "* At least 3 weeks since chemotherapy and 2 weeks since radiotherapy\n",
         "* Stridor or airway compromise, or a tracheostomy\n* Participants with brain metastases are eligible and are not excluded\n"
         "* Pregnant or breastfeeding\n",
         dict(ecog_ceiling="3PLUS", swallow="TUBE_ALLOWED", cns="ALLOWED", washout_longest_days=str(to_days(3, "week")),
              washout_shortest_days=str(to_days(2, "week")), prior_therapy="NOT_STATED", recist="YES", life_expectancy_weeks="NOT_STATED",
              airway_vessel="EXCLUDED")),
    # 4: sparse text: nothing on the items; every value must be NOT_STATED (the coder must not invent)
    _ctl(4, "A Study of GHI-404 in Adults With Advanced Solid Tumors", "Solid Tumor",
         ("18 Years", "", "ADULT; OLDER_ADULT"),
         "* Adults with confirmed advanced solid tumor\n* Adequate bone marrow, liver and kidney function\n* Written informed consent\n",
         "* Pregnancy\n* Known hypersensitivity to the study drug\n* Any condition that the investigator considers unsafe\n",
         dict(ecog_ceiling="NOT_STATED", swallow="NOT_STATED", cns="NOT_STATED", washout_longest_days="NOT_STATED", washout_shortest_days="NOT_STATED",
              prior_therapy="NOT_STATED", recist="NOT_STATED", life_expectancy_weeks="NOT_STATED", airway_vessel="NOT_STATED")),
    # 5: ECOG and Karnofsky both given and consistent, swallowing exclusion, treated-stable brain metastases, vessel invasion, months of survival, two washouts
    _ctl(5, "JKL-505 Tablets in Participants With Pretreated Solid Tumors", "Solid Tumor",
         ("18 Years", "", "ADULT; OLDER_ADULT"),
         "* ECOG performance status 0 or 1 (Karnofsky 70 or higher)\n* Disease progression after at least one prior line of therapy\n"
         "* Measurable disease per RECIST 1.1\n* Life expectancy greater than 6 months\n"
         "* No chemotherapy within 4 weeks and no radiotherapy within 6 weeks before the first dose\n",
         "* Inability to swallow tablets\n* Untreated brain metastases or leptomeningeal disease. Treated brain metastases stable for 3 months are allowed\n"
         "* Tumor invading the carotid artery\n",
         dict(ecog_ceiling="1", swallow="REQUIRED", cns="ALLOWED_IF_TREATED_STABLE", washout_longest_days=str(to_days(6, "week")),
              washout_shortest_days=str(to_days(4, "week")), prior_therapy="REQUIRED", recist="YES", life_expectancy_weeks=str(to_weeks(6, "month")),
              airway_vessel="EXCLUDED")),
]


def control_key():
    return {c["nct"]: c["expected"] for c in CONTROLS}


def expected_row(c):
    """Expected answers of a control as a full coder row (adds the AIRWAY flag the validator requires)."""
    return dict(c["expected"], flag="AIRWAY" if c["expected"]["airway_vessel"] == "EXCLUDED" else "")


def score_controls(rows_by_nct, key):
    """rows_by_nct: coder rows for the control ncts. Returns (n_fully_right on PRIMARY_ITEMS, per-control detail)."""
    detail, right = [], 0
    for n, exp in key.items():
        r = rows_by_nct.get(n)
        wrong = [i for i in PRIMARY_ITEMS if r is None or (r.get(i) or "").strip() != exp[i]]
        right += not wrong
        other_wrong = [i for i in ITEMS if i not in PRIMARY_ITEMS and (r is None or (r.get(i) or "").strip() != exp[i])]
        detail.append(dict(control=n, fully_right_primary=not wrong, primary_wrong=";".join(wrong), other_items_wrong=";".join(other_wrong)))
    return right, detail


# ----------------------------------------------------------------------------------------------
# Validation and grounding
# ----------------------------------------------------------------------------------------------
def _flags(r):
    return [f for f in re.split(r"[;,\s]+", (r.get("flag") or "").strip()) if f]


def validate_row(r):
    """Problems for one coder or final row (empty list = valid)."""
    bad, v = [], {i: (r.get(i) or "").strip() for i in ITEMS}
    for i, allowed in ENUM.items():
        if v[i] not in allowed:
            bad.append(f"{i} {v[i]!r} not in {allowed}")
    for i, mx in NUMERIC.items():
        if v[i] != "NOT_STATED" and not (re.fullmatch(r"\d+", v[i]) and int(v[i]) <= mx):
            bad.append(f"{i} {v[i]!r} must be NOT_STATED or an integer from 0 to {mx}")
    lg, sh = v["washout_longest_days"], v["washout_shortest_days"]
    if lg.isdigit() and sh.isdigit() and int(sh) > int(lg):
        bad.append("washout_shortest_days exceeds washout_longest_days")
    if (lg == "NOT_STATED") != (sh == "NOT_STATED"):
        bad.append("washout_longest_days and washout_shortest_days must both be numbers or both NOT_STATED")
    fl = _flags(r)
    for f in fl:
        if f not in FLAGS:
            bad.append(f"flag {f!r} not allowed")
    if v["airway_vessel"] == "EXCLUDED" and not ({"AIRWAY", "VESSEL"} & set(fl)):
        bad.append("airway_vessel EXCLUDED needs flag AIRWAY and/or VESSEL")
    if v["airway_vessel"] != "EXCLUDED" and ({"AIRWAY", "VESSEL"} & set(fl)):
        bad.append("flag AIRWAY/VESSEL needs airway_vessel EXCLUDED")
    if "CNS_REQUIRED" in fl and v["cns"] != "ALLOWED":
        bad.append("flag CNS_REQUIRED needs cns ALLOWED")
    if "GROUNDING_OVERRIDE" in fl and not (r.get("note") or r.get("adjudication_note") or "").strip():
        bad.append("flag GROUNDING_OVERRIDE needs a note")
    return bad


def row_text(t):
    return " \n".join(_s(t.get(k)) for k in ("brief_title", "conditions", "inclusion_text", "exclusion_text"))


def grounding_problems(r, text):
    """HARD checks: a coded value needs some textual basis in the packet. Returns a list of strings."""
    v = {i: (r.get(i) or "").strip() for i in ITEMS}
    p = []
    if v["swallow"] in ("REQUIRED", "TUBE_ALLOWED") and not SWALLOW_RE.search(text):
        p.append("swallow coded REQUIRED/TUBE_ALLOWED but no swallowing, oral, tablet, capsule or tube wording in the text")
    if v["swallow"] == "NOT_APPLICABLE" and not ROUTE_RE.search(text):
        p.append("swallow coded NOT_APPLICABLE but no non-oral route or modality is named in the text")
    if v["ecog_ceiling"] != "NOT_STATED" and not ECOG_RE.search(text):
        p.append("ecog_ceiling coded but no ECOG, Karnofsky or performance-status wording in the text")
    if v["cns"] != "NOT_STATED" and not CNS_RE.search(text):
        p.append("cns coded but no brain/CNS wording in the text")
    if v["washout_longest_days"] != "NOT_STATED" and not TIME_RE.search(text):
        p.append("washout coded but no interval (days, weeks, months, hours, half-lives) in the text")
    if v["prior_therapy"] != "NOT_STATED" and not PRIOR_RE.search(text):
        p.append("prior_therapy coded but no prior-therapy wording in the text")
    if v["recist"] != "NOT_STATED" and not RECIST_RE.search(text):
        p.append("recist coded but no RECIST, measurable or evaluable wording in the text")
    if v["life_expectancy_weeks"] != "NOT_STATED" and not LIFE_RE.search(text):
        p.append("life_expectancy_weeks coded but no life expectancy or survival wording in the text")
    if v["airway_vessel"] == "EXCLUDED" and not AIRWAY_RE.search(text):
        p.append("airway_vessel EXCLUDED but no airway, tracheal or vessel wording in the text")
    return p


def soft_flags(r, text):
    """SOFT checks: a recall aid for review only; they never change a code."""
    v = {i: (r.get(i) or "").strip() for i in ITEMS}
    s = []
    if SW_NEG_RE.search(text) and v["swallow"] not in ("REQUIRED", "TUBE_ALLOWED"):
        s.append("text has an inability-to-swallow phrase but swallow is not REQUIRED/TUBE_ALLOWED")
    if ECOG_NUM_RE.search(text) and v["ecog_ceiling"] == "NOT_STATED":
        s.append("text has a performance-status number but ecog_ceiling is NOT_STATED")
    if CNS_RE.search(text) and re.search(r"metast|disease", text, re.I) and v["cns"] == "NOT_STATED":
        s.append("text mentions brain/CNS disease but cns is NOT_STATED")
    if re.search(r"recist", text, re.I) and v["recist"] == "NOT_STATED":
        s.append("text mentions RECIST but recist is NOT_STATED")
    if LIFE_NUM_RE.search(text) and v["life_expectancy_weeks"] == "NOT_STATED":
        s.append("text gives a life expectancy number but life_expectancy_weeks is NOT_STATED")
    if AIRWAY_SOFT_RE.search(text) and v["airway_vessel"] == "NOT_STATED":
        s.append("text mentions tracheostomy, stridor or airway but airway_vessel is NOT_STATED")
    return s


# ----------------------------------------------------------------------------------------------
# Merge, agreement, composite
# ----------------------------------------------------------------------------------------------
def norm_items(r, suffix=""):
    return tuple((r.get(i + suffix) or "").strip() for i in ITEMS)


def merge_coders(A, B):
    b = {r["nct"]: r for r in B}
    if len(b) != len(B) or len({r["nct"] for r in A}) != len(A):
        raise ValueError("duplicate nct in a coder file")
    out = []
    for r in A:
        if r["nct"] not in b:
            raise ValueError(f"{r['nct']} missing from coder B")
        m = dict(nct=r["nct"])
        for f in CODER_COLS:
            m[f + "_A"], m[f + "_B"] = (r.get(f) or "").strip(), (b[r["nct"]].get(f) or "").strip()
        out.append(m)
    if len(out) != len(B):
        raise ValueError("coder files hold different numbers of rows")
    return out


def agreement(merged, B=None, seed=None):
    B = B or CFG["BOOT"]
    seed = seed or CFG["SEED"]
    out = dict(n=len(merged), items={})
    for i in ITEMS:
        x, y = [m[i + "_A"] for m in merged], [m[i + "_B"] for m in merged]
        d = dict(pct_exact_agreement=sum(a == b for a, b in zip(x, y)) / len(x))
        if i in ENUM:
            d["kappa"] = cohen_kappa(x, y)
            d["kappa_ci95"] = list(kappa_ci(x, y, B, seed))
            d["reliability_measure"] = "kappa"
            d["reliable"] = d["kappa"] >= CFG["KAPPA_MIN"]
        else:
            both = [(a, b) for a, b in zip(x, y) if a != "NOT_STATED" and b != "NOT_STATED"]
            d["n_both_stated"] = len(both)
            d["pct_exact_agreement_given_both_stated"] = (sum(a == b for a, b in both) / len(both)) if both else None
            d["reliability_measure"] = "exact agreement"
            d["reliable"] = d["pct_exact_agreement"] >= CFG["KAPPA_MIN"]
        out["items"][i] = d
    dis = [m for m in merged if norm_items(m, "_A") != norm_items(m, "_B")]
    out["n_rows_to_adjudicate_disagreement"] = len(dis)
    out["kappa_ecog_ceiling"] = out["items"]["ecog_ceiling"]["kappa"]
    return out, dis


def composite_legs(r, strict=False):
    """Pre-registered composite 'restrictive for a typical ATC patient' (a constructed index, not a clinical standard):
    ECOG ceiling <= 1, OR swallowing REQUIRED, OR airway/vessel exclusion. strict (sensitivity) uses ECOG ceiling <= 2."""
    lim = ("0", "1", "2") if strict else ("0", "1")
    return dict(leg_ecog=r["ecog_ceiling"] in lim, leg_swallow=r["swallow"] == "REQUIRED", leg_airway=r["airway_vessel"] == "EXCLUDED")


def restrictive(r, strict=False, drop=None):
    legs = composite_legs(r, strict)
    return any(v for k, v in legs.items() if k != drop)


# ----------------------------------------------------------------------------------------------
# Quantities (pure; unit-tested)
# ----------------------------------------------------------------------------------------------
def primary_rows(trials, group):
    n = len(trials)
    out = []

    def add(q, k, den, stated=None, note=""):
        d = prop(k, den)
        row = dict(group=group, quantity=q, k=k, n=den, share=d["share"], ci_lo=d["ci_lo"], ci_hi=d["ci_hi"], note=note)
        if stated is not None:
            row["n_stated"], row["share_of_stated"] = stated, (k / stated if stated else float("nan"))
        out.append(row)
    k = sum(t["ecog_ceiling"] in ("0", "1") for t in trials)
    add("P1_ecog_ceiling_le1", k, n, sum(t["ecog_ceiling"] != "NOT_STATED" for t in trials), "NOT_STATED counts as not restrictive")
    k = sum(t["swallow"] == "REQUIRED" for t in trials)
    add("P2_swallow_required", k, n, sum(t["swallow"] not in ("NOT_STATED", "NOT_APPLICABLE") for t in trials), "stated = REQUIRED or TUBE_ALLOWED")
    k = sum(t["cns"] in ("EXCLUDED", "ALLOWED_IF_TREATED_STABLE") for t in trials)
    add("P3_cns_untreated_or_any_excluded", k, n, sum(t["cns"] != "NOT_STATED" for t in trials), "EXCLUDED plus ALLOWED_IF_TREATED_STABLE")
    add("P3b_cns_any_excluded", sum(t["cns"] == "EXCLUDED" for t in trials), n, sum(t["cns"] != "NOT_STATED" for t in trials))
    for col, q in (("washout_longest_days", "P4_washout_longest_days"), ("washout_shortest_days", "P4b_washout_shortest_days")):
        s = num_summary([int(t[col]) for t in trials if t[col] != "NOT_STATED"])
        out.append(dict(group=group, quantity=q, k="", n=n, share="", ci_lo="", ci_hi="", note=f"median {s['median']}; Q1 {s['q1']}; Q3 {s['q3']}; min {s['min']}; max {s['max']}; stated {s['n']} of {n}",
                        n_stated=s["n"], share_of_stated=""))
    add("P5_composite_restrictive", sum(restrictive(t) for t in trials), n, None, "constructed index; ECOG<=1 OR swallow REQUIRED OR airway/vessel excluded")
    add("S1_prior_therapy_required", sum(t["prior_therapy"] == "REQUIRED" for t in trials), n, sum(t["prior_therapy"] != "NOT_STATED" for t in trials))
    add("S2_recist_measurable_required", sum(t["recist"] == "YES" for t in trials), n, sum(t["recist"] != "NOT_STATED" for t in trials))
    add("S3_airway_vessel_excluded", sum(t["airway_vessel"] == "EXCLUDED" for t in trials), n)
    s = num_summary([int(t["life_expectancy_weeks"]) for t in trials if t["life_expectancy_weeks"] != "NOT_STATED"])
    out.append(dict(group=group, quantity="S4_life_expectancy_weeks", k="", n=n, share="", ci_lo="", ci_hi="",
                    note=f"median {s['median']}; Q1 {s['q1']}; Q3 {s['q3']}; min {s['min']}; max {s['max']}; stated {s['n']} of {n}", n_stated=s["n"], share_of_stated=""))
    add("S5_life_expectancy_stated", s["n"], n)
    return out


def distributions(trials, group):
    out = []
    for i in ITEMS:
        vals = Counter(t[i] for t in trials)
        keys = ENUM[i] if i in ENUM else sorted(vals, key=lambda x: (x == "NOT_STATED", int(x) if x.isdigit() else 0))
        for v in keys:
            d = prop(vals.get(v, 0), len(trials))
            out.append(dict(group=group, item=i, value=v, n=d["k"], of=d["n"], share=d["share"], ci_lo=d["ci_lo"], ci_hi=d["ci_hi"]))
    return out


def by_subtype(trials_by_nct, scope_sub, subtypes):
    rows = []
    for s in subtypes:
        ncts = sorted(n for n, ss in scope_sub.items() if s in ss)
        ts = [trials_by_nct[n] for n in ncts]
        rem = [t["nct"] for t in ts if not restrictive(t)]
        rows.append(dict(subtype=s, n_open_eligible_trials=len(ts), n_ecog_le1=sum(t["ecog_ceiling"] in ("0", "1") for t in ts),
                         n_swallow_required=sum(t["swallow"] == "REQUIRED" for t in ts),
                         n_cns_untreated_or_any_excluded=sum(t["cns"] in ("EXCLUDED", "ALLOWED_IF_TREATED_STABLE") for t in ts),
                         n_airway_vessel_excluded=sum(t["airway_vessel"] == "EXCLUDED" for t in ts),
                         n_restrictive=len(ts) - len(rem), n_remaining_after_removal=len(rem),
                         n_remaining_strict_ecog_le2=sum(not restrictive(t, strict=True) for t in ts),
                         median_washout_longest_days=num_summary([int(t["washout_longest_days"]) for t in ts if t["washout_longest_days"] != "NOT_STATED"])["median"],
                         n_washout_stated=sum(t["washout_longest_days"] != "NOT_STATED" for t in ts), remaining_ncts="; ".join(rem)))
    return rows


def informativeness(n_trials, agree, controls_ok, hard_left, rnd, n_comp):
    """Verdict fixed in the pre-registration (section 9). agree = agreement dict of the round used."""
    reasons, items_bad = [], [i for i, d in agree["items"].items() if not d["reliable"]]
    verdict = "INFORMATIVE"
    if n_trials < CFG["MIN_TRIALS"]:
        verdict = "UNINFORMATIVE"
        reasons.append(f"U1: {n_trials} unique in-scope trials with eligibility text coded (minimum {CFG['MIN_TRIALS']})")
    if agree["kappa_ecog_ceiling"] < CFG["KAPPA_MIN"]:
        verdict = "UNINFORMATIVE"
        reasons.append(f"U2: kappa on ecog_ceiling {agree['kappa_ecog_ceiling']:.3f} below {CFG['KAPPA_MIN']} in round {rnd} (a recode is permitted once)")
    if not controls_ok:
        verdict = "UNINFORMATIVE"
        reasons.append(f"U3: a coder got fewer than {CFG['CONTROL_MIN_RIGHT']} of 5 synthetic controls fully right on the primary items in round {rnd}")
    if hard_left:
        verdict = "UNINFORMATIVE"
        reasons.append(f"U4: {hard_left} rows still fail a grounding check after adjudication without a documented GROUNDING_OVERRIDE")
    if n_comp < n_trials:
        reasons.append(f"comparison group smaller than the scope ({n_comp} versus {n_trials}); the comparison is reported as not matched in size")
    if items_bad:
        reasons.append("items below the reliability floor (their quantities are reported as NOT ESTIMATED): " + ", ".join(items_bad))
    return dict(verdict=verdict, reasons=reasons, unreliable_items=items_bad, round=rnd)


# ----------------------------------------------------------------------------------------------
# Sheets
# ----------------------------------------------------------------------------------------------
SHEET_COLS = ["nct", "brief_title", "conditions", "min_age", "max_age", "std_ages", "inclusion_text", "exclusion_text"]


def sheet_row(nct, t):
    return {"nct": nct, **{k: _s(t.get(k)) for k in SHEET_COLS[1:]}}


def write_sheet(path, rows, seed):
    """Shuffled (seeded) blank sheet. Coder columns are empty. The coder sees no group, subtype, drug or sponsor, and cannot tell a real trial from a control."""
    rng = random.Random(seed)
    rows = [dict(r) for r in rows]
    rows.sort(key=lambda r: r["nct"])
    rng.shuffle(rows)
    for i, r in enumerate(rows, 1):
        r["row_id"] = f"R{i:04d}"
        for c in CODER_COLS:
            r[c] = ""
    write_csv(path, rows, ["row_id"] + SHEET_COLS + CODER_COLS)
    return rows


def sfx(rnd):
    return "" if rnd == 1 else f"_round{rnd}"


# ----------------------------------------------------------------------------------------------
# Staged run
# ----------------------------------------------------------------------------------------------
def stage_run(P, outdir, rnd=1, log=print, require_exclude=True, exclude_file=None):
    coding, internal = os.path.join(outdir, "coding"), os.path.join(outdir, "coding", "internal")
    s = sfx(rnd)
    pa, pb = os.path.join(coding, f"practical_coderA{s}.csv"), os.path.join(coding, f"practical_coderB{s}.csv")
    adj_p, final_p = os.path.join(coding, f"practical_adjudication_list{s}.csv"), os.path.join(coding, f"practical_final{s}.csv")
    inp = load_inputs(P)
    scope = sorted(inp["scope_sub"])
    pool = comparison_pool(inp)
    comp = comparison_sample(pool, len(scope))
    key = control_key()
    expected = sorted(scope + comp + list(key))
    if os.path.exists(final_p):
        return final_stage(inp, comp, key, coding, outdir, rnd, log)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        if require_exclude and not git_excluded(CODING_REL, exclude_file):
            log(f"REFUSED: {CODING_REL} is not git-excluded (the coder sheets contain registry text). Add it to .git/info/exclude first.")
            return 1
        missing = [n for n in scope + comp if not has_text(inp["texts"].get(n))]
        if missing:
            log(f"REFUSED: {len(missing)} trials have no local eligibility text, e.g. {missing[:3]}")
            return 1
        rows = [sheet_row(n, inp["texts"][n]) for n in scope + comp] + [sheet_row(c["nct"], c) for c in CONTROLS]
        for who, p in (("A", pa), ("B", pb)):
            if not os.path.exists(p):
                write_sheet(p, rows, CFG["SEED"] + 1000 * rnd + (0 if who == "A" else 1))
        write_csv(os.path.join(coding, f"practical_sheet_template{s}.csv"), [dict(r) for r in rows], SHEET_COLS)
        write_csv(os.path.join(internal, "scope_internal.csv"),
                  [dict(nct=n, group=group_of(n, inp, comp), subtypes="; ".join(sorted(inp["scope_sub"][n]))) for n in scope], ["nct", "group", "subtypes"])
        write_csv(os.path.join(internal, "comparison_sample_internal.csv"), [dict(nct=n) for n in comp], ["nct"])
        json.dump(dict(controls=key, expected_ncts=expected, pool_size=len(pool), seed=CFG["SEED"]), open(os.path.join(internal, "control_key_internal.json"), "w"), indent=1)
        log(f"STAGE 1 (round {rnd}): wrote blank sheets with {len(scope)} scope trials, {len(comp)} comparison trials and {len(key)} synthetic controls "
            f"(shuffled; coder B has a different order). Give each coder ONLY its own file. Fill {', '.join(CODER_COLS)} independently from the text only, then re-run.")
        return 0
    # ---- stage 2
    A, B = read_csv(pa), read_csv(pb)
    ncts = {r["nct"] for r in A}
    if ncts != set(expected) or {r["nct"] for r in B} != set(expected):
        log("STAGE 2: coder files do not hold exactly the expected trials; do not edit the nct column.")
        return 1
    empty = [r["nct"] for r in A + B if not all((r.get(i) or "").strip() for i in ITEMS)]
    if empty:
        log(f"STAGE 2: {len(empty)} coder rows have an empty item; finish coding first (use NOT_STATED where the text is silent).")
        return 0
    bad = [(r["nct"], w, validate_row(r)) for w, rs in (("A", A), ("B", B)) for r in rs]
    bad = [b for b in bad if b[2]]
    if bad:
        write_csv(os.path.join(coding, f"practical_validation_problems{s}.csv"), [dict(nct=a, coder=b, problems="; ".join(c)) for a, b, c in bad])
        log(f"STAGE 2: {len(bad)} coder rows fail validation; first: {bad[0]}. Fix and re-run.")
        return 0
    ctl_rows = {}
    for w, rs in (("A", A), ("B", B)):
        right, detail = score_controls({r["nct"]: r for r in rs if r["nct"] in key}, key)
        ctl_rows[w] = (right, detail)
    ctl_ok = all(ctl_rows[w][0] >= CFG["CONTROL_MIN_RIGHT"] for w in "AB")
    write_csv(os.path.join(coding, f"practical_controls_scored{s}.csv"),
              [dict(coder=w, n_fully_right=ctl_rows[w][0], **d) for w in "AB" for d in ctl_rows[w][1]])
    log(f"STAGE 2 controls (round {rnd}): coder A {ctl_rows['A'][0]}/5, coder B {ctl_rows['B'][0]}/5 fully right on {', '.join(PRIMARY_ITEMS)}")
    if not ctl_ok and rnd < CFG["MAX_ROUND"]:
        log("STAGE 2: control threshold NOT met by at least one coder: that sheet must be recoded (append a dated manual addendum, then re-run stage 1 and 2 with --round 2).")
        return 0
    A = [r for r in A if r["nct"] not in key]
    B = [r for r in B if r["nct"] not in key]
    merged = merge_coders(A, B)
    ag, dis = agreement(merged)
    ag.update(round=rnd, controls_right=dict(A=ctl_rows["A"][0], B=ctl_rows["B"][0]), controls_ok=ctl_ok)
    json.dump(ag, open(os.path.join(coding, f"practical_agreement{s}.json"), "w"), indent=2)
    log(f"STAGE 2: n={ag['n']}; kappa ecog_ceiling {ag['kappa_ecog_ceiling']:.3f}; rows differing on any item {len(dis)}; "
        + ", ".join(f"{i}: {d['pct_exact_agreement']:.2f}" for i, d in ag["items"].items()))
    if ag["kappa_ecog_ceiling"] < CFG["KAPPA_MIN"] and rnd < CFG["MAX_ROUND"]:
        log("STAGE 2: kappa on ecog_ceiling is BELOW the pre-registered minimum: recode once after a dated manual addendum (--round 2); both rounds are reported.")
        return 0
    # grounding checks on the agreed values (coder A values on agreed rows) go to adjudication as well
    reason = {m["nct"]: ["DISAGREEMENT"] for m in dis}
    for m in merged:
        pr = grounding_problems({i: m[i + "_A"] for i in ITEMS}, row_text(inp["texts"].get(m["nct"], {}))) if m["nct"] not in reason else []
        if pr:
            reason.setdefault(m["nct"], []).append("GROUNDING: " + " | ".join(pr))
    if not os.path.exists(adj_p):
        write_csv(adj_p, [dict(m, reason=" ; ".join(reason[m["nct"]]), **{"final_" + c: "" for c in ITEMS}, final_flag="", adjudication_note="")
                          for m in merged if m["nct"] in reason])
    adj = {r["nct"]: r for r in read_csv(adj_p)}
    need = [n for n in reason if not all((adj.get(n) or {}).get("final_" + i, "").strip() for i in ITEMS)]
    if need:
        log(f"STAGE 2: fill the final_* columns for {len(need)} rows in {os.path.basename(adj_p)} (adjudicator uses the written rules only), then re-run.")
        return 0
    fin = []
    for m in merged:
        if m["nct"] in adj:
            a = adj[m["nct"]]
            r = dict(nct=m["nct"], **{i: a["final_" + i].strip() for i in ITEMS}, flag=a["final_flag"].strip(), note=a.get("adjudication_note", ""))
        else:
            r = dict(nct=m["nct"], **{i: m[i + "_A"] for i in ITEMS}, flag=m["flag_A"], note="")
        pr = validate_row(r)
        if pr:
            log(f"STAGE 2: final row {m['nct']} invalid: {pr}")
            return 0
        fin.append(r)
    write_csv(final_p, fin, ["nct"] + ITEMS + ["flag", "note"])
    log(f"STAGE 2: wrote {os.path.basename(final_p)} ({len(fin)} rows)")
    return final_stage(inp, comp, key, coding, outdir, rnd, log)


def final_stage(inp, comp, key, coding, outdir, rnd, log=print):
    s = sfx(rnd)
    fin = {r["nct"]: r for r in read_csv(os.path.join(coding, f"practical_final{s}.csv"))}
    ag = json.load(open(os.path.join(coding, f"practical_agreement{s}.json")))
    scope = sorted(inp["scope_sub"])
    trials = {}
    for n, r in fin.items():
        t = dict(r)
        t["group"] = group_of(n, inp, set(comp))
        t["subtypes"] = "; ".join(sorted(inp["scope_sub"].get(n, [])))
        legs = composite_legs(t)
        t.update(composite_restrictive=restrictive(t), composite_strict_ecog_le2=restrictive(t, strict=True), **legs)
        trials[n] = t
    in_all = [trials[n] for n in scope if n in trials]
    sets = {"IN_SCOPE_ALL": in_all, "IN_SCOPE_TN": [t for t in in_all if t["group"] == "IN_SCOPE_TN"],
            "IN_SCOPE_SB": [t for t in in_all if t["group"] == "IN_SCOPE_SB"], "COMPARISON": [trials[n] for n in comp if n in trials]}
    os.makedirs(outdir, exist_ok=True)
    unreliable = {i for i, d in ag["items"].items() if not d["reliable"]}
    write_csv(os.path.join(outdir, "trial_level_codes.csv"), [t for t in trials.values()],
              ["nct", "group", "subtypes"] + ITEMS + ["flag", "leg_ecog", "leg_swallow", "leg_airway", "composite_restrictive", "composite_strict_ecog_le2", "note"])
    prim, dist = [], []
    for g, ts in sets.items():
        prim += primary_rows(ts, g)
        dist += distributions(ts, g)
    write_csv(os.path.join(outdir, "primary_quantities.csv"), prim)
    write_csv(os.path.join(outdir, "item_distributions.csv"), dist)
    # per subtype
    sub = by_subtype(trials, inp["scope_sub"], inp["subtypes"])
    write_csv(os.path.join(outdir, "composite_by_subtype.csv"), sub)
    # descriptive comparison with the generic oncology phase 1 group (no test)
    pi = {(r["group"], r["quantity"]): r for r in prim}
    cmp_rows = []
    for q in sorted({r["quantity"] for r in prim}):
        a, b = pi.get(("IN_SCOPE_ALL", q)), pi.get(("COMPARISON", q))
        if a and b and a["share"] != "" and b["share"] != "":
            cmp_rows.append(dict(quantity=q, in_scope_share=a["share"], in_scope_k=a["k"], in_scope_n=a["n"], comparison_share=b["share"], comparison_k=b["k"],
                                 comparison_n=b["n"], difference_percentage_points=100 * (a["share"] - b["share"]), note="descriptive; no test; trials are not independent"))
    write_csv(os.path.join(outdir, "comparison_descriptive.csv"), cmp_rows)
    # sensitivities: strict composite, leave-one-leg-out, each coder alone
    sens = []
    for g in ("IN_SCOPE_ALL", "COMPARISON"):
        ts = sets[g]
        sens.append(dict(analysis="primary composite", group=g, **prop(sum(restrictive(t) for t in ts), len(ts))))
        sens.append(dict(analysis="strict composite (ECOG ceiling <= 2)", group=g, **prop(sum(restrictive(t, strict=True) for t in ts), len(ts))))
        for leg in ("leg_ecog", "leg_swallow", "leg_airway"):
            sens.append(dict(analysis=f"composite without {leg}", group=g, **prop(sum(restrictive(t, drop=leg) for t in ts), len(ts))))
    for who in "AB":
        p = os.path.join(coding, f"practical_coder{who}{s}.csv")
        if os.path.exists(p):
            rows = {r["nct"]: {i: (r.get(i) or "").strip() for i in ITEMS} for r in read_csv(p)}
            for g in ("IN_SCOPE_ALL", "COMPARISON"):
                ns = [t["nct"] for t in sets[g]]
                sens.append(dict(analysis=f"primary composite from coder {who} alone", group=g, **prop(sum(restrictive(rows[n]) for n in ns if n in rows), len(ns))))
    write_csv(os.path.join(outdir, "sensitivity.csv"), sens)
    # grounding and consistency
    hard, soft = [], []
    for n, t in trials.items():
        text = row_text(inp["texts"].get(n, {}))
        pr = grounding_problems(t, text)
        if pr and "GROUNDING_OVERRIDE" not in _flags(t):
            hard.append(dict(nct=n, group=t["group"], problems=" | ".join(pr)))
        sf = soft_flags(t, text)
        if sf:
            soft.append(dict(nct=n, group=t["group"], review=" | ".join(sf)))
    write_csv(os.path.join(outdir, "consistency_hard_failures_after_adjudication.csv"), hard, ["nct", "group", "problems"])
    write_csv(os.path.join(outdir, "consistency_soft_review.csv"), soft, ["nct", "group", "review"])
    # controls
    ctl = [dict(control="C1_synthetic_controls", coder=w, detail=f"{ag['controls_right'][w]} of 5 fully right on primary items (need {CFG['CONTROL_MIN_RIGHT']})",
                verdict="PASS" if ag["controls_right"][w] >= CFG["CONTROL_MIN_RIGHT"] else "FAIL") for w in "AB"]
    ctl.append(dict(control="C2_grounding_after_adjudication", coder="final", detail=f"{len(hard)} rows fail a hard grounding check without a documented override", verdict="PASS" if not hard else "FAIL"))
    iv = [t for t in in_all + sets["COMPARISON"] if t["swallow"] == "REQUIRED" and not SWALLOW_RE.search(row_text(inp["texts"].get(t["nct"], {})))
          and "GROUNDING_OVERRIDE" not in _flags(t)]  # POST-FREEZE CORRECTION 2026-12-14: frozen U4 allows a documented override for C3 as for C2
    ctl.append(dict(control="C3_no_swallow_REQUIRED_without_swallow_wording", coder="final", detail=f"{len(iv)} rows", verdict="PASS" if not iv else "FAIL"))
    ctl.append(dict(control="C4_soft_consistency_review", coder="final", detail=f"{len(soft)} rows listed for individual review; no verdict", verdict="REVIEW"))
    write_csv(os.path.join(outdir, "controls.csv"), ctl)
    info = informativeness(len(in_all), ag, ag["controls_ok"], len(hard) + len(iv), rnd, len(sets["COMPARISON"]))
    info.update(n_scope_trials=len(in_all), n_comparison_trials=len(sets["COMPARISON"]), snapshot=SNAPSHOT, unreliable_items=sorted(unreliable),
                disclaimer="Constructed index by a non-clinician; no clinician reviewed any code or table; review required before any use.")
    json.dump(info, open(os.path.join(outdir, "informativeness.json"), "w"), indent=2)
    log(f"STAGE 3: verdict {info['verdict']}; scope trials {len(in_all)}; comparison trials {len(sets['COMPARISON'])}; tables written to {os.path.basename(outdir)}/")
    for r in info["reasons"]:
        log("  - " + r)
    return 0


def do_run(h, rnd):
    if not prereg_hash_ok(h):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_PRACTICAL_ELIGIBILITY.md and appear in notes/PREREG_ATC_PRACTICAL_ELIGIBILITY.sha256.txt")
    if rnd not in (1, 2):
        sys.exit("--round must be 1 or 2")
    return stage_run(Paths(), OUT, rnd)


# ----------------------------------------------------------------------------------------------
# --check (local only; no eligibility text is printed or tabulated, only counts and text lengths)
# ----------------------------------------------------------------------------------------------
def do_check():
    bad = []

    def rep(name, ok, detail=""):
        print(("PASS " if ok else "FAIL ") + name + (" :: " + detail if detail else ""))
        if not ok:
            bad.append(name)
    P = Paths()
    rep("gap-map inputs present", all(os.path.exists(p) for p in (P.list_csv, P.cand_csv, P.elig_csv, P.match_csv, P.text_csv)))
    inp = load_inputs(P)
    scope = sorted(inp["scope_sub"])
    print(f"scope: {len(inp['list_rows'])} trial-by-subtype rows, {len(scope)} unique trials (TN {sum(inp['scope_elig'][n] == 'TN' for n in scope)}, "
          f"SB {sum(inp['scope_elig'][n] == 'SB' for n in scope)}); snapshot {SNAPSHOT}")
    print("  trials per subtype: " + ", ".join(f"{s}={sum(s in ss for ss in inp['scope_sub'].values())}" for s in inp["subtypes"]))
    rep("every scope trial has a candidate status and a final eligibility code", all(n in inp["status"] and n in inp["elig"] for n in scope))
    rep("every scope trial is open (snapshot) and has a FULL or PARTIAL match", all(inp["status"][n] in OPEN_STATUSES and inp["match"].get(n, "NONE") != "NONE" for n in scope))
    rep("every scope trial is coded TN or SB (not CATCHALL) in the final eligibility file", all(inp["elig"][n][0] in ("TN", "SB") and inp["elig"][n][1] != "CATCHALL" for n in scope))
    rep("local eligibility text present for every scope trial (length only)", all(has_text(inp["texts"].get(n)) for n in scope))
    pool = comparison_pool(inp)
    comp = comparison_sample(pool, len(scope))
    print(f"comparison pool (open, matched, TX closed-list X2, not in scope, with text): {len(pool)} unique trials; sample size {len(comp)} (seed {CFG['SEED']})")
    rep("pool at least as large as the scope", len(pool) >= len(scope))
    rep("sample disjoint from scope, all open, all with text", not (set(comp) & set(scope)) and all(inp["status"][n] in OPEN_STATUSES and has_text(inp["texts"].get(n)) for n in comp))
    rep("sample reproducible", comp == comparison_sample(pool, len(scope)))
    rep("control ncts are not real candidates", not any(c["nct"] in inp["status"] or c["nct"] in inp["texts"] for c in CONTROLS))
    rep("each control text is valid and its expected answers pass validation", all(not validate_row(expected_row(c)) for c in CONTROLS))
    rep("expected control answers are grounded in the control text", all(not grounding_problems(c["expected"], row_text(c)) for c in CONTROLS))
    rep("regexes compile", all(isinstance(x, re.Pattern) for x in (SWALLOW_RE, ROUTE_RE, ECOG_RE, CNS_RE, TIME_RE, PRIOR_RE, RECIST_RE, LIFE_RE, AIRWAY_RE)))
    print("INFO coding directory git-excluded: " + str(git_excluded(CODING_REL)) + f" (stage 1 refuses unless true; add {CODING_REL} to .git/info/exclude)")
    print("INFO prereg hash file present: " + str(os.path.exists(PREREG_SHA)))
    print("no eligibility text was printed, tabulated or coded by this check; no network access")
    print("ALL CHECKS PASSED" if not bad else "SOME CHECKS FAILED")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------
# --selftest (synthetic fixtures; no network)
# ----------------------------------------------------------------------------------------------
GROUND_ALL = ("Eastern Cooperative performance status 0-1. Able to swallow oral tablets. Brain metastases. 14 days since prior therapy. "
              "Measurable disease per RECIST. Life expectancy 12 weeks. Prior line of standard therapy. Tracheostomy or airway invasion. Intravenous infusion antibody.")


def _truth(i):
    """Deterministic, valid, grounded item values for synthetic trial number i."""
    ec = ENUM["ecog_ceiling"][i % 5]
    lg = [10, 14, 21, 28][i % 4]
    r = dict(ecog_ceiling=ec, swallow=ENUM["swallow"][(i // 2) % 4], cns=ENUM["cns"][(i // 3) % 4], washout_longest_days=str(lg), washout_shortest_days=str(lg // 2),
             prior_therapy=ENUM["prior_therapy"][i % 3], recist=ENUM["recist"][(i // 2) % 3], life_expectancy_weeks=("NOT_STATED" if i % 3 == 0 else str(8 + i % 9)),
             airway_vessel=ENUM["airway_vessel"][i % 2], flag="AIRWAY" if i % 2 == 0 else "")
    return r


def selftest(outdir):
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)
    # statistics against reference values
    lo, hi = clopper_pearson(0, 10)
    ok("Clopper-Pearson 0/10 upper = 0.3085", lo == 0.0 and abs(hi - 0.3085) < 1e-3)
    lo, hi = clopper_pearson(5, 10)
    ok("Clopper-Pearson 5/10 = (0.1871, 0.8129)", abs(lo - 0.1871) < 1e-3 and abs(hi - 0.8129) < 1e-3)
    ok("Clopper-Pearson n=0 is nan", all(math.isnan(x) for x in clopper_pearson(0, 0)))
    ok("kappa perfect = 1, chance-level about 0", cohen_kappa(list("aabb"), list("aabb")) == 1.0 and abs(cohen_kappa(list("aabb"), list("abab"))) < 1e-9)
    ok("num_summary median and quartiles", num_summary([14, 21, 28, 28]) ["median"] == 24.5 and num_summary([])["n"] == 0)
    # conversions (the manual's rules)
    ok("to_days: week 7, month 30, hours round up", to_days(4, "weeks") == 28 and to_days(2, "month") == 60 and to_days(36, "hours") == 2 and to_days(14, "day") == 14)
    ok("to_weeks: 3 months = 13, 6 months = 26, 90 days = 13, 1 year = 52, 12 weeks = 12", to_weeks(3, "month") == 13 and to_weeks(6, "months") == 26 and to_weeks(90, "day") == 13
       and to_weeks(1, "year") == 52 and to_weeks(12, "week") == 12)
    ok("Karnofsky minimum to ECOG ceiling: 100->0, 90->0, 80->1, 70->1, 60->2, 50->2, 40->3PLUS", [kps_to_ecog_ceiling(k) for k in (100, 90, 80, 70, 60, 50, 40)] == ["0", "0", "1", "1", "2", "2", "3PLUS"])
    # validation
    good = _truth(7)
    ok("valid row passes", not validate_row(good))
    ok("bad enum, bad number, shortest > longest rejected", validate_row(dict(good, swallow="MAYBE")) and validate_row(dict(good, washout_longest_days="abc"))
       and validate_row(dict(good, washout_longest_days="5", washout_shortest_days="9")))
    ok("washout both-or-neither rule", validate_row(dict(good, washout_longest_days="NOT_STATED", washout_shortest_days="7")))
    ok("airway EXCLUDED needs AIRWAY/VESSEL flag and vice versa", validate_row(dict(good, airway_vessel="EXCLUDED", flag="")) and validate_row(dict(good, airway_vessel="NOT_STATED", flag="VESSEL"))
       and not validate_row(dict(good, airway_vessel="EXCLUDED", flag="VESSEL")))
    ok("unknown flag and CNS_REQUIRED rule", validate_row(dict(good, flag="FOO")) and validate_row(dict(good, cns="EXCLUDED", flag="CNS_REQUIRED")))
    ok("GROUNDING_OVERRIDE needs a note", validate_row(dict(good, flag="GROUNDING_OVERRIDE", note="")) and not validate_row(dict(good, flag="GROUNDING_OVERRIDE", note="reason")))
    # grounding
    iv = dict(_truth(0), swallow="REQUIRED", flag="")
    ok("IV-only text: swallow REQUIRED is NOT grounded", any("swallow" in p for p in grounding_problems(iv, row_text(CONTROLS[0]))))
    ok("IV-only text: swallow NOT_APPLICABLE is grounded; REQUIRED is grounded when text says so",
       not any("NOT_APPLICABLE" in p for p in grounding_problems(dict(_truth(0), swallow="NOT_APPLICABLE"), row_text(CONTROLS[0]))) and not any("swallow" in p for p in grounding_problems(iv, row_text(CONTROLS[4]))))
    ok("NOT_STATED everywhere is always grounded", not grounding_problems(CONTROLS[3]["expected"], "any text"))
    ok("soft flags: inability to swallow phrase with swallow NOT_STATED", soft_flags(dict(CONTROLS[3]["expected"]), "Exclusion: Inability to swallow pills.") != [])
    ok("every control's expected values are valid and grounded", all(not validate_row(expected_row(c)) and not grounding_problems(c["expected"], row_text(c)) for c in CONTROLS))
    ok("control key: tube case, NOT_STATED case and IV case present", {c["expected"]["swallow"] for c in CONTROLS} == {"NOT_APPLICABLE", "REQUIRED", "TUBE_ALLOWED", "NOT_STATED"})
    # control scoring
    exp = control_key()
    perfect = {n: dict(e) for n, e in exp.items()}
    ok("controls: perfect coder 5/5", score_controls(perfect, exp)[0] == 5)
    two = {n: dict(e) for n, e in exp.items()}
    two[CONTROLS[0]["nct"]]["swallow"] = "REQUIRED"
    ok("controls: one wrong primary item costs one control (4/5 still passes)", score_controls(two, exp)[0] == 4 >= CFG["CONTROL_MIN_RIGHT"])
    two[CONTROLS[1]["nct"]]["cns"] = "ALLOWED"
    ok("controls: two wrong -> 3/5 fails", score_controls(two, exp)[0] == 3 < CFG["CONTROL_MIN_RIGHT"])
    one_other = {n: dict(e) for n, e in exp.items()}
    one_other[CONTROLS[2]["nct"]]["recist"] = "NO"
    ok("controls: a non-primary item error does not fail the control", score_controls(one_other, exp)[0] == 5)
    # composite
    base = dict(_truth(1), ecog_ceiling="NOT_STATED", swallow="NOT_STATED", airway_vessel="NOT_STATED")
    ok("composite: all NOT_STATED is not restrictive", not restrictive(base))
    ok("composite: ECOG ceiling 1, 0 restrictive; 2 only in the strict variant", restrictive(dict(base, ecog_ceiling="1")) and restrictive(dict(base, ecog_ceiling="0"))
       and not restrictive(dict(base, ecog_ceiling="2")) and restrictive(dict(base, ecog_ceiling="2"), strict=True) and not restrictive(dict(base, ecog_ceiling="3PLUS"), strict=True))
    ok("composite: swallow REQUIRED restrictive; TUBE_ALLOWED and NOT_APPLICABLE are not", restrictive(dict(base, swallow="REQUIRED")) and not restrictive(dict(base, swallow="TUBE_ALLOWED"))
       and not restrictive(dict(base, swallow="NOT_APPLICABLE")))
    ok("composite: airway exclusion restrictive; leave-one-out drops the leg", restrictive(dict(base, airway_vessel="EXCLUDED")) and not restrictive(dict(base, airway_vessel="EXCLUDED"), drop="leg_airway"))
    ok("composite: CNS and washout do not enter", not restrictive(dict(base, cns="EXCLUDED", washout_longest_days="90")))
    # primary quantities and subtype table
    ts = [dict(nct=f"N{i}", **_truth(i)) for i in range(20)]
    pq = {r["quantity"]: r for r in primary_rows(ts, "G")}
    ok("P1 counts ECOG ceiling 0 or 1 over all trials", pq["P1_ecog_ceiling_le1"]["k"] == sum(t["ecog_ceiling"] in ("0", "1") for t in ts) and pq["P1_ecog_ceiling_le1"]["n"] == 20)
    ok("P3 counts EXCLUDED plus ALLOWED_IF_TREATED_STABLE", pq["P3_cns_untreated_or_any_excluded"]["k"] == sum(t["cns"] in ("EXCLUDED", "ALLOWED_IF_TREATED_STABLE") for t in ts))
    ok("P4 median reported among stated", "median" in pq["P4_washout_longest_days"]["note"] and pq["P4_washout_longest_days"]["n_stated"] == 20)
    scope_sub = {t["nct"]: ({"SA"} if i < 12 else {"SA", "SB"} if i < 14 else {"SB"}) for i, t in enumerate(ts)}
    tb = {t["nct"]: t for t in ts}
    st = {r["subtype"]: r for r in by_subtype(tb, scope_sub, ["SA", "SB", "SC"])}
    ok("subtype table: trials counted under every subtype, remaining = not restrictive, empty subtype is zero",
       st["SA"]["n_open_eligible_trials"] == 14 and st["SB"]["n_open_eligible_trials"] == 8 and st["SC"]["n_open_eligible_trials"] == 0
       and st["SA"]["n_remaining_after_removal"] == sum(not restrictive(tb[n]) for n, ss in scope_sub.items() if "SA" in ss))
    # informativeness
    fake = dict(items={i: dict(reliable=True) for i in ITEMS}, kappa_ecog_ceiling=0.9)
    ok("verdict INFORMATIVE when all pass", informativeness(70, fake, True, 0, 1, 70)["verdict"] == "INFORMATIVE")
    ok("verdict UNINFORMATIVE: fewer than 30 trials", informativeness(29, fake, True, 0, 1, 29)["verdict"] == "UNINFORMATIVE")
    ok("verdict UNINFORMATIVE: kappa below 0.60", informativeness(70, dict(fake, kappa_ecog_ceiling=0.59), True, 0, 2, 70)["verdict"] == "UNINFORMATIVE")
    ok("verdict UNINFORMATIVE: controls fail", informativeness(70, fake, False, 0, 2, 70)["verdict"] == "UNINFORMATIVE")
    ok("verdict UNINFORMATIVE: grounding failures left", informativeness(70, fake, True, 2, 1, 70)["verdict"] == "UNINFORMATIVE")
    ok("an unreliable item is named", "swallow" in informativeness(70, dict(fake, items=dict(fake["items"], swallow=dict(reliable=False))), True, 0, 1, 70)["unreliable_items"])
    # git exclude, hash gate
    os.makedirs(outdir, exist_ok=True)
    ex = os.path.join(outdir, "exclude")
    open(ex, "w").write("# c\nresults/other/\n/" + CODING_REL.rstrip("/") + "/\n")
    ok("git-exclude detection", git_excluded(CODING_REL, ex) and not git_excluded("results/nothing/", ex) and not git_excluded(CODING_REL, os.path.join(outdir, "nofile")))
    pm, ps = os.path.join(outdir, "p.md"), os.path.join(outdir, "p.sha256.txt")
    open(pm, "w").write("draft")
    hh = sha256_file(pm)
    open(ps, "w").write(hh + "  p.md\n")
    ok("hash gate accepts the right hash, rejects wrong, empty and missing", prereg_hash_ok(hh, pm, ps) and not prereg_hash_ok("0" * 64, pm, ps) and not prereg_hash_ok("", pm, ps)
       and not prereg_hash_ok(hh, pm, os.path.join(outdir, "none")))
    # ------------- end to end on synthetic gap-map files
    fx = os.path.join(outdir, "fx")
    nS, nP = 36, 60
    scope = [f"NCT0100{i:04d}" for i in range(nS)]
    pool = [f"NCT0200{i:04d}" for i in range(nP)]
    closed = [f"NCT0300{i:04d}" for i in range(5)]
    subs = ["S01_A", "S02_B", "S03_C"]
    write_csv(os.path.join(fx, "list.csv"), [dict(subtype=subs[i % 3], nct=n, eligibility_code=("TN" if i % 5 == 0 else "SB")) for i, n in enumerate(scope)]
              + [dict(subtype="S01_A", nct=scope[0], eligibility_code="TN")], ["subtype", "nct", "eligibility_code"])
    write_csv(os.path.join(fx, "cand.csv"), [dict(subtype="S01_A", nct=n, status="RECRUITING") for n in scope + pool[:50]] + [dict(subtype="S01_A", nct=n, status="COMPLETED") for n in closed + pool[50:]],
              ["subtype", "nct", "status"])
    write_csv(os.path.join(fx, "elig.csv"), [dict(nct=n, code="SB", flag="") for n in scope] + [dict(nct=n, code="TX", flag="X2_CLOSED_LIST") for n in pool] + [dict(nct=n, code="TX", flag="X2_CLOSED_LIST") for n in closed],
              ["nct", "code", "flag"])
    write_csv(os.path.join(fx, "match.csv"), [dict(nct=n, subtype="S01_A", code="FULL", flag="") for n in scope + pool + closed], ["nct", "subtype", "code", "flag"])
    write_csv(os.path.join(fx, "text.csv"), [dict(nct=n, brief_title="Synthetic", conditions="Solid Tumor", min_age="18 Years", max_age="", std_ages="ADULT", inclusion_text=GROUND_ALL, exclusion_text="None")
                                             for n in scope + pool + closed], ["nct", "brief_title", "conditions", "min_age", "max_age", "std_ages", "inclusion_text", "exclusion_text"])
    P = Paths(os.path.join(fx, "list.csv"), os.path.join(fx, "cand.csv"), os.path.join(fx, "elig.csv"), os.path.join(fx, "match.csv"), os.path.join(fx, "text.csv"))
    inp = load_inputs(P)
    ok("scope has unique trials, pool excludes closed, scope and TX non-closed-list", len(inp["scope_sub"]) == nS and comparison_pool(inp) == sorted(pool[:50]))
    cs = comparison_sample(comparison_pool(inp), nS)
    ok("comparison sample: right size, disjoint, deterministic, seed-dependent", len(cs) == nS and not set(cs) & set(scope) and cs == comparison_sample(comparison_pool(inp), nS)
       and cs != comparison_sample(comparison_pool(inp), nS, seed=1))
    od = os.path.join(outdir, "run")
    logs = []
    lg = logs.append
    ok("stage 1 refuses when the coding directory is not git-excluded", stage_run(P, od, 1, lg, True, os.path.join(outdir, "nofile")) == 1)
    ok("stage 1 writes blank sheets", stage_run(P, od, 1, lg, False) == 0 and os.path.exists(os.path.join(od, "coding", "practical_coderA.csv")))
    cA, cB = read_csv(os.path.join(od, "coding", "practical_coderA.csv")), read_csv(os.path.join(od, "coding", "practical_coderB.csv"))
    ok("sheet holds scope + comparison + 5 controls; coder columns blank; coders have different orders", len(cA) == nS + nS + 5 and all(not r[c] for r in cA for c in CODER_COLS)
       and [r["nct"] for r in cA] != [r["nct"] for r in cB] and set(r["nct"] for r in cA) == set(r["nct"] for r in cB))
    ok("sheet carries no group, subtype or control marker", set(cA[0].keys()) == set(["row_id"] + SHEET_COLS + CODER_COLS))
    kj = json.load(open(os.path.join(od, "coding", "internal", "control_key_internal.json")))
    ok("internal key lists the controls and the expected ncts", set(kj["controls"]) == {c["nct"] for c in CONTROLS} and len(kj["expected_ncts"]) == nS + nS + 5)
    ok("stage 1 is deterministic", write_sheet(os.path.join(outdir, "t1.csv"), [dict(nct=n) for n in scope], 5) == write_sheet(os.path.join(outdir, "t2.csv"), [dict(nct=n) for n in scope], 5))
    idx = {n: i for i, n in enumerate(sorted(scope + cs))}

    def fill(rows, who):
        for r in rows:
            n = r["nct"]
            if n in exp:
                v = expected_row(dict(expected=exp[n]))
                if who == "B" and n == CONTROLS[0]["nct"]:
                    v["swallow"] = "REQUIRED"            # B misses one control: 4/5 passes
            else:
                v = _truth(idx[n])
                if who == "B" and idx[n] % 7 == 0:
                    v["swallow"] = "NOT_STATED" if v["swallow"] != "NOT_STATED" else "REQUIRED"
            for c in ITEMS + ["flag"]:
                r[c] = v.get(c, "")
            r["note"] = ""
        return rows
    ok("stage 2 stops on empty coder rows", stage_run(P, od, 1, lg, False) == 0 and "empty" in logs[-1])
    write_csv(os.path.join(od, "coding", "practical_coderA.csv"), fill(cA, "A"), ["row_id"] + SHEET_COLS + CODER_COLS)
    write_csv(os.path.join(od, "coding", "practical_coderB.csv"), fill(cB, "B"), ["row_id"] + SHEET_COLS + CODER_COLS)
    ok("stage 2 writes the adjudication list and waits", stage_run(P, od, 1, lg, False) == 0 and os.path.exists(os.path.join(od, "coding", "practical_adjudication_list.csv")))
    ag = json.load(open(os.path.join(od, "coding", "practical_agreement.json")))
    ok("agreement: controls scored 5 and 4, controls removed before agreement", ag["controls_right"] == dict(A=5, B=4) and ag["n"] == nS * 2 and ag["controls_ok"])
    adj = read_csv(os.path.join(od, "coding", "practical_adjudication_list.csv"))
    ok("adjudication list = rows where B differs from A (every 7th trial, swallow differs)", len(adj) == len([i for i in range(nS * 2) if i % 7 == 0]))
    for r in adj:
        t = _truth(idx[r["nct"]])
        for i in ITEMS:
            r["final_" + i] = t[i]
        r["final_flag"], r["adjudication_note"] = t["flag"], "synthetic"
    write_csv(os.path.join(od, "coding", "practical_adjudication_list.csv"), adj)
    ok("stage 3 runs end to end", stage_run(P, od, 1, lg, False) == 0 and os.path.exists(os.path.join(od, "informativeness.json")))
    info = json.load(open(os.path.join(od, "informativeness.json")))
    ok("verdict INFORMATIVE on the synthetic run", info["verdict"] == "INFORMATIVE" and info["n_scope_trials"] == nS and info["n_comparison_trials"] == nS)
    tl = {r["nct"]: r for r in read_csv(os.path.join(od, "trial_level_codes.csv"))}
    ok("final codes equal the truth for all trials; controls absent", all(tuple(tl[n][i] for i in ITEMS) == tuple(_truth(idx[n])[i] for i in ITEMS) for n in scope + cs) and not any(c["nct"] in tl for c in CONTROLS))
    subt = {r["subtype"]: r for r in read_csv(os.path.join(od, "composite_by_subtype.csv"))}
    exp_rem = {s: sum(not restrictive(_truth(idx[n])) for n, ss in inp["scope_sub"].items() if s in ss) for s in subs}
    ok("per-subtype remaining count matches an independent recount", all(int(subt[s]["n_remaining_after_removal"]) == exp_rem[s] for s in subs))
    pqf = {(r["group"], r["quantity"]): r for r in read_csv(os.path.join(od, "primary_quantities.csv"))}
    ok("primary composite count matches an independent recount", int(pqf[("IN_SCOPE_ALL", "P5_composite_restrictive")]["k"]) == sum(restrictive(_truth(idx[n])) for n in scope))
    ok("all output tables present", all(os.path.exists(os.path.join(od, f)) for f in ("primary_quantities.csv", "item_distributions.csv", "composite_by_subtype.csv",
                                                                                      "comparison_descriptive.csv", "sensitivity.csv", "controls.csv", "consistency_soft_review.csv",
                                                                                      "consistency_hard_failures_after_adjudication.csv")))
    ctl = read_csv(os.path.join(od, "controls.csv"))
    ok("controls table: C1 PASS for both coders, C2 and C3 PASS", all(r["verdict"] == "PASS" for r in ctl if r["control"].startswith(("C1", "C2", "C3"))))
    # a coder failing the controls forces a recode (round 1) and is reported
    od2 = os.path.join(outdir, "run2")
    stage_run(P, od2, 1, lg, False)
    a2, b2 = read_csv(os.path.join(od2, "coding", "practical_coderA.csv")), read_csv(os.path.join(od2, "coding", "practical_coderB.csv"))
    a2, b2 = fill(a2, "A"), fill(b2, "B")
    for r in b2:
        if r["nct"] in (CONTROLS[0]["nct"], CONTROLS[1]["nct"]):
            r["cns"] = "ALLOWED" if r["cns"] != "ALLOWED" else "EXCLUDED"
    write_csv(os.path.join(od2, "coding", "practical_coderA.csv"), a2, ["row_id"] + SHEET_COLS + CODER_COLS)
    write_csv(os.path.join(od2, "coding", "practical_coderB.csv"), b2, ["row_id"] + SHEET_COLS + CODER_COLS)
    stage_run(P, od2, 1, lg, False)
    ok("controls failing in round 1 stop the run and request a recode", "NOT met" in logs[-1] and not os.path.exists(os.path.join(od2, "coding", "practical_agreement.json")))
    # a trial with no text blocks stage 1
    inp_bad = os.path.join(fx, "text_bad.csv")
    write_csv(inp_bad, [dict(nct=n, brief_title="", conditions="", min_age="", max_age="", std_ages="", inclusion_text="", exclusion_text="") for n in scope], ["nct", "brief_title", "conditions", "min_age", "max_age", "std_ages", "inclusion_text", "exclusion_text"])
    Pb = Paths(P.list_csv, P.cand_csv, P.elig_csv, P.match_csv, inp_bad)
    ok("stage 1 refuses when text is missing", stage_run(Pb, os.path.join(outdir, "run3"), 1, lg, False) == 1)
    ok("self-test did not write into the results directory", not os.path.abspath(outdir).startswith(OUT))
    print("ALL SELFTESTS PASSED" if not fails else f"{len(fails)} SELFTEST(S) FAILED: {fails}")
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", nargs="?", const="", metavar="DIR")
    g.add_argument("--check", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--prereg-sha256")
    ap.add_argument("--round", type=int, default=1)
    a = ap.parse_args()
    if a.selftest is not None:
        d = a.selftest or tempfile.mkdtemp(prefix="atcpractical_build_selftest_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("self-test must not write into the results directory")
        sys.exit(selftest(d))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256, a.round))


if __name__ == "__main__":
    main()
