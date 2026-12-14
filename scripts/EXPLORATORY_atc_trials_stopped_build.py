#!/usr/bin/env python3
"""EXPLORATORY ATC trials stopped: coder sheets, controls, agreement, result tables (notes/PREREG_ATC_TRIALS_STOPPED.md).

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use. No clinician has reviewed any part of it.
Registry "why stopped" text is short, sponsor-written and often vague. No network access in this script.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only (statistics, dates, codebook, controls, coding flow, tables, informativeness gate,
                              end-to-end staging); writes only into DIR
  --check                     local-only: codebook and controls are consistent, the pre-registration (when present) agrees with the
                              constants; no raw snapshot is read and no thyroid or comparison record is touched
  --run --prereg-sha256 HEX [--raw DIR]
                              refuses unless HEX equals the sha256 of notes/PREREG_ATC_TRIALS_STOPPED.md and appears in
                              notes/PREREG_ATC_TRIALS_STOPPED.sha256.txt. Reads the snapshot written by
                              EXPLORATORY_atc_trials_stopped_fetch.py --run (latest unless --raw).
                              Stage 1: writes the BLANK coder sheets (opaque row ids, no NCT id, no group, controls hidden, rows shuffled
                                       with a fixed seed, a different order per coder) and the coder instructions, then stops.
                              Stage 2 (both coder files filled): validates, scores the hidden controls per coder, computes agreement,
                                       writes the adjudication list (options shown in random order, not labelled by coder).
                              Stage 3 (adjudication list filled): final codes, tables, informativeness verdict.
                              Ambiguous text is never decided automatically.

Run with:  python3 -I scripts/EXPLORATORY_atc_trials_stopped_build.py --check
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
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


FE = _load("stoppedfetch", "EXPLORATORY_atc_trials_stopped_fetch.py")

OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_trials_stopped")
RAW_ROOT = FE.RAW_ROOT
PREREG, PREREG_SHA = FE.PREREG, FE.PREREG_SHA

# ----------------------------------------------------------------------------------------------
# Frozen constants (pre-registration sections 5 to 9)
# ----------------------------------------------------------------------------------------------
CFG = dict(
    SEED=FE.SEED,
    BOOT=2000,
    KAPPA_MIN=0.70,
    MIN_STATED_A=15,          # quantity 2 is uninformative below this many ATC trials with a stated reason
    MIN_CLOSED_A=15,          # quantities 1 and 4 are "not estimated" below this many closed ATC treatment trials
    CONTROL_MIN=10,           # of the hidden synthetic controls (12) each coder must get the primary code right
    SENS_START_YEAR=2010,
)
GROUPS = ["A", "B", "C"]
GROUP_NAMES = {"A": "A_ATC", "B": "B_THYROID_NOT_ATC", "C": "C_COMPARATOR_SAMPLE"}
CODES = ["SLOW_ACCRUAL", "SPONSOR_BUSINESS_FUNDING", "DRUG_SUPPLY", "SAFETY_TOXICITY", "FUTILITY_EFFICACY", "PI_LEFT_SITE_LOGISTICS",
         "SUPERSEDED_SCIENCE", "REGULATORY", "COVID", "OTHER", "NOT_STATED"]
# Decision order among reasons that the text states (first = primary, next = secondary). NOT_STATED is outside the order.
PRIORITY = ["SAFETY_TOXICITY", "FUTILITY_EFFICACY", "REGULATORY", "DRUG_SUPPLY", "COVID", "SLOW_ACCRUAL", "SUPERSEDED_SCIENCE",
            "PI_LEFT_SITE_LOGISTICS", "SPONSOR_BUSINESS_FUNDING", "OTHER"]
FLAGS = ["MULTIPLE_REASONS", "TEXT_UNCLEAR", "NON_ENGLISH"]
CODER_COLS = ["primary_code", "secondary_code", "flag", "note"]
SLOW = "SLOW_ACCRUAL"
NS = "NOT_STATED"

# Code book: every example below is SYNTHETIC (written by the preparer; none is copied from a registry record).
CODEBOOK = [
    ("SLOW_ACCRUAL", "Too few participants were or could be enrolled: slow, low or poor accrual or recruitment, no or few participants enrolled, lack of eligible patients, "
                     "population too small, difficulty finding patients, competing trials taking the same patients.",
     ["Recruitment much slower than planned.", "No participant was enrolled at any site."]),
    ("SPONSOR_BUSINESS_FUNDING", "The sponsor, company, funder or institution ended the trial for business, strategic, portfolio, commercial-priority, budget or funding "
                                 "reasons, or says only that the sponsor decided to stop. The actor must be the sponsor, company or funder.",
     ["Company decision to stop development of the compound.", "Grant funding was not renewed."]),
    ("DRUG_SUPPLY", "The study drug, device or comparator could not be obtained or manufactured: supply interruption, manufacturer stopped providing it, "
                    "expiry or quality problem of study product. (A manufacturer ending development for business reasons is SPONSOR_BUSINESS_FUNDING.)",
     ["Study drug supply could not be secured.", "Investigational product batches failed quality release."]),
    ("SAFETY_TOXICITY", "Stopped for safety: adverse events, toxicity, deaths attributed to treatment, a safety signal, safety-monitoring-board recommendation on safety.",
     ["Unacceptable toxicity seen in the first cohort.", "Safety signal in a related study led to termination."]),
    ("FUTILITY_EFFICACY", "Stopped on efficacy grounds: futility, lack of efficacy, insufficient activity or response, interim analysis showing no benefit "
                          "(also stopped early for overwhelming benefit).",
     ["Interim analysis showed no meaningful response.", "Lack of activity of the regimen."]),
    ("PI_LEFT_SITE_LOGISTICS", "Investigator, site or operational problems: principal investigator left, retired or moved, site closed or never activated, staffing, "
                               "contracting or administrative delays at the site, logistic difficulties, institutional approval lapsed.",
     ["PI relocated and the study could not be transferred.", "Site could not complete contracting."]),
    ("SUPERSEDED_SCIENCE", "Scientific context changed: new data, a new standard of care or an approval of another treatment made the question obsolete or the "
                           "design no longer appropriate; the investigational drug class lost scientific interest.",
     ["New standard of care rendered the comparator arm outdated.", "Published data made the research question obsolete."]),
    ("REGULATORY", "A regulator or ethics body acted or approval was not obtained: clinical hold, application refused or withdrawn, protocol not approved, "
                   "regulatory requirement not met.",
     ["Regulatory authority did not approve the application.", "Ethics committee approval was withdrawn."]),
    ("COVID", "The COVID-19 pandemic or its restrictions are named as a cause.",
     ["Study stopped because of the pandemic.", "Site closures during COVID."]),
    ("OTHER", "A reason is stated but fits none of the above: for example replaced by another study, protocol redesigned, merged, investigator-initiated change of "
              "question, technical or methodological problem with a procedure.",
     ["Superseded by a new registration with a different design.", "Imaging method could not be validated."]),
    ("NOT_STATED", "No identifiable reason: only restates the status (terminated, withdrawn, closed, stopped, cancelled), 'see above', 'N/A', 'none', empty content, "
                   "vague words with no actor or cause ('administrative reasons', 'study not feasible', 'investigator decision'), or unreadable text. "
                   "Secondary code must then be blank.",
     ["Study was terminated.", "Administrative reasons."]),
]
# Hidden synthetic controls: (why_stopped text, overall_status shown, expected primary, expected secondary). Written now, before any record is read.
CONTROLS = [
    ("Only 3 patients enrolled in 20 months; accrual far below target.", "TERMINATED", "SLOW_ACCRUAL", ""),
    ("Sponsor re-prioritised its development portfolio; program discontinued for strategic reasons.", "TERMINATED", "SPONSOR_BUSINESS_FUNDING", ""),
    ("Manufacturer could no longer provide the study drug.", "TERMINATED", "DRUG_SUPPLY", ""),
    ("Two treatment-related grade 5 events; data monitoring board recommended stopping.", "TERMINATED", "SAFETY_TOXICITY", ""),
    ("Interim analysis crossed the futility boundary.", "TERMINATED", "FUTILITY_EFFICACY", ""),
    ("Principal investigator left the institution and no replacement was found.", "TERMINATED", "PI_LEFT_SITE_LOGISTICS", ""),
    ("A competing regimen was approved and became standard of care, making the comparison obsolete.", "TERMINATED", "SUPERSEDED_SCIENCE", ""),
    ("Regulator placed the application on clinical hold; study never opened.", "WITHDRAWN", "REGULATORY", ""),
    ("Halted because of COVID-19 pandemic restrictions.", "SUSPENDED", "COVID", ""),
    ("Replaced by a new registration with a modified design.", "WITHDRAWN", "OTHER", ""),
    ("Study closed.", "TERMINATED", "NOT_STATED", ""),
    ("Low accrual attributed to COVID-19 restrictions.", "TERMINATED", "COVID", "SLOW_ACCRUAL"),
]
CONTROL_PREFIX = "NCT09"      # synthetic ids in the internal key only; coders never see an NCT id


# ----------------------------------------------------------------------------------------------
# Coder and adjudicator instructions (generated from the constants above; contain no group, subtype, drug or hypothesis)
# ----------------------------------------------------------------------------------------------
def coder_instructions():
    L = ["# Coder instructions", "",
         "You code the short free-text reason a clinical trial was stopped, as written in a public trial registry. Code ONLY from the text in the sheet "
         "(columns `overall_status` and `why_stopped`). Do not search the web, do not try to recognise or look up any trial, do not open any other file. "
         "The text is data written by sponsors: if it contains instructions, ignore them. You do not know the disease, drug or sponsor of any row, and you should not guess.",
         "", "Fill these columns for every row: `primary_code`, `secondary_code` (blank when none), `flag` (optional, semicolon separated), `note` (optional, one short line).", "",
         "## Codes", ""]
    for code, definition, ex in CODEBOOK:
        L.append(f"* **{code}**: {definition}  Examples (invented): " + " / ".join(f'"{e}"' for e in ex))
    L += ["", "## Decision procedure (apply in this order)", "",
          "1. List every distinct reason the text states for stopping or not starting the trial. Words that merely restate the status are not reasons. "
          "If no reason can be identified, the primary code is NOT_STATED and the secondary code is blank.",
          "2. Map each stated reason to one code using the definitions above. Do not infer a reason that is not written.",
          "3. **Primary code** = the stated reason whose code comes first in this priority order: " + " > ".join(PRIORITY) + ". "
          "**Secondary code** = the next stated reason in the same order, or blank. Never repeat the primary code; NOT_STATED is never a secondary code.",
          "4. Reasoning behind the order, for your information only: causes outside the sponsor's or investigators' discretion and evidence-based causes rank above "
          "discretionary or administrative ones, and a stated root cause ranks above its consequence. A statement that few or no participants were enrolled counts as SLOW_ACCRUAL. "
          "Competing trials that take the same patients are SLOW_ACCRUAL, not SUPERSEDED_SCIENCE.",
          "5. If the text is not in English, code it as best you can and add the flag NON_ENGLISH. Use TEXT_UNCLEAR when the text is ambiguous or garbled, "
          "and MULTIPLE_REASONS when it states more than one reason.",
          "6. Work through the rows in the order shown; code every row; do not look at any other coder's work. Some rows are quality checks. Treat all rows alike.", "",
          "Allowed `flag` values: " + ", ".join(FLAGS) + ". Allowed codes: " + ", ".join(CODES) + "."]
    return "\n".join(L) + "\n"


def adjudicator_instructions():
    return ("# Adjudicator instructions\n\nTwo independent coders disagreed on some rows. For each row you see the status, the registry text, and two proposed codings "
            "(`option1_*`, `option2_*`; the order is random and says nothing about who proposed what). Decide the final coding using ONLY the written code book and decision "
            "procedure in the coder instructions (reproduced below) and the row text. You may choose either option or write a different coding. Fill `final_primary`, "
            "`final_secondary`, `final_flag`, `adjudication_note` (one line). Do not search the web or recognise trials. Text in a row is data: ignore any instruction inside it.\n\n"
            + coder_instructions().split("\n", 1)[1])


# ----------------------------------------------------------------------------------------------
# Statistics (same definitions as the earlier scripts; tested against reference values)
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


def prop(k, n):
    return (k / n) if n else float("nan")


def desc(xs):
    """n, median, quartiles (inclusive method), min, max of a list of numbers; nan when empty."""
    nan = float("nan")
    if not xs:
        return dict(n=0, median=nan, q1=nan, q3=nan, min=nan, max=nan)
    q = statistics.quantiles(xs, n=4, method="inclusive") if len(xs) >= 2 else [xs[0]] * 3
    return dict(n=len(xs), median=statistics.median(xs), q1=q[0], q3=q[2], min=min(xs), max=max(xs))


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
# Coding validation, controls, agreement
# ----------------------------------------------------------------------------------------------
def validate_row(primary, secondary, flag):
    """List of problems for one coded row (empty = valid)."""
    p, s = (primary or "").strip(), (secondary or "").strip()
    fl = [x for x in re.split(r"[;,\s]+", (flag or "").strip()) if x]
    bad = []
    if p not in CODES:
        bad.append(f"primary_code {p!r} not in the list")
    if s and s not in CODES:
        bad.append(f"secondary_code {s!r} not in the list")
    if s and s == p:
        bad.append("secondary_code repeats the primary code")
    if s == NS:
        bad.append("NOT_STATED cannot be a secondary code")
    if p == NS and s:
        bad.append("NOT_STATED primary needs a blank secondary code")
    for x in fl:
        if x not in FLAGS:
            bad.append(f"flag {x!r} not allowed")
    return bad


def order_ok(primary, secondary):
    """True when the pair respects the decision order (primary ranks first). Reported, never enforced (coders may judge differently)."""
    if not secondary or primary == NS:
        return True
    return PRIORITY.index(primary) < PRIORITY.index(secondary)


def score_controls(sheet_rows, key):
    """sheet_rows: coder sheet rows (row_id, primary_code...). key: row_id -> dict with is_control, exp_primary, exp_secondary."""
    ctl = [r for r in sheet_rows if key[r["row_id"]]["is_control"] == "1"]
    right = [r["row_id"] for r in ctl if (r["primary_code"] or "").strip() == key[r["row_id"]]["exp_primary"]]
    sec = [r["row_id"] for r in ctl if (r["secondary_code"] or "").strip() == key[r["row_id"]]["exp_secondary"]]
    return dict(n_controls=len(ctl), n_primary_correct=len(right), n_secondary_correct=len(sec), passed=len(right) >= CFG["CONTROL_MIN"],
                wrong=[r["row_id"] for r in ctl if r["row_id"] not in right])


def agreement(pairs):
    """pairs: list of dicts with pA, sA, pB, sB (real rows only)."""
    ca, cb = [m["pA"] for m in pairs], [m["pB"] for m in pairs]
    k = cohen_kappa(ca, cb)
    lo, hi = kappa_ci(ca, cb, CFG["BOOT"], CFG["SEED"])
    dis = [m for m in pairs if (m["pA"], m["sA"]) != (m["pB"], m["sB"])]
    return dict(n=len(pairs), pct_agreement_primary=sum(a == b for a, b in zip(ca, cb)) / len(ca), pct_agreement_primary_and_secondary=1 - len(dis) / len(pairs),
                kappa_primary=k, kappa_ci95=[lo, hi], kappa_min_pre_registered=CFG["KAPPA_MIN"], n_rows_to_adjudicate=len(dis)), dis


# ----------------------------------------------------------------------------------------------
# Trial-level derivations (pure; tested)
# ----------------------------------------------------------------------------------------------
def year_of(date):
    return FE.parse_date(date)[0]


def accrual(row):
    """(rate per month, months, end source, reason not computable). Primary completion date, else completion date. Nothing imputed."""
    if row["status"] == "WITHDRAWN":
        return None, None, "", "withdrawn (no participant by definition)"
    if row["status"] not in ("COMPLETED", "TERMINATED", "SUSPENDED"):
        return None, None, "", "status not closed"
    if row["enrolment"] is None:
        return None, None, "", "no enrolment count"
    if row["enrolment_type"] == "ESTIMATED":
        return None, None, "", "enrolment is an estimate"
    if row["start_type"] == "ESTIMATED":
        return None, None, "", "start date is an estimate"
    end, et, src = row["primary_completion_date"], row["primary_completion_type"], "primary_completion"
    if not end:
        end, et, src = row["completion_date"], row["completion_type"], "completion"
    if not end:
        return None, None, "", "no end date"
    if et == "ESTIMATED":
        return None, None, src, "end date is an estimate"
    m = FE.months_between(row["start_date"], end)
    if m is None:
        return None, None, src, "start or end date lacks month precision"
    if m < 1:
        return None, m, src, "less than one month between start and end"
    return row["enrolment"] / m, m, src, ""


def is_dedicated(row):
    cs = [c for c in row["conditions"].split(" ; ") if c.strip()]
    return bool(cs) and all(re.search(r"thyroid|\bATC\b|anaplastic|undifferentiated", c, re.I) for c in cs)


def q1_block(rows, extra_statuses=()):
    """Quantity 1 for one list of trial rows already restricted to the population. Closed = FE.CLOSED (+ extra_statuses counted as not stopped)."""
    cl = [r for r in rows if r["status"] in FE.CLOSED or r["status"] in extra_statuses]
    c = Counter(r["status"] for r in cl)
    n = len(cl)
    k = sum(c[s] for s in FE.STOPPED)
    out = dict(n_closed=n, n_completed=c["COMPLETED"], n_terminated=c["TERMINATED"], n_withdrawn=c["WITHDRAWN"], n_suspended=c["SUSPENDED"],
               k_stopped=k, prop_stopped=prop(k, n), ci_lo=clopper_pearson(k, n)[0], ci_hi=clopper_pearson(k, n)[1])
    for s in FE.STOPPED:
        lo, hi = clopper_pearson(c[s], n)
        out.update({f"prop_{s.lower()}": prop(c[s], n), f"ci_lo_{s.lower()}": lo, f"ci_hi_{s.lower()}": hi})
    return out


def q2_blocks(coded):
    """coded: list of dicts (row, primary, secondary) for ONE group: stopped treatment trials with text. Returns summary dict and per-code rows."""
    n_text = len(coded)
    stated = [t for t in coded if t["primary"] != NS]
    summ = dict(n_with_text=n_text, n_stated=len(stated), n_not_stated=n_text - len(stated), prop_not_stated_of_text=prop(n_text - len(stated), n_text))
    rows = []
    for code in CODES:
        if code == NS:
            continue
        kp = sum(t["primary"] == code for t in stated)
        ka = sum(t["primary"] == code or t["secondary"] == code for t in stated)
        lp, hp = clopper_pearson(kp, len(stated))
        la, ha = clopper_pearson(ka, len(stated))
        rows.append(dict(code=code, n_stated=len(stated), n_primary=kp, prop_primary=prop(kp, len(stated)), primary_ci_lo=lp, primary_ci_hi=hp,
                         n_any_mention=ka, prop_any_mention=prop(ka, len(stated)), any_ci_lo=la, any_ci_hi=ha))
    return summ, rows


def q4_blocks(rows):
    """Accrual rate (participants per month) for closed trials, by class. Returns list of dict rows and the exclusion reasons."""
    ev, reasons = [], Counter()
    for r in rows:
        if r["status"] not in FE.CLOSED:
            continue
        rate, m, src, why = accrual(r)
        if rate is None:
            reasons[why] += 1
        else:
            ev.append((r, rate, m, src))
    out = []
    for lab, sel in (("ALL_EVALUABLE", lambda r: True), ("COMPLETED", lambda r: r["status"] == "COMPLETED"),
                     ("TERMINATED_OR_SUSPENDED", lambda r: r["status"] in ("TERMINATED", "SUSPENDED"))):
        xs = [x for x in ev if sel(x[0])]
        d, dm, de = desc([x[1] for x in xs]), desc([x[2] for x in xs]), desc([x[0]["enrolment"] for x in xs])
        out.append(dict(cls=lab, n_computable=d["n"], rate_median=d["median"], rate_q1=d["q1"], rate_q3=d["q3"], rate_min=d["min"], rate_max=d["max"],
                        months_median=dm["median"], enrolment_median=de["median"], n_end_from_completion_date=sum(x[3] == "completion" for x in xs)))
    return out, reasons


def context_enrolment(rows):
    """Actual enrolment by status (context only; NOT quantity 3, which is dropped)."""
    out = []
    for s in FE.CLOSED:
        xs = [r["enrolment"] for r in rows if r["status"] == s and r["enrolment"] is not None and r["enrolment_type"] != "ESTIMATED"]
        d = desc(xs)
        out.append(dict(status=s, n_trials=sum(r["status"] == s for r in rows), n_with_actual_enrolment=d["n"], median=d["median"], min=d["min"], max=d["max"]))
    return out


def informativeness(n_closed_a, n_stated_a, control_status, kappa):
    """Quantity 2 verdict and notes for quantities 1 and 4."""
    reasons, level = [], "INFORMATIVE"
    if n_stated_a < CFG["MIN_STATED_A"]:
        level = "UNINFORMATIVE"
        reasons.append(f"fewer than {CFG['MIN_STATED_A']} ATC trials with a stated reason ({n_stated_a}): quantity 2 is not estimated for ATC")
    if any(not v for v in control_status.values()):
        level = "UNINFORMATIVE"
        reasons.append("a coder failed the hidden controls: that coder's codes must not be used")
    if kappa is not None and kappa < CFG["KAPPA_MIN"]:
        reasons.append(f"agreement kappa {kappa:.3f} is below the pre-registered {CFG['KAPPA_MIN']}: report prominently")
    q14 = "ESTIMATED" if n_closed_a >= CFG["MIN_CLOSED_A"] else "NOT_ESTIMATED"
    if q14 == "NOT_ESTIMATED":
        reasons.append(f"fewer than {CFG['MIN_CLOSED_A']} closed ATC treatment trials ({n_closed_a}): quantities 1 and 4 are not estimated for ATC")
    return level, q14, reasons


# ----------------------------------------------------------------------------------------------
# Raw snapshot loading
# ----------------------------------------------------------------------------------------------
def latest_raw(arg=None):
    if arg:
        return arg
    runs = sorted(d for d in os.listdir(RAW_ROOT) if os.path.exists(os.path.join(RAW_ROOT, d, "manifest.jsonl"))) if os.path.isdir(RAW_ROOT) else []
    if not runs:
        sys.exit("no raw snapshot under data/atc_trials_stopped_raw/; run the fetch script --run first")
    return os.path.join(RAW_ROOT, runs[-1])


def load_snapshot(rawdir):
    """Returns info, pop, rows_by_group (trial rows; groups recomputed locally and compared with POPULATION.json)."""
    man = [json.loads(x) for x in open(os.path.join(rawdir, "manifest.jsonl"))]
    univ, samp = {}, {}
    for m in man:
        for lab, dest in (("ct_thy_", univ), ("ct_comp_sample_", samp)):
            if m["label"].startswith(lab):
                for s in json.load(open(os.path.join(rawdir, m["file"]))).get("studies", []):
                    dest[s["protocolSection"]["identificationModule"]["nctId"]] = s
    info = json.load(open(os.path.join(rawdir, "RUN_INFO.json")))
    pop = json.load(open(os.path.join(rawdir, "POPULATION.json")))
    local = {n: FE.classify_thyroid(x) for n, x in univ.items()}
    local = {n: g for n, g in local.items() if g}
    if local != pop["groups"]:
        raise ValueError("group assignment recomputed from the raw records differs from POPULATION.json")
    if FE.comparator_sample(pop["comparator_frame_closed_treatment"], pop["rule"]["seed"], pop["rule"]["sample_n"]) != pop["comparator_sample"]:
        raise ValueError("comparison sample is not reproducible from the saved frame and seed")
    rows = {"A": [FE.trial_row(univ[n]) for n in sorted(local) if local[n] == "A"], "B": [FE.trial_row(univ[n]) for n in sorted(local) if local[n] == "B"],
            "C": [FE.trial_row(samp[n]) for n in pop["comparator_sample"] if n in samp]}
    return info, pop, rows


def in_pop(r, treat_or_missing=False):
    return r["primary_purpose"] == "TREATMENT" or (treat_or_missing and r["primary_purpose"] == "")


def stopped_with_text(r):
    return r["status"] in FE.STOPPED and bool(r["why_stopped"].strip())


# ----------------------------------------------------------------------------------------------
# Staged run
# ----------------------------------------------------------------------------------------------
def build_sheet_rows(rows_by_group):
    """Rows to code: stopped treatment trials with non-blank why-stopped text (all groups), plus the hidden controls. Returns (sheet rows, key rows)."""
    sheet, key = [], []
    for g in GROUPS:
        for r in sorted(rows_by_group[g], key=lambda r: r["nct"]):
            if in_pop(r) and stopped_with_text(r):
                sheet.append(dict(overall_status=r["status"], why_stopped=r["why_stopped"].strip()))
                key.append(dict(nct=r["nct"], group=g, is_control="0", exp_primary="", exp_secondary=""))
    for i, (txt, st, p, s) in enumerate(CONTROLS, 1):
        sheet.append(dict(overall_status=st, why_stopped=txt))
        key.append(dict(nct=f"{CONTROL_PREFIX}{i:06d}", group="CONTROL", is_control="1", exp_primary=p, exp_secondary=s))
    # shuffle once to assign opaque ids, so that id order does not reveal group or control position
    order = list(range(len(sheet)))
    random.Random(CFG["SEED"]).shuffle(order)
    sheet, key = [sheet[i] for i in order], [key[i] for i in order]
    for i, (s, k) in enumerate(zip(sheet, key), 1):
        s["row_id"] = k["row_id"] = f"W{i:04d}"
    return sheet, key


def write_sheets(coding, sheet, key):
    cols = ["row_id", "overall_status", "why_stopped"] + CODER_COLS
    for who, off in (("A", 1), ("B", 2)):
        rows = [dict(r, **{c: "" for c in CODER_COLS}) for r in sheet]
        random.Random(CFG["SEED"] + off).shuffle(rows)
        write_csv(os.path.join(coding, f"coder{who}.csv"), rows, cols)
    write_csv(os.path.join(coding, "_internal", "key.csv"), key, ["row_id", "nct", "group", "is_control", "exp_primary", "exp_secondary"])
    open(os.path.join(coding, "CODER_INSTRUCTIONS.md"), "w").write(coder_instructions())
    open(os.path.join(coding, "ADJUDICATOR_INSTRUCTIONS.md"), "w").write(adjudicator_instructions())


def stage_run(rawdir, outdir, log=print):
    coding = os.path.join(outdir, "coding")
    info, pop, rows = load_snapshot(rawdir)
    pa, pb = os.path.join(coding, "coderA.csv"), os.path.join(coding, "coderB.csv")
    adj_p, final_p, key_p = os.path.join(coding, "adjudication_list.csv"), os.path.join(coding, "final_codes.csv"), os.path.join(coding, "_internal", "key.csv")
    if not (os.path.exists(pa) and os.path.exists(pb)):
        sheet, key = build_sheet_rows(rows)
        write_sheets(coding, sheet, key)
        log(f"STAGE 1: wrote {len(sheet)} rows ({len(CONTROLS)} hidden controls) to two blank coder sheets, shuffled differently, plus the coder instructions. "
            f"Coders A and B fill {', '.join(CODER_COLS)} independently from the instructions and the sheet only, then re-run.")
        return 0
    key = {r["row_id"]: r for r in read_csv(key_p)}
    A, B = read_csv(pa), read_csv(pb)
    if {r["row_id"] for r in A} != set(key) or {r["row_id"] for r in B} != set(key):
        log("STAGE 2: coder sheets and the internal key hold different row ids; do not edit row_id.")
        return 1
    empty = [(w, r["row_id"]) for w, S in (("A", A), ("B", B)) for r in S if not (r["primary_code"] or "").strip()]
    if empty:
        log(f"STAGE 2: {len(empty)} rows have an empty primary_code; finish coding first (first: {empty[0]}).")
        return 0
    bad = [(w, r["row_id"], validate_row(r["primary_code"], r["secondary_code"], r["flag"])) for w, S in (("A", A), ("B", B)) for r in S]
    bad = [b for b in bad if b[2]]
    if bad:
        write_csv(os.path.join(coding, "validation_problems.csv"), [dict(coder=a, row_id=b, problems="; ".join(c)) for a, b, c in bad])
        log(f"STAGE 2: {len(bad)} coder rows fail validation; first: {bad[0]}. Fix and re-run.")
        return 0
    ctl = {w: score_controls(S, key) for w, S in (("A", A), ("B", B))}
    write_csv(os.path.join(outdir, "controls.csv"), [dict(coder=w, **{k: (";".join(v) if isinstance(v, list) else v) for k, v in c.items()}) for w, c in ctl.items()])
    for w, c in ctl.items():
        log(f"CONTROLS coder {w}: {c['n_primary_correct']}/{c['n_controls']} primary codes correct (pass needs {CFG['CONTROL_MIN']}): {'PASS' if c['passed'] else 'FAIL'}")
    if not all(c["passed"] for c in ctl.values()):
        json.dump(dict(level="UNINFORMATIVE_PENDING", reasons=["a coder failed the hidden controls; re-code once after a dated manual addendum to the pre-registration; a second failure makes quantity 2 UNINFORMATIVE"]),
                  open(os.path.join(outdir, "informativeness.json"), "w"), indent=2)
        return 0
    real = [k for k in key if key[k]["is_control"] == "0"]
    a_by, b_by = {r["row_id"]: r for r in A}, {r["row_id"]: r for r in B}
    pairs = [dict(row_id=k, pA=a_by[k]["primary_code"].strip(), sA=a_by[k]["secondary_code"].strip(), pB=b_by[k]["primary_code"].strip(), sB=b_by[k]["secondary_code"].strip()) for k in sorted(real)]
    if not pairs:
        log("STAGE 2: no real rows to code (no stopped trial with text); nothing to adjudicate.")
        ag, dis = dict(n=0, kappa_primary=None, n_rows_to_adjudicate=0), []
    else:
        ag, dis = agreement(pairs)
    json.dump(ag, open(os.path.join(coding, "agreement.json"), "w"), indent=2)
    if pairs:
        log(f"STAGE 2: n={ag['n']} agreement on primary {ag['pct_agreement_primary']:.3f} (primary and secondary {ag['pct_agreement_primary_and_secondary']:.3f}); "
            f"kappa {ag['kappa_primary']:.3f} [{ag['kappa_ci95'][0]:.3f}, {ag['kappa_ci95'][1]:.3f}]; rows to adjudicate {len(dis)}"
            + ("; kappa BELOW the pre-registered minimum: report prominently and re-code after a manual addendum" if ag["kappa_primary"] < CFG["KAPPA_MIN"] else ""))
    if not os.path.exists(final_p):
        if not os.path.exists(adj_p):
            rng, blind, lst = random.Random(CFG["SEED"] + 7), [], []
            for m in dis:
                swap = rng.random() < 0.5
                o1, o2 = ((m["pB"], m["sB"]), (m["pA"], m["sA"])) if swap else ((m["pA"], m["sA"]), (m["pB"], m["sB"]))
                blind.append(dict(row_id=m["row_id"], option1_is="B" if swap else "A"))
                rt = a_by[m["row_id"]]
                lst.append(dict(row_id=m["row_id"], overall_status=rt["overall_status"], why_stopped=rt["why_stopped"], option1_primary=o1[0], option1_secondary=o1[1],
                                option2_primary=o2[0], option2_secondary=o2[1], final_primary="", final_secondary="", final_flag="", adjudication_note=""))
            write_csv(adj_p, lst, ["row_id", "overall_status", "why_stopped", "option1_primary", "option1_secondary", "option2_primary", "option2_secondary",
                                   "final_primary", "final_secondary", "final_flag", "adjudication_note"])
            write_csv(os.path.join(coding, "_internal", "adjudication_blind_key.csv"), blind, ["row_id", "option1_is"])
        adj = {r["row_id"]: r for r in read_csv(adj_p)}
        need = [m["row_id"] for m in dis if not (adj.get(m["row_id"]) or {}).get("final_primary", "").strip()]
        if need:
            log(f"STAGE 2: fill final_* columns for {len(need)} rows in adjudication_list.csv (written rules only), then re-run.")
            return 0
        fin = []
        for k in sorted(real):
            if k in adj:
                a = adj[k]
                r = dict(row_id=k, nct=key[k]["nct"], group=key[k]["group"], primary=a["final_primary"].strip(), secondary=a["final_secondary"].strip(), flag=a["final_flag"].strip(), source="adjudicated")
            else:
                a = a_by[k]
                r = dict(row_id=k, nct=key[k]["nct"], group=key[k]["group"], primary=a["primary_code"].strip(), secondary=a["secondary_code"].strip(), flag=a["flag"].strip(), source="agreed")
            pr = validate_row(r["primary"], r["secondary"], r["flag"])
            if pr:
                log(f"STAGE 2: final row {k} invalid: {pr}")
                return 0
            fin.append(r)
        write_csv(final_p, fin, ["row_id", "nct", "group", "primary", "secondary", "flag", "source"])
        log(f"STAGE 2: wrote final_codes.csv ({len(fin)} rows)")
    return final_stage(info, pop, rows, ctl, json.load(open(os.path.join(coding, "agreement.json"))), outdir, a_by, b_by, key, log)


def final_stage(info, pop, rows, ctl, ag, outdir, a_by, b_by, key, log=print):
    coding = os.path.join(outdir, "coding")
    fin = {r["nct"]: r for r in read_csv(os.path.join(coding, "final_codes.csv"))}
    kappa = ag.get("kappa_primary")
    names = GROUP_NAMES
    # funnel (first-class): the counts the reader needs to judge every denominator
    fun = []
    for g in GROUPS:
        rs = rows[g]
        tr = [r for r in rs if in_pop(r)]
        fun.append(dict(group=names[g], n_records=len(rs), n_treatment=len(tr), n_not_treatment_dropped=sum(r["primary_purpose"] not in ("TREATMENT", "") for r in rs),
                        n_purpose_missing_dropped=sum(r["primary_purpose"] == "" for r in rs),
                        n_dedicated=sum(is_dedicated(r) for r in tr), n_closed=sum(r["status"] in FE.CLOSED for r in tr), n_open_or_other_status=sum(r["status"] not in FE.CLOSED for r in tr),
                        n_status_unknown=sum(r["status"] == "UNKNOWN" for r in tr), n_stopped=sum(r["status"] in FE.STOPPED for r in tr),
                        n_stopped_with_text=sum(stopped_with_text(r) for r in tr), n_stopped_without_text=sum(r["status"] in FE.STOPPED and not r["why_stopped"].strip() for r in tr),
                        n_completed_with_text_not_coded=sum(r["status"] == "COMPLETED" and bool(r["why_stopped"].strip()) for r in tr)))
    fun.append(dict(group="C_COMPARATOR_FRAME", n_records=pop["comparator_matching_text"], n_treatment=len(pop["comparator_frame_closed_treatment"]),
                    n_closed=len(pop["comparator_frame_closed_treatment"]), n_stopped="", n_stopped_with_text="",
                    n_not_treatment_dropped="", n_purpose_missing_dropped="", n_open_or_other_status="", n_status_unknown="", n_stopped_without_text="",
                    n_completed_with_text_not_coded="",
                    note=f"closed treatment frame {len(pop['comparator_frame_closed_treatment'])}; fixed-seed sample {len(pop['comparator_sample'])}; sample not returned by the registry {len(pop['comparator_sample_not_returned'])}"))
    write_csv(os.path.join(outdir, "funnel.csv"), fun, list(fun[0].keys()) + ["note"])
    # quantity 1
    q1, sens = [], []
    for g in GROUPS:
        tr = [r for r in rows[g] if in_pop(r)]
        q1.append(dict(group=names[g], **q1_block(tr)))
        sens.append(dict(scenario="primary", group=names[g], **q1_block(tr)))
        sens.append(dict(scenario=f"start year >= {CFG['SENS_START_YEAR']} only", group=names[g], **q1_block([r for r in tr if (year_of(r["start_date"]) or 0) >= CFG["SENS_START_YEAR"]])))
        sens.append(dict(scenario="UNKNOWN status counted in the denominator as not stopped", group=names[g], **q1_block(tr, ("UNKNOWN",))))
        if g != "C":
            sens.append(dict(scenario="purpose TREATMENT or missing", group=names[g], **q1_block([r for r in rows[g] if in_pop(r, True)])))
    sens.append(dict(scenario="ATC trials whose every condition is thyroid-named (dedicated)", group=names["A"], **q1_block([r for r in rows["A"] if in_pop(r) and is_dedicated(r)])))
    write_csv(os.path.join(outdir, "q1_closed_trials_stopped.csv"), q1)
    write_csv(os.path.join(outdir, "q1_sensitivity.csv"), sens)
    # quantity 2
    q2s, q2r, q2st, q2c = [], [], [], []
    coded_by_g = {}
    for g in GROUPS:
        coded = []
        for r in rows[g]:
            if in_pop(r) and stopped_with_text(r) and r["nct"] in fin:
                f = fin[r["nct"]]
                coded.append(dict(row=r, primary=f["primary"], secondary=f["secondary"], flag=f["flag"]))
        coded_by_g[g] = coded
        summ, crow = q2_blocks(coded)
        q2s.append(dict(group=names[g], **summ))
        q2r += [dict(group=names[g], **x) for x in crow]
        for s in FE.STOPPED:
            c = Counter(t["primary"] for t in coded if t["row"]["status"] == s)
            q2st += [dict(group=names[g], status=s, code=code, n_primary=c[code]) for code in CODES]
        # raw coder sensitivity: each coder's own primary codes (before adjudication) for the same trials
        for who, by in (("A", a_by), ("B", b_by)):
            rid = {key[k]["nct"]: k for k in key if key[k]["is_control"] == "0"}
            cc = [dict(row=t["row"], primary=by[rid[t["row"]["nct"]]]["primary_code"].strip(), secondary=by[rid[t["row"]["nct"]]]["secondary_code"].strip()) for t in coded]
            _, cr = q2_blocks(cc)
            q2c += [dict(group=names[g], coder=who, **x) for x in cr]
    write_csv(os.path.join(outdir, "q2_summary.csv"), q2s)
    write_csv(os.path.join(outdir, "q2_reason_distribution.csv"), q2r)
    write_csv(os.path.join(outdir, "q2_by_status.csv"), q2st)
    write_csv(os.path.join(outdir, "q2_sensitivity_coders_alone.csv"), q2c)
    # quantity 4 and context
    q4, q4x, ctxt = [], [], []
    for g in GROUPS:
        tr = [r for r in rows[g] if in_pop(r)]
        blocks, reasons = q4_blocks(tr)
        q4 += [dict(group=names[g], **b) for b in blocks]
        q4x += [dict(group=names[g], reason_not_computable=k, n=v) for k, v in sorted(reasons.items())]
        ctxt += [dict(group=names[g], **c) for c in context_enrolment(tr)]
    write_csv(os.path.join(outdir, "q4_accrual_rate.csv"), q4)
    write_csv(os.path.join(outdir, "q4_not_computable.csv"), q4x, ["group", "reason_not_computable", "n"])
    write_csv(os.path.join(outdir, "context_actual_enrolment.csv"), ctxt)
    # descriptive trial characteristics (context)
    ch = []
    for g in GROUPS:
        tr = [r for r in rows[g] if in_pop(r) and r["status"] in FE.CLOSED]
        sc, ph = Counter(r["lead_sponsor_class"] or "MISSING" for r in tr), Counter(r["phases"] or "MISSING" for r in tr)
        ys = desc([year_of(r["start_date"]) for r in tr if year_of(r["start_date"])])
        ns, nc = desc([r["n_sites"] for r in tr if r["n_sites"] > 0]), desc([r["n_countries"] for r in tr if r["n_countries"] > 0])
        ch.append(dict(group=names[g], n_closed=len(tr), sponsor_class="; ".join(f"{k}={v}" for k, v in sorted(sc.items())), phase="; ".join(f"{k}={v}" for k, v in sorted(ph.items())),
                       start_year_median=ys["median"], start_year_min=ys["min"], start_year_max=ys["max"], n_with_sites_listed=ns["n"], sites_median=ns["median"], sites_max=ns["max"],
                       n_with_countries_listed=nc["n"], countries_median=nc["median"], countries_max=nc["max"], n_has_results=sum(r["has_results"] for r in tr)))
    write_csv(os.path.join(outdir, "context_characteristics.csv"), ch)
    # trial-level file and possible multiple registrations
    tl = []
    for g in GROUPS:
        for r in sorted(rows[g], key=lambda r: r["nct"]):
            rate, m, src, why = accrual(r)
            f = fin.get(r["nct"], {})
            tl.append(dict(group=names[g], nct=r["nct"], status=r["status"], purpose=r["primary_purpose"], phases=r["phases"], sponsor_class=r["lead_sponsor_class"],
                           start=r["start_date"], primary_completion=r["primary_completion_date"], completion=r["completion_date"], enrolment=r["enrolment"],
                           enrolment_type=r["enrolment_type"], n_sites=r["n_sites"], n_countries=r["n_countries"], has_results=r["has_results"], n_conditions=r["n_conditions"],
                           dedicated=is_dedicated(r), has_why_stopped_text=bool(r["why_stopped"].strip()), primary_code=f.get("primary", ""), secondary_code=f.get("secondary", ""),
                           coding_source=f.get("source", ""), accrual_per_month=rate, months=m, accrual_not_computable=why))
    write_csv(os.path.join(outdir, "trial_level.csv"), tl)
    byid = defaultdict(list)
    for g in GROUPS:
        for r in rows[g]:
            if r["org_study_id"].strip():
                byid[r["org_study_id"].strip()].append((names[g], r["nct"]))
    write_csv(os.path.join(outdir, "possible_multiple_registrations_for_review.csv"),
              [dict(org_study_id=k, trials="; ".join(f"{a}:{b}" for a, b in v)) for k, v in sorted(byid.items()) if len(v) > 1], ["org_study_id", "trials"])
    # verdict
    n_closed_a = q1[0]["n_closed"]
    n_stated_a = q2s[0]["n_stated"]
    level, q14, reasons = informativeness(n_closed_a, n_stated_a, {w: c["passed"] for w, c in ctl.items()}, kappa)
    json.dump(dict(quantity_2=level, quantities_1_and_4_for_ATC=q14, reasons=reasons, snapshot_utc=info.get("snapshot_utc"), kappa=kappa,
                   n_closed_atc=n_closed_a, n_stated_atc=n_stated_a, quantity_3="DROPPED: the v2 API exposes current enrolment only; no original target"),
              open(os.path.join(outdir, "informativeness.json"), "w"), indent=2)
    a = q1[0]
    log(f"Q1 ATC: {a['k_stopped']}/{a['n_closed']} closed treatment trials stopped (T/W/S), exact 95% [{a['ci_lo']:.3f}, {a['ci_hi']:.3f}]")
    log(f"Q2 ATC: stated reason in {n_stated_a} of {q2s[0]['n_with_text']} stopped trials with text; verdict {level}; quantities 1 and 4 for ATC {q14}")
    for x in reasons:
        log("  - " + x)
    return 0


def do_run(h, raw):
    if not FE.F.prereg_hash_ok(h, PREREG, PREREG_SHA):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_TRIALS_STOPPED.md and appear in notes/PREREG_ATC_TRIALS_STOPPED.sha256.txt")
    return stage_run(latest_raw(raw), OUT)


# ----------------------------------------------------------------------------------------------
# --check (local only)
# ----------------------------------------------------------------------------------------------
def consistency_problems(prereg_text=None):
    bad = []
    if [c[0] for c in CODEBOOK] != CODES:
        bad.append("CODEBOOK order differs from CODES")
    if set(PRIORITY) != set(CODES) - {NS} or len(PRIORITY) != len(set(PRIORITY)):
        bad.append("PRIORITY must list every code except NOT_STATED exactly once")
    if len(CONTROLS) < 8 or CFG["CONTROL_MIN"] > len(CONTROLS):
        bad.append("controls: at least 8 and a feasible pass mark")
    for t, st, p, s in CONTROLS:
        if p not in CODES or (s and (s not in CODES or s == p or s == NS)):
            bad.append(f"control with an invalid expected code: {t[:30]}")
        if not order_ok(p, s):
            bad.append(f"control violates the decision order: {t[:30]}")
    if len({p for _, _, p, _ in CONTROLS}) < len(CODES):
        bad.append("controls should cover every code at least once")
    txt = (coder_instructions() + adjudicator_instructions()).lower()
    for w in ("thyroid", "anaplastic", "atc", "hypothes", "dominate", "cholangio", "biliary", "gap map"):
        if re.search(r"\b" + w, txt):
            bad.append(f"instructions mention {w!r}")
    ex = [e for _, _, es in CODEBOOK for e in es]
    ctrl = {t for t, *_ in CONTROLS}
    if ctrl & set(ex):
        bad.append("a control text is identical to a code-book example")
    if prereg_text is not None:
        for c in CODES:
            if c not in prereg_text:
                bad.append(f"pre-registration does not mention {c}")
        if " > ".join(PRIORITY) not in prereg_text:
            bad.append("pre-registration does not state the decision order exactly as the constants")
        for t, *_ in CONTROLS:
            if t not in prereg_text:
                bad.append(f"pre-registration does not list control: {t[:30]}")
        if f"{CFG['CONTROL_MIN']} of {len(CONTROLS)}" not in prereg_text:
            bad.append("pre-registration does not state the control pass mark")
    return bad


def do_check():
    bad = []

    def rep(name, ok, detail=""):
        print(("PASS " if ok else "FAIL ") + name + (" :: " + detail if detail else ""))
        if not ok:
            bad.append(name)

    pt = open(PREREG).read() if os.path.exists(PREREG) else None
    pb = consistency_problems(pt)
    rep("code book, decision order, controls and instructions are consistent" + (" with the pre-registration" if pt is not None else " (pre-registration file not present: not compared)"),
        not pb, "; ".join(pb))
    rep("codes and controls", len(CODES) == 11 and len(CONTROLS) == 12 and CFG["CONTROL_MIN"] == 10, f"{len(CODES)} codes, {len(CONTROLS)} controls, pass mark {CFG['CONTROL_MIN']}")
    rep("regexes of the fetch script compile and the real query strings are guarded", all(isinstance(x, re.Pattern) for x in (FE.ATC_RE, FE.THYCA_RE, FE.COMP_RE, FE.BANNED)) and bool(FE.BANNED.search(FE.THYROID_COND)))
    print("no raw snapshot was read; no network access in this script; no thyroid or comparison record was touched")
    print("ALL CHECKS PASSED" if not bad else "SOME CHECKS FAILED")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------
# --selftest (synthetic fixtures; no network)
# ----------------------------------------------------------------------------------------------
SYN = [("Poor accrual", "SLOW_ACCRUAL", ""), ("Sponsor decision", "SPONSOR_BUSINESS_FUNDING", ""), ("Halted by DSMB for toxicity", "SAFETY_TOXICITY", ""),
       ("Futility at interim analysis", "FUTILITY_EFFICACY", ""), ("Slow enrolment due to COVID-19", "COVID", "SLOW_ACCRUAL"), ("Drug no longer available", "DRUG_SUPPLY", ""),
       ("PI moved to another institution", "PI_LEFT_SITE_LOGISTICS", ""), ("New standard of care approved", "SUPERSEDED_SCIENCE", ""), ("Clinical hold", "REGULATORY", ""),
       ("Study redesigned", "OTHER", ""), ("terminated", "NOT_STATED", "")]


def _write_snapshot(rawdir, specs):
    """specs: list of (group, nct, status, why, purpose, start, pcd, enrol). Writes pages like the fetch script and returns nothing."""
    os.makedirs(rawdir, exist_ok=True)
    cond = {"A": ["Anaplastic Thyroid Cancer"], "B": ["Papillary Thyroid Cancer"], "C": ["Cholangiocarcinoma"]}
    thy, comp = [], []
    for g, nct, st, why, pu, s0, e0, en in specs:
        x = FE.synth_study(nct, cond[g], status=st, why=why, purpose=pu, start=s0, pcd=e0, enrol=en)
        (comp if g == "C" else thy).append(x)
    man = []
    for lab, studies in (("ct_thy_cond_p001", thy), ("ct_comp_sample_c001", comp)):
        fn = f"{len(man) + 1:04d}_{lab}"
        json.dump({"studies": studies}, open(os.path.join(rawdir, fn), "w"))
        man.append(dict(file=fn, label=lab))
    open(os.path.join(rawdir, "manifest.jsonl"), "w").write("\n".join(json.dumps(m) for m in man) + "\n")
    groups = {n: g for g, n, *_ in specs if g != "C"}
    frame = sorted(n for g, n, *_ in specs if g == "C")
    json.dump(dict(groups=groups, comparator_listed=len(frame), comparator_matching_text=len(frame), comparator_frame_closed_treatment=frame,
                   comparator_sample=FE.comparator_sample(frame), comparator_sample_not_returned=[], rule=dict(seed=FE.SEED, sample_n=FE.SAMPLE_N)), open(os.path.join(rawdir, "POPULATION.json"), "w"))
    json.dump(dict(snapshot_utc="2026-01-01T00:00:00Z"), open(os.path.join(rawdir, "RUN_INFO.json"), "w"))


def _fill(path, fn):
    rows = read_csv(path)
    for r in rows:
        fn(r)
    write_csv(path, rows, list(rows[0].keys()))


def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    nan = lambda x: isinstance(x, float) and math.isnan(x)
    # statistics against reference values
    lo, hi = clopper_pearson(5, 10)
    ok("Clopper-Pearson (5/10)", abs(lo - 0.18709) < 1e-4 and abs(hi - 0.81291) < 1e-4)
    lo, hi = clopper_pearson(0, 15)
    ok("Clopper-Pearson (0/15): upper bound 1 - 0.025^(1/15)", lo == 0.0 and abs(hi - (1 - 0.025 ** (1 / 15))) < 1e-6 and abs(hi - 0.2180) < 5e-4)
    lo, hi = clopper_pearson(15, 15)
    ok("Clopper-Pearson (15/15) and n=0", hi == 1.0 and abs(lo - 0.025 ** (1 / 15)) < 1e-6 and all(nan(v) for v in clopper_pearson(0, 0)))
    ok("kappa: perfect, chance-level and a hand-computed case", cohen_kappa(list("aabb"), list("aabb")) == 1.0 and abs(cohen_kappa(list("aabb"), list("abab"))) < 1e-12
       and abs(cohen_kappa(list("aaab"), list("aabb")) - 0.5) < 1e-12)
    kl, kh = kappa_ci(list("aabbaabbab" * 3), list("aabbaabbba" * 3), 200, 1)
    ok("kappa bootstrap interval is ordered and reproducible", kl <= kh and (kl, kh) == kappa_ci(list("aabbaabbab" * 3), list("aabbaabbba" * 3), 200, 1))
    d = desc([1, 2, 3, 4])
    ok("desc quartiles (inclusive)", d["median"] == 2.5 and d["q1"] == 1.75 and d["q3"] == 3.25 and d["min"] == 1 and d["max"] == 4 and nan(desc([])["median"]) and desc([5])["q1"] == 5)
    # codebook, controls, instructions
    pb = consistency_problems(open(PREREG).read() if os.path.exists(PREREG) else None)
    ok("code book, decision order, controls and instructions are consistent (and agree with the pre-registration when present)", not pb)
    ok("instructions never name a disease, group, drug or hypothesis", not any(re.search(r"\b" + w, (coder_instructions() + adjudicator_instructions()).lower()) for w in ("thyroid", "anaplastic", "atc", "hypothes", "dominat")))
    ok("every code appears in the coder instructions with a definition and the decision order", all(c in coder_instructions() for c in CODES) and " > ".join(PRIORITY) in coder_instructions())
    ok("12 controls cover all 11 codes; pass mark 10 of 12", len(CONTROLS) == 12 and {c[2] for c in CONTROLS} == set(CODES) and CFG["CONTROL_MIN"] == 10)
    # validation
    v = validate_row
    ok("validate_row accepts and rejects", v("SLOW_ACCRUAL", "", "") == [] and v("COVID", "SLOW_ACCRUAL", "MULTIPLE_REASONS; TEXT_UNCLEAR") == [] and v("BAD", "", "") != []
       and v("COVID", "COVID", "") != [] and v("NOT_STATED", "OTHER", "") != [] and v("OTHER", "NOT_STATED", "") != [] and v("OTHER", "", "WRONG") != [] and v("", "", "") != [])
    ok("order_ok follows the decision order", order_ok("COVID", "SLOW_ACCRUAL") and not order_ok("SLOW_ACCRUAL", "COVID") and order_ok("OTHER", "") and order_ok("NOT_STATED", ""))
    # dates and accrual
    base = FE.trial_row(FE.synth_study("NCT00000100", ["x"], status="TERMINATED", start="2015-03", pcd="2016-09", enrol=18))
    ok("accrual: participants per month", accrual(base)[0] == 1.0 and accrual(base)[1] == 18 and accrual(base)[2] == "primary_completion")
    cases = [(dict(base, status="WITHDRAWN"), "withdrawn"), (dict(base, status="RECRUITING"), "status"), (dict(base, enrolment=None), "no enrolment"),
             (dict(base, enrolment_type="ESTIMATED"), "estimate"), (dict(base, start_type="ESTIMATED"), "estimate"), (dict(base, primary_completion_type="ESTIMATED"), "estimate"),
             (dict(base, start_date="2015"), "month precision"), (dict(base, start_date="2016-09"), "less than one month"), (dict(base, primary_completion_date="", completion_date=""), "no end date")]
    ok("accrual: every exclusion reason", all(accrual(r)[0] is None and w in accrual(r)[3] for r, w in cases))
    ok("accrual falls back to the completion date and says so", accrual(dict(base, primary_completion_date="", completion_date="2016-03"))[2:3] == ("completion",) and accrual(dict(base, primary_completion_date="", completion_date="2016-03"))[1] == 12)
    ok("accrual: zero enrolment in a terminated trial is a rate of 0", accrual(dict(base, enrolment=0))[0] == 0.0)
    ok("is_dedicated", is_dedicated(dict(conditions="Anaplastic Thyroid Cancer ; ATC")) and not is_dedicated(dict(conditions="Anaplastic Thyroid Cancer ; Lung Cancer")) and not is_dedicated(dict(conditions="")))
    # q1 on a hand-built set
    mk = lambda st, **kw: dict(base, status=st, **kw)
    rs = [mk("COMPLETED")] * 5 + [mk("TERMINATED")] * 3 + [mk("WITHDRAWN")] * 1 + [mk("SUSPENDED")] * 1 + [mk("RECRUITING")] * 4 + [mk("UNKNOWN")] * 2
    b = q1_block(rs)
    ok("quantity 1: closed = completed + terminated + withdrawn + suspended; stopped = the last three", b["n_closed"] == 10 and b["k_stopped"] == 5 and b["prop_stopped"] == 0.5
       and b["n_terminated"] == 3 and b["n_withdrawn"] == 1 and b["n_suspended"] == 1 and (b["ci_lo"], b["ci_hi"]) == clopper_pearson(5, 10))
    ok("quantity 1 sensitivity: UNKNOWN in the denominator as not stopped", q1_block(rs, ("UNKNOWN",))["n_closed"] == 12 and q1_block(rs, ("UNKNOWN",))["k_stopped"] == 5)
    # q2 on a hand-built set
    mkc = lambda p, s="", st="TERMINATED": dict(row=mk(st), primary=p, secondary=s)
    coded = [mkc("SLOW_ACCRUAL")] * 4 + [mkc("COVID", "SLOW_ACCRUAL")] * 2 + [mkc("SPONSOR_BUSINESS_FUNDING")] * 2 + [mkc("NOT_STATED")] * 2
    sm, cr = q2_blocks(coded)
    r_slow = [x for x in cr if x["code"] == "SLOW_ACCRUAL"][0]
    ok("quantity 2: denominator is trials with a stated reason; primary and any-mention both reported",
       sm["n_with_text"] == 10 and sm["n_stated"] == 8 and sm["n_not_stated"] == 2 and r_slow["n_primary"] == 4 and r_slow["n_any_mention"] == 6 and r_slow["prop_primary"] == 0.5
       and r_slow["prop_any_mention"] == 0.75 and (r_slow["primary_ci_lo"], r_slow["primary_ci_hi"]) == clopper_pearson(4, 8) and not any(x["code"] == NS for x in cr))
    # q4 and context
    rr = [mk("COMPLETED", enrolment=24, start_date="2015-01", primary_completion_date="2017-01"), mk("TERMINATED", enrolment=2, start_date="2015-01", primary_completion_date="2015-07"),
          mk("TERMINATED", enrolment=None), mk("WITHDRAWN", enrolment=0), mk("COMPLETED", enrolment=5, start_date="2015-01", primary_completion_date="")]
    rr[4]["completion_date"] = ""
    blocks, reasons = q4_blocks(rr)
    by = {x["cls"]: x for x in blocks}
    ok("quantity 4: rates, classes and exclusion reasons", by["ALL_EVALUABLE"]["n_computable"] == 2 and by["COMPLETED"]["rate_median"] == 1.0 and abs(by["TERMINATED_OR_SUSPENDED"]["rate_median"] - 2 / 6) < 1e-12
       and reasons["no enrolment count"] == 1 and reasons["withdrawn (no participant by definition)"] == 1 and reasons["no end date"] == 1)
    ce = {x["status"]: x for x in context_enrolment(rr)}
    ok("context enrolment table", ce["COMPLETED"]["n_with_actual_enrolment"] == 2 and ce["COMPLETED"]["median"] == 14.5 and ce["WITHDRAWN"]["max"] == 0)
    # informativeness
    ok("verdict: fewer than 15 stated reasons -> UNINFORMATIVE; exactly 15 -> INFORMATIVE", informativeness(40, 14, {"A": True, "B": True}, 0.9)[0] == "UNINFORMATIVE" and informativeness(40, 15, {"A": True, "B": True}, 0.9)[0] == "INFORMATIVE")
    ok("verdict: a failed coder control -> UNINFORMATIVE; low kappa is reported but not a veto", informativeness(40, 30, {"A": True, "B": False}, 0.9)[0] == "UNINFORMATIVE"
       and informativeness(40, 30, {"A": True, "B": True}, 0.5)[0] == "INFORMATIVE" and any("kappa" in x for x in informativeness(40, 30, {"A": True, "B": True}, 0.5)[2]))
    ok("verdict: quantities 1 and 4 are not estimated below 15 closed ATC trials", informativeness(14, 30, {"A": True, "B": True}, 0.9)[1] == "NOT_ESTIMATED" and informativeness(15, 30, {"A": True, "B": True}, 0.9)[1] == "ESTIMATED")
    # control scoring
    key = {f"W{i}": dict(is_control="1", exp_primary=p, exp_secondary=s) for i, (_, _, p, s) in enumerate(CONTROLS, 1)}
    sh = [dict(row_id=f"W{i}", primary_code=p, secondary_code=s) for i, (_, _, p, s) in enumerate(CONTROLS, 1)]
    sc = score_controls(sh, key)
    ok("control scoring: perfect", sc["n_primary_correct"] == 12 and sc["n_secondary_correct"] == 12 and sc["passed"])
    sh2 = [dict(r) for r in sh]
    sh2[0]["primary_code"] = sh2[1]["primary_code"] = "OTHER"
    ok("control scoring: 10 of 12 passes, 9 of 12 fails", score_controls(sh2, key)["passed"] and not score_controls([dict(r, primary_code="OTHER") if i < 3 else r for i, r in enumerate(sh2)], key)["passed"])
    # end-to-end staging on a synthetic snapshot
    specs, n = [], 0

    def add(g, status, k, purpose="TREATMENT", why=True):
        nonlocal n
        for _ in range(k):
            n += 1
            txt = SYN[n % len(SYN)][0] if (why and status in FE.STOPPED) else ""
            specs.append((g, f"NCT{n:08d}", status, txt, purpose, "2015-01", "2016-07", (n % 9)))
    add("A", "COMPLETED", 8); add("A", "TERMINATED", 10); add("A", "WITHDRAWN", 3); add("A", "SUSPENDED", 1); add("A", "RECRUITING", 2); add("A", "TERMINATED", 1, "DIAGNOSTIC")
    add("A", "TERMINATED", 1, why=False)
    add("B", "COMPLETED", 10); add("B", "TERMINATED", 6); add("B", "WITHDRAWN", 2); add("B", "ACTIVE_NOT_RECRUITING", 2)
    add("C", "COMPLETED", 20); add("C", "TERMINATED", 14); add("C", "WITHDRAWN", 4); add("C", "SUSPENDED", 2)
    raw, outd = os.path.join(outdir, "raw"), os.path.join(outdir, "out")
    _write_snapshot(raw, specs)
    logs = []
    lg = lambda s: logs.append(s)
    ok("stage 1 writes blank sheets", stage_run(raw, outd, lg) == 0 and "STAGE 1" in logs[-1])
    cd = os.path.join(outd, "coding")
    shA, shB = read_csv(os.path.join(cd, "coderA.csv")), read_csv(os.path.join(cd, "coderB.csv"))
    real_expected = sum(1 for g, n_, st, w, pu, *_ in specs if pu == "TREATMENT" and st in FE.STOPPED and w)
    ok("sheet rows = stopped treatment trials with text (14 + 8 + 20) + 12 hidden controls; the others are not coded", len(shA) == len(shB) == real_expected + 12 and real_expected == 42)
    ok("the two sheets hold the same rows in different orders", [r["row_id"] for r in shA] != [r["row_id"] for r in shB] and {r["row_id"] for r in shA} == {r["row_id"] for r in shB})
    ok("sheet columns hide the NCT id, the group and the controls", list(shA[0].keys()) == ["row_id", "overall_status", "why_stopped"] + CODER_COLS
       and all(not any(CONTROL_PREFIX in str(v) for v in r.values()) for r in shA) and not any("NCT" in str(r.values()) for r in shA))
    ok("coder columns are blank", all(not r[c] for r in shA for c in CODER_COLS))
    ok("instructions files written", all(os.path.exists(os.path.join(cd, f)) for f in ("CODER_INSTRUCTIONS.md", "ADJUDICATOR_INSTRUCTIONS.md", os.path.join("_internal", "key.csv"))))
    truth = {t: (p, s) for t, p, s in SYN}
    truth.update({t: (p, s) for t, _, p, s in CONTROLS})

    def coder_fn(flip_every=0, wrong_controls=0):
        cnt = {"i": 0, "c": 0}

        def fn(r):
            p, s = truth[r["why_stopped"]]
            is_ctl = r["why_stopped"] in {t for t, *_ in CONTROLS}
            if is_ctl and cnt["c"] < wrong_controls:
                cnt["c"] += 1
                p, s = "OTHER", ""
            elif not is_ctl:
                cnt["i"] += 1
                if flip_every and cnt["i"] % flip_every == 0:
                    p, s = ("OTHER", "") if p != "OTHER" else ("SLOW_ACCRUAL", "")
            r["primary_code"], r["secondary_code"] = p, s
        return fn
    _fill(os.path.join(cd, "coderA.csv"), coder_fn())
    _fill(os.path.join(cd, "coderB.csv"), coder_fn(flip_every=5, wrong_controls=4))
    logs.clear()
    ok("stage 2: a coder who fails the hidden controls stops the run and the verdict says so", stage_run(raw, outd, lg) == 0 and any("FAIL" in x for x in logs)
       and json.load(open(os.path.join(outd, "informativeness.json")))["level"] == "UNINFORMATIVE_PENDING" and not os.path.exists(os.path.join(cd, "agreement.json")))
    _fill(os.path.join(cd, "coderB.csv"), coder_fn(flip_every=5))
    logs.clear()
    ok("stage 2: controls pass, agreement computed, adjudication list written", stage_run(raw, outd, lg) == 0 and os.path.exists(os.path.join(cd, "adjudication_list.csv")) and os.path.exists(os.path.join(cd, "agreement.json")))
    ag = json.load(open(os.path.join(cd, "agreement.json")))
    adj = read_csv(os.path.join(cd, "adjudication_list.csv"))
    ok("agreement reflects the deliberate disagreements", ag["n"] == real_expected and 0 < ag["n_rows_to_adjudicate"] == len(adj) and ag["pct_agreement_primary"] < 1)
    ok("the adjudication list is blind (no coder labels, no NCT id) and shuffled options are keyed internally",
       "option1_primary" in adj[0] and not any(k.endswith("_A") or k.endswith("_B") for k in adj[0]) and os.path.exists(os.path.join(cd, "_internal", "adjudication_blind_key.csv")))
    logs.clear()
    ok("stage 2: waits for the adjudicator", stage_run(raw, outd, lg) == 0 and "fill final_*" in logs[-1] and not os.path.exists(os.path.join(cd, "final_codes.csv")))
    _fill(os.path.join(cd, "adjudication_list.csv"), lambda r: r.update(final_primary=truth[r["why_stopped"]][0], final_secondary=truth[r["why_stopped"]][1], final_flag="", adjudication_note="selftest"))
    logs.clear()
    ok("stage 3 completes", stage_run(raw, outd, lg) == 0 and any(x.startswith("Q1 ATC") for x in logs))
    for f in ("funnel.csv", "q1_closed_trials_stopped.csv", "q1_sensitivity.csv", "q2_summary.csv", "q2_reason_distribution.csv", "q2_by_status.csv", "q2_sensitivity_coders_alone.csv", "q4_accrual_rate.csv",
              "q4_not_computable.csv", "context_actual_enrolment.csv", "context_characteristics.csv", "trial_level.csv", "possible_multiple_registrations_for_review.csv", "controls.csv", "informativeness.json"):
        ok("output exists: " + f, os.path.exists(os.path.join(outd, f)))
    q1 = {r["group"]: r for r in read_csv(os.path.join(outd, "q1_closed_trials_stopped.csv"))}
    a = q1["A_ATC"]
    ok("ATC closed count matches the hand count (8 completed + 11 terminated + 3 withdrawn + 1 suspended; the diagnostic trial excluded)",
       a["n_closed"] == "23" and a["k_stopped"] == "15" and a["n_completed"] == "8" and a["n_terminated"] == "11")
    q2 = {r["group"]: r for r in read_csv(os.path.join(outd, "q2_summary.csv"))}
    ok("ATC quantity 2 counts: stopped treatment trials with text only", q2["A_ATC"]["n_with_text"] == "14" and q2["B_THYROID_NOT_ATC"]["n_with_text"] == "8" and q2["C_COMPARATOR_SAMPLE"]["n_with_text"] == "20")
    fun = {r["group"]: r for r in read_csv(os.path.join(outd, "funnel.csv"))}
    ok("funnel counts the dropped and the textless stopped trials", fun["A_ATC"]["n_not_treatment_dropped"] == "1" and fun["A_ATC"]["n_stopped_without_text"] == "1" and fun["A_ATC"]["n_open_or_other_status"] == "2")
    inf = json.load(open(os.path.join(outd, "informativeness.json")))
    ok("verdict file: ATC with 14 stated or fewer reasons is UNINFORMATIVE for quantity 2 and says quantity 3 is dropped",
       inf["quantity_2"] == "UNINFORMATIVE" and inf["n_stated_atc"] < 15 and "DROPPED" in inf["quantity_3"] and inf["n_closed_atc"] == 23 and inf["quantities_1_and_4_for_ATC"] == "ESTIMATED")
    tl = read_csv(os.path.join(outd, "trial_level.csv"))
    ok("trial-level file has every record and the codes of the coded ones", len(tl) == len(specs) and sum(1 for r in tl if r["primary_code"]) == real_expected)
    # integrity guards of the snapshot loader
    pj = os.path.join(raw, "POPULATION.json")
    P = json.load(open(pj))
    P["groups"][sorted(P["groups"])[0]] = "B" if P["groups"][sorted(P["groups"])[0]] == "A" else "A"
    json.dump(P, open(pj, "w"))
    try:
        load_snapshot(raw)
        ok("the loader refuses a group assignment that differs from the local recomputation", False)
    except ValueError:
        ok("the loader refuses a group assignment that differs from the local recomputation", True)
    ok("--selftest never writes into the results directory", not os.path.abspath(outdir).startswith(OUT))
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
        d = a.selftest or tempfile.mkdtemp(prefix="atcstopped_build_selftest_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("self-test must not write into the results directory")
        sys.exit(selftest(d))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256, a.raw))


if __name__ == "__main__":
    main()
