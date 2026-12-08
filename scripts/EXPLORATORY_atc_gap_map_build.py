#!/usr/bin/env python3
"""EXPLORATORY ATC gap map: build the three layers and the gap table (notes/PREREG_ATC_GAP_MAP.md).

Descriptive resource. Not medical advice; must be reviewed by a clinician before any use.
Registry text is not evidence that a thyroid patient was ever enrolled. No network access in this script.

Modes (exactly one):
  --selftest [DIR]            synthetic fixtures only (patient statistics, genotype parsing, model counting, trial filters,
                              agreement statistic, classification rules, controls, staging); writes only into DIR
  --check                     local-only checks: SPEC loads, DepMap file hashes, committed patient tables reproduce, no raw data read
  --run --prereg-sha256 HEX [--raw DIR]
                              refuses unless HEX equals the sha256 of notes/PREREG_ATC_GAP_MAP.md and the content of
                              notes/PREREG_ATC_GAP_MAP.sha256.txt. Reads the raw snapshot written by
                              EXPLORATORY_atc_gap_map_fetch.py --run (latest under data/atc_gap_map_raw/ unless --raw).
                              Stage 1: writes the patient layer, the model layer and the CODING SHEETS, then stops.
                              Stage 2 (sheets filled by two coders): computes agreement and writes the adjudication list.
                              Stage 3 (adjudication finished): writes gap_map.csv and the control report.
                              Ambiguous registry or label text is never decided automatically.

Run with:  python3 -I scripts/EXPLORATORY_atc_gap_map_build.py --check
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import random
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_gap_map")
CODING = os.path.join(OUT, "coding")
RAW_ROOT = os.path.join(ROOT, "data", "atc_gap_map_raw")
COHORT_DIR = os.path.join(ROOT, "data", "cbioportal_atc_cohorts")
PL_CALLS = os.path.join(ROOT, "results", "EXPLORATORY_atc_genotype_dependencies", "design_inputs", "patient_level_calls.csv")
PL_FREQ = os.path.join(ROOT, "results", "EXPLORATORY_atc_genotype_dependencies", "design_inputs", "patient_frequencies.csv")
PREREG = os.path.join(ROOT, "notes", "PREREG_ATC_GAP_MAP.md")
PREREG_SHA = os.path.join(ROOT, "notes", "PREREG_ATC_GAP_MAP.sha256.txt")


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


F = _load("gapfetch", "EXPLORATORY_atc_gap_map_fetch.py")

# ----------------------------------------------------------------------------------------------
# Frozen constants (pre-registration sections 3-8)
# ----------------------------------------------------------------------------------------------
CFG = dict(
    MIN_ASSESSABLE=30,            # patients assessable (pooled) for a frequency to be estimable
    FREQ_LB_FLOOR=0.02,           # exact (Clopper-Pearson) 95% lower bound of the pooled frequency
    HET_P=0.01,                   # Fisher exact between cohorts: flag as discordant
    TMB_HIGH=10.0,                # mutations/Mb, patient side (cBioPortal TMB_NONSYNONYMOUS)
    DEPMAP_TMB_COUNT=300,         # coding non-synonymous calls per model (about 10 per Mb at 30 Mb), DepMap side
    CN_DEL=0.20, CN_WT=0.60,      # as in the genotype-dependency pre-registration
    STR_MIN_MARKERS=8,            # authenticated = Cellosaurus STR profile with >= 8 markers (excluding amelogenin)
    MODEL_POOR_MAX=2,             # 0 = absent, 1-2 = poor, >=3 = supported
    SEED=20261208,
    BOOT=2000,
    KAPPA_MIN=0.70,
)
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"}
MMR_GENES = ["MLH1", "MSH2", "MSH6", "PMS2"]
FUSION_GROUPS = {"NTRK_FUSION": {"NTRK1", "NTRK2", "NTRK3"}, "RET_FUSION": {"RET"}, "ALK_FUSION": {"ALK"}}
PATIENT_STUDIES = ["thyroid_mskcc_2016", "thyroid_gatci_2024"]
CONTEXT_CLASSES = {   # co-genotype context rows: patient and model counts only, no gap class
    "C1_BRAF_V600E_and_TP53": ["BRAF_V600E", "TP53_ANY_NONSYN"],
    "C2_RAS_hotspot_and_TP53": ["RAS_HOTSPOT", "TP53_ANY_NONSYN"],
    "C3_CDKN2A_MTAP_codeleted": ["CDKN2A_HOMDEL", "MTAP_HOMDEL"],
    "C4_TP53_and_TERT_promoter": ["TP53_ANY_NONSYN", "TERT_PROMOTER"],
}
ELIG_CODES = ["TN", "SB", "TX", "ND"]          # THYROID-NAMED, SOLID-TUMOUR BASKET, THYROID EXCLUDED, NOT DETERMINABLE
ELIG_FLAGS = ["", "CATCHALL", "X1_EXPLICIT", "X2_CLOSED_LIST", "X3_NONATC_THYROID_ONLY", "X4_PAEDIATRIC_ONLY",
              "ND1_NO_TEXT", "ND2_CONFLICT", "ND3_EXTERNAL_REF", "ND4_OTHER"]
MATCH_CODES = ["FULL", "PARTIAL", "NONE"]
APPROVAL_CODES = ["A1", "A2", "A3", "A0"]       # thyroid-named / tumour-agnostic / other tumour only / not approved for the biomarker
D_LABEL = {"D1": "TREATABLE-NOW (approved; thyroid-named or tumour-agnostic)",
           "D2": "TRIAL EXISTS, THYROID ELIGIBLE",
           "D3": "TRIAL EXISTS, THYROID NOT ELIGIBLE OR UNCLEAR",
           "D4": "NO MATCHED AGENT IN AN OPEN TRIAL"}


# ----------------------------------------------------------------------------------------------
# Statistics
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


def fisher_two_sided(a, b, c, d):
    """Fisher exact p for [[a,b],[c,d]] (a,c carriers; b,d non-carriers)."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    if n == 0:
        return float("nan")

    def pm(x):
        return math.comb(r1, x) * math.comb(r2, c1 - x) / math.comb(n, c1)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    p0 = pm(a)
    return min(1.0, sum(pm(x) for x in range(lo, hi + 1) if pm(x) <= p0 * (1 + 1e-9)))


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


# ----------------------------------------------------------------------------------------------
# Patient layer
# ----------------------------------------------------------------------------------------------
def read_patient_calls(path=PL_CALLS):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["group"] == "ATC":
                rows.append(r)
    return rows


def _val(x):
    return None if x in ("NA", "", None) else int(float(x))


def derive_components(r):
    """Per patient: component -> 1/0/None. PI3K axis and combination classes use the strict-AND assessability of the cohort script."""
    c = {k: _val(v) for k, v in r.items() if k not in ("study", "group", "patient")}
    pa, pt = c.get("PIK3CA_HOTSPOT"), c.get("PTEN_LOSS")
    c["PI3K_AXIS"] = None if pa is None or pt is None else int(bool(pa or pt))
    for name, comps in CONTEXT_CLASSES.items():
        v = [c.get(x) for x in comps]
        c[name] = None if any(x is None for x in v) else int(all(v))
    return c


def tabulate(counts):
    """counts: {study: (k, n)} -> row dict with pooled estimate, exact intervals, heterogeneity and gate."""
    (k1, n1), (k2, n2) = counts[PATIENT_STUDIES[0]], counts[PATIENT_STUDIES[1]]
    k, n = k1 + k2, n1 + n2
    lo, hi = clopper_pearson(k, n)
    row = dict(n_msk=n1, k_msk=k1, n_gatci=n2, k_gatci=k2, n_pooled=n, k_pooled=k,
               freq=(k / n if n else float("nan")), cp_lo=lo, cp_hi=hi)
    for s, (kk, nn) in zip(("msk", "gatci"), ((k1, n1), (k2, n2))):
        row[f"freq_{s}"] = kk / nn if nn else float("nan")
        row[f"cp_lo_{s}"], row[f"cp_hi_{s}"] = clopper_pearson(kk, nn)
    both = n1 > 0 and n2 > 0
    row["fisher_p"] = fisher_two_sided(k1, n1 - k1, k2, n2 - k2) if both else float("nan")
    disjoint = both and (row["cp_hi_msk"] < row["cp_lo_gatci"] or row["cp_hi_gatci"] < row["cp_lo_msk"])
    row["cohort_flag"] = ("ONE-COHORT-ONLY" if not both else
                          "DISCORDANT" if (row["fisher_p"] < CFG["HET_P"] or disjoint) else "CONCORDANT")
    row["patient_gate"] = patient_gate(k, n, lo)
    return row


def patient_gate(k, n, lo):
    if n < CFG["MIN_ASSESSABLE"]:
        return "NOT_ESTIMABLE"
    return "PASS" if lo >= CFG["FREQ_LB_FLOOR"] else "BELOW_FLOOR"


def patient_layer(calls, extra=None):
    """calls: rows of patient_level_calls (ATC). extra: {patient_key: {component: 1/0/None}} for MMR/TMB and fusions."""
    comp = {}
    for r in calls:
        comp[(r["study"], r["patient"])] = derive_components(r)
    if extra:
        for key, d in extra.items():
            comp.setdefault(key, {}).update(d)
    names = sorted({k for d in comp.values() for k in d})
    table = {}
    for nm in names:
        counts = {}
        for s in PATIENT_STUDIES:
            v = [d.get(nm) for (st, _p), d in comp.items() if st == s]
            v = [x for x in v if x is not None]
            counts[s] = (sum(v), len(v))
        table[nm] = tabulate(counts)
    return table


# --- extra patient components from the cached cBioPortal files (MMR / TMB-high, fusions) -------
def _panel_genes():
    return {g["hugoGeneSymbol"] for g in json.load(open(os.path.join(COHORT_DIR, "panel_IMPACT341.json")))["genes"]}


def extra_patient_calls(cohort_dir, sv_records, panel_genes):
    """Returns {(study, patient): {MMR_OR_TMBH, NTRK_FUSION, RET_FUSION, ALK_FUSION}} (None = not assessable)."""
    ENT_MMR = {"MLH1": 4292, "MSH2": 4436, "MSH6": 2956, "PMS2": 5395}
    out = {}
    for s in PATIENT_STUDIES:
        j = lambda n: json.load(open(os.path.join(cohort_dir, f"{s}_{n}.json")))
        clin = {}
        for x in j("clin_sample"):
            clin.setdefault(x["sampleId"], {"patientId": x["patientId"]})[x["clinicalAttributeId"]] = x["value"]
        if s == "thyroid_gatci_2024":
            keep = {k for k, v in clin.items() if v.get("TISSUE_TYPE") in ("ATC", "Metastatic ATC")}
        else:
            keep = {k for k, v in clin.items() if v.get("ONCOTREE_CODE") == "THAP"}
        panel = {x["sampleId"]: x.get("genePanelId") for x in j("genepanel")}
        mut_idx, cna_idx = {}, {}
        for m in j("mut"):
            if m["sampleId"] in keep:
                mut_idx.setdefault((m["sampleId"], m["gene"]["hugoGeneSymbol"]), []).append(m)
        for m in j("cna"):
            if m["sampleId"] in keep:
                cna_idx.setdefault((m["sampleId"], m["entrezGeneId"]), []).append(m)
        sv_by_sample = {}
        for r in sv_records:
            if r.get("sampleId") in keep and r.get("studyId", s) == s:
                sv_by_sample.setdefault(r["sampleId"], []).append(r)
        pats = {}
        for sid in keep:
            pats.setdefault(clin[sid]["patientId"], []).append(sid)

        def assessable(sid, genes):
            if s == "thyroid_gatci_2024":
                return True
            return all(g in panel_genes for g in genes) if panel.get(sid) == "IMPACT341" else True

        for pid, sids in pats.items():
            d = {}
            # MMR deficiency (truncating mutation or homozygous deletion of MLH1/MSH2/MSH6/PMS2) or TMB >= 10 mut/Mb
            ass = [x for x in sids if assessable(x, MMR_GENES)]
            mmr = None
            if ass:
                mmr = int(any(any(m["mutationType"] in TRUNC for g in MMR_GENES for m in mut_idx.get((x, g), []))
                              or any(m["alteration"] == -2 for g in MMR_GENES for m in cna_idx.get((x, ENT_MMR[g]), []))
                              for x in ass))
            tmb_vals = []
            for x in sids:
                v = clin[x].get("TMB_NONSYNONYMOUS")
                try:
                    tmb_vals.append(float(v))
                except (TypeError, ValueError):
                    pass
            tmb = None if not tmb_vals else int(max(tmb_vals) >= CFG["TMB_HIGH"])
            avail = [v for v in (mmr, tmb) if v is not None]
            d["MMR_OR_TMBH"] = None if not avail else int(any(avail))
            # fusions: MSK targeted-panel samples only
            for name, genes in FUSION_GROUPS.items():
                if s != "thyroid_mskcc_2016":
                    d[name] = None
                    continue
                ass = [x for x in sids if panel.get(x) == "IMPACT341" and assessable(x, genes)]
                if not ass:
                    d[name] = None
                    continue
                hit = False
                for x in ass:
                    for r in sv_by_sample.get(x, []):
                        a, b = r.get("site1HugoSymbol"), r.get("site2HugoSymbol")
                        if (a in genes or b in genes) and a != b and str(r.get("svStatus", "SOMATIC")).upper() != "GERMLINE":
                            hit = True
                d[name] = int(hit)
            out[(s, pid)] = d
    return out


# ----------------------------------------------------------------------------------------------
# Model layer
# ----------------------------------------------------------------------------------------------
HGNC_RE = re.compile(r"HGNC; HGNC:\d+; ([A-Za-z0-9\-]+)")
LOF_RE = re.compile(r"Ter\b|fs\b|fsTer|\*|splice|Splice|del\b|c\.\d+[+-][12][ACGT>]", re.I)
SWISNF = ["ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1"]


SV_CC_PREFIX = "Sequence variation:"


def sv_from_cc(cc_field):
    """Cellosaurus 'cc' TSV field ('|'-separated 'Topic: text' comments) -> the 'Sequence variation' entries, joined with '|'
    in the same shape as the (empty in the real download) 'sv' column, so parse_sv can read it."""
    items = []
    for item in (cc_field or "").split("|"):
        item = item.strip()
        if item.startswith(SV_CC_PREFIX):
            items.append(item[len(SV_CC_PREFIX):].strip().rstrip("."))
    return "|".join(items)


def parse_sv(sv_field):
    """Cellosaurus 'sv' TSV field -> list of dict(type, genes, text)."""
    out = []
    for item in (sv_field or "").split("|"):
        item = item.strip()
        if not item:
            continue
        typ = item.split(";")[0].strip()
        out.append(dict(type=typ, genes=HGNC_RE.findall(item), text=item))
    return out


def _homdel(t):
    return "homozygous" in t.lower()


def cello_carrier(key, sv_items, cc=""):
    """True if the Cellosaurus sequence-variation list documents the genotype `key` (never returns False: absence is unknown)."""
    def of(genes, pred):
        return any(set(v["genes"]) & set(genes) and pred(v) for v in sv_items)
    mut = lambda v: v["type"] == "Mutation"
    nonsyn = lambda v: mut(v) and not re.search(r"p\.\w+\d+=|silent|Simple;?\s*$", v["text"]) and "p." in v["text"]
    dele = lambda v: v["type"] == "Gene deletion"
    if key == "BRAF_V600E":
        return of(["BRAF"], lambda v: mut(v) and "p.Val600Glu" in v["text"])
    if key == "RAS_HOTSPOT":
        return of(["KRAS", "NRAS", "HRAS"], lambda v: mut(v) and re.search(r"p\.(Gly12|Gly13|Gln61)[A-Z][a-z]{2}", v["text"]) is not None)
    if key == "TP53":
        return of(["TP53"], lambda v: nonsyn(v) or (dele(v) and _homdel(v["text"])))
    if key == "TERT_PROMOTER":
        return of(["TERT"], lambda v: mut(v) and re.search(r"c\.1?-(124|146)C>T|\bC2(28|50)T\b", v["text"]) is not None)
    if key == "EIF1AX":
        return of(["EIF1AX"], nonsyn)
    if key == "MTAP_DEL":
        return of(["MTAP"], lambda v: dele(v) and _homdel(v["text"]))
    if key == "CDKN2A_DEL":
        return of(["CDKN2A"], lambda v: dele(v) and _homdel(v["text"]))
    if key == "PI3K_AXIS":
        return (of(["PIK3CA"], lambda v: mut(v) and re.search(r"p\.(Glu542|Glu545|His1047)", v["text"]) is not None)
                or of(["PTEN"], lambda v: (mut(v) and LOF_RE.search(v["text"]) is not None) or (dele(v) and _homdel(v["text"]))))
    if key in ("SWISNF_LOSS", "NF2_LOSS"):
        genes = SWISNF if key == "SWISNF_LOSS" else ["NF2"]
        return of(genes, lambda v: (mut(v) and LOF_RE.search(v["text"]) is not None) or (dele(v) and _homdel(v["text"])))
    if key == "MMR_OR_TMBH":
        return (of(MMR_GENES, lambda v: (mut(v) and LOF_RE.search(v["text"]) is not None) or (dele(v) and _homdel(v["text"])))
                or re.search(r"Microsatellite instability: (Instable|MSI-H)", cc or "") is not None)
    if key in FUSION_GROUPS:
        return of(FUSION_GROUPS[key], lambda v: v["type"] == "Gene fusion")
    raise KeyError(key)


def str_marker_count(str_field):
    names = set()
    for item in (str_field or "").split("|"):
        m = re.match(r"\s*([^:]+):\s*\S", item)
        if m and not item.lower().startswith(("source", "amelogenin")):
            names.add(m.group(1).strip())
    return len(names)


def str_signature(str_field):
    """Order-independent exact signature of the first listed allele set per marker (used only to detect identical profiles)."""
    sig = {}
    for item in (str_field or "").split("|"):
        m = re.match(r"\s*([^:]+):\s*([^(]+)", item)
        if m and not item.lower().startswith(("source", "amelogenin")):
            sig.setdefault(m.group(1).strip(), m.group(2).strip())
    return tuple(sorted(sig.items()))


def norm(s):
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


ATC_RE = re.compile(r"anaplastic|undifferentiated", re.I)


def build_model_universe(cello_rows, depmap_models):
    """cello_rows: Cellosaurus TSV rows (dict). depmap_models: list of dict(ModelID, PatientID, CellLineName, StrippedCellLineName,
    OncotreeCode). Returns a list of model dicts, one per (merged) line, with source labels and flags."""
    by_dep, by_name = {}, {}
    for d in depmap_models:
        by_dep[d["ModelID"]] = d
        by_name[norm(d["StrippedCellLineName"] or d["CellLineName"])] = d["ModelID"]
    models, used_dep = [], set()
    for r in cello_rows:
        if "9606" not in r.get("ox", ""):
            continue                                              # human only
        dep_id = None
        m = re.search(r"DepMap; (ACH-\d+)", r.get("dr", ""))
        if m and m.group(1) in by_dep:
            dep_id = m.group(1)
        else:
            for nm in [r["id"]] + [x.strip() for x in r.get("sy", "").split(";")]:
                if norm(nm) in by_name:
                    dep_id = by_name[norm(nm)]
                    break
        models.append(dict(name=r["id"], cello_ac=r["ac"], depmap_id=dep_id, row=r))
        if dep_id:
            used_dep.add(dep_id)
    for d in depmap_models:
        if d["ModelID"] not in used_dep:
            models.append(dict(name=d["StrippedCellLineName"] or d["CellLineName"], cello_ac=None, depmap_id=d["ModelID"], row=None))
    out = []
    for m in models:
        r, dep = m["row"], by_dep.get(m["depmap_id"])
        cc = (r or {}).get("cc", "")
        prob = re.search(r"Problematic cell line: ([^|]*)", cc)
        category = (r or {}).get("ca", "")
        dis = (r or {}).get("di", "")
        cello_atc = bool(r) and bool(ATC_RE.search(dis))
        dep_atc = bool(dep) and dep.get("OncotreeCode") == "THAP"
        hist = ("ATC" if (cello_atc and (dep_atc or not dep)) or (dep_atc and not r) or (cello_atc and dep_atc) else "OTHER_THYROID")
        conflict_hist = bool(r) and bool(dep) and (cello_atc != dep_atc)
        if conflict_hist:
            hist = "OTHER_THYROID"
        out.append(dict(name=m["name"], cello_ac=m["cello_ac"], depmap_id=m["depmap_id"],
                        patient_id=(dep or {}).get("PatientID") or "", histotype=hist, histotype_conflict=conflict_hist,
                        in_cellosaurus=bool(r), is_cancer=(category == "Cancer cell line") or bool(dep),
                        problematic=prob.group(1).strip() if prob else "",
                        str_markers=str_marker_count((r or {}).get("str", "")), str_sig=str_signature((r or {}).get("str", "")),
                        oi=[x.strip() for x in (r or {}).get("oi", "").split(";") if x.strip()],
                        sv=parse_sv((r or {}).get("sv", "") or sv_from_cc(cc)), cc=cc))
    return out


def donor_groups(models):
    """Union-find over: shared DepMap PatientID, shared Cellosaurus 'originate from same individual' accession, identical full STR."""
    parent = list(range(len(models)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a, b):
        parent[find(a)] = find(b)
    keys = {}
    for i, m in enumerate(models):
        ks = []
        if m["patient_id"]:
            ks.append("P:" + m["patient_id"])
        if m["cello_ac"]:
            ks.append("A:" + m["cello_ac"])
        ks += ["A:" + a for a in m["oi"]]
        if m["str_markers"] >= CFG["STR_MIN_MARKERS"]:
            ks.append("S:" + repr(m["str_sig"]))
        for k in ks:
            if k in keys:
                union(i, keys[k])
            else:
                keys[k] = i
    return [find(i) for i in range(len(models))]


def genotype_call(model, key, dep_state):
    """-> (state, source): state 'CARRIER' | 'NONCARRIER' | 'UNKNOWN' | 'CONFLICT'. dep_state: 1/0/-1/None from DepMap.
    DepMap wins where it makes a clear call; Cellosaurus fills in where DepMap is ambiguous or has no call; a clear DepMap
    wild-type against a Cellosaurus-documented variant is a CONFLICT and is counted in neither arm."""
    cc = cello_carrier(key, model["sv"], model["cc"]) if (model["in_cellosaurus"]) else False
    if key == "TERT_PROMOTER" and dep_state == 0:
        dep_state = -1                                   # absence of a promoter call cannot be told from absence of coverage
    if dep_state == 1:
        return ("CARRIER", "DepMap")
    if dep_state == 0:
        return ("CONFLICT", "DepMap-WT/Cellosaurus-variant") if cc else ("NONCARRIER", "DepMap")
    return ("CARRIER", "Cellosaurus") if cc else ("UNKNOWN", "")


def count_models(models, key, dep_states):
    """dep_states: {depmap_id: state for this key}. Returns counts and the list of qualifying models."""
    groups = donor_groups(models)
    cnt = dict(atc_auth=set(), atc_unverified=set(), other_thyroid_auth=set(), conflict=[], problematic_carrier=[], noncancer_carrier=[])
    rows = []
    for g, m in zip(groups, models):
        st, src = genotype_call(m, key, dep_states.get(m["depmap_id"]) if m["depmap_id"] else None)
        rows.append(dict(model=m["name"], cello_ac=m["cello_ac"], depmap_id=m["depmap_id"], histotype=m["histotype"], state=st, source=src,
                         problematic=m["problematic"], str_markers=m["str_markers"], donor=g))
        if st == "CONFLICT":
            cnt["conflict"].append(m["name"])
            continue
        if st != "CARRIER":
            continue
        if m["problematic"]:
            cnt["problematic_carrier"].append(m["name"])
            continue
        if not m["is_cancer"]:
            cnt["noncancer_carrier"].append(m["name"])
            continue
        auth = m["in_cellosaurus"] and m["str_markers"] >= CFG["STR_MIN_MARKERS"]
        if m["histotype"] == "ATC":
            (cnt["atc_auth"] if auth else cnt["atc_unverified"]).add(g)
        elif auth:
            cnt["other_thyroid_auth"].add(g)
    return dict(n_atc_auth=len(cnt["atc_auth"]), n_atc_unverified=len(cnt["atc_unverified"] - cnt["atc_auth"]),
                n_other_thyroid_auth=len(cnt["other_thyroid_auth"]), conflicts=";".join(cnt["conflict"]),
                excluded_problematic=";".join(cnt["problematic_carrier"]), excluded_noncancer=";".join(cnt["noncancer_carrier"])), rows


def model_tier(n):
    return "ABSENT" if n == 0 else "POOR" if n <= CFG["MODEL_POOR_MAX"] else "SUPPORTED"


# --- DepMap genotype states for thyroid-origin models -------------------------------------------
def depmap_thyroid_states(log=print):
    import numpy as np
    import pandas as pd
    A = _load("gapanalyse", "EXPLORATORY_atc_genotype_dependencies_analyse.py")
    model = pd.read_csv(os.path.join(ROOT, A.DATA["model"][0]))
    thy = model[model["OncotreeLineage"] == "Thyroid"].copy()
    ids = list(thy["ModelID"])
    mut = pd.read_csv(os.path.join(ROOT, A.DATA["mutations"][0]),
                      usecols=["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "VepImpact", "Hotspot", "LikelyLoF", "Pos"], low_memory=False)
    mut["Hotspot"] = mut["Hotspot"].astype(str) == "True"
    mut["LikelyLoF"] = mut["LikelyLoF"].astype(str) == "True"
    cp = os.path.join(ROOT, A.DATA["cn"][0])
    ccols = pd.read_csv(cp, nrows=0).columns.tolist()
    want = {"CDKN2A", "MTAP", "PTEN", "NF2", "TP53"} | set(A.SWISNF) | set(MMR_GENES)
    sel = [c for c in ccols[1:] if A.symbol_of(c) in want]
    cn = pd.read_csv(cp, usecols=[ccols[0]] + sel, index_col=0)
    ratio = 2.0 ** cn - 1.0
    ratio.columns = [A.symbol_of(c) for c in ratio.columns]
    ratio = ratio.reindex(ids)
    G = A.build_genotypes(mut, ratio, ids)
    M = mut[mut.ModelID.isin(set(ids))]
    idx = pd.Index(ids)
    eif = M[(M.HugoSymbol == "EIF1AX") & M.VepImpact.isin(["HIGH", "MODERATE"])]
    anyeif = M[M.HugoSymbol == "EIF1AX"]
    s = pd.Series(0, index=idx, dtype=np.int8)
    s[idx.isin(set(anyeif.ModelID))] = -1
    s[idx.isin(set(eif.ModelID))] = 1
    G["EIF1AX"] = s
    mm = M[M.HugoSymbol.isin(MMR_GENES) & M.LikelyLoF]
    mmr = pd.Series(0, index=idx, dtype=np.int8)
    for g in MMR_GENES:
        r = ratio[g].reindex(idx) if g in ratio.columns else pd.Series(np.nan, index=idx)
        mmr[(r <= CFG["CN_DEL"]).fillna(False).to_numpy()] = 1
        mmr[((r > CFG["CN_DEL"]) & (r < CFG["CN_WT"])).fillna(False).to_numpy() & (mmr == 0).to_numpy()] = -1
    mmr[idx.isin(set(mm.ModelID))] = 1
    coding = M[M.VepImpact.isin(["HIGH", "MODERATE"])].groupby("ModelID").size().reindex(idx).fillna(0)
    tmb = coding >= CFG["DEPMAP_TMB_COUNT"]
    G["MMR_OR_TMBH"] = np.where((mmr == 1) | tmb, 1, np.where(mmr == 0, 0, -1)).astype(np.int8)
    return G, thy


# ----------------------------------------------------------------------------------------------
# Trial layer
# ----------------------------------------------------------------------------------------------
def read_manifest(rawdir):
    return [json.loads(x) for x in open(os.path.join(rawdir, "manifest.jsonl"))]


def _txt(x):
    return x if isinstance(x, str) else ""


def trial_record(study):
    p = study["protocolSection"]
    idm, st, cm, dm, am, em, desc = (p.get(k, {}) for k in ("identificationModule", "statusModule", "conditionsModule", "designModule",
                                                            "armsInterventionsModule", "eligibilityModule", "descriptionModule"))
    elig = _txt(em.get("eligibilityCriteria"))
    m = re.search(r"exclusion criteria", elig, re.I)
    inc, exc = (elig[:m.start()], elig[m.start():]) if m else (elig, "")
    ints = am.get("interventions", []) or []
    names = [i.get("name", "") for i in ints] + [o for i in ints for o in (i.get("otherNames") or [])]
    arms = " ".join(_txt(a.get("description")) + " " + _txt(a.get("label")) for a in (am.get("armGroups") or []))
    return dict(nct=idm.get("nctId"), brief_title=_txt(idm.get("briefTitle")), official_title=_txt(idm.get("officialTitle")),
                status=st.get("overallStatus"), verified=st.get("statusVerifiedDate", ""), last_update=(st.get("lastUpdatePostDateStruct") or {}).get("date", ""),
                study_type=dm.get("studyType"), phases=dm.get("phases") or [], conditions=cm.get("conditions") or [],
                keywords=cm.get("keywords") or [], summary=_txt(desc.get("briefSummary")), description=_txt(desc.get("detailedDescription")),
                inclusion=inc, exclusion=exc, min_age=_txt(em.get("minimumAge")), max_age=_txt(em.get("maximumAge")),
                std_ages=em.get("stdAges") or [], interventions=names, arms=arms)


def full_text(t):
    return " ".join([t["brief_title"], t["official_title"], " ".join(t["conditions"]), " ".join(t["keywords"]), t["summary"],
                     t["description"], t["inclusion"], t["exclusion"], t["arms"], " ".join(t["interventions"])])


def candidate_trials(records_by_subtype):
    """records_by_subtype: {subtype_id: [trial_record]} -> list of (subtype_id, record, matched_agents). Local filters in the
    pre-registered order: interventional; phase 1-4; a listed agent among interventions/arms/titles; subtype biomarker regex (recall filter only)."""
    out = []
    for st in F.SUBTYPES:
        bio = re.compile(st["bio"], re.I)
        seen = set()
        for t in records_by_subtype.get(st["id"], []):
            if t["nct"] in seen or t["study_type"] != "INTERVENTIONAL" or not (set(t["phases"]) & F.PHASES_OK):
                continue
            hay = " ".join(t["interventions"] + [t["arms"], t["official_title"], t["brief_title"]]).lower()
            agents = [a for a, _ in st["agents"] if a.lower() in hay]
            if not agents or not bio.search(full_text(t)):
                continue
            seen.add(t["nct"])
            out.append((st["id"], t, agents))
    return out


THY_RE = re.compile(r"thyroid", re.I)
SOLID_RE = re.compile(r"solid (tumou?rs?|malignanc)|advanced (cancer|malignanc)|any (tumou?r|cancer|histology)|tumou?r[- ]agnostic|histology[- ]agnostic|pan[- ]tumou?r|basket", re.I)
CATCH_RE = re.compile(r"other (advanced )?solid (tumou?rs?|malignanc)", re.I)


def snippets(text, rx, width=140, limit=4):
    out = []
    for m in rx.finditer(text or ""):
        a, b = max(0, m.start() - width), min(len(text), m.end() + width)
        out.append(re.sub(r"\s+", " ", text[a:b]).strip())
        if len(out) >= limit:
            break
    return " || ".join(out)


def eligibility_rows(cands):
    """One row per distinct NCT (blind to subtype, agent, status). Auto columns are aids, not decisions."""
    seen, rows = set(), []
    for _sid, t, _a in cands:
        if t["nct"] in seen:
            continue
        seen.add(t["nct"])
        rows.append(dict(nct=t["nct"], brief_title=t["brief_title"], conditions="; ".join(t["conditions"]), keywords="; ".join(t["keywords"]),
                         min_age=t["min_age"], max_age=t["max_age"], std_ages="; ".join(t["std_ages"]),
                         thyroid_in_conditions_or_title=bool(THY_RE.search(" ".join(t["conditions"] + t["keywords"] + [t["brief_title"], t["official_title"]]))),
                         thyroid_snippets_inclusion=snippets(t["inclusion"], THY_RE), thyroid_snippets_exclusion=snippets(t["exclusion"], THY_RE),
                         solid_tumour_snippets=snippets(t["inclusion"] + " " + " ".join(t["conditions"]) + " " + t["brief_title"], SOLID_RE),
                         catchall_snippets=snippets(t["inclusion"] + " " + t["arms"], CATCH_RE),
                         inclusion_text=t["inclusion"], exclusion_text=t["exclusion"]))
    return rows


def match_rows(cands):
    rows = []
    for sid, t, agents in cands:
        st = F.SUBTYPE_BY_ID[sid]
        rx = re.compile(st["bio"], re.I)
        rows.append(dict(nct=t["nct"], subtype=sid, genotype=st["name"], listed_agents_in_record="; ".join(agents), brief_title=t["brief_title"],
                         conditions="; ".join(t["conditions"]), biomarker_snippets_inclusion=snippets(t["inclusion"], rx),
                         biomarker_snippets_title_arms=snippets(t["brief_title"] + " " + t["official_title"] + " " + t["arms"], rx),
                         biomarker_snippets_exclusion=snippets(t["exclusion"], rx)))
    return rows


def fda_rows(rawdir, manifest):
    rows = []
    for m in manifest:
        if not m["label"].startswith("fda_label_"):
            continue
        generic = m["label"][len("fda_label_"):]
        try:
            d = json.load(open(os.path.join(rawdir, m["file"])))
        except Exception:
            continue
        for sid in [s["id"] for s in F.SUBTYPES if generic in s["approved"]]:
            st = F.SUBTYPE_BY_ID[sid]
            hits = [r for r in d.get("results", []) if generic in " ".join(r.get("openfda", {}).get("generic_name", [])).lower()]
            if not hits:
                rows.append(dict(subtype=sid, generic=generic, set_id="", effective_time="", brand="", indications="", biomarker_hit="", thyroid_snippets="", solid_snippets=""))
            for r in hits:
                ind = " ".join(r.get("indications_and_usage", []))
                rx = re.compile(st["bio"], re.I)
                rows.append(dict(subtype=sid, generic=generic, set_id=r.get("set_id", ""), effective_time=r.get("effective_time", ""),
                                 brand="; ".join(r.get("openfda", {}).get("brand_name", [])), indications=ind,
                                 biomarker_hit=bool(rx.search(ind)), thyroid_snippets=snippets(ind, THY_RE), solid_snippets=snippets(ind, SOLID_RE)))
    return rows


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


def make_coding_sheet(path, rows, code_cols):
    """Shuffled (seeded) sheet with blank coder columns. Two coders fill their own copy; neither sees the other's codes."""
    rng = random.Random(CFG["SEED"])
    rows = list(rows)
    rng.shuffle(rows)
    for i, r in enumerate(rows, 1):
        r["row_id"] = f"R{i:04d}"
        for c in code_cols:
            r[c] = ""
    cols = ["row_id"] + [k for k in rows[0].keys() if k != "row_id"] if rows else []
    write_csv(path, rows, cols)
    return rows


def merge_coders(rowsA, rowsB, key_cols, code_fields):
    """Join coder files by key; returns merged rows, agreement per field, and the adjudication list."""
    b = {tuple(r[k] for k in key_cols): r for r in rowsB}
    merged = []
    for r in rowsA:
        k = tuple(r[c] for c in key_cols)
        if k not in b:
            raise ValueError(f"row {k} missing from coder B")
        m = {c: r[c] for c in key_cols}
        for f in code_fields:
            m[f + "_A"], m[f + "_B"] = r.get(f, "").strip(), b[k].get(f, "").strip()
        merged.append(m)
    return merged


# ----------------------------------------------------------------------------------------------
# Classification (pure functions; unit-tested)
# ----------------------------------------------------------------------------------------------
def months_between(ym, snapshot_ym):
    try:
        y1, m1 = map(int, ym.split("-")[:2])
        y2, m2 = map(int, snapshot_ym.split("-")[:2])
        return (y2 - y1) * 12 + (m2 - m1)
    except Exception:
        return None


def is_eligible_ok(code, flag):
    """Primary rule: thyroid-named, or a solid-tumour basket that is not a catch-all cohort."""
    return (code == "TN" and not flag.startswith("X")) or (code == "SB" and flag != "CATCHALL")


def classify_drug(approvals, trials, snapshot_ym):
    """approvals: list of approval codes (A1/A2/A3/A0) for this subtype. trials: list of dict(status, verified, match, elig, flag).
    Returns dict(D, n_open_matched, n_open_eligible, n_closed_matched, d2_only_stale, partial_only)."""
    matched = [t for t in trials if t["match"] in ("FULL", "PARTIAL")]
    open_m = [t for t in matched if t["status"] in F.OPEN_STATUSES]
    open_ok = [t for t in open_m if is_eligible_ok(t["elig"], t["flag"])]
    closed = [t for t in matched if t["status"] not in F.OPEN_STATUSES]

    def stale(t):
        mb = months_between(t["verified"], snapshot_ym)
        return mb is not None and mb > F.STALE_MONTHS
    if any(a in ("A1", "A2") for a in approvals):
        D = "D1"
    elif open_ok:
        D = "D2"
    elif open_m:
        D = "D3"
    else:
        D = "D4"
    return dict(D=D, n_open_matched=len(open_m), n_open_eligible=len(open_ok), n_closed_matched=len(closed),
                d2_only_stale=(D == "D2" and all(stale(t) for t in open_ok)),
                partial_only=(D in ("D2", "D3") and all(t["match"] == "PARTIAL" for t in (open_ok or open_m))),
                n_catchall_open=sum(1 for t in open_m if t["elig"] == "SB" and t["flag"] == "CATCHALL"),
                n_approved_codes="/".join(sorted(set(approvals))))


def gap_row(sub_id, patient, drug, n_models):
    gate = patient["patient_gate"]
    D = drug["D"]
    tier = model_tier(n_models)
    gap = "PRIORITY GAP" if gate == "PASS" and D == "D4" else "GAP (agent exists, thyroid not eligible/unclear)" if gate == "PASS" and D == "D3" else \
          "COVERED (trial, thyroid eligible)" if D == "D2" else "COVERED (approved)" if D == "D1" else \
          "LOW-FREQUENCY/NOT ESTIMABLE (not prioritised)" if D in ("D3", "D4") else ""
    return dict(subtype=sub_id, patient_gate=gate, drug_class=D, drug_label=D_LABEL[D], model_tier=tier, n_models=n_models,
                gap_summary=gap, final_label=f"{D} | {tier} (n={n_models})")


def evaluate_controls(table):
    """table: {subtype_id: gap_row dict}. Returns list of (control, expected, observed, pass)."""
    rep = []
    for sid in F.CONTROLS["positive_approved_thyroid"]:
        rep.append((f"{sid} approved with thyroid label", "D1", table[sid]["drug_class"], table[sid]["drug_class"] == "D1"))
    for sid in F.CONTROLS["positive_tumour_agnostic"]:
        rep.append((f"{sid} tumour-agnostic approval", "D1", table[sid]["drug_class"], table[sid]["drug_class"] == "D1"))
    for sid in F.CONTROLS["approved_elsewhere_only"]:
        rep.append((f"{sid} approved for other tumours only must NOT be D1", "not D1", table[sid]["drug_class"], table[sid]["drug_class"] != "D1"))
    for sid in F.CONTROLS["negative"]:
        rep.append((f"{sid} negative control (no matched agent)", "D4", table[sid]["drug_class"], table[sid]["drug_class"] == "D4"))
    return rep


# ----------------------------------------------------------------------------------------------
# --selftest
# ----------------------------------------------------------------------------------------------
def synthetic_ct(nct, title, status, phases, conds, inc, exc, interventions, ver="2026-06", min_age="18 Years", std=("ADULT", "OLDER_ADULT")):
    return {"protocolSection": {"identificationModule": {"nctId": nct, "briefTitle": title},
                                "statusModule": {"overallStatus": status, "statusVerifiedDate": ver, "lastUpdatePostDateStruct": {"date": ver + "-01"}},
                                "conditionsModule": {"conditions": conds},
                                "designModule": {"studyType": "INTERVENTIONAL", "phases": phases},
                                "armsInterventionsModule": {"interventions": [{"name": i} for i in interventions]},
                                "eligibilityModule": {"eligibilityCriteria": "Inclusion Criteria:\n" + inc + "\nExclusion Criteria:\n" + exc, "minimumAge": min_age, "stdAges": list(std)}}}


def selftest(outdir):
    os.makedirs(outdir, exist_ok=True)
    fails = []

    def ok(name, cond):
        print(("PASS " if cond else "FAIL ") + name)
        if not cond:
            fails.append(name)

    # exact intervals (reference values: scipy.stats.beta.ppf)
    lo, hi = clopper_pearson(0, 10)
    ok("CP 0/10", abs(lo) < 1e-9 and abs(hi - 0.3084971) < 1e-5)
    lo, hi = clopper_pearson(5, 10)
    ok("CP 5/10", abs(lo - 0.1870860) < 1e-5 and abs(hi - 0.8129140) < 1e-5)
    lo, hi = clopper_pearson(44, 187)
    ok("CP 44/187 (BRAF V600E pooled)", abs(lo - 0.1765) < 5e-4 and abs(hi - 0.3027) < 5e-4)
    ok("CP n=0 is nan", math.isnan(clopper_pearson(0, 0)[0]))
    ok("Fisher 70% vs 31%-like table is highly significant", fisher_two_sided(23, 10, 47, 107) < 1e-3)
    ok("Fisher symmetric/identical rows p=1", abs(fisher_two_sided(5, 5, 5, 5) - 1.0) < 1e-9)
    # patient tabulation, gate, flags
    t = tabulate({"thyroid_mskcc_2016": (23, 33), "thyroid_gatci_2024": (47, 154)})
    ok("pooled counts and TP53-like discordance flag", t["k_pooled"] == 70 and t["n_pooled"] == 187 and t["cohort_flag"] == "DISCORDANT" and t["patient_gate"] == "PASS")
    ok("one-cohort-only flag and n<30 not estimable", tabulate({"thyroid_mskcc_2016": (10, 13), "thyroid_gatci_2024": (0, 0)})["patient_gate"] == "NOT_ESTIMABLE")
    ok("below-floor gate", tabulate({"thyroid_mskcc_2016": (0, 33), "thyroid_gatci_2024": (1, 154)})["patient_gate"] == "BELOW_FLOOR")
    ok("EIF1AX-like boundary 8/187 is BELOW_FLOOR (lower bound 1.86%)", tabulate({"thyroid_mskcc_2016": (3, 33), "thyroid_gatci_2024": (5, 154)})["patient_gate"] == "BELOW_FLOOR")
    # patient components, strict AND
    r = dict(study="s", group="ATC", patient="p", BRAF_V600E="1", RAS_HOTSPOT="0", TP53_ANY_NONSYN="1", CDKN2A_HOMDEL="1", MTAP_HOMDEL="NA",
             TERT_PROMOTER="NA", PIK3CA_HOTSPOT="0", PTEN_LOSS="1", SWISNF_LOSS="0", NF2_LOSS="0", EIF1AX_MUT="0")
    c = derive_components(r)
    ok("derived components (PI3K axis, strict-AND context classes)", c["PI3K_AXIS"] == 1 and c["C1_BRAF_V600E_and_TP53"] == 1 and c["C3_CDKN2A_MTAP_codeleted"] is None)
    # extra patient calls on synthetic cBioPortal files
    d = os.path.join(outdir, "cbio")
    os.makedirs(d, exist_ok=True)
    panel = {"NTRK1", "NTRK2", "NTRK3", "RET", "ALK", "MLH1", "MSH2", "MSH6", "PMS2"}
    for s in PATIENT_STUDIES:
        msk = s == "thyroid_mskcc_2016"
        clin = []
        for sid, pid, extra in [("S1", "P1", {"TMB_NONSYNONYMOUS": "12.0"}), ("S2", "P2", {"TMB_NONSYNONYMOUS": "2.0"}), ("S3", "P3", {})]:
            base = {"ONCOTREE_CODE": "THAP"} if msk else {"TISSUE_TYPE": "ATC"}
            for k, v in {**base, **extra}.items():
                clin.append({"sampleId": sid, "patientId": pid, "clinicalAttributeId": k, "value": v})
        json.dump(clin, open(os.path.join(d, f"{s}_clin_sample.json"), "w"))
        json.dump([{"sampleId": "S1", "genePanelId": "IMPACT341"}, {"sampleId": "S2", "genePanelId": "IMPACT341"}, {"sampleId": "S3", "genePanelId": None}],
                  open(os.path.join(d, f"{s}_genepanel.json"), "w"))
        json.dump([{"sampleId": "S2", "gene": {"hugoGeneSymbol": "MSH6"}, "mutationType": "Nonsense_Mutation"}], open(os.path.join(d, f"{s}_mut.json"), "w"))
        json.dump([], open(os.path.join(d, f"{s}_cna.json"), "w"))
    sv = [{"sampleId": "S1", "studyId": "thyroid_mskcc_2016", "site1HugoSymbol": "NTRK3", "site2HugoSymbol": "ETV6", "svStatus": "SOMATIC"},
          {"sampleId": "S3", "studyId": "thyroid_mskcc_2016", "site1HugoSymbol": "RET", "site2HugoSymbol": "CCDC6", "svStatus": "SOMATIC"},
          {"sampleId": "S2", "studyId": "thyroid_mskcc_2016", "site1HugoSymbol": "ALK", "site2HugoSymbol": "ALK", "svStatus": "SOMATIC"}]
    ex = extra_patient_calls(d, sv, panel)
    ok("TMB-high patient positive", ex[("thyroid_mskcc_2016", "P1")]["MMR_OR_TMBH"] == 1)
    ok("MMR truncating patient positive despite low TMB", ex[("thyroid_mskcc_2016", "P2")]["MMR_OR_TMBH"] == 1)
    ok("NTRK fusion carrier on panel sample", ex[("thyroid_mskcc_2016", "P1")]["NTRK_FUSION"] == 1 and ex[("thyroid_mskcc_2016", "P2")]["NTRK_FUSION"] == 0)
    ok("fusion not assessable in exome-like (non-panel) sample and in GATCI", ex[("thyroid_mskcc_2016", "P3")]["RET_FUSION"] is None and ex[("thyroid_gatci_2024", "P1")]["NTRK_FUSION"] is None)
    ok("intragenic ALK-ALK record is not a fusion", ex[("thyroid_mskcc_2016", "P2")]["ALK_FUSION"] == 0)
    # Cellosaurus sequence-variation parsing
    sv_items = parse_sv("Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A); Zygosity=Heterozygous (PubMed=1)|"
                        "Gene deletion; HGNC; HGNC:7413; MTAP; Zygosity=Homozygous (PubMed=2)|"
                        "Gene fusion; HGNC; HGNC:9967; RET; HGNC; HGNC:18736; CCDC6; Name=CCDC6-RET (PubMed=3)|"
                        "Mutation; HGNC; HGNC:11998; TP53; Simple; p.Arg175His (c.524G>A); Zygosity=Unspecified (PubMed=4)|"
                        "Mutation; HGNC; HGNC:7989; NF2; Simple; p.Arg57Ter (c.169C>T); Zygosity=Homozygous (PubMed=5)")
    ok("sv parse: BRAF V600E", cello_carrier("BRAF_V600E", sv_items))
    ok("sv parse: MTAP homozygous deletion", cello_carrier("MTAP_DEL", sv_items) and not cello_carrier("CDKN2A_DEL", sv_items))
    ok("sv parse: RET fusion, not NTRK", cello_carrier("RET_FUSION", sv_items) and not cello_carrier("NTRK_FUSION", sv_items))
    ok("sv parse: TP53 missense counts, NF2 nonsense counts as loss", cello_carrier("TP53", sv_items) and cello_carrier("NF2_LOSS", sv_items))
    ok("sv parse: RAS hotspot absent", not cello_carrier("RAS_HOTSPOT", sv_items))
    # real download format: the 'sv' column is empty and the entries sit in 'cc' as 'Sequence variation: ...' comments
    cc_real = ("Population: Caucasian; Italian.|Sequence variation: Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A); ClinVar=VCV000013961; Zygosity=Heterozygous (PubMed=30737244).|"
               "Sequence variation: Mutation; HGNC; HGNC:11998; TP53; Simple; p.His179Arg (c.536A>G); Zygosity=Homozygous (PubMed=1).|"
               "Sequence variation: Gene fusion; HGNC; HGNC:18782; CCDC6 + HGNC; HGNC:9967; RET; Name(s)=CCDC6-RET, RET/PTC1 (from parent cell line).|"
               "Microsatellite instability: Stable (MSS) (Sanger).|Omics: Karyotypic information.")
    cc_items = parse_sv(sv_from_cc(cc_real))
    ok("cc parse: 3 sequence-variation entries, other comments ignored", len(cc_items) == 3 and cc_items[0]["type"] == "Mutation" and cc_items[2]["type"] == "Gene fusion")
    ok("cc parse: BRAF V600E, TP53 and RET fusion read from cc; no RAS/NTRK", cello_carrier("BRAF_V600E", cc_items) and cello_carrier("TP53", cc_items)
       and cello_carrier("RET_FUSION", cc_items) and not cello_carrier("RAS_HOTSPOT", cc_items) and not cello_carrier("NTRK_FUSION", cc_items))
    ok("cc parse: empty cc gives no variants", parse_sv(sv_from_cc("Population: x.")) == [] and parse_sv(sv_from_cc("")) == [])
    str_ok = "Source(s): PubMed=1|Amelogenin: X|CSF1PO: 10|D13S317: 11|D16S539: 12|D18S51: 20|D21S11: 30|D3S1358: 15|D5S818: 11,14|D7S820: 11|TH01: 6"
    ok("STR marker count excludes amelogenin and source", str_marker_count(str_ok) == 9 and str_marker_count("Amelogenin: X") == 0)
    # model counting: ATC carrier authenticated; ATC carrier problematic; duplicate donor; conflict; DepMap-only; non-ATC thyroid
    def crow(name, ac, di, sv_, st=str_ok, cc="", ca="Cancer cell line", dr="", ox="9606; Homo sapiens (Human)", oi=""):
        return dict(id=name, ac=ac, sy="", ca=ca, di=di, sv=sv_, str=st, cc=cc, dr=dr, ox=ox, oi=oi)
    atc = "NCIt; C0; Thyroid gland anaplastic carcinoma"
    pap = "NCIt; C1; Thyroid gland papillary carcinoma"
    rows = [crow("LINEA", "CVCL_A", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", dr="DepMap; ACH-1"),
            crow("LINEB", "CVCL_B", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", cc="Problematic cell line: Misidentified.", dr="DepMap; ACH-2"),
            crow("LINEC", "CVCL_C", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", oi="CVCL_A"),     # same donor as LINEA
            crow("LINED", "CVCL_D", pap, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", st="Amelogenin: X|CSF1PO: 7", dr="DepMap; ACH-4"),
            crow("LINEE", "CVCL_E", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", st="", dr="DepMap; ACH-5"),     # no STR
            crow("LINEF", "CVCL_F", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", dr="DepMap; ACH-6", st=str_ok.replace("CSF1PO: 10", "CSF1PO: 9")),
            crow("MOUSE", "CVCL_M", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", ox="10090; Mus musculus")]
    dep = [dict(ModelID=f"ACH-{i}", PatientID=f"PT-{i}", CellLineName=f"X{i}", StrippedCellLineName=f"X{i}", OncotreeCode="THAP") for i in (1, 2, 4, 5, 6, 7)]
    dep[2]["OncotreeCode"] = "THPA"                                        # LINED: depmap says papillary: consistent with Cellosaurus papillary
    dep[5]["StrippedCellLineName"] = "DEPONLY"                              # ACH-7: DepMap-only ATC with a clear BRAF call, no Cellosaurus row
    models = build_model_universe(rows, dep)
    ok("mouse line excluded, DepMap-only line added", not any(m["name"] == "MOUSE" for m in models) and any(m["depmap_id"] == "ACH-7" and not m["in_cellosaurus"] for m in models))
    states = {"ACH-1": 1, "ACH-2": 1, "ACH-4": 1, "ACH-5": 1, "ACH-6": 0, "ACH-7": 1}
    cnt, detail = count_models(models, "BRAF_V600E", states)
    ok("model count: LINEA+LINEC are one donor; problematic excluded; no-STR unverified; conflict listed; non-ATC separate",
       cnt["n_atc_auth"] == 1 and cnt["n_atc_unverified"] == 2 and cnt["n_other_thyroid_auth"] == 0 and "LINEF" in cnt["conflicts"] and "LINEB" in cnt["excluded_problematic"])
    mcc = build_model_universe([crow("CCLINE", "CVCL_G", atc, "", cc=cc_real)], [])[0]
    ok("model universe reads Cellosaurus variants from cc when sv is empty (real format)", cello_carrier("BRAF_V600E", mcc["sv"]) and genotype_call(mcc, "BRAF_V600E", None) == ("CARRIER", "Cellosaurus"))
    mcc2 = build_model_universe([crow("CCLINE2", "CVCL_H", atc, "Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A)", cc=cc_real)], [])[0]
    ok("explicit sv column still honoured", len(mcc2["sv"]) == 1)
    ok("model tiers", model_tier(0) == "ABSENT" and model_tier(2) == "POOR" and model_tier(3) == "SUPPORTED")
    ok("TERT promoter DepMap wild-type is not trusted (treated as unknown)", genotype_call(models[0], "TERT_PROMOTER", 0)[0] == "UNKNOWN")
    ok("histotype conflict flagged and not counted as ATC", any(m["histotype_conflict"] for m in build_model_universe([crow("L", "CVCL_Z", atc, "", dr="DepMap; ACH-4")], dep)))
    # trial filters and sheets
    recs = [trial_record(synthetic_ct("NCT01", "BRAF V600E basket", "RECRUITING", ["PHASE2"], ["Solid Tumors"], "Any solid tumor with BRAF V600E.", "Uncontrolled thyroid disease.", ["Dabrafenib", "Trametinib"])),
            trial_record(synthetic_ct("NCT02", "Dabrafenib melanoma", "RECRUITING", ["PHASE2"], ["Melanoma"], "Melanoma with BRAF V600E.", "None", ["Dabrafenib"])),
            trial_record(synthetic_ct("NCT03", "Dabrafenib, no biomarker", "RECRUITING", ["PHASE2"], ["Sarcoma"], "Sarcoma.", "None", ["Dabrafenib"])),
            trial_record(synthetic_ct("NCT04", "Early phase", "RECRUITING", ["EARLY_PHASE1"], ["Melanoma"], "BRAF V600E.", "", ["Dabrafenib"])),
            trial_record(synthetic_ct("NCT05", "Other drug", "RECRUITING", ["PHASE2"], ["Melanoma"], "BRAF V600E.", "", ["Placebo"]))]
    cands = candidate_trials({"S01_BRAF_V600E": recs})
    ok("local trial filters keep only phase 1-4 trials with a listed agent and biomarker hit", [c[1]["nct"] for c in cands] == ["NCT01", "NCT02"])
    er = eligibility_rows(cands)
    ok("thyroid function in exclusion text is surfaced as a snippet, not decided", er[0]["thyroid_snippets_exclusion"] != "" and er[0]["thyroid_in_conditions_or_title"] is False)
    ok("solid-tumour snippet extracted", "solid tumor" in er[0]["solid_tumour_snippets"].lower())
    ok("match sheet row per (NCT, subtype)", len(match_rows(cands)) == 2)
    sh = make_coding_sheet(os.path.join(outdir, "sheet.csv"), er, ["coderA_code"])
    ok("coding sheet is shuffled with stable ids and blank code columns", sorted(r["row_id"] for r in sh) == ["R0001", "R0002"] and all(r["coderA_code"] == "" for r in sh))
    # agreement
    a = ["TN", "SB", "SB", "TX", "ND", "SB", "TX", "TN", "SB", "TX"]
    b = ["TN", "SB", "TX", "TX", "ND", "SB", "TX", "TN", "SB", "SB"]
    k = cohen_kappa(a, b)
    ok("Cohen kappa (hand computed (0.8-0.3)/0.7 = 0.7143)", abs(k - 0.7143) < 1e-3 and cohen_kappa(a, a) == 1.0)
    lo, hi = kappa_ci(a, b, 200, 1)
    ok("kappa bootstrap interval brackets the estimate", lo <= k <= hi + 1e-9)
    # classification
    OPEN, CLOSED = "RECRUITING", "COMPLETED"
    tr = lambda st, m, e, fl="", ver="2026-06": dict(status=st, verified=ver, match=m, elig=e, flag=fl)
    snap = "2026-12"
    ok("D1 when an A1/A2 approval exists", classify_drug(["A1"], [], snap)["D"] == "D1" and classify_drug(["A2"], [], snap)["D"] == "D1")
    ok("approved for other tumours only is not D1", classify_drug(["A3", "A0"], [], snap)["D"] == "D4")
    ok("D2: open matched trial, thyroid-named", classify_drug([], [tr(OPEN, "FULL", "TN")], snap)["D"] == "D2")
    ok("D2: open matched basket (not catch-all)", classify_drug([], [tr(OPEN, "FULL", "SB")], snap)["D"] == "D2")
    ok("catch-all basket alone is D3", classify_drug([], [tr(OPEN, "FULL", "SB", "CATCHALL")], snap)["D"] == "D3")
    ok("excluded / not determinable only is D3", classify_drug([], [tr(OPEN, "FULL", "TX", "X1_EXPLICIT"), tr(OPEN, "PARTIAL", "ND", "ND2_CONFLICT")], snap)["D"] == "D3")
    ok("TN with an exclusion-type flag is not eligible", classify_drug([], [tr(OPEN, "FULL", "TN", "X3_NONATC_THYROID_ONLY")], snap)["D"] == "D3")
    ok("closed or unmatched trials give D4 with closed count", classify_drug([], [tr(CLOSED, "FULL", "TN"), tr("ACTIVE_NOT_RECRUITING", "FULL", "TN"), tr(OPEN, "NONE", "TN")], snap)["D"] == "D4"
       and classify_drug([], [tr(CLOSED, "FULL", "TN")], snap)["n_closed_matched"] == 1)
    ok("stale-open flag", classify_drug([], [tr(OPEN, "FULL", "TN", ver="2023-01")], snap)["d2_only_stale"] is True)
    ok("partial-only flag", classify_drug([], [tr(OPEN, "PARTIAL", "TN")], snap)["partial_only"] is True)
    pg = dict(patient_gate="PASS")
    ok("priority gap: P pass, no matched agent", gap_row("X", pg, dict(D="D4"), 0)["gap_summary"] == "PRIORITY GAP")
    ok("gap: P pass, agent exists but thyroid not eligible", gap_row("X", pg, dict(D="D3"), 2)["gap_summary"].startswith("GAP"))
    ok("low frequency D4 is not prioritised", gap_row("X", dict(patient_gate="BELOW_FLOOR"), dict(D="D4"), 0)["gap_summary"].startswith("LOW"))
    ok("final label crosses drug class with model tier", gap_row("X", pg, dict(D="D2"), 3)["final_label"] == "D2 | SUPPORTED (n=3)")
    # controls
    good = {s: gap_row(s, pg, dict(D=d), 1) for s, d in [("S01_BRAF_V600E", "D1"), ("S12_NTRK_FUSION", "D1"), ("S13_RET_FUSION", "D1"), ("S14_ALK_FUSION", "D4"),
                                                         ("S05_EIF1AX", "D4"), ("S04_TERT_PROMOTER", "D4")]}
    ok("controls pass on a correct map", all(x[3] for x in evaluate_controls(good)))
    bad = dict(good)
    bad["S01_BRAF_V600E"] = gap_row("S01_BRAF_V600E", pg, dict(D="D2"), 1)
    bad["S14_ALK_FUSION"] = gap_row("S14_ALK_FUSION", pg, dict(D="D1"), 1)
    ok("controls fail when BRAF is not D1 or ALK is D1", [x[3] for x in evaluate_controls(bad)].count(False) == 2)
    # staging gate
    ok("hash gate (shared with fetch)", F.prereg_hash_ok("0" * 64, PREREG, PREREG_SHA) is False)
    print("SELFTEST " + ("FAILED: " + "; ".join(fails) if fails else "PASSED"))
    return 1 if fails else 0


# ----------------------------------------------------------------------------------------------
# --check (local only)
# ----------------------------------------------------------------------------------------------
def do_check():
    A = _load("gapanalyse", "EXPLORATORY_atc_genotype_dependencies_analyse.py")
    bad = []
    for key in ("model", "mutations", "cn", "patient_freq"):
        p, h = A.DATA[key]
        okh = os.path.exists(os.path.join(ROOT, p)) and F.sha256_file(os.path.join(ROOT, p)) == h
        print(("PASS " if okh else "FAIL ") + f"sha256 {p}")
        if not okh:
            bad.append(p)
    print(f"SPEC sha256 {F.spec_sha256()}; subtypes {len(F.SUBTYPES)}")
    tab = patient_layer(read_patient_calls())
    cmp_ = {("BRAF_V600E", 44, 187), ("RAS_HOTSPOT", 31, 187), ("EIF1AX_MUT", 8, 187), ("NF2_LOSS", 13, 187)}
    for nm, k, n in sorted(cmp_):
        okc = tab[nm]["k_pooled"] == k and tab[nm]["n_pooled"] == n
        print(("PASS " if okc else "FAIL ") + f"committed patient layer reproduces {nm} {k}/{n}")
        if not okc:
            bad.append(nm)
    print("no raw snapshot, trial record, Cellosaurus row or per-subtype model count was read; no network access in this script")
    print("ALL CHECKS PASSED" if not bad else "SOME CHECKS FAILED")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------
# --run (staged)
# ----------------------------------------------------------------------------------------------
def latest_raw(arg=None):
    if arg:
        return arg
    runs = sorted(d for d in os.listdir(RAW_ROOT) if os.path.exists(os.path.join(RAW_ROOT, d, "manifest.jsonl")))
    if not runs:
        sys.exit("no raw snapshot under data/atc_gap_map_raw/; run the fetch script --run first")
    return os.path.join(RAW_ROOT, runs[-1])


def load_ct_records(rawdir, manifest):
    by = {}
    for m in manifest:
        mm = re.match(r"ct_(S\d\d_[A-Z0-9_]+)_(.+)_p\d+$", m["label"])
        if not mm:
            continue
        d = json.load(open(os.path.join(rawdir, m["file"])))
        by.setdefault(mm.group(1), []).extend(trial_record(s) for s in d.get("studies", []))
    return by


def stage_run(rawdir):
    manifest = read_manifest(rawdir)
    info = json.load(open(os.path.join(rawdir, "RUN_INFO.json")))
    snapshot_ym = info["snapshot_utc"][:7]
    os.makedirs(CODING, exist_ok=True)
    # ---- patient layer
    sv = json.load(open(os.path.join(rawdir, [m for m in manifest if m["label"] == "cbioportal_msk_atc_structural_variants"][0]["file"])))
    extra = extra_patient_calls(COHORT_DIR, sv, _panel_genes())
    ptab = patient_layer(read_patient_calls(), extra)
    prow = [dict(component=k, **v) for k, v in sorted(ptab.items())]
    write_csv(os.path.join(OUT, "patient_layer.csv"), prow)
    # ---- trials: candidates and coding sheets
    ct = load_ct_records(rawdir, manifest)
    cands = candidate_trials(ct)
    write_csv(os.path.join(OUT, "trial_candidates_internal.csv"),
              [dict(subtype=s, nct=t["nct"], status=t["status"], verified=t["verified"], phases="|".join(t["phases"]), agents="; ".join(a), title=t["brief_title"]) for s, t, a in cands])
    el = eligibility_rows(cands)
    ma = match_rows(cands)
    fr = fda_rows(rawdir, manifest)
    sheets = {"eligibility": (el, ["code", "flag", "note"], ["nct"]), "match": (ma, ["code", "note"], ["nct", "subtype"]),
              "approval": (fr, ["code", "note"], ["subtype", "generic", "set_id"])}
    ready = True
    for name, (rows, cc, keys) in sheets.items():
        final = os.path.join(CODING, f"{name}_final.csv")
        if os.path.exists(final):
            continue
        ready = False
        pa, pb = (os.path.join(CODING, f"{name}_coderA.csv"), os.path.join(CODING, f"{name}_coderB.csv"))
        if not (os.path.exists(pa) and os.path.exists(pb)):
            blank = make_coding_sheet(os.path.join(CODING, f"{name}_sheet_template.csv"), [dict(r) for r in rows], [])
            tcols = ["row_id"] + [k for k in blank[0].keys() if k != "row_id"] + cc if blank else []
            for who in ("A", "B"):
                p = os.path.join(CODING, f"{name}_coder{who}.csv")
                if not os.path.exists(p):
                    write_csv(p, [dict(r, **{c: "" for c in cc}) for r in blank], tcols)
            print(f"STAGE 1: wrote {name} coding sheets (coderA/coderB copies, shuffled). Fill `code`" + (" and `flag`" if "flag" in cc else "") + " independently, then re-run.")
            continue
        A, B = read_csv(pa), read_csv(pb)
        fields = [c for c in cc if c != "note"]
        merged = merge_coders(A, B, keys, fields)
        unfilled = [m for m in merged if any(not m[f + "_A"] or not m[f + "_B"] for f in fields if f == "code")]
        if unfilled:
            print(f"STAGE 2: {name}: {len(unfilled)} rows have an empty code from a coder; finish coding first.")
            continue
        code_a, code_b = [m["code_A"] for m in merged], [m["code_B"] for m in merged]
        k = cohen_kappa(code_a, code_b)
        lo, hi = kappa_ci(code_a, code_b, CFG["BOOT"], CFG["SEED"])
        agree = sum(a == b for a, b in zip(code_a, code_b)) / len(code_a)
        disagree = [m for m in merged if any(m[f + "_A"] != m[f + "_B"] for f in fields)]
        write_csv(os.path.join(CODING, f"{name}_adjudication_list.csv"), [dict(m, final_code="", final_flag="", adjudication_note="") for m in disagree])
        json.dump(dict(sheet=name, n=len(merged), pct_agreement=agree, kappa=k, kappa_ci95=[lo, hi], kappa_min_pre_registered=CFG["KAPPA_MIN"],
                       n_disagree=len(disagree)), open(os.path.join(CODING, f"{name}_agreement.json"), "w"), indent=2)
        print(f"STAGE 2: {name}: n={len(merged)} agreement {agree:.3f} kappa {k:.3f} [{lo:.3f}, {hi:.3f}] disagreements {len(disagree)}"
              + ("; kappa BELOW the pre-registered minimum: report prominently and re-code after a manual addendum" if k < CFG["KAPPA_MIN"] else "")
              + (f"; adjudicate in {name}_adjudication_list.csv, then write {name}_final.csv (columns: key columns, code, flag)." if disagree else "."))
        if not disagree:
            write_csv(final, [dict({kk: m[kk] for kk in keys}, code=m["code_A"], flag=m.get("flag_A", "")) for m in merged])
            print(f"        no disagreement: {name}_final.csv written from the (identical) coder codes")
    # ---- models (independent of coding)
    models_done = model_layer(rawdir, manifest, ptab)
    if not all(os.path.exists(os.path.join(CODING, f"{n}_final.csv")) for n in sheets):
        print("STOP: gap_map.csv is written only after all three final coding files exist.")
        return 0
    final_stage(snapshot_ym, ptab, cands, models_done)
    return 0


def model_layer(rawdir, manifest, ptab):
    import numpy as np
    cello_rows = []
    for m in manifest:
        if m["label"].startswith("cellosaurus_thyroid_start"):
            n, header, rr = F.parse_cello_tsv(open(os.path.join(rawdir, m["file"]), encoding="utf-8", errors="replace").read())
            cello_rows.extend(rr)
    G, thy = depmap_thyroid_states()
    dep_models = thy[["ModelID", "PatientID", "CellLineName", "StrippedCellLineName", "OncotreeCode"]].fillna("").to_dict("records")
    models = build_model_universe(cello_rows, dep_models)
    out, detail_all = [], []
    keys = [(s["id"], s["cello"], s["depmap"]) for s in F.SUBTYPES] + [(c, None, None) for c in CONTEXT_CLASSES]
    for sid, ckey, dkey in keys:
        if sid in CONTEXT_CLASSES:
            comps = {"C1_BRAF_V600E_and_TP53": [("BRAF_V600E", "BRAF_V600E"), ("TP53", "TP53")], "C2_RAS_hotspot_and_TP53": [("RAS_HOTSPOT", "RAS_HOT"), ("TP53", "TP53")],
                     "C3_CDKN2A_MTAP_codeleted": [("CDKN2A_DEL", "CDKN2A_DEL"), ("MTAP_DEL", "MTAP_DEL")], "C4_TP53_and_TERT_promoter": [("TP53", "TP53"), ("TERT_PROMOTER", "TERT_PROM")]}[sid]
            # co-genotype: a model carries the class only if every component is a carrier by the same rule (DepMap first, Cellosaurus fill-in)
            per = [count_models(models, ck, {i: int(G.loc[i, dk]) for i in G.index} if dk else {})[1] for ck, dk in comps]
            rows = []
            for combo in zip(*per):
                st = [c["state"] for c in combo]
                rows.append(dict(combo[0], state="CARRIER" if all(x == "CARRIER" for x in st) else "CONFLICT" if "CONFLICT" in st else "OTHER"))
            cnt = _count_from_rows(rows, models)
            detail = rows
        else:
            dep = {i: int(G.loc[i, dkey]) for i in G.index} if dkey else {}
            cnt, detail = count_models(models, ckey, dep)
        out.append(dict(subtype=sid, **cnt, model_tier=model_tier(cnt["n_atc_auth"])))
        detail_all += [dict(subtype=sid, **d) for d in detail]
    write_csv(os.path.join(OUT, "models_by_subtype.csv"), out)
    write_csv(os.path.join(OUT, "models_by_line.csv"), detail_all)
    return {r["subtype"]: r for r in out}


def _count_from_rows(rows, models):
    by_name = {m["name"]: m for m in models}
    atc_auth, atc_unv, oth = set(), set(), set()
    prob = []
    for r in rows:
        if r["state"] != "CARRIER":
            continue
        m = by_name.get(r["model"])
        if not m:
            continue
        if m["problematic"]:
            prob.append(m["name"])
            continue
        if not m["is_cancer"]:
            continue
        auth = m["in_cellosaurus"] and m["str_markers"] >= CFG["STR_MIN_MARKERS"]
        if m["histotype"] == "ATC":
            (atc_auth if auth else atc_unv).add(r["donor"])
        elif auth:
            oth.add(r["donor"])
    return dict(n_atc_auth=len(atc_auth), n_atc_unverified=len(atc_unv - atc_auth), n_other_thyroid_auth=len(oth), conflicts="",
                excluded_problematic=";".join(prob), excluded_noncancer="")


def final_stage(snapshot_ym, ptab, cands, models):
    el = {r["nct"]: r for r in read_csv(os.path.join(CODING, "eligibility_final.csv"))}
    ma = {(r["nct"], r["subtype"]): r for r in read_csv(os.path.join(CODING, "match_final.csv"))}
    ap = read_csv(os.path.join(CODING, "approval_final.csv"))
    table, rows = {}, []
    for st in F.SUBTYPES:
        sid = st["id"]
        trials = []
        for s, t, _a in cands:
            if s != sid:
                continue
            m, e = ma.get((t["nct"], sid)), el.get(t["nct"])
            trials.append(dict(status=t["status"], verified=t["verified"], match=(m or {}).get("code", ""), elig=(e or {}).get("code", ""), flag=(e or {}).get("flag", "")))
        approvals = [r["code"] for r in ap if r["subtype"] == sid]
        drug = classify_drug(approvals, trials, snapshot_ym)
        pat = ptab.get(st["patient"]) or tabulate({x: (0, 0) for x in PATIENT_STUDIES})
        g = gap_row(sid, pat, drug, int(models[sid]["n_atc_auth"]))
        row = dict(g, name=st["name"], k_pooled=pat["k_pooled"], n_pooled=pat["n_pooled"], freq=pat["freq"], cp_lo=pat["cp_lo"], cp_hi=pat["cp_hi"],
                   cohort_flag=pat["cohort_flag"], n_atc_unverified=models[sid]["n_atc_unverified"], n_other_thyroid_auth=models[sid]["n_other_thyroid_auth"],
                   model_conflicts=models[sid]["conflicts"], **{k: v for k, v in drug.items() if k != "D"})
        table[sid] = row
        rows.append(row)
    write_csv(os.path.join(OUT, "gap_map.csv"), rows)
    ctl = evaluate_controls(table)
    write_csv(os.path.join(OUT, "controls.csv"), [dict(control=a, expected=b, observed=c, passed=d) for a, b, c, d in ctl])
    for a, b, c, d in ctl:
        print(("PASS " if d else "FAIL ") + f"{a}: expected {b}, observed {c}")
    print("CONTROLS " + ("ALL PASSED" if all(x[3] for x in ctl) else "FAILED: the map is NOT VALIDATED and must not be interpreted"))


def do_run(h, raw):
    if not F.prereg_hash_ok(h, PREREG, PREREG_SHA):
        sys.exit("refusing to run: --prereg-sha256 must equal the sha256 of notes/PREREG_ATC_GAP_MAP.md and appear in notes/PREREG_ATC_GAP_MAP.sha256.txt")
    return stage_run(latest_raw(raw))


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
        d = a.selftest or tempfile.mkdtemp(prefix="atcgap_build_selftest_")
        if os.path.abspath(d).startswith(OUT):
            sys.exit("self-test must not write into the results directory")
        sys.exit(selftest(d))
    if a.check:
        sys.exit(do_check())
    if a.run:
        sys.exit(do_run(a.prereg_sha256, a.raw))


if __name__ == "__main__":
    main()
