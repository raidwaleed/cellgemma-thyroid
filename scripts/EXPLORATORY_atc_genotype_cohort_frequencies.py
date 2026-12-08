#!/usr/bin/env python3
"""EXPLORATORY patient-frequency layer for notes/PREREG_ATC_GENOTYPE_DEPENDENCIES.md.

Metadata only (genotype calls of patient tumours; no cell-line outcome of any kind is touched).
Fetches (once; cached) public cBioPortal data for two ATC cohorts and tabulates, per patient, the genotype
components used by the pre-registered classes, then the frequency of every candidate class among ATC patients.

  python3 -I scripts/EXPLORATORY_atc_genotype_cohort_frequencies.py --fetch     # download into data/cbioportal_atc_cohorts/
  python3 -I scripts/EXPLORATORY_atc_genotype_cohort_frequencies.py --tabulate  # write results/EXPLORATORY_atc_genotype_dependencies/design_inputs/

Cohorts (cBioPortal public API https://www.cbioportal.org/api):
  thyroid_mskcc_2016  Poorly-Differentiated and Anaplastic Thyroid Cancers (MSK, JCI 2016), PMID 26878173;
                      ATC = OncotreeCode THAP (33 samples = 33 patients); PDTC (THPD, 84) tabulated as context only.
  thyroid_gatci_2024  Anaplastic Thyroid Cancers (GATCI, Cell Reports 2024), PMID 38412093;
                      ATC = samples with TISSUE_TYPE in {ATC, Metastatic ATC} (155 samples = 154 patients);
                      co-occurring differentiated components are NOT counted.
A patient carries a component if ANY of its ATC samples does. Frequencies use, as denominator, patients in whom the gene
was assessable (see ASSESSABLE below). Cohort overlap between the two studies is assumed to be nil (different institutions),
not verified.
"""
import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DDIR = os.path.join(ROOT, "data", "cbioportal_atc_cohorts")
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_genotype_dependencies", "design_inputs")
API = "https://www.cbioportal.org/api"
STUDIES = ["thyroid_mskcc_2016", "thyroid_gatci_2024"]
ENTREZ = {"CDKN2A": 1029, "MTAP": 4507, "PTEN": 5728, "TP53": 7157, "NF2": 4771, "PIK3CA": 5290, "ARID1A": 8289,
          "ARID1B": 57492, "ARID2": 196528, "SMARCA4": 6597, "SMARCB1": 6598, "PBRM1": 55193}
SWISNF = ["ARID1A", "ARID1B", "ARID2", "SMARCA4", "SMARCB1", "PBRM1"]
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"}
PIK3CA_HOT = re.compile(r"^(E542|E545|H1047)")
RAS_HOT = re.compile(r"^(G12|G13|Q61)[A-Z*]")
ENT_SET = set(ENTREZ.values())
TERT_PROMOTER_HG19 = {1295228, 1295250}      # C228T, C250T (hg19; the MSK file uses GRCh37)


def curl(url, out, body=None):
    cmd = ["curl", "-s", "-m", "600", "-o", out, "-w", "%{http_code}"]
    if body is not None:
        cmd += ["-X", "POST", "-H", "Content-Type: application/json", "-H", "Accept: application/json", "-d", "@" + body]
    r = subprocess.run(cmd + [url], capture_output=True, text=True)
    if r.stdout.strip() != "200":
        sys.exit(f"HTTP {r.stdout} for {url}")


def fetch():
    os.makedirs(DDIR, exist_ok=True)
    for s in STUDIES:
        p = lambda n: os.path.join(DDIR, f"{s}_{n}.json")
        curl(f"{API}/studies/{s}/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED", p("clin_sample"))
        for lst in ("all",):
            curl(f"{API}/sample-lists/{s}_{lst}?projection=DETAILED", p("list_" + lst))
        ids = json.load(open(p("list_all")))["sampleIds"]
        body = os.path.join(DDIR, "_body.json")
        json.dump({"sampleMolecularIdentifiers": [{"sampleId": i, "molecularProfileId": f"{s}_mutations"} for i in ids]}, open(body, "w"))
        curl(f"{API}/mutations/fetch?projection=DETAILED", p("mut"), body)
        curl(f"{API}/gene-panel-data/fetch", p("genepanel"), body)
        curl(f"{API}/molecular-profiles/{s}_gistic/discrete-copy-number?sampleListId={s}_all&discreteCopyNumberEventType=HOMDEL_AND_AMP&projection=SUMMARY", p("cna"))
        os.remove(body)
    curl(f"{API}/gene-panels/IMPACT341", os.path.join(DDIR, "panel_IMPACT341.json"))
    print("fetched")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    ph = k / n
    d = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / d
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def load_cohort(s, group):
    """Return dict patient -> dict of component -> True/False/None (None = not assessable)."""
    j = lambda n: json.load(open(os.path.join(DDIR, f"{s}_{n}.json")))
    clin = {}
    for x in j("clin_sample"):
        clin.setdefault(x["sampleId"], {"patientId": x["patientId"]})[x["clinicalAttributeId"]] = x["value"]
    if s == "thyroid_gatci_2024":
        keep = {k for k, v in clin.items() if v.get("TISSUE_TYPE") in ("ATC", "Metastatic ATC")}
    elif group == "ATC":
        keep = {k for k, v in clin.items() if v.get("ONCOTREE_CODE") == "THAP"}
    else:
        keep = {k for k, v in clin.items() if v.get("ONCOTREE_CODE") == "THPD"}
    panel = {x["sampleId"]: x.get("genePanelId") for x in j("genepanel")}
    impact = {g["hugoGeneSymbol"] for g in json.load(open(os.path.join(DDIR, "panel_IMPACT341.json")))["genes"]}
    mut_idx, cna_idx, mut = {}, {}, []
    for m in j("mut"):
        if m["sampleId"] in keep:
            mut.append(m)
            mut_idx.setdefault((m["sampleId"], m["gene"]["hugoGeneSymbol"]), []).append(m)
    for m in j("cna"):
        if m["sampleId"] in keep and m["entrezGeneId"] in ENT_SET:
            cna_idx.setdefault((m["sampleId"], m["entrezGeneId"]), []).append(m)
    ent2sym = {v: k for k, v in ENTREZ.items()}
    pats = {}
    for sid in keep:
        pats.setdefault(clin[sid]["patientId"], []).append(sid)

    def assessable(sid, gene, kind):
        """kind: 'mut' | 'cna' | 'tertprom'. MSK: IMPACT341 samples only cover panel genes; other samples are exomes."""
        if s == "thyroid_gatci_2024":
            return kind != "tertprom"                 # public GATCI mutation table holds coding SNV classes only
        is_impact = panel.get(sid) == "IMPACT341"
        if kind == "tertprom":
            return is_impact                           # promoter only on the targeted panel
        return (gene in impact) if is_impact else True

    rows = {}
    for pid, sids in pats.items():
        r = {}
        def any_s(f):
            return any(f(sid) for sid in sids)
        def mut_of(sid, gene):
            return mut_idx.get((sid, gene), [])
        def cn_of(sid, gene):
            return cna_idx.get((sid, ENTREZ[gene]), [])
        def comp(name, genes, kind, fn):
            ass = [sid for sid in sids if all(assessable(sid, g, kind) for g in genes)]
            r[name] = None if not ass else any(fn(sid) for sid in ass)
        comp("BRAF_V600E", ["BRAF"], "mut", lambda sid: any(m["proteinChange"] == "V600E" for m in mut_of(sid, "BRAF")))
        comp("RAS_HOTSPOT", ["KRAS", "NRAS", "HRAS"], "mut", lambda sid: any(
            m["mutationType"] == "Missense_Mutation" and RAS_HOT.match(m.get("proteinChange") or "")
            for g in ("KRAS", "NRAS", "HRAS") for m in mut_of(sid, g)))
        comp("TP53_ANY_NONSYN", ["TP53"], "mut", lambda sid: bool(mut_of(sid, "TP53")))
        comp("TP53_TRUNCATING", ["TP53"], "mut", lambda sid: any(m["mutationType"] in TRUNC for m in mut_of(sid, "TP53")))
        comp("CDKN2A_HOMDEL", ["CDKN2A"], "cna", lambda sid: any(m["alteration"] == -2 for m in cn_of(sid, "CDKN2A")))
        comp("MTAP_HOMDEL", ["MTAP"], "cna", lambda sid: any(m["alteration"] == -2 for m in cn_of(sid, "MTAP")))
        comp("TERT_PROMOTER", ["TERT"], "tertprom", lambda sid: any(
            m["mutationType"] == "5'Flank" and m["startPosition"] in TERT_PROMOTER_HG19 for m in mut_of(sid, "TERT")))
        comp("PIK3CA_HOTSPOT", ["PIK3CA"], "mut", lambda sid: any(
            m["mutationType"] == "Missense_Mutation" and PIK3CA_HOT.match(m.get("proteinChange") or "") for m in mut_of(sid, "PIK3CA")))
        comp("PTEN_LOSS", ["PTEN"], "mut", lambda sid: any(m["mutationType"] in TRUNC for m in mut_of(sid, "PTEN"))
             or any(m["alteration"] == -2 for m in cn_of(sid, "PTEN")))
        comp("SWISNF_LOSS", SWISNF, "mut", lambda sid: any(m["mutationType"] in TRUNC for g in SWISNF for m in mut_of(sid, g))
             or any(m["alteration"] == -2 for g in SWISNF for m in cn_of(sid, g)))
        comp("NF2_LOSS", ["NF2"], "mut", lambda sid: any(m["mutationType"] in TRUNC for m in mut_of(sid, "NF2"))
             or any(m["alteration"] == -2 for m in cn_of(sid, "NF2")))
        comp("EIF1AX_MUT", ["EIF1AX"], "mut", lambda sid: bool(mut_of(sid, "EIF1AX")))
        rows[pid] = r
    return rows


def and_(*vals):
    """Strict AND: None (not assessable) if ANY component is not assessable; else True only if all True.
    (A Kleene AND would count patients with one negative component as assessable and bias the frequency of
    combination classes downwards when the other component cannot be assessed in that cohort.)"""
    if any(v is None for v in vals):
        return None
    return all(v is True for v in vals)


def or_(*vals):
    if any(v is True for v in vals):
        return True
    if any(v is None for v in vals):
        return None
    return False


# candidate classes, patient side (the DepMap side is defined in EXPLORATORY_atc_genotype_dependencies_analyse.py)
def class_calls(r):
    tp53 = r["TP53_ANY_NONSYN"]
    return {
        "C1_BRAF_V600E_and_TP53mut": and_(r["BRAF_V600E"], tp53),
        "C2_RAS_hotspot_and_TP53mut": and_(r["RAS_HOTSPOT"], tp53),
        "C3_CDKN2A_MTAP_codeleted": and_(r["CDKN2A_HOMDEL"], r["MTAP_HOMDEL"]),
        "C4_TP53mut_and_TERTprom": and_(tp53, r["TERT_PROMOTER"]),
        "C5_PI3K_axis_loss_or_activation": or_(r["PIK3CA_HOTSPOT"], r["PTEN_LOSS"]),
        "C6_SWI_SNF_loss": r["SWISNF_LOSS"],
        "C7_NF2_loss": r["NF2_LOSS"],
        "C8_EIF1AX_mut": r["EIF1AX_MUT"],
        "C9_TP53mut_single": tp53,
        "C10_BRAF_V600E_single": r["BRAF_V600E"],
        "C11_RAS_hotspot_single": r["RAS_HOTSPOT"],
    }


def tabulate():
    import csv
    os.makedirs(OUT, exist_ok=True)
    comp_rows, cls_rows, pat_rows = [], [], []
    summary = {}
    for s in STUDIES:
        groups = ["ATC"] if s == "thyroid_gatci_2024" else ["ATC", "PDTC_context"]
        for grp in groups:
            rows = load_cohort(s, "ATC" if grp == "ATC" else "PDTC")
            n = len(rows)
            summary[(s, grp)] = n
            for pid, r in rows.items():
                pat_rows.append(dict(study=s, group=grp, patient=pid, **{k: ("NA" if v is None else int(v)) for k, v in r.items()}))
            for comp in next(iter(rows.values())):
                vals = [r[comp] for r in rows.values()]
                a = sum(v is not None for v in vals)
                k = sum(v is True for v in vals)
                lo, hi = wilson(k, a)
                comp_rows.append(dict(study=s, group=grp, level="component", name=comp, n_patients=n, n_assessable=a, n_carrier=k,
                                      freq=(k / a if a else float("nan")), wilson_lo=lo, wilson_hi=hi))
            cc = [class_calls(r) for r in rows.values()]
            for cname in cc[0]:
                vals = [c[cname] for c in cc]
                a = sum(v is not None for v in vals)
                k = sum(v is True for v in vals)
                lo, hi = wilson(k, a)
                cls_rows.append(dict(study=s, group=grp, level="class", name=cname, n_patients=n, n_assessable=a, n_carrier=k,
                                     freq=(k / a if a else float("nan")), wilson_lo=lo, wilson_hi=hi))
    # pooled ATC (the two ATC cohorts), assessable-weighted
    pooled = []
    for tbl in (comp_rows, cls_rows):
        names = sorted({r["name"] for r in tbl})
        for nm in names:
            rr = [r for r in tbl if r["name"] == nm and r["group"] == "ATC"]
            a = sum(r["n_assessable"] for r in rr)
            k = sum(r["n_carrier"] for r in rr)
            lo, hi = wilson(k, a)
            pooled.append(dict(study="POOLED_ATC(" + "+".join(STUDIES) + ")", group="ATC", level=rr[0]["level"], name=nm,
                               n_patients=sum(r["n_patients"] for r in rr), n_assessable=a, n_carrier=k,
                               freq=(k / a if a else float("nan")), wilson_lo=lo, wilson_hi=hi))
    allr = comp_rows + cls_rows + pooled
    fields = ["study", "group", "level", "name", "n_patients", "n_assessable", "n_carrier", "freq", "wilson_lo", "wilson_hi"]
    with open(os.path.join(OUT, "patient_frequencies.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in allr:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
    if pat_rows:
        with open(os.path.join(OUT, "patient_level_calls.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pat_rows[0]))
            w.writeheader()
            w.writerows(pat_rows)
    man = {f: sha(os.path.join(DDIR, f)) for f in sorted(os.listdir(DDIR)) if f.endswith(".json")}
    json.dump(man, open(os.path.join(OUT, "cohort_input_sha256.json"), "w"), indent=1)
    for r in pooled:
        print(f"{r['level']:9s} {r['name']:36s} {r['n_carrier']:4d}/{r['n_assessable']:4d} = {r['freq']:.3f} [{r['wilson_lo']:.3f},{r['wilson_hi']:.3f}]")
    print(summary)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--fetch", action="store_true")
    g.add_argument("--tabulate", action="store_true")
    a = ap.parse_args()
    fetch() if a.fetch else tabulate()
