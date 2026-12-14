#!/usr/bin/env python3
"""EXPLORATORY ATC model catalogue: database cell lines (one row per line).

A descriptive resource, not an analysis. Not medical advice. Compiled by an AI assistant from public databases; no laboratory
has checked it. "UNKNOWN" means no call was found in the sources used, never "wild-type".

Inputs (all local):
  results/EXPLORATORY_atc_gap_map/models_by_line.csv      per-line genotype states computed by the gap-map build (frozen rules,
                                                           DepMap 24Q4 + Cellosaurus 57.0; see notes/PREREG_ATC_GAP_MAP.md)
  data/atc_gap_map_raw/<stamp>/0158_cellosaurus_thyroid_start0   Cellosaurus TSV export (not in git; CC BY 4.0)
  data/depmap_24q4_OmicsSomaticMutations/OmicsSomaticMutations.csv   (not in git; CC BY 4.0) for the MMR evidence columns
  data/atc_model_catalogue_raw/cellosaurus_problematic_thyroid_<date>.tsv   optional Cellosaurus export (not in git; CC BY 4.0)
Landa 2019 supplementary data are NOT used here (licence not stated; see results/EXPLORATORY_atc_model_regenotyping).

Output: results/EXPLORATORY_atc_model_catalogue/cell_lines.csv, problematic_thyroid_lines.csv, cell_line_summary.csv

Run:  python3 -I scripts/EXPLORATORY_atc_model_catalogue_build.py [--selftest]
"""
import csv
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BY_LINE = os.path.join(ROOT, "results", "EXPLORATORY_atc_gap_map", "models_by_line.csv")
OUT = os.path.join(ROOT, "results", "EXPLORATORY_atc_model_catalogue")
DEPMAP_MUT = os.path.join(ROOT, "data", "depmap_24q4_OmicsSomaticMutations", "OmicsSomaticMutations.csv")
MMR_GENES = {"MLH1", "MSH2", "MSH6", "PMS2"}

# gap-map subtype -> catalogue column
COLS = [("S01_BRAF_V600E", "BRAF_V600E"), ("S02_RAS_HOTSPOT", "RAS_hotspot"), ("S03_TP53_ALTERED", "TP53_altered"),
        ("S04_TERT_PROMOTER", "TERT_promoter"), ("S05_EIF1AX", "EIF1AX"), ("S08_PI3K_AXIS", "PI3K_axis"),
        ("S10_NF2_LOSS", "NF2_loss"), ("S07_CDKN2A_DELETION", "CDKN2A_homdel"), ("S06_MTAP_DELETION", "MTAP_homdel"),
        ("S09_SWISNF_LOSS", "SWISNF_core6_loss"), ("S11_MMR_TMB_HIGH", "MMR_or_high_mutation_count"),
        ("S12_NTRK_FUSION", "NTRK_fusion"), ("S13_RET_FUSION", "RET_fusion"), ("S14_ALK_FUSION", "ALK_fusion")]


def read_csv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_cello(p):
    with open(p, encoding="utf-8") as f:
        lines = [ln.rstrip("\n") for ln in f if not ln.startswith("##") and ln.strip()]
    hdr = lines[0].split("\t")
    return [dict(zip(hdr, ln.split("\t") + [""] * len(hdr))) for ln in lines[1:]]


def cc_items(cc, prefix):
    """Comment entries of one kind from the Cellosaurus cc field ('Kind: text' entries separated by '|')."""
    return [x.strip()[len(prefix):].strip() for x in (cc or "").split("|") if x.strip().startswith(prefix)]


def short_variants(row):
    """Compact gene:change list from the sv column and from 'Sequence variation:' comments."""
    items = [x.strip() for x in (row.get("sv") or "").split("|") if x.strip()] + cc_items(row.get("cc"), "Sequence variation:")
    out = []
    for it in items:
        parts = [p.strip() for p in it.split(";")]
        if len(parts) >= 6:
            out.append(f"{parts[0]} {parts[3]} {parts[5]}".strip())
        else:
            out.append(it[:120])
    return "; ".join(dict.fromkeys(out))


def msi_status(cc):
    m = cc_items(cc, "Microsatellite instability:")
    return "; ".join(m)


def depmap_mmr(ids):
    """{ModelID: (n HIGH/MODERATE coding calls, 'GENE change' list of LikelyLoF calls in MMR genes)}; {} if the file is absent."""
    if not os.path.exists(DEPMAP_MUT) or not ids:
        return {}
    cnt, lof = {i: 0 for i in ids}, {i: [] for i in ids}
    with open(DEPMAP_MUT, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            i = r.get("ModelID")
            if i not in cnt:
                continue
            if r.get("VepImpact") in ("HIGH", "MODERATE"):
                cnt[i] += 1
            if r.get("HugoSymbol") in MMR_GENES and str(r.get("LikelyLoF")) == "True":
                lof[i].append(f"{r['HugoSymbol']} {r.get('ProteinChange', '')}".strip())
    return {i: (cnt[i], "; ".join(lof[i])) for i in ids}


def build(by_line, cello_rows, mmr):
    cello = {r["ac"]: r for r in cello_rows}
    lines = {}
    for r in by_line:
        if r["histotype"] != "ATC":
            continue
        d = lines.setdefault(r["model"], dict(model=r["model"], cellosaurus_ac=r["cello_ac"], depmap_id=r["depmap_id"],
                                              donor_group=r["donor"], str_markers_in_cellosaurus=r["str_markers"],
                                              problematic_note=r["problematic"], _st={}))
        d["_st"][r["subtype"]] = (r["state"], r["source"])
    out = []
    for name in sorted(lines, key=str.lower):
        d = lines[name]
        c = cello.get(d["cellosaurus_ac"], {})
        row = dict(model=name, cellosaurus_ac=d["cellosaurus_ac"], depmap_id=d["depmap_id"], synonyms=c.get("sy", ""),
                   sex=c.get("sx", ""), age_at_sampling=c.get("ag", ""), category=c.get("ca", ""),
                   disease_cellosaurus="; ".join(x.split(";")[-1].strip() for x in c.get("di", "").split("|") if x.strip()),
                   derived_from_site=c.get("derived-from-site", ""), parent_line=c.get("hi", ""),
                   same_donor_as=c.get("oi", ""), donor_group=d["donor_group"],
                   str_markers_in_cellosaurus=d["str_markers_in_cellosaurus"], problematic_note=d["problematic_note"],
                   msi_annotation_cellosaurus=msi_status(c.get("cc", "")))
        known = 0
        for sub, col in COLS:
            st, src = d["_st"].get(sub, ("UNKNOWN", ""))
            row[col] = st
            row[col + "_source"] = src
            known += st in ("CARRIER", "NONCARRIER")
        n, lof = mmr.get(d["depmap_id"], ("", ""))
        row["depmap_coding_calls_high_moderate"] = n
        row["depmap_mmr_gene_lof_calls"] = lof
        msi = row["msi_annotation_cellosaurus"]
        if lof or re.search(r"Instable|MSI-H", msi):
            ev = "YES"
        elif d["depmap_id"] in mmr or msi:
            ev = "NONE_FOUND"
        else:
            ev = "NOT_ASSESSED"
        row["mmr_deficiency_evidence"] = ev
        row["n_genotype_columns_known"] = known
        row["cellosaurus_variants"] = short_variants(c)
        out.append(row)
    return out


def summarise(rows):
    out = []
    donors = lambda rs: len({r["donor_group"] for r in rs})
    for _, col in COLS:
        car = [r for r in rows if r[col] == "CARRIER"]
        non = [r for r in rows if r[col] == "NONCARRIER"]
        out.append(dict(genotype=col, lines_carrier=len(car), donors_carrier=donors(car), lines_noncarrier=len(non),
                        lines_unknown=sum(r[col] in ("UNKNOWN", "OTHER", "CONFLICT") for r in rows), lines_total=len(rows),
                        carrier_lines="; ".join(r["model"] for r in car)))
    yes = [r for r in rows if r["mmr_deficiency_evidence"] == "YES"]
    out.append(dict(genotype="MMR_deficiency_evidence (MMR-gene LoF call or MSI annotation)", lines_carrier=len(yes),
                    donors_carrier=donors(yes), lines_noncarrier=sum(r["mmr_deficiency_evidence"] == "NONE_FOUND" for r in rows),
                    lines_unknown=sum(r["mmr_deficiency_evidence"] == "NOT_ASSESSED" for r in rows), lines_total=len(rows),
                    carrier_lines="; ".join(r["model"] for r in yes)))
    return out


def write_csv(p, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def selftest():
    bl = [dict(model="L1", cello_ac="CVCL_1", depmap_id="ACH-1", histotype="ATC", subtype="S01_BRAF_V600E", state="CARRIER",
               source="DepMap", problematic="", str_markers="17", donor="1"),
          dict(model="L1", cello_ac="CVCL_1", depmap_id="ACH-1", histotype="ATC", subtype="S09_SWISNF_LOSS", state="NONCARRIER",
               source="DepMap", problematic="", str_markers="17", donor="1"),
          dict(model="L2", cello_ac="CVCL_2", depmap_id="", histotype="ATC", subtype="S01_BRAF_V600E", state="UNKNOWN",
               source="", problematic="", str_markers="0", donor="2"),
          dict(model="X", cello_ac="CVCL_3", depmap_id="", histotype="OTHER_THYROID", subtype="S01_BRAF_V600E", state="CARRIER",
               source="Cellosaurus", problematic="Misidentified.", str_markers="9", donor="3")]
    ce = [dict(ac="CVCL_1", sy="LINE1", sx="Female", ag="60Y", ca="Cancer cell line", di="NCIt; C3878; Thyroid gland anaplastic carcinoma",
               sv="Mutation; HGNC; HGNC:1097; BRAF; Simple; p.Val600Glu (c.1799T>A); Zygosity=Heterozygous", hi="", oi="",
               cc="Microsatellite instability: Stable (MSS) (Sanger).|Sequence variation: Mutation; HGNC; HGNC:11998; TP53; Simple; p.Arg248Gly; Zygosity=Homozygous"),
          dict(ac="CVCL_2", sy="", sx="", ag="", ca="", di="", sv="", hi="", oi="", cc="")]
    rows = build(bl, ce, {"ACH-1": (120, "")})
    ok = [len(rows) == 2, rows[0]["BRAF_V600E"] == "CARRIER", rows[0]["SWISNF_core6_loss"] == "NONCARRIER",
          rows[0]["TP53_altered"] == "UNKNOWN", rows[0]["n_genotype_columns_known"] == 2,
          rows[0]["mmr_deficiency_evidence"] == "NONE_FOUND", rows[1]["mmr_deficiency_evidence"] == "NOT_ASSESSED",
          "BRAF" in rows[0]["cellosaurus_variants"] and "TP53" in rows[0]["cellosaurus_variants"],
          rows[0]["msi_annotation_cellosaurus"].startswith("Stable"),
          build(bl, ce, {"ACH-1": (500, "MSH2 p.X1fs")})[0]["mmr_deficiency_evidence"] == "YES"]
    s = summarise(rows)
    ok += [s[0]["lines_carrier"] == 1 and s[0]["lines_unknown"] == 1, s[-1]["lines_carrier"] == 0]
    print("SELFTEST", "PASSED" if all(ok) else f"FAILED {ok}")
    return 0 if all(ok) else 1


def main():
    if "--selftest" in sys.argv:
        return selftest()
    cands = sorted(glob.glob(os.path.join(ROOT, "data", "atc_gap_map_raw", "*", "*cellosaurus_thyroid*")))
    if not cands:
        sys.exit("Cellosaurus export not found under data/atc_gap_map_raw/ (re-run the gap-map fetch)")
    cello_rows = [r for p in cands for r in read_cello(p)]
    by_line = read_csv(BY_LINE)
    ids = {r["depmap_id"] for r in by_line if r["histotype"] == "ATC" and r["depmap_id"]}
    mmr = depmap_mmr(ids)
    rows = build(by_line, cello_rows, mmr)
    write_csv(os.path.join(OUT, "cell_lines.csv"), rows)
    write_csv(os.path.join(OUT, "cell_line_summary.csv"), summarise(rows))
    # Lines flagged problematic by Cellosaurus whose note mentions thyroid (includes lines once used as thyroid models that are
    # now filed under their true origin). Fetched 14 Dec 2026 with:
    #   https://api.cellosaurus.org/search/cell-line?q=ox:9606 AND cc:"Problematic cell line" AND cc:thyroid&format=tsv&fields=id,ac,sy,di,cc&rows=500
    extra = sorted(glob.glob(os.path.join(ROOT, "data", "atc_model_catalogue_raw", "cellosaurus_problematic_thyroid_*.tsv")))
    src_rows = read_cello(extra[-1]) if extra else cello_rows
    prob = []
    for r in src_rows:
        p = cc_items(r.get("cc"), "Problematic cell line:")
        if p:
            txt = "; ".join(p)
            m = re.search(r"Shown to be an? (.+?) derivative|mixture of (.+?) cell lines", txt)
            prob.append(dict(model=r["id"], cellosaurus_ac=r["ac"], synonyms=r.get("sy", ""),
                             true_identity=(m.group(1) or m.group(2)) if m else "",
                             originally_claimed_anaplastic="YES" if re.search(r"Originally thought[^.]*anaplastic", txt) else "",
                             disease_cellosaurus="; ".join(x.split(";")[-1].strip() for x in r.get("di", "").split("|") if x.strip()),
                             problem=txt))
    if prob:
        write_csv(os.path.join(OUT, "problematic_thyroid_lines.csv"), sorted(prob, key=lambda x: x["model"].lower()))
    print(f"cell lines (ATC): {len(rows)}; donors: {len({r['donor_group'] for r in rows})}; with DepMap id: {sum(bool(r['depmap_id']) for r in rows)}; "
          f"DepMap MMR columns filled: {len(mmr)}; problematic thyroid-site lines listed: {len(prob)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
