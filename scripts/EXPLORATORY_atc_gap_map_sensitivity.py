#!/usr/bin/env python3
"""EXPLORATORY. Independent recomputation of the ATC gap map and sensitivity analyses.

STATUS: EXPLORATORY, NOT part of the pre-registered pipeline. All coding behind the inputs was done by AI agents;
no clinician reviewed it. Nothing here is medical advice and none of it may be used for patient decisions.

Part 1  recompute gap_map.csv columns from the final coding files, trial_candidates_internal.csv, patient_layer.csv,
        models_by_line.csv / models_by_subtype.csv, written from the prereg text (sections 4-9), NOT by importing the build script.
Part 2  prereg sensitivities (a)-(g)       (section 8 "Sensitivities (reported, never decisive)")
Part 3  POST HOC sensitivities (h)-(j), added after results were seen.

Run:  python3 -I scripts/EXPLORATORY_atc_gap_map_sensitivity.py       (from the repository root; read-only on every input,
writes only results/EXPLORATORY_atc_gap_map/sensitivity/*.csv). The optional raw snapshot (data/atc_gap_map_raw, git-ignored)
is read only to add the registry "last update posted" date to the trial listing; without it that column is left empty.
"""
import json
import os
import re
import sys

import pandas as pd
from scipy.stats import beta

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results", "EXPLORATORY_atc_gap_map")
CF = os.path.join(R, "coding_final")
CD = os.path.join(R, "coding")
OUT = os.path.join(R, "sensitivity")
RAW = os.path.join(ROOT, "data", "atc_gap_map_raw")
os.makedirs(OUT, exist_ok=True)

SNAPSHOT_YM = (2026, 12)          # RUN_INFO.json snapshot_utc 2026-12-08
STALE_MONTHS = 24                 # prereg section 5
OPEN = {"RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION"}
SUBTYPES = ["S01_BRAF_V600E", "S02_RAS_HOTSPOT", "S03_TP53_ALTERED", "S04_TERT_PROMOTER", "S05_EIF1AX", "S06_MTAP_DELETION",
            "S07_CDKN2A_DELETION", "S08_PI3K_AXIS", "S09_SWISNF_LOSS", "S10_NF2_LOSS", "S11_MMR_TMB_HIGH", "S12_NTRK_FUSION",
            "S13_RET_FUSION", "S14_ALK_FUSION"]
# patient_layer.csv component used for each subtype (prereg section 3/4 names)
PATIENT_COMPONENT = {"S01_BRAF_V600E": "BRAF_V600E", "S02_RAS_HOTSPOT": "RAS_HOTSPOT", "S03_TP53_ALTERED": "TP53_ANY_NONSYN",
                     "S04_TERT_PROMOTER": "TERT_PROMOTER", "S05_EIF1AX": "EIF1AX_MUT", "S06_MTAP_DELETION": "MTAP_HOMDEL",
                     "S07_CDKN2A_DELETION": "CDKN2A_HOMDEL", "S08_PI3K_AXIS": "PI3K_AXIS", "S09_SWISNF_LOSS": "SWISNF_LOSS",
                     "S10_NF2_LOSS": "NF2_LOSS", "S11_MMR_TMB_HIGH": "MMR_OR_TMBH", "S12_NTRK_FUSION": "NTRK_FUSION",
                     "S13_RET_FUSION": "RET_FUSION", "S14_ALK_FUSION": "ALK_FUSION"}


def rd(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


# ------------------------------------------------------------------ prereg rules, written from the text
def clopper_lo(k, n):
    return 0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1))


def patient_gate(k, n):
    if n < 30:
        return "NOT_ESTIMABLE"
    return "PASS" if clopper_lo(k, n) >= 0.02 else "BELOW_FLOOR"


def model_tier(n):
    return "ABSENT" if n == 0 else "POOR" if n <= 2 else "SUPPORTED"


def months_before_snapshot(ym):
    try:
        y, m = (int(x) for x in ym.split("-")[:2])
    except Exception:
        return None
    return (SNAPSHOT_YM[0] - y) * 12 + (SNAPSHOT_YM[1] - m)


def is_stale(ym):
    mb = months_before_snapshot(ym)
    return mb is not None and mb > STALE_MONTHS


def classify(df, approvals, *, catchall_ok=False, drop_stale=False, drop_partial=False, elig_col="elig_ok"):
    """df: one subtype's candidate trials with columns status, verified, match, elig_ok, catchall (bool).
    Returns dict. D1 > D2 > D3 > D4 in this order (prereg section 8)."""
    d = df[df["match"].isin(["FULL", "PARTIAL"])]
    if drop_partial:
        d = d[d["match"] == "FULL"]
    d = d[d["status"].isin(OPEN)]
    if drop_stale:
        d = d[~d["verified"].map(is_stale).astype(bool)]
    ok = d[d[elig_col] | (d["catchall"] & catchall_ok)]
    closed = df[df["match"].isin(["FULL", "PARTIAL"]) & ~df["status"].isin(OPEN)]
    if drop_partial:
        closed = closed[closed["match"] == "FULL"]
    if any(a in ("A1", "A2") for a in approvals):
        D = "D1"
    elif len(ok):
        D = "D2"
    elif len(d):
        D = "D3"
    else:
        D = "D4"
    ref = ok if len(ok) else d
    return dict(D=D, n_open_matched=len(d), n_open_eligible=len(ok), n_closed_matched=len(closed),
                d2_only_stale=bool(D == "D2" and ok["verified"].map(is_stale).astype(bool).all()),
                partial_only=bool(len(ref) > 0 and (ref["match"] == "PARTIAL").all()),
                n_catchall_open=int(d["catchall"].sum()),
                n_approved_codes="/".join(sorted(set(approvals))))


def gap_summary(gate, D):
    if D == "D1":
        return "COVERED (approved)"
    if D == "D2":
        return "COVERED (trial, thyroid eligible)"
    if gate == "PASS":
        return "PRIORITY GAP" if D == "D4" else "GAP (agent exists, thyroid not eligible/unclear)"
    return "LOW-FREQUENCY/NOT ESTIMABLE (not prioritised)"


def max_age_years(s):
    m = re.match(r"\s*(\d+(?:\.\d+)?)\s*(year|month|week|day)", str(s), re.I)
    if not m:
        return None
    v, u = float(m.group(1)), m.group(2).lower()
    return v / {"year": 1, "month": 12, "week": 52.18, "day": 365.25}[u]


# ------------------------------------------------------------------ load
def load():
    cand = rd(os.path.join(R, "trial_candidates_internal.csv"))
    mf = rd(os.path.join(CF, "match_final.csv"))
    ef = rd(os.path.join(CF, "eligibility_final.csv"))
    af = rd(os.path.join(CF, "approval_final.csv"))
    mab = rd(os.path.join(CF, "match_coder_codes_A_B.csv"))
    eab = rd(os.path.join(CF, "eligibility_coder_codes_A_B.csv"))
    aab = rd(os.path.join(CF, "approval_coder_codes_A_B.csv"))
    adj = rd(os.path.join(CF, "eligibility_adjudication_list.csv"))
    ages = rd(os.path.join(CD, "eligibility_coderA.csv"))[["nct", "min_age", "max_age", "std_ages", "conditions"]]
    pat = pd.read_csv(os.path.join(R, "patient_layer.csv"))
    msub = rd(os.path.join(R, "models_by_subtype.csv"))
    mpre = rd(os.path.join(R, "models_by_subtype_PRECORRECTION.csv"))
    mline = rd(os.path.join(R, "models_by_line.csv"))
    gap = rd(os.path.join(R, "gap_map.csv"))
    return cand, mf, ef, af, mab, eab, aab, adj, ages, pat, msub, mpre, mline, gap


def build_trials(cand, mf, ef, ages, match_src="final", elig_src="final", mab=None, eab=None):
    t = cand.copy()
    if match_src == "final":
        t = t.merge(mf.rename(columns={"code": "match"})[["nct", "subtype", "match"]], on=["nct", "subtype"], how="left")
    else:
        col = {"A": "code_A", "B": "code_B"}[match_src]
        t = t.merge(mab.rename(columns={col: "match"})[["nct", "subtype", "match"]], on=["nct", "subtype"], how="left")
    if elig_src == "final":
        e = ef.rename(columns={"code": "elig", "flag": "flag"})[["nct", "elig", "flag"]]
    else:
        c, f = {"A": ("code_A", "flag_A"), "B": ("code_B", "flag_B")}[elig_src]
        e = eab.rename(columns={c: "elig", f: "flag"})[["nct", "elig", "flag"]]
    t = t.merge(e, on="nct", how="left").merge(ages, on="nct", how="left")
    assert t["match"].notna().all() and t["elig"].notna().all(), "uncoded rows"
    t["elig_ok"] = ((t["elig"] == "TN") & ~t["flag"].str.startswith("X")) | ((t["elig"] == "SB") & (t["flag"] != "CATCHALL"))
    t["catchall"] = (t["elig"] == "SB") & (t["flag"] == "CATCHALL")
    return t


def raw_last_update(ncts):
    """optional: lastUpdatePostDate from the raw snapshot (git-ignored). Returns {nct: date}"""
    man = os.path.join(RAW, sorted(os.listdir(RAW))[-1], "manifest.jsonl") if os.path.isdir(RAW) and os.listdir(RAW) else None
    if not man or not os.path.exists(man):
        return {}
    d = os.path.dirname(man)
    out, want = {}, set(ncts)
    for line in open(man):
        m = json.loads(line)
        if not re.match(r"ct_S\d\d_", m["label"]):
            continue
        for s in json.load(open(os.path.join(d, m["file"]))).get("studies", []):
            p = s["protocolSection"]
            n = p["identificationModule"]["nctId"]
            if n in want:
                out[n] = (p["statusModule"].get("lastUpdatePostDateStruct") or {}).get("date", "")
    return out


# ------------------------------------------------------------------ main
def main():
    cand, mf, ef, af, mab, eab, aab, adj, ages, pat, msub, mpre, mline, gap = load()
    patd = pat.set_index("component")
    gap = gap.set_index("subtype")

    # ---- patient gate, own Clopper-Pearson
    P = {}
    for s in SUBTYPES:
        r = patd.loc[PATIENT_COMPONENT[s]]
        k, n = int(r["k_pooled"]), int(r["n_pooled"])
        P[s] = dict(k=k, n=n, lo=clopper_lo(k, n), gate=patient_gate(k, n))

    # ---- model counts, own recomputation from models_by_line (ATC, clear carrier, not problematic, >=8 STR markers, distinct donors)
    ml = mline.copy()
    ml["str_markers"] = ml["str_markers"].astype(int)
    c = ml[(ml.histotype == "ATC") & (ml.state == "CARRIER") & (ml.problematic == "")]
    n_auth = c[c.str_markers >= 8].groupby("subtype")["donor"].nunique()
    n_unv = c[c.str_markers < 8].groupby("subtype")["donor"].nunique()
    M = {s: dict(auth=int(n_auth.get(s, 0)), unv=int(n_unv.get(s, 0))) for s in SUBTYPES}
    # note: a donor that has both an authenticated and an unverified carrier line would be counted in both here
    MP = {s: dict(auth=int(mpre.set_index("subtype").loc[s, "n_atc_auth"]), unv=int(mpre.set_index("subtype").loc[s, "n_atc_unverified"])) for s in SUBTYPES}
    MS = {s: dict(auth=int(msub.set_index("subtype").loc[s, "n_atc_auth"]), unv=int(msub.set_index("subtype").loc[s, "n_atc_unverified"])) for s in SUBTYPES}

    appr_final = {s: list(af[af.subtype == s]["code"]) for s in SUBTYPES}
    T_final = build_trials(cand, mf, ef, ages)

    def run(trials, approvals, models, label, **kw):
        rows = []
        for s in SUBTYPES:
            df = trials[trials.subtype == s]
            d = classify(df, approvals[s], **kw)
            tier = model_tier(models[s]["auth"])
            rows.append(dict(scenario=label, subtype=s, patient_gate=P[s]["gate"], n_open_matched=d["n_open_matched"],
                             n_open_eligible=d["n_open_eligible"], drug_class=d["D"], model_tier=tier, n_models=models[s]["auth"],
                             gap_summary=gap_summary(P[s]["gate"], d["D"]), final_label=f'{d["D"]} | {tier} (n={models[s]["auth"]})',
                             n_closed_matched=d["n_closed_matched"], d2_only_stale=d["d2_only_stale"], partial_only=d["partial_only"],
                             n_catchall_open=d["n_catchall_open"], n_approved_codes=d["n_approved_codes"]))
        return pd.DataFrame(rows)

    # ================= Part 1
    prim = run(T_final, appr_final, M, "PRIMARY_recomputed")
    cmp_rows = []
    pairs = [("patient_gate", "patient_gate"), ("drug_class", "drug_class"), ("model_tier", "model_tier"), ("n_models", "n_models"),
             ("gap_summary", "gap_summary"), ("final_label", "final_label"), ("n_open_matched", "n_open_matched"),
             ("n_open_eligible", "n_open_eligible"), ("n_closed_matched", "n_closed_matched"), ("d2_only_stale", "d2_only_stale"),
             ("partial_only", "partial_only"), ("n_catchall_open", "n_catchall_open"), ("n_approved_codes", "n_approved_codes")]
    for _, r in prim.iterrows():
        g = gap.loc[r["subtype"]]
        for mine, theirs in pairs:
            a, b = str(r[mine]), str(g[theirs])
            cmp_rows.append(dict(subtype=r["subtype"], column=theirs, recomputed=a, gap_map=b, same=(a == b)))
        s = r["subtype"]
        for col, mv in (("k_pooled", P[s]["k"]), ("n_pooled", P[s]["n"]), ("cp_lo", P[s]["lo"]), ("n_atc_unverified", M[s]["unv"]),
                        ("n_atc_unverified_models_by_subtype", MS[s]["unv"])):
            tv = g["cp_lo"] if col == "cp_lo" else g["n_atc_unverified"] if col.startswith("n_atc_unverified") else g[col]
            ok = abs(float(mv) - float(tv)) < 1e-9
            cmp_rows.append(dict(subtype=s, column=col, recomputed=str(mv), gap_map=str(tv), same=ok))
    cmp = pd.DataFrame(cmp_rows)
    cmp.to_csv(os.path.join(OUT, "part1_cellwise_comparison.csv"), index=False)
    prim.to_csv(os.path.join(OUT, "part1_recomputed_gap_map.csv"), index=False)
    print("PART 1 cells compared:", len(cmp), " differences:", int((~cmp.same).sum()))
    print(cmp[~cmp.same].to_string())

    # ================= Part 2 and 3
    scen = [prim]
    # (a),(b) coder A / B alone: match, eligibility and approval codes all from that coder
    for X in ("A", "B"):
        T = build_trials(cand, mf, ef, ages, match_src=X, elig_src=X, mab=mab, eab=eab)
        ap = {s: list(aab[aab.subtype == s]["code_" + X]) for s in SUBTYPES}
        scen.append(run(T, ap, M, f"(a) coder A alone" if X == "A" else "(b) coder B alone"))
    scen.append(run(T_final, appr_final, M, "(c) stale trials removed (verified >24 months before 2026-12)", drop_stale=True))
    scen.append(run(T_final, appr_final, M, "(d) PARTIAL-only matches removed (FULL only)", drop_partial=True))
    scen.append(run(T_final, appr_final, M, "(e) CATCHALL baskets counted as eligible", catchall_ok=True))
    Mf = {s: dict(auth=M[s]["auth"] + M[s]["unv"], unv=0) for s in SUBTYPES}
    scen.append(run(T_final, appr_final, Mf, "(f) unverified ATC lines counted as authenticated"))
    scen.append(run(T_final, appr_final, MP, "(g) pre-correction model tables (DepMap-only genotypes)"))
    # supplementary to (g): the prereg's own wording "Cellosaurus-only and DepMap-only genotypes", from models_by_line.csv "source"
    for lab, srcs in (("(g2) DepMap-called carriers only (from models_by_line source)", ("DepMap",)),
                      ("(g3) Cellosaurus-documented carriers only (from models_by_line source)", ("Cellosaurus",))):
        cs = c[c["source"].isin(srcs)]
        a_ = cs[cs.str_markers >= 8].groupby("subtype")["donor"].nunique()
        u_ = cs[cs.str_markers < 8].groupby("subtype")["donor"].nunique()
        scen.append(run(T_final, appr_final, {s_: dict(auth=int(a_.get(s_, 0)), unv=int(u_.get(s_, 0))) for s_ in SUBTYPES}, lab))
    # POST HOC
    adj_ncts = set(adj["nct"])
    Th = T_final.copy()
    Th["elig_ok"] = Th["elig_ok"] & ~Th["nct"].isin(adj_ncts)
    Th["catchall"] = Th["catchall"] & ~Th["nct"].isin(adj_ncts)
    scen.append(run(Th, appr_final, M, "(h) POST HOC STRICT adjudication: adjudicated eligibility rows count as not eligible"))
    Ti = T_final.copy()
    Ti["maxy"] = Ti["max_age"].map(max_age_years)
    paed = Ti["maxy"].notna() & (Ti["maxy"] < 18)
    Ti["elig_ok"] = Ti["elig_ok"] & ~paed
    Ti["catchall"] = Ti["catchall"] & ~paed
    scen.append(run(Ti, appr_final, M, "(i) POST HOC max_age under 18 years counts as not eligible"))
    Tj = T_final.copy()
    Tj["elig_ok"] = (Tj["elig"] == "TN") & ~Tj["flag"].str.startswith("X")
    Tj["catchall"] = False
    scen.append(run(Tj, appr_final, M, "(j) POST HOC thyroid-NAMED only (SB baskets not eligible)"))

    allr = pd.concat(scen, ignore_index=True)
    base = prim.set_index("subtype")
    def diff(r):
        b = base.loc[r["subtype"]]
        ch = [c for c in ("drug_class", "gap_summary", "model_tier") if r[c] != b[c]]
        return ";".join(ch)
    allr["differs_from_primary"] = allr.apply(lambda r: diff(r) if r["scenario"] != "PRIMARY_recomputed" else "", axis=1)
    allr["n_open_eligible_primary"] = allr["subtype"].map(base["n_open_eligible"])
    allr.to_csv(os.path.join(OUT, "sensitivity_all_scenarios.csv"), index=False)
    print("\nSENSITIVITIES: rows differing from primary (class, gap summary or model tier)")
    print(allr[allr.differs_from_primary != ""][["scenario", "subtype", "n_open_eligible", "drug_class", "gap_summary", "model_tier", "differs_from_primary"]].to_string())
    # supplementary diagnostics for (h), (i)
    op = T_final[T_final.status.isin(OPEN) & T_final["match"].isin(["FULL", "PARTIAL"]) & T_final.elig_ok]
    print("\nprimary open eligible trials on adjudication list:", int(op.nct.isin(adj_ncts).sum()),
          "; with max_age<18:", int((op.max_age.map(max_age_years) < 18).sum()),
          "; open eligible with CHILD-only std_ages:", int((op.std_ages == "CHILD").sum()))

    # ================= open eligible trials listing + thinness
    lu = raw_last_update(op.nct.unique())
    L = op.copy()
    L["last_update_posted"] = L["nct"].map(lu).fillna("")
    L["stale"] = L["verified"].map(is_stale)
    L["on_adjudication_list"] = L["nct"].isin(adj_ncts)
    L["max_age_lt18"] = L["max_age"].map(max_age_years).lt(18)
    L = L.rename(columns={"match": "match_code", "elig": "eligibility_code", "flag": "eligibility_flag", "verified": "status_verified"})
    cols = ["subtype", "nct", "match_code", "eligibility_code", "eligibility_flag", "status", "status_verified", "last_update_posted", "stale",
            "on_adjudication_list", "max_age", "max_age_lt18", "std_ages", "agents", "phases", "conditions", "title"]
    L = L.sort_values(["subtype", "match_code", "nct"])[cols]
    L.to_csv(os.path.join(OUT, "open_eligible_trials_by_subtype.csv"), index=False)
    th = (L.groupby("subtype").agg(n_open_eligible=("nct", "nunique"), n_FULL=("match_code", lambda x: int((x == "FULL").sum())),
                                   n_PARTIAL=("match_code", lambda x: int((x == "PARTIAL").sum())), n_TN=("eligibility_code", lambda x: int((x == "TN").sum())),
                                   n_SB=("eligibility_code", lambda x: int((x == "SB").sum())), n_stale=("stale", "sum"),
                                   n_on_adjudication_list=("on_adjudication_list", "sum"), n_max_age_lt18=("max_age_lt18", "sum"))
          .reindex(SUBTYPES).fillna(0).astype({"n_open_eligible": int}).reset_index())
    th.to_csv(os.path.join(OUT, "thin_coverage_summary.csv"), index=False)
    print("\n", th.to_string())

    # ================= data checks
    chk = []
    # NCT counted for several subtypes
    multi = op.groupby("nct").subtype.nunique()
    chk.append(dict(check="open eligible NCTs counted under >1 subtype", value=int((multi > 1).sum())))
    # candidates counted as matched where coded as NONE etc
    chk.append(dict(check="candidate rows total / unique NCT", value=f"{len(cand)} / {cand.nct.nunique()}"))
    boundary = T_final[T_final.status.isin(OPEN) & (T_final.verified.map(months_before_snapshot) == STALE_MONTHS)]
    chk.append(dict(check="open candidate rows with verified date exactly 24 months before snapshot (stale-boundary ambiguity)", value=len(boundary)))
    pd.DataFrame(chk).to_csv(os.path.join(OUT, "data_checks.csv"), index=False)
    print(pd.DataFrame(chk).to_string())


if __name__ == "__main__":
    sys.exit(main())
