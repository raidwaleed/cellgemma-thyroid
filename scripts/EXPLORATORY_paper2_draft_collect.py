"""Collect, from committed result files only, every number the Paper #2 draft will quote."""
import json
from fractions import Fraction
REPO = "/home/user/cellgemma-thyroid/"
D1 = REPO + "results/EXPLORATORY_thyroid_reality_check/"
D2 = REPO + "results/EXPLORATORY_thyroid_round2/"
out = {}

r2 = json.load(open(D2 + "pair_results.json")); R = r2["responses"]; P = r2["primary"]
rec2 = json.load(open(D2 + "run_record.json")); g = json.load(open(D2 + "ggen_report.json"))
r1 = json.load(open(D1 + "pair_results.json")); ps1 = r1["primary_summary"]
rec1 = json.load(open(D1 + "run_record.json")); s12 = json.load(open(D1 + "SENSITIVITY_S12.json"))
f2 = json.load(open(D2 + "fetch_report.json"))

out["r2_verdict"] = P["verdict"]; out["r2_p_str"] = P["p"]; out["r2_p"] = float(Fraction(P["p"]))
out["r2_T"] = float(Fraction(P["T_obs"]))
out["r2_T_line"] = {k: float(Fraction(v["T_obs"])) for k, v in P["per_line"].items()}
out["r2_n_rep_total"] = P["n_repairings_total"]; out["r2_n_rep_le"] = P["n_repairings_at_most_observed"]
out["r2_by_line"] = P["n_informative_by_line"]; out["r2_ggen_ok"] = P["ggen_ok"]
out["r2_S1"] = (P["S1_n_top14"], P["S1_n_informative"], P["S1_exact_chance_of_this_or_better"])
s8 = {k: Fraction(v["p"]) for k, v in P["S8_leave_one_pair_out"].items()}
out["r2_s8"] = {k: (str(v), float(v), P["S8_leave_one_pair_out"][k]["verdict"]) for k, v in s8.items()}
lo = min(s8, key=s8.get); hi = max(s8, key=s8.get)
out["r2_s8_lo"] = (lo, str(s8[lo]), float(s8[lo])); out["r2_s8_hi"] = (hi, str(s8[hi]), float(s8[hi]))
out["r2_s8_all_not_supported"] = all(v["verdict"] == "NOT SUPPORTED" for v in P["S8_leave_one_pair_out"].values())

PRIM = ["A1", "A3", "B5", "B6", "B1", "B3", "B4", "B7"]
resp = {}
for k in list(R):
    v = R[k]
    dn = v["drug"].split(" (")[0]
    pdv = (v.get("secondary") or {}).get("per_drug", {}).get(dn)
    sec = v.get("secondary") or {}
    resp[k] = dict(
        line=v["line"], drug=dn, series=v["series"], dose_time=v.get("dose_time"), tier=v["tier"],
        variant=v.get("variant"), informative=v["informative"], status=v["status"],
        n_U=v.get("n_U"), rank=(pdv or {}).get("rank"), N=(pdv or {}).get("N"),
        pct=v.get("percentile"), rho=(pdv or {}).get("rho"),
        top14=(pdv or {}).get("S1_top14"), inverted=(pdv or {}).get("S4_inverted_bottom14"),
        luck=(pdv or {}).get("S11_null_top14_rate"), shufp=(pdv or {}).get("S11_perm_p_of_observed_rank"),
        g1=(v.get("gates") or {}).get("G1", {}).get("r_SB") if (v.get("gates") or {}).get("G1") else None,
        g2=(v.get("gates") or {}).get("G2"),
        dmso=sec.get("S5_DMSO_position"), dmso_flag=sec.get("S5_DMSO_flag_generic"),
        tmpl=sec.get("S5_mean_template_position"), tmpl_flag=sec.get("S5_mean_template_flag_generic"),
        s3_class=sec.get("S3_class"), s3_rank=sec.get("S3_best_class_rank"), s3_ok=sec.get("S3_success"),
        s3_chance=sec.get("S3_chance"), s9=sec.get("S9_line_rank"),
        s10={gg: (x.get("z"), x.get("mean_vote")) for gg, x in (sec.get("S10_mpas") or {}).items()},
        n_ctrl=len(((f2.get("pairs") or {}).get(k) or {}).get("control_labels", []) or []),
        n_trt=len(((f2.get("pairs") or {}).get(k) or {}).get("treated_labels", []) or []),
    )
out["resp"] = resp
out["r2_ggen"] = dict(n=g["n_new_generations"], bridge=[(b["line"], b["drug"], b["rank"]) for b in g["bridging"]],
                      called_new=g["called_genes"]["new_mean"], called_old=g["called_genes"]["existing_mean"],
                      cap_new=g["token_cap_share"]["new"], cap_old=g["token_cap_share"]["existing"],
                      n_existing_gens=g["called_genes"]["n_existing"], outside=g["new_calls_outside_model_vocabulary"])
out["r2_lock_commit"] = rec2["lock"]["lock"]["commit"][:7]; out["r2_scored_at"] = rec2["scored_at"]
out["r2_versions"] = rec2["versions"]; out["r2_vocab"] = rec2["vocabulary_size"]
out["r2_n_gens_existing"] = rec2["n_generations_existing"]

# Round 1
out["r1_verdict"] = ps1["verdict"]; out["r1_k"] = ps1["k"]; out["r1_succ"] = ps1["successes"]
out["r1_chance"] = ps1["chance_of_this_or_better"]; out["r1_chance_shuf"] = ps1["S11_exact_chance_shuffled_null"]
out["r1_per_pair_chance"] = ps1["per_pair_chance"]; out["r1_s1_p"] = ps1["S1_mean_rank_exact_p"]
r1p = {}
for k in ("P1", "P2", "P3", "S-a", "S-b", "S-c"):
    v = r1["pairs"][k]; sec = v.get("secondary") or {}
    r1p[k] = dict(line=v["line"], drug=v["drug"], series=v["series"], tier=v["tier"], note=v.get("note"),
                  informative=v["informative"], status=v["status"], rank=v.get("rank"), pct=v.get("percentile"),
                  rho=v.get("rho_true"), n_U=v.get("n_U"), inverted=v.get("inverted_bottom14"),
                  g1=(v.get("gates") or {}).get("G1", {}).get("r_SB") if (v.get("gates") or {}).get("G1") else None,
                  g2=(v.get("gates") or {}).get("G2"),
                  dmso=sec.get("S5_DMSO_position"), tmpl=sec.get("S5_mean_template_position"),
                  s3_rank=sec.get("S3_best_class_rank"), s3_ok=sec.get("S3_success"), s9=sec.get("S9_line_rank"),
                  luck=sec.get("S11_null_top14_rate"), shufp=sec.get("S11_perm_p_of_observed_rank"),
                  s10={gg: (x.get("z"), x.get("mean_vote")) for gg, x in (sec.get("S10_mpas") or {}).items()})
out["r1_pairs"] = r1p
out["r1_lock_commit"] = rec1["lock"]["commit"][:7]; out["r1_scored_at"] = rec1["scored_at"]
out["r1_n_gens"] = rec1["n_generations"]; out["r1_vocab"] = rec1["vocabulary_size"]; out["r1_ncand"] = rec1["n_candidates"]
cd = s12["combined_descriptive"]
out["s12"] = dict(verdict=cd["verdict"], k=cd["k"], succ=cd["successes"], chance=cd["nominal_chance"],
                  chance_shuf=cd["S11_exact_chance"], differs=cd["differs_from_locked"],
                  p3x_rank=s12["pairs"]["P3x"]["rank"], p3x_rho=s12["pairs"]["P3x"]["rho_true"],
                  scx_rank=s12["pairs"]["S-cx"]["rank"],
                  p3x_tmpl=s12["pairs"]["P3x"]["secondary"]["S5_mean_template_position"],
                  p3x_dmso=s12["pairs"]["P3x"]["secondary"]["S5_DMSO_position"],
                  p3x_s9=s12["pairs"]["P3x"]["secondary"]["S9_line_rank"],
                  checks=s12["checks"])
import os
os.makedirs(".cache", exist_ok=True)
json.dump(out, open(".cache/EXPLORATORY_paper2_draft_facts.json", "w"), indent=1, default=str)
print("collected. r2:", out["r2_verdict"], out["r2_p_str"], "| r1:", out["r1_verdict"], "k=%d succ=%d" % (out["r1_k"], out["r1_succ"]))
print("S8 all NOT SUPPORTED:", out["r2_s8_all_not_supported"], "| range", out["r2_s8_lo"], out["r2_s8_hi"])
print("replicates:", {k: (resp[k]["n_ctrl"], resp[k]["n_trt"]) for k in PRIM})
print("S5 template:", {k: resp[k]["tmpl"] for k in PRIM}, "| DMSO:", {k: resp[k]["dmso"] for k in PRIM})
