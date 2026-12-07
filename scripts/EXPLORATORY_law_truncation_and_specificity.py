#!/usr/bin/env python3
"""EXPLORATORY, POST HOC ($0, no GPU/network): two analyses on CellGemma A549 generations already on disk.

 B  Truncation control  - can the 1024-token cap explain between-arm differences in M1/M2/M3?
 C  Drug specificity    - 24x24 cross-drug M1 matrix per arm, identification accuracy, confusion vs
                          real similarity of the measured truths, response strength vs right-drug M1.

Reuses scripts/EXPLORATORY_input_shift_analyse.py (parse_with_positions, score_gene_lists,
build_drug_truth_map, build_baseline_g, load_frozen_parse); no metric is reimplemented.

Prefix variant (B-i): for each generation take the first N *deduplicated* signed tokens (the same
dedup / output-position convention as the frozen scorer), split them into up/down lists, then call the
frozen score_gene_lists (K = 100 is a cap, so K = min(100, n genes in prefix)).  Because a short prefix
rarely holds >=20 genes in BOTH directions, the frozen min-20 scorability rule is relaxed to min 10 for
all prefix variants (including N=all, "full_min10"); "full_frozen" uses the frozen rule (20) as in PREREG III/IV.

Run:  python -I scripts/EXPLORATORY_law_truncation_and_specificity.py
Seeds fixed; output in results/EXPLORATORY_input_shift_law/posthoc/.
"""
from __future__ import annotations
import importlib.util, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location("isa", ROOT / "scripts/EXPLORATORY_input_shift_analyse.py")
isa = importlib.util.module_from_spec(_spec)
sys.modules["isa"] = isa
_spec.loader.exec_module(isa)

PRIOR_RAW = ROOT / "results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv"
NEW_RAW = ROOT / "results/EXPLORATORY_input_shift_law/raw/cellgemma_raw_outputs.csv"
TRUTH = ROOT / "results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
DRUGS = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"
PANEL = ROOT / "drug_panel.csv"
OUT = ROOT / "results/EXPLORATORY_input_shift_law/posthoc"

SEED = 20261215
N_BOOT = 10000
NS = [50, 100, 150, 200, 300, 400]
MIN_DIR_PREFIX = 10
ARMS = ["T", "M", "D", "k3", "k10", "k30", "d500", "d1543", "d5000", "d20000"]
CONTRASTS = [("T-D", "T", "D"), ("T-d1543", "T", "d1543"), ("T-k3", "T", "k3"), ("d1543-d500", "d1543", "d500")]
METRICS = ["M1", "M2", "M3"]


def boot_ci(diff, rng_seed):
    """diff: per-drug paired difference vector (NaN dropped). Mean + 95% percentile bootstrap over drugs."""
    d = np.asarray(diff, float)
    d = d[np.isfinite(d)]
    rng = np.random.default_rng(rng_seed)
    idx = rng.integers(0, len(d), size=(N_BOOT, len(d)))
    bm = d[idx].mean(axis=1)
    return dict(mean=float(d.mean()), lo=float(np.percentile(bm, 2.5)), hi=float(np.percentile(bm, 97.5)), n_drugs=int(len(d)))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    frozen_parse = isa.load_frozen_parse(isa.SCORER_PATH)
    ctl = json.loads(isa.CONTROLS_PATH.read_text())["tahoe"]
    universe = [g.upper() for g in ctl["genes"]]
    delta_map = {k.upper(): float(v) for k, v in json.loads(isa.DELTA_PATH.read_text()).items()}
    truth_df = pd.read_parquet(TRUTH)
    truth_map = isa.build_drug_truth_map(truth_df, universe_set=set(universe))
    drugs = pd.read_csv(DRUGS).sort_values("tahoe_drug")["tahoe_drug"].astype(str).str.strip().tolist()
    nd = len(drugs)
    assert nd == 24

    prior = pd.read_csv(PRIOR_RAW)
    new = pd.read_csv(NEW_RAW)
    raw = pd.concat([prior, new], ignore_index=True)
    raw["arm"] = raw["arm"].astype(str).str.strip()
    raw["tahoe_drug"] = raw["tahoe_drug"].astype(str).str.strip()
    raw = raw[raw["arm"].isin(ARMS)].reset_index(drop=True)
    assert len(raw) == 3 * 240 + 7 * 120
    raw["trunc"] = (raw["finished_eos"].astype(int) == 0)

    parsed = [isa.parse_with_positions(t, frozen_parse=frozen_parse) for t in raw["raw_text"]]
    raw["n_tok_dedup"] = [len(p[2]) for p in parsed]

    # ------------------------------------------------------------------ B0: can truncation affect M1 at all?
    rows = []
    for i, (up, dn, pos) in enumerate(parsed):
        pu = pos[up[99]] if len(up) >= 100 else np.nan
        pdn = pos[dn[99]] if len(dn) >= 100 else np.nan
        both = np.isfinite(pu) and np.isfinite(pdn)
        tot = len(pos)
        rows.append(dict(i=i, n_up=len(up), n_dn=len(dn), pos100up=pu, pos100dn=pdn, both100=both,
                         pos_both=(max(pu, pdn) if both else np.nan), n_tok=tot,
                         tail_after_both=(tot - 1 - max(pu, pdn) if both else np.nan)))
    b0 = pd.concat([raw[["arm", "tahoe_drug", "trunc", "new_tokens"]], pd.DataFrame(rows)], axis=1)
    b0.to_csv(OUT / "B0_per_generation_positions.csv", index=False)
    b0_rows = []
    for arm in ARMS:
        for lab, sub in [("all", b0[b0.arm == arm]), ("truncated", b0[(b0.arm == arm) & b0.trunc]),
                         ("natural_eos", b0[(b0.arm == arm) & ~b0.trunc])]:
            if len(sub) == 0:
                continue
            bo = sub[sub.both100]
            q = lambda s, p: float(np.percentile(s, p)) if len(s) else np.nan
            b0_rows.append(dict(
                arm=arm, subset=lab, n_gen=len(sub),
                frac_truncated=float(sub.trunc.mean()),
                frac_lt100_up=float((sub.n_up < 100).mean()), frac_lt100_dn=float((sub.n_dn < 100).mean()),
                frac_lt100_either=float(((sub.n_up < 100) | (sub.n_dn < 100)).mean()),
                frac_lt20_either=float(((sub.n_up < 20) | (sub.n_dn < 20)).mean()),
                median_dedup_tokens=float(sub.n_tok.median()),
                n_both100=int(len(bo)),
                pos100up_median=q(sub.pos100up.dropna(), 50), pos100dn_median=q(sub.pos100dn.dropna(), 50),
                pos_both_p50=q(bo.pos_both, 50), pos_both_p90=q(bo.pos_both, 90), pos_both_max=q(bo.pos_both, 100),
                tail_after_both_p10=q(bo.tail_after_both, 10), tail_after_both_p50=q(bo.tail_after_both, 50),
                tail_after_both_min=q(bo.tail_after_both, 0)))
    b0_tab = pd.DataFrame(b0_rows)
    b0_tab.to_csv(OUT / "B0_truncation_reach_summary.csv", index=False)

    # ------------------------------------------------------------------ B(i): prefix variants
    gen_rows = []
    variants = [("full_frozen", None, 20), ("full_min10", None, MIN_DIR_PREFIX)] + [(f"N{n}", n, MIN_DIR_PREFIX) for n in NS]
    for vname, N, mind in variants:
        for i, (up, dn, pos) in enumerate(parsed):
            r = raw.iloc[i]
            if N is None:
                u, d = up, dn
            else:
                u = [g for g in up if pos[g] < N]
                d = [g for g in dn if pos[g] < N]
            sc = isa.score_gene_lists(u, d, pos, truth_map[r.tahoe_drug], min_dir=mind)
            gen_rows.append(dict(variant=vname, arm=r.arm, tahoe_drug=r.tahoe_drug, trunc=bool(r.trunc),
                                 scorable=bool(sc["scorable"]), n_up_used=min(len(u), 100), n_dn_used=min(len(d), 100),
                                 M1=sc["M1"], M2=sc["M2"], M3=sc["M3"]))
    gen = pd.DataFrame(gen_rows)

    def drug_means(df):
        """per (variant, arm, subset) -> per-drug mean metric vector (NaN where no gens)."""
        out = {}
        for (v, a), g in df.groupby(["variant", "arm"]):
            for sub_lab, gg in [("all", g), ("truncated", g[g.trunc]), ("natural_eos", g[~g.trunc])]:
                for m in METRICS:
                    s = gg[gg.scorable].groupby("tahoe_drug")[m].mean()
                    out[(v, a, sub_lab, m)] = s.reindex(drugs).to_numpy(float)
        return out
    dm = drug_means(gen)

    arm_rows = []
    for (v, a, sub_lab, m), vec in dm.items():
        g = gen[(gen.variant == v) & (gen.arm == a)]
        if sub_lab == "truncated":
            g = g[g.trunc]
        elif sub_lab == "natural_eos":
            g = g[~g.trunc]
        arm_rows.append(dict(variant=v, arm=a, subset=sub_lab, metric=m, mean_over_drugs=float(np.nanmean(vec)) if np.isfinite(vec).any() else np.nan,
                             n_drugs_with_data=int(np.isfinite(vec).sum()), n_gen=int(len(g)), n_scorable=int(g.scorable.sum()),
                             mean_n_up=float(g.n_up_used.mean()) if len(g) else np.nan, mean_n_dn=float(g.n_dn_used.mean()) if len(g) else np.nan))
    arm_tab = pd.DataFrame(arm_rows)
    arm_tab.to_csv(OUT / "B_arm_metrics_by_variant_and_truncation.csv", index=False)

    con_rows = []
    seed_i = 0
    for v, _, _ in variants:
        for sub_lab in ["all", "truncated", "natural_eos"]:
            for cname, a, b in CONTRASTS:
                for m in METRICS:
                    seed_i += 1
                    diff = dm[(v, a, sub_lab, m)] - dm[(v, b, sub_lab, m)]  # paired by drug; NaN dropped
                    if np.isfinite(diff).sum() < 5:
                        con_rows.append(dict(variant=v, subset=sub_lab, contrast=cname, metric=m, mean=np.nan, lo=np.nan, hi=np.nan, n_drugs=int(np.isfinite(diff).sum())))
                        continue
                    r = boot_ci(diff, SEED + seed_i)
                    con_rows.append(dict(variant=v, subset=sub_lab, contrast=cname, metric=m, **r))
    con_tab = pd.DataFrame(con_rows)
    con_tab.to_csv(OUT / "B_contrasts_bootstrap.csv", index=False)

    # ------------------------------------------------------------------ C: 24x24 matrices (M1, full text, frozen rule)
    # score each generation's FULL text against every drug's truth
    mats = {a: np.full((nd, nd), np.nan) for a in ARMS}
    acc = {a: [[[] for _ in range(nd)] for _ in range(nd)] for a in ARMS}
    for i, (up, dn, pos) in enumerate(parsed):
        r = raw.iloc[i]
        ii = drugs.index(r.tahoe_drug)
        for j, dj in enumerate(drugs):
            sc = isa.score_gene_lists(up, dn, pos, truth_map[dj])
            if sc["scorable"] and np.isfinite(sc["M1"]):
                acc[r.arm][ii][j].append(sc["M1"])
    for a in ARMS:
        for i in range(nd):
            for j in range(nd):
                if acc[a][i][j]:
                    mats[a][i, j] = np.mean(acc[a][i][j])
        pd.DataFrame(mats[a], index=drugs, columns=drugs).to_csv(OUT / f"C_M1_matrix_{a}.csv")

    # Baseline G on all drugs
    u_g, d_g, pos_g = isa.build_baseline_g(delta_map, universe)
    g_vec = np.array([isa.score_gene_lists(u_g, d_g, pos_g, truth_map[d])["M1"] for d in drugs])

    # truth similarity and strength
    lfc = {d: truth_map[d].lfc_map for d in drugs}
    common = sorted(set.intersection(*[set(lfc[d]) for d in drugs]))
    L = np.array([[lfc[d][g] for g in common] for d in drugs])
    pear = np.corrcoef(L)
    spear = np.array(pd.DataFrame(L.T).corr(method="spearman"))
    sgn = np.sign(L)
    sign_agree = np.array([[float((sgn[i] == sgn[j]).mean()) for j in range(nd)] for i in range(nd)])
    # sig-gene sign agreement: among genes in measured top-100-up/down sets (the M1 targets), agreement of direction
    pd.DataFrame(pear, index=drugs, columns=drugs).to_csv(OUT / "C_truth_pearson_log2fc.csv")
    pd.DataFrame(spear, index=drugs, columns=drugs).to_csv(OUT / "C_truth_spearman_log2fc.csv")
    pd.DataFrame(sign_agree, index=drugs, columns=drugs).to_csv(OUT / "C_truth_sign_agreement.csv")

    meta = pd.read_csv(DRUGS).assign(tahoe_drug=lambda x: x.tahoe_drug.astype(str).str.strip()).set_index("tahoe_drug").loc[drugs]
    panel = pd.read_csv(PANEL)
    panel["drug_name"] = panel["drug_name"].astype(str)
    tgt = {}
    for d in drugs:
        pn = meta.loc[d, "panel_drug_name"]
        m_ = panel[panel.drug_name.str.lower() == str(pn).lower()]
        tgt[d] = (m_.iloc[0]["gdsc_putative_target"] if len(m_) else "NA", m_.iloc[0]["gdsc_pathway"] if len(m_) else "NA")
    group = meta["pathway_group"].astype(str).tolist()
    gdsc_path = [tgt[d][1] for d in drugs]
    target = [tgt[d][0] for d in drugs]
    pd.DataFrame(dict(tahoe_drug=drugs, pathway_group=group, gdsc_pathway=gdsc_path, gdsc_putative_target=target)).to_csv(OUT / "C_drug_classes.csv", index=False)

    strength = pd.DataFrame(dict(
        tahoe_drug=drugs,
        n_sig_total=[truth_map[d].n_sig_up_total + truth_map[d].n_sig_dn_total for d in drugs],
        mean_abs_lfc_all=[np.mean(np.abs(list(lfc[d].values()))) for d in drugs],
        frac_meas_pos=[truth_map[d].frac_meas_pos for d in drugs],
        baselineG_M1=g_vec))
    # mean |lfc| over the significant genes
    tdf = truth_df.copy()
    tdf["tahoe_drug"] = tdf.tahoe_drug.astype(str).str.strip()
    tdf = tdf[tdf.padj < 0.05]
    ms = tdf.groupby("tahoe_drug").log2FoldChange.apply(lambda s: np.nanmean(np.abs(s)))
    strength["mean_abs_lfc_sig"] = ms.reindex(drugs).to_numpy()

    iu = ~np.eye(nd, dtype=bool)
    summ = {}
    id_per_drug = {}
    conf_rows = []
    cls_same = {"pathway_group": np.array([[group[i] == group[j] for j in range(nd)] for i in range(nd)]),
                "gdsc_pathway": np.array([[gdsc_path[i] == gdsc_path[j] for j in range(nd)] for i in range(nd)])}
    for a in ARMS:
        M = mats[a]
        Mc = M - np.nanmean(M, axis=0, keepdims=True)  # column-centred (removes "easy truth" effect)
        diag = np.diag(M)
        res = dict(diag_mean=float(np.nanmean(diag)), offdiag_mean=float(np.nanmean(M[iu])),
                   baselineG_mean=float(np.nanmean(g_vec)))
        for lab, X in [("raw", M), ("colcentred", Mc)]:
            ranks = np.array([1 + int(np.sum(X[i, :][np.arange(nd) != i] > X[i, i])) for i in range(nd)])
            rr = 1.0 / ranks
            id_per_drug[(a, lab)] = (ranks, rr)
            res[f"top1_{lab}"] = float((ranks == 1).mean())
            res[f"mrr_{lab}"] = float(rr.mean())
            res[f"mean_rank_{lab}"] = float(ranks.mean())
        # Baseline-G-referenced: subtract G's M1 for each truth column (drug-agnostic difficulty)
        Mg = M - g_vec[None, :]
        ranks = np.array([1 + int(np.sum(Mg[i, :][np.arange(nd) != i] > Mg[i, i])) for i in range(nd)])
        id_per_drug[(a, "minusG")] = (ranks, 1.0 / ranks)
        res["top1_minusG"] = float((ranks == 1).mean()); res["mrr_minusG"] = float((1.0 / ranks).mean())
        # confusion: for each row i, the off-diagonal truth j with the highest column-centred M1
        top_conf = []
        for i in range(nd):
            row = Mc[i].copy(); row[i] = -np.inf
            j = int(np.argmax(row))
            top_conf.append(j)
            conf_rows.append(dict(arm=a, drug_generated_for=drugs[i], most_confused_truth=drugs[j], M1_colcentred=float(Mc[i, j]),
                                  own_truth_M1_colcentred=float(Mc[i, i]), same_pathway_group=bool(cls_same["pathway_group"][i, j]),
                                  same_gdsc_pathway=bool(cls_same["gdsc_pathway"][i, j]),
                                  truth_pearson_ij=float(pear[i, j]), truth_sign_agree_ij=float(sign_agree[i, j]),
                                  truth_pearson_rank_of_j_among_others=int(1 + np.sum(np.delete(pear[i], [i, j]) > pear[i, j]))))
        tc = np.array(top_conf)
        res["frac_top_confused_same_pathway_group"] = float(np.mean([cls_same["pathway_group"][i, tc[i]] for i in range(nd)]))
        res["frac_top_confused_same_gdsc_pathway"] = float(np.mean([cls_same["gdsc_pathway"][i, tc[i]] for i in range(nd)]))
        res["chance_same_pathway_group"] = float(cls_same["pathway_group"][iu].mean())
        res["chance_same_gdsc_pathway"] = float(cls_same["gdsc_pathway"][iu].mean())
        # is confusion explained by truth similarity?  across the 552 ordered pairs
        x = Mc[iu]; ok = np.isfinite(x)
        for nm, S in [("pearson", pear), ("spearman", spear), ("sign_agree", sign_agree)]:
            res[f"spearman_confusion_vs_truth_{nm}"] = float(stats.spearmanr(x[ok], S[iu][ok]).statistic)
        # top-confused truth = most similar truth?
        top_sim = np.array([int(np.argmax(np.where(np.arange(nd) == i, -np.inf, pear[i]))) for i in range(nd)])
        res["frac_top_confused_equals_most_similar_truth"] = float(np.mean(tc == top_sim))
        res["mean_truth_pearson_of_top_confused"] = float(np.mean([pear[i, tc[i]] for i in range(nd)]))
        res["mean_truth_pearson_all_pairs"] = float(pear[iu].mean())
        # within-row: does own-vs-other M1 gap track similarity?  partial: Spearman of row-wise (M1[i,j]) vs pear[i,j], averaged over rows
        rho_rows = [stats.spearmanr(np.delete(M[i], i), np.delete(pear[i], i)).statistic for i in range(nd)]
        res["mean_rowwise_spearman_M1_vs_truth_pearson"] = float(np.nanmean(rho_rows))
        summ[a] = res
    pd.DataFrame(summ).T.to_csv(OUT / "C_arm_specificity_summary.csv")
    pd.DataFrame(conf_rows).to_csv(OUT / "C_most_confused_per_drug.csv", index=False)

    # most-confused unordered pairs (arm-averaged over all arms, column-centred)
    avgc = np.nanmean([mats[a] - np.nanmean(mats[a], axis=0, keepdims=True) for a in ARMS], axis=0)
    pairs = []
    for i in range(nd):
        for j in range(i + 1, nd):
            pairs.append(dict(drug_a=drugs[i], drug_b=drugs[j], confusion_colcentred=float((avgc[i, j] + avgc[j, i]) / 2),
                              truth_pearson=float(pear[i, j]), truth_sign_agree=float(sign_agree[i, j]),
                              same_pathway_group=bool(cls_same["pathway_group"][i, j]), same_gdsc_pathway=bool(cls_same["gdsc_pathway"][i, j])))
    pairs = pd.DataFrame(pairs).sort_values("confusion_colcentred", ascending=False)
    pairs.to_csv(OUT / "C_pair_confusion_all_arms_avg.csv", index=False)
    top30 = pairs.head(30)
    pair_sum = dict(
        n_pairs=int(len(pairs)),
        top30_frac_same_pathway_group=float(top30.same_pathway_group.mean()), all_pairs_frac_same_pathway_group=float(pairs.same_pathway_group.mean()),
        top30_frac_same_gdsc_pathway=float(top30.same_gdsc_pathway.mean()), all_pairs_frac_same_gdsc_pathway=float(pairs.same_gdsc_pathway.mean()),
        top30_mean_truth_pearson=float(top30.truth_pearson.mean()), all_pairs_mean_truth_pearson=float(pairs.truth_pearson.mean()),
        spearman_pair_confusion_vs_truth_pearson=float(stats.spearmanr(pairs.confusion_colcentred, pairs.truth_pearson).statistic),
        spearman_pair_confusion_vs_truth_sign_agree=float(stats.spearmanr(pairs.confusion_colcentred, pairs.truth_sign_agree).statistic))

    # identification contrasts with bootstrap over drugs (paired)
    id_rows = []
    for a in ARMS:
        for lab in ["raw", "colcentred", "minusG"]:
            ranks, rr = id_per_drug[(a, lab)]
            for nm, v in [("top1", (ranks == 1).astype(float)), ("mrr", rr)]:
                id_rows.append(dict(arm=a, scoring=lab, stat=nm, **boot_ci(v, SEED + 5000 + len(id_rows))))
    pd.DataFrame(id_rows).to_csv(OUT / "C_identification_by_arm_bootstrap.csv", index=False)
    idc = []
    for lab in ["raw", "colcentred", "minusG"]:
        for cname, a, b in [("T-D", "T", "D"), ("T-d1543", "T", "d1543"), ("T-d500", "T", "d500"), ("d1543-D", "d1543", "D"),
                            ("d1543-d500", "d1543", "d500"), ("M-D", "M", "D")]:
            for nm, k in [("top1", 0), ("mrr", 1)]:
                va = id_per_drug[(a, lab)]; vb = id_per_drug[(b, lab)]
                f = (lambda p: (p[0] == 1).astype(float)) if k == 0 else (lambda p: p[1])
                idc.append(dict(scoring=lab, contrast=cname, stat=nm, **boot_ci(f(va) - f(vb), SEED + 9000 + len(idc))))
    pd.DataFrame(idc).to_csv(OUT / "C_identification_contrasts_bootstrap.csv", index=False)

    # right-drug M1 vs response strength
    str_rows = []
    for a in ARMS:
        right = np.diag(mats[a])
        wrong = np.array([np.nanmean(np.delete(mats[a][i], i)) for i in range(nd)])
        for col in ["n_sig_total", "mean_abs_lfc_all", "mean_abs_lfc_sig", "frac_meas_pos", "baselineG_M1"]:
            x = strength[col].to_numpy(float)
            for nm, y in [("right_M1", right), ("right_minus_wrongmean", right - wrong)]:
                ok = np.isfinite(x) & np.isfinite(y)
                rho = stats.spearmanr(x[ok], y[ok])
                rng = np.random.default_rng(SEED + 700 + len(str_rows))
                idx = rng.integers(0, ok.sum(), size=(2000, ok.sum()))
                xs, ys = x[ok], y[ok]
                bs = np.array([stats.spearmanr(xs[ix], ys[ix]).statistic for ix in idx])
                str_rows.append(dict(arm=a, strength_measure=col, outcome=nm, spearman=float(rho.statistic), p=float(rho.pvalue),
                                     lo=float(np.nanpercentile(bs, 2.5)), hi=float(np.nanpercentile(bs, 97.5)), n=int(ok.sum())))
    pd.DataFrame(str_rows).to_csv(OUT / "C_right_drug_M1_vs_response_strength.csv", index=False)
    strength["right_M1_T"] = np.diag(mats["T"]); strength["right_M1_D"] = np.diag(mats["D"]); strength["right_M1_d1543"] = np.diag(mats["d1543"])
    strength.to_csv(OUT / "C_per_drug_strength_and_rightM1.csv", index=False)

    summary = dict(label="EXPLORATORY, POST HOC, not pre-registered", seed=SEED, n_boot=N_BOOT, prefix_Ns=NS, prefix_min_dir=MIN_DIR_PREFIX,
                   baselineG_M1_mean=float(np.nanmean(g_vec)), pair_summary=pair_sum,
                   arm_specificity=summ, n_common_genes_truth_corr=len(common),
                   input_sha256=dict(prior_raw=isa.sha256_file(PRIOR_RAW), new_raw=isa.sha256_file(NEW_RAW), truth=isa.sha256_file(TRUTH)))
    (OUT / "posthoc_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("done", OUT)


if __name__ == "__main__":
    main()
