#!/usr/bin/env python3
"""EXPLORATORY: selective drug sensitivity of anaplastic / all thyroid carcinoma lines in public screens.

Implements notes/PREREG_ATC_DRUG_SENSITIVITY.md (DRAFT until the reviewer freezes it). Hypothesis-generating only.

Sub-commands
  selftest   synthetic data only; no files read except this script.
  power      synthetic power simulation (writes a small csv; no real data).
  coverage   line membership and drug counts per screen (counts of non-missing cells only; no response value is
             printed or summarised; no per-drug comparison).
  analyse    the pre-registered analysis on real response values. Refuses to run unless
             notes/PREREG_ATC_DRUG_SENSITIVITY.sha256.txt exists and matches the pre-registration file.
  join       joins lead drugs / classes to a CRISPR-dependency gene list (rule in the pre-registration, section 11).

Run on downloaded data with `python3 -I` (the CTRPv2 loader additionally needs the `rdata` package).
"""
import argparse, hashlib, itertools, json, math, os, re, sys, warnings
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data", "atc_drug_sensitivity")
OUT = os.path.join(REPO, "results", "EXPLORATORY_atc_drug_sensitivity")
PREREG = os.path.join(REPO, "notes", "PREREG_ATC_DRUG_SENSITIVITY.md")
PREREG_SHA = os.path.join(REPO, "notes", "PREREG_ATC_DRUG_SENSITIVITY.sha256.txt")

# ----------------------------------------------------------------------------------------------------------
# FROZEN CONFIGURATION (pre-registration section 6-10). Changing a value changes the pre-registration.
# ----------------------------------------------------------------------------------------------------------
CFG = dict(
    seed=20261230,
    min_fg_atc=4,            # minimum foreground lines with a value for a drug entry, ATC set (PRISM and CTRPv2 contain only 4 ATC lines)
    min_fg_thy_abs=6,        # all-thyroid set: max(6, ceil(0.5 * thyroid lines present in that screen))
    min_fg_thy_frac=0.5,
    min_bg=100,              # minimum background lines with a value
    q_max=0.10,              # BH q
    theta_min=0.80,          # probability-of-superiority threshold
    delta_min=0.5,           # robust standardised median difference threshold
    strata_min_fg=3,
    class_min_drugs=5, class_q_max=0.10,
    calib_K=20, calib_n_fg=7,
    gate_braf_theta=0.70, gate_mek_theta=0.65, gate_p=1e-3, gate_min_mut=5, gate_min_wt=100,
    sign_gate_min_rho=0.30, sign_gate_n=20000,
    family_min_screens_for_lead=2,
)
HEME = {"Myeloid", "Lymphoid"}
SALT = {"hydrochloride", "hcl", "dihydrochloride", "mesylate", "tosylate", "sulfate", "sulphate", "maleate", "citrate",
        "phosphate", "fumarate", "succinate", "tartrate", "acetate", "sodium", "potassium", "bromide", "besylate",
        "malate", "hydrobromide", "monohydrate", "hydrate"}
ALIASES = {"azd6244": "selumetinib", "arry142886": "selumetinib", "gsk1120212": "trametinib", "jtp74057": "trametinib",
           "rdea119": "refametinib", "bay869766": "refametinib", "mek162": "binimetinib", "arry438162": "binimetinib",
           "gdc0973": "cobimetinib", "xl518": "cobimetinib", "ci1040": "pd184352", "pd0184352": "pd184352",
           "gsk2118436": "dabrafenib", "plx4032": "vemurafenib", "rg7204": "vemurafenib", "lgx818": "encorafenib",
           "plx-4720": "plx4720", "azd8330": "azd8330", "tak733": "tak733"}
WATCH = ["dabrafenib", "vemurafenib", "encorafenib", "trametinib", "selumetinib", "binimetinib", "cobimetinib", "sorafenib", "lenvatinib",
         "cabozantinib", "vandetanib", "palbociclib", "ribociclib", "abemaciclib", "alpelisib", "everolimus", "temsirolimus", "bortezomib",
         "panobinostat", "vorinostat", "paclitaxel", "docetaxel", "doxorubicin", "selpercatinib", "pralsetinib", "larotrectinib",
         "entrectinib", "crizotinib"]      # fixed reporting list: reported whatever the outcome (names only; no claim attached)
PC_DRUGS = {
    "BRAF": {"dabrafenib", "vemurafenib", "plx4720", "encorafenib", "gdc0879", "sb590885"},
    "MEK": {"trametinib", "selumetinib", "pd0325901", "refametinib", "binimetinib", "cobimetinib", "pd184352",
            "tak733", "azd8330"},
    "EGFR": {"erlotinib", "gefitinib", "afatinib", "dacomitinib", "osimertinib", "icotinib"},
}
BRAF_RE = re.compile(r"^p\.V600[EKDR]$")
RAS_RE = re.compile(r"^p\.(G12|G13|Q61)[A-Z]$")
EGFR_RE = re.compile(r"^p\.(L858R|L861Q|G719[A-Z]|E746_[A-Z]\d+del.*|L747_[A-Z]\d+del.*)$")
THYROID_GENES = ["BRAF", "NRAS", "HRAS", "KRAS", "TP53", "PIK3CA", "PTEN", "RET", "EIF1AX", "CTNNB1", "AKT1", "NF1",
                 "TSHR", "APC", "ATM", "CDKN2A", "TERT", "NTRK1", "GNAS", "DICER1"]


def sha256_file(p, chunk=1 << 22):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------
# names, keys
# ----------------------------------------------------------------------------------------------------------
def name_key(name):
    s = str(name).lower().strip()
    head = re.split(r"\s*\(", s)[0]
    if len(re.sub(r"[^a-z0-9]", "", head)) >= 3:
        s = head
    toks = [t for t in re.split(r"[\s,;/]+", s) if t and t not in SALT]
    k = re.sub(r"[^a-z0-9]", "", "".join(toks))
    return ALIASES.get(k, k)


def split_tokens(x, seps=(",", ";")):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return []
    s = str(x)
    for sp in seps:
        s = s.replace(sp, "\x00")
    return sorted({t.strip().upper() for t in s.split("\x00") if t.strip() and t.strip().upper() not in ("NA", "NAN", "NONE", "-")})


# ----------------------------------------------------------------------------------------------------------
# statistics
# ----------------------------------------------------------------------------------------------------------
def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def mw_greater(fg, bg):
    """One-sided Mann-Whitney (fg tends to be larger). Returns theta (= P(fg>bg)+0.5P(tie)), p (normal approx., tie-
    corrected, continuity-corrected) and the average-rank sum of fg in the pooled sample."""
    fg = np.asarray(fg, float); bg = np.asarray(bg, float)
    n1, n0 = len(fg), len(bg)
    allv = np.concatenate([fg, bg])
    r = stats.rankdata(allv)
    R1 = r[:n1].sum()
    U = R1 - n1 * (n1 + 1) / 2.0
    theta = U / (n1 * n0)
    N = n1 + n0
    _, cnt = np.unique(allv, return_counts=True)
    var = n1 * n0 / 12.0 * ((N + 1) - (cnt ** 3 - cnt).sum() / (N * (N - 1.0)))
    if var <= 0:
        return theta, 1.0, R1
    z = (U - n1 * n0 / 2.0 - 0.5) / math.sqrt(var)
    return theta, float(stats.norm.sf(z)), R1


def robust_delta(fg, bg):
    mad = np.median(np.abs(bg - np.median(bg)))
    if not mad > 0:
        return float("nan")
    return float((np.median(fg) - np.median(bg)) / (1.4826 * mad))


def perm_p(fg, bg, B, rng):
    """Permutation null over random line sets of the same size drawn from the pooled lines; statistic = rank sum."""
    allv = np.concatenate([fg, bg]); n1 = len(fg); N = len(allv)
    r = stats.rankdata(allv)
    obs = r[:n1].sum()
    idx = rng.integers(0, N, size=(B, n1))
    for _ in range(100):
        s = np.sort(idx, axis=1)
        dup = (np.diff(s, axis=1) == 0).any(axis=1)
        if not dup.any():
            break
        idx[dup] = rng.integers(0, N, size=(int(dup.sum()), n1))
    else:  # pragma: no cover
        raise RuntimeError("could not draw distinct indices")
    null = r[idx].sum(axis=1)
    return float((1 + (null >= obs - 1e-9).sum()) / (B + 1))


def exact_perm_p(fg, bg):
    """Exact one-sided permutation p for small pooled samples (used by the self-test and by small strata)."""
    allv = np.concatenate([fg, bg]); n1 = len(fg); N = len(allv)
    r = stats.rankdata(allv); obs = r[:n1].sum(); cnt = tot = 0
    for c in itertools.combinations(range(N), n1):
        tot += 1
        cnt += r[list(c)].sum() >= obs - 1e-9
    return cnt / tot


def exact_rank_sum_p(fg, bg):
    """EXACT one-sided permutation p (random line sets of the same size drawn from the pooled lines; statistic = sum of mid-ranks
    of the foreground lines). Ties are handled exactly: mid-ranks are doubled to integers and the distribution of the sum over all
    C(N, n_fg) subsets is built by dynamic programming. Equals the Mann-Whitney exact p when there are no ties."""
    allv = np.concatenate([np.asarray(fg, float), np.asarray(bg, float)]); n1 = len(fg)
    r2 = np.rint(2 * stats.rankdata(allv)).astype(np.int64)
    obs = int(r2[:n1].sum())
    smax = int(np.sort(r2)[-n1:].sum())
    dp = np.zeros((n1 + 1, smax + 1)); dp[0, 0] = 1.0
    for i, v in enumerate(r2):
        v = int(v)
        for j in range(min(n1, i + 1), 0, -1):
            dp[j, v:] += dp[j - 1, : smax + 1 - v]
    total = dp[n1].sum()
    return float(dp[n1, obs:].sum() / total)


# ----------------------------------------------------------------------------------------------------------
# screen container: entries -> (line ids, sensitivity score s; higher = more sensitive)
# ----------------------------------------------------------------------------------------------------------
class Screen:
    def __init__(self, name, family, long, drugs, ic=None):
        """long: DataFrame[entry, line, s]  (one row per entry x line after replicate collapse)
        drugs: DataFrame[entry, drug_name, drug_key, targets (list), moa (list)]
        ic: optional DataFrame[entry, line, s_ic] used only by the sign gate."""
        self.name, self.family = name, family
        self.long = long.reset_index(drop=True)
        self.drugs = drugs.set_index("entry")
        self.ic = ic
        self._cache = None

    def entries(self):
        if self._cache is None:
            self._cache = {e: (g["line"].to_numpy(), g["s"].to_numpy(float)) for e, g in self.long.groupby("entry", sort=True)}
        return self._cache


def collapse_replicates(df):
    """Rule R1: repeated rows for the same (entry, line) are averaged (mean of s)."""
    return df.groupby(["entry", "line"], as_index=False, sort=True)["s"].mean()


def sign_gate(screen, rng):
    """Data-sanity gate S0: pooled Spearman between the primary score and -log(IC50)-type score over a fixed random sample of
    (entry, line) pairs must exceed cfg. A failure aborts the screen (the sign is never silently flipped)."""
    if screen.ic is None:
        return dict(screen=screen.name, status="not_applicable", rho=None, n=0)
    m = screen.long.merge(screen.ic, on=["entry", "line"], how="inner").dropna(subset=["s", "s_ic"])
    if len(m) < 1000:
        return dict(screen=screen.name, status="insufficient", rho=None, n=len(m))
    if len(m) > CFG["sign_gate_n"]:
        m = m.iloc[rng.choice(len(m), CFG["sign_gate_n"], replace=False)]
    rho = float(stats.spearmanr(m["s"], m["s_ic"])[0])
    return dict(screen=screen.name, status="pass" if rho > CFG["sign_gate_min_rho"] else "FAIL", rho=rho, n=len(m))


def _split(lines, s, fg_ids, bg_ids):
    ok = ~np.isnan(s)
    lines, s = lines[ok], s[ok]
    mf = np.fromiter((l in fg_ids for l in lines), bool, len(lines))
    mb = np.fromiter((l in bg_ids for l in lines), bool, len(lines))
    return s[mf], s[mb]


def analyse_screen(screen, fg_ids, bg_ids, min_fg, rng=None, p_mode="all", tag=""):
    """Per entry: theta, robust delta, exact permutation p (and the Mann-Whitney normal-approximation p as a cross-check); BH over
    all tested entries. p_mode 'all' = exact p for every tested entry with theta > 0.5 (p := 1 otherwise; this cannot change a q below
    0.5); 'candidates' = exact p only where theta and delta already meet the thresholds (p := 1 otherwise; conservative; used only for
    the random-set calibration); 'none' = no exact p (screens used only for the solid-tissue sensitivity)."""
    fg_ids, bg_ids = set(fg_ids), set(bg_ids)
    rows = []
    for e, (lines, s) in screen.entries().items():
        f, b = _split(lines, s, fg_ids, bg_ids)
        if len(f) < min_fg or len(b) < CFG["min_bg"]:
            continue
        theta, p_mw, _ = mw_greater(f, b)
        delta = robust_delta(f, b)
        if p_mode == "all":
            need = theta > 0.5
        elif p_mode == "candidates":
            need = theta >= CFG["theta_min"] and delta >= CFG["delta_min"]
        else:
            need = False
        p_ex = exact_rank_sum_p(f, b) if need else 1.0
        rows.append(dict(entry=e, n_fg=len(f), n_bg=len(b), theta=theta, delta=delta, p_exact=p_ex, p_mw=p_mw,
                         med_fg=float(np.median(f)), med_bg=float(np.median(b))))
    res = pd.DataFrame(rows)
    if res.empty:
        return pd.DataFrame(columns=["screen", "entry", "n_fg", "n_bg", "theta", "delta", "p_exact", "p_mw", "med_fg", "med_bg", "q", "selective"])
    res["q"] = bh(res["p_exact"].to_numpy())
    res["selective"] = (res["q"] < CFG["q_max"]) & (res["theta"] >= CFG["theta_min"]) & (res["delta"] >= CFG["delta_min"])
    res.insert(0, "screen", screen.name)
    return res


def positive_control_gate(screen, groups, drug_key_of_entry, rng):
    """groups: dict name -> (fg_ids, bg_ids). Returns (detail DataFrame, gate dict)."""
    detail = []
    for cls, keys in PC_DRUGS.items():
        fg, bg = groups[cls]
        ents = [e for e in screen.entries() if drug_key_of_entry.get(e) in keys]
        sub = Screen(screen.name, screen.family, screen.long[screen.long["entry"].isin(ents)], screen.drugs.reset_index().loc[lambda d: d["entry"].isin(ents)])
        r = analyse_screen(sub, fg, bg, CFG["gate_min_mut"], rng, p_mode="none")
        if len(r):
            r = r.assign(pc_class=cls, drug_key=[drug_key_of_entry[e] for e in r["entry"]])
            detail.append(r)
    detail = pd.concat(detail) if detail else pd.DataFrame(columns=["pc_class", "theta", "p_mw", "entry"])
    gate = {}
    for cls, thr in (("BRAF", CFG["gate_braf_theta"]), ("MEK", CFG["gate_mek_theta"])):
        d = detail[detail["pc_class"] == cls] if len(detail) else detail
        if len(d) == 0:
            gate[cls] = dict(status="untestable", n_entries=0)
        else:
            med = float(d["theta"].median()); best = float(d["p_mw"].min())
            gate[cls] = dict(status="pass" if (med >= thr and best < CFG["gate_p"]) else "FAIL", n_entries=int(len(d)),
                             median_theta=med, best_p=best)
    gate["screen_informative"] = all(gate[c]["status"] == "pass" for c in ("BRAF", "MEK"))
    return detail, gate


# ----------------------------------------------------------------------------------------------------------
# family level calls, leads, classes
# ----------------------------------------------------------------------------------------------------------
FAMILY_PREF = {"GDSC": ["GDSC2", "GDSC1"], "PRISM": ["PRISM_secondary", "PRISM_primary"], "CTRPv2": ["CTRPv2"]}


def family_table(per_screen, screens_info, informative):
    """per_screen: dict screen -> result DataFrame (one set). screens_info: dict screen -> Screen. informative: dict screen -> bool.
    One row per (family, drug_key): the entry used is the preferred screen (informative only) with the largest n_fg, then the
    largest n_bg, then the smallest entry id (outcome-independent)."""
    rows = []
    for fam, prefs in FAMILY_PREF.items():
        best = {}
        for rank, sc in enumerate(prefs):
            if sc not in per_screen or not informative.get(sc, False):
                continue
            res = per_screen[sc]
            if res is None or len(res) == 0:
                continue
            d = screens_info[sc].drugs
            for r in res.itertuples(index=False):
                k = d.at[r.entry, "drug_key"]
                cand = (rank, -r.n_fg, -r.n_bg, r.entry)
                if k not in best or cand < best[k][0]:
                    best[k] = (cand, sc, r)
        for k, (cand, sc, r) in best.items():
            # a drug uses its best-ranked screen only: lower rank (preferred screen) wins before n_fg
            rows.append(dict(family=fam, drug_key=k, screen=sc, entry=r.entry, drug_name=screens_info[sc].drugs.at[r.entry, "drug_name"],
                             n_fg=r.n_fg, n_bg=r.n_bg, theta=r.theta, delta=r.delta, q=r.q, p_exact=r.p_exact, selective=bool(r.selective)))
    return pd.DataFrame(rows)


def call_leads(fam):
    """Replication rule: lead = selective in >= 2 independent families. Tags for the others."""
    if fam.empty:
        return pd.DataFrame(columns=["drug_key", "n_families_tested", "n_families_selective", "status"])
    g = fam.groupby("drug_key")
    out = pd.DataFrame({"n_families_tested": g["family"].nunique(),
                        "n_families_selective": g["selective"].sum().astype(int),
                        "families_selective": g.apply(lambda d: ",".join(sorted(d.loc[d["selective"], "family"])), include_groups=False),
                        "drug_name": g["drug_name"].first()}).reset_index()
    def tag(r):
        if r.n_families_selective >= CFG["family_min_screens_for_lead"]:
            return "LEAD_replicated"
        if r.n_families_selective == 1 and r.n_families_tested == 1:
            return "single_screen_unreplicable"
        if r.n_families_selective == 1:
            return "selective_in_one_not_replicated"
        return "not_selective"
    out["status"] = out.apply(tag, axis=1)
    return out.sort_values(["n_families_selective", "drug_key"], ascending=[False, True]).reset_index(drop=True)


def class_enrichment(fam_one, drugs_by_screen, axis):
    """Fixed test: per class (annotation token carried by >= class_min_drugs tested drugs of one family), one-sided Mann-Whitney
    on the drugs' theta (class drugs vs all other tested drugs of the family), BH over classes within the family. axis: 'targets' or 'moa'."""
    rows = []
    for fam, d in fam_one.groupby("family"):
        toks = {}
        for r in d.itertuples(index=False):
            for t in drugs_by_screen[r.screen].at[r.entry, axis]:
                toks.setdefault(t, set()).add(r.drug_key)
        th = d.set_index("drug_key")["theta"]
        for t, ks in toks.items():
            if len(ks) < CFG["class_min_drugs"]:
                continue
            a = th.loc[sorted(ks)].to_numpy(); b = th.drop(index=sorted(ks)).to_numpy()
            if len(b) < CFG["class_min_drugs"]:
                continue
            _, p, _ = mw_greater(a, b)
            rows.append(dict(family=fam, axis=axis, token=t, n_drugs=len(ks), mean_theta=float(a.mean()), theta_rest=float(b.mean()), p=p))
    res = pd.DataFrame(rows)
    if len(res):
        res["q"] = res.groupby("family")["p"].transform(lambda x: pd.Series(bh(x.to_numpy()), index=x.index))
        res["enriched"] = res["q"] < CFG["class_q_max"]
    return res


# ----------------------------------------------------------------------------------------------------------
# data loading (real data)
# ----------------------------------------------------------------------------------------------------------
def load_models():
    p = os.path.join(REPO, "data", "depmap_26q3", "Model.csv")
    m = pd.read_csv(p, usecols=["ModelID", "CellLineName", "RRID", "OncotreeLineage", "OncotreeSubtype", "SangerModelID", "COSMICID"])
    return m, sha256_file(p)


def thyroid_sets(models):
    t = models[models["OncotreeLineage"] == "Thyroid"]
    return set(t["ModelID"]), set(t.loc[t["OncotreeSubtype"] == "Anaplastic Thyroid Cancer", "ModelID"])


def load_driver_flags(mut_csv, models):
    """Per-model genotype flags from Sanger Cell Model Passports somatic mutations. profiled = models present in the file."""
    use = ["gene_symbol", "model_id", "protein_mutation", "cancer_driver", "effect"]
    keep_genes = {"BRAF", "NRAS", "HRAS", "KRAS", "EGFR"} | set(THYROID_GENES)
    profiled, rows = set(), []
    for ch in pd.read_csv(mut_csv, usecols=use, chunksize=1_000_000, low_memory=False):
        profiled.update(ch["model_id"].unique())
        rows.append(ch[ch["gene_symbol"].isin(keep_genes)])
    mut = pd.concat(rows)
    sid2ach = dict(zip(models["SangerModelID"], models["ModelID"]))
    mut["line"] = mut["model_id"].map(sid2ach)
    prof = {sid2ach[s] for s in profiled if s in sid2ach}
    fl = {"BRAF_V600": set(), "RAS_hot": set(), "EGFR_act": set()}
    for r in mut.dropna(subset=["line"]).itertuples(index=False):
        pm = str(r.protein_mutation)
        if r.gene_symbol == "BRAF" and BRAF_RE.match(pm): fl["BRAF_V600"].add(r.line)
        elif r.gene_symbol in ("NRAS", "HRAS", "KRAS") and RAS_RE.match(pm): fl["RAS_hot"].add(r.line)
        elif r.gene_symbol == "EGFR" and EGFR_RE.match(pm): fl["EGFR_act"].add(r.line)
    return fl, prof, mut


def load_gdsc(csv, dataset, models, ik_by_drugid):
    df = pd.read_csv(csv, usecols=["SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "MAX_CONC", "LN_IC50", "AUC"])
    mode = df.groupby("DRUG_ID")["MAX_CONC"].agg(lambda x: x.round(6).mode().iloc[0])   # rule R2: modal dose range per drug
    df = df[df["MAX_CONC"].round(6) == df["DRUG_ID"].map(mode)]
    sid2ach = dict(zip(models["SangerModelID"], models["ModelID"]))
    df["line"] = df["SANGER_MODEL_ID"].map(sid2ach).fillna("SIDM:" + df["SANGER_MODEL_ID"].astype(str))
    df["entry"] = dataset + ":" + df["DRUG_ID"].astype(str)
    long = collapse_replicates(df.assign(s=-df["AUC"])[["entry", "line", "s"]].dropna())
    ic = df.assign(s_ic=-df["LN_IC50"])[["entry", "line", "s_ic"]].dropna()
    ic = ic.groupby(["entry", "line"], as_index=False)["s_ic"].mean()
    d = df.drop_duplicates("DRUG_ID")
    drugs = pd.DataFrame({"entry": dataset + ":" + d["DRUG_ID"].astype(str), "drug_name": d["DRUG_NAME"].values,
                          "name_key": [name_key(x) for x in d["DRUG_NAME"]],
                          "ik14": [ik_by_drugid.get(int(i)) for i in d["DRUG_ID"]],
                          "targets": [split_tokens(x) for x in d["PUTATIVE_TARGET"]],
                          "moa": [split_tokens(x, seps=(";",)) for x in d["PATHWAY_NAME"]]})
    return Screen(dataset, "GDSC", long, drugs, ic)


def load_prism_secondary(csv):
    use = ["broad_id", "depmap_id", "screen_id", "auc", "ic50", "name", "moa", "target"]
    df = pd.read_csv(csv, usecols=use, low_memory=False)
    df["entry"] = df["broad_id"].astype(str) + "|" + df["screen_id"].astype(str)
    df["line"] = df["depmap_id"]
    long = collapse_replicates(df.assign(s=-df["auc"])[["entry", "line", "s"]].dropna())
    ok = df["ic50"].notna() & (df["ic50"] > 0)
    ic = df[ok].assign(s_ic=-np.log(df.loc[ok, "ic50"]))[["entry", "line", "s_ic"]].groupby(["entry", "line"], as_index=False)["s_ic"].mean()
    d = df.drop_duplicates("entry")
    drugs = pd.DataFrame({"entry": d["entry"].values, "drug_name": d["name"].values, "name_key": [name_key(x) for x in d["name"]],
                          "ik14": None, "targets": [split_tokens(x) for x in d["target"]], "moa": [split_tokens(x) for x in d["moa"]]})
    return Screen("PRISM_secondary", "PRISM", long, drugs, ic)


def load_prism_primary(lfc_csv, tinfo_csv):
    m = pd.read_csv(lfc_csv, index_col=0, low_memory=False)
    long = m.stack(future_stack=True).reset_index() if False else m.rename_axis("line").reset_index().melt(id_vars="line", var_name="entry", value_name="lfc")
    long = long.dropna(subset=["lfc"]).assign(s=lambda x: -x["lfc"])[["entry", "line", "s"]]
    long = collapse_replicates(long)
    t = pd.read_csv(tinfo_csv).drop_duplicates("column_name")
    t = t[t["column_name"].isin(m.columns)]
    drugs = pd.DataFrame({"entry": t["column_name"].values, "drug_name": t["name"].values, "name_key": [name_key(x) for x in t["name"]],
                          "ik14": None, "targets": [split_tokens(x) for x in t["target"]], "moa": [split_tokens(x) for x in t["moa"]]})
    return Screen("PRISM_primary", "PRISM", long, drugs, None)


def load_ctrp(rds, models):
    import rdata
    warnings.filterwarnings("ignore")
    o = rdata.read_rds(rds)
    cell = o.cell; info = o.sensitivity["info"].reset_index(drop=True); prof = o.sensitivity["profiles"].reset_index(drop=True)
    rrid2ach = dict(zip(models["RRID"], models["ModelID"]))
    cell2ach = {str(c): rrid2ach.get(str(a)) for c, a in zip(cell["cellid"], cell["Cellosaurus.Accession.id"])}
    df = pd.DataFrame({"drugid": info["drugid"].astype(str), "cellid": info["cellid"].astype(str),
                       "rm": info["rm.by.conc.range"].astype(bool), "aac": pd.to_numeric(prof["aac_recomputed"], errors="coerce"),
                       "ic50": pd.to_numeric(prof["ic50_recomputed"], errors="coerce")})
    df = df[~df["rm"]]                                              # rule R3: drop curves flagged as outside the concentration range
    df["entry"] = "CTRP:" + df["drugid"]
    df["line"] = df["cellid"].map(cell2ach).fillna("CTRPCELL:" + df["cellid"])
    long = collapse_replicates(df.assign(s=df["aac"])[["entry", "line", "s"]].dropna())   # aac = area ABOVE the curve: higher = more sensitive
    ok = df["ic50"].notna() & (df["ic50"] > 0)
    ic = df[ok].assign(s_ic=-np.log(df.loc[ok, "ic50"]))[["entry", "line", "s_ic"]].groupby(["entry", "line"], as_index=False)["s_ic"].mean()
    dr = o.drug.copy()
    dr["drugid"] = dr["drugid"].astype(str)
    dr = dr.drop_duplicates("drugid")
    drugs = pd.DataFrame({"entry": "CTRP:" + dr["drugid"], "drug_name": dr["cpd_name"].values, "name_key": [name_key(x) for x in dr["cpd_name"]],
                          "ik14": [str(x)[:14] if isinstance(x, str) and len(str(x)) >= 14 else None for x in dr["inchikey"]],
                          "targets": [split_tokens(x) for x in dr["gene_symbol_of_protein_target"]],
                          "moa": [split_tokens(x) for x in dr["target_or_activity_of_compound"]]})
    return Screen("CTRPv2", "CTRPv2", long, drugs, ic)


def attach_keys(screens):
    """drug_key = 'IK:<first 14 chars of InChIKey>' when known for the drug (GDSC, CTRPv2, or propagated by name key), else 'NM:<name key>'."""
    ik_by_name = {}
    for s in screens.values():
        d = s.drugs.reset_index()
        for nk, ik in zip(d["name_key"], d["ik14"]):
            if isinstance(ik, str) and len(ik) == 14:
                ik_by_name.setdefault(nk, ik)
    for s in screens.values():
        d = s.drugs
        keys = []
        for nk, ik in zip(d["name_key"], d["ik14"]):
            ik = ik if isinstance(ik, str) and len(ik) == 14 else ik_by_name.get(nk)
            keys.append("IK:" + ik if ik else "NM:" + nk)
        d["drug_key"] = keys
        d["pc_key"] = d["name_key"]          # positive controls are matched on the normalised name key
        s.drugs = d


def lineage_map(models):
    return dict(zip(models["ModelID"], models["OncotreeLineage"]))


# ----------------------------------------------------------------------------------------------------------
# coverage (membership only)
# ----------------------------------------------------------------------------------------------------------
def cmd_coverage(a):
    os.makedirs(os.path.join(OUT, "coverage"), exist_ok=True)
    models, msha = load_models()
    thy, atc = thyroid_sets(models)
    mm = models.set_index("ModelID")
    gd_ik = {}
    sc = pd.read_csv(os.path.join(REPO, "data", "gdsc", "screened_compounds_rel_8.5_inchi.csv"))
    for i, k in zip(sc["DRUG_ID"], sc["INCHI_KEY"]):
        if isinstance(k, str) and len(k) >= 14: gd_ik[int(i)] = k[:14]
    screens = {}
    screens["GDSC1"] = load_gdsc(os.path.join(DATA, "gdsc1_rel8.5_cmp_passports", "GDSC1_fitted_dose_response_27Oct23.csv"), "GDSC1", models, gd_ik)
    screens["GDSC2"] = load_gdsc(os.path.join(REPO, "data", "gdsc", "GDSC2_fitted_dose_response_27Oct23.csv"), "GDSC2", models, gd_ik)
    pdir = os.path.join(DATA, "prism_20q2_primary"); sdir = os.path.join(DATA, "prism_20q2_secondary")
    screens["PRISM_primary"] = load_prism_primary(os.path.join(pdir, "prism-repurposing-20q2-primary-screen-replicate-collapsed-logfold-change.csv"),
                                                  os.path.join(pdir, "prism-repurposing-20q2-primary-screen-replicate-collapsed-treatment-info.csv"))
    screens["PRISM_secondary"] = load_prism_secondary(os.path.join(sdir, "prism-repurposing-20q2-secondary-screen-dose-response-curve-parameters.csv"))
    screens["CTRPv2"] = load_ctrp(os.path.join(DATA, "ctrpv2_orcestra_zenodo3747829", "CTRPv2.rds"), models)
    attach_keys(screens)
    lin = lineage_map(models)
    summ, lines_rows = [], []
    for name, s in screens.items():
        L = s.long
        all_lines = set(L["line"])
        mapped = {l for l in all_lines if l in lin}
        t_lines = sorted(all_lines & thy)
        summ.append(dict(screen=name, family=s.family, n_entries=int(L["entry"].nunique()), n_distinct_drug_keys=int(s.drugs["drug_key"].nunique()),
                         n_lines=len(all_lines), n_lines_mapped_to_depmap=len(mapped), n_thyroid_lines=len(t_lines),
                         n_atc_lines=len(set(t_lines) & atc), n_heme_lines=sum(lin.get(l) in HEME for l in all_lines),
                         n_nonthyroid_lines=len(all_lines - thy), n_cells_nonmissing=int(len(L))))
        cnt = L[L["line"].isin(thy)].groupby("line")["entry"].nunique()
        for l in t_lines:
            lines_rows.append(dict(screen=name, depmap_id=l, cell_line=mm.at[l, "CellLineName"], sanger_id=mm.at[l, "SangerModelID"],
                                   cosmic_id=mm.at[l, "COSMICID"], depmap_subtype=mm.at[l, "OncotreeSubtype"], is_atc=l in atc,
                                   n_entries_with_value=int(cnt.get(l, 0))))
    pd.DataFrame(summ).to_csv(os.path.join(OUT, "coverage", "EXPLORATORY_screen_coverage_summary.csv"), index=False)
    lt = pd.DataFrame(lines_rows)
    # thyroid lines in the DepMap model table but absent from a screen
    allthy = models[models["OncotreeLineage"] == "Thyroid"][["ModelID", "CellLineName", "SangerModelID", "COSMICID", "OncotreeSubtype"]]
    wide = allthy.copy()
    for name in screens:
        sub = lt[lt["screen"] == name].set_index("depmap_id")["n_entries_with_value"]
        wide[name] = wide["ModelID"].map(sub).fillna(0).astype(int)
    wide.to_csv(os.path.join(OUT, "coverage", "EXPLORATORY_thyroid_lines_by_screen_n_entries.csv"), index=False)
    lt.to_csv(os.path.join(OUT, "coverage", "EXPLORATORY_thyroid_lines_long.csv"), index=False)
    # genotype flags for thyroid lines (membership/driver status; no drug response)
    mut_csv = os.path.join(DATA, "passports_mutations_20250318", "mutations_all_20250318.csv")
    fl, prof, mut = load_driver_flags(mut_csv, models)
    tg = mut[mut["line"].isin(thy) & mut["gene_symbol"].isin(THYROID_GENES)]
    tg = tg[(tg["protein_mutation"].astype(str) != "-") & tg["effect"].astype(str).str.contains("missense|stop|frameshift|splice|inframe|start|nonsense|ess", case=False, regex=True)]
    tg = tg.assign(cell_line=tg["line"].map(mm["CellLineName"]))[["cell_line", "line", "gene_symbol", "protein_mutation", "effect", "cancer_driver"]].drop_duplicates().sort_values(["cell_line", "gene_symbol"])
    tg.to_csv(os.path.join(OUT, "coverage", "EXPLORATORY_thyroid_line_coding_variants_passports.csv"), index=False)
    gt = allthy.assign(profiled_in_passports=allthy["ModelID"].isin(prof), BRAF_V600=allthy["ModelID"].isin(fl["BRAF_V600"]),
                       RAS_hot=allthy["ModelID"].isin(fl["RAS_hot"]))
    gt.to_csv(os.path.join(OUT, "coverage", "EXPLORATORY_thyroid_line_genotype_flags.csv"), index=False)
    pan = dict(n_profiled=len(prof), n_BRAF_V600=len(fl["BRAF_V600"]), n_RAS_hot=len(fl["RAS_hot"]), n_EGFR_act=len(fl["EGFR_act"]))
    # pan-cancer positive-control group sizes per screen (counts only)
    pcsz = []
    for name, s in screens.items():
        ls = set(s.long["line"])
        pcsz.append(dict(screen=name, braf_v600_lines=len(ls & fl["BRAF_V600"]), ras_hot_lines=len(ls & fl["RAS_hot"]),
                         egfr_act_lines=len(ls & fl["EGFR_act"]), profiled_lines=len(ls & prof),
                         pc_entries_braf=sum(k in PC_DRUGS["BRAF"] for k in s.drugs["pc_key"]),
                         pc_entries_mek=sum(k in PC_DRUGS["MEK"] for k in s.drugs["pc_key"]),
                         pc_entries_egfr=sum(k in PC_DRUGS["EGFR"] for k in s.drugs["pc_key"])))
    pd.DataFrame(pcsz).to_csv(os.path.join(OUT, "coverage", "EXPLORATORY_positive_control_group_sizes.csv"), index=False)
    # cross-screen drug overlap (membership)
    keys = {n: set(s.drugs["drug_key"]) for n, s in screens.items()}
    fams = {f: set().union(*[keys[n] for n in screens if screens[n].family == f]) for f in FAMILY_PREF}
    ov = dict(GDSC_n=len(fams["GDSC"]), PRISM_n=len(fams["PRISM"]), CTRPv2_n=len(fams["CTRPv2"]),
              GDSC_PRISM=len(fams["GDSC"] & fams["PRISM"]), GDSC_CTRP=len(fams["GDSC"] & fams["CTRPv2"]),
              PRISM_CTRP=len(fams["PRISM"] & fams["CTRPv2"]), all3=len(fams["GDSC"] & fams["PRISM"] & fams["CTRPv2"]),
              in_ge2=len({k for f in fams for k in fams[f] if sum(k in fams[g] for g in fams) >= 2}))
    json.dump(dict(passports_genotype_counts=pan, drug_key_overlap=ov, depmap_model_csv_sha256=msha,
                   n_thyroid_in_depmap_model_csv=len(thy), n_atc_in_depmap_model_csv=len(atc)),
              open(os.path.join(OUT, "coverage", "EXPLORATORY_coverage_extra.json"), "w"), indent=1)
    print("coverage written to", os.path.join(OUT, "coverage"))


# ----------------------------------------------------------------------------------------------------------
# full analysis
# ----------------------------------------------------------------------------------------------------------
def check_frozen():
    if not (os.path.exists(PREREG) and os.path.exists(PREREG_SHA)):
        sys.exit("REFUSED: pre-registration or its .sha256 file is missing (the reviewer must freeze it first).")
    want = open(PREREG_SHA).read().split()[0]
    if sha256_file(PREREG) != want:
        sys.exit("REFUSED: pre-registration sha256 does not match the frozen hash.")


def cmd_analyse(a):
    check_frozen()
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(CFG["seed"])
    models, msha = load_models(); thy, atc = thyroid_sets(models); lin = lineage_map(models)
    sc = pd.read_csv(os.path.join(REPO, "data", "gdsc", "screened_compounds_rel_8.5_inchi.csv"))
    gd_ik = {int(i): k[:14] for i, k in zip(sc["DRUG_ID"], sc["INCHI_KEY"]) if isinstance(k, str) and len(k) >= 14}
    pdir = os.path.join(DATA, "prism_20q2_primary"); sdir = os.path.join(DATA, "prism_20q2_secondary")
    screens = {
        "GDSC1": load_gdsc(os.path.join(DATA, "gdsc1_rel8.5_cmp_passports", "GDSC1_fitted_dose_response_27Oct23.csv"), "GDSC1", models, gd_ik),
        "GDSC2": load_gdsc(os.path.join(REPO, "data", "gdsc", "GDSC2_fitted_dose_response_27Oct23.csv"), "GDSC2", models, gd_ik),
        "PRISM_primary": load_prism_primary(os.path.join(pdir, "prism-repurposing-20q2-primary-screen-replicate-collapsed-logfold-change.csv"),
                                            os.path.join(pdir, "prism-repurposing-20q2-primary-screen-replicate-collapsed-treatment-info.csv")),
        "PRISM_secondary": load_prism_secondary(os.path.join(sdir, "prism-repurposing-20q2-secondary-screen-dose-response-curve-parameters.csv")),
        "CTRPv2": load_ctrp(os.path.join(DATA, "ctrpv2_orcestra_zenodo3747829", "CTRPv2.rds"), models),
    }
    attach_keys(screens)
    fl, prof, mut = load_driver_flags(os.path.join(DATA, "passports_mutations_20250318", "mutations_all_20250318.csv"), models)
    run_pipeline(screens, models, thy, atc, lin, fl, prof, rng, OUT, input_hashes=None)


def run_pipeline(screens, models, thy, atc, lin, fl, prof, rng, out, input_hashes):
    os.makedirs(out, exist_ok=True)
    summary = dict(config=CFG, input_sha256=input_hashes)
    # S0 sign gates
    sg = {n: sign_gate(s, rng) for n, s in screens.items()}
    summary["sign_gate"] = sg
    usable = {n: sg[n]["status"] in ("pass", "not_applicable") for n in screens}
    # positive controls (pan-cancer genotype contrasts; gate)
    pcd, gates = [], {}
    for n, s in screens.items():
        ls = set(s.long["line"]) & prof
        braf = fl["BRAF_V600"] & ls
        mapk = (fl["BRAF_V600"] | fl["RAS_hot"]) & ls
        egfr = fl["EGFR_act"] & ls
        groups = {"BRAF": (braf, ls - braf), "MEK": (mapk, ls - mapk), "EGFR": (egfr, ls - egfr)}
        d, g = positive_control_gate(s, groups, s.drugs["pc_key"].to_dict(), rng)
        gates[n] = g
        if len(d):
            pcd.append(d.assign(screen=n))
    pcdf = pd.concat(pcd) if pcd else pd.DataFrame()
    pcdf.to_csv(os.path.join(out, "EXPLORATORY_positive_controls_pancancer.csv"), index=False)
    summary["positive_control_gate"] = gates
    informative = {n: bool(usable[n] and gates[n]["screen_informative"]) for n in screens}
    summary["informative_screens"] = informative
    fam_informative = {f for f, prefs in FAMILY_PREF.items() if any(informative.get(p, False) for p in prefs)}
    summary["informative_families"] = sorted(fam_informative)
    summary["analysis_declared_uninformative"] = len(fam_informative) < 2
    # thyroid-specific positive control (descriptive)
    desc = []
    for n, s in screens.items():
        tl = set(s.long["line"]) & thy
        f = fl["BRAF_V600"] & tl; o = tl - f
        for cls in ("BRAF", "MEK"):
            for e in [e for e in s.entries() if s.drugs.at[e, "pc_key"] in PC_DRUGS[cls]]:
                lines, v = s.entries()[e]
                mf = np.isin(lines, list(f)); mo = np.isin(lines, list(o))
                if mf.sum() >= 2 and mo.sum() >= 2:
                    th, _, _ = mw_greater(v[mf], v[mo])
                    desc.append(dict(screen=n, pc_class=cls, entry=e, drug=s.drugs.at[e, "drug_name"], n_braf_v600_thyroid=int(mf.sum()),
                                     n_other_thyroid=int(mo.sum()), theta=th, p_exact=exact_rank_sum_p(v[mf], v[mo])))
    pd.DataFrame(desc).to_csv(os.path.join(out, "EXPLORATORY_positive_controls_thyroid_descriptive.csv"), index=False)
    # main analyses
    results = {}
    for setname in ("ATC", "THY"):
        per = {}
        for n, s in screens.items():
            if not usable[n]:
                continue
            all_lines = set(s.long["line"])
            fg = (atc if setname == "ATC" else thy) & all_lines
            bg = all_lines - thy
            min_fg = CFG["min_fg_atc"] if setname == "ATC" else max(CFG["min_fg_thy_abs"], math.ceil(CFG["min_fg_thy_frac"] * len(thy & all_lines)))
            r = analyse_screen(s, fg, bg, min_fg, rng, p_mode="all")
            bg_solid = {l for l in bg if l in lin and lin[l] not in HEME}
            rs = analyse_screen(s, fg, bg_solid, min_fg, rng, p_mode="none")
            r = r.merge(rs[["entry", "theta", "delta", "q"]].rename(columns=lambda c: c if c == "entry" else c + "_solid"), on="entry", how="left")
            r["solid_ok"] = (r["theta_solid"] >= CFG["theta_min"] - 0.10) & (r["delta_solid"] >= CFG["delta_min"] / 2)  # rule R6
            r["selective_primary_bg"] = r["selective"]
            r["selective"] = r["selective"] & r["solid_ok"].fillna(False)
            r["drug_name"] = r["entry"].map(s.drugs["drug_name"]); r["drug_key"] = r["entry"].map(s.drugs["drug_key"])
            r.to_csv(os.path.join(out, f"EXPLORATORY_per_entry_{setname}_{n}.csv"), index=False)
            per[n] = r
        fam = family_table(per, screens, informative)
        fam.to_csv(os.path.join(out, f"EXPLORATORY_family_calls_{setname}.csv"), index=False)
        if len(fam):
            fam[fam["drug_name"].map(name_key).isin(WATCH)].sort_values(["drug_name", "family"]).to_csv(
                os.path.join(out, f"EXPLORATORY_watchlist_drugs_{setname}.csv"), index=False)
        leads = call_leads(fam) if not summary["analysis_declared_uninformative"] else call_leads(fam.assign(selective=False))
        leads.to_csv(os.path.join(out, f"EXPLORATORY_leads_{setname}.csv"), index=False)
        dbs = {n: s.drugs for n, s in screens.items()}
        ce = pd.concat([class_enrichment(fam, dbs, ax) for ax in ("targets", "moa")]) if len(fam) else pd.DataFrame()
        ce.to_csv(os.path.join(out, f"EXPLORATORY_class_enrichment_{setname}.csv"), index=False)
        results[setname] = dict(n_leads=int((leads["status"] == "LEAD_replicated").sum()) if len(leads) else 0,
                                n_single_screen=int((leads["status"] == "single_screen_unreplicable").sum()) if len(leads) else 0,
                                n_selective_one_not_replicated=int((leads["status"] == "selective_in_one_not_replicated").sum()) if len(leads) else 0,
                                n_tests={n: int(len(r)) for n, r in per.items()}, n_selective={n: int(r["selective"].sum()) for n, r in per.items()})
    summary["results"] = results
    rows = []
    for n, sc_ in screens.items():
        for e, r in sc_.drugs.iterrows():
            for t in r["targets"]:
                rows.append(dict(drug_key=r["drug_key"], screen=n, drug_name=r["drug_name"], target=t))
    pd.DataFrame(rows).drop_duplicates().to_csv(os.path.join(out, "EXPLORATORY_drug_target_table.csv"), index=False)
    # strata, descriptive only (no leads): BRAF-V600 and RAS-hotspot thyroid lines vs non-thyroid lines, and BRAF vs RAS within thyroid
    strata, within = [], []
    for n, s in screens.items():
        if not usable[n]: continue
        all_lines = set(s.long["line"]); bg = all_lines - thy
        gB = fl["BRAF_V600"] & thy & all_lines & prof; gR = (fl["RAS_hot"] & thy & all_lines & prof) - gB
        for lab, g in (("BRAF_V600", gB), ("RAS_hot", gR)):
            if len(g) < CFG["strata_min_fg"]: continue
            r = analyse_screen(s, g, bg, CFG["strata_min_fg"], rng, p_mode="all")
            strata.append(r.assign(stratum=lab, n_stratum_lines=len(g), drug_name=r["entry"].map(s.drugs["drug_name"])))
        if len(gB) >= CFG["strata_min_fg"] and len(gR) >= CFG["strata_min_fg"]:
            for e, (lines, v) in s.entries().items():
                f, b = _split(lines, v, gB, gR)
                if len(f) >= CFG["strata_min_fg"] and len(b) >= CFG["strata_min_fg"]:
                    th, _, _ = mw_greater(f, b); th2, _, _ = mw_greater(b, f)
                    within.append(dict(screen=n, entry=e, drug_name=s.drugs.at[e, "drug_name"], n_braf=len(f), n_ras=len(b), theta_braf_more_sensitive=th,
                                       p_exact_braf_more=exact_rank_sum_p(f, b), p_exact_ras_more=exact_rank_sum_p(b, f)))
    if strata:
        pd.concat(strata).to_csv(os.path.join(out, "EXPLORATORY_strata_vs_nonthyroid_descriptive.csv"), index=False)
    if within:
        pd.DataFrame(within).to_csv(os.path.join(out, "EXPLORATORY_strata_braf_vs_ras_within_thyroid_descriptive.csv"), index=False)
    # calibration: random equal-size non-thyroid line sets must give ~no selective calls
    calib = []
    for n, s in screens.items():
        if not usable[n]: continue
        bgl = np.array(sorted(set(s.long["line"]) - thy))
        for k in range(CFG["calib_K"]):
            fg = set(rng.choice(bgl, CFG["calib_n_fg"], replace=False)); bg = set(bgl) - fg
            r = analyse_screen(s, fg, bg, CFG["calib_n_fg"], rng, p_mode="candidates")
            calib.append(dict(screen=n, rep=k, n_tests=len(r), n_stage1=int(r["selective"].sum()) if len(r) else 0))
    pd.DataFrame(calib).to_csv(os.path.join(out, "EXPLORATORY_calibration_random_sets.csv"), index=False)
    json.dump(summary, open(os.path.join(out, "EXPLORATORY_summary.json"), "w"), indent=1, default=str)
    return summary


# ----------------------------------------------------------------------------------------------------------
# join to the CRISPR-dependency track
# ----------------------------------------------------------------------------------------------------------
def cmd_join(a):
    leads = pd.read_csv(a.leads); fam = pd.read_csv(a.family_calls)
    dep = pd.read_csv(a.dep_list)
    if a.keep_col:
        dep = dep[dep[a.keep_col].astype(str).str.lower().isin(["true", "1", "yes"])]
    D = {re.sub(r"\s*\(.*\)$", "", str(g)).upper() for g in dep[a.gene_col].dropna()}
    out = join_rule(leads, fam, a.target_table, D)
    out.to_csv(a.out, index=False)
    # dependency-first table: every gene of D with the drugs that target it in the screens and what the screens said about them
    tt = pd.read_csv(a.target_table)
    dg = tt[tt["target"].str.upper().isin(D)].merge(leads[["drug_key", "n_families_tested", "n_families_selective", "status"]], on="drug_key", how="left")
    if fam is not None and len(fam):
        dg = dg.merge(fam.groupby("drug_key").agg(best_theta=("theta", "max"), min_q=("q", "min")).reset_index(), on="drug_key", how="left")
    dg.sort_values(["target", "drug_key"]).to_csv(a.out.replace(".csv", "_dependency_first.csv"), index=False)
    print("genes in D:", len(D), "| D genes with >=1 tested targeting drug:", dg["target"].nunique(), "| rows:", len(out))
    if "fisher_p_one_sided" in out:
        print("Fisher one-sided p (lead vs non-lead concordance):", out["fisher_p_one_sided"].iloc[0])


def join_rule(leads, fam, target_table, D):
    """Rule J: a drug is concordant if >= 1 of its annotated target gene symbols (union over the screens, upper-case, '(Entrez)'
    suffix stripped) is in D. Background = all drugs tested in >= 2 families that carry >= 1 annotated target token.
    One-sided Fisher exact test of concordance among LEAD_replicated vs the other background drugs; reported, not decisive."""
    tt = pd.read_csv(target_table) if isinstance(target_table, str) else target_table
    tg = tt.groupby("drug_key")["target"].apply(lambda x: {str(v).upper() for v in x}).to_dict()
    bgk = leads[(leads["n_families_tested"] >= 2)]["drug_key"]
    bgk = [k for k in bgk if tg.get(k)]
    rows = []
    for k in bgk:
        st = leads.set_index("drug_key").at[k, "status"]
        rows.append(dict(drug_key=k, status=st, concordant=bool(tg[k] & D), targets_in_D=",".join(sorted(tg[k] & D))))
    df = pd.DataFrame(rows)
    if df.empty: return df
    lead = df["status"] == "LEAD_replicated"
    tab = [[int((lead & df["concordant"]).sum()), int((lead & ~df["concordant"]).sum())],
           [int((~lead & df["concordant"]).sum()), int((~lead & ~df["concordant"]).sum())]]
    p = stats.fisher_exact(tab, alternative="greater")[1] if lead.any() else float("nan")
    df.attrs["fisher_table"] = tab; df.attrs["fisher_p"] = p
    return df.assign(fisher_p_one_sided=p)


# ----------------------------------------------------------------------------------------------------------
# power simulation (synthetic only)
# ----------------------------------------------------------------------------------------------------------
def power_sim(n_bg=800, n_fgs=(4, 7, 15), thetas=(0.80, 0.90, 0.95), n_tests=(300, 1500), n_true=(10, 30), resp_frac=(1.0, 0.6), reps=300, seed=1):
    rng = np.random.default_rng(seed); rows = []
    for nf in n_fgs:
        for th in thetas:
            d = math.sqrt(2) * stats.norm.ppf(th)
            for rf in resp_frac:
                stat = []
                for _ in range(reps):
                    resp = rng.random(nf) < rf
                    fg = rng.normal(0, 1, nf) + d * resp
                    bg = rng.normal(0, 1, n_bg)
                    t, _, _ = mw_greater(fg, bg)
                    dl = robust_delta(fg, bg)
                    p = exact_rank_sum_p(fg, bg) if (t >= CFG["theta_min"] and dl >= CFG["delta_min"]) else 1.0
                    stat.append((t, p, dl))
                stat = np.array(stat)
                for nt in n_tests:
                    for k in n_true:
                        pthr = CFG["q_max"] * k / nt           # approximate BH threshold when k of nt tests are true
                        pw = float(np.mean((stat[:, 1] < pthr) & (stat[:, 0] >= CFG["theta_min"]) & (stat[:, 2] >= CFG["delta_min"])))
                        rows.append(dict(n_fg=nf, true_theta=th, frac_fg_lines_responding=rf, n_tests=nt, n_true_effects=k, approx_bh_p_threshold=pthr,
                                         power_all_criteria=pw, mean_observed_theta=float(stat[:, 0].mean())))
    return pd.DataFrame(rows)


def cmd_power(a):
    os.makedirs(os.path.join(OUT, "power"), exist_ok=True)
    df = power_sim()
    p = os.path.join(OUT, "power", "EXPLORATORY_power_simulation_synthetic.csv")
    df.to_csv(p, index=False); print("written", p)
    print(df.pivot_table(index=["n_fg", "true_theta", "frac_fg_lines_responding"], columns=["n_tests", "n_true_effects"], values="power_all_criteria").round(2).to_string())


# ----------------------------------------------------------------------------------------------------------
# self-test (synthetic)
# ----------------------------------------------------------------------------------------------------------
def synth_screen(name, family, rng, lines, thy_ids, atc_ids, braf, mapk, n_null=250, n_sel=8, n_braf=3, n_mek=3, ic=True, flip=False, add_dup=False):
    ents, drugs, ic_rows = [], [], []
    def add(entry, dname, key, tgt, eff_fn):
        v = rng.normal(0, 1, len(lines)) + eff_fn
        for l, x in zip(lines, v): ents.append((entry, l, x))
        drugs.append(dict(entry=entry, drug_name=dname, name_key=key, ik14=None, targets=tgt, moa=[]))
    thy_mask = np.array([l in thy_ids for l in lines]); atc_mask = np.array([l in atc_ids for l in lines])
    for i in range(n_null):
        add(f"{name}:N{i}", f"null{i}", f"null{i}", ["GENE%d" % (i % 20)], 0.0)
    for i in range(n_sel):
        add(f"{name}:S{i}", f"sel{i}", f"sel{i}", ["SELT"], 2.5 * atc_mask + 1.0 * thy_mask)
    add(f"{name}:Dab", "Dabrafenib", "dabrafenib", ["BRAF"], 2.5 * np.array([l in braf for l in lines]))
    for i, k in enumerate(["vemurafenib", "plx4720"][:max(0, n_braf - 1)]):
        add(f"{name}:B{i}", k, k, ["BRAF"], 2.5 * np.array([l in braf for l in lines]))
    for i, k in enumerate(["trametinib", "selumetinib", "pd0325901"][:n_mek]):
        add(f"{name}:M{i}", k, k, ["MAP2K1"], 1.8 * np.array([l in mapk for l in lines]))
    long = pd.DataFrame(ents, columns=["entry", "line", "s"])
    if add_dup:                                              # duplicated measurements for replicate-collapse test
        long = pd.concat([long, long.iloc[:50].assign(s=lambda x: x["s"] + 1.0)])
    long = collapse_replicates(long)
    icd = long.rename(columns={"s": "s_ic"}).assign(s_ic=lambda x: x["s_ic"] + rng.normal(0, 0.5, len(x))) if ic else None
    if flip: long = long.assign(s=-long["s"])
    dr = pd.DataFrame(drugs)
    return Screen(name, family, long, dr, icd)


def selftest():
    rng = np.random.default_rng(7)
    ok = True
    def chk(cond, msg):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + msg); ok = ok and bool(cond)
    # 1 BH
    p = np.array([0.001, 0.04, 0.03, 0.5]); q = bh(p)
    chk(np.allclose(q, [0.004, 0.0533333333, 0.0533333333, 0.5]), "BH q-values match hand calculation")
    # 2 MW theta and p vs scipy, ties
    fg = np.array([3., 4, 5, 5, 6]); bg = np.array([1., 2, 3, 3, 4, 5, 1, 2])
    th, pv, _ = mw_greater(fg, bg)
    ref = stats.mannwhitneyu(fg, bg, alternative="greater", method="asymptotic", use_continuity=True)
    chk(abs(th - ref.statistic / (len(fg) * len(bg))) < 1e-12 and abs(pv - ref.pvalue) < 1e-9, "Mann-Whitney theta and tie-corrected p equal scipy")
    # 3 permutation p vs exact enumeration
    f2 = np.array([5.0, 6.0, 7.0]); b2 = np.array([1.0, 2.0, 3.0, 4.0, 5.5, 6.5, 0.5, 2.5])
    ex = exact_perm_p(f2, b2); pm = perm_p(f2, b2, 200000, np.random.default_rng(3))
    chk(abs(ex - pm) < 0.003, f"permutation p ({pm:.4f}) agrees with exact enumeration ({ex:.4f})")
    # 3b exact rank-sum DP vs brute-force enumeration, with ties
    f3 = np.array([5.0, 6.0, 6.0, 7.0]); b3 = np.array([1.0, 2.0, 3.0, 6.0, 5.5, 6.5, 0.5, 2.5, 7.0])
    chk(abs(exact_rank_sum_p(f3, b3) - exact_perm_p(f3, b3)) < 1e-12, "exact rank-sum DP equals brute-force enumeration (with ties)")
    chk(abs(exact_rank_sum_p(np.array([100., 101, 102, 103]), np.arange(20.)) - 1 / math.comb(24, 4)) < 1e-15, "exact p of perfect separation is 1/C(N,n)")
    # 4 robust delta
    chk(abs(robust_delta(np.array([2., 3, 4]), np.array([0., 1, 2, 3, 4])) - (3 - 2) / (1.4826 * 1.0)) < 1e-9, "robust standardised median difference")
    # 5 name keys
    chk(name_key("Trametinib (DMSO_TF solvate)") == "trametinib" and name_key("AZD6244") == "selumetinib" and name_key("Gefitinib hydrochloride") == "gefitinib",
        "drug name normalisation and alias map")
    # 6 replicate rule
    d = pd.DataFrame({"entry": ["a", "a", "a"], "line": ["x", "x", "y"], "s": [1.0, 3.0, 5.0]})
    c = collapse_replicates(d).set_index("line")["s"]
    chk(c["x"] == 2.0 and c["y"] == 5.0, "replicate rule R1: duplicate (entry, line) averaged")
    # 7 planted pipeline
    lines = [f"L{i}" for i in range(700)]
    thy_ids = set(lines[:12]); atc_ids = set(lines[:6]); braf = set(lines[3:6]) | set(lines[100:140]); mapk = braf | set(lines[140:200])
    prof = set(lines)
    fl = {"BRAF_V600": braf, "RAS_hot": set(lines[140:200]), "EGFR_act": set(lines[300:330])}
    lin = {l: ("Thyroid" if l in thy_ids else ("Myeloid" if i % 7 == 0 else "Lung")) for i, l in enumerate(lines)}
    s1 = synth_screen("S1", "GDSC", rng, lines, thy_ids, atc_ids, braf, mapk)
    s2 = synth_screen("S2", "PRISM", rng, lines, thy_ids, atc_ids, braf, mapk, add_dup=True)
    s3 = synth_screen("S3", "CTRPv2", rng, lines, thy_ids, atc_ids, braf, mapk)
    s4 = synth_screen("S4", "GDSC", rng, lines, thy_ids, atc_ids, set(), set())            # positive controls absent -> gate must fail
    global FAMILY_PREF
    old = dict(FAMILY_PREF)
    FAMILY_PREF = {"GDSC": ["S1", "S4"], "PRISM": ["S2"], "CTRPv2": ["S3"]}
    screens = {"S1": s1, "S2": s2, "S3": s3}
    attach_keys(screens)
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        globals()["CFG"]["calib_K"] = 2
        sm = run_pipeline(screens, None, thy_ids, atc_ids, lin, fl, prof, np.random.default_rng(11), td, None)
        chk(all(g["status"] == "pass" for g in [sm["sign_gate"][n] for n in screens]), "sign gate passes on correctly signed synthetic screens")
        chk(all(sm["positive_control_gate"][n]["screen_informative"] for n in screens), "positive-control gate passes when BRAF/MEK drugs are genotype-selective")
        leads = pd.read_csv(os.path.join(td, "EXPLORATORY_leads_ATC.csv"))
        lead_names = set(leads.loc[leads["status"] == "LEAD_replicated", "drug_key"])
        planted = {f"NM:sel{i}" for i in range(8)}
        chk(len(planted & lead_names) >= 7, f"planted ATC-selective drugs recovered as replicated leads ({len(planted & lead_names)}/8)")
        false_leads = [k for k in lead_names if not k.startswith("NM:sel")]
        chk(len(false_leads) <= 1, f"null drugs rarely called leads ({len(false_leads)} false)")
        per = pd.read_csv(os.path.join(td, "EXPLORATORY_per_entry_ATC_S1.csv"))
        chk(per["n_fg"].min() >= CFG["min_fg_atc"], "minimum-n rule respected (no tested entry has fewer than min_fg ATC lines)")
        calib = pd.read_csv(os.path.join(td, "EXPLORATORY_calibration_random_sets.csv"))
        chk(calib["n_stage1"].mean() < 2.0, f"random equal-size line sets give ~no stage-1 calls (mean {calib['n_stage1'].mean():.2f})")
        ce = pd.read_csv(os.path.join(td, "EXPLORATORY_class_enrichment_ATC.csv"))
        chk(len(ce) and ce[(ce["token"] == "SELT")]["enriched"].any(), "class enrichment flags the planted target class SELT")
        # gate failure -> screen not informative, no leads
        screens_b = {"S1": s1, "S2": s2, "S4": s4}
        FAMILY_PREF = {"GDSC": ["S4"], "PRISM": ["S2"], "CTRPv2": ["S3"]}
        attach_keys(screens_b)
        sm2 = run_pipeline(screens_b, None, thy_ids, atc_ids, lin, fl, prof, np.random.default_rng(12), td, None)
        chk(sm2["positive_control_gate"]["S4"]["screen_informative"] is False, "screen without genotype-selective BRAF/MEK drugs fails the gate")
        # only one informative family -> declared uninformative
        FAMILY_PREF = {"GDSC": ["S4"], "PRISM": ["S2"]}
        sm3 = run_pipeline({"S2": s2, "S4": s4}, None, thy_ids, atc_ids, lin, fl, prof, np.random.default_rng(13), td, None)
        chk(sm3["analysis_declared_uninformative"] is True, "fewer than two informative families -> analysis declared uninformative")
        lead3 = pd.read_csv(os.path.join(td, "EXPLORATORY_leads_ATC.csv"))
        chk((lead3["status"] == "LEAD_replicated").sum() == 0, "no replicated leads are declared when the analysis is uninformative")
    # 8 sign gate catches a flipped screen
    sf = synth_screen("SF", "GDSC", rng, lines, thy_ids, atc_ids, braf, mapk, flip=True)
    chk(sign_gate(sf, np.random.default_rng(1))["status"] == "FAIL", "sign gate flags a wrongly signed screen (it is never silently flipped)")
    # 9 family rule: single-family-only drug is tagged unreplicable, two-family drug is a lead
    fam = pd.DataFrame([dict(family="GDSC", drug_key="A", drug_name="A", selective=True), dict(family="PRISM", drug_key="A", drug_name="A", selective=True),
                        dict(family="GDSC", drug_key="B", drug_name="B", selective=True),
                        dict(family="GDSC", drug_key="C", drug_name="C", selective=True), dict(family="PRISM", drug_key="C", drug_name="C", selective=False)])
    st = call_leads(fam).set_index("drug_key")["status"].to_dict()
    chk(st == {"A": "LEAD_replicated", "B": "single_screen_unreplicable", "C": "selective_in_one_not_replicated"}, "replication rule and tags")
    # 10 join rule
    leads_df = pd.DataFrame([dict(drug_key="A", n_families_tested=2, status="LEAD_replicated"), dict(drug_key="B", n_families_tested=2, status="not_selective"),
                             dict(drug_key="C", n_families_tested=3, status="not_selective"), dict(drug_key="D", n_families_tested=1, status="not_selective")])
    tt = pd.DataFrame([dict(drug_key="A", target="BRAF"), dict(drug_key="B", target="EGFR"), dict(drug_key="C", target="KRAS"), dict(drug_key="D", target="BRAF")])
    jr = join_rule(leads_df, None, tt, {"BRAF"})
    chk(set(jr["drug_key"]) == {"A", "B", "C"} and bool(jr.set_index("drug_key").at["A", "concordant"]) and not bool(jr.set_index("drug_key").at["B", "concordant"]),
        "join rule: only drugs tested in >=2 families with an annotated target enter; concordance = target in D")
    FAMILY_PREF = old
    print("SELFTEST", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true", help="run the synthetic self-test and exit")
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("selftest"); sub.add_parser("power"); sub.add_parser("coverage"); sub.add_parser("analyse")
    j = sub.add_parser("join")
    j.add_argument("--leads", required=True); j.add_argument("--family-calls", required=True); j.add_argument("--target-table", required=True)
    j.add_argument("--dep-list", required=True); j.add_argument("--gene-col", required=True); j.add_argument("--keep-col", default=None); j.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.selftest or a.cmd == "selftest":
        sys.exit(selftest())
    {"power": cmd_power, "coverage": cmd_coverage, "analyse": cmd_analyse, "join": cmd_join}.get(a.cmd, lambda x: ap.print_help())(a)


if __name__ == "__main__":
    main()
