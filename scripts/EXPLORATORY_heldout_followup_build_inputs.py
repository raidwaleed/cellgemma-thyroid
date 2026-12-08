#!/usr/bin/env python3
"""EXPLORATORY follow-up to the held-out MIX-Seq test (notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md, PRE-REGISTRATION VI):
build run inputs, $0 baselines and the manifest. CPU only, no GPU, no model output. Deterministic given the cached downloads.

Run from the repo root:   python3 -I scripts/EXPLORATORY_heldout_followup_build_inputs.py all
Modes (default `all`, in this order):
  fetch_mixseq    download + md5-verify + unzip the MIX-Seq files needed here (figshare 10298696) into data/cellgemma_assets/followup/
  gate            reliability / size gate for the extra MIX-Seq drugs (part 4)  -> baselines/EXPLORATORY_extra_drug_gate.csv
  tahoe_de        fetch Tahoe-100M DE (public HTTP range reads): trametinib 0.05 uM and the gate-passing extra drugs
  tahoe_controls  fetch Tahoe-100M DMSO control cells (plate12) of the crossover lines by public range reads
  inputs          profiles json, drugs csv, line table (crossover pools, extra-drug all-cell profiles, V all-cell profiles)
  baselines       G, DM (0.05, 0.5, 5 uM), NN, tissue-matched NN, leave-line-out DM for crossover lines; per-line tables
  capcheck        token-cap check on the PREREG V per-generation list lengths (part 5)
  grid            slot grid + MANIFEST.json (imports the runner file)

Everything here is a pre-registered choice of PRE-REGISTRATION VI; nothing is tuned on model output (none exists).
Reuses (by import, never edited): the PREREG V build module (truth maps, hashes), the PREREG V prep module (MIX-Seq loaders, split-half
metrics), the line-2 Tahoe control fetch helpers, make_profile() of the frozen input-shift build scripts.
HTTPS goes through the session proxy; TLS verification is never disabled.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import subprocess
import sys
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.stats as st

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from EXPLORATORY_input_shift_law_build_inputs import make_profile  # noqa: E402  (frozen profile builder)
from EXPLORATORY_input_shift_build_inputs import load_tahoe_assets  # noqa: E402


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


hb = _load_mod("hb_v", ROOT / "scripts/EXPLORATORY_heldout_mixseq_build_inputs.py")      # PREREG V build module
prep = _load_mod("prep_v", ROOT / "scripts/EXPLORATORY_heldout_mixseq_prep.py")          # PREREG V prep module
l2c = _load_mod("line2c", ROOT / "scripts/EXPLORATORY_line2_controls.py")                # Tahoe control-cell fetch helpers
isa = hb.isa

OUT = ROOT / "results/EXPLORATORY_heldout_mixseq_followup"
RUN_IN = OUT / "run_inputs"
BASE_DIR = OUT / "baselines"
TRUTH_DIR = OUT / "truth"
VOUT = ROOT / "results/EXPLORATORY_heldout_mixseq"          # PREREG V results (read only)
V_RUN_IN = VOUT / "run_inputs"
V_BASE = VOUT / "baselines"
CACHE = ROOT / "data/cellgemma_assets/followup"               # git-ignored (data/cellgemma_assets/ is in .gitignore)
RUNNER = ROOT / "runpod/EXPLORATORY_run_heldout_followup_runpod.py"
DEPMAP_MODEL = ROOT / "data/depmap/Model.csv"
TAHOE_INDEX = hb.TAHOE_INDEX
LABELS = hb.LABELS
DRUGS_24 = hb.DRUGS_24

# ----------------------------------------------------------------------------- pre-registered constants
BASE_SEED = 20270105          # slot-seed namespace of PRE-REGISTRATION VI (PREREG V used 20261206)
POOL_SEED = 20270106          # crossover pool selection
SPLIT_SEED = 20270107         # split-half gate for the extra drugs
POOL = 20                     # cells per crossover profile (= the pool size of the shipped Tahoe controls)
MIN_POOL_CELLS = 20           # a line qualifies for the crossover with >= 20 QC-normal MIX-Seq DMSO singlets in expt 3 or expt 10
TAHOE_CTRL_PLATE = "plate12"  # Tahoe DMSO_TF controls come from this plate for every line (as the shipped A549 / HT-29 controls)
N_TAHOE_CELLS_PER_LINE = 40   # cells fetched per line: pool A = first 20 (used), pool B = next 20 (QC only)
XO_REPS = 6                   # reps per (crossover line, input platform)
DOSE_REPS = 2                 # reps per held-out line at 0.05 uM
EXTRA_REPS = 2
DOSE_LOW = 0.05               # uM (a Tahoe dose)
DOSE_V = 0.5                  # uM used in PREREG V
XO_CONC = 0.5                 # crossover prompt concentration
MIN_CELLS = 40                # truth: QC cells per group (PREREG V rule)
GATE_MIN_HELDOUT = 15         # >= 15 usable held-out lines
GATE_MIN_GAP = 0.10           # median split-half M1 minus median across-line M1 (held-out lines, count filter 50); trametinib expt 3 = 0.134 (PREP 5.3)
GATE_MIN_M1 = 0.85            # median split-half M1
GATE_MIN_FRAC = 0.80          # fraction of lines with within-line M1 > across-line M1
GATE_FILTER = 50
MAX_EXTRA = 2
TAHOE_DOSES = (0.05, 0.5, 5.0)
TRAM_FAMILY = ["Trametinib", "Trametinib (DMSO_TF solvate)"]

# extra-drug candidates: figshare file -> (Tahoe drug name, MIX dose uM, expt, DMSO folder, family name)
CANDIDATES = {
    "Bortezomib": dict(file="Bortezomib_24hr_expt1", expt=1, dmso="DMSO_24hr_expt1", tahoe_drug="Bortezomib", mix_dose=2.5),
    "Afatinib": dict(file="Afatinib_expt10", expt=10, dmso="DMSO_expt10", tahoe_drug="Afatinib", mix_dose=0.5),
    "Everolimus": dict(file="Everolimus_expt10", expt=10, dmso="DMSO_expt10", tahoe_drug="Everolimus", mix_dose=10.0),
}
# MIX-Seq drugs that are NOT in Tahoe-100M (checked against the Tahoe DE index drug names): Idasanutlin, Navitoclax, BRD-3379,
# AZD5991, JQ1, Prexasertib, Taselisib. Gemcitabine and dabrafenib: gate numbers come from PREREG V prep (known).
MX_FILES = {  # folder name -> (figshare file id, md5 listed by figshare, sha256 where already recorded in PREREG V)
    "DMSO_24hr_expt3": (18716390, "2d0eb7fbd0b017c9b4dfd6b2978c9274", "1efb688c8b1c1633f0947ae42e4ac8df6a4b5faec5e596e9e9effd1fcb134c4e"),
    "DMSO_expt10": (24848513, "f98d3e9b4a3cb02e8e1f75d105d75882", "c5c956cb88c0aadb805cc2b60835860efeb7a4e2cbefe0b2a53b72f9d9b0185b"),
    "DMSO_24hr_expt1": (18716354, "614e59230a2650d31423004b05eea769", None),
    "Bortezomib_24hr_expt1": (18716345, "d1d2ebc70855be5ac3d57649562ab29d", None),
    "Afatinib_expt10": (24848507, "58150352deee3662978cfe427e49e177", None),
    "Everolimus_expt10": (24848519, "443748ab3d3565dd569cd59259c18f77", None),
}
FIG = "https://ndownloader.figshare.com/files/"
HF = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/"
TAHOE_DE_BASE = hb.TAHOE_BASE
TAHOE_COLS = hb.TAHOE_COLS
MIN_TAHOE_TRT_CELLS = hb.MIN_TAHOE_TRT_CELLS
TAHOE_MIN_BASEMEAN = hb.TAHOE_MIN_BASEMEAN
MIN_LINES_PER_GENE = hb.MIN_LINES_PER_GENE
K_TOP = 100
FROZEN_V_FILES = {   # PREREG V files this follow-up depends on (sha256 verified before use)
    "run_inputs/mixseq_profiles.json": "5762d82e61666b289ea73a397b4c2bec9e7516e922c7353b8069fb82676baeba",
    "run_inputs/line_table.csv": "86fb5643ce24171a5f0c36288ea5c99528884b0f818844738761390b7ae0b995",
    "baselines/EXPLORATORY_baselines_per_line.csv": "4edcb74fa50ae32d7a591923e5aed0b80880659c2224df781c96be4be2c8bfbd",
    "baselines/EXPLORATORY_baseline_gene_lists.json": "64595c227c9dd6b5707c3fde3b5859e5e311e1b45f8b7397e914b435e55349df",
    "baselines/EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet": "e46510d6f8655caf83a9cb49f3983f94047b48dbd07bc46b521956497260106a",
}


def sha256_file(path: Path) -> str:
    return hb.sha256_file(Path(path))


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def check_v_files() -> dict:
    got = {}
    for rel, exp in FROZEN_V_FILES.items():
        p = VOUT / rel
        got[rel] = sha256_file(p)
        assert got[rel] == exp, f"PREREG V file changed: {p}: {got[rel]}"
    return got


def universe_pair() -> tuple[list[str], list[str]]:
    return prep.universe()   # (raw symbols, upper-case) of the 19,720-gene Tahoe universe (sha-checked)


# ============================================================================= fetch_mixseq
def fetch_mixseq() -> pd.DataFrame:
    dl, mx = CACHE / "dl", CACHE / "mx"
    dl.mkdir(parents=True, exist_ok=True)
    mx.mkdir(parents=True, exist_ok=True)
    rec = []
    for name, (fid, m5, s5) in MX_FILES.items():
        p = dl / f"{name}.zip"
        if not p.exists():
            subprocess.run(["curl", "-sSL", "--fail", "-o", str(p), FIG + str(fid)], check=True)
        assert md5_file(p) == m5, f"md5 mismatch {name}"
        sh = sha256_file(p)
        if s5 is not None:
            assert sh == s5, f"sha256 differs from PREREG V record for {name}"
        d = mx / name
        if not d.exists():
            d.mkdir()
            with zipfile.ZipFile(p) as z:
                z.extractall(d)
        rec.append(dict(figshare_file_id=fid, name=f"{name}.zip", bytes=p.stat().st_size, md5=m5, sha256=sh))
    df = pd.DataFrame(rec)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "download_manifest.csv", index=False)
    print("fetched/verified", len(df), "MIX-Seq files")
    return df


# ============================================================================= MIX-Seq loading
def _cond_list(extra: bool = True):
    c = [(3, "DMSO", "DMSO_24hr_expt3"), (10, "DMSO", "DMSO_expt10")]
    if extra:
        c += [(1, "DMSO", "DMSO_24hr_expt1")] + [(v["expt"], k, v["file"]) for k, v in CANDIDATES.items()]
    return c


def load_mixseq(conds=None) -> dict:
    """data[(expt, cond)] = dict(cls, X, tot_all, info); matrices cached as npz under CACHE/mxcache (same layout as PREREG V prep)."""
    W = CACHE / "mx"
    cache = CACHE / "mxcache"
    cache.mkdir(parents=True, exist_ok=True)
    _, uni = universe_pair()
    out = {}
    for expt, cond, fold in (conds or _cond_list()):
        cp = cache / f"{fold}.npz"
        if cp.exists():
            z = np.load(cp, allow_pickle=True)
            out[(expt, cond)] = dict(cls=pd.read_pickle(cache / f"{fold}.cls.pkl"), X=sp.load_npz(cache / f"{fold}.X.npz"),
                                     tot_all=z["tot_all"], info=json.loads(str(z["info"])))
        else:
            r = prep.load_cond(W, expt, cond, fold, uni)
            sp.save_npz(cache / f"{fold}.X.npz", r["X"])
            r["cls"].to_pickle(cache / f"{fold}.cls.pkl")
            np.savez(cp, tot_all=r["tot_all"], info=json.dumps(r["info"]))
            out[(expt, cond)] = r
        print("loaded", expt, cond, out[(expt, cond)]["X"].shape, flush=True)
    return out


def matched_mask() -> np.ndarray:
    """universe genes present in the MIX-Seq genes.tsv; the same file (sha256) for every experiment used here."""
    _, uni = universe_pair()
    hs = set()
    for _, _, fold in _cond_list():
        hs.add(sha256_file(prep.folder(CACHE / "mx", fold) / "genes.tsv"))
    assert len(hs) == 1, "genes.tsv differs between MIX-Seq experiments used here"
    g = set(pd.read_csv(prep.folder(CACHE / "mx", "DMSO_24hr_expt3") / "genes.tsv", sep="\t", header=None)[1].astype(str).str.upper())
    return np.array([x in g for x in uni])


def tahoe_depmap_ids() -> set[str]:
    return set(tahoe_lines_table()["Cell_ID_DepMap"])


def tahoe_lines_table() -> pd.DataFrame:
    return prep.tahoe_lines()


# ============================================================================= gate (part 4)
def split_half_one(data: dict, matched: np.ndarray, expt: int, cond: str, F: int = GATE_FILTER, n_splits: int = 5, n_base: int = 12,
                   seed: int = SPLIT_SEED) -> pd.DataFrame:
    """Same procedure as PREREG V prep cmd_split_half (random halves of treated and DMSO cells; M1 between halves; across-line baseline =
    half A of the line vs half B of 12 random other lines), for ONE (expt, drug); seed differs (pre-registered here)."""
    rng = np.random.default_rng([seed, expt, sum(map(ord, cond))])
    T, C = data[(expt, cond)], data[(expt, "DMSO")]
    ct, cc = T["cls"].singlet_ID.values, C["cls"].singlet_ID.values
    dep = T["cls"].drop_duplicates("singlet_ID").set_index("singlet_ID").DepMap_ID.to_dict()
    elig = sorted(l for l in set(ct) & set(cc) if (ct == l).sum() >= MIN_CELLS and (cc == l).sum() >= MIN_CELLS)
    idx_t = {l: np.where(ct == l)[0] for l in elig}
    idx_c = {l: np.where(cc == l)[0] for l in elig}
    rows = []
    for sp_i in range(n_splits):
        halves = {}
        for l in elig:
            pt, pc_ = rng.permutation(idx_t[l]), rng.permutation(idx_c[l])
            h = {}
            for k, (it, ic) in enumerate([(pt[: len(pt) // 2], pc_[: len(pc_) // 2]), (pt[len(pt) // 2:], pc_[len(pc_) // 2:])]):
                St = np.asarray(T["X"][it].sum(0)).ravel()[matched]
                Sc = np.asarray(C["X"][ic].sum(0)).ravel()[matched]
                h[k] = (St, Sc, prep.lfc(St, Sc))
            halves[l] = h
        for l in elig:
            A, B = halves[l][0], halves[l][1]
            r = prep.pair_metrics(A[2], prep.passes(A[0], A[1], F), B[2], prep.passes(B[0], B[1], F))
            oth = [m for m in rng.permutation([x for x in elig if x != l])[:n_base]]
            bs = [prep.pair_metrics(A[2], prep.passes(A[0], A[1], F), halves[m][1][2], prep.passes(halves[m][1][0], halves[m][1][1], F)) for m in oth]
            rows.append(dict(expt=expt, drug=cond, line=l, depmap_id=dep[l], split=sp_i, n_trt=len(idx_t[l]), n_ctrl=len(idx_c[l]),
                             M1_mean=r["M1_mean"], spearman=r.get("spearman"), across_M1_mean=float(pd.DataFrame(bs).M1_mean.mean())))
    D = pd.DataFrame(rows)
    return D.groupby(["expt", "drug", "line", "depmap_id", "n_trt", "n_ctrl"], as_index=False).mean(numeric_only=True).drop(columns="split")


def run_gate(data: dict | None = None) -> pd.DataFrame:
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    data = data or load_mixseq()
    matched = matched_mask()
    tset = tahoe_depmap_ids()
    rows, per_line = [], []
    for name, c in CANDIDATES.items():
        L = split_half_one(data, matched, c["expt"], name)
        L["tahoe_status"] = np.where(L.depmap_id.isin(tset), "IN_TAHOE", "HELD_OUT")
        L["within_gt_across"] = L.M1_mean > L.across_M1_mean
        per_line.append(L)
        ho = L[L.tahoe_status == "HELD_OUT"]
        row = dict(drug=name, in_tahoe_100M=True, mix_expt=c["expt"], mix_dose_uM=c["mix_dose"], n_usable_all=len(L), n_usable_held_out=len(ho),
                   n_usable_in_tahoe=int((L.tahoe_status == "IN_TAHOE").sum()),
                   M1_median_heldout=float(ho.M1_mean.median()), across_M1_median_heldout=float(ho.across_M1_mean.median()),
                   gap_heldout=float(ho.M1_mean.median() - ho.across_M1_mean.median()), frac_within_gt_across_heldout=float(ho.within_gt_across.mean()),
                   M1_median_all=float(L.M1_mean.median()), across_M1_median_all=float(L.across_M1_mean.median()),
                   gap_all=float(L.M1_mean.median() - L.across_M1_mean.median()))
        row["pass_n_heldout"] = bool(row["n_usable_held_out"] >= GATE_MIN_HELDOUT)
        row["pass_gap"] = bool(row["gap_heldout"] >= GATE_MIN_GAP)
        row["pass_M1"] = bool(row["M1_median_heldout"] >= GATE_MIN_M1)
        row["pass_frac"] = bool(row["frac_within_gt_across_heldout"] >= GATE_MIN_FRAC)
        row["qualifies"] = bool(row["pass_n_heldout"] and row["pass_gap"] and row["pass_M1"] and row["pass_frac"])
        rows.append(row)
    G = pd.DataFrame(rows)
    # drugs that cannot qualify, recorded from PREREG V prep for completeness (not recomputed)
    sh = pd.read_csv(VOUT / "reliability_split_half_summary_by_drug.csv")
    sh = sh[sh.count_filter == GATE_FILTER].set_index(["expt", "drug"])
    us = pd.read_csv(VOUT / "usable_lines_per_drug.csv")
    for expt, drug, dose in ((3, "Dabrafenib", 0.1), (10, "Gemcitabine", 0.1), (3, "Trametinib", 0.1)):
        r = sh.loc[(expt, drug)]
        u = us[(us.expt == expt) & (us.drug == drug)].iloc[0]
        gap = float(r.M1_median - r.across_M1_median)
        G = pd.concat([G, pd.DataFrame([dict(
            drug=drug, in_tahoe_100M=True, mix_expt=expt, mix_dose_uM=dose, n_usable_all=int(u.n_usable), n_usable_held_out=int(u.n_held_out),
            n_usable_in_tahoe=int(u.n_in_tahoe), M1_median_all=float(r.M1_median), across_M1_median_all=float(r.across_M1_median), gap_all=gap,
            frac_within_gt_across_heldout=float(r.frac_lines_within_gt_across),
            pass_n_heldout=bool(u.n_held_out >= GATE_MIN_HELDOUT), pass_gap=bool(gap >= GATE_MIN_GAP), pass_M1=bool(r.M1_median >= GATE_MIN_M1),
            pass_frac=bool(r.frac_lines_within_gt_across >= GATE_MIN_FRAC),
            qualifies=False, note="from PREREG V prep (all usable lines, not recomputed); " + ("already run in PREREG V" if drug != "Gemcitabine" else "too few usable lines"))])],
            ignore_index=True)
    G.loc[G.drug == "Trametinib", "note"] = "reference: PREREG V primary drug (already run); its gap 0.134 anchors GATE_MIN_GAP"
    G.loc[G.drug == "Trametinib", "qualifies"] = False
    cand = G[G.qualifies].sort_values(["gap_heldout", "drug"], ascending=[False, True])
    chosen = cand.head(MAX_EXTRA).drug.tolist()
    G["selected_extra_arm"] = G.drug.isin(chosen)
    G["rules"] = (f"n_held_out>={GATE_MIN_HELDOUT}; split-half M1 median>={GATE_MIN_M1}; gap(median within - median across, count filter {GATE_FILTER}, held-out lines)"
                  f">={GATE_MIN_GAP}; frac(within>across)>={GATE_MIN_FRAC}; at most {MAX_EXTRA} drugs, ranked by gap")
    G.to_csv(BASE_DIR / "EXPLORATORY_extra_drug_gate.csv", index=False)
    pd.concat(per_line, ignore_index=True).to_csv(BASE_DIR / "EXPLORATORY_extra_drug_gate_per_line.csv", index=False)
    print(G.drop(columns=["rules"]).to_string())
    print("selected extra arms:", chosen)
    return G


# ============================================================================= Tahoe DE (public range reads) and drug-mean lists
def tahoe_de_cache(family: str, dose_tag: str) -> Path:
    return BASE_DIR / f"EXPLORATORY_tahoe_{family}_{dose_tag}_DE.parquet"


def dose_tag(c: float) -> str:
    return f"{c:g}".replace(".", "p") + "uM"


def select_entries(fams: dict[str, list[str]], doses: tuple[float, ...]) -> pd.DataFrame:
    """Same rule as PREREG V (hb.select_tahoe_entries) with families and doses as parameters: per (family, DepMap line, dose) ONE entry =
    the (drug name, plate) with most treated cells (ties: lowest plate number, then drug name)."""
    idx = pd.read_csv(TAHOE_INDEX)
    idx["drug"] = idx["drug"].astype(str).str.strip()
    fam_of = {n: f for f, ns in fams.items() for n in ns}
    s = idx[idx["drug"].isin(fam_of) & np.isclose(idx["concentration"].astype(float).to_numpy()[:, None], np.array(doses)[None, :], atol=1e-3).any(axis=1)].copy()
    s["family"] = s["drug"].map(fam_of)
    s["conc_uM"] = s["concentration"].astype(float).round(3)
    s["plate"] = s["plate"].astype(str).str.strip()
    ent = (s.groupby(["family", "Cell_ID_DepMap", "Cell_Name_Vevo", "conc_uM", "drug", "plate"], as_index=False)
             .agg(n_cells_trt=("n_cells_trt", "first"), n_cells_ctrl=("n_cells_ctrl", "first")))
    ent["plate_num"] = pd.to_numeric(ent["plate"], errors="coerce")
    ent = (ent.sort_values(["family", "Cell_ID_DepMap", "conc_uM", "n_cells_trt", "plate_num", "drug"], ascending=[True, True, True, False, True, True])
              .drop_duplicates(["family", "Cell_ID_DepMap", "conc_uM"], keep="first")
              .sort_values(["family", "conc_uM", "Cell_Name_Vevo"]).reset_index(drop=True))
    chunks = []
    for r in ent.itertuples():
        h = s[(s["Cell_ID_DepMap"] == r.Cell_ID_DepMap) & (s["conc_uM"] == r.conc_uM) & (s["drug"] == r.drug) & (s["plate"] == r.plate)]
        chunks.append([(str(x.shard), int(x.rg_first), int(x.rg_last)) for x in h.itertuples()])
    ent["chunks"] = chunks
    return ent


def fetch_tahoe_de(family: str, names: list[str], dose: float, refetch: bool = False) -> Path:
    p = tahoe_de_cache(family, dose_tag(dose))
    if p.exists() and not refetch:
        return p
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    _, universe, _, _ = load_tahoe_assets()
    uset = set(universe)
    ent = select_entries({family: names}, (dose,))
    print(f"tahoe DE {family} {dose} uM: {len(ent)} entries to fetch", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(lambda r: hb.fetch_entry(r, uset), ent.to_dict("records")))
    d = pd.concat(res, ignore_index=True).drop(columns="family")
    for c in ("tahoe_line", "depmap_id", "entry_drug", "plate", "gene_upper"):
        d[c] = d[c].astype("category")
    d.sort_values(["conc_uM", "tahoe_line", "gene_upper"]).reset_index(drop=True).to_parquet(p, index=False, compression="zstd")
    assert p.stat().st_size < 45e6
    print(f"  wrote {p.name}: {len(d)} rows, {p.stat().st_size / 1e6:.1f} MB, {time.time() - t0:.0f}s")
    return p


def fetch_tahoe_de_all(refetch: bool = False) -> dict:
    out = {"trametinib_0p05uM": fetch_tahoe_de("trametinib", TRAM_FAMILY, DOSE_LOW, refetch)}
    for name in selected_extras():
        c = CANDIDATES[name]
        dose = extra_prompt_dose(c["mix_dose"])
        out[f"{name.lower()}_{dose_tag(dose)}"] = fetch_tahoe_de(name.lower(), [c["tahoe_drug"]], dose, refetch)
    return out


def extra_prompt_dose(mix_dose: float) -> float:
    """Tahoe dose nearest above (>=) the MIX-Seq dose; the highest Tahoe dose when the MIX dose exceeds all of them."""
    up = [d for d in TAHOE_DOSES if d >= mix_dose - 1e-9]
    return min(up) if up else max(TAHOE_DOSES)


def selected_extras() -> list[str]:
    f = BASE_DIR / "EXPLORATORY_extra_drug_gate.csv"
    if not f.exists():
        return []
    g = pd.read_csv(f)
    return g.loc[g["selected_extra_arm"].astype(bool), "drug"].tolist()


class DrugMean:
    """Per (family, dose) matrix over Tahoe lines with leave-one-line-out means; identical rules to hb.DrugMean (PREREG V) but reads any cache file."""

    def __init__(self, path: Path, conc: float, universe: list[str]):
        d = pd.read_parquet(path)
        d = d[np.isclose(d["conc_uM"].astype(float), conc, atol=1e-3)]
        d = d.assign(tahoe_line=d["tahoe_line"].astype(str), depmap_id=d["depmap_id"].astype(str), gene_upper=d["gene_upper"].astype(str))
        meta = (d.drop_duplicates("depmap_id")[["depmap_id", "tahoe_line", "entry_drug", "plate", "n_cells_trt"]].sort_values("tahoe_line").reset_index(drop=True))
        self.meta_all = meta.copy()
        meta = meta[meta["n_cells_trt"] >= MIN_TAHOE_TRT_CELLS].reset_index(drop=True)
        self.meta = meta
        gi = {g: i for i, g in enumerate(universe)}
        li = {dep: i for i, dep in enumerate(meta["depmap_id"])}
        X = np.full((len(meta), len(universe)), np.nan)
        B = np.full((len(meta), len(universe)), np.nan)
        for dep, g in d.groupby("depmap_id", sort=False):
            if dep not in li:
                continue
            ii = g["gene_upper"].map(gi).to_numpy()
            v = g["log2FoldChange"].to_numpy(np.float64).copy()
            bm = g["baseMean"].to_numpy(np.float64)
            B[li[dep], ii] = bm
            v[~(np.isfinite(v) & (bm >= TAHOE_MIN_BASEMEAN))] = np.nan
            X[li[dep], ii] = v
        self.X, self.B = X, B
        self.ok = np.isfinite(X)
        self.S = np.nansum(X, axis=0)
        self.N = self.ok.sum(axis=0)
        self.li, self.universe = li, universe

    def mean(self, leave_out_depmap: str | None = None) -> np.ndarray:
        S, N = self.S.copy(), self.N.copy()
        if leave_out_depmap is not None and leave_out_depmap in self.li:
            r = self.li[leave_out_depmap]
            S = S - np.where(self.ok[r], self.X[r], 0.0)
            N = N - self.ok[r]
        return np.where(N >= MIN_LINES_PER_GENE, S / np.maximum(N, 1), np.nan)

    def lists(self, leave_out_depmap: str | None = None, k: int = K_TOP):
        m = self.mean(leave_out_depmap)
        return rank_lists(np.nan_to_num(m, nan=0.0), self.universe, k)

    def line_lists(self, depmap: str, k: int = K_TOP):
        """that single Tahoe line's own top-k up/down genes (finite log2FC, baseMean >= 10)."""
        v = np.nan_to_num(self.X[self.li[depmap]], nan=0.0)
        return rank_lists(v, self.universe, k)

    def truth(self, depmap: str) -> "isa.DrugTruth":
        r = self.li[depmap]
        ok = self.ok[r]
        v = self.X[r][ok]
        genes = np.array(self.universe, dtype=object)[ok]
        return isa.DrugTruth(tahoe_drug=self.meta.loc[r, "tahoe_line"], lfc_map={str(g): float(x) for g, x in zip(genes, v)}, meas_up=frozenset(), meas_dn=frozenset(),
                             m3_eligible=False, n_sig_up_total=0, n_sig_dn_total=0, frac_meas_pos=float((v > 0).mean()), frac_meas_neg=float((v < 0).mean()))


def rank_lists(v: np.ndarray, universe: list[str], k: int = K_TOP):
    """up = k largest positive values, down = k most negative (ties by upper-case symbol); also the position map (by |v|), as in hb.DrugMean.lists."""
    syms = np.array(universe, dtype=object)
    up = [universe[i] for i in np.lexsort((syms, -v)) if v[i] > 0.0][:k]
    dn = [universe[i] for i in np.lexsort((syms, v)) if v[i] < 0.0][:k]
    assert len(up) == k and len(dn) == k
    comb = up + dn
    gi = {g: i for i, g in enumerate(universe)}
    absv = np.array([abs(v[gi[g]]) for g in comb])
    order = np.lexsort((np.array(comb, dtype=object), -absv))
    pos = {comb[i]: r for r, i in enumerate(order)}
    return up, dn, pos


# ============================================================================= crossover line table
def crossover_lines() -> pd.DataFrame:
    """Lines in BOTH Tahoe-100M and MIX-Seq (DepMap ID) with >= MIN_POOL_CELLS QC-normal MIX-Seq DMSO singlets in expt 3 or expt 10.
    Input experiment: expt 3 (10x v2, the PREREG V experiment) if it has >= 20, else expt 10 (10x v3); cells are never pooled across experiments."""
    q = pd.read_csv(VOUT / "qc_cells_per_line_condition.csv")
    q = q[(q.condition == "DMSO") & (q.tahoe_status == "IN_TAHOE")]
    piv = q.pivot_table(index=["line", "depmap_id", "tahoe_name"], columns="expt", values="n_qc_singlets", aggfunc="sum").fillna(0).astype(int).reset_index()
    piv.columns = ["line", "depmap_id", "tahoe_name"] + [f"n_dmso_expt{c}" for c in piv.columns[3:]]
    for e in (3, 10):
        if f"n_dmso_expt{e}" not in piv:
            piv[f"n_dmso_expt{e}"] = 0
    piv["expt_used"] = np.where(piv.n_dmso_expt3 >= MIN_POOL_CELLS, 3, np.where(piv.n_dmso_expt10 >= MIN_POOL_CELLS, 10, 0))
    piv["n_cells_used"] = np.where(piv.expt_used == 3, piv.n_dmso_expt3, np.where(piv.expt_used == 10, piv.n_dmso_expt10, 0))
    piv["qualifies"] = piv.expt_used > 0
    tr = pd.read_csv(V_RUN_IN / "line_table.csv")
    piv["has_mix_truth_expt3_tram"] = piv.line.isin(tr.loc[tr.usable_mx_tram, "line"])
    return piv.sort_values("line").reset_index(drop=True)


# ============================================================================= Tahoe DMSO control cells (plate12), pooled
def tahoe_controls_fetch() -> dict:
    """Public range reads of the Tahoe-100M expression shards; cell choice = seeded random 40 `full`-pass DMSO_TF cells of the line on plate12."""
    import pickle
    from types import SimpleNamespace
    W = CACHE / "tahoe_ctrl"
    W.mkdir(parents=True, exist_ok=True)
    cl = crossover_lines()
    cl = cl[cl.qualifies].reset_index(drop=True)
    pk = W / "tahoe_ctrl_raw.pkl"
    sel_json = W / "tahoe_ctrl_selection.json"
    if pk.exists() and sel_json.exists():
        return json.loads(sel_json.read_text())
    if not (W / "obs_dmso.parquet").exists():
        l2c.cmd_obs(SimpleNamespace(work=str(W)))
    if not (W / "probe2.csv").exists():
        l2c.cmd_probe(SimpleNamespace(work=str(W), shard_lo=1900, shard_hi=2300))
    o = pd.read_parquet(W / "obs_dmso.parquet")
    o = o[(o["plate"].astype(str) == TAHOE_CTRL_PLATE) & (o["pass_filter"].astype(str) == "full")]
    sel = {}
    for i, r in cl.iterrows():
        ids = sorted(o.loc[o["cell_name"].astype(str) == r.tahoe_name, "BARCODE_SUB_LIB_ID"].tolist())
        assert len(ids) >= 2 * POOL, (r.line, len(ids))
        rng = np.random.default_rng([POOL_SEED, i])
        pick = rng.choice(len(ids), N_TAHOE_CELLS_PER_LINE, replace=False)
        sel[r.line] = dict(tahoe_name=r.tahoe_name, n_available=len(ids), cells=[ids[j] for j in pick])
    targets = [c for v in sel.values() for c in v["cells"]]
    res, loc = l2c.fetch_cells(str(W), targets)
    assert len(res) == len(targets), f"located {len(res)} of {len(targets)}"
    pickle.dump((res, loc), open(pk, "wb"))
    sel_json.write_text(json.dumps(sel, indent=1) + "\n")
    return sel


def topk_names(v: np.ndarray, raw: list[str], uni: list[str], k: int = 1000) -> list[str]:
    return prep.topk(v, raw, uni, k)


def jacc(a, b) -> float:
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else float("nan")


# ============================================================================= inputs
def build_inputs() -> dict:
    """run_inputs/: followup_profiles.json (62 PREREG V all-cell held-out profiles + crossover pools), followup_drugs.csv, line tables."""
    import pickle
    assert selected_extras() == [], "extra-drug arms are not built in this version (gate selected none); see baselines/EXPLORATORY_extra_drug_gate.csv"
    vsha = check_v_files()
    hb.check_inputs()
    RUN_IN.mkdir(parents=True, exist_ok=True)
    raw, uni = universe_pair()
    _, universe, dvec, asset_hashes = load_tahoe_assets()
    assert universe == uni
    cl = crossover_lines()
    cl = cl[cl.qualifies].reset_index(drop=True)
    sel = tahoe_controls_fetch()
    res, _ = pickle.load(open(CACHE / "tahoe_ctrl/tahoe_ctrl_raw.pkl", "rb"))
    gm = pd.read_parquet(CACHE / "tahoe_meta/gene_metadata.parquet")
    ids, C, tot_all, tot_out = l2c.count_matrix(res, uni, gm)
    C = C.tocsr()
    row_of = {i: k for k, i in enumerate(ids)}
    for i in ids:
        assert res[i]["drug"] == "DMSO_TF" and res[i]["plate"] == TAHOE_CTRL_PLATE, (i, res[i]["drug"], res[i]["plate"])
    mx = load_mixseq([(3, "DMSO", "DMSO_24hr_expt3"), (10, "DMSO", "DMSO_expt10")])
    shipped = json.loads(hb.CONTROLS_MX.parent.joinpath("controls_sample.json").read_text())["tahoe"]["cells"]
    ship_top = [set(topk_names(np.array(c["expression"]), raw, uni)) for c in shipped[:30]]

    profiles: list[dict] = []
    xo_expr = {}
    # ---- (a) PREREG V all-cell held-out profiles (dose-bracket arm); copied unchanged from the frozen V file
    V = json.loads((VOUT / "run_inputs/mixseq_profiles.json").read_text())
    vt = {p["cell_line"]: p for p in V}
    for p in sorted([p for p in V if p["usable"]["mx_tram"] and p["tahoe_status"] == "HELD_OUT"], key=lambda p: p["cell_line"]):
        profiles.append(dict(profile_idx=len(profiles), kind="v_allcell", cell_id=p["cell_id"], model_id=p["model_id"], cell_line=p["cell_line"],
                             source=p["source"], mean_global=p["mean_global"], n_cells=int(p["n_dmso_cells"]), platform="mixseq_10x_v2_expt3_allcell",
                             tahoe_status="HELD_OUT", v_profile_idx=int(p["profile_idx"])))
    n_v = len(profiles)
    assert n_v == 62
    # ---- (b) crossover pools
    qc_rows = []
    for i, r in cl.iterrows():
        # Tahoe pool A (used) and pool B (QC only): disjoint, from the seeded random 40 cells of the line on plate12
        cells = sel[r.line]["cells"]
        assert sel[r.line]["tahoe_name"] == r.tahoe_name
        tv = {}
        for nm, sub in (("A", cells[:POOL]), ("B", cells[POOL:2 * POOL])):
            S = np.asarray(C[[row_of[c] for c in sub]].sum(0)).ravel()
            tv[nm] = (prep.profile(S), float(S.sum()), sub)
        # MIX-Seq pool: seeded random 20 QC-normal DMSO singlets of the experiment used
        cls, X = mx[(int(r.expt_used), "DMSO")]["cls"], mx[(int(r.expt_used), "DMSO")]["X"]
        ix = np.where(cls.singlet_ID.values == r.line)[0]
        assert len(ix) == int(r.n_cells_used) >= POOL
        pick = np.sort(np.random.default_rng([POOL_SEED, 1000 + i]).choice(ix, POOL, replace=False))
        Sm = np.asarray(X[pick].sum(0)).ravel()
        mv = prep.profile(Sm)
        xo_expr[f"mix|{r.line}"] = mv
        xo_expr[f"tahoe|{r.line}"] = tv["A"][0]
        tops = {"tA": topk_names(tv["A"][0], raw, uni), "tB": topk_names(tv["B"][0], raw, uni), "m": topk_names(mv, raw, uni)}
        assert all(len(t) == 1000 for t in tops.values())
        dep = r.depmap_id
        for kind, v, nm, extra in (("xo_tahoe", tv["A"][0], f"XO_TAHOE|{r.line}|{TAHOE_CTRL_PLATE}|n{POOL}", dict(platform="tahoe_parse_plate12_pool20", n_cells=POOL)),
                                   ("xo_mix", mv, f"XO_MIX|{r.line}|expt{int(r.expt_used)}|n{POOL}", dict(platform=f"mixseq_10x_{'v2' if r.expt_used == 3 else 'v3'}_expt{int(r.expt_used)}_pool20", n_cells=POOL))):
            p = make_profile(len(profiles), kind, extra["n_cells"], 1543, 0, [], v, universe, dvec)
            assert p["source"] == tops["tA" if kind == "xo_tahoe" else "m"]
            profiles.append(dict(profile_idx=len(profiles), kind=kind, cell_id=nm, model_id=dep, cell_line=r.line, source=p["source"], mean_global=p["mean_global"],
                                 tahoe_status="IN_TAHOE", expt_used=int(r.expt_used), **extra))
        row = dict(line=r.line, depmap_id=dep, tahoe_name=r.tahoe_name, expt_used=int(r.expt_used), n_mix_dmso_expt3=int(r.n_dmso_expt3),
                   n_mix_dmso_expt10=int(r.n_dmso_expt10), n_mix_pool=POOL, n_tahoe_available_plate12=int(sel[r.line]["n_available"]),
                   has_mix_truth_expt3_tram=bool(r.has_mix_truth_expt3_tram),
                   n_expr_genes_tahoe_poolA=int((tv["A"][0] > 0).sum()), n_expr_genes_mix_pool=int((mv > 0).sum()),
                   frac_umi_outside_universe_tahoe=float(1 - tv["A"][1] / tot_all[[row_of[c] for c in cells[:POOL]]].sum()),
                   frac_umi_outside_universe_mix=float(1 - Sm.sum() / mx[(int(r.expt_used), "DMSO")]["tot_all"][pick].sum()),
                   jaccard_top1000_tahoeA_vs_tahoeB=jacc(tops["tA"], tops["tB"]), jaccard_top1000_tahoeA_vs_mix=jacc(tops["tA"], tops["m"]),
                   jaccard_top1000_tahoeB_vs_mix=jacc(tops["tB"], tops["m"]),
                   jaccard_top1000_mixpool_vs_V_allcell=(jacc(tops["m"], vt[r.line]["source"]) if r.line in vt else float("nan")),
                   jaccard_top1000_tahoeA_vs_shipped_A549_median=(float(np.median([jacc(tops["tA"], s) for s in ship_top])) if r.line == "A549_LUNG" else float("nan")),
                   tahoe_cells_poolA=";".join(cells[:POOL]), mix_pool_barcodes=";".join(cls.barcode.values[pick].tolist()))
        qc_rows.append(row)
    qc = pd.DataFrame(qc_rows)
    qc.drop(columns=["tahoe_cells_poolA", "mix_pool_barcodes"]).to_csv(RUN_IN / "crossover_line_table.csv", index=False)
    qc[["line", "tahoe_cells_poolA", "mix_pool_barcodes"]].to_csv(OUT / "crossover_pool_barcodes.csv", index=False)
    np.savez_compressed(RUN_IN / "crossover_pool_expression.npz", **xo_expr)   # log1p(1543-scaled) vectors over the 19,720-gene universe (order of controls_sample.json)
    (RUN_IN / "followup_profiles.json").write_text(json.dumps(profiles), encoding="utf-8")
    pd.DataFrame([{k: p[k] for k in ("profile_idx", "kind", "cell_id", "model_id", "cell_line", "platform", "n_cells", "tahoe_status")} for p in profiles]).to_csv(
        RUN_IN / "profile_table.csv", index=False)
    # drugs: trametinib only (name and SMILES exactly as drugs_24.csv, i.e. as PREREG V)
    d24 = pd.read_csv(DRUGS_24, dtype=str, keep_default_na=False)
    keep = d24[d24["tahoe_drug"] == "Trametinib (DMSO_TF solvate)"]
    assert len(keep) == 1
    keep[["tahoe_drug", "gdsc_drug_id", "panel_drug_name", "pubchem_cid", "smiles"]].to_csv(RUN_IN / "followup_drugs.csv", index=False)
    print(f"inputs: {len(profiles)} profiles ({n_v} V all-cell + {len(profiles) - n_v} crossover pools for {len(cl)} lines)")
    print(qc.drop(columns=["tahoe_cells_poolA", "mix_pool_barcodes"]).round(3).to_string())
    return dict(asset_hashes=asset_hashes, v_sha256=vsha, n_profiles=len(profiles), n_crossover_lines=len(cl))


# ============================================================================= baselines
def score(up, dn, pos, truth) -> dict:
    return isa.score_gene_lists(up, dn, pos, truth)


def spearman_rows(M: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Spearman between vector v and every row of M (mid-ranks)."""
    rv = st.rankdata(v)
    rM = np.apply_along_axis(st.rankdata, 1, M)
    rv = (rv - rv.mean()) / rv.std()
    rM = (rM - rM.mean(1, keepdims=True)) / rM.std(1, keepdims=True)
    return (rM * rv[None, :]).mean(1)


def lineage_map() -> dict[str, str]:
    m = pd.read_csv(DEPMAP_MODEL, usecols=["ModelID", "OncotreeLineage"])
    return dict(zip(m.ModelID, m.OncotreeLineage.astype(str)))


def compute_baselines() -> dict:
    vsha = check_v_files()
    hb.check_inputs()
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    fetch_tahoe_de_all()
    raw, universe = universe_pair()
    matched = matched_mask()
    delta = {k.upper(): float(v) for k, v in json.loads(isa.DELTA_PATH.read_text(encoding="utf-8")).items()}
    u_g, d_g, pos_g = isa.build_baseline_g(delta, universe)
    dm = {"DM": DrugMean(V_BASE / "EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet", 0.5, universe),
          "DM5": DrugMean(V_BASE / "EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet", 5.0, universe),
          "DM005": DrugMean(tahoe_de_cache("trametinib", "0p05uM"), DOSE_LOW, universe)}
    info = {k: dict(n_tahoe_lines_total=int(len(o.meta_all)), n_tahoe_lines_used=int(len(o.meta)),
                    lines_excluded_lt_100_trt_cells=o.meta_all.loc[o.meta_all.n_cells_trt < MIN_TAHOE_TRT_CELLS, "tahoe_line"].tolist(),
                    n_genes_with_mean=int((o.N >= MIN_LINES_PER_GENE).sum())) for k, o in dm.items()}
    lin = lineage_map()
    # ---- MIX-Seq inputs (expression vectors) used for NN similarity
    ctl = json.loads(hb.CONTROLS_MX.read_text())["tahoe"]
    mixvec = {c["cell_id"][len(hb.MIX_PREFIX):-len("_all")]: np.array(c["expression"], dtype=np.float64) for c in ctl["cells"] if c["cell_id"].endswith("_all")}
    xo = np.load(RUN_IN / "crossover_pool_expression.npz")
    # ---- Tahoe line profiles for NN: log1p(baseMean) of the trametinib 0.5 uM DESeq2 entry of each line (>= 100 treated cells)
    Bm = dm["DM"].B
    common = matched & np.isfinite(Bm).all(0) & (Bm >= TAHOE_MIN_BASEMEAN).all(0)
    Tvec = np.log1p(Bm[:, common])
    tl = dm["DM"].meta
    t_dep, t_name = tl["depmap_id"].tolist(), tl["tahoe_line"].tolist()
    t_lin = [lin.get(d, "NA") for d in t_dep]
    print(f"NN: {len(tl)} candidate Tahoe lines, {int(common.sum())} common genes (matched to MIX-Seq and baseMean>=10 in every candidate line)")

    Tcent = Tvec - Tvec.mean(0, keepdims=True)                                  # per-gene centering across the Tahoe lines (removes gene abundance)
    Mmean = np.mean([v[common] for v in mixvec.values()], axis=0)                # per-gene mean over the 66 PREREG V MIX-Seq all-cell profiles

    def nn(vec: np.ndarray, own_dep: str | None, own_lineage: str, centered: bool = True):
        """Primary rule (centered=True): Spearman over the common genes between the MIX-Seq profile and each Tahoe line profile, each centred per gene
        with its own platform's line mean (this removes the platform-wide gene-abundance pattern that all lines share). centered=False: plain Spearman."""
        if centered:
            rho = spearman_rows(Tcent, vec[common] - Mmean)
        else:
            rho = spearman_rows(Tvec, vec[common])
        ok = np.array([d != own_dep for d in t_dep])
        order = sorted([j for j in range(len(tl)) if ok[j]], key=lambda j: (-rho[j], t_name[j]))
        best = order[0]
        same = [j for j in order if t_lin[j] == own_lineage and own_lineage not in ("NA", "nan")]
        return best, (same[0] if same else None), rho

    lt = pd.read_csv(V_RUN_IN / "line_table.csv")
    vb = pd.read_csv(V_BASE / "EXPLORATORY_baselines_per_line.csv")
    vb = vb[vb.arm == "mx_tram"].set_index("line")
    truth = hb.truth_maps(hb.load_truth_df(), "Trametinib")
    lists_out = {"G": {"up": u_g, "down": d_g}}
    for k, o in dm.items():
        up, dn, _ = o.lists(None)
        lists_out[f"{k}_trametinib_all_lines"] = {"up": up, "down": dn}
    nn_lists = {}
    for j, d in enumerate(t_dep):
        up, dn, _ = dm["DM"].line_lists(d)
        nn_lists[t_name[j]] = {"depmap_id": d, "up": up, "down": dn}
    lists_out["NN_candidate_lines_trametinib_0.5uM"] = nn_lists
    sim_rows = []
    rows = []
    for r in lt[lt.usable_mx_tram].itertuples():
        tr = truth[r.line]
        loo = r.depmap_id if r.tahoe_status == "IN_TAHOE" else None
        row = {"profile_idx_V": r.profile_idx, "line": r.line, "depmap_id": r.depmap_id, "tahoe_status": r.tahoe_status, "thyroid": r.thyroid,
               "lineage": lin.get(r.depmap_id, "NA"), "n_trt_cells": r.n_trt_mx_tram, "n_ctrl_cells": r.n_ctrl_mx_tram, "n_truth_genes_F50": len(tr.lfc_map),
               "random_M1": 0.5 * (tr.frac_meas_pos + tr.frac_meas_neg)}
        sc = score(u_g, d_g, pos_g, tr)
        row["G_M1"] = sc["M1"]
        for tag, o in dm.items():
            up, dn, pos = o.lists(loo)
            sc = score(up, dn, pos, tr)
            row[f"{tag}_M1"] = sc["M1"]
            if loo is not None:
                lists_out[f"{tag}_trametinib_loo_{r.line}"] = {"up": up, "down": dn}
        best, same, rho = nn(mixvec[r.line], loo, row["lineage"])
        for tag, j in (("NN", best), ("NNtissue", same)):
            if j is None:
                row.update({f"{tag}_line": "", f"{tag}_rho": np.nan, f"{tag}_M1": np.nan})
                continue
            up, dn, pos = dm["DM"].line_lists(t_dep[j])
            row.update({f"{tag}_line": t_name[j], f"{tag}_rho": float(rho[j]), f"{tag}_M1": score(up, dn, pos, tr)["M1"]})
        braw, _, rraw = nn(mixvec[r.line], loo, row["lineage"], centered=False)
        up, dn, pos = dm["DM"].line_lists(t_dep[braw])
        row.update({"NNraw_line": t_name[braw], "NNraw_rho": float(rraw[braw]), "NNraw_M1": score(up, dn, pos, tr)["M1"]})
        sim_rows.append(dict(line=r.line, **{t_name[j]: float(rho[j]) for j in range(len(tl))}))
        rows.append(row)
    H = pd.DataFrame(rows)
    # sanity: the PREREG V baselines are reproduced exactly (same code path, same cache)
    for tag, vc in (("G", "G_M1"), ("DM", "DM_M1"), ("DM5", "DM5_M1")):
        assert np.allclose(H[f"{tag}_M1"].to_numpy(), vb.loc[H["line"], vc].to_numpy(), atol=1e-9), f"{tag}: PREREG V baseline not reproduced"
    H.to_csv(BASE_DIR / "EXPLORATORY_baselines_heldout_per_line.csv", index=False)
    pd.DataFrame(sim_rows).to_csv(BASE_DIR / "EXPLORATORY_nn_similarity_spearman.csv", index=False)

    # ---- crossover lines: Tahoe truth (trametinib 0.5 uM DESeq2 entry, finite log2FC, baseMean >= 10) and MIX-Seq truth (4 lines)
    cl = pd.read_csv(RUN_IN / "crossover_line_table.csv")
    xrows = []
    for r in cl.itertuples():
        ttr = dm["DM"].truth(r.depmap_id)
        mtr = truth.get(r.line)
        row = {"line": r.line, "depmap_id": r.depmap_id, "tahoe_name": r.tahoe_name, "expt_used": r.expt_used, "lineage": lin.get(r.depmap_id, "NA"),
               "n_tahoe_trt_cells": int(dm["DM"].meta.set_index("depmap_id").loc[r.depmap_id, "n_cells_trt"]), "n_tahoe_truth_genes": len(ttr.lfc_map),
               "random_M1_tahoe": 0.5 * (ttr.frac_meas_pos + ttr.frac_meas_neg), "has_mix_truth": mtr is not None}
        if mtr is not None:
            row["random_M1_mix"] = 0.5 * (mtr.frac_meas_pos + mtr.frac_meas_neg)
            row["n_mix_truth_genes"] = len(mtr.lfc_map)
        for tname, tt in (("tahoe", ttr), ("mix", mtr)):
            if tt is None:
                continue
            row[f"G_M1_{tname}"] = score(u_g, d_g, pos_g, tt)["M1"]
            for tag in ("DM", "DM5", "DM005"):
                up, dn, pos = dm[tag].lists(r.depmap_id)       # leave-line-out
                row[f"{tag}_loo_M1_{tname}"] = score(up, dn, pos, tt)["M1"]
        best, same, rho = nn(xo[f"mix|{r.line}"], r.depmap_id, row["lineage"])
        for tag, j in (("NN", best), ("NNtissue", same)):
            if j is None:
                row.update({f"{tag}_line": "", f"{tag}_rho": np.nan, f"{tag}_M1_tahoe": np.nan})
                continue
            up, dn, pos = dm["DM"].line_lists(t_dep[j])
            row.update({f"{tag}_line": t_name[j], f"{tag}_rho": float(rho[j]), f"{tag}_M1_tahoe": score(up, dn, pos, ttr)["M1"]})
            if mtr is not None:
                row[f"{tag}_M1_mix"] = score(up, dn, pos, mtr)["M1"]
        xrows.append(row)
    X = pd.DataFrame(xrows)
    X.to_csv(BASE_DIR / "EXPLORATORY_baselines_crossover_per_line.csv", index=False)
    (BASE_DIR / "EXPLORATORY_baseline_gene_lists.json").write_text(json.dumps(lists_out, indent=1) + "\n", encoding="utf-8")

    def summ(df: pd.DataFrame, cols: list[str]) -> dict:
        o = {"n_lines": int(len(df))}
        for c in cols:
            v = df[c].to_numpy(np.float64)
            v = v[np.isfinite(v)]
            o[c] = {"n": int(len(v)), "mean": float(v.mean()) if len(v) else None, "sd": float(v.std(ddof=1)) if len(v) > 1 else None,
                    "min": float(v.min()) if len(v) else None, "max": float(v.max()) if len(v) else None}
        return o
    hc = ["random_M1", "G_M1", "DM_M1", "DM5_M1", "DM005_M1", "NN_M1", "NNtissue_M1", "NNraw_M1", "NN_rho", "NNtissue_rho", "NNraw_rho"]
    ho = H[H.tahoe_status == "HELD_OUT"]
    means = {k: float(ho[f"{k}_M1"].mean()) for k in ("DM", "DM5", "DM005")}
    best_dm = max(means, key=lambda k: (means[k], k))
    S = {"label": "EXPLORATORY follow-up (PRE-REGISTRATION VI): $0 baselines, no model output", "v_files_sha256": vsha, "tahoe_drug_mean": info,
         "nn": {"n_candidate_tahoe_lines": int(len(tl)), "n_common_genes": int(common.sum()), "profile_for_tahoe_lines": "log1p(baseMean) of the trametinib 0.5 uM DESeq2 entry",
                "primary_rule": "Spearman over common genes after per-gene centring within each platform (Tahoe: mean over 47 lines; MIX-Seq: mean over the 66 PREREG V all-cell profiles); NNraw = plain Spearman without centring (descriptive variant); NNtissue = best centred-Spearman line of the same OncotreeLineage",
                "profile_for_mixseq_lines": "PREREG V all-cell input expression (log1p, 1,543-scaled); crossover table uses the 20-cell MIX-Seq pool"},
         "best_DM_label_over_62_heldout": best_dm, "DM_heldout_means": means,
         "groups": {"HELD_OUT": summ(ho, hc), "IN_TAHOE": summ(H[H.tahoe_status == "IN_TAHOE"], hc), "ALL66": summ(H, hc)},
         "crossover_vs_tahoe_truth": summ(X, ["random_M1_tahoe", "G_M1_tahoe", "DM_loo_M1_tahoe", "DM5_loo_M1_tahoe", "DM005_loo_M1_tahoe", "NN_M1_tahoe", "NNtissue_M1_tahoe"]),
         "crossover_vs_mix_truth": summ(X[X.has_mix_truth], ["random_M1_mix", "G_M1_mix", "DM_loo_M1_mix", "DM5_loo_M1_mix", "DM005_loo_M1_mix", "NN_M1_mix", "NNtissue_M1_mix"]),
         "tahoe_cache_sha256": {p.name: sha256_file(p) for p in (V_BASE / "EXPLORATORY_tahoe_trametinib_0p5_5uM_DE.parquet", tahoe_de_cache("trametinib", "0p05uM"))}}
    (BASE_DIR / "EXPLORATORY_baselines_summary.json").write_text(json.dumps(S, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({g: {k: (v["mean"] if isinstance(v, dict) else v) for k, v in d.items()} for g, d in S["groups"].items()}, indent=1))
    print("crossover vs Tahoe truth:", {k: (v["mean"] if isinstance(v, dict) else v) for k, v in S["crossover_vs_tahoe_truth"].items()})
    print("crossover vs MIX truth:", {k: (v["mean"] if isinstance(v, dict) else v) for k, v in S["crossover_vs_mix_truth"].items()})
    print("best DM:", best_dm, means)
    return S


# ============================================================================= token-cap check (part 5)
def token_cap_check() -> dict:
    """PREREG V per-generation table: how many generations list >= 100 up and >= 100 down genes (M1 reads only the first 100 of each)."""
    g = pd.read_csv(VOUT / "analysis/EXPLORATORY_heldout_per_generation.csv")
    r = pd.read_csv(VOUT / "raw/cellgemma_raw_outputs.csv", usecols=["arm", "profile_idx", "rep", "new_tokens", "finished_eos", "prompt_tokens"])
    both = (g.n_up >= 100) & (g.n_down >= 100)
    o = {"source": "PREREG V analysis/EXPLORATORY_heldout_per_generation.csv (parsed list lengths after de-duplication) and raw/cellgemma_raw_outputs.csv",
         "n_generations": int(len(g)), "mean_n_up": float(g.n_up.mean()), "mean_n_down": float(g.n_down.mean()),
         "frac_up_ge100": float((g.n_up >= 100).mean()), "frac_down_ge100": float((g.n_down >= 100).mean()),
         "frac_both_ge100": float(both.mean()), "n_both_ge100": int(both.sum()), "n_lt100_in_at_least_one_direction": int((~both).sum()),
         "n_unscorable_lt20": int((~g.scorable).sum()), "by_arm": {a: {"n": int(len(x)), "frac_both_ge100": float(((x.n_up >= 100) & (x.n_down >= 100)).mean()),
                                                                       "mean_n_up": float(x.n_up.mean()), "mean_n_down": float(x.n_down.mean())} for a, x in g.groupby("arm")},
         "frac_hit_1024_cap": float((r.new_tokens >= 1024).mean()), "frac_finished_eos": float(r.finished_eos.mean()), "mean_prompt_tokens": float(r.prompt_tokens.mean()),
         "reading": "M1 uses the first 100 up and first 100 down genes; the cap can change M1 only in the generations that list < 100 genes in a direction."}
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    (BASE_DIR / "EXPLORATORY_token_cap_check.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
    return o


# ============================================================================= grid + manifest
def write_grid_and_manifest() -> None:
    spec = importlib.util.spec_from_file_location("fu_runner", RUNNER)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    slots = runner.followup_load_grid(RUN_IN)
    g = pd.DataFrame([{k: s[k] for k in ("arm", "profile_idx", "cell_id", "cell_line", "model_id", "tahoe_drug", "gdsc_drug_id", "panel_drug_name",
                                          "conc_uM", "rep", "slot_key", "slot_seed")} for s in slots])
    assert not g.duplicated(["arm", "profile_idx", "tahoe_drug", "rep"]).any() and g["slot_key"].is_unique and g["slot_seed"].is_unique
    g.to_csv(RUN_IN / "slot_grid.csv", index=False)
    files = ["followup_profiles.json", "followup_drugs.csv", "slot_grid.csv", "crossover_line_table.csv", "profile_table.csv", "crossover_pool_expression.npz"]
    cl = pd.read_csv(RUN_IN / "crossover_line_table.csv")
    man = {"label": "EXPLORATORY follow-up run inputs (notes/PREREG_HELDOUT_MIXSEQ_FOLLOWUP.md, PRE-REGISTRATION VI)", "n_slots": len(g),
           "slots_by_arm": g["arm"].value_counts().to_dict(), "conc_uM_by_arm": g.groupby("arm")["conc_uM"].first().to_dict(), "base_seed": runner.BASE_SEED,
           "n_crossover_lines": int(len(cl)), "crossover_lines": cl["line"].tolist(),
           "run_inputs_sha256": {f: sha256_file(RUN_IN / f) for f in files},
           "v_files_sha256": check_v_files(), "source_sha256": hb.check_inputs(),
           "other_sha256": {"runner": sha256_file(RUNNER), "build_script": sha256_file(Path(__file__)), "base_runner": sha256_file(ROOT / "runpod/EXPLORATORY_run_input_shift_runpod.py"),
                            "drug_panel.csv": sha256_file(ROOT / "drug_panel.csv"), "run_bundle.zip": sha256_file(ROOT / "run_bundle.zip"),
                            "cellgemma_core.py": sha256_file(ROOT / "modal/cellgemma_core.py"),
                            "controls_sample.json": sha256_file(ROOT / "data/cellgemma_assets/controls_sample.json"), "mean_delta_global.json": sha256_file(isa.DELTA_PATH),
                            "controls_mixseq_expt3.json": sha256_file(hb.CONTROLS_MX), "Model.csv(depmap)": sha256_file(DEPMAP_MODEL)},
           "cache_sha256_not_in_git": {"tahoe_ctrl_raw.pkl": sha256_file(CACHE / "tahoe_ctrl/tahoe_ctrl_raw.pkl"),
                                       "tahoe_ctrl_selection.json": sha256_file(CACHE / "tahoe_ctrl/tahoe_ctrl_selection.json"),
                                       "obs_dmso.parquet": sha256_file(CACHE / "tahoe_ctrl/obs_dmso.parquet"),
                                       "gene_metadata.parquet": sha256_file(CACHE / "tahoe_meta/gene_metadata.parquet"),
                                       "mixseq_zips": {f"{k}.zip": sha256_file(CACHE / "dl" / f"{k}.zip") for k in MX_FILES}},
           "baseline_files_sha256": {p.name: sha256_file(p) for p in sorted(BASE_DIR.glob("*")) if p.is_file()}}
    (RUN_IN / "MANIFEST.json").write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")
    print("grid", len(g), g["arm"].value_counts().to_dict(), "| manifest written")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", nargs="?", default="all", choices=["fetch_mixseq", "gate", "tahoe_de", "tahoe_controls", "inputs", "baselines", "capcheck", "grid", "all"])
    ap.add_argument("--refetch", action="store_true")
    a = ap.parse_args()
    if a.mode in ("fetch_mixseq", "all"):
        fetch_mixseq()
    if a.mode in ("gate", "all"):
        run_gate()
    if a.mode in ("tahoe_de", "all"):
        fetch_tahoe_de_all(a.refetch)
    if a.mode in ("tahoe_controls", "all"):
        tahoe_controls_fetch()
    if a.mode in ("inputs", "all"):
        build_inputs()
    if a.mode in ("baselines", "all"):
        compute_baselines()
    if a.mode in ("capcheck", "all"):
        token_cap_check()
    if a.mode in ("grid", "all"):
        write_grid_and_manifest()


if __name__ == "__main__":
    main()
