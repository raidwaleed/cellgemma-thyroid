#!/usr/bin/env python3
"""EXPLORATORY PRE-REGISTRATION III (notes/PREREG_INPUT_SHIFT.md §3-6):
Score the 720 CellGemma A549 5 uM input-shift generations (Arms T, M, D) and Baseline G against
measured Tahoe-100M A549 5 uM pseudobulk differential expression, and run tests V, C1, C2.

Run from the repository root AFTER all 720 generations are complete:
    .venv/bin/python -I scripts/EXPLORATORY_input_shift_analyse.py \
        --raw results/EXPLORATORY_input_shift/cellgemma_raw_outputs.csv \
        --truth results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet

Pre-committed implementation choices for details not pinned down by notes/PREREG_INPUT_SHIFT.md
(written and committed before any model output exists):
  * Parsing: imports and calls parse() from the frozen scripts/score_cellgemma_outputs.py after checking
    its SHA-256 (3a7e336b...9b05). Generations with <20 up or <20 down genes are unscored (NaN).
  * U, D: first K=100 up genes and first K=100 down genes after deduplication (first occurrence wins).
  * M1 directional agreement (primary): mean of (fraction of U present in measured table with log2FC > 0)
    and (fraction of D present in measured table with log2FC < 0), using rows with finite log2FoldChange
    in the 19,720-gene tahoe universe. NaN if either present list is empty.
  * M2 rank agreement (descriptive, no test): over genes in U union D present in the measured table with
    matching sign (log2FC > 0 for U, log2FC < 0 for D), Spearman correlation between (-output_position)
    and |log2FoldChange|, where output_position is the 0-based first-occurrence index among deduplicated
    signed tokens in the generation (and for Baseline G, the 0-based index of U_G union D_G sorted by
    |mean_delta_global| descending, ties by symbol ascending). Higher M2 = stronger measured genes appear
    earlier (+1 = perfect order; note raw Spearman(+position, |log2FC|) = -M2). NaN if <3 matching-sign
    genes or zero variance.
  * M3 overlap (descriptive, no test): mean of Jaccard(U, measured_up) and Jaccard(D, measured_down),
    where measured_up = top 100 tahoe-universe genes with padj < 0.05 and log2FoldChange > 0 (sorted by
    log2FoldChange desc, gene symbol asc), and measured_down = top 100 with padj < 0.05 and
    log2FoldChange < 0 (sorted by log2FoldChange asc, gene symbol asc). If <100 qualify, all qualifying
    are used; if <20 qualify in either direction, the drug is dropped from M3 only (reported).
  * Baseline G: U_G = 100 most positive genes and D_G = 100 most negative genes of tahoe
    mean_delta_global.json (ties by symbol asc), scored identically on M1, M2, M3.
  * Canonical drug order for permutation draws: alphabetical by tahoe_drug (exact order of
    results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv, 24 drugs).
  * Sign-flip permutation test (§5): 10,000 draws with numpy default_rng(seed), random signs in {-1, +1}^n,
    one-sided expected > 0, Phipson-Smyth formula p = (1 + #{perm_mean >= obs_mean - 1e-15}) / (1 + 10000),
    matching the convention of scripts/step4_compare_gdsc.py and scripts/EXPLORATORY_component_test.py.
    Seeds: V = 20261207, C1 = 20261208, C2 = 20261209.
  * Holm adjustment over C1 and C2 together. Practical-size rule (§5): |Delta| < 0.02 in M1 is called
    negligible whatever its p-value.
  * Completeness guard: by default refuses to run unless all 720 expected (arm, profile_idx, drug, rep)
    generations are present (override only explicitly with --allow-incomplete after reporting what is missing).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
SCORER_PATH = ROOT / "scripts/score_cellgemma_outputs.py"
CONTROLS_PATH = ROOT / "data/cellgemma_assets/controls_sample.json"
DELTA_PATH = ROOT / "data/cellgemma_assets/tahoe/mean_delta_global.json"
PANEL_PATH = ROOT / "drug_panel.csv"
DRUGS_24_PATH = ROOT / "results/EXPLORATORY_input_shift/inputs/drugs_24.csv"
DEFAULT_TRUTH = ROOT / "results/EXPLORATORY_input_shift/truth/EXPLORATORY_tahoe_A549_5uM_24drugs.parquet"
DEFAULT_OUT_DIR = ROOT / "results/EXPLORATORY_input_shift"

EXPECTED_FROZEN_SHA256 = {
    "scripts/score_cellgemma_outputs.py": "3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05",
    "data/cellgemma_assets/controls_sample.json": "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935",
    "data/cellgemma_assets/tahoe/mean_delta_global.json": "a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407",
    "drug_panel.csv": "3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02",
}

K_TOP = 100
MIN_DIR = 20
M3_PADJ_THRESH = 0.05
M3_MIN_SIG = 20
N_PERM = 10000
SEED_V = 20261207
SEED_C1 = 20261208
SEED_C2 = 20261209
PRACTICAL_MIN_DELTA = 0.02
EXPECTED_ARMS = ("T", "M", "D")
EXPECTED_REPS_PER_ARM_DRUG = 10


@dataclass(frozen=True)
class DrugTruth:
    tahoe_drug: str
    lfc_map: dict[str, float]
    meas_up: frozenset[str]
    meas_dn: frozenset[str]
    m3_eligible: bool
    n_sig_up_total: int
    n_sig_dn_total: int
    frac_meas_pos: float
    frac_meas_neg: float


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_frozen_parse(scorer_path: Path = SCORER_PATH):
    """Verify SHA-256 of scripts/score_cellgemma_outputs.py and return its parse() function."""
    got = sha256_file(scorer_path)
    exp = EXPECTED_FROZEN_SHA256["scripts/score_cellgemma_outputs.py"]
    assert got == exp, f"Frozen scorer SHA-256 mismatch: {got} != {exp}"
    spec = importlib.util.spec_from_file_location("frozen_score_cellgemma_outputs", str(scorer_path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.parse


def parse_with_positions(text: str, frozen_parse=None) -> tuple[list[str], list[str], dict[str, int]]:
    """Parse signed tokens identically to frozen scripts/score_cellgemma_outputs.py:parse(),
    also recording the 0-based deduplicated first-occurrence output position of each gene."""
    up: list[str] = []
    dn: list[str] = []
    pos: dict[str, int] = {}
    seen: set[str] = set()
    idx = 0
    for tok in str(text).split():
        if len(tok) > 1 and tok[0] in "+-":
            g = tok[1:].upper()
            if g not in seen:
                seen.add(g)
                pos[g] = idx
                idx += 1
                (up if tok[0] == "+" else dn).append(g)
    if frozen_parse is not None:
        f_up, f_dn = frozen_parse(text)
        assert up == f_up and dn == f_dn, "Parser divergence from frozen score_cellgemma_outputs.parse()"
    return up, dn, pos


def jaccard(a: set[str] | frozenset[str], b: set[str] | frozenset[str]) -> float:
    u = a | b
    return float(len(a & b) / len(u)) if u else float("nan")


def build_drug_truth_map(
    truth_df: pd.DataFrame,
    universe_set: set[str] | None = None,
    k_top: int = K_TOP,
    padj_thresh: float = M3_PADJ_THRESH,
    min_sig: int = M3_MIN_SIG,
) -> dict[str, DrugTruth]:
    """Build per-drug lookup maps and §3 measured up/down sets from the filtered Tahoe DE table."""
    df = truth_df.copy()
    if "gene_upper" not in df.columns:
        df["gene_upper"] = df["gene_name"].astype(str).str.strip().str.upper()
    else:
        df["gene_upper"] = df["gene_upper"].astype(str).str.strip().str.upper()

    if universe_set is not None:
        df = df[df["gene_upper"].isin(universe_set)].copy()

    out: dict[str, DrugTruth] = {}
    for drug, grp in df.groupby("tahoe_drug", sort=True):
        drug_s = str(drug).strip()
        assert not grp["gene_upper"].duplicated().any(), f"Duplicate gene_upper in truth for {drug_s}"

        lfc_vals = grp["log2FoldChange"].to_numpy(dtype=np.float64)
        padj_vals = grp["padj"].to_numpy(dtype=np.float64)
        genes = grp["gene_upper"].to_numpy(dtype=str)

        fin = np.isfinite(lfc_vals)
        lfc_map = {str(g): float(v) for g, v in zip(genes[fin], lfc_vals[fin])}

        fin_lfc = lfc_vals[fin]
        n_fin = len(fin_lfc)
        frac_pos = float(np.sum(fin_lfc > 0.0) / n_fin) if n_fin else float("nan")
        frac_neg = float(np.sum(fin_lfc < 0.0) / n_fin) if n_fin else float("nan")

        sig_mask = fin & np.isfinite(padj_vals) & (padj_vals < padj_thresh)

        up_mask = sig_mask & (lfc_vals > 0.0)
        up_genes = genes[up_mask]
        up_lfc = lfc_vals[up_mask]
        if len(up_genes) > 0:
            order_up = np.lexsort((up_genes.astype(object), -up_lfc))
            meas_up = frozenset(str(up_genes[i]) for i in order_up[:k_top])
        else:
            meas_up = frozenset()

        dn_mask = sig_mask & (lfc_vals < 0.0)
        dn_genes = genes[dn_mask]
        dn_lfc = lfc_vals[dn_mask]
        if len(dn_genes) > 0:
            order_dn = np.lexsort((dn_genes.astype(object), dn_lfc))
            meas_dn = frozenset(str(dn_genes[i]) for i in order_dn[:k_top])
        else:
            meas_dn = frozenset()

        m3_ok = (len(meas_up) >= min_sig) and (len(meas_dn) >= min_sig)
        out[drug_s] = DrugTruth(
            tahoe_drug=drug_s,
            lfc_map=lfc_map,
            meas_up=meas_up,
            meas_dn=meas_dn,
            m3_eligible=m3_ok,
            n_sig_up_total=int(len(up_genes)),
            n_sig_dn_total=int(len(dn_genes)),
            frac_meas_pos=frac_pos,
            frac_meas_neg=frac_neg,
        )
    return out


def build_baseline_g(
    delta_map: dict[str, float],
    universe: list[str],
    k_top: int = K_TOP,
) -> tuple[list[str], list[str], dict[str, int]]:
    """Baseline G (§4): 100 most positive and 100 most negative genes of mean_delta_global
    inside the tahoe universe (ties by uppercase symbol ascending)."""
    uni_up = [g.upper() for g in universe]
    vals = np.array([float(delta_map[g]) for g in uni_up], dtype=np.float64)
    syms = np.array(uni_up, dtype=object)

    order_pos = np.lexsort((syms, -vals))
    u_g = [uni_up[i] for i in order_pos if vals[i] > 0.0][:k_top]
    assert len(u_g) == k_top, f"Expected {k_top} positive baseline-G genes, got {len(u_g)}"

    order_neg = np.lexsort((syms, vals))
    d_g = [uni_up[i] for i in order_neg if vals[i] < 0.0][:k_top]
    assert len(d_g) == k_top, f"Expected {k_top} negative baseline-G genes, got {len(d_g)}"

    assert set(u_g).isdisjoint(set(d_g)), "Baseline G U_G and D_G must be disjoint"

    # Interleaved output positions for M2: sort U_G union D_G by |mean_delta_global| descending, symbol asc.
    combined = u_g + d_g
    comb_abs = np.array([abs(float(delta_map[g])) for g in combined], dtype=np.float64)
    comb_syms = np.array(combined, dtype=object)
    order_comb = np.lexsort((comb_syms, -comb_abs))
    pos_g = {combined[i]: rank for rank, i in enumerate(order_comb)}
    return u_g, d_g, pos_g


def score_gene_lists(
    up: list[str],
    dn: list[str],
    pos_map: dict[str, int],
    truth: DrugTruth,
    k_top: int = K_TOP,
    min_dir: int = MIN_DIR,
) -> dict:
    """Compute M1, M2, M3 for one parsed prediction (or Baseline G) against a drug's measured truth."""
    n_up, n_dn = len(up), len(dn)
    scorable = (n_up >= min_dir) and (n_dn >= min_dir)
    base = {
        "n_up": n_up,
        "n_down": n_dn,
        "scorable": scorable,
        "n_u_present": 0,
        "n_d_present": 0,
        "m1_up": float("nan"),
        "m1_down": float("nan"),
        "M1": float("nan"),
        "n_m2_matched": 0,
        "M2": float("nan"),
        "m3_up": float("nan"),
        "m3_down": float("nan"),
        "M3": float("nan"),
    }
    if not scorable:
        return base

    u = up[:k_top]
    d = dn[:k_top]
    lfc = truth.lfc_map

    u_vals = [lfc[g] for g in u if g in lfc]
    d_vals = [lfc[g] for g in d if g in lfc]
    base["n_u_present"] = len(u_vals)
    base["n_d_present"] = len(d_vals)

    if len(u_vals) > 0 and len(d_vals) > 0:
        m1_u = float(sum(v > 0.0 for v in u_vals) / len(u_vals))
        m1_d = float(sum(v < 0.0 for v in d_vals) / len(d_vals))
        base["m1_up"] = m1_u
        base["m1_down"] = m1_d
        base["M1"] = 0.5 * (m1_u + m1_d)

    # M2: Spearman(-output_position, |log2FC|) over genes in U union D with matching sign
    matched_pos: list[float] = []
    matched_abs: list[float] = []
    for g in u:
        if g in lfc and lfc[g] > 0.0:
            matched_pos.append(float(pos_map[g]))
            matched_abs.append(abs(lfc[g]))
    for g in d:
        if g in lfc and lfc[g] < 0.0:
            matched_pos.append(float(pos_map[g]))
            matched_abs.append(abs(lfc[g]))
    base["n_m2_matched"] = len(matched_pos)
    if len(matched_pos) >= 3:
        p_arr = np.asarray(matched_pos, dtype=np.float64)
        a_arr = np.asarray(matched_abs, dtype=np.float64)
        if np.ptp(p_arr) > 0.0 and np.ptp(a_arr) > 0.0:
            r = stats.spearmanr(-p_arr, a_arr).statistic
            if np.isfinite(r):
                base["M2"] = float(r)

    # M3: mean of Jaccard(U, measured_up) and Jaccard(D, measured_down), if drug is M3-eligible
    if truth.m3_eligible:
        j_u = jaccard(set(u), truth.meas_up)
        j_d = jaccard(set(d), truth.meas_dn)
        base["m3_up"] = j_u
        base["m3_down"] = j_d
        base["M3"] = 0.5 * (j_u + j_d)

    return base


def sign_flip_permutation_test(diffs: np.ndarray, seed: int, n_perm: int = N_PERM) -> dict:
    """One-sided (expected > 0) sign-flip permutation test over drugs (§5)."""
    arr = np.asarray(diffs, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    if n == 0:
        return {
            "n_drugs": 0,
            "delta": float("nan"),
            "sd": float("nan"),
            "median": float("nan"),
            "p_one_sided": float("nan"),
            "n_pos": 0,
            "n_neg": 0,
            "n_zero": 0,
            "seed": int(seed),
            "n_perm": int(n_perm),
        }
    obs = float(arr.mean())
    rng = np.random.default_rng(seed)
    signs = np.where(rng.integers(0, 2, size=(n_perm, n)) == 1, 1.0, -1.0)
    perm_means = (signs @ arr) / float(n)
    n_ge = int(np.sum(perm_means >= obs - 1e-15))
    p = float((1 + n_ge) / (1 + n_perm))
    return {
        "n_drugs": int(n),
        "delta": obs,
        "sd": float(arr.std(ddof=1)) if n > 1 else float("nan"),
        "median": float(np.median(arr)),
        "p_one_sided": p,
        "n_pos": int(np.sum(arr > 0.0)),
        "n_neg": int(np.sum(arr < 0.0)),
        "n_zero": int(np.sum(arr == 0.0)),
        "seed": int(seed),
        "n_perm": int(n_perm),
    }


def holm_adjust(p_values: list[float] | np.ndarray) -> np.ndarray:
    """Holm-Bonferroni step-down adjustment (same implementation as scripts/EXPLORATORY_component_test.py)."""
    ps = np.asarray(p_values, dtype=np.float64)
    if np.any(np.isnan(ps)):
        return np.full_like(ps, np.nan)
    order = np.argsort(ps)
    adj = np.empty_like(ps)
    running = 0.0
    m = len(ps)
    for k, idx in enumerate(order):
        running = max(running, min(1.0, (m - k) * ps[idx]))
        adj[idx] = running
    return adj


def descriptive_contrast(diffs: np.ndarray) -> dict:
    """Descriptive summary (mean, SD, median, counts) without p-values for M2 and M3 contrasts (§5)."""
    arr = np.asarray(diffs, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    if n == 0:
        return {"n_drugs": 0, "delta": float("nan"), "sd": float("nan"), "median": float("nan"), "n_pos": 0, "n_neg": 0}
    return {
        "n_drugs": int(n),
        "delta": float(arr.mean()),
        "sd": float(arr.std(ddof=1)) if n > 1 else float("nan"),
        "median": float(np.median(arr)),
        "n_pos": int(np.sum(arr > 0.0)),
        "n_neg": int(np.sum(arr < 0.0)),
    }


def interpret_section6(
    v_passes: bool,
    c1_supported: bool,
    c2_supported: bool,
    c1_delta: float,
    c2_delta: float,
    practical_min: float = PRACTICAL_MIN_DELTA,
) -> dict:
    """Map (V, C1, C2) strictly through the fixed interpretation table in notes/PREREG_INPUT_SHIFT.md §6."""
    c1_neg = bool(np.isfinite(c1_delta) and abs(c1_delta) < practical_min)
    c2_neg = bool(np.isfinite(c2_delta) and abs(c2_delta) < practical_min)

    if not v_passes:
        row_id = 1
        code = "V_FAILS"
        text = "No interpretable result; check the pipeline. Nothing is concluded about input shift."
    elif c1_supported and not c2_supported:
        row_id = 2
        code = "BULK_INPUT_DEGRADES"
        text = (
            "The bulk input degrades gene predictions in A549. Threat 1 becomes a likely contributor "
            "to the thyroid null and the paper must say so prominently."
        )
    elif (not c1_supported) and c2_supported:
        row_id = 3
        code = "EXACT_TRAINING_PROMPT_EFFECT"
        text = (
            "Prompts that are not exact training prompts do worse, bulk or not. The thyroid predictions "
            "were made in that regime anyway (no thyroid training data), so the null cannot be pinned on "
            "bulk input specifically."
        )
    elif c1_supported and c2_supported:
        row_id = 4
        code = "BOTH_EFFECTS"
        text = "Both effects; report both sizes. (Handoff §7 check: verify pipeline for errors first.)"
    else:
        row_id = 5
        code = "NO_MEASURABLE_INPUT_SHIFT"
        text = (
            "Input shift does not measurably matter here; threat 1 is weakened (in one lung line), "
            "and the thyroid null is more likely about the genes -> viability step."
        )

    notes: list[str] = []
    if v_passes and c1_supported and c1_neg:
        notes.append(f"C1 is statistically supported but |Delta_1| = {abs(c1_delta):.4f} < {practical_min} (negligible per §5).")
    if v_passes and c2_supported and c2_neg:
        notes.append(f"C2 is statistically supported but |Delta_2| = {abs(c2_delta):.4f} < {practical_min} (negligible per §5).")
    if v_passes and c1_supported and c2_supported:
        notes.append("Both contrasts supported: per handoff §7, inspect carefully for pipeline error before concluding.")

    return {
        "section6_row": row_id,
        "code": code,
        "interpretation": text,
        "c1_negligible_size": c1_neg,
        "c2_negligible_size": c2_neg,
        "notes": notes,
    }


def check_completeness(raw_df: pd.DataFrame, drugs_order: list[str]) -> dict:
    """Check completeness against the exact 720-generation grid:
    Arm T: 24 drugs x profile_idx 0..9 x rep 0 (240)
    Arm M: 24 drugs x profile_idx 0    x rep 0..9 (240)
    Arm D: 24 drugs x profile_idx 0    x rep 0..9 (240)."""
    expected: set[tuple[str, int, str, int]] = set()
    for drug in drugs_order:
        for pidx in range(EXPECTED_REPS_PER_ARM_DRUG):
            expected.add(("T", pidx, drug, 0))
        for rep in range(EXPECTED_REPS_PER_ARM_DRUG):
            expected.add(("M", 0, drug, rep))
            expected.add(("D", 0, drug, rep))

    keys = [
        (str(r.arm).strip(), int(r.profile_idx), str(r.tahoe_drug).strip(), int(r.rep))
        for r in raw_df[["arm", "profile_idx", "tahoe_drug", "rep"]].itertuples(index=False)
    ]
    n_rows = len(keys)
    have = set(keys)
    n_dups = n_rows - len(have)
    missing = sorted(expected - have)
    extra = sorted(have - expected)
    return {
        "expected_generations": len(expected),
        "raw_rows": n_rows,
        "unique_present_in_grid": len(expected & have),
        "n_duplicate_keys": n_dups,
        "n_missing": len(missing),
        "n_extra": len(extra),
        "complete": (len(missing) == 0 and len(extra) == 0 and n_dups == 0),
        "missing_sample": [list(x) for x in missing[:20]],
        "extra_sample": [list(x) for x in extra[:20]],
    }


def run_analysis(
    raw_df: pd.DataFrame,
    truth_df: pd.DataFrame,
    delta_map: dict[str, float],
    universe: list[str],
    drugs_order: list[str],
    frozen_parse=None,
    require_complete: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Pure-Python core analysis pipeline (also directly callable by synthetic unit tests)."""
    comp = check_completeness(raw_df, drugs_order)
    if require_complete and not comp["complete"]:
        raise ValueError(
            f"Incomplete or malformed generation set: present={comp['unique_present_in_grid']}/"
            f"{comp['expected_generations']}, missing={comp['n_missing']}, extra={comp['n_extra']}, "
            f"dups={comp['n_duplicate_keys']}"
        )

    universe_set = {g.upper() for g in universe}
    truth_map = build_drug_truth_map(truth_df, universe_set=universe_set)
    missing_truth = [d for d in drugs_order if d not in truth_map]
    assert not missing_truth, f"Missing measured truth for drugs: {missing_truth}"

    # Score Baseline G for every drug
    u_g, d_g, pos_g = build_baseline_g(delta_map, universe)
    g_rows = []
    for drug in drugs_order:
        sc = score_gene_lists(u_g, d_g, pos_g, truth_map[drug])
        g_rows.append({"arm": "G", "tahoe_drug": drug, **sc})
    g_df = pd.DataFrame(g_rows).set_index("tahoe_drug")

    # Score every generation row
    gen_records = []
    parsed_cache: dict[tuple[str, str], list[tuple[list[str], list[str]]]] = {}
    for row in raw_df.itertuples(index=False):
        arm = str(row.arm).strip()
        drug = str(row.tahoe_drug).strip()
        up, dn, pos_map = parse_with_positions(row.raw_text, frozen_parse=frozen_parse)
        sc = score_gene_lists(up, dn, pos_map, truth_map[drug])
        if sc["scorable"]:
            parsed_cache.setdefault((arm, drug), []).append((up[:K_TOP], dn[:K_TOP]))
        rec = {
            "arm": arm,
            "profile_idx": int(row.profile_idx),
            "tahoe_drug": drug,
            "gdsc_drug_id": int(getattr(row, "gdsc_drug_id", -1)),
            "panel_drug_name": str(getattr(row, "panel_drug_name", drug)),
            "rep": int(row.rep),
            "seed": int(getattr(row, "seed", -1)),
            "new_tokens": int(getattr(row, "new_tokens", -1)),
            "finished_eos": int(getattr(row, "finished_eos", -1)),
            "finite_ok": int(getattr(row, "finite_ok", 1)),
            **sc,
        }
        gen_records.append(rec)
    per_gen = pd.DataFrame(gen_records)

    # Aggregate per (arm, drug) — mean over scored generations
    per_drug_rows = []
    for drug in drugs_order:
        tr = truth_map[drug]
        row_out = {
            "tahoe_drug": drug,
            "n_truth_genes": len(tr.lfc_map),
            "n_sig_up_total": tr.n_sig_up_total,
            "n_sig_dn_total": tr.n_sig_dn_total,
            "m3_eligible": tr.m3_eligible,
            "meas_frac_pos": tr.frac_meas_pos,
            "meas_frac_neg": tr.frac_meas_neg,
            "expected_random_M1": 0.5 * (tr.frac_meas_pos + tr.frac_meas_neg),
            "G_M1": float(g_df.loc[drug, "M1"]),
            "G_M2": float(g_df.loc[drug, "M2"]),
            "G_M3": float(g_df.loc[drug, "M3"]),
        }
        for arm in EXPECTED_ARMS:
            sub = per_gen[(per_gen["arm"] == arm) & (per_gen["tahoe_drug"] == drug)]
            sc_sub = sub[sub["scorable"]]
            n_tot = len(sub)
            n_sc = len(sc_sub)
            row_out[f"{arm}_n_gens"] = int(n_tot)
            row_out[f"{arm}_n_scored"] = int(n_sc)
            for metric in ("M1", "M2", "M3"):
                vals = sc_sub[metric].to_numpy(dtype=np.float64)
                vals = vals[np.isfinite(vals)]
                row_out[f"{arm}_{metric}"] = float(vals.mean()) if len(vals) > 0 else float("nan")
                row_out[f"{arm}_{metric}_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else float("nan")
            # Within-(arm, drug) repeat top-100 Jaccard
            lists = parsed_cache.get((arm, drug), [])
            if len(lists) >= 2:
                js = []
                for (u1, d1), (u2, d2) in itertools.combinations(lists, 2):
                    js.append(jaccard(set(u1), set(u2)))
                    js.append(jaccard(set(d1), set(d2)))
                row_out[f"{arm}_within_jaccard"] = float(np.nanmean(js))
            else:
                row_out[f"{arm}_within_jaccard"] = float("nan")
        row_out["diff_V_M1"] = row_out["T_M1"] - row_out["G_M1"]
        row_out["diff_C1_M1"] = row_out["M_M1"] - row_out["D_M1"]
        row_out["diff_C2_M1"] = row_out["T_M1"] - row_out["M_M1"]
        per_drug_rows.append(row_out)

    per_drug = pd.DataFrame(per_drug_rows)

    # Primary & validity tests on M1 (§5), in canonical alphabetical drug order
    test_v = sign_flip_permutation_test(per_drug["diff_V_M1"].to_numpy(), seed=SEED_V)
    test_v["passes"] = bool(
        np.isfinite(test_v["delta"]) and test_v["delta"] > 0.0 and test_v["p_one_sided"] < 0.05
    )

    test_c1 = sign_flip_permutation_test(per_drug["diff_C1_M1"].to_numpy(), seed=SEED_C1)
    test_c2 = sign_flip_permutation_test(per_drug["diff_C2_M1"].to_numpy(), seed=SEED_C2)
    holm_ps = holm_adjust([test_c1["p_one_sided"], test_c2["p_one_sided"]])
    test_c1["p_holm"] = float(holm_ps[0])
    test_c2["p_holm"] = float(holm_ps[1])
    test_c1["supported"] = bool(
        np.isfinite(test_c1["delta"]) and test_c1["delta"] > 0.0 and test_c1["p_holm"] < 0.05
    )
    test_c2["supported"] = bool(
        np.isfinite(test_c2["delta"]) and test_c2["delta"] > 0.0 and test_c2["p_holm"] < 0.05
    )
    test_c1["negligible_practical_size"] = bool(
        np.isfinite(test_c1["delta"]) and abs(test_c1["delta"]) < PRACTICAL_MIN_DELTA
    )
    test_c2["negligible_practical_size"] = bool(
        np.isfinite(test_c2["delta"]) and abs(test_c2["delta"]) < PRACTICAL_MIN_DELTA
    )

    interp = interpret_section6(
        v_passes=test_v["passes"],
        c1_supported=test_c1["supported"],
        c2_supported=test_c2["supported"],
        c1_delta=test_c1["delta"],
        c2_delta=test_c2["delta"],
    )

    # Descriptive summaries per arm & Baseline G
    arm_summaries = {}
    for arm in EXPECTED_ARMS:
        sub_g = per_gen[per_gen["arm"] == arm]
        fin_eos = sub_g["finished_eos"].to_numpy(dtype=np.float64)
        valid_eos = fin_eos[fin_eos >= 0]
        arm_summaries[arm] = {
            "n_generations": int(len(sub_g)),
            "n_scorable": int(sub_g["scorable"].sum()),
            "frac_scorable": float(sub_g["scorable"].mean()) if len(sub_g) else float("nan"),
            "frac_truncated": float(1.0 - valid_eos.mean()) if len(valid_eos) else float("nan"),
            "mean_n_up": float(sub_g["n_up"].mean()) if len(sub_g) else float("nan"),
            "mean_n_down": float(sub_g["n_down"].mean()) if len(sub_g) else float("nan"),
            "mean_within_jaccard": float(np.nanmean(per_drug[f"{arm}_within_jaccard"].to_numpy(dtype=np.float64))),
        }
        for metric in ("M1", "M2", "M3"):
            vals = per_drug[f"{arm}_{metric}"].to_numpy(dtype=np.float64)
            vals = vals[np.isfinite(vals)]
            arm_summaries[arm][f"{metric}_mean"] = float(vals.mean()) if len(vals) else float("nan")
            arm_summaries[arm][f"{metric}_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else float("nan")
            arm_summaries[arm][f"{metric}_median"] = float(np.median(vals)) if len(vals) else float("nan")
            arm_summaries[arm][f"{metric}_n_drugs"] = int(len(vals))

    g_summary = {}
    for metric in ("M1", "M2", "M3"):
        vals = per_drug[f"G_{metric}"].to_numpy(dtype=np.float64)
        vals = vals[np.isfinite(vals)]
        g_summary[f"{metric}_mean"] = float(vals.mean()) if len(vals) else float("nan")
        g_summary[f"{metric}_sd"] = float(vals.std(ddof=1)) if len(vals) > 1 else float("nan")
        g_summary[f"{metric}_median"] = float(np.median(vals)) if len(vals) else float("nan")
        g_summary[f"{metric}_n_drugs"] = int(len(vals))
    arm_summaries["G_baseline"] = g_summary

    # Descriptive M2 and M3 contrasts (NO hypothesis tests per §5)
    desc_contrasts = {}
    for metric in ("M2", "M3"):
        desc_contrasts[metric] = {
            "V_T_minus_G": descriptive_contrast(per_drug[f"T_{metric}"] - per_drug[f"G_{metric}"]),
            "C1_M_minus_D": descriptive_contrast(per_drug[f"M_{metric}"] - per_drug[f"D_{metric}"]),
            "C2_T_minus_M": descriptive_contrast(per_drug[f"T_{metric}"] - per_drug[f"M_{metric}"]),
        }

    dropped_m3 = per_drug.loc[~per_drug["m3_eligible"], "tahoe_drug"].tolist()

    summary = {
        "label": "EXPLORATORY (PRE-REGISTRATION III: notes/PREREG_INPUT_SHIFT.md)",
        "completeness": comp,
        "n_drugs_total": len(drugs_order),
        "drugs_dropped_from_M3": dropped_m3,
        "n_drugs_M3_eligible": int(per_drug["m3_eligible"].sum()),
        "measured_random_M1_base_rate_mean": float(per_drug["expected_random_M1"].mean()),
        "m2_sign_convention": "Spearman(-output_position, |log2FC|); +1 = strongest measured genes emitted earliest",
        "arm_summaries": arm_summaries,
        "tests_M1_primary": {
            "V_T_minus_G": test_v,
            "C1_M_minus_D": test_c1,
            "C2_T_minus_M": test_c2,
            "practical_min_delta": PRACTICAL_MIN_DELTA,
        },
        "section6_verdict": interp,
        "descriptive_contrasts_no_tests": desc_contrasts,
    }
    return per_gen, per_drug, summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Analyse completed A549 5 uM input-shift generations per PREREG_INPUT_SHIFT.md §4-6.")
    ap.add_argument("--raw", required=True, help="CSV of completed CellGemma generations (720 rows expected).")
    ap.add_argument("--truth", default=str(DEFAULT_TRUTH), help="Parquet of fetched Tahoe A549 5 uM measured DE truth.")
    ap.add_argument("--drugs-csv", default=str(DRUGS_24_PATH), help="Fixed 24-drug list CSV.")
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    ap.add_argument(
        "--allow-incomplete",
        action="store_true",
        help="Allow running if fewer than 720 generations exist (only after explicitly reporting what is missing).",
    )
    args = ap.parse_args()

    # Verify all frozen files before touching any data
    frozen_hashes = {}
    for rel, exp in EXPECTED_FROZEN_SHA256.items():
        p = ROOT / rel
        if not p.exists():
            raise FileNotFoundError(f"Missing frozen/asset file: {p}")
        got = sha256_file(p)
        assert got == exp, f"SHA-256 mismatch for {rel}: got {got}, expected {exp}"
        frozen_hashes[rel] = got

    frozen_parse = load_frozen_parse(SCORER_PATH)

    ctl = json.loads(CONTROLS_PATH.read_text(encoding="utf-8"))["tahoe"]
    universe = [g.upper() for g in ctl["genes"]]
    raw_delta = json.loads(DELTA_PATH.read_text(encoding="utf-8"))
    delta_map = {k.upper(): float(v) for k, v in raw_delta.items()}

    drugs_df = pd.read_csv(args.drugs_csv).sort_values("tahoe_drug").reset_index(drop=True)
    drugs_order = drugs_df["tahoe_drug"].astype(str).str.strip().tolist()
    assert len(drugs_order) == 24, f"Expected 24 drugs, got {len(drugs_order)}"

    raw_path = Path(args.raw)
    truth_path = Path(args.truth)
    raw_df = pd.read_csv(raw_path)
    truth_df = pd.read_parquet(truth_path)

    per_gen, per_drug, summary = run_analysis(
        raw_df=raw_df,
        truth_df=truth_df,
        delta_map=delta_map,
        universe=universe,
        drugs_order=drugs_order,
        frozen_parse=frozen_parse,
        require_complete=not args.allow_incomplete,
    )

    summary["input_sha256"] = {
        **frozen_hashes,
        "drugs_24.csv": sha256_file(Path(args.drugs_csv)),
        "raw_outputs": sha256_file(raw_path),
        "measured_truth": sha256_file(truth_path),
    }

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    per_gen_path = out_dir / "EXPLORATORY_per_generation_metrics.csv"
    per_drug_path = out_dir / "EXPLORATORY_per_drug_metrics.csv"
    summary_path = out_dir / "EXPLORATORY_summary.json"

    per_gen.to_csv(per_gen_path, index=False)
    per_drug.to_csv(per_drug_path, index=False)
    summary["output_sha256"] = {
        per_gen_path.name: sha256_file(per_gen_path),
        per_drug_path.name: sha256_file(per_drug_path),
    }
    summary_path.write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
