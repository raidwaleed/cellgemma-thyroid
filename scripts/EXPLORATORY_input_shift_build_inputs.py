#!/usr/bin/env python3
"""EXPLORATORY PRE-REGISTRATION III (notes/PREREG_INPUT_SHIFT.md):
Build the three input arms (T, M, D) and the fixed 24-drug prompt table for the A549 5 uM input-shift test.

Run from the repository root:
    .venv/bin/python -I scripts/EXPLORATORY_input_shift_build_inputs.py

Pre-committed design & implementation details (fixed before any model output exists):
  * Cell line: A549 only (DepMap ACH-000681, Cellosaurus CVCL_0023).
  * Drugs: 24 GDSC2 panel drugs in results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv at 5.0 uM.
    Where Tahoe has >1 plate (Docetaxel: plates 14 and 6), the pre-registered most-treated-cells rule selects
    plate 14 (2,292 vs 1,216 cells). Prompt Drug name and Drug SMILES come from the frozen drug_panel.csv,
    matched to Tahoe drug names by exact PubChem CID via data/seen_sets/tahoe_drug_metadata.parquet.
  * Gene ranking rule (frozen in notes/PREREGISTRATION.md §2 and scripts/step2d_build_model_inputs.py):
    top 1,000 genes in the 19,720-gene tahoe universe with value > 0; ties broken by expression desc,
    then uppercase gene symbol asc (np.lexsort((universe_symbols, -vec))).
  * Mean Global prediction: max(0.0, control + mean_delta_global) using decoders/tahoe/mean_delta_global.json
    (verified sha256 a1aede84...8407), ranked by the exact same topk rule.
  * Arms:
      T: first 10 A549 control profiles in controls_sample.json (["tahoe"]["cells"][0..9], field "expression").
      M: elementwise mean of all 100 A549 control profiles in controls_sample.json on the log1p scale.
      D: DepMap 26Q3 A549 (ModelID == "ACH-000681", IsDefaultEntryForModel == "Yes"), transformed by the
         exact code path of scripts/step2d_build_model_inputs.py:
         log2(TPM+1) -> TPM (2**x - 1) -> renormalise over the 19,720-gene tahoe universe to depth 1,543 -> log1p.
         Built once Gate G1 (DepMap 26Q3 A549 file + full-file SHA-256 verification) is supplied by Raidh.
  * Prompt dry-run verification: builds prompts with frozen notebooks/run_cellgemma.py (via modal/cellgemma_core.py
    verify_bundle + import_frozen) and, if data/cellgemma_assets/tokenizer.json is present (hash-verified), checks
    tokenisation and confirms token 0 == <bos> (id 2).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = ROOT / "data/cellgemma_assets"
OUT_DIR = ROOT / "results/EXPLORATORY_input_shift/inputs"

EXPECTED_FROZEN_SHA256 = {
    "controls_sample.json": "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935",
    "tahoe/mean_delta_global.json": "a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407",
    "tokenizer.json": "5a30584f1062c75d8817ebf2abc46f94293ecd38d0ad2de2b6a8fc9df8879bfe",
    "drug_panel.csv": "3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02",
    "run_bundle.zip": "1218abd85949863671c21a6aea44b97e4f0298ea15cd235e9e96d39fe0cf2e60",
    "notebooks/run_cellgemma.py": "82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e",
}
EXPECTED_DEPMAP_26Q3_FULL_SHA256 = "252d1fedc7014953b19ffe5d68151b4df973c8078b12c9e5ccd97e292548d177"
TAHOE_DEPTH = 1543.0
TAHOE_UNIVERSE_SIZE = 19720
DEPMAP_EXPECTED_OVERLAP = 18937
DEPMAP_META_COLS = {
    "",
    "Unnamed: 0",
    "SequencingID",
    "ModelConditionID",
    "ModelID",
    "IsDefaultEntryForMC",
    "IsDefaultEntryForModel",
    "CellLineName",
    "SangerModelID",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def topk(vec: np.ndarray, universe: list[str], k: int = 1000) -> list[str]:
    """Exact ranking rule from scripts/step2d_build_model_inputs.py:
    value descending, ties by uppercase gene symbol ascending, strictly value > 0."""
    idx = [i for i in np.lexsort((np.array(universe, dtype=object), -vec)) if vec[i] > 0][:k]
    return [universe[i] for i in idx]


def profile_stats(ctrl: np.ndarray, src: list[str], mg: list[str]) -> dict:
    s_src, s_mg = set(src), set(mg)
    return {
        "n_source": len(src),
        "n_meanglobal": len(mg),
        "jaccard_source_vs_meanglobal": float(len(s_src & s_mg) / len(s_src | s_mg)),
        "n_rank_identical_prefix": int(
            next((i for i, (a, b) in enumerate(zip(src, mg)) if a != b), min(len(src), len(mg)))
        ),
        "max_ctrl": float(ctrl.max()),
        "sum_expm1_ctrl": float(np.expm1(ctrl).sum()),
        "n_nonzero": int((ctrl > 0).sum()),
    }


def load_tahoe_assets(assets_dir: Path = ASSETS_DIR) -> tuple[dict, list[str], np.ndarray, dict[str, str]]:
    ctl_path = assets_dir / "controls_sample.json"
    delta_path = assets_dir / "tahoe/mean_delta_global.json"
    hashes = {}
    for key, p in [("controls_sample.json", ctl_path), ("tahoe/mean_delta_global.json", delta_path)]:
        if not p.exists():
            raise FileNotFoundError(f"Missing required CellGemma asset: {p}")
        got = sha256_file(p)
        exp = EXPECTED_FROZEN_SHA256[key]
        assert got == exp, f"SHA-256 mismatch for {p}: got {got}, expected {exp}"
        hashes[key] = got

    ctl = json.loads(ctl_path.read_text(encoding="utf-8"))["tahoe"]
    assert ctl["cell_line"] == "A549", f"Unexpected tahoe cell_line: {ctl['cell_line']}"
    assert ctl["cell_line_id"] == "CVCL_0023", f"Unexpected tahoe cell_line_id: {ctl['cell_line_id']}"
    assert len(ctl["cells"]) == 100, f"Expected 100 tahoe control cells, got {len(ctl['cells'])}"

    universe = [g.upper() for g in ctl["genes"]]
    assert len(universe) == TAHOE_UNIVERSE_SIZE, f"Expected {TAHOE_UNIVERSE_SIZE} genes, got {len(universe)}"
    assert len(set(universe)) == TAHOE_UNIVERSE_SIZE, "Duplicate gene symbols in tahoe universe"

    raw_delta = json.loads(delta_path.read_text(encoding="utf-8"))
    delta = {k.upper(): float(v) for k, v in raw_delta.items()}
    dvec = np.array([delta.get(g, 0.0) for g in universe], dtype=np.float64)
    return ctl, universe, dvec, hashes


def build_drugs_24(root: Path = ROOT) -> pd.DataFrame:
    """Resolve the 24 G2-matched A549 5 uM drugs to frozen drug_panel.csv names and SMILES."""
    panel_path = root / "drug_panel.csv"
    assert sha256_file(panel_path) == EXPECTED_FROZEN_SHA256["drug_panel.csv"], "drug_panel.csv hash mismatch"
    g2_path = root / "results/EXPLORATORY_input_shift/G2_A549_5uM_matched_drugs.csv"
    tdm_path = root / "data/seen_sets/tahoe_drug_metadata.parquet"

    g2 = pd.read_csv(g2_path)
    g2["drug_clean"] = g2["drug"].astype(str).str.strip()
    # Pre-registered §3 tie-breaking rule: where >1 plate exists for A549 5 uM, pick most treated cells.
    g2_sel = (
        g2.sort_values(["drug_clean", "n_cells_trt", "plate"], ascending=[True, False, True])
        .drop_duplicates(subset=["drug_clean"], keep="first")
        .sort_values("drug_clean")
        .reset_index(drop=True)
    )
    assert len(g2_sel) == 24, f"Expected 24 matched drugs, got {len(g2_sel)}"
    doc = g2_sel[g2_sel["drug_clean"] == "Docetaxel"]
    assert len(doc) == 1 and int(doc.iloc[0]["plate"]) == 14, (
        f"Expected Docetaxel plate 14 per pre-registered rule, got {doc[['drug_clean', 'plate', 'n_cells_trt']].to_dict()}"
    )

    tdm = pd.read_parquet(tdm_path)[["drug", "pubchem_cid"]].copy()
    tdm["drug_clean"] = tdm["drug"].astype(str).str.strip()
    tdm["pubchem_cid_int"] = pd.to_numeric(tdm["pubchem_cid"], errors="coerce").astype("Int64")
    tdm = tdm.drop_duplicates(subset=["drug_clean"])

    panel = pd.read_csv(panel_path)
    panel_g2 = panel[panel["gdsc_dataset"] == "GDSC2"].copy()
    panel_g2["pubchem_cid_int"] = pd.to_numeric(panel_g2["pubchem_cid"], errors="coerce").astype("Int64")

    m = g2_sel.merge(tdm[["drug_clean", "pubchem_cid_int"]], on="drug_clean", how="left")
    assert m["pubchem_cid_int"].notna().all(), "Missing PubChem CID in Tahoe drug metadata"
    m = m.merge(
        panel_g2[
            [
                "gdsc_drug_id",
                "drug_name",
                "smiles",
                "pubchem_cid_int",
                "run_order",
                "seen_tier",
                "pathway_group",
            ]
        ],
        on="pubchem_cid_int",
        how="left",
    )
    assert len(m) == 24, f"Expected 1-to-1 join of 24 drugs, got {len(m)}"
    assert m["gdsc_drug_id"].notna().all(), "Unmatched Tahoe drug against GDSC2 drug_panel.csv"
    assert m["gdsc_drug_id"].nunique() == 24, "Duplicate gdsc_drug_id after join"

    out = pd.DataFrame(
        {
            "tahoe_drug": m["drug_clean"],
            "gdsc_drug_id": m["gdsc_drug_id"].astype(int),
            "panel_drug_name": m["drug_name"].astype(str),
            "pubchem_cid": m["pubchem_cid_int"].astype(int),
            "smiles": m["smiles"].astype(str),
            "conc_uM": 5.0,
            "plate": m["plate"].astype(str).str.strip(),
            "n_cells_trt": m["n_cells_trt"].astype(int),
            "n_cells_ctrl": m["n_cells_ctrl"].astype(int),
            "shard": m["shard"].astype(str),
            "rg_first": m["rg_first"].astype(int),
            "rg_last": m["rg_last"].astype(int),
            "run_order": m["run_order"].astype(int),
            "seen_tier": m["seen_tier"].astype(str),
            "pathway_group": m["pathway_group"].astype(str),
        }
    ).sort_values("tahoe_drug").reset_index(drop=True)
    return out


def build_arm_t(ctl: dict, universe: list[str], dvec: np.ndarray) -> list[dict]:
    """Arm T: first 10 A549 profiles in controls_sample.json (indices 0..9 in file order)."""
    profiles = []
    for idx in range(10):
        cell = ctl["cells"][idx]
        ctrl = np.array(cell["expression"], dtype=np.float64)
        assert ctrl.shape == (len(universe),), f"Arm T profile {idx} shape mismatch: {ctrl.shape}"
        assert abs(float(np.expm1(ctrl).sum()) - TAHOE_DEPTH) < 0.05, (
            f"Arm T profile {idx} expm1 sum {np.expm1(ctrl).sum()} != {TAHOE_DEPTH}"
        )
        base = np.maximum(0.0, ctrl + dvec)
        src = topk(ctrl, universe, 1000)
        mg = topk(base, universe, 1000)
        profiles.append(
            {
                "arm": "T",
                "profile_idx": idx,
                "cell_id": cell["cell_id"],
                "model_id": "ACH-000681",
                "cell_line": "A549",
                "source": src,
                "mean_global": mg,
                "scale": "controls_sample.json tahoe expression (log1p depth 1543)",
                "mean_delta": "decoders/tahoe/mean_delta_global.json",
                "stats": profile_stats(ctrl, src, mg),
            }
        )
    return profiles


def build_arm_m(ctl: dict, universe: list[str], dvec: np.ndarray) -> dict:
    """Arm M: mean of all 100 shipped A549 profiles in controls_sample.json on the log1p scale."""
    exprs = np.array([c["expression"] for c in ctl["cells"]], dtype=np.float64)
    assert exprs.shape == (100, len(universe)), f"Unexpected controls shape: {exprs.shape}"
    ctrl = exprs.mean(axis=0)
    base = np.maximum(0.0, ctrl + dvec)
    src = topk(ctrl, universe, 1000)
    mg = topk(base, universe, 1000)
    return {
        "arm": "M",
        "profile_idx": 0,
        "n_profiles_averaged": 100,
        "model_id": "ACH-000681",
        "cell_line": "A549",
        "source": src,
        "mean_global": mg,
        "scale": "mean of 100 controls_sample.json tahoe profiles on log1p scale",
        "mean_delta": "decoders/tahoe/mean_delta_global.json",
        "stats": profile_stats(ctrl, src, mg),
    }


def _read_depmap_model_rows(depmap_path: Path, model_id: str) -> pd.DataFrame:
    """Stream-filter CSV header + matching ModelID rows so even the 395 MB full DepMap CSV stays low-memory."""
    kept_lines: list[str] = []
    with open(depmap_path, "r", encoding="utf-8", newline="") as fh:
        header_line = fh.readline()
        if not header_line:
            raise ValueError(f"Empty CSV: {depmap_path}")
        kept_lines.append(header_line)
        header_cols = next(csv.reader([header_line]))
        if "ModelID" not in header_cols:
            raise ValueError(f"Missing 'ModelID' column in {depmap_path}; leading cols: {header_cols[:10]}")
        mid_col = header_cols.index("ModelID")
        for line in fh:
            if model_id not in line:
                continue
            row = next(csv.reader([line]))
            if len(row) > mid_col and row[mid_col].strip() == model_id:
                kept_lines.append(line)
    if len(kept_lines) < 2:
        raise ValueError(f"ModelID {model_id!r} not found in {depmap_path}")
    return pd.read_csv(io.StringIO("".join(kept_lines)))


def build_arm_d_from_depmap(
    depmap_path: Path,
    universe: list[str],
    dvec: np.ndarray,
    model_id: str = "ACH-000681",
    cell_line: str = "A549",
    reference_gene_cols: set[str] | None = None,
    require_default_flag: bool = True,
) -> dict:
    """Build Arm D by the exact code path of scripts/step2d_build_model_inputs.py:
    log2(TPM+1) -> TPM (2**x - 1) -> renormalise over the 19,720-gene tahoe universe to depth 1,543 -> log1p."""
    df = _read_depmap_model_rows(depmap_path, model_id)
    n_rows_for_model = len(df)
    if "IsDefaultEntryForModel" in df.columns:
        flag = df["IsDefaultEntryForModel"].astype(str).str.strip()
        sub = df[flag == "Yes"]
        assert len(sub) == 1, (
            f"Expected exactly 1 row for {model_id} with IsDefaultEntryForModel == 'Yes', got {len(sub)} "
            f"(out of {n_rows_for_model} rows)"
        )
        row = sub.iloc[0]
        default_flag_used = True
    else:
        if require_default_flag:
            raise ValueError(
                f"Column 'IsDefaultEntryForModel' missing in {depmap_path}; required for Gate G1 verification"
            )
        assert len(df) == 1, f"Expected 1 row for {model_id}, got {len(df)}"
        row = df.iloc[0]
        default_flag_used = False

    raw_gene_cols = [c for c in df.columns if c not in DEPMAP_META_COLS and not str(c).startswith("Unnamed:")]
    parsed_symbols = [str(c).split(" (")[0].strip().upper() for c in raw_gene_cols]
    assert len(parsed_symbols) == len(set(parsed_symbols)), "Duplicate gene symbols after stripping ' (Entrez)' suffix"
    if reference_gene_cols is not None:
        assert set(parsed_symbols) == reference_gene_cols, (
            f"DepMap gene column mismatch vs thyroid 26Q3 table: "
            f"missing={len(reference_gene_cols - set(parsed_symbols))}, "
            f"extra={len(set(parsed_symbols) - reference_gene_cols)}"
        )

    col_idx = {g: i for i, g in enumerate(parsed_symbols)}
    uni_in = [(j, col_idx[g]) for j, g in enumerate(universe) if g in col_idx]
    if reference_gene_cols is not None:
        assert len(uni_in) == DEPMAP_EXPECTED_OVERLAP, (
            f"Expected {DEPMAP_EXPECTED_OVERLAP} overlapping genes with tahoe universe, got {len(uni_in)}"
        )

    x = row[raw_gene_cols].astype(float).to_numpy()
    assert np.isfinite(x).all(), f"Non-finite expression values in {depmap_path} for {model_id}"

    # Exact transformation from scripts/step2d_build_model_inputs.py lines 33-37
    tpm = np.zeros(len(universe), dtype=np.float64)
    for j, c in uni_in:
        tpm[j] = 2.0 ** x[c] - 1.0
    assert tpm.sum() > 0.0, "Zero total TPM over tahoe universe"
    counts = tpm / tpm.sum() * TAHOE_DEPTH
    ctrl = np.log1p(counts)
    base = np.maximum(0.0, ctrl + dvec)
    src = topk(ctrl, universe, 1000)
    mg = topk(base, universe, 1000)

    return {
        "arm": "D",
        "profile_idx": 0,
        "model_id": model_id,
        "cell_line": cell_line,
        "sequencing_id": str(row["SequencingID"]) if "SequencingID" in df.columns else "",
        "model_condition_id": str(row["ModelConditionID"]) if "ModelConditionID" in df.columns else "",
        "n_rows_for_model_in_file": int(n_rows_for_model),
        "default_flag_checked": bool(default_flag_used),
        "n_depmap_gene_cols": len(parsed_symbols),
        "n_genes_in_tahoe_universe": len(uni_in),
        "source": src,
        "mean_global": mg,
        "scale": "log1p(counts/sum*1543) on tahoe universe",
        "mean_delta": "decoders/tahoe/mean_delta_global.json",
        "stats": profile_stats(ctrl, src, mg),
    }


def verify_prompts_cpu(drugs: pd.DataFrame, built_profiles: dict[str, list[dict]], root: Path = ROOT) -> dict:
    """Verify prompt building via frozen run_cellgemma.py (hash-checked via cellgemma_core) and count tokens."""
    modal_dir = str(root / "modal")
    if modal_dir not in sys.path:
        sys.path.insert(0, modal_dir)
    import cellgemma_core as C  # noqa: E402

    with tempfile.TemporaryDirectory(prefix="cg_bundle_check_") as tmp:
        bdir = C.verify_bundle(root / "run_bundle.zip", tmp)
        rc = C.import_frozen(bdir)

        tok_path = root / "data/cellgemma_assets/tokenizer.json"
        tk = None
        if tok_path.exists():
            assert sha256_file(tok_path) == EXPECTED_FROZEN_SHA256["tokenizer.json"], "tokenizer.json hash mismatch"
            from tokenizers import Tokenizer  # noqa: E402

            tk = Tokenizer.from_file(str(tok_path))

        summary = {"frozen_run_cellgemma_verified": True, "tokenizer_checked": tk is not None, "arms": {}}
        for arm, profs in built_profiles.items():
            lens = []
            for p in profs:
                for dr in drugs.itertuples(index=False):
                    prompt = rc.build_prompt(dr.panel_drug_name, dr.smiles, dr.conc_uM, p["source"], p["mean_global"])
                    wrapped = rc.wrap_turn(prompt)
                    if tk is not None:
                        ids = tk.encode(wrapped, add_special_tokens=False).ids
                        assert ids[0] == 2, f"First token must be <bos> (2), got {ids[0]}"
                        lens.append(len(ids))
            arm_info = {"n_prompts_checked": len(profs) * len(drugs)}
            if lens:
                s = sorted(lens)
                arm_info.update(
                    prompt_tokens_min=int(s[0]),
                    prompt_tokens_median=int(s[len(s) // 2]),
                    prompt_tokens_max=int(s[-1]),
                )
            summary["arms"][arm] = arm_info
        return summary


def load_reference_thyroid_gene_cols(root: Path = ROOT) -> set[str]:
    thy_path = root / "data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv"
    cols = pd.read_csv(thy_path, nrows=0).columns.tolist()
    return {c.upper() for c in cols if c not in DEPMAP_META_COLS}


def main() -> None:
    ap = argparse.ArgumentParser(description="Build A549 5 uM input-shift profiles (Arms T, M, and D when G1 clears).")
    ap.add_argument(
        "--depmap",
        default="",
        help="Path to DepMap 26Q3 A549_26Q3.csv or OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv "
        "(auto-detected under data/depmap_26q3/ if omitted).",
    )
    ap.add_argument(
        "--source-full-sha256",
        default="",
        help="SHA-256 of the full OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv supplied by Raidh when using "
        "a subset A549_26Q3.csv; must match the recorded 26Q3 hash in notes/DATA_PROVENANCE.md.",
    )
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ctl, universe, dvec, asset_hashes = load_tahoe_assets()
    drugs = build_drugs_24()
    drugs_path = out_dir / "drugs_24.csv"
    drugs.to_csv(drugs_path, index=False)

    arm_t = build_arm_t(ctl, universe, dvec)
    arm_t_path = out_dir / "arm_T_profiles.json"
    arm_t_path.write_text(json.dumps(arm_t, indent=1) + "\n", encoding="utf-8")

    arm_m = build_arm_m(ctl, universe, dvec)
    arm_m_path = out_dir / "arm_M_profile.json"
    arm_m_path.write_text(json.dumps(arm_m, indent=1) + "\n", encoding="utf-8")

    built_profiles: dict[str, list[dict]] = {"T": arm_t, "M": [arm_m]}
    output_hashes = {
        "drugs_24.csv": sha256_file(drugs_path),
        "arm_T_profiles.json": sha256_file(arm_t_path),
        "arm_M_profile.json": sha256_file(arm_m_path),
    }

    # Resolve Gate G1 DepMap file if present
    depmap_path: Path | None = None
    if args.depmap:
        depmap_path = Path(args.depmap)
        if not depmap_path.exists():
            raise FileNotFoundError(f"--depmap file not found: {depmap_path}")
    else:
        for cand in [
            ROOT / "data/depmap_26q3/A549_26Q3.csv",
            ROOT / "data/depmap_26q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
        ]:
            if cand.exists():
                depmap_path = cand
                break

    arm_d_status: dict = {"status": "PENDING_G1", "reason": "DepMap 26Q3 A549 file not present yet"}
    if depmap_path is not None:
        depmap_sha = sha256_file(depmap_path)
        is_full_file = depmap_path.name == "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
        if is_full_file:
            if depmap_sha != EXPECTED_DEPMAP_26Q3_FULL_SHA256:
                raise SystemExit(
                    f"STOP: full DepMap 26Q3 SHA-256 mismatch!\n"
                    f"  got     : {depmap_sha}\n"
                    f"  recorded: {EXPECTED_DEPMAP_26Q3_FULL_SHA256}\n"
                    f"Record this mismatch and ask Raidh before proceeding."
                )
            full_sha_verified = True
        else:
            if args.source_full_sha256:
                got_full = args.source_full_sha256.strip().lower()
                if got_full != EXPECTED_DEPMAP_26Q3_FULL_SHA256:
                    raise SystemExit(
                        f"STOP: reported full DepMap 26Q3 SHA-256 mismatch!\n"
                        f"  reported: {got_full}\n"
                        f"  recorded: {EXPECTED_DEPMAP_26Q3_FULL_SHA256}\n"
                        f"Record this mismatch and ask Raidh before proceeding."
                    )
                full_sha_verified = True
            else:
                full_sha_verified = False

        ref_cols = load_reference_thyroid_gene_cols()
        arm_d = build_arm_d_from_depmap(
            depmap_path, universe, dvec, model_id="ACH-000681", cell_line="A549", reference_gene_cols=ref_cols
        )
        arm_d_path = out_dir / "arm_D_profile.json"
        arm_d_path.write_text(json.dumps(arm_d, indent=1) + "\n", encoding="utf-8")
        built_profiles["D"] = [arm_d]
        output_hashes["arm_D_profile.json"] = sha256_file(arm_d_path)
        arm_d_status = {
            "status": "BUILT",
            "depmap_file": str(depmap_path.relative_to(ROOT)) if depmap_path.is_relative_to(ROOT) else str(depmap_path),
            "depmap_file_sha256": depmap_sha,
            "full_26q3_sha256_verified": full_sha_verified,
            "recorded_full_26q3_sha256": EXPECTED_DEPMAP_26Q3_FULL_SHA256,
            "stats": arm_d["stats"],
        }

    prompt_check = verify_prompts_cpu(drugs, built_profiles)

    manifest = {
        "label": "EXPLORATORY (PRE-REGISTRATION III: notes/PREREG_INPUT_SHIFT.md)",
        "cell_line": "A549",
        "model_id": "ACH-000681",
        "cell_line_id": "CVCL_0023",
        "n_drugs": len(drugs),
        "conc_uM": 5.0,
        "frozen_asset_sha256": {
            **asset_hashes,
            "drug_panel.csv": EXPECTED_FROZEN_SHA256["drug_panel.csv"],
            "run_bundle.zip": EXPECTED_FROZEN_SHA256["run_bundle.zip"],
            "notebooks/run_cellgemma.py": EXPECTED_FROZEN_SHA256["notebooks/run_cellgemma.py"],
        },
        "arm_T": {
            "status": "BUILT",
            "n_profiles": len(arm_t),
            "cell_ids": [p["cell_id"] for p in arm_t],
            "mean_jaccard_source_vs_meanglobal": float(
                np.mean([p["stats"]["jaccard_source_vs_meanglobal"] for p in arm_t])
            ),
            "max_ctrl_range": [
                float(min(p["stats"]["max_ctrl"] for p in arm_t)),
                float(max(p["stats"]["max_ctrl"] for p in arm_t)),
            ],
        },
        "arm_M": {
            "status": "BUILT",
            "n_profiles_averaged": 100,
            "stats": arm_m["stats"],
        },
        "arm_D": arm_d_status,
        "prompt_check": prompt_check,
        "output_sha256": output_hashes,
    }
    manifest_path = out_dir / "inputs_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
