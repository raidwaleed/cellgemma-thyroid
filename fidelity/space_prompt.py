"""Exact re-implementation of google/cellgemma's Space prompt builder (notes/space_ref/engine.py, CellGemmaEngine.prepare_cell_and_prompt).
Pure python + numpy; used by build_space_conditions.py (offline) and embedded in the Kaggle notebook (cell 'Space fidelity')."""
import json, re
import numpy as np

PREAMBLE = ("Examine how the single-cell sample, captured in 'Source:', responds "
            "transcriptionally to the perturbation under the stated experimental "
            "conditions. You are given the dataset-wide average prediction in 'Mean "
            "Global prediction:' and you need to predict the residual from that mean "
            "to the true final expression.")

def wrap_turn(prompt):
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"

def build_space_prompt(cond, controls, mean_delta, kg=None):
    """cond: dict(dataset, cell_idx, kind, drug_name, smiles, concentration_um, gene). controls = controls_sample.json[dataset]. mean_delta = {GENE: float}."""
    genes = [g.upper() for g in controls["genes"]]
    ctrl = np.array(controls["cells"][cond["cell_idx"]]["expression"], dtype=np.float32)
    mean_vec = np.array([mean_delta.get(g, 0.0) for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl + mean_vec)
    if cond["kind"] == "drug":
        safe = re.sub(r"[^A-Za-z0-9 \-()_/+]", "", cond.get("drug_name") or "Custom Compound")[:60].strip()
        # the Space canonicalises the SMILES with RDKit first; the presets used here are already RDKit-canonical (checked offline in build_space_conditions.py)
        pert = f"Drug name: {safe}\nDrug SMILES: {cond['smiles']}\nConcentration: {cond['concentration_um']} uM"
    else:
        pert = f"Gene knockdown: {kg[cond['gene'].strip().upper()].strip()}"
    def top_k(vec, k=1000):
        order = np.argsort(vec)[::-1]
        return " ".join([genes[i] for i in order if vec[i] > 0][:k])
    return f"{PREAMBLE}\n\n{pert}\n\nSource: {top_k(ctrl)}\n\nMean Global prediction: {top_k(baseline)}\nTarget: "
