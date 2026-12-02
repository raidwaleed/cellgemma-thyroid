"""Build the exact inputs for the Space-vs-local fidelity check. Run with venv_prep (has rdkit + tokenizers). No network except the free public HF repo files (already cached in data/cellgemma_assets)."""
import json, hashlib, sys, os
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "fidelity"))
import space_prompt as sp
from rdkit import Chem
from tokenizers import Tokenizer

A = ROOT / "data/cellgemma_assets"; DL = A / "_dl"
ctl = json.load(open(A / "controls_sample.json"))
delta = {"tahoe": {k.upper(): float(v) for k, v in json.load(open(A / "tahoe/mean_delta_global.json")).items()},
         "k562": {k.upper(): float(v) for k, v in json.load(open(DL / "decoders/k562/mean_delta_global.json")).items()}}
kg = json.load(open(DL / "kg_sentences.json"))
tok = Tokenizer.from_file(str(A / "tokenizer.json"))

# the Space's own showcase presets (engine.py CURATED_PRESETS), copied verbatim
CONDS = [
 dict(id="A549_trametinib", dataset="tahoe", cell_idx=0, kind="drug", drug_name="Trametinib", smiles="CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1", concentration_um=0.5, gene="", space_preset="Trametinib (A549 / tahoe)"),
 dict(id="A549_dasatinib",   dataset="tahoe", cell_idx=0, kind="drug", drug_name="Dasatinib",  smiles="Cc1nc(Nc2ncc(C(=O)Nc3c(C)cccc3Cl)s2)cc(N2CCN(CCO)CC2)n1", concentration_um=0.5, gene="", space_preset="Dasatinib (A549 / tahoe)"),
 dict(id="K562_MYC_knockdown", dataset="k562", cell_idx=0, kind="crispr", drug_name="", smiles="", concentration_um=1.0, gene="MYC", space_preset="Mute MYC (K562)"),
]
out = []
for c in CONDS:
    if c["kind"] == "drug":
        canon = Chem.MolToSmiles(Chem.MolFromSmiles(c["smiles"]), canonical=True)
        assert canon == c["smiles"], (c["id"], canon)       # so the Space's RDKit canonicalisation changes nothing
    prompt = sp.build_space_prompt(c, ctl[c["dataset"]], delta[c["dataset"]], kg)
    formatted = sp.wrap_turn(prompt)
    n_tok = len(tok.encode(formatted, add_special_tokens=False).ids)
    (ROOT / "fidelity/prompts").mkdir(exist_ok=True)
    (ROOT / f"fidelity/prompts/{c['id']}.txt").write_text(prompt)
    out.append(dict(c, prompt_sha256=hashlib.sha256(prompt.encode()).hexdigest(), prompt_chars=len(prompt), prompt_tokens=n_tok,
                    space_message_expected=f"Encoding Single Cell #{c['cell_idx']} ({n_tok:,} tokens) on ..."))
    print(c["id"], "prompt tokens", n_tok, "sha", out[-1]["prompt_sha256"][:12])
spec = dict(note="Space defaults: max_new_tokens=180, temperature=0.0 (greedy). Local side uses do_sample=False, max_new_tokens=SPACE_MAX_NEW_TOKENS (default 180), same eos ids. Built by fidelity/build_space_conditions.py from notes/space_ref/engine.py.",
            space_defaults=dict(max_new_tokens=180, temperature=0.0), conditions=out)
(ROOT / "fidelity/space_conditions.json").write_text(json.dumps(spec, indent=1))
print("wrote fidelity/space_conditions.json")
