# Fidelity check: our local CellGemma outputs vs the official Hugging Face Space (google/cellgemma)

Written 2 Dec 2026. **Nothing here has been run against the Space** (and nothing has run on a GPU). The Space was not opened, no account used.

## What the Space can and cannot do (from its source, `notes/space_ref/engine.py`, `app.py`)
- Only the built-in control cells in `controls_sample.json`: 100 A549 cells (`tahoe`) and 100 K562 cells (`k562`); request fields: dataset, `cell_idx` 0-99, kind (drug / crispr), drug name, SMILES, concentration, gene, `max_new_tokens` (32-1024, **default 180**), `temperature` (0-1.5, **default 0.0 = greedy**, `do_sample=False`). **Thyroid lines cannot be given to it.** So the comparison below tests *the model implementation/precision*, not the thyroid inputs.
- The Space loads bf16 on CUDA (`torch.bfloat16`, `_select_device`), the same numerics as the model card. Its prompt is `<bos><|turn>user\n{PREAMBLE}\n\n{perturbation}\n\nSource: ...\n\nMean Global prediction: ...\nTarget: <turn|>\n<|turn>model\n`. **I checked that our frozen `run_cellgemma.build_prompt` produces a byte-identical prompt to the Space's for the Trametinib preset** (and the panel's 158 SMILES are already RDKit-canonical, so the Space's canonicalisation step would not change them).
- Greedy decoding (temperature 0) makes the Space output deterministic given the prompt, so a local greedy run can be compared token by token. Sampled outputs (T=0.7, our pilot) can never be compared one-to-one.

## The 3 conditions (the Space's own showcase presets, `fidelity/space_conditions.json`; prompts in `fidelity/prompts/`)
| id | Space preset (click this) | dataset | cell_idx | perturbation | prompt tokens the Space will print ("Encoding Single Cell #0 (N tokens)") |
|---|---|---|---|---|---|
| `A549_trametinib` | Trametinib | tahoe (A549) | 0 | Trametinib, 0.5 uM | **4,156** |
| `A549_dasatinib` | Dasatinib | tahoe (A549) | 0 | Dasatinib, 0.5 uM | **4,137** |
| `K562_MYC_knockdown` | Mute MYC | k562 | 0 | CRISPRi MYC | **4,484** |
Do 1-2 of them if time is short (priority: `A549_trametinib`, then `K562_MYC_knockdown`). If the Space's token count differs from the table, the prompt differs: stop and tell me.

## Steps (manual, in a browser, by Raidh; ~5 min per condition; I have NOT done them)
1. Open huggingface.co/spaces/google/cellgemma, click the preset, leave the defaults (180 new tokens, temperature 0) - or, if the UI exposes them, set exactly `max_new_tokens = 180`, `temperature = 0`. Wait for the final result.
2. Copy the **generated gene sequence in order, with its + / - signs** (the Space's raw model text, e.g. `+H1-0 +H3-3B -MDM2 ...`). Save as `fidelity/space_outputs/<id>.txt` (one file per condition). Order and signs matter; gene chips shown in a different order are not enough. If the UI only shows a re-sorted list, tell me which view you have and I will adapt.
3. Optional but best: paste the same texts into the notebook's `SPACE_TEXTS = {...}` parameter before running the Kaggle notebook, which adds teacher-forced scoring (below).

## What the notebook computes (cell "Space-fidelity", on the Kaggle GPUs, ~15-25 min extra [estimate])
For each condition: builds the Space's prompt (asserts SHA-256 and token count equal the offline build), runs **greedy** `max_new_tokens=180` with the bf16-emulated reference (when `RUN_FIDELITY`) and with the candidate, writes `space_fidelity_<mode>.json` (texts, gene lists, timings). With `SPACE_TEXTS` it also does **teacher forcing**: feeds the Space's own text after our prompt and measures how often our model's arg-max next token equals the Space's token (and mean log-prob of the Space's tokens). That metric does not cascade after the first disagreement, unlike comparing two free-running greedy lists.

## Comparison (CPU, after the run)
```
python fidelity/compare_space_vs_local.py --local space_fidelity_<mode>.json --space-dir fidelity/space_outputs --out fidelity_report.json
python fidelity/compare_space_vs_local.py --selftest      # checks the script itself
```
Per condition it reports for Space-vs-bf16-reference, Space-vs-candidate and reference-vs-candidate: identical leading signed tokens, Jaccard of signed genes (and gene-only), sign agreement on shared genes, top-10 overlap, Spearman on shared genes, RBO(p=0.9), teacher-forced top-1/top-5 agreement. Lists are truncated to the same length; a last token cut by the token cap is dropped.

**How to read it.** The local bf16-emulated reference is the right yardstick: Space (CUDA bf16) vs local bf16 shows the *irreducible* difference between two bf16 implementations/kernels (greedy can flip at near-ties). The candidate is judged against that: FAIL if its Jaccard to the Space is >0.10 below the reference's, or its teacher-forced top-1 is >5 points below; WARN for smaller gaps. **These thresholds are my heuristics, not from the preprint.** A PASS means "no detectable degradation on 3 conditions of the A549/K562 type"; it does not prove thyroid-line predictions are unaffected, and the 4-bit config in particular is described by the official guide as "intended for lightweight demos; accuracy not formally benchmarked".

## CPU evidence already in hand (no GPU, same weights)
`diag/fp16_localize.py` re-implements the 42 layers on the box from the real safetensors: the fp16+fixes simulation tracks the fp32 truth on the real thyroid pilot prompt more closely than bf16 does (see `notes/FP16_DIAGNOSIS.md`). That is numerical fidelity of the next-token distribution, not a comparison with the Space.
