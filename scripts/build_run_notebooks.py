#!/usr/bin/env python3
"""Builds run_bundle.zip (deterministic) and the notebooks:
   notebooks/cellgemma_kaggle_bf16.ipynb   (PRIMARY since Kaggle run 2, 2 Dec 2026: bf16 split over 2xT4)
   notebooks/superseded/cellgemma_kaggle_fp16.ipynb (FAILED naive fp16, kept for the record; not generated any more)
   notebooks/cellgemma_colab_4bit.ipynb    (FALLBACK: Colab free T4, 4-bit)
Both import the frozen prompt builder from the bundled run_cellgemma.py (hash-checked against notes/PREREGISTRATION.md)."""
import base64, hashlib, json, re, zipfile, sys, os
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import nb_cells_common as C
import nb_cells_t4 as T4

ROOT = Path("/workspace/cellgemma-thyroid")
NB = ROOT / "notebooks"
INPUTS = sorted((ROOT / "data/processed/cellgemma_inputs_tahoe_scale").glob("ACH-*.json"))
assert len(INPUTS) == 13

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

# ---- frozen manifest from the preregistration ----
manifest = {}
for line in (ROOT / "notes/PREREGISTRATION.md").read_text().splitlines():
    m = re.match(r"^([0-9a-f]{64})  (\S+)$", line.strip())
    if m: manifest[m.group(2)] = m.group(1)
src_files = {"run_cellgemma.py": ROOT / "notebooks/run_cellgemma.py", "drug_panel.csv": ROOT / "drug_panel.csv"}
for p in INPUTS: src_files[f"cellgemma_inputs_tahoe_scale/{p.name}"] = p
man_keys = {"run_cellgemma.py": "notebooks/run_cellgemma.py", "drug_panel.csv": "drug_panel.csv"}
for p in INPUTS: man_keys[f"cellgemma_inputs_tahoe_scale/{p.name}"] = f"data/processed/cellgemma_inputs_tahoe_scale/{p.name}"
EXPECTED = {}
for rel, p in src_files.items():
    exp = manifest[man_keys[rel]]
    assert sha(p) == exp, f"{rel} differs from the frozen manifest"
    EXPECTED[rel] = exp
print("all", len(EXPECTED), "bundle files match the frozen manifest in PREREGISTRATION.md")

# ---- deterministic zip ----
README = """run_bundle (CellGemma thyroid project) - inputs for the generation notebooks.
Contents: run_cellgemma.py (frozen prompt builder/parser, SHA-256 in notes/PREREGISTRATION.md), drug_panel.csv (158 drugs),
cellgemma_inputs_tahoe_scale/ (13 thyroid lines: Source + Mean Global gene lists), MANIFEST.sha256.
Generation only: no GDSC response values and no model outputs are in this bundle.
"""
manifest_txt = "".join(f"{h}  {rel}\n" for rel, h in sorted(EXPECTED.items()))
zpath = ROOT / "run_bundle.zip"
with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    def add(name, data):
        zi = zipfile.ZipInfo(f"run_bundle/{name}", date_time=(2026, 12, 2, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; zi.external_attr = 0o644 << 16
        z.writestr(zi, data)
    for rel in sorted(src_files): add(rel, src_files[rel].read_bytes())
    add("MANIFEST.sha256", manifest_txt); add("README_BUNDLE.txt", README)
ZB = zpath.read_bytes(); ZSHA = hashlib.sha256(ZB).hexdigest()
print("run_bundle.zip", len(ZB), "bytes sha256", ZSHA)
b64 = base64.b64encode(ZB).decode()
b64_wrapped = "\n".join(b64[i:i + 120] for i in range(0, len(b64), 120))

EMBED = ('#@title Embedded copy of run_bundle.zip (used only if no Dataset/zip is found) {display-mode: "form"}\n'
         f'EMBEDDED_ZIP_SHA256 = "{ZSHA}"\n'
         "EXPECTED_SHA256 = " + json.dumps(EXPECTED, indent=1) + "\n"
         'EMBEDDED_ZIP_B64 = """\n' + b64_wrapped + '\n"""\n')

def md(text): return dict(cell_type="markdown", metadata={}, source=text.splitlines(True))
def code(src, tags=(), hidden=False):
    meta = {"tags": list(tags)}
    if hidden: meta.update({"jupyter": {"source_hidden": True}, "cellView": "form"})
    return dict(cell_type="code", metadata=meta, execution_count=None, outputs=[], source=src.splitlines(True))

def sub(s, **kw):
    for k, v in kw.items(): s = s.replace(f"@@{k}@@", v)
    return s

# ---------------- platform pieces ----------------
KAGGLE_PARAMS = '''MODE_NAME     = "fp16-2gpu"
COMPUTE_LABEL = "fp16 weights+compute, layers split over 2 GPUs (device_map=auto, 13GiB cap each)"
CKPT_EVERY    = 1          # rows are flushed to /kaggle/working after every condition
DRIVE_DIR     = None'''
COLAB_PARAMS = '''COMPUTE_DTYPE = "bfloat16"   # bnb_4bit_compute_dtype. The inference guide uses bfloat16; the T4 has no native bf16 (emulated, slower).
                             # DO NOT switch to "float16": plain fp16 overflows for this model (NaN at layer 0 on a T4, notes/FP16_DIAGNOSIS.md); the fixes live in the Kaggle notebook only.
USE_DRIVE     = True         # save checkpoints to Google Drive/cellgemma_thyroid so a disconnect loses nothing
MODE_NAME     = "4bit-nf4-" + COMPUTE_DTYPE
COMPUTE_LABEL = "bitsandbytes nf4 + double quant, compute " + COMPUTE_DTYPE + ", one T4"
CKPT_EVERY    = 2'''

INSTALL = '''#@title Install (about 1-3 min) {display-mode: "form"}
import os
os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")
import subprocess, sys
def _pip(*pkgs):
    r = subprocess.run([sys.executable, "-m", "pip", "install", "-q", "-U", *pkgs], capture_output=True, text=True)
    print((r.stdout + r.stderr)[-1200:])
    if r.returncode: raise SystemExit("pip install failed")
_pip("transformers>=5.20", "accelerate", "safetensors", "huggingface_hub"@@EXTRA@@)
import importlib.metadata as md
from packaging.version import Version
for p in ["transformers", "accelerate", "huggingface_hub", "torch"@@EXTRA_V@@]: print(f"{p:18} {md.version(p)}")
assert Version(md.version("transformers")) >= Version("5.20"), "transformers too old for Gemma 4"
if "transformers" in sys.modules and Version(sys.modules["transformers"].__version__) < Version("5.20"):
    raise SystemExit("An old transformers was already imported: use Run > Restart session, then run from the top again (the install is kept).")
'''

ENV_KAGGLE = '''#@title GPU check {display-mode: "form"}
import os
os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")
import torch
n = torch.cuda.device_count(); print("torch", torch.__version__, "| CUDA available:", torch.cuda.is_available(), "| GPUs:", n)
for i in range(n):
    p = torch.cuda.get_device_properties(i); print(f"  cuda:{i} {p.name} {p.total_memory / 2**30:.1f} GiB cc{p.major}.{p.minor}")
if n < 2:
    raise SystemExit("Need 2 GPUs. In the right panel: Session options > Accelerator > GPU T4 x2, then run again (the session restarts).")
if not all("T4" in torch.cuda.get_device_properties(i).name for i in range(n)):
    print("[note] not T4s; bf16 split still works, but timing numbers will differ from the plan.")
import inspect
_bf16_fn = torch.cuda.is_bf16_supported
_emu = _bf16_fn()
_native = _bf16_fn(including_emulation=False) if "including_emulation" in inspect.signature(_bf16_fn).parameters else None
ccs = [f"{torch.cuda.get_device_properties(i).major}.{torch.cuda.get_device_properties(i).minor}" for i in range(n)]
if _native is False or any(float(c) < 8.0 for c in ccs):
    print(f"bf16: native=False, is_bf16_supported()={_emu} (True includes emulation on PyTorch 2.x). T4 is sm75 / cc {ccs}; native bf16 starts at Ampere (cc 8.0). PyTorch will emulate bf16. Numerics are still bfloat16 — that is the intended primary precision. Do not read this line as 'the GPU has native bf16'.")
else:
    print(f"bf16: native={_native}, is_bf16_supported()={_emu}, compute capability {ccs}")
'''
ENV_COLAB = '''#@title GPU check {display-mode: "form"}
import os
os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")
import torch
n = torch.cuda.device_count(); print("torch", torch.__version__, "| CUDA available:", torch.cuda.is_available(), "| GPUs:", n)
if n < 1: raise SystemExit("No GPU: Runtime > Change runtime type > T4 GPU, then run again.")
for i in range(n):
    p = torch.cuda.get_device_properties(i); print(f"  cuda:{i} {p.name} {p.total_memory / 2**30:.1f} GiB cc{p.major}.{p.minor}")
'''
DRIVE_CELL = '''#@title Google Drive checkpoint folder {display-mode: "form"}
DRIVE_DIR = None
if USE_DRIVE:
    try:
        from google.colab import drive
        drive.mount("/content/drive")
        DRIVE_DIR = "/content/drive/MyDrive/cellgemma_thyroid"; os.makedirs(DRIVE_DIR, exist_ok=True)
        print("checkpoints ->", DRIVE_DIR)
    except Exception as e:
        print("[warn] Drive not mounted; outputs stay in /content only (download them before the session ends):", e)
'''
MODEL_KAGGLE = '''#@title Load CellGemma in fp16 split over both T4s (downloads ~16 GB from Hugging Face; no token needed) {display-mode: "form"}
import torch, transformers, collections
t0 = time.time()
tok, model = rc.load_model("fp16-2gpu")        # fp16, device_map="auto", max_memory 13GiB per GPU
print(f"loaded in {time.time() - t0:.0f}s | dtype {next(model.parameters()).dtype}")
dm = getattr(model, "hf_device_map", {}); print("layers per device:", dict(collections.Counter(str(v) for v in dm.values())))
assert not any(str(v) in ("cpu", "disk") for v in dm.values()), "weights were offloaded to CPU/disk: far too slow; check the accelerator is GPU T4 x2"
for i in range(torch.cuda.device_count()): print(f"  cuda:{i} allocated {torch.cuda.memory_allocated(i) / 2**30:.1f} GiB")
LIBS = f"transformers {transformers.__version__}; torch {torch.__version__}"
'''
MODEL_COLAB = '''#@title Load CellGemma in 4-bit (downloads ~16 GB then quantises on the fly; no token needed) {display-mode: "form"}
import torch, transformers, collections
from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig
t0 = time.time(); cdt = getattr(torch, COMPUTE_DTYPE)
q = BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_quant_type="nf4", bnb_4bit_compute_dtype=cdt, bnb_4bit_use_double_quant=True)
tok = AutoTokenizer.from_pretrained(rc.MODEL_ID)
try:
    model = AutoModelForCausalLM.from_pretrained(rc.MODEL_ID, quantization_config=q, device_map={"": 0}, dtype=cdt, low_cpu_mem_usage=True).eval()
except TypeError:
    model = AutoModelForCausalLM.from_pretrained(rc.MODEL_ID, quantization_config=q, device_map={"": 0}, torch_dtype=cdt, low_cpu_mem_usage=True).eval()
print(f"loaded in {time.time() - t0:.0f}s | GPU memory {torch.cuda.memory_allocated(0) / 2**30:.1f} GiB")
LIBS = f"transformers {transformers.__version__}; torch {torch.__version__}; bitsandbytes {__import__('importlib.metadata').metadata.version('bitsandbytes')}"
'''
PREFLIGHT = '''#@title Preflight on a REAL ~4.1k-token prompt: finite logits + fp16 headroom of the residual stream {display-mode: "form"}
def preflight_full_prompt():
    ln, dr = PILOT_CONDS[0]
    prompt = rc.build_prompt(dr["drug_name"], dr["smiles"], CONC_UM, ln["source"], ln["mean_global"])
    ids = tok(rc.wrap_turn(prompt), return_tensors="pt", add_special_tokens=False).to(model.device)
    with torch.no_grad():
        try: out = model(**ids, output_hidden_states=True, use_cache=False, logits_to_keep=1)
        except TypeError: out = model(**ids, output_hidden_states=True, use_cache=False)
    lg = out.logits[:, -1, :].float()
    mx = [float(h.float().abs().max()) for h in out.hidden_states]; allfin = all(bool(torch.isfinite(h).all()) for h in out.hidden_states)
    k = int(np.argmax(mx)); frac = mx[k] / 65504.0
    print(f"prompt tokens {ids['input_ids'].shape[1]} | last-position logits finite: {bool(torch.isfinite(lg).all())} (min {lg.min():.1f}, max {lg.max():.1f}) | all hidden states finite: {allfin}")
    print(f"max |hidden| = {mx[k]:.0f} at layer-output {k} = {frac:.1%} of the fp16 maximum (65504). Heuristic: WARN above 50%.")
    del out; torch.cuda.empty_cache()
    if not (bool(torch.isfinite(lg).all()) and allfin):
        raise SystemExit("NON-FINITE activations/logits: fp16 overflow. Do not run. " + ("Fallback: Colab 4-bit notebook, or a bf16 GPU." if PLATFORM == "kaggle" else "Keep COMPUTE_DTYPE='bfloat16' (float16 overflows for this model, notes/FP16_DIAGNOSIS.md) or use a bf16 GPU."))
    if frac > 0.5: print("[WARN] less than 2x fp16 headroom: outputs may be unreliable on longer prompts; check the pilot diagnostics closely.")
preflight_full_prompt()
'''
RUN_SELF = '''#@title Run selftest {display-mode: "form"}
if RUN_SELFTEST: selftest()
'''
FINAL = '''#@title Save / download {display-mode: "form"}
for p in [OUT_CSV, STATE_JSON, str(WORK / "selftest_output.txt")]:
    if os.path.exists(p): print(f"{p}  {os.path.getsize(p) / 1e6:.2f} MB")
n_rows = sum(1 for _ in open(OUT_CSV, newline="")) - 1 if os.path.exists(OUT_CSV) else 0
print("rows (generations) in raw output CSV:", n_rows, "| elapsed minutes:", round((time.time() - T0) / 60, 1))
@@FINAL_PLATFORM@@
'''
FINAL_KAGGLE = '''print("Kaggle: after Save & Run All the CSV is under the version's Output tab (/kaggle/working). In an interactive session, download it from the right panel (Output > cellgemma_raw_outputs.csv) BEFORE stopping the session.")'''
FINAL_COLAB = '''try:
    from google.colab import files; files.download(OUT_CSV)
except Exception as e: print("download manually from the Files panel:", OUT_CSV, e)'''

MD_KAGGLE = """# CellGemma on thyroid lines: Kaggle 2xT4 (fp16) - PRIMARY route

**Generation only.** This notebook produces raw CellGemma outputs (`+GENE/-GENE` lists). It does **not** score them and does **not** touch GDSC responses (see `notes/PREREGISTRATION.md`).

**Before running (right-hand panel):**
1. *Session options* > **Accelerator: GPU T4 x2** (the GPU check cell refuses anything else).
2. *Session options* > **Internet: On** (needs the phone-verified account; used for pip and the ~16 GB model download from Hugging Face - no token needed).
3. *Input* > **+ Add Input** > attach the Dataset that contains `run_bundle.zip` (optional: if none is attached, the same files embedded in this notebook are used).

**Stages** (top to bottom): install -> GPU check -> inputs + hash check -> load model -> fp16 preflight on a real 4.1k-token prompt -> selftest -> **pilot** (10 conditions x 3 repeats + 2 DMSO controls) -> diagnostics -> *(only if `RUN_MAIN=True`)* main run.

A quick run (`RUN_MAIN=False`) is the pilot. For the main run use **Save Version > Save & Run All (Commit)** so it runs in the background (an interactive session ends when the browser closes). The run stops itself after `MAX_TOTAL_MINUTES` and all finished rows are in the output CSV; to resume, attach the previous version's **output** via *Add Input* and run again - finished conditions are skipped.
"""
MD_COLAB = """# CellGemma on thyroid lines: Colab free T4 (4-bit) - FALLBACK route

Use only if Kaggle is unavailable (quota used up / session problems). **Generation only**: no scoring, no GDSC (see `notes/PREREGISTRATION.md`).

**Click path:** *Runtime* > *Change runtime type* > **T4 GPU** > Save; then *Runtime* > *Run all* (allow Google Drive access when asked, to keep checkpoints in `My Drive/cellgemma_thyroid`). Inputs: this notebook embeds `run_bundle.zip` itself, so nothing needs uploading (if you want to use your own copy, upload `run_bundle.zip` in the Files panel first).

4-bit accuracy vs bf16 is **not** benchmarked by the CellGemma authors; read the diagnostics before trusting any output. Rows are tagged `4bit-nf4-<dtype>` in the CSV `mode` column so they cannot be mixed up with fp16 rows. A Colab free session can end at any time; re-run the notebook and finished conditions are skipped (checkpoint in Drive).
"""

MD_T4 = """# CellGemma on thyroid lines: Kaggle 2xT4 - PRIMARY route (v3, bf16)

**Generation only.** Raw CellGemma outputs; no scoring, no GDSC (see `notes/PREREGISTRATION.md`). Prompt, sampling, seeds and hash checks are unchanged from the pre-registered frozen script.

**Why v3:** Kaggle run 2 (2 Dec 2026) confirmed that **bf16 across both T4s works** (reference run finished in 48 s and produced a finite greedy gene list). Plain fp16 overflowed at `model.layers.0.mlp.down_proj` (585 non-finite outputs), matching the CPU diagnosis in `notes/FP16_DIAGNOSIS.md`. The 4-bit path crashed in bitsandbytes on a quantized `lm_head` and is a **deprecated fallback only** (`lm_head` is now skipped; a 4-bit failure cannot start from the default bf16 path). T4 has no native bf16: PyTorch emulates it; numerics are still bfloat16 (the model-card dtype).

**Default:** `PRECISION = "bf16-2gpu"`. Load uses `device_map="auto"` with a 13 GiB cap per 14.6 GiB card **first** (this is what the 48 s bf16 reference in run 2 used). A complete explicit map (built from a meta-device init of the real module tree, including `per_layer_model_projection` and `per_layer_projection_norm`, which run 3 missed) is only tried if auto fails *and* both GPUs still have enough free memory. If a failed load has leaked memory, the notebook stops and asks you to **Restart session, then Run All** — it will not retry and OOM the way run 3 did.

**Before running (right panel):** Session options > **Accelerator: GPU T4 x2**; **Internet: On**; optionally attach the `run_bundle.zip` Dataset (the same files are embedded as fallback).

**Stages:** install -> GPU check -> inputs + hash check -> load bf16 model on both GPUs -> **layer-by-layer preflight** (must be finite) -> selftest -> **pilot (10 conditions x 3 reps + 2 DMSO)** -> diagnostics -> *(only if `RUN_MAIN=True`)* main. Leave `RUN_FP16_DIAGNOSTIC` and `RUN_SPACE_FIDELITY` False unless you want those extras. Copy the preflight, selftest and diagnostics/VERDICT block back if anything looks wrong.
"""

def build_t4():
    cells = [md(MD_T4)]
    cells.append(code(sub(C.PARAMS, PLATFORM="kaggle", MAX_MIN="660", PLATFORM_PARAMS=T4.PLATFORM_PARAMS), hidden=True))
    cells.append(code(sub(INSTALL, EXTRA=T4.INSTALL_EXTRA, EXTRA_V=T4.INSTALL_EXTRA), tags=["gpu_only"], hidden=True))
    cells.append(code(ENV_KAGGLE, tags=["gpu_only"], hidden=True))
    cells.append(code(EMBED, hidden=True)); cells.append(code(C.INPUTS, hidden=True)); cells.append(code(C.IO, hidden=True))
    t4_load = Path(__file__).resolve().parent.joinpath("t4_load.py").read_text()
    # drop the module docstring so the notebook cell stays a flat script
    if t4_load.startswith('"""'):
        t4_load = t4_load.split('"""', 2)[2].lstrip("\n")
    cells.append(code(T4.FIXES.replace("@@T4_LOAD@@", t4_load), hidden=True))
    spec = json.loads((ROOT / "fidelity/space_conditions.json").read_text())
    sp_src = re.sub(r'^""".*?"""\n', "", (ROOT / "fidelity/space_prompt.py").read_text(), flags=re.S)
    cells.append(code(T4.SPACE_DEFS.replace("__SPACE_PROMPT_SRC__", sp_src).replace("__SPACE_SPEC__", repr(json.dumps(spec))), hidden=True))
    cells.append(code(C.TAHOE_ASSETS, hidden=True))
    cells.append(code(C.GEN, tags=["needs_torch"], hidden=True))
    cells.append(code(T4.FP16_DIAG, tags=["gpu_only"], hidden=True))
    cells.append(code(T4.REFERENCE, tags=["gpu_only"], hidden=True))
    cells.append(code(T4.MODEL, tags=["gpu_only"], hidden=True))
    cells.append(code(T4.PREFLIGHT, tags=["gpu_only"], hidden=True))
    cells.append(code(T4.FIDELITY, tags=["gpu_only"], hidden=True))
    cells.append(code(T4.SPACE_RUN, tags=["gpu_only"], hidden=True))
    cells.append(code(C.SELFTEST_FN, hidden=True))
    cells.append(code(RUN_SELF, tags=["gpu_only"]))
    cells.append(code(C.DIAG, hidden=True))
    cells.append(code(C.RUN_PILOT, tags=["gpu_only"]))
    cells.append(md("### Main run\nOnly after the pilot diagnostics were reviewed: set `RUN_MAIN = True` in the parameters cell (`MAIN_MAX_RUN_ORDER`: 50 = tier A, 100 = tiers A+B, 158 = all) and use Save Version > Save & Run All (Commit)."))
    cells.append(code(C.RUN_MAIN, tags=["gpu_only"]))
    cells.append(code(sub(FINAL, FINAL_PLATFORM=FINAL_KAGGLE), hidden=True))
    nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name="Python 3", language="python", name="python3"), language_info=dict(name="python")), nbformat=4, nbformat_minor=5)
    for i, c in enumerate(cells): c["id"] = f"c{i:02d}"
    return nb

def build(platform):
    k = platform == "kaggle"
    cells = [md(MD_KAGGLE if k else MD_COLAB)]
    cells.append(code(sub(C.PARAMS, PLATFORM=platform, MAX_MIN="660" if k else "600", PLATFORM_PARAMS=KAGGLE_PARAMS if k else COLAB_PARAMS), hidden=True))
    cells.append(code(sub(INSTALL, EXTRA="" if k else ', "bitsandbytes"', EXTRA_V="" if k else ', "bitsandbytes"'), tags=["gpu_only"], hidden=True))
    cells.append(code(ENV_KAGGLE if k else ENV_COLAB, tags=["gpu_only"], hidden=True))
    cells.append(code(EMBED, hidden=True))
    cells.append(code(C.INPUTS, hidden=True))
    if not k: cells.append(code(DRIVE_CELL, tags=["colab_only"], hidden=True))
    cells.append(code(C.IO, hidden=True))
    cells.append(code(MODEL_KAGGLE if k else MODEL_COLAB, tags=["gpu_only"], hidden=True))
    cells.append(code(C.TAHOE_ASSETS, hidden=True))
    cells.append(code(C.GEN, tags=["needs_torch"], hidden=True))
    cells.append(code(C.SELFTEST_FN, hidden=True))
    cells.append(code(PREFLIGHT, tags=["gpu_only"], hidden=True))
    cells.append(code(RUN_SELF, tags=["gpu_only"]))
    cells.append(code(C.DIAG, hidden=True))
    cells.append(code(C.RUN_PILOT, tags=["gpu_only"]))
    cells.append(md("### Main run\nOnly after the pilot diagnostics were reviewed: set `RUN_MAIN = True` in the parameters cell (and `MAIN_MAX_RUN_ORDER`: 50 = tier A, 100 = tiers A+B, 158 = all) and run again / commit."))
    cells.append(code(C.RUN_MAIN, tags=["gpu_only"]))
    cells.append(code(sub(FINAL, FINAL_PLATFORM=FINAL_KAGGLE if k else FINAL_COLAB), hidden=True))
    nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name="Python 3", language="python", name="python3"),
                                         language_info=dict(name="python"), accelerator="GPU" if not k else None,
                                         colab=dict(provenance=[], gpuType="T4") if not k else None),
              nbformat=4, nbformat_minor=5)
    nb["metadata"] = {a: b for a, b in nb["metadata"].items() if b is not None}
    for i, c in enumerate(cells): c["id"] = f"c{i:02d}"
    return nb

for platform, name in [("colab", "cellgemma_colab_4bit.ipynb")]:
    nb = build(platform)
    for c in nb["cells"]:
        if c["cell_type"] == "code": compile("".join(c["source"]).replace("#@title", "#"), name, "exec")
    (NB / name).write_text(json.dumps(nb, indent=1))
    print("wrote", NB / name, (NB / name).stat().st_size, "bytes")
nb = build_t4(); name = "cellgemma_kaggle_bf16.ipynb"
for c in nb["cells"]:
    if c["cell_type"] == "code": compile("".join(c["source"]).replace("#@title", "#"), name, "exec")
(NB / name).write_text(json.dumps(nb, indent=1)); print("wrote", NB / name, (NB / name).stat().st_size, "bytes")
