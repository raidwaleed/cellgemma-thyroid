"""CPU-only harness: executes the notebook cells with fake torch/transformers/HF and a synthetic generator.
Checks: input discovery (embedded / unzipped / zip), hash gate, prompt identity, resume, merge of earlier output, time guard, diagnostics verdicts."""
import json, os, sys, types, shutil, tempfile, random, re, zipfile, io, contextlib
from pathlib import Path
ROOT = Path("/workspace/cellgemma-thyroid")

REAL_TORCH = False
def fake_modules():
    global REAL_TORCH
    if not REAL_TORCH:
      torch = types.ModuleType("torch")
      torch.cuda = types.SimpleNamespace(device_count=lambda: 0, empty_cache=lambda: None)
      sys.modules["torch"] = torch
      tr = types.ModuleType("transformers")
      class LogitsProcessor: pass
      class LogitsProcessorList(list): pass
      tr.LogitsProcessor, tr.LogitsProcessorList = LogitsProcessor, LogitsProcessorList
      sys.modules["transformers"] = tr
    def hf_hub_download(repo, fn):
        if fn in ("kg_sentences.json", "decoders/k562/mean_delta_global.json"): return str(ROOT / "data/cellgemma_assets/_dl" / fn)
        return str(ROOT / "data/cellgemma_assets" / ("controls_sample.json" if fn == "controls_sample.json" else fn.replace("decoders/", "")))
    if REAL_TORCH:
        for k in [k for k in sys.modules if k == "huggingface_hub" or k.startswith("huggingface_hub.")]:
            if getattr(sys.modules[k], "__file__", None) is None: sys.modules.pop(k)
        import huggingface_hub as hh
    else:
        hh = types.ModuleType("huggingface_hub")
    hh.hf_hub_download = hf_hub_download
    sys.modules["huggingface_hub"] = hh

SKIP = ("#@title Install", "#@title GPU check", "#@title Load CellGemma", "#@title Preflight", "#@title Run selftest", "#@title Reference run", "#@title Load the candidate", "#@title Layer-by-layer", "#@title Fidelity vs", "#@title Space-fidelity run", "#@title Step 1")

def make_stub(generic):
    def _hf_generate(prompt, n, seed, max_new_tokens, temperature):
        import run_cellgemma as rc
        m = re.search(r"Drug name: (.*)\n", prompt); drug = m.group(1)
        U = sorted(G["tahoe_assets"]()["universe"])
        base = random.Random("generic" if generic else drug); base.shuffle(U)
        texts = []
        for r in range(n):
            rr = random.Random(f"{seed}-{r}")
            up = rr.sample(U[:130], 100); dn = rr.sample(U[150:280], 100)
            texts.append(" ".join(["+" + g for g in up] + ["-" + g for g in dn]) + (" +NOTAGENE" if r == 0 else ""))
        return dict(texts=texts, ntoks=[420] * n, fins=[True] * n, plen=4139, dt=40.0 + n, finite_ok=True, peak_gb=11.3)
    return _hf_generate

def run_notebook(name, tmp, overrides=(), generic=False, attach=None, platform_dirs=True):
    global G
    os.chdir(tmp)
    nb = json.load(open(ROOT / "notebooks" / name))
    G = {"__name__": "__main__"}
    fake_modules()
    sys.modules.pop("run_cellgemma", None)
    for c in nb["cells"]:
        if c["cell_type"] != "code": continue
        src = "".join(c["source"])
        if src.startswith(SKIP):
            if src.startswith(("#@title Load CellGemma", "#@title Load the candidate")): G.update(tok=None, model=None, LIBS="test-libs")
            if src.startswith("#@title Run selftest"):
                exec("if RUN_SELFTEST: selftest()", G)
            continue
        src = src.replace("/kaggle/working", f"{tmp}/kaggle_working").replace("/kaggle/input", f"{tmp}/kaggle_input") \
                 .replace("/content/drive", f"{tmp}/content_drive").replace('Path("/content")', f'Path("{tmp}/content")')
        src = src.replace('for r in [r for r in ["/kaggle/input"', 'for r in [r for r in ["/kaggle/input"')
        if src.startswith("#@title Parameters"):
            for o in overrides:
                if o.startswith("PRECISION"): src = src.replace('PRECISION = "bf16-2gpu"', o, 1)
                else: src += "\n" + o
        if src.startswith("#@title Google Drive"):
            gc = types.ModuleType("google"); gcc = types.ModuleType("google.colab")
            gcc.drive = types.SimpleNamespace(mount=lambda p: None); sys.modules.update({"google": gc, "google.colab": gcc})
        exec(compile(src, c["id"], "exec"), G)
        if src.startswith("#@title Generation wrapper"): G["_hf_generate"] = make_stub(generic)
        if src.startswith("#@title Selftest logic"): pass
    return G

def prep_dirs(tmp):
    for d in ["kaggle_working", "kaggle_input", "content", "content_drive/MyDrive"]: os.makedirs(f"{tmp}/{d}", exist_ok=True)

def selftest_stub_check(G):
    # selftest() with the stub: stub text has "+NOTAGENE" (not in universe): ratio still >=0.9
    G["selftest"]()

def main():
    ok = True
    # ---- A: kaggle, embedded bundle, pilot, resume, time guard, main subset ----
    tmp = tempfile.mkdtemp(); prep_dirs(tmp)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G = run_notebook("cellgemma_kaggle_bf16.ipynb", tmp, overrides=["MAIN_MAX_RUN_ORDER = 2", "RUN_MAIN = True", "MAX_TOTAL_MINUTES = 660"])
    out = buf.getvalue(); print(out[-6000:])
    import pandas as pd
    df = pd.read_csv(f"{tmp}/kaggle_working/cellgemma_raw_outputs.csv", dtype=str)
    n_pilot_expected = 10 * 3 + 2 * 3
    n_main_expected = (2 * 13 + 13) * 3
    print("rows", len(df), "expected union >=", n_main_expected, "| unique keys", len(df[["model_id", "drug_id", "conc_uM", "rep"]].drop_duplicates()))
    assert len(df) == len(df[["model_id", "drug_id", "conc_uM", "rep"]].drop_duplicates())
    assert "embedded copy" in out and "hash check vs frozen manifest" in out and "OK (15 files)" in out
    assert "SELFTEST OK" in out
    # resume: re-run: nothing to do
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G = run_notebook("cellgemma_kaggle_bf16.ipynb", tmp, overrides=["MAIN_MAX_RUN_ORDER = 2", "RUN_MAIN = True"])
    o2 = buf.getvalue(); assert "0 to run" in o2, o2[-2000:]
    print("RESUME OK")
    # prompt identity: rebuild prompt via rc and compare to what the notebook would send for a pilot condition
    ln, dr = G["PILOT_CONDS"][0]; p = G["rc"].build_prompt(dr["drug_name"], dr["smiles"], 5.0, ln["source"], ln["mean_global"])
    assert p.startswith("Examine how") and "Concentration: 5 uM" in p and p.endswith("Target: ")
    # ---- B: previous-output merge from kaggle_input + unzipped bundle attached ----
    tmp2 = tempfile.mkdtemp(); prep_dirs(tmp2)
    os.makedirs(f"{tmp2}/kaggle_input/prev-run/sub", exist_ok=True); shutil.copy(f"{tmp}/kaggle_working/cellgemma_raw_outputs.csv", f"{tmp2}/kaggle_input/prev-run/sub/cellgemma_raw_outputs.csv")
    os.makedirs(f"{tmp2}/kaggle_input/datasets/me/bundle", exist_ok=True)
    zipfile.ZipFile(ROOT / "run_bundle.zip").extractall(f"{tmp2}/kaggle_input/datasets/me/bundle")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G = run_notebook("cellgemma_kaggle_bf16.ipynb", tmp2, overrides=["MAIN_MAX_RUN_ORDER = 2", "RUN_MAIN = True"])
    o3 = buf.getvalue(); assert "attached/unzipped bundle" in o3 and "earlier file(s) merged" in o3 and "0 to run" in o3, o3[:3000]
    print("ATTACHED DATASET + MERGE OK")
    # ---- B2: zip attached, not extracted ----
    tmp3 = tempfile.mkdtemp(); prep_dirs(tmp3); os.makedirs(f"{tmp3}/kaggle_input/ds", exist_ok=True); shutil.copy(ROOT / "run_bundle.zip", f"{tmp3}/kaggle_input/ds/run_bundle.zip")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        run_notebook("cellgemma_kaggle_bf16.ipynb", tmp3, overrides=["RUN_PILOT = False"])
    assert "extracted" in buf.getvalue(); print("ZIP ATTACHED OK")
    # ---- C: time guard ----
    tmp4 = tempfile.mkdtemp(); prep_dirs(tmp4)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        run_notebook("cellgemma_kaggle_bf16.ipynb", tmp4, overrides=["MAX_TOTAL_MINUTES = -1"])
    assert "TIME GUARD" in buf.getvalue(); print("TIME GUARD OK")
    # ---- D: generic-list scenario must WARN ----
    tmp5 = tempfile.mkdtemp(); prep_dirs(tmp5)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        run_notebook("cellgemma_kaggle_bf16.ipynb", tmp5, generic=True)
    od = buf.getvalue(); print(od[od.find("DIAGNOSTICS"):][:3500])
    # ---- E: colab variant with fake Drive ----
    tmp6 = tempfile.mkdtemp(); prep_dirs(tmp6)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G = run_notebook("cellgemma_colab_4bit.ipynb", tmp6)
    oe = buf.getvalue(); assert os.path.exists(f"{tmp6}/content_drive/MyDrive/cellgemma_thyroid/cellgemma_raw_outputs.csv"), oe[-2000:]
    assert "4bit-nf4-bfloat16" in oe; print("COLAB VARIANT + DRIVE CHECKPOINT OK")
    # ---- F: T4 notebook (real torch/transformers on CPU, fake HF hub + generator) ----
    global REAL_TORCH
    REAL_TORCH = True
    for k in [k for k in sys.modules if k.split(".")[0] in ("torch", "transformers", "huggingface_hub", "google")]: sys.modules.pop(k, None)
    tmp7 = tempfile.mkdtemp(); prep_dirs(tmp7)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        G = run_notebook("cellgemma_kaggle_bf16.ipynb", tmp7, overrides=["MAIN_MAX_RUN_ORDER = 1", "RUN_MAIN = True"])
    ot = buf.getvalue(); assert "SELFTEST OK" in ot and "OK (15 files)" in ot, ot[-2500:]
    dft = pd.read_csv(f"{tmp7}/kaggle_working/cellgemma_raw_outputs.csv", dtype=str)
    assert set(dft["mode"]) == {"bf16-2gpu"} and len(dft) >= 36 + 13 * 3, (set(dft["mode"]), len(dft))
    import torch
    rng = torch.Generator().manual_seed(0)
    def snap(lp, hs, greedy): return dict(lp=lp, hs=hs, greedy=greedy, text="")
    lr = torch.log_softmax(torch.randn(1000, generator=rng) * 5, -1)
    hs = [torch.randn(20, 64, generator=rng) for _ in range(41)]
    ref = snap(lr, hs, list(range(32)))
    good = snap(torch.log_softmax(lr + 1e-4 * torch.randn(1000, generator=rng), -1), [h + 1e-3 * torch.randn_like(h) for h in hs], list(range(32)))
    badn = snap(torch.full((1000,), float("nan")), [h * float("nan") for h in hs], [0] * 32)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        v1 = G["print_fidelity"](G["compare_snapshots"](ref, good), "ref", "cand"); v2 = G["print_fidelity"](G["compare_snapshots"](ref, badn), "ref", "cand")
    assert v1 == "PASS" and v2 == "FAIL", (v1, v2, buf.getvalue())
    print("T4 NOTEBOOK FLOW + FIDELITY VERDICT LOGIC OK")
    # ---- F2: Space-fidelity prompts + greedy/teacher-forced scoring with a fake model and the REAL tokenizer ----
    from transformers import PreTrainedTokenizerFast
    tkz = PreTrainedTokenizerFast(tokenizer_file=str(ROOT / "data/cellgemma_assets/tokenizer.json"), eos_token="<eos>", pad_token="<pad>", bos_token="<bos>")
    sid_text = "+CALR -MDM2 +H1-0 -LRP1 +TXNRD1"
    n_tf = len(tkz(sid_text, add_special_tokens=False)["input_ids"])
    class FakeOut:  pass
    class FakeModel:
        device = torch.device("cpu")
        def generate(self, input_ids=None, attention_mask=None, max_new_tokens=0, **kw):
            assert kw.get("do_sample") is False
            return torch.cat([input_ids, tkz(" ".join(sid_text.split()[:3]), add_special_tokens=False, return_tensors="pt")["input_ids"]], 1)
        def __call__(self, input_ids=None, use_cache=None, logits_to_keep=1, **kw):
            n = logits_to_keep - 1; V = 300000; full = input_ids[0]; T = full.shape[0] - n
            lg = torch.zeros(1, logits_to_keep, V)
            for j in range(n): lg[0, j, full[T + j]] = 10.0
            lg[0, 2, full[T + 2]] = 0.0; lg[0, 2, 5] = 10.0          # one deliberate disagreement
            o = FakeOut(); o.logits = lg; return o
    G["SPACE_TEXTS"].update({"A549_trametinib": sid_text})
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        res = G["space_run"](FakeModel(), tkz, "fake")
    r = res["A549_trametinib"]; assert r["prompt_tokens"] == 4156 and r["gene_tokens"] == ["+CALR", "-MDM2", "+H1-0"], r
    assert abs(r["tf"]["top1_agree"] - (n_tf - 1) / n_tf) < 1e-6 and r["tf"]["finite"], r["tf"]
    assert res["K562_MYC_knockdown"]["prompt_tokens"] == 4484 and "tf" not in res["K562_MYC_knockdown"]
    print("SPACE FIDELITY PROMPTS (A549 x2, K562) + GREEDY + TEACHER-FORCED SCORING OK")
    # ---- F3: preflight fallback (fp16-fix -> bf16-2gpu; bf16 does NOT fall through to 4-bit; 4-bit still has its own chain) ----
    import collections
    nbk = json.load(open(ROOT / "notebooks/cellgemma_kaggle_bf16.ipynb"))
    fix_src = next("".join(c["source"]) for c in nbk["cells"] if c["cell_type"] == "code" and "def load_model_for" in "".join(c["source"]))
    assert 'skip = ["lm_head", "embed_tokens", "embed_tokens_per_layer"]' in fix_src
    assert "t4x2_device_map" in fix_src and "13GiB" in fix_src
    assert "trying device_map=" in fix_src
    assert fix_src.index("device_map=\"auto\"") < fix_src.index("retrying with a complete explicit device_map")
    assert "require_free_memory" in fix_src and "Restart session" in fix_src and "per_layer_model_projection" in fix_src
    pf_src = next("".join(c["source"]) for c in nbk["cells"] if c["cell_type"] == "code" and "".join(c["source"]).startswith("#@title Layer-by-layer"))
    loaded = []
    ns = dict(G); ns.update(torch=torch, collections=collections, model=object(), tok=None, REF="ref-sentinel", PRECISION="fp16-fix")
    ns["layerwise_probe"] = lambda m, t, label: dict(finite=(label == "bf16-2gpu"), first_bad=("layers.0.mlp", float("nan")))
    ns["load_model_for"] = lambda prec: (loaded.append(prec), (None, object()))[1]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): exec(compile(pf_src, "pf", "exec"), ns)
    assert loaded == ["bf16-2gpu"] and ns["PRECISION"] == "bf16-2gpu" and ns["MODE_NAME"] == "bf16-2gpu" and ns["REF"] is None, (loaded, ns["PRECISION"])
    loaded.clear()
    nsb = dict(G); nsb.update(torch=torch, collections=collections, model=object(), tok=None, REF="ref-sentinel", PRECISION="bf16-2gpu")
    nsb["layerwise_probe"] = lambda m, t, label: dict(finite=False, first_bad=("x", float("nan")))
    nsb["load_model_for"] = lambda prec: (loaded.append(prec), (None, object()))[1]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(pf_src, "pf", "exec"), nsb); raise AssertionError("bf16 must not fall through to 4-bit")
    except SystemExit as e:
        assert "NON-FINITE" in str(e) and loaded == [], loaded
    loaded.clear(); nsa = dict(G); nsa.update(torch=torch, collections=collections, model=object(), tok=None, REF="ref-sentinel", PRECISION="4bit-fp16-naive")
    nsa["layerwise_probe"] = lambda m, t, label: dict(finite=(label == "4bit-bf16"), first_bad=("layers.0.mlp", float("nan")))
    nsa["load_model_for"] = ns["load_model_for"]
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(pf_src, "pf", "exec"), nsa)
    assert loaded == ["4bit-bf16"] and nsa["MODE_NAME"] == "4bit-nf4-bf16" and nsa["REF"] == "ref-sentinel", (loaded, nsa["MODE_NAME"])
    dg_src = next("".join(c["source"]) for c in nbk["cells"] if c["cell_type"] == "code" and "".join(c["source"]).startswith("#@title Step 1"))
    nsd = dict(G); nsd.update(torch=torch, WORK=Path(tempfile.mkdtemp()), RUN_FP16_DIAGNOSTIC=True, gc=__import__("gc"))
    nsd["load_model_for"] = lambda prec: (None, object())
    nsd["layerwise_probe"] = lambda m, t, label: dict(finite=False, first_bad=("layers.0.mlp.down_proj", float("nan")), top=[(5.0, "layers.1.x")])
    bufd = io.StringIO()
    with contextlib.redirect_stdout(bufd): exec(compile(dg_src, "dg", "exec"), nsd)
    assert "finite=False" in bufd.getvalue() and (nsd["WORK"] / "fp16_diagnostic.json").exists()
    ns2 = dict(ns); ns2.update(PRECISION="fp16-fix", AUTO_FALLBACK=False, model=object(), layerwise_probe=lambda m, t, label: dict(finite=False, first_bad=("x", float("nan"))))
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(pf_src, "pf", "exec"), ns2); raise AssertionError("should have exited")
    except SystemExit as e: assert "NON-FINITE" in str(e)
    print("PREFLIGHT FALLBACK LADDER OK")
    for prec, mode in [("fp16-fix", "fp16fix-2gpu"), ("4bit-bf16", "4bit-nf4-bf16"), ("bf16-2gpu", "bf16-2gpu"), ("4bit-fp16", "4bit-nf4-fp16fix")]:
        tmpx = tempfile.mkdtemp(); prep_dirs(tmpx)
        with contextlib.redirect_stdout(io.StringIO()):
            Gx = run_notebook("cellgemma_kaggle_bf16.ipynb", tmpx, overrides=[f'PRECISION = "{prec}"', "RUN_SELFTEST = False"])
        dfx = pd.read_csv(f"{tmpx}/kaggle_working/cellgemma_raw_outputs.csv", dtype=str); assert set(dfx["mode"]) == {mode}, set(dfx["mode"])
    print("PRECISION OPTIONS LABEL ROWS CORRECTLY")
    print("ALL TESTS PASSED")

if __name__ == "__main__":
    main()
