# Cell sources shared by the Kaggle (primary) and Colab (fallback) notebooks.
# Platform differences are substituted via @@TOKENS@@ by build_run_notebooks.py.

PARAMS = r'''#@title Parameters {display-mode: "form"}
PLATFORM = "@@PLATFORM@@"          # "kaggle" (primary, bf16 split over 2xT4) or "colab" (fallback, 4-bit on one T4)

# ---- which stages to run (run top to bottom; leave RUN_MAIN False until the pilot diagnostics were reviewed) ----
RUN_SELFTEST     = True
RUN_PILOT        = True
RUN_DMSO_CONTROL = True    # one extra DMSO prompt per pilot line (pre-registered negative control)
RUN_MAIN         = False   # True = run the pre-registered grid (see MAIN_* below)

# ---- frozen by notes/PREREGISTRATION.md: do NOT change for real data ----
CONC_UM        = 5.0       # primary concentration (secondary 0.5 uM is a separate later pass)
TEMPERATURE    = 0.7
MAX_NEW_TOKENS = 1024
SEED           = 20261202
REPEATS        = 3         # sampled repeats per condition

# ---- pilot design: 2 lines x the first 5 drugs by run_order = 10 conditions (30 generations) ----
PILOT_LINES   = ["ACH-000456", "ACH-001307"]   # B-CPAP, 8505C
PILOT_N_DRUGS = 5

# ---- main run: tier A = run_order 1-50 (13 lines x 50 drugs = 650 conditions); 100 = tiers A+B; 158 = everything ----
MAIN_MAX_RUN_ORDER = 50
MAIN_GDSC2_ONLY    = False
MAIN_INCLUDE_DMSO  = True   # +13 DMSO control conditions in the main run
MAX_TOTAL_MINUTES  = @@MAX_MIN@@     # graceful stop (all rows flushed) when the notebook has been running this long

# ---- platform-specific ----
@@PLATFORM_PARAMS@@
'''

INPUTS = r'''#@title Locate inputs, verify hashes, import the frozen prompt builder {display-mode: "form"}
import os, sys, io, json, glob, zipfile, base64, hashlib, time, csv, re, zlib, datetime, shutil, types, random, itertools, collections
from pathlib import Path
T0 = time.time()
WORK = Path("/kaggle/working") if PLATFORM == "kaggle" else Path("/content")
WORK.mkdir(parents=True, exist_ok=True)

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def _find_unzipped():
    roots = [r for r in ["/kaggle/input", "/content", "/kaggle/working", "."] if os.path.isdir(r)]
    for root in roots:
        for dp, dn, fn in os.walk(root):
            if dp[len(root):].count(os.sep) > 6: dn[:] = []; continue
            if "drug_panel.csv" in fn and "run_cellgemma.py" in fn and os.path.isdir(os.path.join(dp, "cellgemma_inputs_tahoe_scale")):
                return dp, root
    return None, None

def _find_zip():
    for root in [r for r in ["/kaggle/input", "/content", "/kaggle/working", "."] if os.path.isdir(r)]:
        for dp, dn, fn in os.walk(root):
            if dp[len(root):].count(os.sep) > 6: dn[:] = []; continue
            for f in fn:
                if f.lower() == "run_bundle.zip": return os.path.join(dp, f)
    return None

BUNDLE, how = None, ""
d, root = _find_unzipped()
if d: BUNDLE, how = d, f"attached/unzipped bundle under {root}"
if BUNDLE is None:
    z = _find_zip()
    if z:
        zipfile.ZipFile(z).extractall(WORK / "bundle_from_zip"); BUNDLE, _ = _find_unzipped()
        how = f"extracted {z}"
if BUNDLE is None:
    zb = base64.b64decode(EMBEDDED_ZIP_B64)
    assert hashlib.sha256(zb).hexdigest() == EMBEDDED_ZIP_SHA256, "embedded bundle is corrupted (re-import the notebook)"
    zipfile.ZipFile(io.BytesIO(zb)).extractall(WORK / "bundle_embedded"); BUNDLE, _ = _find_unzipped()
    how = "embedded copy inside this notebook (no dataset attached)"
assert BUNDLE, "could not locate or extract the run bundle"
BUNDLE = Path(BUNDLE)
print("bundle:", BUNDLE, "<-", how)

bad = []
for rel, exp in EXPECTED_SHA256.items():
    p = BUNDLE / rel
    got = sha256_file(p) if p.exists() else "MISSING"
    if got != exp: bad.append((rel, got[:12], exp[:12]))
print("hash check vs frozen manifest in notes/PREREGISTRATION.md:", "OK (%d files)" % len(EXPECTED_SHA256) if not bad else f"MISMATCH {bad}")
assert not bad, "bundle differs from the pre-registered frozen artifacts; do not run"

sys.path.insert(0, str(BUNDLE))
import run_cellgemma as rc          # the frozen prompt builder / parser (hash-checked above)
assert rc.PREAMBLE.startswith("Examine how the single-cell sample, captured in 'Source:'")
import numpy as np, pandas as pd
PANEL_CSV, INPUT_DIR = str(BUNDLE / "drug_panel.csv"), str(BUNDLE / "cellgemma_inputs_tahoe_scale")

def _conds(max_run_order, gdsc2_only, controls):
    a = types.SimpleNamespace(panel=PANEL_CSV, inputs=INPUT_DIR, max_run_order=max_run_order, gdsc2_only=gdsc2_only, controls=controls, lines="")
    return rc.load_conditions(a)

ALL_CONDS = _conds(10**6, False, False)
LINES = {ln["model_id"]: ln for ln, _ in ALL_CONDS}
PANEL = pd.read_csv(PANEL_CSV).sort_values("run_order")
pilot_ids = [str(x) for x in PANEL.head(PILOT_N_DRUGS).gdsc_drug_id]
PILOT_CONDS = [(ln, dr) for ln, dr in ALL_CONDS if ln["model_id"] in PILOT_LINES and dr["drug_id"] in pilot_ids]
DMSO = dict(drug_id="CTRL_DMSO", drug_name="DMSO", smiles="CS(C)=O")
PILOT_CTRL = [(LINES[m], DMSO) for m in PILOT_LINES]
MAIN_CONDS = _conds(MAIN_MAX_RUN_ORDER, MAIN_GDSC2_ONLY, MAIN_INCLUDE_DMSO)
print(f"lines: {len(LINES)} | panel drugs: {len(PANEL)} | all conditions: {len(ALL_CONDS)} | pilot: {len(PILOT_CONDS)} (+{len(PILOT_CTRL)} DMSO) | main (as set): {len(MAIN_CONDS)} conditions x {REPEATS} reps")
'''

IO = r'''#@title Checkpointing / resume helpers {display-mode: "form"}
OUT_CSV  = str(WORK / "cellgemma_raw_outputs.csv")
STATE_JSON = str(WORK / "run_state.json")
FIELDS_X = rc.FIELDS + ["finite_ok", "agg_tok_per_s", "steps_per_s", "peak_mem_gb", "platform", "compute", "libs", "error"]
LIBS = ""

def _key(r): return (r["model_id"], r["drug_id"], f"{float(r['conc_uM']):g}", str(r["rep"]))

def import_previous_outputs():
    """Merge any earlier cellgemma_raw_outputs*.csv found under /kaggle/input (previous notebook version attached as input)
    or in the Drive folder (Colab) into OUT_CSV; rows already present are kept; duplicates (same key) are dropped."""
    cands = []
    for root in [r for r in ["/kaggle/input", DRIVE_DIR if "DRIVE_DIR" in globals() and DRIVE_DIR else ""] if r and os.path.isdir(r)]:
        for dp, dn, fn in os.walk(root):
            if dp[len(root):].count(os.sep) > 8: dn[:] = []; continue
            cands += [os.path.join(dp, f) for f in fn if f.startswith("cellgemma_raw_outputs") and f.endswith(".csv")]
    have = {}
    for p in ([OUT_CSV] if os.path.exists(OUT_CSV) else []) + sorted(cands):
        try:
            with open(p, newline="") as f:
                for r in csv.DictReader(f):
                    have.setdefault(_key(r), {k: r.get(k, "") for k in FIELDS_X})
        except Exception as e:
            print("[warn] could not read", p, e)
    if cands:
        tmp = OUT_CSV + ".tmp"
        with open(tmp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS_X); w.writeheader(); [w.writerow(v) for v in have.values()]
        os.replace(tmp, OUT_CSV)
    print(f"resume: {len(have)} rows already available ({len(cands)} earlier file(s) merged)")
    return len(have)

def done_set():
    s = set()
    if os.path.exists(OUT_CSV):
        with open(OUT_CSV, newline="") as f:
            for r in csv.DictReader(f): s.add(_key(r))
    return s

def checkpoint_copy():
    if PLATFORM == "colab" and "DRIVE_DIR" in globals() and DRIVE_DIR and os.path.isdir(DRIVE_DIR):
        shutil.copy2(OUT_CSV, os.path.join(DRIVE_DIR, "cellgemma_raw_outputs.csv.tmp"))
        os.replace(os.path.join(DRIVE_DIR, "cellgemma_raw_outputs.csv.tmp"), os.path.join(DRIVE_DIR, "cellgemma_raw_outputs.csv"))

def time_left_minutes(): return MAX_TOTAL_MINUTES - (time.time() - T0) / 60.0
'''

GEN = r'''#@title Generation wrapper (same sampling as run_cellgemma.py + fp16 finite-logit tripwire + timing) {display-mode: "form"}
import torch
from transformers import LogitsProcessor, LogitsProcessorList

class _FiniteTripwire(LogitsProcessor):
    """Flags NaN / +inf in the scores at every decoding step. (-inf is legitimate: top-k/top-p mask with it.)"""
    def __init__(self): self.bad = None
    def __call__(self, input_ids, scores):
        b = (torch.isnan(scores) | torch.isposinf(scores)).any()
        self.bad = b if self.bad is None else (self.bad | b)
        return scores

def _sync_all():
    for d in range(torch.cuda.device_count()): torch.cuda.synchronize(d)

def _hf_generate(prompt, n, seed, max_new_tokens, temperature):
    inputs = tok(rc.wrap_turn(prompt), return_tensors="pt", add_special_tokens=False).to(model.device)
    eot_id = tok.convert_tokens_to_ids("<turn|>")
    fin = _FiniteTripwire()
    for d in range(torch.cuda.device_count()): torch.cuda.reset_peak_memory_stats(d)
    torch.manual_seed(seed); _sync_all(); t0 = time.perf_counter()
    with torch.no_grad():
        out = model.generate(**inputs, max_new_tokens=max_new_tokens, do_sample=True, temperature=temperature,
                             num_return_sequences=n, pad_token_id=tok.pad_token_id,
                             eos_token_id=[tok.eos_token_id, eot_id], logits_processor=LogitsProcessorList([fin]))
    _sync_all(); dt = time.perf_counter() - t0
    plen = inputs["input_ids"].shape[1]
    texts, ntoks, fins = [], [], []
    for i in range(out.shape[0]):
        gen = out[i, plen:]; ids = [int(x) for x in gen if int(x) != tok.pad_token_id]
        fins.append(any(x in (tok.eos_token_id, eot_id) for x in ids)); ntoks.append(len(ids))
        texts.append(tok.decode(gen, skip_special_tokens=True).strip())
    peak = max(torch.cuda.max_memory_allocated(d) for d in range(torch.cuda.device_count())) / 1e9
    return dict(texts=texts, ntoks=ntoks, fins=fins, plen=plen, dt=dt, finite_ok=not (fin.bad is not None and bool(fin.bad.item())), peak_gb=peak)

def generate_condition(prompt, n, seed):
    """Returns (result dict, error string). On a NaN-probability error or OOM, retries reps one at a time once."""
    try:
        return _hf_generate(prompt, n, seed, MAX_NEW_TOKENS, TEMPERATURE), ""
    except Exception as e:
        msg = f"{type(e).__name__}: {str(e)[:160]}"
        print("[warn] batch failed ->", msg)
        try:
            torch.cuda.empty_cache()
            parts = [_hf_generate(prompt, 1, seed + k + 1, MAX_NEW_TOKENS, TEMPERATURE) for k in range(n)]
            return dict(texts=[p["texts"][0] for p in parts], ntoks=[p["ntoks"][0] for p in parts], fins=[p["fins"][0] for p in parts],
                        plen=parts[0]["plen"], dt=sum(p["dt"] for p in parts), finite_ok=all(p["finite_ok"] for p in parts),
                        peak_gb=max(p["peak_gb"] for p in parts)), "batch failed, ran one-by-one: " + msg
        except Exception as e2:
            return None, f"{msg} | retry failed: {type(e2).__name__}: {str(e2)[:160]}"

def run_conditions(conds, repeats, label, conc=None):
    conc = CONC_UM if conc is None else conc
    done = done_set()
    new_file = not os.path.exists(OUT_CSV)
    f = open(OUT_CSV, "a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS_X)
    if new_file: w.writeheader()
    todo_conds = [(ln, dr) for ln, dr in conds if any((ln["model_id"], dr["drug_id"], f"{conc:g}", str(r)) not in done for r in range(repeats))]
    print(f"[{label}] {len(conds)} conditions requested, {len(conds) - len(todo_conds)} already complete, {len(todo_conds)} to run")
    t_start, n_cond, secs = time.time(), 0, []
    try:
        for ci, (ln, dr) in enumerate(todo_conds):
            if time_left_minutes() < 0:
                print(f"[{label}] TIME GUARD reached ({MAX_TOTAL_MINUTES} min): stopping cleanly; re-run the notebook to resume."); break
            todo = [r for r in range(repeats) if (ln["model_id"], dr["drug_id"], f"{conc:g}", str(r)) not in done]
            prompt = rc.build_prompt(dr["drug_name"], dr["smiles"], conc, ln["source"], ln["mean_global"])
            seed = zlib.crc32(f"{SEED}|{ln['model_id']}|{dr['drug_id']}|{conc:g}|{todo[0]}|{len(todo)}".encode()) & 0x7FFFFFFF
            t0 = time.time(); res, err = generate_condition(prompt, len(todo), seed); wall = time.time() - t0
            if res is None:
                print(f"[{label}] FAILED {ln['cell_line']} x {dr['drug_name']}: {err}"); continue
            tot_new = sum(res["ntoks"])
            for r, text, ntok, fin_eos in zip(todo, res["texts"], res["ntoks"], res["fins"]):
                up, down = rc.parse_signed(text)
                w.writerow(dict(model_id=ln["model_id"], cell_line=ln["cell_line"], drug_id=dr["drug_id"], drug_name=dr["drug_name"],
                                conc_uM=f"{conc:g}", rep=r, seed=seed, mode=MODE_NAME, prompt_tokens=res["plen"], new_tokens=ntok,
                                finished_eos=int(fin_eos), gen_seconds_batch=round(res["dt"], 2), batch_size=len(todo), n_up=len(up), n_down=len(down),
                                raw_text=text, utc_time=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                                finite_ok=int(res["finite_ok"]), agg_tok_per_s=round(tot_new / res["dt"], 2) if res["dt"] else "",
                                steps_per_s=round(max(res["ntoks"]) / res["dt"], 2) if res["dt"] else "", peak_mem_gb=round(res["peak_gb"], 2),
                                platform=PLATFORM, compute=COMPUTE_LABEL, libs=LIBS, error=err))
                done.add((ln["model_id"], dr["drug_id"], f"{conc:g}", str(r)))
            f.flush(); os.fsync(f.fileno()); n_cond += 1; secs.append(wall)
            if n_cond % CKPT_EVERY == 0: checkpoint_copy()
            avg = sum(secs) / len(secs); left = len(todo_conds) - ci - 1
            print(f"[{label} {ci+1}/{len(todo_conds)}] {ln['cell_line']:>10} x {dr['drug_name'][:22]:<22} {len(todo)} reps {wall:5.1f}s | new tok {res['ntoks']} "
                  f"| {tot_new / res['dt']:.1f} tok/s agg | finite={res['finite_ok']} | avg {avg:.0f}s/cond, ETA {left * avg / 3600:.2f} h")
            json.dump(dict(label=label, utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), conditions_done_this_run=n_cond,
                           remaining=left, avg_s_per_condition=avg, minutes_since_start=(time.time() - T0) / 60), open(STATE_JSON, "w"))
    except KeyboardInterrupt:
        print(f"[{label}] interrupted by user: rows so far are saved.")
    finally:
        f.close(); checkpoint_copy()
    print(f"[{label}] finished this call: {n_cond} conditions in {(time.time() - t_start) / 60:.1f} min -> {OUT_CSV}")
    return n_cond
'''

TAHOE_ASSETS = r'''#@title Tahoe gene universe (public files in google/cellgemma-e4b) {display-mode: "form"}
from huggingface_hub import hf_hub_download
_TAHOE = {}
def tahoe_assets():
    if not _TAHOE:
        ctl = json.load(open(hf_hub_download(rc.MODEL_ID, "controls_sample.json")))["tahoe"]
        delta = {k.upper(): float(v) for k, v in json.load(open(hf_hub_download(rc.MODEL_ID, "decoders/tahoe/mean_delta_global.json"))).items()}
        _TAHOE.update(ctl=ctl, delta=delta, universe={g.upper() for g in ctl["genes"]})
    return _TAHOE
'''

SELFTEST_FN = r'''#@title Selftest logic {display-mode: "form"}
def check_selftest_output(text, universe):
    up, dn = rc.parse_signed(text); genes = up + dn
    frac = sum(g in universe for g in genes) / max(1, len(genes))
    ok = len(up) >= 5 and len(dn) >= 5 and frac >= 0.9
    return dict(n_up=len(up), n_down=len(dn), frac_genes_in_tahoe_universe=round(frac, 3), ok=ok)

def selftest():
    """Official-format check on the shipped A549 control cell, with the Space's own Trametinib preset."""
    a = tahoe_assets(); genes = [g.upper() for g in a["ctl"]["genes"]]
    x = np.array(a["ctl"]["cells"][0]["expression"], dtype=np.float32)
    base = np.maximum(0, x + np.array([a["delta"].get(g, 0.0) for g in genes], dtype=np.float32))
    top = lambda v: [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:1000]
    prompt = rc.build_prompt("Trametinib", "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1", 0.5, top(x), top(base))
    r1 = _hf_generate(prompt, 1, 1, 1, TEMPERATURE)                       # prefill + 1 token
    r = _hf_generate(prompt, 1, 1, 400, TEMPERATURE)
    chk = check_selftest_output(r["texts"][0], a["universe"])
    decode_s = max(r["dt"] - r1["dt"], 1e-6); steps = max(r["ntoks"][0] - 1, 1)
    print(f"prompt tokens {r['plen']} | prefill+1 tok {r1['dt']:.1f}s | {r['ntoks'][0]} new tokens in {r['dt']:.1f}s -> decode {steps / decode_s:.1f} tok/s (single sequence)")
    print(f"logits finite at every step: {r['finite_ok']} | peak GPU mem {r['peak_gb']:.1f} GB | {chk}")
    print(r["texts"][0][:300])
    open(WORK / "selftest_output.txt", "w").write(r["texts"][0])
    assert r["finite_ok"], "non-finite logits during generation"
    assert chk["ok"], "format sanity failed: check transformers version / dtype"
    print("SELFTEST OK")
'''

DIAG = r'''#@title Diagnostics (fp16/4-bit risk, repeat variability, same-list-for-every-drug, DMSO control, tokens/sec, ETA) {display-mode: "form"}
def jacc(a, b):
    a, b = set(a), set(b); u = a | b
    return len(a & b) / len(u) if u else float("nan")

def diagnose(csv_path=None, subset=None, K=100, max_pairs=2000, quiet=False):
    """subset: optional set of (model_id, drug_id) to restrict to (e.g. pilot). Heuristic thresholds below are my own engineering
    tripwires for a broken run; they are NOT from the preprint and NOT derived from S1 or GDSC. No S1/CD/P and no GDSC are computed here."""
    csv_path = csv_path or OUT_CSV
    df = pd.read_csv(csv_path, dtype={"drug_id": str, "conc_uM": str, "model_id": str}, keep_default_na=False)
    if subset is not None: df = df[[(m, d) in subset for m, d in zip(df.model_id, df.drug_id)]]
    if not len(df): print("no rows to diagnose"); return None
    P = [rc.parse_signed(t) for t in df.raw_text]
    df = df.assign(up=[p[0][:K] for p in P], dn=[p[1][:K] for p in P], full_up=[p[0] for p in P], full_dn=[p[1] for p in P])
    U = tahoe_assets()["universe"]; rng = random.Random(12345); out = {}; V = []
    def verdict(name, level, msg): V.append((name, level, msg)); out[name] = (level, msg)

    # 1 finite / errors
    nbad = int((df.finite_ok.astype(str) == "0").sum()); nerr = int((df.error.astype(str) != "").sum())
    verdict("finite_logits", "FAIL" if nbad else "PASS", f"{nbad} rows with NaN/+inf scores; {nerr} rows with a retry/error note")
    # 2 format
    scorable = ((df.n_up.astype(int) >= 20) & (df.n_down.astype(int) >= 20)).mean()
    verdict("format_scorable", "FAIL" if scorable < 0.8 else ("WARN" if scorable < 0.95 else "PASS"), f"{scorable:.1%} of generations have >=20 up and >=20 down genes (prereg minimum)")
    trunc = 1 - df.finished_eos.astype(int).mean()
    verdict("truncation", "WARN" if trunc > 0.5 else "PASS", f"{trunc:.1%} stopped at max_new_tokens instead of EOS (mean new tokens {df.new_tokens.astype(float).mean():.0f}; mean n_up {df.n_up.astype(float).mean():.0f}, n_down {df.n_down.astype(float).mean():.0f})")
    # 3 gene validity
    allg = [g for u, d in zip(df.full_up, df.full_dn) for g in u + d]
    inU = np.mean([g in U for g in allg]) if allg else 0.0
    rawtok = [t for s in df.raw_text for t in s.split() if len(t) > 1 and t[0] in "+-"]
    dup = 1 - len(allg) / max(1, len(rawtok))
    verdict("gene_symbols", "FAIL" if inU < 0.8 else ("WARN" if inU < 0.95 else "PASS"), f"{inU:.1%} of generated genes are in the Tahoe gene universe; {dup:.1%} of signed tokens were repeats/dupes")
    # 4 repeat variability
    wu, wd = [], []
    for (m, d, c), g in df.groupby(["model_id", "drug_id", "conc_uM"]):
        g = g.sort_values("rep")
        for i, j in itertools.combinations(range(len(g)), 2):
            wu.append(jacc(g.up.iloc[i], g.up.iloc[j])); wd.append(jacc(g.dn.iloc[i], g.dn.iloc[j]))
    jw = float(np.nanmean(wu + wd)) if wu else float("nan")
    lvl = "PASS" if (jw != jw) or 0.2 <= jw else "WARN"
    verdict("repeat_variability", lvl, f"mean Jaccard of top-{K} lists between repeats of the SAME condition: up {np.nanmean(wu) if wu else float('nan'):.2f}, down {np.nanmean(wd) if wd else float('nan'):.2f} "
            f"(range {np.nanmin(wu + wd) if wu else float('nan'):.2f}-{np.nanmax(wu + wd) if wu else float('nan'):.2f}; <0.2 = unstable, ~1.0 = almost deterministic)")
    # 5 same-list-for-every-drug (within line, same rep index, different drugs, DMSO excluded)
    drugs_df = df[df.drug_id != "CTRL_DMSO"]
    bu, bd = [], []
    for m, gl in drugs_df.groupby("model_id"):
        for r, gr in gl.groupby("rep"):
            rows = list(gr.itertuples()); pairs = list(itertools.combinations(range(len(rows)), 2)); rng.shuffle(pairs)
            for i, j in pairs[:max_pairs]:
                if rows[i].drug_id != rows[j].drug_id:
                    bu.append(jacc(rows[i].up, rows[j].up)); bd.append(jacc(rows[i].dn, rows[j].dn))
    jb = float(np.nanmean(bu + bd)) if bu else float("nan")
    lvl = "PASS"
    if bu and jw == jw and jw > 0.3 and jb >= 0.9 * jw: lvl = "WARN"
    verdict("drug_specificity", lvl, f"mean Jaccard between DIFFERENT drugs in the same line {jb:.2f} vs {jw:.2f} between repeats of the same drug "
            f"(WARN if between >= 0.9 x within: the model may be emitting one generic list)")
    # 6 cross-line (same drug, different lines) vs cross-drug (same line) - informational
    cl = []
    for d, gd in drugs_df.groupby("drug_id"):
        for r, gr in gd.groupby("rep"):
            rows = list(gr.itertuples())
            for i, j in itertools.islice(itertools.combinations(range(len(rows)), 2), max_pairs):
                if rows[i].model_id != rows[j].model_id:
                    cl.append(jacc(rows[i].up, rows[j].up))
    out["same_drug_across_lines_jaccard_up"] = float(np.nanmean(cl)) if cl else float("nan")
    # 7 frequent genes
    cnt = collections.Counter(g for u in drugs_df.up for g in set(u)); n = max(1, len(drugs_df))
    top10 = cnt.most_common(10); top10frac = np.mean([c / n for _, c in top10]) if top10 else 0
    verdict("generic_genes", "WARN" if top10frac > 0.9 else "PASS", f"10 most frequent up-genes appear in {top10frac:.0%} of drug generations on average: " + ", ".join(f"{g} {c/n:.0%}" for g, c in top10[:6]))
    # 8 echo of Source
    echo = [np.mean([g in set(LINES[m]["source"]) for g in (u + d)]) for m, u, d in zip(df.model_id, df.up, df.dn) if (u or d)]
    out["frac_output_genes_in_source_top1000"] = float(np.mean(echo)) if echo else float("nan")
    # 9 DMSO
    dm = df[df.drug_id == "CTRL_DMSO"]
    if len(dm) and bu:
        jd = []
        for m, gm in dm.groupby("model_id"):
            for r in gm.itertuples():
                for q in drugs_df[(drugs_df.model_id == m) & (drugs_df.rep == r.rep)].itertuples(): jd.append(jacc(r.up, q.up))
        jdm = float(np.nanmean(jd)) if jd else float("nan")
        verdict("dmso_control", "WARN" if (jw == jw and jw > 0.3 and jdm >= 0.9 * jw) else "PASS", f"mean Jaccard(DMSO, drug) {jdm:.2f} vs {jw:.2f} between repeats of the same drug and {jb:.2f} between different drugs "
                "(WARN if DMSO looks as similar to a drug as that drug's own repeats do: the drug would then have no visible effect)")
    # 10 throughput + ETA
    cond = df.drop_duplicates(["model_id", "drug_id", "conc_uM"])
    secs = cond.gen_seconds_batch.astype(float); mean_s = float(secs.mean())
    tps = pd.to_numeric(df.agg_tok_per_s, errors="coerce"); sps = pd.to_numeric(df.steps_per_s, errors="coerce")
    out["throughput"] = dict(n_conditions=len(cond), s_per_condition_mean=mean_s, s_per_condition_median=float(secs.median()), s_per_condition_p90=float(secs.quantile(0.9)),
                             agg_tok_per_s=float(tps.mean()), decode_steps_per_s=float(sps.mean()), peak_mem_gb=float(pd.to_numeric(df.peak_mem_gb, errors="coerce").max()))
    if not quiet:
        print("=" * 100); print(f"DIAGNOSTICS on {len(df)} generations / {len(cond)} conditions ({', '.join(sorted(set(df['mode'])))}; platform {', '.join(sorted(set(df.platform)))})")
        for name, level, msg in V: print(f"  [{level:4}] {name:18} {msg}")
        print(f"  [info] same drug across different lines (top-{K} up Jaccard): {out['same_drug_across_lines_jaccard_up']:.2f}; output genes that are in the line's Source top-1000: {out['frac_output_genes_in_source_top1000']:.0%}")
        t = out["throughput"]
        print(f"  [info] {t['s_per_condition_mean']:.0f} s/condition mean ({t['s_per_condition_median']:.0f} median, {t['s_per_condition_p90']:.0f} p90) | {t['decode_steps_per_s']:.1f} decode steps/s | {t['agg_tok_per_s']:.0f} tok/s aggregate | peak {t['peak_mem_gb']:.1f} GB/device")
        print("  ETA at this speed (conditions x mean seconds; excludes model load):")
        for label, N in [("tier A (50 drugs x 13 lines)", 650), ("tiers A+B (100 drugs)", 1300), ("GDSC2-only full panel (142 drugs)", 1846), ("full panel (158 drugs)", 2054)]:
            hrs = N * mean_s / 3600
            print(f"     {label:36} {N:5d} cond -> {hrs:6.1f} GPU-h -> {hrs / (11 if PLATFORM == 'kaggle' else 3):4.1f} sessions of {'11' if PLATFORM == 'kaggle' else '3'} h" + (f" | {hrs / 30:.2f} of the 30 h weekly Kaggle quota" if PLATFORM == "kaggle" else ""))
        fails = [v for v in V if v[1] == "FAIL"]; warns = [v for v in V if v[1] == "WARN"]
        print("  VERDICT:", "DO NOT RUN MAIN - fix the FAIL items first" if fails else (f"usable, but review {len(warns)} WARN item(s) before the main run" if warns else "all checks passed"))
        print("=" * 100)
    out["verdicts"] = V
    return out
'''

RUN_PILOT = r'''#@title Pilot: 10 conditions x 3 reps (+ DMSO controls), then diagnostics {display-mode: "form"}
if RUN_PILOT:
    import_previous_outputs()
    pilot = PILOT_CONDS + (PILOT_CTRL if RUN_DMSO_CONTROL else [])
    run_conditions(pilot, REPEATS, "pilot")
    PILOT_SET = {(ln["model_id"], dr["drug_id"]) for ln, dr in pilot}
    pilot_diag = diagnose(subset=PILOT_SET)
'''

RUN_MAIN = r'''#@title Main run (only if RUN_MAIN = True) {display-mode: "form"}
if RUN_MAIN:
    import_previous_outputs()
    run_conditions(MAIN_CONDS, REPEATS, "main")
    main_diag = diagnose()
else:
    print("RUN_MAIN is False: nothing to do. Review the pilot diagnostics above, then set RUN_MAIN = True.")
'''
