"""CellGemma thyroid screen - Modal-independent core (CPU-testable).

Everything here is plain Python: bundle extraction + hash check, the tier-A condition grid, sharding,
per-condition CSV checkpointing, batched left-padded generation (takes any HF tokenizer/model), the cost model
and cost guard, the shard merge ("gather"), and the diagnostics comparison against results/pilot.

Frozen artifacts are NOT edited. The prompt builder, parser, drug panel, run order and condition grid all come
from the hash-checked run_cellgemma.py inside run_bundle.zip (see verify_bundle / import_frozen).
"""
from __future__ import annotations

import csv, datetime, hashlib, io, itertools, json, math, os, random, sys, time, types, zipfile, zlib
from pathlib import Path

# ----------------------------------------------------------------------------------------------------------------
# Frozen settings (notes/PREREGISTRATION.md; identical to the pilot and tier-A Kaggle notebooks)
# ----------------------------------------------------------------------------------------------------------------
CONC_UM = 5.0
TEMPERATURE = 0.7
MAX_NEW_TOKENS = 1024
SEED = 20261202
REPEATS = 3
MAIN_MAX_RUN_ORDER = 50          # tier A = run_order <= 50 ...
MAIN_GDSC2_ONLY = False
MAIN_INCLUDE_DMSO = True         # ... + 1 DMSO prompt per line -> (50 + 1) x 13 = 663 conditions
TIER_A_N_CONDITIONS = 663
REST_GDSC2_N_CONDITIONS = 1248   # 96 GDSC2 drugs with run_order > 50 x 13 lines, no DMSO

MODEL_ID = "google/cellgemma-e4b"
# HF revision checked 2 Dec 2026 (https://huggingface.co/api/models/google/cellgemma-e4b: gated=false, private=false,
# sha below, lastModified 2026-12-01T13:21:17Z, i.e. before the Kaggle pilot ran on 1-2 Dec 2026 UTC).
MODEL_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"
MODEL_ALLOW_PATTERNS = ["config.json", "generation_config.json", "tokenizer.json", "tokenizer_config.json",
                        "model.safetensors.index.json", "model-*.safetensors",
                        "controls_sample.json", "decoders/tahoe/mean_delta_global.json"]

# run_bundle.zip and its 15-file manifest (13 input JSONs + drug_panel.csv + run_cellgemma.py).
# These are the same values as notes/PREREGISTRATION.md and run_bundle/MANIFEST.sha256 (tests re-check both).
BUNDLE_ZIP_SHA256 = "1218abd85949863671c21a6aea44b97e4f0298ea15cd235e9e96d39fe0cf2e60"
EXPECTED_SHA256 = {
    "cellgemma_inputs_tahoe_scale/ACH-000058_ML-1.json": "53b673da1f48a5dd1f218a801a4f266a19a7c5465d3b97c64e2e628afc24a226",
    "cellgemma_inputs_tahoe_scale/ACH-000174_CAL-62.json": "e6b840b99fb0163413499f66f3d61c65bf94f3358325d4cb8728aa64494627c3",
    "cellgemma_inputs_tahoe_scale/ACH-000191_BHT-101.json": "d4199e65098302c741f1c637c9c7778c018b183f5680c53d33ceb604eb883a70",
    "cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json": "11fe521b3c81dd07d81249830025c02b05ca44dc4705eedf2efcfc97373328f2",
    "cellgemma_inputs_tahoe_scale/ACH-000716_TT2609-C02.json": "8781bbfea7568b765f12f90736fbd810acaf8c1ff8a41669bba9295fa822e365",
    "cellgemma_inputs_tahoe_scale/ACH-000903_FTC-133.json": "99d772d5386f40936c7f0e7c174ab5631786744d94d9e5feaf09e63830b7620d",
    "cellgemma_inputs_tahoe_scale/ACH-001306_8305C.json": "82c86c7caa7dbe328dab0d8936e0c707aae89c6b83ff05155302b8335d8ddc8d",
    "cellgemma_inputs_tahoe_scale/ACH-001307_8505C.json": "89692012e84d4c972cf323531ed41a6886440c808938ad63c517dac41106047b",
    "cellgemma_inputs_tahoe_scale/ACH-001321_TT.json": "44f52afbe53be8ffef29656b41e8b8443433dd3ccb3d13cd1ca5d11e042d9b5c",
    "cellgemma_inputs_tahoe_scale/ACH-001350_HTC-C3.json": "24b273ba7074a1ae0185bea74085a67585d80ff687a58664e07aad98f2c96039",
    "cellgemma_inputs_tahoe_scale/ACH-001384_RO82-W-1.json": "c072f58a048f93efb7b2ea44ad9af0a2d4ec8848b6e580f4bb8325f76ff3a358",
    "cellgemma_inputs_tahoe_scale/ACH-001443_ASH-3.json": "8b7f04bda850f89f81b3670bfdfdcce9d8e803e31dce9eeb4e5fddc42205a891",
    "cellgemma_inputs_tahoe_scale/ACH-001528_IHH-4.json": "0dc38f736be8994f049831e904733f30138d75aba9eba5b5e4216d5c112ceb50",
    "drug_panel.csv": "3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02",
    "run_cellgemma.py": "82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e",
}

# Output schema: the pilot/tier-A notebook columns (rc.FIELDS + 8 extras), in the same order, then Modal extras.
PILOT_EXTRA = ["finite_ok", "agg_tok_per_s", "steps_per_s", "peak_mem_gb", "platform", "compute", "libs", "error"]
MODAL_EXTRA = ["conds_in_batch", "s_per_condition_amortized", "gpu_name", "shard", "run_id"]

# ----------------------------------------------------------------------------------------------------------------
# Modal list prices, fetched 2 Dec 2026 ~23:00 WITA from https://modal.com/pricing ("Per second" tab).
# H100 SXM5 $0.001192/s = $4.2912/h. The "$3.95 / GPU-hr" on that page is only the illustrative serverless-vs-
# reserved example ("Avg 50 GPUs x 24 hrs x $3.95 / GPU-hr"), not a list price -> use $0.001192/s.
# Region selection (1.15-1.75x) and non-preemptible (3x) multipliers are NOT used by this app.
# ----------------------------------------------------------------------------------------------------------------
MODAL_GPU_USD_PER_S = {
    "B300": 0.002497, "B200": 0.002081, "H200": 0.001386, "H100": 0.001192, "RTX-PRO-6000": 0.000942,
    "A100-80GB": 0.000747, "A100-40GB": 0.000608, "L40S": 0.000553, "A10": 0.000275, "L4": 0.000206, "T4": 0.000150,
}
MODAL_CPU_USD_PER_CORE_S = 0.0000131      # physical core (= 2 vCPU)
MODAL_MEM_USD_PER_GIB_S = 0.00000222
PRICES_FETCHED = "2026-12-02 (Asia/Makassar) from https://modal.com/pricing"

# Measured on Kaggle 2xT4 (results/pilot/run_state.json): 343.8 s per condition at R=3 (emulated bf16, 1 cond/call).
T4_PILOT_S_PER_COND = 343.81
# UNMEASURED fallback speed-ups vs that T4 number (bandwidth-scaled, from notes/MORE_GPU_OPTIONS.md), used only
# for --dry-run planning before a speedtest exists. The real run requires a measured speedtest or --s-per-cond.
FALLBACK_SPEEDUP = {"H100": 11.0, "H200": 11.0, "B200": 11.0, "A100-80GB": 7.0}


def gpu_key(gpu: str) -> str:
    """'H100!' / 'H100' / 'B200+' / 'h100:1' -> price-table key."""
    g = gpu.upper().split(":")[0].rstrip("!+")
    if g == "A100":
        g = "A100-40GB"   # Modal bills gpu="A100" as the 40 GB part (may be upgraded for free)
    if g not in MODAL_GPU_USD_PER_S:
        raise ValueError(f"no Modal price for gpu={gpu!r}; known: {sorted(MODAL_GPU_USD_PER_S)}")
    return g


def usd_per_second(gpu: str, cpu_cores: float, mem_gib: float) -> float:
    return MODAL_GPU_USD_PER_S[gpu_key(gpu)] + cpu_cores * MODAL_CPU_USD_PER_CORE_S + mem_gib * MODAL_MEM_USD_PER_GIB_S


# ----------------------------------------------------------------------------------------------------------------
# Bundle: extract run_bundle.zip, verify the 15-file manifest, import the frozen run_cellgemma.py
# ----------------------------------------------------------------------------------------------------------------
def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def verify_bundle(zip_path, dest) -> Path:
    """Checks the zip sha256, extracts it, checks all 15 files against EXPECTED_SHA256 and against the bundle's own
    MANIFEST.sha256. Raises AssertionError on any mismatch. Returns the extracted bundle directory."""
    zb = Path(zip_path).read_bytes()
    got = sha256_bytes(zb)
    assert got == BUNDLE_ZIP_SHA256, f"run_bundle.zip sha256 {got} != frozen {BUNDLE_ZIP_SHA256}"
    dest = Path(dest)
    zipfile.ZipFile(io.BytesIO(zb)).extractall(dest)
    bdir = dest / "run_bundle"
    bad = []
    for rel, exp in EXPECTED_SHA256.items():
        p = bdir / rel
        h = sha256_file(p) if p.exists() else "MISSING"
        if h != exp:
            bad.append((rel, h[:12], exp[:12]))
    man = {}
    for line in (bdir / "MANIFEST.sha256").read_text().splitlines():
        if line.strip():
            h, rel = line.split("  ", 1)
            man[rel.strip()] = h
    assert man == EXPECTED_SHA256, "bundle MANIFEST.sha256 differs from the frozen manifest"
    assert not bad, f"bundle differs from the pre-registered frozen artifacts; do not run: {bad}"
    return bdir


def import_frozen(bdir):
    """Imports the hash-checked run_cellgemma.py from the extracted bundle (as module 'run_cellgemma')."""
    bdir = str(bdir)
    if bdir not in sys.path:
        sys.path.insert(0, bdir)
    import importlib
    if "run_cellgemma" in sys.modules:
        rc = sys.modules["run_cellgemma"]
        if not str(getattr(rc, "__file__", "")).startswith(bdir):
            rc = importlib.reload(rc)
    else:
        rc = importlib.import_module("run_cellgemma")
    assert rc.PREAMBLE.startswith("Examine how the single-cell sample, captured in 'Source:'")
    assert sha256_file(rc.__file__) == EXPECTED_SHA256["run_cellgemma.py"], "imported run_cellgemma.py is not the frozen file"
    return rc


def load_tier_a_conditions(rc, bdir, max_run_order=MAIN_MAX_RUN_ORDER, gdsc2_only=MAIN_GDSC2_ONLY,
                           controls=MAIN_INCLUDE_DMSO):
    """Same call the tier-A notebook makes: rc.load_conditions(panel, inputs, max_run_order=50, controls=True)."""
    bdir = Path(bdir)
    a = types.SimpleNamespace(panel=str(bdir / "drug_panel.csv"), inputs=str(bdir / "cellgemma_inputs_tahoe_scale"),
                              max_run_order=max_run_order, gdsc2_only=gdsc2_only, controls=controls, lines="")
    return rc.load_conditions(a)


def cond_key(ln, dr):
    return (ln["model_id"], dr["drug_id"])


def row_key(r):
    return (r["model_id"], r["drug_id"], f"{float(r['conc_uM']):g}", str(int(float(r["rep"]))))


# ----------------------------------------------------------------------------------------------------------------
# Sharding (deterministic round-robin over the frozen run order: shard k gets conditions k, k+N, k+2N, ...)
# ----------------------------------------------------------------------------------------------------------------
def shard_conditions(conds, n_shards: int):
    if n_shards < 1:
        raise ValueError("n_shards must be >= 1")
    return [conds[k::n_shards] for k in range(n_shards)]


# ----------------------------------------------------------------------------------------------------------------
# Checkpoint store: one append-only CSV per shard + one state JSON per shard, inside runs/<run_id>/shards/
# ----------------------------------------------------------------------------------------------------------------
def fields_for(rc):
    return list(rc.FIELDS) + PILOT_EXTRA + MODAL_EXTRA


def repair_tail(path) -> int:
    """If a crash left a partial last line (no trailing newline), truncate it. Returns bytes removed."""
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return 0
    data = p.read_bytes()
    if data.endswith(b"\n"):
        return 0
    cut = data.rfind(b"\n") + 1
    with open(p, "r+b") as f:
        f.truncate(cut)
    return len(data) - cut


def read_rows(path):
    rows = []
    p = Path(path)
    if not p.exists():
        return rows
    with open(p, newline="") as f:
        for r in csv.DictReader(f):
            # a row is valid only if it is complete: no missing columns (torn write) and no surplus fields
            if None in r or any(v is None for v in r.values()):
                continue
            if not r.get("model_id") or not r.get("drug_id") or r.get("rep") in (None, ""):
                continue
            rows.append(r)
    return rows


def shard_csv_path(run_dir, shard_idx, n_shards):
    return Path(run_dir) / "shards" / f"shard_{shard_idx:02d}.n{n_shards:02d}.csv"


def shard_state_path(run_dir, shard_idx, n_shards):
    return Path(run_dir) / "shards" / f"shard_{shard_idx:02d}.n{n_shards:02d}.state.json"


def done_keys_in_run(run_dir):
    """Union of (model_id, drug_id, conc, rep) over EVERY shard CSV in this run (so re-sharding with a different N
    never regenerates a finished condition)."""
    keys = set()
    for p in sorted((Path(run_dir) / "shards").glob("shard_*.csv")):
        for r in read_rows(p):
            keys.add(row_key(r))
    return keys


def missing_reps(ln, dr, done, repeats=REPEATS, conc=CONC_UM):
    return [r for r in range(repeats) if (ln["model_id"], dr["drug_id"], f"{conc:g}", str(r)) not in done]


def append_rows(path, rows, fields):
    """Append complete rows, flush and fsync. Header written once. Repairs a torn tail first."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    repair_tail(path)
    new = not path.exists() or path.stat().st_size == 0
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        if new:
            w.writeheader()
        for r in rows:
            w.writerow(r)
        f.flush()
        os.fsync(f.fileno())


def write_json_atomic(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, sort_keys=True))
    os.replace(tmp, path)


def read_json(path, default=None):
    try:
        return json.loads(Path(path).read_text())
    except Exception:
        return default


def billed_seconds_so_far(run_dir):
    """Sum of billed container seconds recorded by every shard state in this run (survives restarts)."""
    tot = 0.0
    for p in sorted((Path(run_dir) / "shards").glob("shard_*.state.json")):
        s = read_json(p, {}) or {}
        tot += float(s.get("billed_seconds_total", 0.0))
    return tot


def spent_usd_so_far(run_dir):
    tot = 0.0
    for p in sorted((Path(run_dir) / "shards").glob("shard_*.state.json")):
        s = read_json(p, {}) or {}
        tot += float(s.get("usd_total_est", 0.0))
    return tot


# ----------------------------------------------------------------------------------------------------------------
# Batching + left padding
# ----------------------------------------------------------------------------------------------------------------
def left_pad(seqs, pad_id):
    """seqs: list of lists of token ids -> (input_ids, attention_mask) as nested lists, left-padded to max length."""
    L = max(len(s) for s in seqs)
    ids = [[pad_id] * (L - len(s)) + list(s) for s in seqs]
    mask = [[0] * (L - len(s)) + [1] * len(s) for s in seqs]
    return ids, mask


def make_batches(items, conds_per_batch):
    """items: list of dicts with 'plen'. Sorts by prompt length (stable, ties by original order) to minimise
    padding, then chunks. Deterministic for a given todo list."""
    order = sorted(range(len(items)), key=lambda i: (items[i]["plen"], i))
    srt = [items[i] for i in order]
    return [srt[i:i + conds_per_batch] for i in range(0, len(srt), conds_per_batch)]


def condition_seed(ln, dr, todo, seed=SEED, conc=CONC_UM):
    """EXACT notebook/run_cellgemma.py seed formula (used when a generate call holds a single condition)."""
    return zlib.crc32(f"{seed}|{ln['model_id']}|{dr['drug_id']}|{conc:g}|{todo[0]}|{len(todo)}".encode()) & 0x7FFFFFFF


def batch_seed(batch, seed=SEED, conc=CONC_UM):
    """1 condition -> the notebook formula. >1 condition -> crc32 over all (line, drug, first rep, n reps) keys."""
    if len(batch) == 1:
        b = batch[0]
        return condition_seed(b["ln"], b["dr"], b["todo"], seed, conc)
    s = ";".join(f"{b['ln']['model_id']}|{b['dr']['drug_id']}|{b['todo'][0]}|{len(b['todo'])}" for b in batch)
    return zlib.crc32(f"{seed}|batch|{conc:g}|{s}".encode()) & 0x7FFFFFFF


def generate_batched(tok, model, batch, seed, max_new_tokens=MAX_NEW_TOKENS, temperature=TEMPERATURE,
                     do_sample=True, logits_processor=None, eot_token="<turn|>"):
    """One HF generate call over several conditions x their missing repeats.
    batch: list of dicts {ids: [token ids of wrap_turn(prompt)], todo: [rep indices], ...}.
    Row i of the call is condition c repeated len(todo_c) times (identical to num_return_sequences=len(todo)).
    Returns (per-condition list of [(text, n_new_tokens, finished_eos), ...], dt_seconds, padded_len, n_rows)."""
    import torch
    seqs, owner = [], []
    for ci, b in enumerate(batch):
        for _ in b["todo"]:
            seqs.append(b["ids"]); owner.append(ci)
    pad = tok.pad_token_id
    ids, mask = left_pad(seqs, pad)
    dev = getattr(model, "device", "cpu")
    input_ids = torch.tensor(ids, dtype=torch.long, device=dev)
    attn = torch.tensor(mask, dtype=torch.long, device=dev)
    eot_id = tok.convert_tokens_to_ids(eot_token) if eot_token else None
    eos = [tok.eos_token_id] + ([eot_id] if eot_id is not None and eot_id != getattr(tok, "unk_token_id", None) else [])
    kw = dict(max_new_tokens=max_new_tokens, pad_token_id=pad, eos_token_id=eos)
    if do_sample:
        kw.update(do_sample=True, temperature=temperature)   # top_k/top_p from generation_config.json, as in the pilot
    else:
        kw.update(do_sample=False)
    if logits_processor is not None:
        kw["logits_processor"] = logits_processor
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.synchronize()
    t0 = time.perf_counter()
    with torch.no_grad():
        out = model.generate(input_ids=input_ids, attention_mask=attn, **kw)
    if torch.cuda.is_available():
        torch.cuda.synchronize()
    dt = time.perf_counter() - t0
    plen = input_ids.shape[1]
    per = [[] for _ in batch]
    stop = set(eos)
    for i in range(out.shape[0]):
        gen = out[i, plen:]
        tid = [int(x) for x in gen if int(x) != pad]          # same counting rule as the notebook
        finished = any(x in stop for x in tid)
        text = tok.decode(gen, skip_special_tokens=True).strip()
        per[owner[i]].append((text, len(tid), finished))
    return per, dt, plen, len(seqs)


def remaining_in(mine, run_dir):
    done = done_keys_in_run(run_dir)
    return sum(1 for ln, dr in mine if missing_reps(ln, dr, done))


def process_shard(run_dir, shard_idx, n_shards, mine, items, gen_fn, rows_fn, fields, guard, conds_per_batch,
                  s_per_cond_hint, on_checkpoint=None, log=print):
    """The shard loop, independent of Modal/torch (so it is CPU-testable with a fake generator).
    items: batch items for the still-missing conditions of this shard; gen_fn(batch) -> list of outcome dicts
    (each with 'batch' and 'dt'); rows_fn(outcome) -> CSV rows. Every outcome is appended + fsynced before the next
    batch starts, then on_checkpoint(state_dict) runs (writes run_state JSON + commits the Volume).
    Returns (status, n_conditions_done_now, seconds_per_condition_list)."""
    csv_path = shard_csv_path(run_dir, shard_idx, n_shards)
    n_now, secs, status = 0, [], "done"
    for batch in make_batches(items, conds_per_batch):
        per_cond = (sum(secs) / len(secs)) if secs else s_per_cond_hint
        if not guard.may_start(per_cond * len(batch)):
            status = "budget_stop"
            log(f"[shard {shard_idx}] COST GUARD: not starting a {len(batch)}-condition batch "
                f"(billed {guard.billed_total():.0f}s of {guard.budget_s:.0f}s, ~${guard.usd_total():.2f})")
            break
        for o in gen_fn(batch):
            append_rows(csv_path, rows_fn(o), fields)       # checkpoint: all reps of these conditions, fsynced
            n_now += len(o["batch"]); secs.append(o["dt"] / len(o["batch"]))
        left = remaining_in(mine, run_dir)
        if on_checkpoint:
            on_checkpoint(dict(status="running", remaining=left, avg_s_per_condition=round(sum(secs) / len(secs), 2)))
        log(f"[shard {shard_idx}] +{len(batch)} cond ({n_now} this launch), {left} left, {secs[-1]:.1f} s/cond, "
            f"billed ~${guard.usd_total():.2f}")
    if status == "done" and remaining_in(mine, run_dir):
        status = "incomplete"
    return status, n_now, secs


# ----------------------------------------------------------------------------------------------------------------
# Cost model + guard
# ----------------------------------------------------------------------------------------------------------------
def plan_cost(n_conditions, s_per_cond, n_shards, gpu, cpu_cores, mem_gib, load_s, boot_s=60.0, idle_s=2.0):
    """Estimated wall time and $ for a sharded run (GPU + requested CPU + memory, Modal list prices)."""
    rate = usd_per_second(gpu, cpu_cores, mem_gib)
    per_shard_conds = math.ceil(n_conditions / max(1, n_shards)) if n_conditions else 0
    gen_s_total = n_conditions * s_per_cond
    overhead_s_total = n_shards * (boot_s + load_s + idle_s) if n_conditions else 0.0
    billed_s = gen_s_total + overhead_s_total
    wall_s = per_shard_conds * s_per_cond + boot_s + load_s if n_conditions else 0.0
    return dict(gpu=gpu, n_conditions=n_conditions, n_shards=n_shards, s_per_cond=s_per_cond, usd_per_hour=rate * 3600,
                billed_gpu_hours=billed_s / 3600, usd=billed_s * rate, wall_minutes=wall_s / 60,
                per_shard_conditions=per_shard_conds)


def per_shard_budget_seconds(max_usd_remaining, max_gpu_hours_remaining, n_shards, rate_usd_per_s, boot_s=60.0):
    """Seconds each shard container may run so that n_shards x (boot + budget) stays within BOTH caps."""
    by_usd = max_usd_remaining / max(1e-12, rate_usd_per_s) / n_shards
    by_hours = max_gpu_hours_remaining * 3600 / n_shards
    return max(0.0, min(by_usd, by_hours) - boot_s)


class CostGuard:
    """Soft guard inside a shard container: do not START a batch that would end past the budget.
    budget_s: total billable seconds allowed for this shard launch (boot included).
    billed_before: seconds already billed before this container's t0 (earlier preempted attempts + this boot)."""

    def __init__(self, budget_s, rate_usd_per_s, billed_before=0.0, t0=None, safety=1.15):
        self.budget_s, self.rate, self.before = float(budget_s), float(rate_usd_per_s), float(billed_before)
        self.t0 = time.time() if t0 is None else t0
        self.safety = safety

    def elapsed(self, now=None):
        return (time.time() if now is None else now) - self.t0

    def billed_total(self, now=None):
        return self.before + self.elapsed(now)

    def usd_total(self, now=None):
        return self.billed_total(now) * self.rate

    def may_start(self, expected_batch_s, now=None):
        return self.billed_total(now) + self.safety * expected_batch_s <= self.budget_s


def prelaunch_check(n_todo, s_per_cond, n_shards, gpu, cpu_cores, mem_gib, load_s, max_usd, max_gpu_hours,
                    spent_usd=0.0, billed_hours=0.0, allow_partial=False, max_concurrency=10):
    """Global guard before any container is launched. Returns (ok: bool, plan: dict, reason: str)."""
    if n_shards > max_concurrency:
        return False, {}, f"n_shards={n_shards} exceeds the Starter plan GPU concurrency limit ({max_concurrency})"
    plan = plan_cost(n_todo, s_per_cond, n_shards, gpu, cpu_cores, mem_gib, load_s)
    rem_usd, rem_h = max_usd - spent_usd, max_gpu_hours - billed_hours
    plan.update(max_usd=max_usd, spent_usd_so_far=spent_usd, remaining_usd=rem_usd, max_gpu_hours=max_gpu_hours,
                billed_hours_so_far=billed_hours, remaining_gpu_hours=rem_h)
    if n_todo == 0:
        return False, plan, "nothing to do: every condition is already complete"
    if rem_usd <= 0 or rem_h <= 0:
        return False, plan, "budget already used up for this run_id"
    if plan["usd"] > rem_usd or plan["billed_gpu_hours"] > rem_h:
        if not allow_partial:
            return False, plan, (f"estimated ${plan['usd']:.2f} / {plan['billed_gpu_hours']:.2f} GPU-h exceeds the remaining "
                                 f"${rem_usd:.2f} / {rem_h:.2f} GPU-h; pass --allow-partial to run until the guard stops it")
        return True, plan, "partial run: shards will stop starting new batches at the budget"
    return True, plan, "within budget"


# ----------------------------------------------------------------------------------------------------------------
# Gather / merge
# ----------------------------------------------------------------------------------------------------------------
def merge_shards(run_dir, out_csv, fields):
    """Merge every shard CSV of a run into one CSV with `fields` columns. Duplicate keys (same line, drug, conc, rep)
    keep the earliest utc_time. Output order: drug_id, model_id, conc, rep (deterministic; the scorer is order-free)."""
    best = {}
    for p in sorted((Path(run_dir) / "shards").glob("shard_*.csv")):
        for r in read_rows(p):
            k = row_key(r)
            if k not in best or (r.get("utc_time", "") < best[k].get("utc_time", "")):
                best[k] = r
    rows = [best[k] for k in sorted(best, key=lambda k: (k[1], k[0], k[2], int(k[3])))]
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_csv.with_suffix(".csv.tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})
    os.replace(tmp, out_csv)
    return len(rows)


def completeness(rows, conds, repeats=REPEATS, conc=CONC_UM):
    have = {row_key(r) for r in rows}
    want = {(ln["model_id"], dr["drug_id"], f"{conc:g}", str(r)) for ln, dr in conds for r in range(repeats)}
    return dict(expected_rows=len(want), present=len(want & have), missing=len(want - have), extra=len(have - want))


# ----------------------------------------------------------------------------------------------------------------
# Diagnostics + comparison with results/pilot (engineering tripwires; NOT S1, NOT GDSC)
# ----------------------------------------------------------------------------------------------------------------
def _jacc(a, b):
    a, b = set(a), set(b)
    u = a | b
    return len(a & b) / len(u) if u else float("nan")


def _nanmean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


def diagnostics(rows, parse_signed, K=100, max_pairs=2000):
    """Same metric definitions as the notebook diagnose(): format_scorable (>=20 up & >=20 down), truncation
    (1 - finished_eos), mean n_up / n_down / new_tokens, within-condition repeat Jaccard (top-K), between-drug
    Jaccard in the same line & rep (DMSO excluded) and the drug-specificity ratio between/within."""
    if not rows:
        return {}
    P = [parse_signed(r["raw_text"]) for r in rows]
    up = [p[0][:K] for p in P]
    dn = [p[1][:K] for p in P]
    n = len(rows)
    out = dict(n_generations=n,
               n_conditions=len({(r["model_id"], r["drug_id"]) for r in rows}),
               format_scorable=sum(len(p[0]) >= 20 and len(p[1]) >= 20 for p in P) / n,
               truncation=1 - sum(int(float(r["finished_eos"])) for r in rows) / n,
               mean_n_up=sum(len(p[0]) for p in P) / n, mean_n_down=sum(len(p[1]) for p in P) / n,
               mean_new_tokens=sum(float(r["new_tokens"]) for r in rows) / n)
    by = {}
    for i, r in enumerate(rows):
        by.setdefault((r["model_id"], r["drug_id"]), []).append(i)
    w = []
    for idx in by.values():
        for i, j in itertools.combinations(idx, 2):
            w.append(_jacc(up[i], up[j])); w.append(_jacc(dn[i], dn[j]))
    out["within_repeat_jaccard"] = _nanmean(w)
    rng = random.Random(12345)
    b = []
    groups = {}
    for i, r in enumerate(rows):
        if r["drug_id"] != "CTRL_DMSO":
            groups.setdefault((r["model_id"], str(r["rep"])), []).append(i)
    for idx in groups.values():
        pairs = list(itertools.combinations(idx, 2)); rng.shuffle(pairs)
        for i, j in pairs[:max_pairs]:
            if rows[i]["drug_id"] != rows[j]["drug_id"]:
                b.append(_jacc(up[i], up[j])); b.append(_jacc(dn[i], dn[j]))
    out["between_drug_jaccard"] = _nanmean(b)
    wj, bj = out["within_repeat_jaccard"], out["between_drug_jaccard"]
    out["drug_specificity_ratio"] = (bj / wj) if (wj == wj and bj == bj and wj > 0) else float("nan")
    return out


# Heuristic tolerances (my engineering tripwires for "batching/hardware distorted the outputs"; not from the
# preprint, not tuned on S1 or GDSC). Sampling is stochastic, so small differences are expected.
COMPARE_TOL = dict(format_scorable=0.10, truncation=0.15, mean_n_up_rel=0.25, mean_n_down_rel=0.25,
                   within_repeat_jaccard=0.10, drug_specificity_ratio=0.15)


def compare_to_pilot(new_rows, pilot_rows, parse_signed, restrict_to_overlap=True):
    """Diagnostics on the new rows vs the Kaggle pilot rows (optionally only conditions present in both)."""
    if restrict_to_overlap:
        keys = {(r["model_id"], r["drug_id"]) for r in new_rows} & {(r["model_id"], r["drug_id"]) for r in pilot_rows}
        new_rows = [r for r in new_rows if (r["model_id"], r["drug_id"]) in keys]
        pilot_rows = [r for r in pilot_rows if (r["model_id"], r["drug_id"]) in keys]
    a, b = diagnostics(new_rows, parse_signed), diagnostics(pilot_rows, parse_signed)
    if not a or not b:
        return dict(new=a, pilot=b, flags=["no overlapping conditions"], verdict="NO DATA")
    flags = []
    def absd(k, tol):
        if a[k] == a[k] and b[k] == b[k] and abs(a[k] - b[k]) > tol:
            flags.append(f"{k}: modal {a[k]:.3f} vs pilot {b[k]:.3f} (|diff| > {tol})")
    def reld(k, tol):
        if b[k] and abs(a[k] - b[k]) / b[k] > tol:
            flags.append(f"{k}: modal {a[k]:.1f} vs pilot {b[k]:.1f} (rel diff > {tol:.0%})")
    absd("format_scorable", COMPARE_TOL["format_scorable"])
    absd("truncation", COMPARE_TOL["truncation"])
    reld("mean_n_up", COMPARE_TOL["mean_n_up_rel"])
    reld("mean_n_down", COMPARE_TOL["mean_n_down_rel"])
    absd("within_repeat_jaccard", COMPARE_TOL["within_repeat_jaccard"])
    absd("drug_specificity_ratio", COMPARE_TOL["drug_specificity_ratio"])
    small = a["n_generations"] < 30
    verdict = ("REVIEW" if flags else "CONSISTENT") + (" (small sample: weak evidence)" if small else "")
    return dict(new=a, pilot=b, flags=flags, verdict=verdict, n_overlap_conditions=a["n_conditions"])


def format_compare(res):
    keys = ["n_generations", "n_conditions", "format_scorable", "truncation", "mean_n_up", "mean_n_down",
            "mean_new_tokens", "within_repeat_jaccard", "between_drug_jaccard", "drug_specificity_ratio"]
    lines = [f"{'metric':26} {'modal':>10} {'pilot':>10}"]
    for k in keys:
        a, b = res["new"].get(k, float("nan")), res["pilot"].get(k, float("nan"))
        lines.append(f"{k:26} {a:10.3f} {b:10.3f}")
    lines.append("verdict: " + res["verdict"])
    lines += ["  flag: " + f for f in res["flags"]]
    return "\n".join(lines)


def now_utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
