"""CPU tests for the Modal wrapper (no Modal calls, no GPU, no network).
Run: modal/venv_modal_test/bin/python -m pytest -q modal/tests"""
import csv, hashlib, io, json, os, re, shutil, subprocess, sys, tempfile, zipfile, zlib
from pathlib import Path

import pytest

ROOT = Path("/workspace/cellgemma-thyroid")
sys.path.insert(0, str(ROOT / "modal"))
import cellgemma_core as C  # noqa: E402

FROZEN = {
    "notebooks/run_cellgemma.py": "82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e",
    "run_bundle.zip": "1218abd85949863671c21a6aea44b97e4f0298ea15cd235e9e96d39fe0cf2e60",
    "notes/PREREGISTRATION.md": "5c606fa6318e712a127db8418c128649d2c2b2d22284e7aa5dc69a2f8a857f04",
    "drug_panel.csv": "3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02",
    "notebooks/cellgemma_kaggle_bf16.ipynb": "e37dffcefa224e21f93e66ef49e088b596ad2368ff51bc996e0e4c65a8b91e94",
    "notebooks/cellgemma_kaggle_main_tierA.ipynb": "e71c6ff3496fdf21a3529ccae3b56f18aaf337c3bd3f01828fadb04574d9853f",
}
PILOT = ROOT / "results/pilot/cellgemma_raw_outputs.csv"


@pytest.fixture(scope="session")
def bundle():
    d = tempfile.mkdtemp()
    bdir = C.verify_bundle(ROOT / "run_bundle.zip", d)
    rc = C.import_frozen(bdir)
    return bdir, rc


@pytest.fixture(scope="session")
def conds(bundle):
    bdir, rc = bundle
    return C.load_tier_a_conditions(rc, bdir)


def pilot_rows():
    return list(csv.DictReader(open(PILOT, newline="")))


# ---------------------------------------------------------------- frozen artifacts + hash manifest
def test_frozen_files_unchanged():
    for rel, h in FROZEN.items():
        assert C.sha256_file(ROOT / rel) == h, rel


def test_manifest_matches_preregistration():
    prereg = {}
    for line in (ROOT / "notes/PREREGISTRATION.md").read_text().splitlines():
        m = re.match(r"^([0-9a-f]{64})  (\S+)$", line.strip())
        if m:
            prereg[m.group(2)] = m.group(1)
    for rel, h in C.EXPECTED_SHA256.items():
        key = rel if rel == "drug_panel.csv" else ("notebooks/run_cellgemma.py" if rel == "run_cellgemma.py"
                                                   else "data/processed/" + rel)
        assert prereg[key] == h, rel
    assert len(C.EXPECTED_SHA256) == 15


def test_bundle_hash_check_passes_and_detects_tampering(bundle, tmp_path):
    bdir, rc = bundle
    assert rc.MODEL_ID == C.MODEL_ID
    # a modified copy of the zip must be rejected
    zb = (ROOT / "run_bundle.zip").read_bytes()
    bad = tmp_path / "run_bundle.zip"
    buf = io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(zb)) as zi, zipfile.ZipFile(buf, "w") as zo:
        for it in zi.infolist():
            data = zi.read(it)
            if it.filename.endswith("drug_panel.csv"):
                data = data.replace(b"Docetaxel", b"Docetaxe1", 1)
            zo.writestr(it, data)
    bad.write_bytes(buf.getvalue())
    with pytest.raises(AssertionError):
        C.verify_bundle(bad, tmp_path / "x")


# ---------------------------------------------------------------- grid + frozen settings
def test_tier_a_grid_is_663_and_matches_notebook(conds):
    assert len(conds) == 663 == C.TIER_A_N_CONDITIONS
    assert len({C.cond_key(ln, dr) for ln, dr in conds}) == 663
    assert sum(dr["drug_id"] == "CTRL_DMSO" for _, dr in conds) == 13
    nb = json.load(open(ROOT / "notebooks/cellgemma_kaggle_main_tierA.ipynb"))
    src = "".join("".join(c["source"]) for c in nb["cells"])
    def val(k): return re.findall(rf"^\s*{k}\s*=\s*([^\s#]+)", src, re.M)[0]
    assert int(val("MAIN_MAX_RUN_ORDER")) == C.MAIN_MAX_RUN_ORDER
    assert val("MAIN_INCLUDE_DMSO") == str(C.MAIN_INCLUDE_DMSO) and val("MAIN_GDSC2_ONLY") == str(C.MAIN_GDSC2_ONLY)
    assert int(val("REPEATS")) == C.REPEATS and float(val("CONC_UM")) == C.CONC_UM
    assert float(val("TEMPERATURE")) == C.TEMPERATURE and int(val("MAX_NEW_TOKENS")) == C.MAX_NEW_TOKENS
    assert int(val("SEED")) == C.SEED


def test_speedtest_pair_and_pilot_conditions_exist(conds):
    names = {(ln["cell_line"], dr["drug_name"]) for ln, dr in conds}
    assert ("B-CPAP", "Docetaxel") in names and ("B-CPAP", "Gemcitabine") in names
    keys = {C.cond_key(ln, dr) for ln, dr in conds}
    assert {(r["model_id"], r["drug_id"]) for r in pilot_rows()} <= keys      # all 12 pilot conditions are tier A


# ---------------------------------------------------------------- sharding
@pytest.mark.parametrize("n", [1, 2, 3, 7, 10, 13])
def test_sharding_complete_no_overlap(conds, n):
    shards = C.shard_conditions(conds, n)
    flat = [C.cond_key(ln, dr) for s in shards for ln, dr in s]
    assert len(flat) == 663 and len(set(flat)) == 663
    sizes = [len(s) for s in shards]
    assert max(sizes) - min(sizes) <= 1
    assert C.shard_conditions(conds, n) == shards          # deterministic


def test_sharding_rejects_zero(conds):
    with pytest.raises(ValueError):
        C.shard_conditions(conds, 0)


# ---------------------------------------------------------------- fake generator for the shard loop
class FakeGuard(C.CostGuard):
    pass


def fake_items(conds, done):
    out = []
    for ln, dr in conds:
        todo = C.missing_reps(ln, dr, done)
        if todo:
            out.append(dict(ln=ln, dr=dr, todo=todo, ids=[2] * (4100 + len(dr["drug_name"])), plen=4100 + len(dr["drug_name"])))
    return out


def fake_gen(batch):
    per = [[(f"+GENE{i} -GENE{i+1} " * 30, 1024, False) for i, _ in enumerate(b["todo"])] for b in batch]
    return [dict(batch=batch, per=per, dt=1.0 * len(batch), nrows=sum(len(b["todo"]) for b in batch),
                 seed=C.batch_seed(batch), finite_ok=True, peak=1.0, err="")]


def fake_rows(o, rc, shard, run_id):
    rows = []
    for b, res in zip(o["batch"], o["per"]):
        for r, (text, ntok, fin) in zip(b["todo"], res):
            up, dn = rc.parse_signed(text)
            rows.append(dict(model_id=b["ln"]["model_id"], cell_line=b["ln"]["cell_line"], drug_id=b["dr"]["drug_id"],
                             drug_name=b["dr"]["drug_name"], conc_uM="5", rep=r, seed=o["seed"], mode="fake",
                             prompt_tokens=b["plen"], new_tokens=ntok, finished_eos=int(fin), gen_seconds_batch=o["dt"],
                             batch_size=o["nrows"], n_up=len(up), n_down=len(dn), raw_text=text, utc_time=C.now_utc(),
                             finite_ok=1, agg_tok_per_s=1, steps_per_s=1, peak_mem_gb=1, platform="test", compute="fake",
                             libs="", error="", conds_in_batch=len(o["batch"]), s_per_condition_amortized=1,
                             gpu_name="fake", shard=shard, run_id=run_id))
    return rows


def run_fake_shard(run_dir, rc, conds, k, n, budget_s=1e9, cpb=8, gen=fake_gen):
    mine = C.shard_conditions(conds, n)[k]
    done = C.done_keys_in_run(run_dir)
    items = fake_items(mine, done)
    guard = C.CostGuard(budget_s, 0.001, billed_before=0.0)
    return C.process_shard(run_dir, k, n, mine, items, gen, lambda o: fake_rows(o, rc, k, "t"), C.fields_for(rc),
                           guard, cpb, 1.0, log=lambda *a: None)


def all_rows(run_dir):
    return [r for p in sorted((Path(run_dir) / "shards").glob("shard_*.csv")) for r in C.read_rows(p)]


def test_resume_idempotent_no_duplicates(bundle, conds, tmp_path):
    bdir, rc = bundle
    run = tmp_path / "run"
    # first pass: shard 0 of 10 stopped by a tiny budget after 2 batches
    calls = {"n": 0}
    def gen_limited(batch):
        calls["n"] += 1
        if calls["n"] > 2:
            raise KeyboardInterrupt("simulated kill")
        return fake_gen(batch)
    with pytest.raises(KeyboardInterrupt):
        run_fake_shard(run, rc, conds, 0, 10, gen=gen_limited)
    n1 = len(all_rows(run))
    assert n1 == 2 * 8 * 3
    # torn tail: simulate a crash mid-row
    p = C.shard_csv_path(run, 0, 10)
    with open(p, "a") as f:
        f.write("ACH-000058,ML-1,1003,Camptoth")
    assert C.repair_tail(p) > 0
    assert len(all_rows(run)) == n1
    # resume twice: completes, second resume is a no-op
    st, n_now, _ = run_fake_shard(run, rc, conds, 0, 10)
    assert st == "done"
    st2, n_now2, _ = run_fake_shard(run, rc, conds, 0, 10)
    assert (st2, n_now2) == ("done", 0)
    keys = [C.row_key(r) for r in all_rows(run)]
    assert len(keys) == len(set(keys)) == 67 * 3


def test_partial_reps_only_missing_regenerated(bundle, conds, tmp_path):
    bdir, rc = bundle
    run = tmp_path / "run"
    ln, dr = C.shard_conditions(conds, 10)[0][0]
    # write rep 0 only for the first condition
    o = fake_gen([dict(ln=ln, dr=dr, todo=[0], ids=[2], plen=1)])[0]
    C.append_rows(C.shard_csv_path(run, 0, 10), fake_rows(o, rc, 0, "t"), C.fields_for(rc))
    done = C.done_keys_in_run(run)
    assert C.missing_reps(ln, dr, done) == [1, 2]
    run_fake_shard(run, rc, conds, 0, 10)
    reps = sorted(int(r["rep"]) for r in all_rows(run) if (r["model_id"], r["drug_id"]) == C.cond_key(ln, dr))
    assert reps == [0, 1, 2]


def test_reshard_does_not_regenerate(bundle, conds, tmp_path):
    bdir, rc = bundle
    run = tmp_path / "run"
    for k in range(10):
        run_fake_shard(run, rc, conds, k, 10)
    n = len(all_rows(run))
    assert n == 663 * 3
    for k in range(4):                       # resume with a different N: nothing new
        st, n_now, _ = run_fake_shard(run, rc, conds, k, 4)
        assert n_now == 0
    assert len(all_rows(run)) == n


# ---------------------------------------------------------------- merge schema + scorer
def test_merge_schema_dedup_and_scorer(bundle, conds, tmp_path):
    bdir, rc = bundle
    run = tmp_path / "run"
    for k in range(3):
        run_fake_shard(run, rc, conds, k, 3)
    # inject a duplicate of one row into another shard file (e.g. two overlapping launches)
    r0 = all_rows(run)[0]
    C.append_rows(C.shard_csv_path(run, 1, 3), [dict(r0, utc_time="2099-01-01T00:00:00+00:00")], C.fields_for(rc))
    out = tmp_path / "merged" / "cellgemma_raw_outputs.csv"
    n = C.merge_shards(run, out, C.fields_for(rc))
    assert n == 663 * 3
    merged = list(csv.DictReader(open(out, newline="")))
    hdr = list(merged[0].keys())
    pilot_hdr = list(csv.DictReader(open(PILOT, newline="")).fieldnames)
    assert hdr[:len(pilot_hdr)] == pilot_hdr, "merged columns must start with exactly the pilot/notebook columns"
    assert hdr[len(pilot_hdr):] == C.MODAL_EXTRA
    assert C.completeness(merged, conds) == dict(expected_rows=1989, present=1989, missing=0, extra=0)
    dup = [m for m in merged if C.row_key(m) == C.row_key(r0)]
    assert len(dup) == 1 and dup[0]["utc_time"] != "2099-01-01T00:00:00+00:00"
    # the pre-registered scorer runs unchanged on the merged file
    prefix = tmp_path / "scored"
    py = sys.executable
    res = subprocess.run([py, "scripts/score_cellgemma_outputs.py", str(out), str(prefix)], cwd=ROOT,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    per_cond = list(csv.DictReader(open(str(prefix) + "_per_condition.csv")))
    assert len(per_cond) == 663


# ---------------------------------------------------------------- cost model + guard
def test_prices_and_gpu_keys():
    assert abs(C.MODAL_GPU_USD_PER_S["H100"] * 3600 - 4.2912) < 1e-9
    assert abs(C.MODAL_GPU_USD_PER_S["B200"] * 3600 - 7.4916) < 1e-9
    assert C.gpu_key("H100!") == "H100" and C.gpu_key("b200+") == "B200" and C.gpu_key("A100-80GB") == "A100-80GB"
    with pytest.raises(ValueError):
        C.gpu_key("RTX5090")
    r = C.usd_per_second("H100", 2.0, 24)
    assert abs(r - (0.001192 + 2 * 0.0000131 + 24 * 0.00000222)) < 1e-12


def test_plan_cost_math():
    p = C.plan_cost(663, 30.0, 10, "H100", 0, 0, 100.0, boot_s=60.0, idle_s=0.0)
    assert abs(p["billed_gpu_hours"] - (663 * 30 + 10 * 160) / 3600) < 1e-9
    assert abs(p["usd"] - (663 * 30 + 10 * 160) * 0.001192) < 1e-9
    assert p["per_shard_conditions"] == 67
    assert abs(p["wall_minutes"] - (67 * 30 + 160) / 60) < 1e-9


def test_prelaunch_guard():
    ok, plan, why = C.prelaunch_check(663, 31.3, 10, "H100", 2, 24, 180, max_usd=25, max_gpu_hours=6)
    assert not ok and "exceeds" in why                         # unbatched fallback speed would cost > $25
    ok, plan, why = C.prelaunch_check(663, 31.3, 10, "H100", 2, 24, 180, 25, 6, allow_partial=True)
    assert ok and "partial" in why
    ok, plan, why = C.prelaunch_check(663, 8.0, 10, "H100", 2, 24, 180, 25, 6)
    assert ok and plan["usd"] < 25
    ok, _, why = C.prelaunch_check(663, 8.0, 11, "H100", 2, 24, 180, 25, 6)
    assert not ok and "concurrency" in why
    ok, _, why = C.prelaunch_check(663, 8.0, 10, "H100", 2, 24, 180, 25, 6, spent_usd=25.0)
    assert not ok and "used up" in why
    ok, _, why = C.prelaunch_check(0, 8.0, 10, "H100", 2, 24, 180, 25, 6)
    assert not ok and "nothing to do" in why


def test_per_shard_budget_respects_both_caps():
    rate = C.usd_per_second("H100", 2, 24)
    b = C.per_shard_budget_seconds(25.0, 100.0, 10, rate, boot_s=60)
    assert abs(10 * (b + 60) * rate - 25.0) < 1e-6              # dollars bind
    b2 = C.per_shard_budget_seconds(1000.0, 1.0, 10, rate, boot_s=60)
    assert abs(b2 - (360 - 60)) < 1e-9                           # GPU-hours bind


def test_cost_guard_stops_new_batches():
    g = C.CostGuard(budget_s=1000, rate_usd_per_s=0.001, billed_before=60, t0=0.0, safety=1.0)
    assert g.may_start(100, now=500)          # 60 + 500 + 100 <= 1000
    assert not g.may_start(100, now=900)      # 60 + 900 + 100 > 1000
    assert abs(g.usd_total(now=940) - 1.0) < 1e-9


def test_guard_inside_shard_loop(bundle, conds, tmp_path):
    bdir, rc = bundle
    run = tmp_path / "run"
    mine = C.shard_conditions(conds, 10)[0]
    items = fake_items(mine, set())
    t = {"now": 0.0}
    class Clock(C.CostGuard):
        def elapsed(self, now=None): return t["now"]
    g = Clock(budget_s=100, rate_usd_per_s=0.001, billed_before=0, safety=1.0)
    def gen(batch):
        t["now"] += 40.0                      # each 8-condition batch "takes" 40 s
        o = fake_gen(batch); o[0]["dt"] = 40.0; return o
    st, n_now, _ = C.process_shard(run, 0, 10, mine, items, gen, lambda o: fake_rows(o, rc, 0, "t"), C.fields_for(rc),
                                   g, 8, 5.0, log=lambda *a: None)
    assert st == "budget_stop" and n_now == 16   # 2 batches (80 s); a third (expected 40 s) would pass 100 s


# ---------------------------------------------------------------- batching / padding with a tiny real Gemma4
class TinyTok:
    pad_token_id, eos_token_id, unk_token_id = 0, 1, 3
    def convert_tokens_to_ids(self, t): return 106 if t == "<turn|>" else self.unk_token_id
    def decode(self, ids, skip_special_tokens=True):
        return " ".join(f"+T{int(i)}" for i in ids if int(i) not in (0, 1, 106))


@pytest.fixture(scope="session")
def tiny_model():
    import torch
    from transformers import AutoConfig, AutoModelForCausalLM
    c = json.load(open(ROOT / "tests/fixtures/cellgemma_e4b_cfg/config.json"))
    c.update(hidden_size=64, intermediate_size=128, num_hidden_layers=6, num_kv_shared_layers=2, num_attention_heads=2,
             num_key_value_heads=1, head_dim=16, hidden_size_per_layer_input=8, vocab_size=300, vocab_size_per_layer_input=300,
             sliding_window=8, layer_types=["sliding_attention"] * 2 + ["full_attention"] + ["sliding_attention"] * 2 + ["full_attention"],
             per_layer_config={"02": {"head_dim": 32}, "05": {"head_dim": 32}})
    d = tempfile.mkdtemp(); json.dump(c, open(os.path.join(d, "config.json"), "w"))
    torch.manual_seed(0)
    # the fixture config says dtype=bfloat16; keep fp32 here so masking/position bugs are not hidden by bf16 rounding
    return AutoModelForCausalLM.from_config(AutoConfig.from_pretrained(d)).float().eval()


def test_left_pad():
    ids, mask = C.left_pad([[5, 6, 7], [8]], 0)
    assert ids == [[5, 6, 7], [0, 0, 8]] and mask == [[1, 1, 1], [0, 0, 1]]


def test_batched_left_padded_greedy_equals_single(tiny_model):
    import torch
    tok = TinyTok()
    g = torch.Generator().manual_seed(1)
    a = dict(ids=[2] + torch.randint(4, 300, (23,), generator=g).tolist(), todo=[0], plen=24)
    b = dict(ids=[2] + torch.randint(4, 300, (14,), generator=g).tolist(), todo=[0, 1], plen=15)   # 9 pad tokens
    sa, _, _, _ = C.generate_batched(tok, tiny_model, [a], 0, max_new_tokens=12, do_sample=False, eot_token="<turn|>")
    sb, _, _, _ = C.generate_batched(tok, tiny_model, [b], 0, max_new_tokens=12, do_sample=False, eot_token="<turn|>")
    sab, _, plen, nrows = C.generate_batched(tok, tiny_model, [a, b], 0, max_new_tokens=12, do_sample=False, eot_token="<turn|>")
    assert nrows == 3 and plen == 24
    assert sab[0][0][0] == sa[0][0][0]                       # the longer prompt, unpadded
    assert sab[1][0][0] == sb[0][0][0] == sab[1][1][0]       # the padded prompt (both reps, greedy) is identical
    for res in sab:
        for text, ntok, fin in res:
            assert 1 <= ntok <= 12 and isinstance(fin, bool)


def test_bf16_padding_differences_are_rounding_only(tiny_model):
    """In bf16 the padded batch changes reduction order: logits differ slightly, and greedy tokens may flip only at
    near-ties. Documented in README_MODAL.md (this is why batched outputs are equivalent in distribution, not bitwise)."""
    import copy, torch
    m = copy.deepcopy(tiny_model).to(torch.bfloat16)
    g = torch.Generator().manual_seed(1)
    a = [2] + torch.randint(4, 300, (23,), generator=g).tolist(); b = [2] + torch.randint(4, 300, (14,), generator=g).tolist()
    def gen(rows):
        L = max(len(r) for r in rows)
        ids = torch.tensor([[0] * (L - len(r)) + r for r in rows]); mask = torch.tensor([[0] * (L - len(r)) + [1] * len(r) for r in rows])
        o = m.generate(input_ids=ids, attention_mask=mask, max_new_tokens=12, do_sample=False, pad_token_id=0,
                       eos_token_id=[1, 106], output_logits=True, return_dict_in_generate=True)
        return o.sequences[:, L:], torch.stack(o.logits, 1).float()
    s1, l1 = gen([b]); s2, l2 = gen([a, b, b])
    for t in range(12):
        d = (l1[0, t] - l2[1, t]).abs().max().item()
        if s1[0, t] != s2[1, t]:
            top = torch.topk(l1[0, t], 2).values
            assert (top[0] - top[1]).item() <= 2 * d + 1e-6, "token flip without a near-tie: real masking bug"
            break
        assert d < 0.1, f"bf16 logits differ by {d} before any divergence"


def test_sampled_batch_shapes_and_grouping(tiny_model):
    tok = TinyTok()
    items = [dict(ids=[2] + list(range(10, 10 + n)), todo=t, plen=n + 1) for n, t in [(20, [0, 1, 2]), (9, [1]), (15, [0, 2])]]
    per, dt, plen, nrows = C.generate_batched(tok, tiny_model, items, 123, max_new_tokens=8, temperature=0.7)
    assert [len(p) for p in per] == [3, 1, 2] and nrows == 6 and plen == 21
    per2, _, _, _ = C.generate_batched(tok, tiny_model, items, 123, max_new_tokens=8, temperature=0.7)
    assert per == per2                                         # same seed + same batch -> same samples (CPU)


def test_seed_formula_single_condition_matches_notebook(conds):
    ln, dr = conds[0]
    nb = zlib.crc32(f"{20261202}|{ln['model_id']}|{dr['drug_id']}|{5.0:g}|{0}|{3}".encode()) & 0x7FFFFFFF
    b = [dict(ln=ln, dr=dr, todo=[0, 1, 2])]
    assert C.batch_seed(b) == nb == C.condition_seed(ln, dr, [0, 1, 2])
    b2 = b + [dict(ln=conds[1][0], dr=conds[1][1], todo=[0, 1, 2])]
    assert C.batch_seed(b2) != nb and C.batch_seed(b2) == C.batch_seed(list(b2))


def test_make_batches_sorted_and_complete():
    items = [dict(plen=p, i=i) for i, p in enumerate([50, 10, 30, 10, 40])]
    bs = C.make_batches(items, 2)
    assert [[x["i"] for x in b] for b in bs] == [[1, 3], [2, 4], [0]]


# ---------------------------------------------------------------- pilot comparison
def test_compare_pilot_with_itself_is_consistent(bundle):
    bdir, rc = bundle
    rows = pilot_rows()
    res = C.compare_to_pilot(rows, rows, rc.parse_signed)
    assert res["flags"] == [] and res["verdict"].startswith("CONSISTENT")
    d = res["pilot"]
    assert d["n_generations"] == 36 and d["n_conditions"] == 12


def test_compare_flags_distorted_outputs(bundle):
    bdir, rc = bundle
    rows = pilot_rows()
    broken = [dict(r, raw_text=" ".join(r["raw_text"].split()[:15]), finished_eos="1") for r in rows]
    res = C.compare_to_pilot(broken, rows, rc.parse_signed)
    assert res["verdict"].startswith("REVIEW")
    assert any("format_scorable" in f for f in res["flags"]) and any("truncation" in f for f in res["flags"])
    same = [dict(r, raw_text=rows[0]["raw_text"]) for r in rows]      # one generic list for every drug
    res2 = C.compare_to_pilot(same, rows, rc.parse_signed)
    assert any("drug_specificity_ratio" in f or "within_repeat" in f for f in res2["flags"])


# ---------------------------------------------------------------- modal app wiring (offline)
def test_modal_app_offline_wiring():
    env = dict(os.environ); env.pop("MODAL_TOKEN_ID", None); env.pop("MODAL_TOKEN_SECRET", None)
    code = ("import sys; sys.path.insert(0,'modal'); import modal_cellgemma as M; "
            "print(sorted(M.app.registered_functions)); print(sorted(M.app.registered_entrypoints)); "
            "f=M.shard_worker.with_options(gpu='B200', timeout=600, max_containers=10); "
            "g=M.speedtest_remote.with_options(gpu='H100!'); print('with_options ok')")
    res = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, env=env)
    assert res.returncode == 0, res.stderr[-3000:]
    assert "shard_worker" in res.stdout and "speedtest_remote" in res.stdout and "download_weights_remote" in res.stdout
    for ep in ("download", "speedtest", "run_tier_a", "status", "gather"):
        assert ep in res.stdout
    assert "with_options ok" in res.stdout


def test_cli_plan_runs_without_modal_token():
    env = dict(os.environ); env.pop("MODAL_TOKEN_ID", None); env.pop("MODAL_TOKEN_SECRET", None)
    res = subprocess.run([sys.executable, "modal/modal_cellgemma.py", "plan", "--n-shards", "10", "--gpu", "H100",
                          "--max-usd", "25"], cwd=ROOT, capture_output=True, text=True, env=env)
    assert res.returncode == 0, res.stderr[-2000:]
    assert "663 conditions" in res.stdout and "WOULD NOT LAUNCH" in res.stdout
    res = subprocess.run([sys.executable, "modal/modal_cellgemma.py", "plan", "--s-per-cond", "8", "--load-s", "120"],
                         cwd=ROOT, capture_output=True, text=True, env=env)
    assert res.returncode == 0 and "WOULD LAUNCH" in res.stdout


def test_secrets_never_printed():
    env = dict(os.environ, MODAL_TOKEN_ID="ak-SHOULD-NOT-APPEAR", MODAL_TOKEN_SECRET="as-SHOULD-NOT-APPEAR")
    res = subprocess.run([sys.executable, "modal/modal_cellgemma.py", "check-env"], cwd=ROOT, capture_output=True, text=True, env=env)
    assert res.returncode == 0 and "SHOULD-NOT-APPEAR" not in res.stdout + res.stderr and "MODAL_TOKEN_ID: set" in res.stdout
    src = (ROOT / "modal/modal_cellgemma.py").read_text() + (ROOT / "modal/cellgemma_core.py").read_text()
    assert 'environ["MODAL_TOKEN' not in src and "environ.get(\"MODAL_TOKEN_SECRET\")" not in src.replace("os.environ.get(k)", "")
