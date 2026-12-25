"""Full Round 3 grid only. Offline prompt planning, single-use local GPU worker, independent gate.
No provisioning, payment, remote dispatch, real-output simulator, automatic retry or treatment access.
"""
import argparse
import csv
import hashlib
import io
import os
from pathlib import Path
import re
import runpy
import sys
from collections import defaultdict
from decimal import Decimal as D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "modal"))
import EXPLORATORY_thyroid_round3 as lock
import EXPLORATORY_thyroid_round3_budget as spending
from EXPLORATORY_thyroid_round3_inputs import archived, checked
from EXPLORATORY_thyroid_round3_stats import require, signed_calls
import cellgemma_core as core

HERE = Path(__file__).resolve().relative_to(ROOT)
QUAL = ROOT / "notes/EXPLORATORY_thyroid_round3_qualification"
STAMP = lock.OUT / "generation_started.json"
DONE = lock.OUT / "generation_completed.json"
BRIDGE_HASHES = {
    "8505C|Dabrafenib":"8f1dec36f900844a5726dc02ef378dcc17849d0836265510a6399116a7166213",
    "8505C|NU7441":"9fa24cf417049931459bc832450baafd69a06d09a8a33c4447f476b168a827ed",
    "CAL-62|Dabrafenib":"88b7741ff758aff1dabe093c5f0c654cd56f979dfdbae12171f05d7d7d72cc9b",
}
ENV = dict(model=core.MODEL_ID, revision=core.MODEL_REVISION, torch="2.8.0+cu128",
           transformers="5.25.0", gpu="NVIDIA A100-SXM4-80GB", dtype="bfloat16",
           conditions_per_batch=16, max_new_tokens=1024, temperature=0.7, top_k=64,
           top_p=0.95, base_seed=20261202, repeats=3, concentration_uM=5)
EXTRA = ["prompt_sha256", "token_ids_sha256", "execution_sha256", "batch_index"]


def assets(folder, full=False):
    """Require the pinned tokenizer before planning, and all weight bytes before GPU use."""
    info = lock.decode(checked(QUAL/"evidence/model_manifest.json",
        "1a9db3d38cbff4453cb8a9aa8994cffe02c0e9d8514ad969f4ee11c5639b04c9"))
    require(info["sha"] == core.MODEL_REVISION, "Revision mismatch")
    expected = {r["rfilename"] for r in info["files"] if "/" not in r["rfilename"]}
    require(folder.is_dir() and not folder.is_symlink(), "Need a local snapshot directory")
    for path in folder.iterdir():
        require(path.name in expected and path.is_file() and not path.is_symlink(),
                f"Unpinned entry in isolated model folder: {path.name}")
    for rec in info["files"]:
        name = rec["rfilename"]
        if name.startswith("decoders/") or (not full and name.endswith(".safetensors")):
            continue
        path = folder / name
        require(path.is_file() and path.stat().st_size == rec["size"], f"Missing or wrong size: {name}")
        with path.open("rb") as f:
            if "lfs" in rec:
                ok = hashlib.file_digest(f, "sha256").hexdigest() == rec["lfs"]["sha256"]
            else:
                head = b"blob " + str(rec["size"]).encode() + b"\x00"
                ok = hashlib.sha1(head + f.read()).hexdigest() == rec["blobId"]
        require(ok, f"Model asset mismatch: {name}")
    config = lock.decode((folder/"generation_config.json").read_bytes())
    require(config.get("do_sample") is True and config["top_k"] == ENV["top_k"]
            and config["top_p"] == ENV["top_p"] and config["bos_token_id"] == 2
            and config["pad_token_id"] == 0 and config["eos_token_id"] == 1, "Wrong sampling settings")
    require((core.SEED, core.TEMPERATURE, core.MAX_NEW_TOKENS, core.REPEATS, core.CONC_UM)
            == tuple(ENV[k] for k in ("base_seed", "temperature", "max_new_tokens", "repeats",
                                      "concentration_uM")), "Generation defaults differ")


def inputs(profiles, compounds):
    """This stage checks identity and format. Provenance review is a separate execution requirement."""
    from rdkit import Chem
    require(set(profiles) == {"TPC-1", "KHM-5M"}, "Two independent baseline profiles required")
    for line, p in profiles.items():
        require(p["cell_line"] == line and p["model_id"] and "|" not in p["model_id"] and
                p["state"] == "VERIFIED" and re.fullmatch("[a-f0-9]{64}", p["matrix_sha256"]),
                "Unverified baseline")
        for k in ("source","mean_global"):
            names = p[k]
            require(len(names) == len(set(names)) == 1000 and
                    all(n and n == n.upper() and not re.search(r"\s", n) for n in names), "Malformed baseline")
    lines = {**archived(), **profiles}
    require(len(set(p["model_id"] for p in lines.values())) == len(lines), "Reused model ID")
    ref = checked(QUAL/"checks/structures.tsv",
                  "1c2a0657ac595a36d3d40a92c345e19ab9c41d1b37133abf460cab9b8e88872d")
    keys = {r["id"]:r["reference_key"] for r in csv.DictReader(io.StringIO(ref.decode()),delimiter="\t")}
    keys["T1"] = "GBLBJPZSROAGMF-RWYJCYHVSA-N"  # Explicit cis record. No assumed reagent.
    extra = {r["candidate_id"] for r in lock.rows("grid.tsv") if r["role"] == "off-panel candidate"}
    require(set(compounds) == extra and len(extra) == 10, "Missing or extra off-panel compound")
    prior = checked(ROOT/"data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv",
                    "cc5fb7437c330481003c034255d3eb32c9ac5b0da901ff4a923d4f794e06d344")
    y15 = next(r["model_smiles"] for r in csv.DictReader(io.StringIO(prior.decode()), delimiter="\t")
               if r["drug"] == "Y15")
    for cid, obj in compounds.items():
        s = obj["smiles"]
        require(obj["state"] == "VERIFIED" and obj["evidence"] and s and not re.search(r"\s", s),
                f"Unresolved study identity {cid}")
        mol = Chem.MolFromSmiles(s)
        require(mol is not None and Chem.MolToInchiKey(mol) == keys[cid], f"Structure mismatch {cid}")
        require(cid != "T4" or s == y15, "Keep archived Y15 string")
        require(cid != "KH3" or s.count("[Na+]") == 2, "Intact sodium selenite required")
    return lines


def build_batches(lines, compounds, tokenizer):
    """Use the original prompt and batch helpers. Resolve ties by the order of the locked grid."""
    rc = runpy.run_path(str(ROOT/"run_bundle/run_cellgemma.py"))
    _, grid = lock.design()
    names = {r["drug"] for r in grid if r["role"] == "panel"}
    with (ROOT/"drug_panel.csv").open(newline="") as f:
        selected = [r for r in csv.DictReader(f) if r["drug_name"] in names]
    panel = {r["drug_name"]:r for r in selected}
    require(len(selected) == len(panel) == len(names) == 146, "Unexpected panel membership")
    items = []
    for row in grid:
        name, line = row["drug"], row["line"]
        p = lines[line]
        if row["role"] == "off-panel candidate":
            require(name not in panel, "Panel duplicate")
            dr = dict(drug_name=name, drug_id="R3_"+row["candidate_id"],
                      smiles=compounds[row["candidate_id"]]["smiles"])
        else:
            dr = dict(drug_name=name, drug_id=panel[name]["gdsc_drug_id"], smiles=panel[name]["smiles"])
        text = rc["build_prompt"](name, dr["smiles"], core.CONC_UM, p["source"], p["mean_global"])
        digest = lock.sha(text.encode())
        if row["role"] == "bridge":
            require(digest == BRIDGE_HASHES[line+"|"+name], "Historical prompt mismatch")
        ids = tokenizer(rc["wrap_turn"](text), add_special_tokens=False)["input_ids"]
        require(ids and ids[0] == 2 and all(type(i) is int and i >= 0 for i in ids), "Tokenization failed")
        items.append(dict(ln=p, dr=dr, todo=[0,1,2], ids=ids, plen=len(ids),
                          prompt_sha256=digest, token_ids_sha256=lock.sha(lock.encode(ids))))
    require(len(set(x["prompt_sha256"] for x in items)) == 305, "Duplicate prompt")
    require(len(set(x["token_ids_sha256"] for x in items)) == 305, "Duplicate tokenized prompt")
    return core.make_batches(items, ENV["conditions_per_batch"])


def schedule(batches):
    plan = []
    for idx, batch in enumerate(batches):
        seed = core.batch_seed(batch)
        for b in batch:
            plan.append(dict(cell_line=b["ln"]["cell_line"], model_id=b["ln"]["model_id"],
                             drug_name=b["dr"]["drug_name"], drug_id=b["dr"]["drug_id"],
                             prompt_sha256=b["prompt_sha256"], token_ids_sha256=b["token_ids_sha256"],
                             prompt_tokens=b["plen"], batch_index=idx, batch_size=3*len(batch), seed=seed))
    require(len(batches) == 20 and len(plan) == 305 and sum(len(b) for b in batches)*3 == 915, "Full grid required")
    return plan


def check_bridge_tokens(plan):
    # Read the historical draw metadata, never treatment measurements.
    old = ROOT/"results/EXPLORATORY_thyroid_round2/new_runs/cellgemma_raw_outputs_round2.csv"
    with old.open(newline="") as f:
        archived_lengths = {(r["cell_line"],r["drug_name"],r["drug_id"],int(r["prompt_tokens"]))
                            for r in csv.DictReader(f) if (r["cell_line"],r["drug_name"]) in lock.BRIDGES}
    actual = {(r["cell_line"],r["drug_name"],r["drug_id"],r["prompt_tokens"])
              for r in plan if (r["cell_line"],r["drug_name"]) in lock.BRIDGES}
    require(len(actual) == 3 and actual == archived_lengths, "Bridge token length or drug ID mismatch")


def execution(stage):
    if stage == "generate":
        lock.run("preflight")
        lock.unused(STAMP, DONE)
    digest = lock.lock_digest()
    cases, grid = lock.design()
    kept, active, ex, commit = lock.execution(digest, cases, grid)
    require(len(kept) == 12 and len(active) == 305, "Reprice and review a changed grid separately")
    manifest = lock.decode(lock.committed(lock.EXEC, commit))
    files = manifest["files"]
    def read(role):
        return lock.decode(lock.committed(files[role]["path"], commit))
    for role in ("runner", "bridge_checker"):
        require(Path(files[role]["path"]) == HERE, f"Wrong {role}")
    for role, module in (("input_builder", "inputs"), ("rank_builder", "measure"),
                         ("budget_guard", "budget")):
        require(Path(files[role]["path"]) == HERE.with_name(f"EXPLORATORY_thyroid_round3_{module}.py"),
                f"Unexpected {role} code")
    require(read("environment") == ENV, "Execution settings mismatch")
    return ex, active, read("baselines"), read("structures"), read("prompt_hashes")


def worker_deadline(start, charges):
    """Use the original allocation time and the cumulative record supplied by the controller."""
    return spending.Deadline(start, spending.window(**charges))


def row_fields():
    rc = runpy.run_path(str(ROOT/"run_bundle/run_cellgemma.py"))
    return list(rc["FIELDS"]) + core.PILOT_EXTRA + core.MODAL_EXTRA + EXTRA


def runtime_metadata():
    return dict(mode="bf16-runpod-batched", platform="runpod", compute="native bf16",
                libs=ENV["torch"]+" / "+ENV["transformers"], gpu_name=ENV["gpu"],
                shard="0/1", run_id="EXPLORATORY_round3")


def run_worker(batches, plan, tok, weights, ex, start, charges, deadline):
    import torch
    from transformers import AutoModelForCausalLM, LogitsProcessor, LogitsProcessorList
    require(torch.__version__ == ENV["torch"] and torch.cuda.device_count() == 1 and
            torch.cuda.get_device_name(0) == ENV["gpu"] and torch.cuda.is_bf16_supported(),
            "GPU or software mismatch")
    deadline.batch(len(batches))
    lock.write_once(STAMP, dict(execution_sha256=ex, plan_sha256=lock.sha(lock.encode(plan)),
                                utc=core.now_utc(), billing_start=start, charges=charges,
                                deadline=deadline.end))
    model = AutoModelForCausalLM.from_pretrained(weights, local_files_only=True, trust_remote_code=False,
             use_safetensors=True, dtype=torch.bfloat16, device_map="cuda", low_cpu_mem_usage=True).eval()
    require({p.dtype for p in model.parameters()} == {torch.bfloat16}, "Non-native weights")
    require(model.generation_config.top_k == 64 and model.generation_config.top_p == 0.95, "Wrong sampler")
    rc = runpy.run_path(str(ROOT/"run_bundle/run_cellgemma.py"))
    rc["preflight_finite"](tok, model)

    class Trip(LogitsProcessor):
        def __init__(self):
            self.bad = None
        def __call__(self, input_ids, scores):
            bad = (torch.isnan(scores) | torch.isposinf(scores)).any()
            self.bad = bad if self.bad is None else self.bad | bad
            return scores

    with lock.path_for(lock.RAW).open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, row_fields())
        writer.writeheader()
        pos = 0
        for idx, batch in enumerate(batches):
            deadline.batch(len(batches)-idx)
            trip = Trip()
            torch.cuda.reset_peak_memory_stats()
            per, dt, _, n = core.generate_batched(tok, model, batch, core.batch_seed(batch),
                                                 logits_processor=LogitsProcessorList([trip]))
            finite = trip.bad is not None and not bool(trip.bad.item())
            peak = torch.cuda.max_memory_allocated()/1e9
            require(len(per) == len(batch) and dt > 0 and n == 3*len(batch), "Broken batch")
            nt = [x[1] for group in per for x in group]
            for group in per:
                meta = plan[pos]
                pos += 1
                require(len(group) == 3, "Incomplete repeats")
                for rep, (text, count, finished) in enumerate(group):
                    up, down = rc["parse_signed"](text)
                    writer.writerow(dict(**meta, execution_sha256=ex, conc_uM=5, rep=rep,
                         **runtime_metadata(), new_tokens=count, finished_eos=int(finished),
                         gen_seconds_batch=dt, n_up=len(up), n_down=len(down), raw_text=text,
                         utc_time=core.now_utc(), finite_ok=int(finite), agg_tok_per_s=sum(nt)/dt,
                         steps_per_s=max(nt)/dt, peak_mem_gb=peak,
                         error="" if finite else "nonfinite_logits", conds_in_batch=len(batch),
                         s_per_condition_amortized=dt/len(batch)))
            handle.flush()
            os.fsync(handle.fileno())
            require(finite, "Nonfinite logits")
            print(core.now_utc(), pos*3, "of 915 saved", flush=True)
        require(pos == 305, "Incomplete plan")
    lock.write_once(DONE, dict(execution_sha256=ex, raw_sha256=lock.sha(lock.path_for(lock.RAW).read_bytes()),
                               utc=core.now_utc(), generations=915))


def verify_rows(raw, plan, ex):
    """Compare every row to the exact precommitted order, including tokenizer IDs and seeds."""
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8"), newline=""))
    require(reader.fieldnames == row_fields(), "Wrong or ambiguous output fields")
    require(len(plan) == 305, "Incomplete schedule")
    n = 0
    byline = defaultdict(lambda:dict(draws=0, capped=0, called=0))
    for n, r in enumerate(reader, 1):
        require(n <= 915 and None not in r and None not in r.values(), "Unexpected or truncated row")
        expected = plan[(n-1)//3]
        require(all(str(v) == r[k] for k,v in expected.items()) and r["rep"] == str((n-1)%3),
                f"Order, seed or prompt mismatch at row {n}")
        require(r["execution_sha256"] == ex and r["conc_uM"] == "5" and r["finite_ok"] == "1"
                and not r["error"] and 1 <= int(r["new_tokens"]) <= 1024
                and r["finished_eos"] in {"0","1"}, "Generation failure")
        require(all(r[k] == v for k, v in runtime_metadata().items()) and
                int(r["conds_in_batch"])*3 == expected["batch_size"], "Runtime metadata mismatch")
        for k in ("gen_seconds_batch", "peak_mem_gb", "agg_tok_per_s", "steps_per_s", "s_per_condition_amortized"):
            value = D(r[k])
            require(value.is_finite() and value > 0, "Invalid generation telemetry")
        parsed = signed_calls(r["raw_text"])
        require(len(parsed["+"]) == int(r["n_up"]) and len(parsed["-"]) == int(r["n_down"]),
                "Signed call count mismatch")
        g = byline[r["cell_line"]]
        g["draws"] += 1
        g["called"] += int(r["n_up"]) + int(r["n_down"])
        g["capped"] += int(r["finished_eos"] == "0")
    require(n == 915, "Missing outputs")
    return dict(byline)


def bridge_ranks(raw):
    import numpy as np
    import EXPLORATORY_thyroid_round2 as r2
    hg = r2.R1.Hgnc()
    hist = r2.R1.build_predictions(hg)
    vectors, outside = r2.build_new_vectors(hg, hist, io.BytesIO(raw))
    panel = {r["drug"] for r in lock.rows("grid.tsv") if r["role"] == "panel"}
    require(hist["n_candidates"] == 146 and set(hist["drugs"]) == panel, "Wrong historical panel")
    ranks = {}
    for line, drug in sorted(lock.BRIDGES):
        p = r2.R1.rank_rows_unit(hist["P"][line].astype(np.float64))
        rho = p @ r2.unit_rank_safe(vectors[line, drug])
        ranks[line+"|"+drug] = int(r2.R1.rank_pessimistic(rho, hist["didx"][drug]))
    return ranks, outside


def check(plan, ex, active):
    lock.unused(lock.GATE, lock.PRED, lock.MEASURED, lock.GUARD, lock.RESULT)
    raw = lock.path_for(lock.RAW).read_bytes()
    start = lock.decode(lock.path_for(STAMP).read_bytes())
    finish = lock.decode(lock.path_for(DONE).read_bytes())
    require(start["execution_sha256"] == ex == finish["execution_sha256"]
            and start["plan_sha256"] == lock.sha(lock.encode(plan))
            and finish["raw_sha256"] == lock.sha(raw) and finish["generations"] == 915,
            "Missing or inconsistent worker records")
    require(start["deadline"] == start["billing_start"] + spending.window(**start["charges"]),
            "Worker billing window mismatch")
    byline = verify_rows(raw, plan, ex)
    ranks, outside = bridge_ranks(raw)
    report = dict(passed=True, prompts_verified=True, bridge_ranks=ranks, raw_sha256=lock.sha(raw),
                  execution_sha256=ex, by_line=byline, out_of_vocabulary=outside)
    # Independently validate the locked generation checks before recording a passing gate.
    try:
        lock.model_report(raw, lock.encode(report), active, lock.references(), lock.lock_digest(), ex)
    except Exception as e:
        lock.write_once(lock.GATE, {**report,"passed":False,"error":str(e)})
        raise
    lock.write_once(lock.GATE, report)
    print("Generation checks passed. Next stage is the locked model-only capture.")


def tokenizer(folder):
    from transformers import AutoTokenizer, __version__
    require(__version__ == ENV["transformers"], "Wrong transformers version")
    tok = AutoTokenizer.from_pretrained(folder, local_files_only=True, trust_remote_code=False)
    require(tok.pad_token_id == 0 and tok.eos_token_id == 1 and tok.bos_token_id == 2, "Special token IDs")
    return tok


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["plan", "preflight", "generate", "check"])
    parser.add_argument("--assets", type=Path)
    parser.add_argument("--baselines", type=Path)
    parser.add_argument("--structures", type=Path)
    parser.add_argument("--billing-start", type=int, help="Unix seconds before this allocation request")
    parser.add_argument("--all-in-hourly", help="Current USD rate including storage and fees")
    parser.add_argument("--prior-usd", help="All previous charges for this approval, including failed probes")
    parser.add_argument("--prior-seconds", type=int, help="Total already billed seconds across prior attempts")
    parser.add_argument("--fixed-usd", help="Upper bound on non-hourly charges for this allocation")
    args = parser.parse_args()
    require(sys.flags.optimize == 0 and sys.flags.isolated, "Run in isolated mode with -I and without -O")
    lock.lock_digest()
    if args.stage == "plan":
        require(args.baselines and args.structures, "Supply reviewed inputs for offline planning")
        profiles = lock.decode(args.baselines.read_bytes())
        compounds = lock.decode(args.structures.read_bytes())
    else:
        require(not args.baselines and not args.structures, "No input overrides after qualification")
        ex, active, profiles, compounds, expected = execution("check" if args.stage == "check" else "generate")
    if args.stage == "generate":
        charges = dict(all_in_hourly=args.all_in_hourly, prior_usd=args.prior_usd,
                       prior_seconds=args.prior_seconds, fixed_usd=args.fixed_usd)
        deadline = worker_deadline(args.billing_start, charges)
        deadline.batch(20)
    lines = inputs(profiles, compounds)
    require(args.assets is not None, "Local pinned assets required")
    assets(args.assets, full=args.stage in {"preflight","generate"})
    tok = tokenizer(args.assets)
    batches = build_batches(lines, compounds, tok)
    plan = schedule(batches)
    check_bridge_tokens(plan)
    if args.stage == "plan":
        print(lock.encode(plan).decode(), end="")
        return
    require(expected == plan, "Retokenized plan differs from committed prompt hashes or batch order")
    if args.stage == "preflight":
        print("Offline input checks passed. Verify rate, watchdog and authorization separately.")
    elif args.stage == "generate":
        deadline.batch(len(batches))
        run_worker(batches, plan, tok, args.assets, ex, args.billing_start, charges, deadline)
    else:
        check(plan, ex, active)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError, KeyError) as exc:
        raise SystemExit(f"STOP. {exc}") from None
