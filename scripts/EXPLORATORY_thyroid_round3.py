"""Guarded Round 3 analysis. This program has no GPU or network entry point."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from EXPLORATORY_thyroid_round3_stats import overlap, require, score, signed_calls

TAG = "thyroid-round3-analysis-v1"
LOCK = Path("notes/EXPLORATORY_thyroid_round3_LOCK_SHA256.txt")
EXEC = Path("notes/EXPLORATORY_thyroid_round3_EXECUTION.json")
DATA = Path("data/EXPLORATORY_thyroid_round3")
OUT = Path("results/EXPLORATORY_thyroid_round3")
PRED = OUT / "overlap.json"
GUARD = OUT / "score_started.json"
RESULT = OUT / "test_result.json"
RAW = OUT / "generations.csv"
GATE = OUT / "ggen.json"
MEASURED = OUT / "measured_ranks.json"
REQUIRED = {"qualification", "baselines", "structures", "prompt_hashes", "runner",
            "bridge_checker", "sample_map", "readers", "rank_builder", "environment"}
BRIDGES = {("8505C", "Dabrafenib"), ("8505C", "NU7441"), ("CAL-62", "Dabrafenib")}


def sha(content):
    return hashlib.sha256(content).hexdigest()


def path_for(rel):
    p = ROOT / rel
    require(p.resolve().is_relative_to(ROOT) and not p.is_symlink(), "invalid path")
    return p


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args], stderr=subprocess.PIPE)


def committed(rel, rev="HEAD"):
    data = path_for(rel).read_bytes()
    require(git("show", f"{rev}:{rel}") == data == git("show", f"HEAD:{rel}"),
            f"uncommitted or altered file {rel}")
    return data


def lock_digest():
    git("merge-base", "--is-ancestor", TAG, "HEAD")
    content = committed(LOCK, TAG)
    seen = set()
    for line in content.decode().splitlines():
        if not line or line.startswith("#"):
            continue
        digest, rel = line.split("  ", 1)
        require(rel not in seen and sha(path_for(rel).read_bytes()) == digest,
                f"lock mismatch {rel}")
        seen.add(rel)
    require(str(Path(__file__).resolve().relative_to(ROOT)) in seen, "unlocked scorer")
    return sha(content)


def stage_file(rel, parent):
    """A later stage must have its own commit and still match its original contents."""
    history = git("log", "--format=%H", f"{parent}..HEAD", "--", str(rel)).splitlines()
    require(len(history) == 1, f"need one new, unmodified committed {rel} after {parent}")
    commit = history[0].decode()
    git("merge-base", "--is-ancestor", parent, commit)
    return committed(rel, commit), commit


def no_duplicates(pairs):
    require(len(dict(pairs)) == len(pairs), "duplicate JSON field")
    return dict(pairs)


def decode(raw):
    return json.loads(raw, object_pairs_hook=no_duplicates)


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def write_once(rel, data):
    dest = path_for(rel)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("xb") as handle:
        handle.write(encode(data))


def unused(*paths):
    for p in paths:
        require(not path_for(p).exists() and not git("log", "-1", "--format=%H", "--", str(p)),
                f"stage already recorded or out of sequence {p}")


def rows(name):
    with path_for(DATA / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def references():
    profiles = {}
    with zipfile.ZipFile(path_for("run_bundle.zip")) as bundle:
        for row in rows("references.tsv"):
            item = decode(bundle.read(row["member"]))
            src = [gene.upper() for gene in item["source"]]
            require(item["model_id"] == row["model_id"] and item["cell_line"] == row["line"]
                    and len(src) == len(set(src)) == 1000
                    and sha(("\n".join(src) + "\n").encode()) == row["source_sha256"],
                    "reference differs from frozen list")
            if row["role"] == "reference":
                profiles[row["line"]] = set(src)
    require(len(profiles) == 12 and not set(profiles) & {"CAL-62", "TPC-1", "KHM-5M"},
            "target line in reference set or missing list")
    return profiles


def design():
    cases = {r["id"]: r for r in rows("candidates.tsv")}
    grid = rows("grid.tsv")
    samples = rows("samples.tsv")
    require(len(cases) == 12 and len(grid) == 305 and len(samples) == 66, "invalid plan")
    require(len({r["identifier"] for r in samples}) == 66, "duplicate sample")
    require(len({r["project"] for r in cases.values()}) == 12, "duplicate project")
    require(len({(r["line"], r["drug"]) for r in grid}) == 305, "duplicate condition")
    require({(r["line"],r["drug"]) for r in grid if r["role"] == "bridge"} == BRIDGES,
            "bridge mismatch")
    require(all(r["planned_repeats"] == "3" for r in grid), "repeat count")
    require(Counter(r["candidate_id"] for r in grid if r["candidate_id"])
            == Counter(cases.keys()), "case mapping")
    for r in grid:
        i = r["candidate_id"]
        if i:
            c = cases[i]
            require((r["line"], r["drug"]) == (c["line"], c["drug"])
                    and c["panel_size"] == ("146" if r["role"] == "panel" else "147"),
                    "case or panel mismatch")
    for i, c in cases.items():
        counts = Counter(r["arm"] for r in samples if r["id"] == i
                         and all(r[k] == c[k] for k in ("line", "project", "archive")))
        require(counts == {a:int(c[a]) for a in ("control", "treated")}, "sample map")
    return cases, grid


def select(cases, grid, exclusions):
    require(isinstance(exclusions, dict) and exclusions.keys() <= cases.keys()
            and all(isinstance(v, str) and v.strip() for v in exclusions.values()), "bad exclusions")
    kept = {i:c for i,c in cases.items() if i not in exclusions}
    counts = Counter(c["line"] for c in kept.values())
    require(counts and min(counts.values()) >= 3, "remove any entire underfilled line before launch")
    active = {}
    for r in grid:
        i, line = r["candidate_id"], r["line"]
        # A qualified panel must still contain all 146 drugs, including non-study decoys.
        if (r["role"] == "bridge" or (r["role"] == "panel" and line in counts) or i in kept):
            active[line, r["drug"]] = i if i in kept else ""
    return kept, active


def execution(digest, cases, grid):
    require(path_for(EXEC).is_file(), f"HOLD. No qualified execution record at {EXEC}")
    raw, commit = stage_file(EXEC, TAG)
    data = decode(raw)
    require(data["analysis_sha256"] == digest and data["state"] == "QUALIFIED",
            "execution record is not qualified for this lock")
    require(set(data["files"]) >= REQUIRED, "incomplete execution record")
    for item in data["files"].values():
        rel = Path(item["path"])
        require(not rel.is_absolute() and ".." not in rel.parts and
                sha(committed(rel, commit)) == item["sha256"], f"execution file changed {rel}")
    kept, active = select(cases, grid, data["excluded"])
    require(data["generations"] == 3 * len(active), "wrong generation count")
    require(not git("log", "-1", "--format=%H", commit, "--", str(OUT)),
            "study output recorded before or with execution lock")
    return kept, active, sha(raw), commit


def model_report(raw, gate_raw, active, profiles, analysis_digest, exec_digest):
    """No measured outcome argument. Validate all expected keys before computing the feature."""
    gate = decode(gate_raw)
    require(gate["raw_sha256"] == sha(raw) and gate["execution_sha256"] == exec_digest
            and gate["passed"] is True and gate["prompts_verified"] is True, "G-gen failed")
    ranks = gate["bridge_ranks"]
    require(set(ranks) == {"|".join(pair) for pair in BRIDGES} and
            all(type(v) is int and 1 <= v <= 146 for v in ranks.values())
            and sum(v <= 14 for v in ranks.values()) >= 2, "bridge ranks failed")
    seen, calls = set(), defaultdict(dict)
    bridge_calls = bridge_caps = 0
    records = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""))
    require(records.fieldnames and len(set(records.fieldnames)) == len(records.fieldnames),
            "duplicate or absent headers")
    for r in records:
        pair = r["cell_line"], r["drug_name"]
        rep = int(r["rep"])
        require(None not in r and pair in active and rep in range(3)
                and (pair,rep) not in seen, "unexpected or duplicated generation")
        seen.add((pair,rep))
        require(r["finite_ok"] == "1" and r["error"] == "" and F(r["conc_uM"]) == 5
                and r["finished_eos"] in ("0", "1") and 1 <= int(r["new_tokens"]) <= 1024,
                "generation failure or wrong settings")
        parsed = signed_calls(r["raw_text"])
        require(len(parsed["+"]) == int(r["n_up"]) and len(parsed["-"]) == int(r["n_down"]),
                "parser count mismatch")
        if pair in BRIDGES:
            bridge_calls += len(parsed["+"]) + len(parsed["-"])
            bridge_caps += int(r["finished_eos"] == "0")
        if active[pair]:
            calls[active[pair]][rep] = parsed["-"]
    require(len(seen) == 3 * len(active), "incomplete grid")
    # Measured on original 8505C and CAL-62 panel generations, excluding DMSO.
    for observed, historical in ((bridge_calls, 422029), (bridge_caps, 848)):
        require(4 * abs(876 * observed - 9 * historical) <= 9 * historical, "bridge drift")
    return dict(analysis_sha256=analysis_digest, execution_sha256=exec_digest,
                raw_sha256=sha(raw), gate_sha256=sha(gate_raw), generations=len(seen),
                features={i:overlap(v, profiles) for i,v in sorted(calls.items())})


def run(stage):
    digest = lock_digest()
    profiles = references()
    cases, grid = design()
    print(f"Analysis verified {digest}. {len(profiles)} references, {len(cases)} candidates.")
    if stage == "verify-lock":
        return
    kept, active, ex, ex_commit = execution(digest, cases, grid)
    if stage == "preflight":
        unused(RAW, GATE, PRED, MEASURED, GUARD, RESULT)
        print(f"Execution record verified for {3 * len(active)} outputs. No rental or spending action.")
        return
    if stage == "capture":
        unused(PRED, MEASURED, GUARD, RESULT)
    else:
        unused(GUARD, RESULT)
    report = model_report(path_for(RAW).read_bytes(), path_for(GATE).read_bytes(),
                          active, profiles, digest, ex)
    if stage == "capture":
        write_once(PRED, report)
        print(f"Commit {PRED} before acquiring outcomes.")
        return
    recorded, commit = stage_file(PRED, ex_commit)
    require(recorded == encode(report), "model report mismatch")
    require(not git("log", "-1", "--format=%H", commit, "--", str(MEASURED)),
            "outcome recorded before or with model report")
    if stage == "before-measurement":
        unused(MEASURED)
        print("Committed model-only report verified.")
        return
    require(stage == "score" and path_for(MEASURED).is_file(), "missing measured ranks")
    # Reserve the single attempt before reading any measured ranks.
    write_once(GUARD, dict(analysis_sha256=digest, prediction_commit=commit))
    raw = path_for(MEASURED).read_bytes()
    measured = decode(raw)
    require(measured["overlap_sha256"] == sha(recorded), "wrong model report")
    result = score(kept, report["features"], measured["gates"], measured["ranks"])
    result.update(analysis_sha256=digest, execution_sha256=ex, measured_sha256=sha(raw),
                  overlap_sha256=sha(recorded), prediction_commit=commit)
    write_once(RESULT, result)
    print(f"One analysis recorded at {RESULT}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("verify-lock", "preflight", "capture",
                                          "before-measurement", "score"))
    try:
        run(parser.parse_args().stage)
    except (ValueError, OSError, KeyError, TypeError, AttributeError, ZeroDivisionError,
            subprocess.CalledProcessError, zipfile.BadZipFile) as error:
        sys.exit(f"STOP. {error}")
