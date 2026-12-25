"""Historical controls and post hoc overlap. Accept no new outputs or treatment profiles."""
import argparse
import csv
import hashlib
import json
import runpy
import sys
import zipfile
from fractions import Fraction as F
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import DEFAULT, HERE, lock, require, rows, write

def analyze(repo, out):
    lock(repo)
    sys.path.insert(0, str(repo / "scripts"))
    import EXPLORATORY_thyroid_round2 as r2
    r1 = r2.R1
    require(r2.REPO == repo and not r2.verify_lock()[1], "Unexpected module location or lock")
    old = repo / "results/EXPLORATORY_thyroid_reality_check"
    later = repo / "results/EXPLORATORY_thyroid_round2"
    manifest = {
        r2.NEW_CSV: "f65420d42234dc53c88b5ac575f7912e7f53e1321e31756c0627ff8a855bef99",
        later/"new_runs/shard_00.n01.state.json": "6db8493cbbf72bd819853e5cf08b305e0ee14d32982bcc16b62339d4084643f2",
        later/"pair_results.json": "6c408419e417bafec908eb57bdad5b243b1b906a9bf9aa42b93b20181ae9b61d",
        later/"ggen_report.json": "7432a036a12ef18577c8ea37eeb747975abd38b3cd087bdcda0eb03bf1ff4626",
        old/"pair_results.json": "d0410f8c95aac7708c3882ac29e816b423a62ed7f54eb08b710810e4626af725",
    }
    for p, digest in manifest.items():
        require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, p.name)
    with zipfile.ZipFile(repo / "run_bundle.zip") as z:
        profiles = {p["cell_line"]: p for p in
                    (json.loads(z.read(n)) for n in z.namelist() if n.endswith(".json"))}
    require(len(profiles) == 13, "Source lists")
    code = runpy.run_path(str(repo/"run_bundle/run_cellgemma.py"))
    panel = {r["drug_name"]: r["smiles"] for r in rows(repo/"drug_panel.csv", ",")}
    smiles = {**panel, **{r["drug"]: r["model_smiles"] for r in rows(r2.NEW_SMILES)}}
    prompt_hashes = json.loads((later/"new_runs/shard_00.n01.state.json").read_text())["prompt_sha256"]
    require(len(prompt_hashes) == 13, "Historical prompt count")
    for k, digest in prompt_hashes.items():
        line, drug = k.split("|")
        profile = profiles[line]
        prompt = code["build_prompt"](drug, smiles[drug], 5, profile["source"], profile["mean_global"])
        require(hashlib.sha256(prompt.encode()).hexdigest() == digest, k)
    print("13 archived Round 2 prompt hashes reproduced. Historical outputs only.")
    # Check the three repeated controls on their own, exactly nine rows.
    grid = rows(repo / "data/EXPLORATORY_thyroid_round3/grid.tsv")
    bridges = {(r["line"], r["drug"]) for r in grid if r["role"] == "bridge"}
    hg = r1.Hgnc()
    hist = r1.build_predictions(hg)
    newer, _ = r2.build_new_vectors(hg, hist)
    expected = {(r["line"], r["drug"]):r["rank"]
                for r in json.loads((later/"ggen_report.json").read_text())["bridging"]}
    require(bridges == set(expected) and hist["n_candidates"] == 146, "Historical controls")
    for line, drug in sorted(bridges):
        sim = r1.rank_rows_unit(hist["P"][line].astype(np.float64)) @ r2.unit_rank_safe(newer[line, drug])
        rank = r1.rank_pessimistic(sim, hist["didx"][drug])
        require(rank == expected[line, drug], "Control rank mismatch")
        print(f"Archived control {line} {drug} similarity rank {rank}/146")
    one = json.loads((old/"pair_results.json").read_text())["pairs"]
    two = json.loads((later/"pair_results.json").read_text())["responses"]
    cases = {k:v for k,v in one.items() if v["tier"] == "primary" and v["informative"]}
    cases.update({k:v for k,v in two.items() if v["is_primary"] and v["informative"]})
    require(len(cases) == 10, "Old comparison count")
    wanted = {(v["line"], v["drug"] if k in one else v["true"][0]): k for k,v in cases.items()}
    require(len(wanted) == len(cases), "Line and drug collision")
    calls = {k:{} for k in cases}
    stats = [[0,0,0], [0,0,0]]
    for f in [*(repo / n for n in r1.RAW_OUTPUTS), r2.NEW_CSV]:
        is_replay = f == r2.NEW_CSV
        with f.open(newline="",encoding="utf-8-sig") as raw:
            for r in csv.DictReader(raw):
                pair = (r["cell_line"], r["drug_name"])
                if (pair in bridges if is_replay else pair[0] in {"8505C","CAL-62"} and pair[1] in panel):
                    v = stats[int(is_replay)]
                    v[0] += 1
                    v[1] += int(r["n_up"]) + int(r["n_down"])
                    v[2] += int(r["finished_eos"] == "0")
                if pair not in wanted or is_replay == (pair[1] in panel):
                    continue
                x, rep = wanted[pair], int(r["rep"])
                require(rep not in calls[x], "Repeated historical generation")
                calls[x][rep] = code["parse_signed"](r["raw_text"])[1]
    require(stats[0] == [876, 422029, 848] and stats[1][0] == 9, "Drift reference")
    print("Archived reference and bridge totals [outputs, called genes, capped]", stats)
    for full, small in zip(stats[0][1:], stats[1][1:]):
        require(4 * abs(876 * small - 9 * full) <= 9 * full, "Historical drift outside bounds")
    results, bysource = [], {s:{} for s in profiles}
    for (line, drug), k in wanted.items():
        require(set(calls[k]) == {0,1,2}, k)
        genes = [g for rep in range(3) for g in calls[k][rep]]
        for s, p in profiles.items():
            source = set(p["source"])
            require(len(source) == 1000, s)
            bysource[s][k] = F(sum(g in source for g in genes), len(genes))
        other = sum(bysource[s][k] for s in profiles if s != line) / 12
        results.append(dict(case=k, line=line, drug=drug, archived_rank=cases[k]["rank"],
                            down_calls=len(genes), own_percent=round(float(100*bysource[line][k]),2),
                            other_12_mean_percent=round(float(100*other),2)))
    ordered = sorted(results,key=lambda r:r["archived_rank"])
    weak = {r["case"] for r in ordered[-4:]}
    for fractions in bysource.values():
        require(min(fractions[k] for k in weak) > max(fractions[k] for k in cases if k not in weak),
                "No strict separation")
    write(out, "archived_overlap.tsv", ordered)
    print("13 correlated reference lists x 10 historical cases. All separate the same four weakest matches.")
    print("Historical descriptive check only. No cutoff, mechanistic conclusion or prospective verdict.")

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--repo", type=Path, default=DEFAULT)
    p.add_argument("--out", type=Path, default=HERE/"checks")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    analyze(args.repo.resolve(), args.out)
