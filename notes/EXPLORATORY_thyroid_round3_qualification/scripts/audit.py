"""Check a dated public-metadata snapshot against the Round 3 lock. No inference."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parents[1]
MANIFEST = "2fc048a9de000d4a9a5945ffda60dbd07b32d85521364d34ed5a080cfd3510c8"
DEFAULT = HERE.parents[1] if HERE.parent.name == "notes" else HERE.parent / "EXPLORATORY_thyroid_round3_lock"

def require(value, why):
    if not value:
        raise ValueError(why)

def data(name):
    return json.loads((HERE / "evidence" / name).read_text(encoding="utf-8"))

def rows(path, sep="\t"):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=sep))

def unique(records, key):
    result = {r[key]: r for r in records}
    require(len(result) == len(records) and all(result), f"Duplicate or empty {key}")
    return result

def write(out, name, records):
    with (out / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)

def lock(root):
    path = root / "notes/EXPLORATORY_thyroid_round3_LOCK_SHA256.txt"
    require(hashlib.sha256(path.read_bytes()).hexdigest() == MANIFEST, "Analysis manifest mismatch")
    count = 0
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        sha, name = line.split(maxsplit=1)
        require(hashlib.sha256((root / name).read_bytes()).hexdigest() == sha, name)
        count += 1
    require(count == 21, "Incorrect manifest length")
    loc = root / "data/EXPLORATORY_thyroid_round3"
    candidates = unique(rows(loc / "candidates.tsv"), "id")
    samples = unique(rows(loc / "samples.tsv"), "identifier")
    grid = rows(loc / "grid.tsv")
    require(len(candidates) == len({c["project"] for c in candidates.values()}) == 12, "Projects")
    require(len(grid) == len({(g["line"], g["drug"]) for g in grid}) == 305, "Grid")
    require(all(g["planned_repeats"] == "3" for g in grid), "Repeats")
    require(len(samples) == 66, "Label count")
    print("21 locked analysis files match. 12 projects, 66 labels, 305 conditions x 3 = 915 planned outputs.")
    return candidates, samples

# These patterns identify the submitted arms only. They never infer dose, culture provenance or exposure time.
TITLE = {
    "T1": (r"P_[12]", r"B_[12]"),
    "T2": (r"TPC1 - DMSO - rep[12] \[RNA-seq\]", r"TPC1 - Nutlin - rep[12] \[RNA-seq\]"),
    "T3": (r"DMSO_24h_[123] \(gene\)", r"RPI_24h_[123] \(gene\)"),
    "T4": (r"TPC1 untreated #[12]", r"TPC1 10 um Y15 #[12]"),
    "T5": (r"TPC-1 cells, parent cells #[123]", r"TPC-1 cells, treated with selpercatinib for 48 h #[123]"),
    "T6": (r"TPC_NC[1-4]", r"TPC_GA[1-4]"),
    "CAL1": (r"DMSO_[123]", r"EC50_[123]"),
    "CAL2": (r"CAL62_C_[123]", r"CAL62_20uM_[123]"),
    "CAL3": (r"CAL62 DMSO[123]", r"CAL62 B50r[123]"),
    "KH1": (r"KHM-5M, DMSO, rep[123]", r"KHM-5M, GDC-0994, rep[123]"),
    "KH2": (r"C[123]", r"B[123]"),
    "KH3": (r"SS0_[12]_1", r"SS5_[12]_1")
}

def inventory(candidates, samples, out):
    meta = unique(data("samples.json"), "identifier")
    ena = unique(data("runs.json")["records"], "run_accession")
    require(meta.keys() == samples.keys(), "Archive coverage")
    arms, aliases, all_runs, all_files, biosamples = Counter(), Counter(), set(), set(), set()
    totals = Counter()
    result = []
    for name, row in samples.items():
        sid, arm = row["id"], row["arm"]
        m = meta[name]
        require(m["id"] == sid and arm in ("control", "treated"), name)
        require(m["accession"] == (name if name.startswith("GSM") else row["biosample"]), name)
        require(m["accession"] in m["source"], name)
        require(re.fullmatch(TITLE[sid][int(arm == "treated")], m["title"]), name + " arm")
        arms[sid, arm] += 1
        aliases[sid, m["title"]] += 1
        runs = list(filter(None, row["sequencing_runs"].split("|")))
        require(len(runs) == int(row["n_runs"]), name + " run count")
        if not runs:
            require(sid in ("T3", "T4") and m["array_or_sequence_platform"] == row["platform"], name)
        else:
            require(row["biosample"] and row["biosample"] not in biosamples, name + " BioSample")
            biosamples.add(row["biosample"])
            if name.startswith("GSM"):
                require(all(any(v.endswith(token) for v in m["relations"])
                            for token in (row["experiment"], row["biosample"])), name + " links")
            else:
                require(runs == [name], name + " raw sample")
        size = 0
        for run in runs:
            require(run not in all_runs, run)
            require(run in ena, "Missing ENA record " + run)
            all_runs.add(run)
            r = ena[run]
            for ena_key, lock_key in (("sample_accession", "biosample"), ("study_accession", "project"),
                                      ("experiment_accession", "experiment")):
                require(r[ena_key] == row[lock_key], run + " " + ena_key)
            require((r["library_strategy"], r["library_source"]) == ("RNA-Seq", "TRANSCRIPTOMIC"), run)
            files, sizes, digests = [r[k].split(";") for k in ("fastq_ftp", "fastq_bytes", "fastq_md5")]
            require(len(files) == len(sizes) == len(digests) > 0, run + " file metadata")
            for file, n, digest in zip(files, sizes, digests):
                require(run in file and int(n) > 0 and re.fullmatch("[a-f0-9]{32}", digest), run)
                require(digest not in all_files, run + " repeated published file checksum")
                all_files.add(digest)
                size += int(n)
        if sid == "CAL1":
            label = " ".join(m["description"])
            require("48h" in label and ("0.1% DMSO" if arm == "control" else "8.8") in label, name)
        if sid == "CAL3" and arm == "treated":
            require("treatment: Baicalin 50M" in m["attributes"], "Changed CAL3 metadata")
        desc = m["description"]
        warning = ""
        if sid == "KH1" and arm == "treated":
            require(desc == ["KHM_5M_T1"], "Recheck the KH1 column ambiguity")
            warning = "Shared GEO description. Require labeled crosswalk or process distinct runs."
        if len(runs) > 1:
            warning = "Combine technical runs within one sample."
        if sid in ("T6", "CAL1", "CAL2", "CAL3"):
            totals["raw"] += size
        totals["all"] += size
        result.append(dict(id=sid, arm=arm, identifier=name, archive_title=m["title"],
                           description=" | ".join(desc), run_accessions="|".join(runs),
                           listed_fastq_bytes=size, note=warning, source=m["source"]))
    require(ena.keys() == all_runs and len(all_runs) == 58 and len(biosamples) == 56, "Run coverage")
    require(all(v == 1 for v in aliases.values()), "Duplicate sample titles in project")
    for sid, cand in candidates.items():
        for arm in ("control", "treated"):
            require(arms[sid, arm] == int(cand[arm]) >= 2, sid + " " + arm)
    require({r["identifier"] for r in result if "|" in r["run_accessions"]} ==
            {"GSM5740091", "GSM5740093"}, "Split libraries")
    write(out, "sample_map.tsv", result)
    print("All 66 sample titles match selected arms. 10 arrays. 56 RNA libraries link to 58 runs.")
    print(f"{len(all_files)} distinct archive-reported FASTQ checksums. No raw reads downloaded.")
    print(f"Raw-only route {totals['raw']/1e9:.2f} GB. All RNA libraries {totals['all']/1e9:.2f} GB compressed.")
    print("GSM8209237-39 share KHM_5M_T1. Separate RNA runs do not establish independent cultures.")

def key(smiles):
    mol = Chem.MolFromSmiles(smiles)
    require(mol is not None, "Invalid chemical representation")
    return Chem.MolToInchiKey(mol)

def chemistry(root, candidates, out):
    d, supplied = data("structure_records.json"), data("products.json")
    panel = unique(rows(root / "drug_panel.csv", ","), "drug_name")
    prior = unique(rows(root / "data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv"), "drug")
    caveats = d["caveats"]
    results = []
    for sid, c in candidates.items():
        pc = d["pubchem"][sid]
        require(key(pc["SMILES"]) == pc["InChIKey"], sid + " PubChem")
        ref = d["y15_parent"]["data"] if sid == "T4" else pc
        expected = ref["InChIKey"]
        require(key(ref["SMILES"]) == expected, sid + " reference")
        if sid == "T3":
            second = supplied[sid]
        else:
            matches = d["chembl"][sid]["matches"]
            require(len(matches) == 1, sid + " ChEMBL")
            second = matches[0]
        require(key(second["smiles"]) == second["key"] == expected, sid + " secondary record")
        if sid in ("T2", "KH2"):
            require(key(panel[c["drug"]]["smiles"]) == expected, sid + " panel")
        if sid == "T4":
            require(key(prior["Y15"]["model_smiles"]) == expected != pc["InChIKey"], "Y15 salt")
        if sid == "KH3":
            require(ref["SMILES"].count("[Na+]") == 2, "Selenite salt")
        vendor_check = ""
        if sid in supplied:
            item = supplied[sid]
            if "cas_lookup" in item:
                lookup = item["cas_lookup"]
                require(key(lookup["SMILES"]) == lookup["InChIKey"] == expected, sid + " CAS")
            if "smiles" in item:
                actual = key(item["smiles"])
                require(item["key"] == expected, sid + " catalog key")
                if sid == "KH1":
                    require(actual != expected and actual[:14] == expected[:14], "Recheck GDC-0994 chirality")
                    vendor_check = "Supplied text lacks stereochemistry"
                else:
                    require(actual == expected, sid + " product record")
                    vendor_check = "Record agrees"
        disposition = {"T1": "Ring stereochemistry unresolved", "T3": "Study preparation unresolved",
                       "CAL3": "Archive versus paper unresolved"}.get(sid, "Check study evidence separately")
        results.append(dict(id=sid, drug=c["drug"], cid=ref["CID"], reference_key=expected,
                            second_record=second.get("chembl_id", second.get("catalog")), product=vendor_check,
                            caution=disposition))
    alt = d["pralsetinib"]
    for case, other in (("T1", alt), ("T3", caveats["t3mol"])):
        x = d["pubchem"][case]["InChIKey"]
        y = key(other.get("SMILES", other.get("smiles")))
        require(y == other.get("InChIKey", other.get("key")) and x[:14] == y[:14] and x != y, case)
    require(key(caveats["t1sm"]["SMILES"]) != caveats["t1sm"]["InChIKey"], "BLU667 vendor encoding")
    for name in ("rpiSalt", "rpiSM", "t1cis"):
        require(key(caveats[name]["SMILES"]) == caveats[name]["InChIKey"] ==
                d["pubchem"]["T1" if name == "t1cis" else "T3"]["InChIKey"], name)
    a, b = [key(caveats[n]["SMILES"]) for n in ("cal3baie", "cal3mce")]
    require(a == b and a[:14] != d["pubchem"]["CAL3"]["InChIKey"][:14], "Baicalin / baicalein")
    write(out, "structures.tsv", results)
    print("RDKit", rdBase.rdkitVersion, "reconstructed 12 reference keys and checked alternative records.")
    print("Chemical records do not establish the experimental preparation. T1, T3 and CAL3 stay unresolved.")

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--repo", type=Path, default=DEFAULT)
    p.add_argument("--out", type=Path, default=HERE / "checks")
    opts = p.parse_args()
    opts.out.mkdir(parents=True, exist_ok=True)
    candidates, samples = lock(opts.repo)
    inventory(candidates, samples, opts.out)
    chemistry(opts.repo, candidates, opts.out)
    print("Snapshot integrity checks completed. HOLD. No launch approval or execution file is produced.")

if __name__ == "__main__":
    main()
