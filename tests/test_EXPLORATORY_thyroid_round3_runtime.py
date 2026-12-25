"""Offline tests. Fake inputs stay in memory. Never dispatch jobs or read treatment measurements."""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import EXPLORATORY_thyroid_round3 as lock
import EXPLORATORY_thyroid_round3_inputs as inp
import EXPLORATORY_thyroid_round3_inference as worker
import EXPLORATORY_thyroid_round3_measure as measure
import EXPLORATORY_thyroid_round3_budget as spending


def test_tpc_explicit_replicates():
    h = ["gene_id", "TPC1R3", "TPC1R2", "TPC1R1", "TPC1R10", "sample10"]
    assert inp.exact_tpc_columns(h) == h[3:0:-1]
    assert inp.exact_tpc_columns([i[0] for i in inp.TPC]) == [i[0] for i in inp.TPC]
    for bad in [h + ["TPC1-rep1"], h + ["TPC1R2"], h[2:], ["sample10", "sample11", "sample12"]]:
        with pytest.raises(ValueError):
            inp.exact_tpc_columns(bad)


class Mapping:
    ensembl = {"ENSG1": "A", "ENSG2": "A", "ENSG3": "B", "ENSG4": "D"}
    def map_symbol(self, gene):
        return gene


def test_linear_before_log_and_equal_sample_weights():
    records = [("ENSG1.1", [1, 0]), ("ENSG2.2", [5, 2]), ("ENSG3", [1, 7]),
               ("ENSG4", [2, 8]), ("ENSG9", [3, 6])]
    mean, qc = inp.linear_means(records, ["B","C","A"], Mapping(), "ensembl", 2)
    np.testing.assert_equal(mean, [4,0,4])
    assert qc["row_counts"] == {"mapped":3, "unmapped":1, "outside_decoder":1}
    assert qc["in_universe"] == [7,9] and qc["sums"] == [12,23]
    assert qc["identical_pairs"] == []


@pytest.mark.parametrize("values", [[1],[-0.1,3],[1,np.nan],[1,np.inf],[0,1]])
def test_invalid_baseline(values):
    with pytest.raises(ValueError):
        inp.linear_means([("ENSG1", values)], ["A","B"], Mapping(), "ensembl", 2)


def test_review_genes_use_raw_tpm_including_genes_outside_decoder():
    records = [("ENSG1", [3, 2]), ("ENSG2", [1, 4]), ("ENSG4", [1, 3]), ("ENSG3", [0, 0])]
    _, qc = inp.linear_means(records, ["A","X"], Mapping(), "ensembl", 2,
                             review_genes=("A","B","D","E"))
    summary = qc["review_genes"]
    assert summary["A"] == {"mapped_rows":2, "mean_tpm":5, "sample_sd":pytest.approx(np.sqrt(2))}
    assert summary["B"]["mean_tpm"] == 0 and summary["D"]["mean_tpm"] == 2
    assert summary["E"] == {"mapped_rows":0}


def test_top_lists_ties_and_positivity():
    names = [f"GENE{i:04}" for i in range(1000,-1,-1)]
    delta = np.zeros(1001)
    delta[0] = 0.01
    x = np.ones(1001)
    out = inp.build_lists(names, delta, x)
    assert out["source"] == sorted(names)[:1000]
    assert out["mean_global"] == [names[0]] + sorted(names)[:999]
    x[:2] = 0
    with pytest.raises(ValueError, match="1000"):
        inp.build_lists(names, delta, x)


def synthetic():
    lines = {k:dict(cell_line=k, model_id="SYNTHETIC-"+k, matrix_sha256="a"*64, state="VERIFIED",
                    source=[f"GENE{k}{i}" for i in range(1000)],
                    mean_global=[f"TEST{k}{i}" for i in range(1000)]) for k in ("TPC-1","KHM-5M")}
    evidence = json.loads((worker.QUAL/"evidence/structure_records.json").read_text())
    drugs = {r["candidate_id"]:dict(state="VERIFIED", evidence="test only",
             smiles=evidence["pubchem"][r["candidate_id"]]["SMILES"])
             for r in lock.rows("grid.tsv") if r["role"] == "off-panel candidate"}
    drugs["T1"]["smiles"] = evidence["pralsetinib"]["smiles"]
    with (ROOT/"data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv").open() as f:
        drugs["T4"]["smiles"] = next(r["model_smiles"] for r in csv.DictReader(f, delimiter="\t")
                                     if r["drug"] == "Y15")
    return lines, drugs


def test_input_identity_guards():
    lines, drugs = synthetic()
    assert len(worker.inputs(lines, drugs)) == 15
    for cid in ("T1","T3","CAL3","KH3"):
        old = drugs[cid]
        drugs[cid] = {**old, "state":"HOLD"}
        with pytest.raises(ValueError, match="Unresolved"):
            worker.inputs(lines, drugs)
        drugs[cid] = {**old, "smiles":"C"}
        with pytest.raises(ValueError, match="Structure mismatch"):
            worker.inputs(lines, drugs)
        drugs[cid] = old
    lines["KHM-5M"]["state"] = "HOLD"
    with pytest.raises(ValueError, match="Unverified baseline"):
        worker.inputs(lines, drugs)


@pytest.fixture(scope="module")
def schedule():
    def fake_tokenizer(text, add_special_tokens):
        assert add_special_tokens is False
        return {"input_ids":[2, *hashlib.sha256(text.encode()).digest()]}
    profiles, drugs = synthetic()
    batches = worker.build_batches({**inp.archived(), **profiles}, drugs, fake_tokenizer)
    return worker.schedule(batches)


def test_full_schedule(schedule):
    assert len(schedule) == len(set(r["token_ids_sha256"] for r in schedule)) == 305
    assert [r["batch_size"] for r in schedule] == 304*[48] + [3]
    assert len({r["batch_index"] for r in schedule}) == 20
    assert [(r["cell_line"], r["drug_name"]) for r in schedule] == [
        (r["line"],r["drug"]) for r in lock.rows("grid.tsv")]
    assert {r["cell_line"]+"|"+r["drug_name"]:r["prompt_sha256"] for r in schedule
            if (r["cell_line"], r["drug_name"]) in lock.BRIDGES} == worker.BRIDGE_HASHES


def test_historical_token_lengths(schedule):
    with pytest.raises(ValueError, match="token length"):
        worker.check_bridge_tokens(schedule)
    lengths = {"Dabrafenib":4146, "NU7441":4130}
    bridge = [{**r, "prompt_tokens":lengths[r["drug_name"]]} for r in schedule
              if (r["cell_line"], r["drug_name"]) in lock.BRIDGES]
    worker.check_bridge_tokens(bridge)
    with pytest.raises(ValueError, match="drug ID"):
        worker.check_bridge_tokens([{**r, "drug_id":"unknown"} for r in bridge])


def artificial_csv(plan, change=None, skip=False):
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf, fieldnames=worker.row_fields())
    w.writeheader()
    for i, meta in enumerate(plan):
        for rep in range(3):
            row = dict(**meta, **worker.runtime_metadata(), rep=rep, execution_sha256="test",
                       conc_uM=5, finite_ok=1, error="", new_tokens=1024, finished_eos=0,
                       raw_text="+A -B +B", n_up=1, n_down=1, conds_in_batch=meta["batch_size"]//3,
                       gen_seconds_batch=2, agg_tok_per_s=10, steps_per_s=1, peak_mem_gb=1,
                       s_per_condition_amortized=1, utc_time="fixture")
            if i == 304 and rep == 2:
                if skip:
                    continue
                row.update(change or {})
            w.writerow(row)
    return buf.getvalue().encode()


def test_verify_915(schedule):
    result = worker.verify_rows(artificial_csv(schedule), schedule, "test")
    assert {k:v["draws"] for k,v in result.items()} == {
        "TPC-1":453, "KHM-5M":444, "CAL-62":12, "8505C":6}
    with pytest.raises(ValueError, match="Missing outputs"):
        worker.verify_rows(artificial_csv(schedule, skip=True), schedule, "test")


@pytest.mark.parametrize("change", [dict(seed=-1), dict(token_ids_sha256="wrong"), dict(rep=1),
    dict(finite_ok=0), dict(gpu_name="wrong"), dict(n_down=2), dict(prompt_sha256="wrong"),
    dict(conc_uM=6), dict(error="failure"), dict(peak_mem_gb="NaN"), dict(new_tokens=1025)])
def test_corrupt_last_row_rejected(schedule, change):
    with pytest.raises(ValueError):
        worker.verify_rows(artificial_csv(schedule, change), schedule, "test")


def test_bridge_replay():
    data = ROOT/"results/EXPLORATORY_thyroid_round2/new_runs/cellgemma_raw_outputs_round2.csv"
    ranks, outside = worker.bridge_ranks(data.read_bytes())
    assert ranks == dict.fromkeys(worker.BRIDGE_HASHES, 1)
    assert outside >= 0


def test_budget_stops():
    assert spending.window("2.20","0",0,"0") == 3600
    for rate, prior, elapsed, fixed in [("NaN","0",0,"0"), ("2.26","0",0,"0"),
            ("0","0",0,"0"), ("2.10","-1",0,"0"), ("2.10",None,0,"0"),
            ("2.10","0",-1,"0"), ("2.10","2.25",0,"0"), ("2.10","0",3600,"0"),
            ("2.10","0",0,"2.12"), ("2.10","0",None,"0")]:
        with pytest.raises(ValueError):
            spending.window(rate, prior, elapsed, fixed)


def test_quote_includes_fees_and_previous_attempts():
    q = spending.quote("2.198334","0",0,"0","2.25")
    assert q == dict(max_seconds=3600, estimate_42min_usd="1.54", estimate_47min_usd="1.73",
                     worst_usd="2.20", delete_by_second=3480, last_batch_by_second=3270)
    assert spending.window("2.25","0.125",10,"0.125") == 3200
    assert spending.window("2.25","0.125",10,"0.125001") == 3199
    assert spending.window("2.10","0.10",360,"0.02") == 3240
    with pytest.raises(ValueError, match="credit"):
        spending.quote("2.20","0",0,"0","2.19")
    with pytest.raises(ValueError, match="full planned"):
        spending.quote("2.20","0.5",0,"0","3")


class Clock:
    def __init__(self):
        self.t = 0
        self.skew = 0
        self.deadline = spending.Deadline(1000,3600,lambda:1000+self.t+self.skew,lambda:self.t)

    def sleep(self, seconds):
        self.t += seconds


def test_batch_budget_reserves_all_remaining_calls_and_rollback():
    c = Clock()
    c.deadline.batch(20)
    c.sleep(1560)
    c.deadline.batch(20)
    c.sleep(1)
    c.skew = -500
    with pytest.raises(ValueError, match="Insufficient"):
        c.deadline.batch(20)
    c.sleep(1709)
    c.deadline.batch(1)
    c.sleep(0.1)
    with pytest.raises(ValueError, match="Insufficient"):
        c.deadline.batch(1)
    with pytest.raises(ValueError, match="future"):
        spending.Deadline(10,1200,lambda:9)
    with pytest.raises(ValueError):
        worker.worker_deadline(1,dict(all_in_hourly="2.19", prior_usd=None, prior_seconds=0, fixed_usd="0"))


class RentalDrill:
    """Provider and worker doubles. No credentials or requests."""
    def __init__(self):
        self.clock = Clock()
        self.record = {"id":"test-pod", "name":"thyroid-r3-test"}
        self.deletions = []
        self.refusals = 0
        self.outage = False

    def inspect(self, pod, timeout):
        assert pod == "test-pod" and 0 < timeout <= 8
        if self.outage:
            raise OSError("provider unavailable")
        return self.record

    def remove(self, pod, timeout):
        assert pod == "test-pod" and 0 < timeout <= 8
        self.deletions.append(self.clock.t)
        if self.refusals:
            self.refusals -= 1
            return  # Acknowledged by the provider but not yet gone.
        self.record = None

    def run(self, poll):
        return spending.supervise(self.clock.deadline, "test-pod", "thyroid-r3-test",
                                  self.inspect, poll, self.remove, self.clock.sleep)


def test_stalled_worker_starts_teardown_two_minutes_early():
    sim = RentalDrill()
    sim.refusals = 2
    assert sim.run(lambda:"running") == "deadline"
    assert sim.deletions == [3480,3482,3484] and sim.record is None


def test_teardown_does_not_treat_errors_as_completion():
    sim = RentalDrill()
    def collector_failed():
        raise RuntimeError("no output")
    with pytest.raises(RuntimeError, match="no output"):
        sim.run(collector_failed)
    assert sim.deletions == [0]
    sim = RentalDrill()
    def loses_provider():
        sim.outage = True
        return "retrieved"
    with pytest.raises(TimeoutError, match="unconfirmed"):
        sim.run(loses_provider)
    assert sim.record is not None and sim.clock.t == 3600


def test_only_exact_new_rental_deleted():
    for k in ("id", "name"):
        sim = RentalDrill()
        sim.record[k] = "some-other-rental"
        with pytest.raises(ValueError, match="ownership"):
            sim.run(lambda:"retrieved")
        assert not sim.deletions
    for status in ("retrieved", "failed"):
        sim = RentalDrill()
        assert sim.run(lambda:status) == status
        assert sim.deletions == [0] and sim.record is None


def test_no_unpinned_assets(tmp_path):
    with pytest.raises(ValueError, match="Missing"):
        worker.assets(tmp_path)
    (tmp_path/"added_tokens.json").write_text("{}")
    with pytest.raises(ValueError, match="Unpinned"):
        worker.assets(tmp_path, full=True)


def test_missing_execution_stops_before_generation(monkeypatch, tmp_path):
    monkeypatch.setattr(lock, "EXEC", lock.DATA/"ABSENT_FOR_TEST.json")
    monkeypatch.setattr(worker, "STAMP", tmp_path/"started.json")
    with pytest.raises(ValueError, match="HOLD"):
        worker.execution("generate")
    assert not worker.STAMP.exists()


def test_sample_accounting():
    samples = lock.rows("samples.tsv")
    cases, _ = lock.design()
    n_runs = n_bio = 0
    for cid in cases:
        subset = [s for s in samples if s["id"] == cid]
        ids = [s["identifier"] for s in subset]
        assert measure.assignment(cid, samples, ids[::-1], "samples") == [[j] for j in ids]
        runs = [s["sequencing_runs"].split("|") for s in subset]
        if runs[0] == [""]:
            continue
        groups = measure.assignment(cid, samples, [j for g in runs for j in g][::-1], "runs")
        assert groups == runs
        n_runs += sum(map(len, groups))
        n_bio += len(groups)
    assert (n_runs,n_bio) == (58,56)


def test_runs_merge_before_scaling():
    samples = lock.rows("samples.tsv")
    cols = [f"SRR172635{i}" for i in range(21,27)]
    groups = measure.assignment("T2",samples,cols,"runs")
    assert groups == [[cols[5]], cols[3:5], [cols[2]], cols[0:2]]
    x = np.array([[1,2,3,4,5,6],[10,9,8,7,6,5]])
    frame = pd.DataFrame(x, index=["A","B"], columns=cols)
    canon, meta = measure.canonical(frame, groups, "counts", "symbol", Mapping())
    total = np.array([[6,9,3,3],[5,13,8,19]])
    np.testing.assert_allclose(canon, np.log2((total+0.5)/(total.sum(axis=0)+1)*1e6))
    assert meta["cultures"] == 4
    with pytest.raises(ValueError, match="normalized"):
        measure.canonical(frame, groups, "rpkm", "symbol", Mapping())
    with pytest.raises(ValueError, match="counts"):
        measure.canonical(frame+0.25, groups, "counts", "symbol", Mapping())


def test_ambiguous_khm_stops_before_values():
    samples = lock.rows("samples.tsv")
    ids = [s["identifier"] for s in samples if s["id"] == "KH1"]
    labels = dict(zip(ids, ["C1","C2","C3"] + ["KHM_5M_T1"]*3))
    for cols in [list(labels.values()), ids[:-1], ["C1","C2","C3","T1","T2","T3"]]:
        gate, _, data = measure.evaluate("KH1", samples, pd.DataFrame(columns=cols),
                                        "labels", "counts", "symbol", Mapping(), {}, labels)
        assert gate == "G3_FAIL" and data is None


def test_measure_gates_and_direction():
    rng = np.random.default_rng(311)
    n = 8333
    genes = [f"X{i:05}" for i in range(n)]
    vidx = {g:i for i,g in enumerate(genes)}
    ctrl = rng.normal(7,0.5,(n,2))
    effect = np.linspace(-2,2,n)
    treated = ctrl + effect[:,None] + rng.normal(0,0.01,(n,2))
    frame = pd.DataFrame(np.column_stack((ctrl,treated)), index=genes, columns=["C1","C2","T1","T2"])
    gate, qc, (cols,z) = measure.response(frame, vidx)
    assert gate == "PASS" and qc["retained"] == 5000 and qc["r_SB"] > 0.99
    assert np.corrcoef(effect[cols],z)[0,1] > 0.8
    assert measure.response(frame.iloc[1:], vidx)[0] == "G0_FAIL"
    frame["T2"] = ctrl[:,1] - effect
    assert measure.response(frame, vidx)[0] == "G1_FAIL"
    frame["T2"] = ctrl[:,1]
    assert measure.response(frame, vidx)[0] == "G1_FAIL"


def test_spearman_signs_ties_and_panel_sizes():
    z = np.arange(12)
    x = np.zeros((149,12))
    x[0] = x[146] = z
    x[1] = x[147] = -z
    assert measure.spearman_ranks(x, z, dict(best=0, last=1, flat=2, a=146,b=147,c=148)) == {
        "best":1, "last":146, "flat":145, "a":2, "b":147, "c":146}
    rng = np.random.default_rng(10)
    x = rng.integers(-3,4,(149,700))
    y = rng.normal(size=700)
    rho = measure.r1.rank_rows_unit(x) @ measure.r1.rank_vec_unit(y)
    expected = {i:1+sum(v >= u for j,v in enumerate(rho[:146]) if i != j) for i,u in enumerate(rho)}
    assert measure.spearman_ranks(x, y, {i:i for i in range(149)}) == expected


def test_matrix_orientation_and_panel_choice():
    drugs = ["Nutlin-3a (-)", "Dabrafenib"] + [f"decoy-{i}" for i in range(144)]
    z = np.arange(12)
    hist = dict(drugs=drugs, didx={d:i for i,d in enumerate(drugs)},
                P={"CAL-62":np.zeros((146,12))}, vidx={str(i):i for i in z})
    cases = {i:c for i,c in lock.design()[0].items() if i in {"T1","T2","T3","CAL1","CAL2","CAL3"}}
    new = {("TPC-1",d):np.zeros(12) for d in drugs}
    new["CAL-62","Dabrafenib"] = z  # bridge must not replace the archived all-zero decoy
    results = {}
    for cid, c in cases.items():
        v = z if cid in {"T1","T2","CAL1","CAL2"} else -z
        new[c["line"],c["drug"]] = v
        results[cid] = ("PASS", {}, (list(range(len(z))), v))
    ranks = measure.rank_matrices(cases, results, hist, new)
    assert ranks["TPC-1"]["T1"] == {"T1":2,"T2":2,"T3":147}
    assert ranks["TPC-1"]["T2"] == {"T1":1,"T2":1,"T3":146}
    assert ranks["TPC-1"]["T3"] == {"T1":147,"T2":147,"T3":1}
    assert ranks["CAL-62"]["CAL1"] == {"CAL1":1,"CAL2":1,"CAL3":147}
    results["CAL1"] = ("G1_FAIL", {}, None)
    assert set(measure.rank_matrices(cases, results, hist, new)) == {"TPC-1"}


def test_supplemental_chemical_identities():
    from rdkit import Chem
    path = ROOT/"notes/EXPLORATORY_thyroid_round3_followup/chemical_checks.tsv"
    with path.open() as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    keys = {r["id"]:Chem.MolToInchiKey(Chem.MolFromSmiles(r["smiles"])) for r in records}
    assert len(records) == len(keys) == len(set(keys.values())) == 7
    assert all(keys[r["id"]] == r["inchi_key"] for r in records)
    assert keys["1WPE73O1WV"] == "GBLBJPZSROAGMF-RWYJCYHVSA-N"
    assert keys["LJ66VPR7DB"] == "JGSMCYNBVCGIHC-QPEQYQDCSA-N"
    assert {r["catalog"]:r["id"] for r in records if r["study"] == "CAL3"} == {
        "HY-N0197":"64982", "HY-N0196":"5281605", "HY-N0159":"11092"}
    for stereo in ("4JW48B3NUQ", "99NP9U3549"):
        profiles, drugs = synthetic()
        drugs["T1"]["smiles"] = next(r["smiles"] for r in records if r["id"] == stereo)
        with pytest.raises(ValueError, match="Structure mismatch T1"):
            worker.inputs(profiles, drugs)


def test_cal3_biosamples_and_sequencing_records():
    path = ROOT/"notes/EXPLORATORY_thyroid_round3_followup/cal3_samples.tsv"
    with path.open() as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    assert len(samples) == len({r["biosample"] for r in samples}) == 24
    expected = {"DMSO", "Baicalin 50M", "Baicalin 100M", "Baicalin 150M"}
    assert {(r["cell_line"],r["treatment_as_deposited"],int(r["replicate"])) for r in samples} == {
        ("CAL-62", treatment, i) for treatment in expected for i in range(1,7)}
    for r in samples:
        assert (r["sra_experiment_uid"] != "-") == (r["ena_run"] != "-") == (int(r["replicate"]) <= 3)
    used = [r for r in samples if r["ena_run"] != "-"]
    assert len({r["ena_run"] for r in used}) == len({r["sra_experiment_uid"] for r in used}) == 12
    selected = {(r["biosample"],r["ena_run"]) for r in used
                if r["treatment_as_deposited"] in {"DMSO","Baicalin 50M"}}
    assert selected == {(s["biosample"],s["sequencing_runs"]) for s in lock.rows("samples.tsv")
                        if s["id"] == "CAL3"}


def test_khm_mixed_assays_have_common_metadata():
    path = ROOT/"notes/EXPLORATORY_thyroid_round3_followup/khm_libraries.tsv"
    with path.open() as handle:
        x = list(csv.DictReader(handle, delimiter="\t"))
    assert len(x) == 13
    for field in ("biosample","experiment","run"):
        assert len(set(r[field] for r in x)) == 13
    assert {(r["source"],r["age"],r["sex"],r["tissue"]) for r in x} == {
        ("GENOMIC","4d","female","connective tissue")}
    assert sum(r["strategy"] == "RNA-Seq" for r in x) == 9
    assert sum(r["strategy"] == "ATAC-seq" for r in x) == 2
    assert [r["run"] for r in x if r["library"] == "KHM5M"] == ["SRR31230473"]
