"""Synthetic tests for both Round 3 endpoints. Never run a model or load treatment results."""
import csv
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial
from pathlib import Path
from random import Random
import io
import subprocess
import sys

import pytest

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "scripts"))
import EXPLORATORY_thyroid_round3 as r
import EXPLORATORY_thyroid_round3_stats as s


def balanced():
    cases, grid = r.design()
    return cases, r.select(cases, grid, {})[1]


def synthetic(cases, reverse=False):
    lines = sorted({v["line"] for v in cases.values()})
    features, ranks, gates = {}, {}, {}
    for line in lines:
        ids = sorted(k for k,v in cases.items() if v["line"] == line)
        ranks[line] = {}
        for j,i in enumerate(ids):
            gates[i] = "PASS"
            features[i] = {"overlap":str(F(len(ids)-j if reverse else j+1, 10))}
            ranks[line][i] = {k: (j+1 if i==k else 100) for k in ids}
    return features, gates, ranks


def test_design():
    cases, active = balanced()
    assert len(active)*3 == 915 and len(cases) == 12
    assert set(active.values()) == set(cases) | {""}
    assert set(k for k,v in cases.items() if v["panel_size"]=="146") == {"T2","KH2"}
    assert all(active[t] == "" for t in r.BRIDGES)
    refs = r.references()
    assert len(refs) == 12 and all(len(genes)==1000 for genes in refs.values())
    assert not set(refs) & {v["line"] for v in cases.values()}


def test_exclusions_do_not_shrink_decoy_panel():
    cases, grid = r.design()
    kept, active = r.select(cases,grid,{"T1":"unresolved structure","T2":"unresolved exposure"})
    assert len(active)==304 and len(kept)==10
    assert active["TPC-1","Nutlin-3a (-)"]==""
    assert ("TPC-1","pralsetinib") not in active
    with pytest.raises(ValueError):
        r.select(cases,grid,{"CAL3":"identity"})
    with pytest.raises(ValueError):
        r.select(cases,grid,{"X":"new"})


def test_parser_and_overlap():
    assert s.signed_calls("-abc +ABC +Q -q junk + - -MT-A -MT-A") == {"+":{"Q"},"-":{"ABC","MT-A"}}
    refs = {i:{"A","B"} if i < 6 else {"A"} for i in range(12)}
    f = s.overlap({0:{"A","B","C"},1:set(),2:{"B"}},refs)
    assert f["denominator"]==48 and F(f["overlap"])==F(1,2)
    assert s.overlap({0:set(),1:set(),2:set()},refs)["overlap"] is None
    with pytest.raises(ValueError):
        s.overlap({0:{"A"},1:{"B"}},refs)


def test_doubled_midranks_and_scale():
    assert s.centered([3,1,3,1,5])==[1,-3,1,-3,4]
    assert s.centered([F(1,146),F(1,147),F(2,146)])==[0,-2,2]
    tied = s.association([1,1,3,4],[1,1,3,4])
    assert sum(tied[i][i] for i in range(4))==F(9,10)
    assert s.exact([tied],True)[1:]==(2,24,F(1,12))


@pytest.mark.parametrize("reverse",[True,False])
def test_two_distinct_endpoints(reverse):
    cases, _ = balanced()
    result = s.score(cases,*synthetic(cases,reverse))
    p, q = result["primary"], result["overlap_test"]
    assert p["p"]=="1/25920" and p["verdict"]=="PASS"
    assert q["total"]==25920 and q["statistic"]==("-1" if reverse else "1")
    assert q["count"]==(25920 if reverse else 1)
    assert q["verdict"]==("NOT SUPPORTED" if reverse else "SECONDARY SIGNAL")


def test_no_rescue_of_primary_by_secondary():
    cases,_ = balanced()
    f,g,m = synthetic(cases)
    for rows in m.values():
        for row in rows.values():
            for i in row:
                if row[i]==100:
                    row[i]=1
    result = s.score(cases,f,g,m)
    assert result["primary"]["verdict"]=="NOT SUPPORTED"
    assert result["overlap_test"]["verdict"]=="SECONDARY SIGNAL"


def test_zero_down_only_affects_secondary():
    cases,_ = balanced()
    f,g,m = synthetic(cases)
    original = s.score(cases,f,g,m)
    f["CAL1"]["overlap"]=None
    new = s.score(cases,f,g,m)
    assert original["primary"] == new["primary"]
    assert new["overlap_test"]["total"] == 4320
    assert new["overlap_test"]["lines"]["CAL-62"]["zero_down"]==["CAL1"]
    for i in f:
        f[i]["overlap"]="1/3"
    assert s.score(cases,f,g,m)["overlap_test"]["verdict"]=="NO VERDICT"


def test_gate_loss_and_minimum_resolution():
    cases,_ = balanced()
    f,g,m = synthetic(cases)
    g["CAL3"]="G1_FAIL"
    g["T1"]="G0_FAIL"
    g["T2"]="G3_FAIL"
    g["T6"]="G1_FAIL"
    g["T3"]="G3_FAIL"
    with pytest.raises(ValueError):
        s.score(cases,f,g,m)
    m={line:matrix for line,matrix in m.items() if line=="KHM-5M"}
    out = s.score(cases,f,g,m)
    for k in ("primary","overlap_test"):
        assert out[k]["total"]==6 and out[k]["verdict"]=="NO VERDICT"


def test_thresholds():
    assert s.decision(1,100)=="PASS"
    assert s.decision(5,100)=="SUGGESTIVE"
    assert s.decision(6,100)=="NOT SUPPORTED"
    assert s.decision(5,100,True,F(1,100))=="SECONDARY SIGNAL"
    assert s.decision(6,100,True,F(1,100))=="NOT SUPPORTED"
    assert s.decision(2,24,True,F(1,12))=="NO VERDICT"


@pytest.mark.parametrize("rank",[0,147,1.0,"1",True,None])
def test_bad_panel_ranks(rank):
    cases,_ = balanced()
    f,g,m = synthetic(cases)
    m["TPC-1"]["T2"]["T2"]=rank
    with pytest.raises(ValueError):
        s.score(cases,f,g,m)


@pytest.mark.parametrize("seed", range(5))
def test_exact_vs_separate_rank_formula(seed):
    """Explicit Cartesian assignments and conventional average ranks, with ties."""
    rng = Random(seed)
    blocks, distributions = [], []
    for n in (6,3,3):
        x,y = [[rng.randint(0,4) for _ in range(n)] for _ in range(2)]
        def ranks(v):
            indices = sorted(range(n), key=v.__getitem__)
            return [F(sum(i+1 for i,k in enumerate(indices) if v[k]==val),v.count(val))-F(n+1,2)
                    for val in v]
        a,b=ranks(x),ranks(y)
        blocks.append(s.association(x,y))
        distributions.append([sum(ai*bi for ai,bi in zip(a,p))*F(12,n*(n*n-1))
                              for p in permutations(b)])
    joint = [sum(p) for p in product(*distributions)]
    obs,n,total,floor=s.exact(blocks,True)
    assert obs==joint[0] and total==len(joint)==25920
    assert n==sum(j>=joint[0] for j in joint)
    assert floor==F(joint.count(max(joint)),len(joint))


def test_primary_vs_direct_permutations():
    rng=Random(121)
    blocks=[[[F(rng.randint(1,100),146+i%2) for j in range(n)] for i in range(n)] for n in (4,3)]
    brute=[sum(blocks[k][i][j] for k,order in enumerate(pair) for i,j in enumerate(order))
           for pair in product(permutations(range(4)),permutations(range(3)))]
    obs,count,total,_=s.exact(blocks,False)
    assert obs==brute[0] and count==sum(v<=obs for v in brute) and total==factorial(4)*factorial(3)


def fake_raw(active, refs, mode="ok"):
    """All counts and calls are synthetic. Seed lists only serve as lookup tables."""
    common=sorted(set.intersection(*refs.values()))
    assert len(common)>=10
    buf=io.StringIO()
    writer=csv.writer(buf)
    writer.writerow("cell_line drug_name rep raw_text n_up n_down finite_ok error conc_uM finished_eos new_tokens".split())
    for k,(pair,i) in enumerate(active.items()):
        for rep in range(3):
            if (k,rep)==(0,0) and mode=="missing":
                continue
            n = 480 if pair in r.BRIDGES else 12
            hit = int(i[-1]) if i else 0
            if mode=="drift" and pair in r.BRIDGES:
                n=10
            tokens=["-"+x for x in common[:hit]]+["-SYNTH_"+str(t) for t in range(n-hit)]
            writer.writerow([*pair,0 if mode=="duplicate" else rep," ".join(tokens),0,n,
                             0 if mode=="nonfinite" else 1,"",10 if mode=="dose" else 5,0,1024])
    return buf.getvalue().encode()


def fake_gate(raw, ex="ex", rank=1):
    return r.encode(dict(passed=True,prompts_verified=True,raw_sha256=r.sha(raw),
                         execution_sha256=ex,bridge_ranks={"|".join(p):rank for p in r.BRIDGES}))


@pytest.mark.parametrize("mode",["missing","duplicate","nonfinite","dose","drift","ranks","hash"])
def test_generation_refusals(mode):
    _,active=balanced()
    refs=r.references()
    raw=fake_raw(active,refs,mode)
    gate=fake_gate(raw,rank=15 if mode=="ranks" else 1)
    with pytest.raises(ValueError):
        r.model_report(raw,gate,active,refs,"analysis","bad" if mode=="hash" else "ex")

def test_archived_bridge_counts():
    calls=[]
    cap=[]
    for folder in ("tierA_runpod","rest_gdsc2_runpod"):
        with (BASE/"results"/folder/"cellgemma_raw_outputs.csv").open() as f:
            for row in csv.DictReader(f):
                if row["cell_line"] in {"8505C","CAL-62"} and row["drug_name"]!="DMSO":
                    calls.append(int(row["n_up"])+int(row["n_down"]))
                    cap.append(row["finished_eos"]=="0")
    assert (len(calls),sum(calls),sum(cap))==(876,422029,848)


@pytest.mark.parametrize("fault",["clean","alter_lock","rehash","changed_repeats","early_outcomes",
                                  "alter_execution","wrong_receipt","premature_score"])
def test_stages_in_scratch_git(tmp_path,fault):
    """Exercise the command line in an isolated repository using synthetic files."""
    def git(*args):
        subprocess.run(["git","-c","user.name=Synthetic test","-c","user.email=test@example.invalid",
                        "-c","commit.gpgsign=false","-c","tag.gpgsign=false",*args],
                       cwd=tmp_path,capture_output=True,check=True)
    def commit():
        git("add",".")
        git("commit","-qm","Synthetic fixture")
    def write(path,raw):
        (tmp_path/path).parent.mkdir(parents=True,exist_ok=True)
        (tmp_path/path).write_bytes(raw)
    def stage(name,success=True,match=""):
        cmd = [sys.executable,"-I","-B","scripts/EXPLORATORY_thyroid_round3.py",name]
        p = subprocess.run(cmd,cwd=tmp_path,capture_output=True,text=True)
        assert (p.returncode==0)==success, (name,p.stdout,p.stderr)
        assert match in p.stderr and "Traceback" not in p.stderr, p.stderr
    git("init","-q")
    files=[Path("run_bundle.zip"),Path("scripts/EXPLORATORY_thyroid_round3.py"),
           Path("scripts/EXPLORATORY_thyroid_round3_stats.py")]
    files.extend(p.relative_to(BASE) for p in (BASE/r.DATA).glob("*.tsv"))
    for path in files:
        write(path,(BASE/path).read_bytes())
    def manifest():
        return "".join(f"{r.sha((tmp_path/p).read_bytes())}  {p}\n" for p in files).encode()
    lock=manifest()
    write(r.LOCK,lock)
    stage("verify-lock",False)
    commit()
    git("tag",r.TAG)
    stage("verify-lock")
    stage("preflight",False,"HOLD")
    if fault in ("alter_lock","rehash"):
        write(r.DATA/"references.tsv",b"changed")
        if fault=="rehash":
            write(r.LOCK,manifest())
            commit()
        stage("verify-lock",False)
        return
    artifacts={}
    for role in r.REQUIRED:
        raw=("Synthetic fixture for "+role).encode()
        path="synthetic/"+role+".txt"
        write(path,raw)
        artifacts[role]={"path":path,"sha256":r.sha(raw)}
    ex=r.encode(dict(analysis_sha256=r.sha(lock),state="QUALIFIED",files=artifacts,
                     generations=915,excluded={}))
    write(r.EXEC,ex)
    stage("preflight",False)
    commit()
    if fault=="alter_execution":
        write(artifacts["baselines"]["path"],b"changed")
        commit()
        stage("preflight",False)
        return
    stage("preflight")
    cases,active=balanced()
    raw=fake_raw(active,r.references())
    write(r.RAW,raw)
    write(r.GATE,fake_gate(raw,r.sha(ex)))
    stage("preflight",False)
    if fault=="early_outcomes":
        write(r.MEASURED,b"out of sequence")
        stage("capture",False)
        return
    stage("capture")
    stage("capture",False)
    stage("before-measurement",False)
    if fault=="premature_score":
        stage("score",False)
        assert not (tmp_path/r.GUARD).exists()
        return
    commit()
    stage("before-measurement")
    receipt=(tmp_path/r.PRED).read_bytes()
    assert len(r.decode(receipt)["features"])==12 and r.decode(receipt)["generations"]==915
    if fault=="changed_repeats":
        write(r.RAW,raw+b"\n")
        stage("before-measurement",False)
        return
    _,g,m=synthetic(cases)
    write(r.MEASURED,r.encode(dict(overlap_sha256="bad" if fault=="wrong_receipt" else r.sha(receipt),
                                    gates=g,ranks=m)))
    if fault=="wrong_receipt":
        stage("score",False,"wrong model report")
        assert (tmp_path/r.GUARD).exists() and not (tmp_path/r.RESULT).exists()
        stage("score",False,"stage already")
        return
    stage("score")
    result=r.decode((tmp_path/r.RESULT).read_bytes())
    for k in ("primary","overlap_test"):
        assert result[k]["p"]=="1/25920"
    stage("score",False,"stage already")
