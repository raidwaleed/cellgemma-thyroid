#!/usr/bin/env python3
"""Step 2b: candidate drugs (blinded counts only) -> PubChem SMILES.
Resolution order: (1) InChIKey from GDSC screened_compounds 8.5 -> PubChem;
(2) PubChem by drug name; (3) PubChem by each GDSC synonym.
All PubChem responses cached in data/panel/pubchem_cache.json. Free public API, no key."""
import json, re, time, urllib.parse, urllib.request, pathlib
import pandas as pd
from rdkit import Chem
ROOT = pathlib.Path(".")
CACHE_F = ROOT/"data/panel/pubchem_cache.json"
cache = json.loads(CACHE_F.read_text()) if CACHE_F.exists() else {}
def pc(path):
    if path in cache: return cache[path]
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/" + path
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                cache[path] = json.loads(r.read()); break
        except urllib.error.HTTPError as e:
            cache[path] = None if e.code in (400,404) else None
            if e.code in (503,429): time.sleep(3); continue
            break
        except Exception:
            time.sleep(2)
    else:
        cache[path] = None
    time.sleep(0.25)
    return cache[path]
PROPS = "property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula,MolecularWeight/JSON"
def props_from(resp):
    try: return resp["PropertyTable"]["Properties"][0]
    except Exception: return None
def lookup(kind, q):
    return props_from(pc(f"compound/{kind}/{urllib.parse.quote(q, safe='')}/{PROPS}"))

cnt = pd.read_csv("data/panel/gdsc_thyroid13_curve_counts_blinded.csv")
sc = pd.read_csv("data/gdsc/screened_compounds_rel_8.5_inchi.csv")
cnt = cnt.merge(sc[["DRUG_ID","SYNONYMS","CHEMBL_ID","INCHI_KEY","SCREENING_SITE"]], on="DRUG_ID", how="left")
# candidate rule (blind to responses): GDSC2 >=11/13 lines; GDSC1 >=12/13 only if name absent from GDSC2 candidates
g2 = cnt[(cnt.DATASET=="GDSC2")&(cnt.n_lines_with_curve>=11)]
g1 = cnt[(cnt.DATASET=="GDSC1")&(cnt.n_lines_with_curve>=12)]
norm = lambda s: re.sub(r"[^a-z0-9]","",str(s).lower())
g2 = g2.assign(nm=g2.DRUG_NAME.map(norm))
g1 = g1.assign(nm=g1.DRUG_NAME.map(norm))
g1 = g1[~g1.nm.isin(set(g2.nm))]
cand = pd.concat([g2,g1]).sort_values(["nm","n_lines_with_curve","DRUG_ID"],ascending=[True,False,True]).drop_duplicates("nm")
# also drop GDSC1 combo assay entries
cand = cand[~cand.DRUG_NAME.str.contains("combo", case=False)]
print("candidates", len(cand), cand.DATASET.value_counts().to_dict())

def largest_frag(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None, None
    frags = Chem.GetMolFrags(m, asMols=True)
    f = max(frags, key=lambda x: x.GetNumHeavyAtoms())
    return Chem.MolToSmiles(f, canonical=True), f.GetNumHeavyAtoms()

rows=[]
for _, r in cand.iterrows():
    res=None; src=None; q=None
    if isinstance(r.INCHI_KEY,str) and r.INCHI_KEY.strip():
        res = lookup("inchikey", r.INCHI_KEY.strip()); src="PubChem by GDSC-8.5 InChIKey"; q=r.INCHI_KEY
    if res is None:
        res = lookup("name", r.DRUG_NAME); src="PubChem by GDSC drug name"; q=r.DRUG_NAME
    if res is None and isinstance(r.SYNONYMS,str):
        for s in [x.strip() for x in re.split(r"[,;]", r.SYNONYMS) if x.strip()][:6]:
            res = lookup("name", s); 
            if res: src="PubChem by GDSC synonym"; q=s; break
    out = dict(DRUG_ID=r.DRUG_ID, DATASET=r.DATASET, DRUG_NAME=r.DRUG_NAME, query=q, smiles_source=src if res else "UNRESOLVED")
    if res:
        raw = res.get("IsomericSMILES") or res.get("SMILES") or res.get("CanonicalSMILES") or res.get("ConnectivitySMILES")
        can, nha = largest_frag(raw) if raw else (None,None)
        out.update(pubchem_cid=res.get("CID"), pubchem_inchikey=res.get("InChIKey"), formula=res.get("MolecularFormula"),
                   mol_weight=res.get("MolecularWeight"), pubchem_smiles_raw=raw, smiles_rdkit_canonical=can, heavy_atoms=nha)
    rows.append(out)
CACHE_F.write_text(json.dumps(cache))
df = pd.DataFrame(rows)
df.to_csv("data/panel/candidate_smiles_resolution.csv", index=False)
print(df.smiles_source.value_counts())
cand.to_csv("data/panel/candidates_blinded.csv", index=False)
