#!/usr/bin/env python3
"""Annotate resolved candidates with hygiene filters + 'seen in public training sources' flags (no response data)."""
import re, pandas as pd
from rdkit import Chem
norm=lambda s: re.sub(r"[^a-z0-9]","",str(s).lower())
c=pd.read_csv("data/panel/candidates_blinded.csv")
s=pd.read_csv("data/panel/candidate_smiles_resolution.csv")
d=c.merge(s[["DRUG_ID","DRUG_NAME","query","smiles_source","pubchem_cid","pubchem_inchikey","formula","mol_weight","pubchem_smiles_raw","smiles_rdkit_canonical","heavy_atoms"]],on=["DRUG_ID","DRUG_NAME"],how="left")
d["smiles_ok"]=d.smiles_rdkit_canonical.notna()&d.heavy_atoms.between(6,120)&d.smiles_rdkit_canonical.fillna("").str.len().le(200)&d.smiles_rdkit_canonical.fillna("").str.match(r"^[A-Za-z0-9@+\-\[\]\(\)=#$%/\\.,]+$")
seen=pd.read_csv("data/seen_sets/seen_compounds_all_sources.csv")
sets={}
for src,g in seen.groupby("source"):
    sets[src]=dict(ik=set(g.ik14.dropna()),cid=set(g.cid.dropna().astype(int)),nm=set(g.name_norm))
d["ik14"]=d.pubchem_inchikey.fillna("").str[:14]
d["nm_norm"]=d.DRUG_NAME.map(norm)
for src in ("tahoe","l1000","sciplex3"):
    st=d.ik14.isin(sets[src]["ik"])|d.pubchem_cid.fillna(-1).astype(int).isin(sets[src]["cid"])
    nm=d.nm_norm.isin(sets[src]["nm"])&~st
    d[f"seen_{src}"]=st.map({True:"structure",False:"no"})
    d.loc[nm,f"seen_{src}"]="name_only"
d["seen_emeraldbay"]="not_checkable"
d["seen_any_checked"]=d[["seen_tahoe","seen_l1000","seen_sciplex3"]].apply(lambda r:"structure" if (r=="structure").any() else ("name_only" if (r=="name_only").any() else "no"),axis=1)
d.to_csv("data/panel/candidates_annotated.csv",index=False)
ok=d[d.smiles_ok]
print("smiles_ok",len(ok),"of",len(d))
print(ok.DATASET.value_counts().to_dict())
print(ok.seen_any_checked.value_counts().to_dict())
for src in ("tahoe","l1000","sciplex3"): print(src, ok[f"seen_{src}"].value_counts().to_dict())
print(ok.pathway.value_counts().to_string())
print(ok.max_conc_uM.describe())
