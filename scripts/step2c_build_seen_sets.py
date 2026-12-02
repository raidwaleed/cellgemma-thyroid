#!/usr/bin/env python3
"""Build identifier sets of compounds present in public versions of CellGemma's
small-molecule training sources: Tahoe-100M, LINCS L1000 (GSE92742 + GSE70138), sci-Plex 3 (GSE139944).
Key = InChIKey first block (14 chars, connectivity; ignores stereo/charge layers), plus normalised names.
EmeraldBay's compound list was not found as public machine-readable data -> not checked."""
import re, json, gzip
import pandas as pd
from rdkit import Chem
from rdkit.Chem import inchi
D="data/seen_sets/"
norm=lambda s: re.sub(r"[^a-z0-9]","",str(s).lower())
def ik14_from_smiles(smi):
    try:
        m=Chem.MolFromSmiles(smi)
        if m is None: return None
        frags=Chem.GetMolFrags(m,asMols=True); f=max(frags,key=lambda x:x.GetNumHeavyAtoms())
        k=inchi.MolToInchiKey(f); return k[:14] if k else None
    except Exception: return None
rows=[]
# Tahoe-100M
t=pd.read_parquet(D+"tahoe_drug_metadata.parquet")
t=t[t.drug!="DMSO_TF"]
for _,r in t.iterrows():
    rows.append(dict(source="tahoe",name=r.drug,cid=None if pd.isna(r.pubchem_cid) else int(r.pubchem_cid),ik14=ik14_from_smiles(r.canonical_smiles) if isinstance(r.canonical_smiles,str) else None))
# L1000 phase I + II (trt_cp only)
p1=pd.read_csv(D+"l1000_p1_pert_info.txt.gz",sep="\t",dtype=str); p1=p1[p1.pert_type=="trt_cp"]
for _,r in p1.iterrows():
    ik=r.inchi_key if isinstance(r.inchi_key,str) and r.inchi_key not in ("-666","") else None
    rows.append(dict(source="l1000",name=r.pert_iname,cid=None,ik14=ik[:14] if ik else (ik14_from_smiles(r.canonical_smiles) if isinstance(r.canonical_smiles,str) and r.canonical_smiles!='-666' else None)))
p2=pd.read_csv(D+"l1000_p2_pert_info.txt.gz",sep="\t",dtype=str); p2=p2[p2.pert_type=="trt_cp"]
for _,r in p2.iterrows():
    ik=r.inchi_key if isinstance(r.inchi_key,str) and r.inchi_key not in ("-666","") else None
    rows.append(dict(source="l1000",name=r.pert_iname,cid=None,ik14=ik[:14] if ik else (ik14_from_smiles(r.canonical_smiles) if isinstance(r.canonical_smiles,str) and r.canonical_smiles!='-666' else None)))
# sci-Plex 3
s=pd.read_csv(D+"sciplex3_hash_meta.txt.gz",sep="\t",dtype=str)
s=s[(s.vehicle!="TRUE")&s.name.notna()&(s.name!="NA")].drop_duplicates("name")
for _,r in s.iterrows():
    rows.append(dict(source="sciplex3",name=r["name"],cid=None,ik14=ik14_from_smiles(r.SMILES) if isinstance(r.SMILES,str) else None))
df=pd.DataFrame(rows); df["name_norm"]=df.name.map(norm)
df.to_csv(D+"seen_compounds_all_sources.csv",index=False)
print(df.groupby("source").agg(n=("name","nunique"),with_ik14=("ik14",lambda x:x.notna().sum())))
