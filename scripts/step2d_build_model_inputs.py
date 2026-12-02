#!/usr/bin/env python3
"""Step 2d (CPU only, no model): build per-line 'Source' and 'Mean Global prediction' gene lists
in the exact scale CellGemma's tahoe decoder uses.

Scale check (from google/cellgemma-e4b controls_sample.json, tahoe): each control cell has
sum(expm1(expr)) == 1543.0, i.e. expr = log1p(counts / sum(counts) * 1543)  (Table M.4: Tahoe target depth 1,543).
We therefore convert DepMap log2(TPM+1) -> TPM -> renormalise over the tahoe gene universe to 1543 -> log1p.
Top-1000 ranking is invariant to this monotone per-sample transform; the Mean Global list is NOT
(because mean_delta_global is added on the log1p-1543 scale), hence the conversion.
Ties: value desc, then gene symbol asc.  Genes with value<=0 are never listed (as in the Space's engine.py)."""
import json, glob, os
import numpy as np, pandas as pd
A="data/cellgemma_assets/"; OUT="data/processed/cellgemma_inputs_tahoe_scale"; os.makedirs(OUT, exist_ok=True)
ctl=json.load(open(A+"controls_sample.json"))
universe=[g.upper() for g in ctl["tahoe"]["genes"]]
delta=json.load(open(A+"tahoe/mean_delta_global.json")); delta={k.upper():float(v) for k,v in delta.items()}
dvec=np.array([delta.get(g,0.0) for g in universe])
expr=pd.read_csv("data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv")
meta=["ModelID","CellLineName","SangerModelID","SequencingID","ModelConditionID"]
G=[c for c in expr.columns if c not in meta]
ov=pd.read_csv("data/processed/depmap_26q3_thyroid_gdsc_overlap.csv")
ok=ov[(ov.in_gdsc_overlap_15==True)&(ov.has_26q3_default_expression==True)].ModelID.tolist()
col_idx={g:i for i,g in enumerate(G)}
uni_in=[(j,col_idx[g]) for j,g in enumerate(universe) if g in col_idx]
print("tahoe universe",len(universe),"present in DepMap",len(uni_in))
def topk(vec,k=1000):
    idx=[i for i in np.lexsort((np.array(universe,dtype=object), -vec)) if vec[i]>0][:k]
    return [universe[i] for i in idx]
rows=[]
for mid in ok:
    r=expr[expr.ModelID==mid].iloc[0]; name=r.CellLineName
    x=r[G].astype(float).values
    tpm=np.zeros(len(universe))
    for j,c in uni_in: tpm[j]=2.0**x[c]-1.0
    counts=tpm/tpm.sum()*1543.0
    ctrl=np.log1p(counts); base=np.maximum(0.0, ctrl+dvec)
    src=topk(ctrl); mg=topk(base)
    # compare with step-1 Source file
    f=glob.glob(f"data/processed/cellgemma_source_26q3/{mid}_*_source.txt")[0]
    s1=[l for l in open(f) if l.startswith("Source:")][0].split()[1:]
    rec=dict(ModelID=mid,CellLineName=name,SangerModelID=r.SangerModelID,
             n_source=len(src),n_meanglobal=len(mg),
             jaccard_source_vs_meanglobal=len(set(src)&set(mg))/len(set(src)|set(mg)),
             n_rank_identical_prefix=int(next((i for i,(a,b) in enumerate(zip(src,mg)) if a!=b),len(src))),
             overlap_with_step1_source=len(set(src)&set(s1)),
             max_ctrl=float(ctrl.max()),n_nonzero=int((ctrl>0).sum()))
    rows.append(rec)
    json.dump(dict(model_id=mid,cell_line=name,source=src,mean_global=mg,scale="log1p(counts/sum*1543) on tahoe universe",
                   mean_delta="decoders/tahoe/mean_delta_global.json"),open(f"{OUT}/{mid}_{name}.json","w"))
pd.DataFrame(rows).to_csv(f"{OUT}/_summary.csv",index=False)
print(pd.DataFrame(rows).to_string())
