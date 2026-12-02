#!/usr/bin/env python3
"""Select the drug panel. Deterministic (seed 20261202), blind to all GDSC response values."""
import re, random, pandas as pd, numpy as np
SEED=20261202
random.seed(SEED)
d=pd.read_csv("data/panel/candidates_annotated.csv")
d=d[d.smiles_ok & ~d.DRUG_NAME.str.contains("combo",case=False)].copy()
GROUP={"ERK MAPK signaling":"MAPK (ERK/BRAF/MEK) & stress kinases","JNK and p38 signaling":"MAPK (ERK/BRAF/MEK) & stress kinases",
 "PI3K/MTOR signaling":"PI3K/AKT/mTOR","RTK signaling":"RTK / EGFR / IGF1R / ABL","EGFR signaling":"RTK / EGFR / IGF1R / ABL",
 "IGF1R signaling":"RTK / EGFR / IGF1R / ABL","ABL signaling":"RTK / EGFR / IGF1R / ABL","Other, kinases":"Other kinases",
 "DNA replication":"Chemo / DNA replication","Genome integrity":"Genome integrity / DDR / PARP",
 "Cell cycle":"Cell cycle & mitosis","Mitosis":"Cell cycle & mitosis","Apoptosis regulation":"Apoptosis & p53","p53 pathway":"Apoptosis & p53",
 "Chromatin histone methylation":"Epigenetic / chromatin","Chromatin histone acetylation":"Epigenetic / chromatin","Chromatin other":"Epigenetic / chromatin",
 "Protein stability and degradation":"Other mechanisms (proteostasis, WNT, metabolism, cytoskeleton, hormone)","WNT signaling":"Other mechanisms (proteostasis, WNT, metabolism, cytoskeleton, hormone)",
 "Metabolism":"Other mechanisms (proteostasis, WNT, metabolism, cytoskeleton, hormone)","Cytoskeleton":"Other mechanisms (proteostasis, WNT, metabolism, cytoskeleton, hormone)",
 "Hormone-related":"Other mechanisms (proteostasis, WNT, metabolism, cytoskeleton, hormone)","Other":"Other / unclassified","Unclassified":"Other / unclassified"}
CAP={"MAPK (ERK/BRAF/MEK) & stress kinases":16,"PI3K/AKT/mTOR":20,"RTK / EGFR / IGF1R / ABL":22,"Other kinases":12,"Chemo / DNA replication":14,
     "Genome integrity / DDR / PARP":10,"Cell cycle & mitosis":14,"Apoptosis & p53":12,"Epigenetic / chromatin":16,
     "Other mechanisms (proteostasis, WNT, metabolism, cytoskeleton, hormone)":14,"Other / unclassified":8}
d["pathway_group"]=d.pathway.map(GROUP)
def tier(r):
    if r.seen_tahoe=="structure" or r.seen_sciplex3=="structure": return "seen_singlecell(Tahoe/sciPlex3)"
    if r.seen_l1000=="structure": return "seen_L1000_only"
    if r.seen_any_checked=="name_only": return "ambiguous_name_only"
    return "unseen_in_checked_sources"
d["seen_tier"]=d.apply(tier,axis=1)
MUST=["sorafenib","cabozantinib","axitinib","pazopanib","ponatinib","dasatinib","dabrafenib","trametinib","selumetinib","pd0325901","refametinib","sb590885",
      "alpelisib","buparlisib","pictilisib","dactolisib","temsirolimus","paclitaxel","docetaxel","doxorubicin","cisplatin","gemcitabine","vorinostat","bortezomib",
      "venetoclax","navitoclax","nutlin3a","olaparib","palbociclib"]
d["must"]=d.nm_norm.map(lambda n: any(n==m or n.startswith(m) for m in MUST))
# Preference order within a group: GDSC2 first, full coverage first, then seeded shuffle
d["rnd"]=[random.random() for _ in range(len(d))]
d["pref"]=(d.DATASET!="GDSC2").astype(int)*10+(13-d.n_lines_with_curve)
sel=[]
for g,cap in CAP.items():
    sub=d[(d.pathway_group==g)&(d.seen_tier!="ambiguous_name_only")|((d.pathway_group==g)&d.must)]
    chosen=list(sub[sub.must].sort_values("pref").index)[:cap]
    rest=sub[~sub.index.isin(chosen)].sort_values(["pref","rnd"])
    # round-robin across seen tiers (stratify seen/unseen), keeping pref order inside each tier
    queues={t:list(rest[rest.seen_tier==t].index) for t in ["seen_singlecell(Tahoe/sciPlex3)","seen_L1000_only","unseen_in_checked_sources","ambiguous_name_only"]}
    order=["unseen_in_checked_sources","seen_singlecell(Tahoe/sciPlex3)","seen_L1000_only","ambiguous_name_only"]
    while len(chosen)<cap and any(queues.values()):
        for t in order:
            if queues[t] and len(chosen)<cap: chosen.append(queues[t].pop(0))
    sel+=chosen
p=d.loc[sel].copy()
# stratified run order: round-robin across pathway groups, must-includes first within group
p["_k"]=p.groupby("pathway_group").cumcount()
p=p.sort_values(["pathway_group"]).copy()
p["_rank_in_group"]=p.groupby("pathway_group").cumcount()
p=p.sort_values(["_rank_in_group","pathway_group"]).reset_index(drop=True)
p["run_order"]=np.arange(1,len(p)+1)
p["run_tier"]=pd.cut(p.run_order,[0,50,100,10**6],labels=["A(1-50)","B(51-100)","C(101+)"])
p["conc_uM_primary"]=5.0; p["conc_uM_secondary"]=0.5
p["primary_conc_within_gdsc_range"]=(p.min_conc_uM<=5.0)&(p.max_conc_uM>=5.0)
p["gdsc_release_for_analysis"]=p.DATASET
cols=["run_order","run_tier","DRUG_ID","DRUG_NAME","DATASET","n_lines_with_curve","pathway","pathway_group","putative_target",
 "smiles_rdkit_canonical","smiles_source","query","pubchem_cid","pubchem_inchikey","formula","mol_weight","heavy_atoms",
 "seen_tier","seen_tahoe","seen_l1000","seen_sciplex3","seen_emeraldbay","must",
 "conc_uM_primary","conc_uM_secondary","min_conc_uM","max_conc_uM","n_distinct_max_conc","primary_conc_within_gdsc_range","CHEMBL_ID","INCHI_KEY"]
p=p[cols].rename(columns={"DRUG_ID":"gdsc_drug_id","DRUG_NAME":"drug_name","DATASET":"gdsc_dataset","smiles_rdkit_canonical":"smiles","putative_target":"gdsc_putative_target","pathway":"gdsc_pathway",
   "min_conc_uM":"gdsc_min_conc_uM","max_conc_uM":"gdsc_max_conc_uM","must":"thyroid_relevant_must_include","INCHI_KEY":"gdsc_inchikey","CHEMBL_ID":"chembl_id","query":"pubchem_query"})
p.to_csv("drug_panel.csv",index=False)
print(len(p)); print(p.gdsc_dataset.value_counts().to_dict()); print(p.seen_tier.value_counts().to_dict())
print(p.pathway_group.value_counts().to_string()); print("must placed",p.thyroid_relevant_must_include.sum())
print("conc in range",p.primary_conc_within_gdsc_range.mean().round(3),"| max_conc<5uM:",(p.gdsc_max_conc_uM<5).sum())
print(p[p.thyroid_relevant_must_include].drug_name.tolist())
print(p.groupby("run_tier",observed=True).seen_tier.value_counts().unstack().to_string())
