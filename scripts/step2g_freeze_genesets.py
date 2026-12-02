#!/usr/bin/env python3
import json, hashlib
G="data/genesets/"
def gmt(f): return {l.split("\t")[0]:l.rstrip("\n").split("\t")[2:] for l in open(G+f)}
h=gmt("h.all.v2026.1.Hs.symbols.gmt"); c2=gmt("c2.cgp.v2026.1.Hs.symbols.gmt")
U=set(json.load(open("data/cellgemma_assets/controls_sample.json"))["tahoe"]["genes"]) if False else None
ctl=json.load(open("data/cellgemma_assets/controls_sample.json"))
universe={g.upper() for g in ctl["tahoe"]["genes"]}
death=set(h["HALLMARK_P53_PATHWAY"])|set(h["HALLMARK_APOPTOSIS"])
prolif=set(h["HALLMARK_E2F_TARGETS"])|set(h["HALLMARK_G2M_CHECKPOINT"])
palt=set().union(*[set(c2[k]) for k in ["WHITFIELD_CELL_CYCLE_G1_S","WHITFIELD_CELL_CYCLE_S","WHITFIELD_CELL_CYCLE_G2","WHITFIELD_CELL_CYCLE_G2_M"]])
both=death&prolif; both_alt=death&palt
sets={"DEATH_STRESS":sorted((death-both-both_alt)&universe),
      "PROLIF_HALLMARK":sorted((prolif-both)&universe),
      "PROLIF_WHITFIELD":sorted((palt-both_alt)&universe)}
info={"DEATH_STRESS":"HALLMARK_P53_PATHWAY U HALLMARK_APOPTOSIS (MSigDB Hallmark v2026.1.Hs; Liberzon et al. 2015 Cell Syst 1:417-425)",
      "PROLIF_HALLMARK":"HALLMARK_E2F_TARGETS U HALLMARK_G2M_CHECKPOINT (same release)",
      "PROLIF_WHITFIELD":"WHITFIELD_CELL_CYCLE_G1_S U _S U _G2 U _G2_M (MSigDB c2.cgp v2026.1.Hs; Whitfield et al. 2002 Mol Biol Cell 13:1977-2000)"}
print({k:len(v) for k,v in sets.items()}, "overlap removed:",len(both),len(both_alt), "prolif hallmark vs whitfield overlap:",len(set(sets['PROLIF_HALLMARK'])&set(sets['PROLIF_WHITFIELD'])))
out={"definition":info,"universe":"CellGemma tahoe decoder gene universe (controls_sample.json['tahoe']['genes'], uppercase), 19,720 genes",
     "source_files_sha256":{f:hashlib.sha256(open(G+f,'rb').read()).hexdigest() for f in ["h.all.v2026.1.Hs.symbols.gmt","c2.cgp.v2026.1.Hs.symbols.gmt"]},
     "genes_removed_for_arm_overlap":sorted(both|both_alt),"sets":sets}
json.dump(out,open(G+"preregistered_genesets_frozen.json","w"),indent=1)
print(hashlib.sha256(open(G+"preregistered_genesets_frozen.json","rb").read()).hexdigest())
