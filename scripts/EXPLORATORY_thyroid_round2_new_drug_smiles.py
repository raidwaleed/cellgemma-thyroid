#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2 DRAFT: structure strings (SMILES) for the drugs that are NOT in the 146-drug panel.

Two sub-commands (run with python3 -I):
  snapshot  Trim the raw public records that were downloaded (PubChem via NCBI E-utilities esummary, ChEMBL REST by name and by
            InChIKey, one row of the Tahoe-100M drug table) into small committed JSON files, and record the sha256 of every raw input.
  build     Offline: read the committed snapshots and build data/EXPLORATORY_thyroid_round2/new_drug_smiles.tsv with the SAME recipe
            that built the panel's SMILES (scripts/step2b_resolve_smiles.py: PubChem isomeric SMILES -> largest fragment by heavy atoms ->
            RDKit canonical SMILES), with one documented exception (auranofin, a gold complex, where the largest fragment would keep only
            the sugar thiolate: the Tahoe-100M table's own SMILES is used verbatim). Every drug must (i) have an exact-name synonym on its
            PubChem record, (ii) agree with an independent ChEMBL record on the InChIKey, and (iii) give an RDKit InChIKey for the final
            string that matches PubChem's. Anything that does not is flagged; flagged primary drugs must be dropped before the lock.
No expression data of any kind is used.
"""
import argparse, glob, hashlib, json, re, sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data" / "EXPLORATORY_thyroid_round2"
SNAP = DATA / "source_snapshots"

# name used in the prompt, role, PubChem CID that carries the exact-name synonym, CID whose InChIKey is compared (parent of a salt),
# file key of the ChEMBL by-InChIKey lookup, recipe
DRUGS = [
    dict(name="Auranofin", role="primary", cid="16667669", key_cid="16667669", ck=None, recipe="tahoe_verbatim", name_syn="auranofin"),
    dict(name="U0126", role="primary", cid="3006531", key_cid="3006531", ck="U0126", recipe="largest_fragment", name_syn="U0126"),
    dict(name="THZ531", role="primary", cid="118025540", key_cid="118025540", ck="THZ531", recipe="largest_fragment", name_syn="THZ531"),
    dict(name="THZ1", role="primary", cid="73602827", key_cid="73602827", ck="THZ1", recipe="largest_fragment", name_syn="THZ1"),
    dict(name="Erianin", role="primary", cid="356759", key_cid="356759", ck="erianin", recipe="largest_fragment", name_syn="erianin"),
    dict(name="DEL-22379", role="secondary", cid="11224574", key_cid="11224574", ck="DEL22379", recipe="largest_fragment", name_syn="DEL-22379"),
    dict(name="Y15", role="secondary", cid="78260", key_cid="78261", ck="Y15base", recipe="largest_fragment", name_syn="Y15"),
]
NOTES = {
    "Auranofin": "gold complex: the panel recipe's largest-fragment step would keep only the sugar thiolate, so the Tahoe-100M table's SMILES (the string the model saw in training data, flat, no stereo) is used verbatim; Tahoe's PubChem CID 24199313 is the flat parent of the stereo-explicit name-match CID 16667669 (same InChIKey skeleton AUJRCFUBUPVWSZ); ChEMBL CHEMBL1366 carries no InChIKey for metal complexes",
    "U0126": "stereo ambiguity between databases: PubChem's exact-name record is (2Z,3Z) (key ...JYFOCSDGSA) and ChEMBL CHEMBL34704 has the identical key, but ChEMBL names a (2E,3Z) record 'U-0126' (CHEMBL100473, key ...MJZABRMRSA, same as PubChem CID 5354033); skeleton DVEXZJFMOKTQEZ is identical; the (2Z,3Z) PubChem exact-name record is used",
    "THZ531": "single (R)-enantiomer record in PubChem and ChEMBL (CHEMBL4163879, synonyms THZ-531, THZ531)",
    "THZ1": "free base; ChEMBL CHEMBL3603847 lists THZ1 as a synonym; salt and d6 records exist in PubChem and are not used",
    "Erianin": "natural bibenzyl, no stereocentre; ChEMBL CHEMBL10557 carries no synonyms (identity of the name rests on PubChem's exact-name record with CAS 95041-90-0)",
    "DEL-22379": "Z isomer from PubChem's exact-name record (CAS 181223-80-3); ChEMBL CHEMBL5180742 has the same key; PubChem also holds an unspecified-stereo record (CID 69726164) and an E record (CID 67583183) with the same skeleton INQUULPXCZAKMS",
    "Y15": "the name Y15 resolves in PubChem to the tetrahydrochloride (CID 78260); its largest fragment is benzene-1,2,4,5-tetramine, identical to the free base CID 78261 and ChEMBL CHEMBL374926 (no synonyms in ChEMBL); identity of the name Y15 with 1,2,4,5-benzenetetramine tetrahydrochloride: Arch Toxicol 2015, PMID 24915938 (title: FAK inhibitor 14 or Y15 (1, 2, 4, 5-benzenetetramine tetrahydrochloride))",
}
KEEP_CIDS = ["16667669", "24199313", "3006531", "5354033", "73602827", "118025540", "356759", "11224574", "67583183", "69726164", "78260", "78261", "11327430"]
KEEP_CHEMBL = {"CHEMBL100473", "CHEMBL1366", "CHEMBL34704", "CHEMBL3603847", "CHEMBL4163879", "CHEMBL5180742", "CHEMBL10557", "CHEMBL374926", "CHEMBL188678"}
norm = lambda s: re.sub(r"[^a-z0-9]", "", (s or "").lower())
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def snapshot(a):
    SNAP.mkdir(parents=True, exist_ok=True)
    raw = {}
    es = json.load(open(a.pubchem_esummary))["result"]
    pc = {}
    for cid in KEEP_CIDS:
        r = es[cid]
        pc[cid] = dict(cid=cid, inchikey=r.get("inchikey"), isomericsmiles=r.get("isomericsmiles"), molecularformula=r.get("molecularformula"),
                       iupacname=r.get("iupacname"), synonymlist=(r.get("synonymlist") or [])[:80])
    (SNAP / "pubchem_esummary_selected.json").write_text(json.dumps(pc, indent=1, sort_keys=True))
    raw[Path(a.pubchem_esummary).name] = sha(a.pubchem_esummary)
    ch = {}
    for f in sorted(glob.glob(str(Path(a.chembl_dir) / "*.json"))):
        try:
            d = json.load(open(f))
        except Exception:
            continue
        for m in d.get("molecules", []):
            cid = m.get("molecule_chembl_id")
            if cid in KEEP_CHEMBL and cid not in ch:
                st = m.get("molecule_structures") or {}
                ch[cid] = dict(molecule_chembl_id=cid, pref_name=m.get("pref_name"), standard_inchi_key=st.get("standard_inchi_key"),
                               full_molformula=(m.get("molecule_properties") or {}).get("full_molformula"),
                               synonyms=sorted({(s.get("molecule_synonym") or "") for s in (m.get("molecule_synonyms") or [])}))
        raw[Path(f).name] = sha(f)
    (SNAP / "chembl_selected.json").write_text(json.dumps(ch, indent=1, sort_keys=True))
    import pandas as pd
    t = pd.read_parquet(a.tahoe_parquet)
    row = t[t["drug"].str.lower() == "auranofin"].iloc[0]
    (SNAP / "tahoe_auranofin_row.json").write_text(json.dumps({k: str(row[k]) for k in ("drug", "canonical_smiles", "pubchem_cid")}, indent=1))
    raw[Path(a.tahoe_parquet).name] = sha(a.tahoe_parquet)
    (SNAP / "RAW_INPUT_SHA256.json").write_text(json.dumps(raw, indent=1, sort_keys=True))
    print("snapshots written:", sorted(p.name for p in SNAP.iterdir()), "| raw inputs hashed:", len(raw))


def largest_frag(Chem, smi):  # identical to scripts/step2b_resolve_smiles.py
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None
    frags = Chem.GetMolFrags(m, asMols=True)
    f = max(frags, key=lambda x: x.GetNumHeavyAtoms())
    return Chem.MolToSmiles(f, canonical=True), f.GetNumHeavyAtoms()


def build(a):
    from rdkit import Chem, __version__ as rdv
    from rdkit.Chem import rdMolDescriptors
    pc = json.load(open(SNAP / "pubchem_esummary_selected.json"))
    ch = json.load(open(SNAP / "chembl_selected.json"))
    tahoe = json.load(open(SNAP / "tahoe_auranofin_row.json"))
    ch_by_key = {v["standard_inchi_key"]: v for v in ch.values() if v.get("standard_inchi_key")}
    rows, problems = [], []
    for d in DRUGS:
        rec = pc[d["cid"]]
        keyrec = pc[d["key_cid"]]
        hit = [s for s in rec["synonymlist"] if norm(s) == norm(d["name_syn"])]
        if not hit:
            problems.append(f"{d['name']}: no exact-name synonym on PubChem CID {d['cid']}")
        pub_key = keyrec["inchikey"]
        if d["recipe"] == "tahoe_verbatim":
            flat = pc["24199313"]["isomericsmiles"]
            if tahoe["canonical_smiles"] != flat:
                problems.append("Auranofin: Tahoe SMILES differs from PubChem CID 24199313")
            if tahoe["pubchem_cid"].split(".")[0] != "24199313":
                problems.append("Auranofin: Tahoe PubChem CID is not 24199313")
            if pc["24199313"]["inchikey"][:14] != pc["16667669"]["inchikey"][:14]:
                problems.append("Auranofin: skeleton of CID 24199313 differs from CID 16667669")
            model_smiles = tahoe["canonical_smiles"]
            m = Chem.MolFromSmiles(model_smiles)
            nha = m.GetNumHeavyAtoms() if m is not None else None
            chk = ch.get("CHEMBL1366")
            ch_id, ch_key = (chk["molecule_chembl_id"], chk.get("standard_inchi_key")) if chk else (None, None)
            if chk is None or not any(norm(s) == "auranofin" for s in chk["synonyms"]):
                problems.append("Auranofin: ChEMBL CHEMBL1366 missing or without the name")
            agree_ch = "n/a (ChEMBL holds no InChIKey for metal complexes; name and record exist)"
        else:
            raw = rec["isomericsmiles"]
            model_smiles, nha = largest_frag(Chem, raw)
            m = Chem.MolFromSmiles(model_smiles) if model_smiles else None
            chk = ch_by_key.get(pub_key)
            ch_id, ch_key = (chk["molecule_chembl_id"], chk["standard_inchi_key"]) if chk else (None, None)
            agree_ch = "full InChIKey identical" if ch_key == pub_key else ("MISMATCH" if chk else "no ChEMBL record")
            if ch_key != pub_key:
                problems.append(f"{d['name']}: ChEMBL InChIKey does not match PubChem's ({ch_key} vs {pub_key})")
        rk, formula = None, None
        if m is not None:
            try:
                rk = Chem.MolToInchiKey(m)
            except Exception:
                rk = None
            formula = rdMolDescriptors.CalcMolFormula(m)
        rdkit_vs_pub = ("full InChIKey identical" if rk == pub_key else ("skeleton identical (stereo or charge block differs)" if rk and rk[:14] == pub_key[:14] else "differs"))
        if d["recipe"] != "tahoe_verbatim" and rdkit_vs_pub != "full InChIKey identical":
            problems.append(f"{d['name']}: RDKit InChIKey of the final string {rk} vs PubChem {pub_key}: {rdkit_vs_pub}")
        if d["recipe"] == "tahoe_verbatim" and not (rk and rk[:14] == pub_key[:14]):
            rdkit_vs_pub = f"not comparable for a metal complex (RDKit {rk}); identity rests on the exact PubChem SMILES match with Tahoe's string"
        rows.append(dict(drug=d["name"], role=d["role"], pubchem_cid_name_match=d["cid"], matched_synonym=(hit[0] if hit else ""),
                         pubchem_inchikey=pub_key, pubchem_key_record_cid=d["key_cid"], chembl_id=ch_id or "", chembl_inchikey=ch_key or "",
                         pubchem_vs_chembl=agree_ch, rdkit_inchikey_of_model_smiles=rk or "", rdkit_vs_pubchem=rdkit_vs_pub,
                         formula=formula or "", heavy_atoms=nha if nha is not None else "", recipe=d["recipe"], model_smiles=model_smiles, notes=NOTES[d["name"]]))
    # P3: NU7441 (in the panel) and the name KU-57788 used by the A3 series are the same compound
    import csv as _csv
    panel_key = next(r["pubchem_inchikey"] for r in _csv.DictReader(open(REPO / "drug_panel.csv")) if r["drug_name"] == "NU7441")
    nu = pc["11327430"]
    p3 = dict(pubchem_cid="11327430", pubchem_inchikey=nu["inchikey"], panel_inchikey=panel_key,
              names_on_pubchem_record=[x for x in nu["synonymlist"] if norm(x) in ("nu7441", "ku57788")],
              chembl=ch.get("CHEMBL188678", {}).get("standard_inchi_key"))
    p3["ok"] = bool(nu["inchikey"] == panel_key == p3["chembl"] and {norm(x) for x in p3["names_on_pubchem_record"]} >= {"nu7441", "ku57788"})
    if not p3["ok"]:
        problems.append("P3: NU7441 / KU-57788 identity check failed")
    out = DATA / "new_drug_smiles.tsv"
    import csv
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    rep = dict(what="EXPLORATORY Round 2 draft: structure strings for drugs outside the 146-drug panel; no expression data", rdkit=rdv,
               n_drugs=len(rows), nu7441_equals_ku57788=p3, problems=problems, snapshot_sha256={p.name: sha(p) for p in sorted(SNAP.iterdir())})
    (DATA / "new_drug_smiles_report.json").write_text(json.dumps(rep, indent=1))
    print(f"wrote {out} ({len(rows)} drugs); RDKit {rdv}")
    for r in rows:
        print(f"  {r['drug']:10s} {r['role']:9s} CID {r['pubchem_cid_name_match']:>9s} syn='{r['matched_synonym'][:12]}' | ChEMBL {r['chembl_id']:13s} {r['pubchem_vs_chembl'][:30]:30s} | RDKit vs PubChem: {r['rdkit_vs_pubchem'][:44]}")
        print(f"      {r['formula']} | {r['heavy_atoms']} heavy atoms | {r['model_smiles'][:100]}")
    print("P3 NU7441 = KU-57788:", p3)
    print("PROBLEMS:", problems if problems else "none")
    return 1 if problems else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("snapshot")
    s.add_argument("--pubchem-esummary", required=True); s.add_argument("--chembl-dir", required=True); s.add_argument("--tahoe-parquet", required=True)
    sub.add_parser("build")
    a = ap.parse_args()
    DATA.mkdir(parents=True, exist_ok=True)
    if a.cmd == "snapshot":
        snapshot(a)
    else:
        sys.exit(build(a))
