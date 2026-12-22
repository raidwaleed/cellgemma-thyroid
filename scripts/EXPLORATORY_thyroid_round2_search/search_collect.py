# EXPLORATORY (22 Dec 2026): search utility for the thyroid reality-check round 2 candidate search. Not part of any locked analysis. Reads public GEO metadata only (labels, no expression values).
import json, re, sys, time
from pathlib import Path
import requests

outdir = Path(sys.argv[1]); old_ids_file = Path(sys.argv[2])
(outdir / 'summ').mkdir(parents=True, exist_ok=True)  # added when copying into the repo
S = requests.Session()
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def call(method, endpoint, **kw):
    last = None
    for a in range(5):
        try:
            r = S.request(method, BASE + endpoint, timeout=120, **kw)
            if r.status_code == 200:
                time.sleep(0.4)
                return r
            last = "HTTP %s" % r.status_code
        except Exception as e:
            last = repr(e)[:100]
        time.sleep(2 * (a + 1))
    raise RuntimeError("%s failed: %s" % (endpoint, last))

def esearch(term, retmax=3000):
    r = call("GET", "esearch.fcgi", params=dict(db="gds", term=term, retmax=retmax, retmode="json"))
    d = r.json()["esearchresult"]
    return int(d["count"]), d["idlist"]

def esummary(ids):
    res = {}
    ids = list(ids)
    for i in range(0, len(ids), 80):
        r = call("POST", "esummary.fcgi", data=dict(db="gds", id=",".join(ids[i:i + 80]), retmode="json"))
        d = r.json().get("result", {})
        for uid in d.get("uids", []):
            res[uid] = d[uid]
    return res

def anyof(terms):
    return "(" + " OR ".join("%s[All Fields]" % t for t in terms) + ")"

LINES = ['8505C', '8305C', '"B-CPAP"', 'BCPAP', 'TPC-1', 'TPC1', 'SW1736', '"CAL-62"', 'CAL62', '"FTC-133"', 'FTC133', 'ASH-3',
         '"BHT-101"', 'BHT101', 'KTC-1', 'C643', '"HTh 7"', 'HTH7', '"HTh-7"', '"IHH-4"', 'IHH4', '"ML-1"', '"RO82-W-1"', '"MZ-CRC-1"',
         '"TT2609-C02"', '"HTC-C3"', '"OCUT-1"', '"Nthy-ori 3-1"', 'THJ-16T', 'THJ-29T', 'KHM-5M', '"FTC-238"', '"FTC-236"']
DRUGS = ['vemurafenib', 'dabrafenib', 'PLX4720', 'PLX4032', 'selumetinib', 'trametinib', 'AZD6244', 'binimetinib', 'cobimetinib',
         '"MEK inhibitor"', '"BRAF inhibitor"', 'lenvatinib', 'sorafenib', 'vandetanib', 'cabozantinib', 'selpercatinib', 'pralsetinib',
         'everolimus', 'rapamycin', '"mTOR inhibitor"', '"PI3K inhibitor"', 'alpelisib', '"HDAC inhibitor"', 'vorinostat', 'panobinostat',
         'JQ1', '"BET inhibitor"', 'bortezomib', '"HSP90 inhibitor"', 'doxorubicin', 'paclitaxel', 'palbociclib', 'dinaciclib', 'niraparib',
         'olaparib', 'PARP', 'metformin', '"retinoic acid"', '"tyrosine kinase inhibitor"', 'dasatinib', 'gefitinib', 'erlotinib', 'lapatinib',
         'sunitinib', 'axitinib', 'pazopanib', 'ponatinib', 'ruxolitinib', 'ulixertinib', 'SCH772984', 'trichostatin', 'entinostat',
         'cisplatin', 'carboplatin', 'gemcitabine', 'temozolomide', 'nutlin', 'venetoclax', 'navitoclax', 'ibrutinib', 'crizotinib',
         'ganetespib', 'tanespimycin', 'fulvestrant', 'tamoxifen', 'camptothecin', 'topotecan', 'irinotecan', 'staurosporine', 'MG-132']
THY = '("thyroid gland"[MeSH Terms] OR thyroid[All Fields])'
HUM = 'AND "Homo sapiens"[Organism]'
TRT = anyof(['inhibitor', 'treated', 'treatment', 'drug', 'vehicle', 'DMSO', 'compound', 'agent', 'dose', 'resistance', 'response', 'therapy'])
TRT2 = anyof(['treated', 'inhibitor', 'vehicle', 'DMSO', 'drug', 'nM', 'uM', 'hours'])
Q = {
    'Q1_thyroid_treatment_gse': '%s AND %s AND gse[ETYP] %s' % (THY, TRT, HUM),
    'Q2_linenames_gse': '%s AND gse[ETYP] %s' % (anyof(LINES), HUM),
    'Q3_linenames_treatment_gsm': '%s AND %s AND gsm[ETYP] %s' % (anyof(LINES), TRT2, HUM),
    'Q4_drugnames_thyroid_gse': '%s AND %s AND gse[ETYP] %s' % (anyof(DRUGS), THY, HUM),
    'Q5_subtypes_cells_gse': '(medullary[All Fields] OR anaplastic[All Fields] OR papillary[All Fields] OR follicular[All Fields]) AND thyroid[All Fields] AND (cell line[All Fields] OR cells[All Fields]) AND gse[ETYP] %s' % HUM,
    'Q6_curated_gds': 'thyroid[All Fields] AND (agent[All Fields] OR drug[All Fields] OR treatment[All Fields]) AND gds[ETYP]',
}
hits = {}
for name, term in Q.items():
    c, ids = esearch(term)
    hits[name] = ids
    print("%-30s count %5d  returned %5d" % (name, c, len(ids)))

def series_uid_from(summ):
    out = set()
    for r in summ.values():
        g = r.get('gse', '')
        for x in (g if isinstance(g, list) else [g]):
            m = re.search(r'\d+', str(x))
            if m:
                out.add(str(200000000 + int(m.group())))
    return out

gse_uids = set()
for name in ('Q1_thyroid_treatment_gse', 'Q2_linenames_gse', 'Q4_drugnames_thyroid_gse', 'Q5_subtypes_cells_gse'):
    gse_uids |= {u for u in hits[name] if u.startswith('200')}
gsm_ids = [u for u in hits['Q3_linenames_treatment_gsm'] if u.startswith('3')]
gsm_sum = esummary(gsm_ids) if gsm_ids else {}
if gsm_sum:
    k = next(iter(gsm_sum))
    print("GSM summary sample keys:", sorted(gsm_sum[k].keys())[:30], "| gse field:", repr(gsm_sum[k].get('gse')))
via_gsm = series_uid_from(gsm_sum)
gds_sum = esummary([u for u in hits['Q6_curated_gds'] if not u.startswith(('1', '2', '3'))]) if hits['Q6_curated_gds'] else {}
via_gds = series_uid_from(gds_sum)
print("GSE via GSE queries:", len(gse_uids), "| via GSM-level hits:", len(via_gsm), "| via curated GDS:", len(via_gds))
all_uids = sorted(gse_uids | via_gsm | via_gds)
old = {x for x in re.split(r'[\s,]+', old_ids_file.read_text()) if x}
print("union of series:", len(all_uids), "| earlier scan had", len(old), "| overlap:", len(set(all_uids) & old), "| NEW:", len(set(all_uids) - old))
summ = esummary(all_uids)
(outdir / 'summ' / 'series_esummary.json').write_text(json.dumps(summ))
src = {u: [n for n in Q if u in hits[n]] for u in all_uids}
for u in via_gsm: src.setdefault(u, []).append('via_GSM')
for u in via_gds: src.setdefault(u, []).append('via_GDS')
(outdir / 'summ' / 'series_sources.json').write_text(json.dumps(src))
print("series summaries stored:", len(summ))
