# EXPLORATORY (22 Dec 2026): search utility for the thyroid reality-check round 2 candidate search. Not part of any locked analysis. Reads public GEO metadata only (labels, no expression values).
import csv, json, re, sys
from collections import Counter
from pathlib import Path
import pandas as pd

d = Path(sys.argv[1]); repo = Path(sys.argv[2])
R = pd.concat([pd.read_csv(repo / p, usecols=['drug_name']) for p in ('results/tierA_runpod/cellgemma_raw_outputs.csv', 'results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv')])
PANEL = sorted(set(R.drug_name) - {'DMSO'})
summ = json.load(open(d / 'summ' / 'series_esummary.json'))
by_acc = {r['accession']: r for r in summ.values() if str(r.get('accession', '')).startswith('GSE')}
old = {x for x in re.split(r'[\s,]+', Path(sys.argv[3]).read_text()) if x}
old_acc = {r['accession'] for u, r in summ.items() if u in old}

def norm_pat(name):
    n = re.sub(r'\(.*?\)', ' ', name.lower()).strip()
    parts = [p for p in re.split(r'[^a-z0-9]+', n) if p]
    if len(''.join(parts)) < 5: return None
    return r'(?<![a-z0-9])' + r'[-\s_]?'.join(re.escape(p) for p in parts) + r'(?![a-z0-9])'
SYN = {  # synonym regex -> panel drug
 'Dabrafenib': r'gsk-?2118436', 'Selumetinib': r'azd-?6244|arry-?142886', 'Trametinib': r'gsk-?1120212|jtp-?74057', 'PD0325901': r'pd-?0325901',
 'Refametinib': r'rdea-?119|bay-?86-?9766', 'Sorafenib': r'bay-?43-?9006|nexavar', 'Cabozantinib': r'xl-?184|bms-?907351', 'Pazopanib': r'gw-?786034',
 'Axitinib': r'ag-?013736', 'Vorinostat': r'\bsaha\b|suberoylanilide', 'Entinostat': r'ms-?275|sndx-?275', 'JQ1': r'\(\+\)-?jq1', 'I-BET-762': r'gsk-?525762|molibresib',
 'OTX015': r'birabresib', 'Bortezomib': r'ps-?341|velcade', 'Tanespimycin': r'17-?aag', 'Doxorubicin': r'adriamycin', 'Palbociclib': r'pd-?0332991',
 'Ribociclib': r'lee-?011', 'Dinaciclib': r'sch-?727965', 'Niraparib': r'mk-?4827', 'Olaparib': r'azd-?2281', 'Rucaparib': r'ag-?014699|pf-?01367338',
 'Veliparib': r'abt-?888', 'Dasatinib': r'bms-?354825', 'Lapatinib': r'gw-?572016', 'Erlotinib': r'osi-?774', 'Alpelisib': r'byl-?719', 'Pictilisib': r'gdc-?0941',
 'Buparlisib': r'bkm-?120', 'Taselisib': r'gdc-?0032', 'Ibrutinib': r'pci-?32765', 'Crizotinib': r'pf-?02341066', 'Ponatinib': r'ap-?24534', 'Nilotinib': r'amn-?107',
 'Bosutinib': r'ski-?606', 'Ruxolitinib': r'incb-?018424', 'Paclitaxel': r'\btaxol\b', 'Docetaxel': r'taxotere', 'Irinotecan': r'cpt-?11', '5-Fluorouracil': r'\b5-?fu\b',
 'Tamoxifen': r'4-?hydroxytamoxifen|4-?ohtam', 'Fulvestrant': r'ici-?182,?780', 'Venetoclax': r'abt-?199', 'Navitoclax': r'abt-?263', 'ABT737': r'abt-?737',
 'PLX-4720': r'plx-?4720', 'Motesanib': r'amg-?706', 'Methotrexate': r'\bmtx\b', 'Lenalidomide': r'cc-?5013', 'MK-1775': r'adavosertib|azd-?1775'}
PAT = {}
for n in PANEL:
    p = norm_pat(n)
    if p: PAT[n] = re.compile(p)
for n, p in SYN.items():
    base = PAT.get(n)
    PAT[n] = re.compile((base.pattern + '|' if base else '') + p)
EXT = {  # drugs of interest NOT in the 146 panel
 'Vemurafenib': r'vemurafenib|plx-?4032|rg-?7204|zelboraf', 'Lenvatinib': r'lenvatinib|e-?7080|lenvima', 'Vandetanib': r'vandetanib|zd-?6474|caprelsa', 'Everolimus': r'everolimus|rad-?001',
 'Rapamycin': r'rapamycin|sirolimus', 'Temsirolimus': r'temsirolimus', 'Sunitinib': r'sunitinib', 'Gefitinib': r'gefitinib|iressa', 'Imatinib': r'imatinib|sti-?571',
 'Cisplatin': r'cisplatin', 'Carboplatin': r'carboplatin', 'Oxaliplatin': r'oxaliplatin', 'Metformin': r'metformin', 'ATRA': r'retinoic acid|\batra\b|tretinoin',
 'Panobinostat': r'panobinostat|lbh-?589', 'Belinostat': r'belinostat', 'Romidepsin': r'romidepsin', 'TSA': r'trichostatin', 'Ganetespib': r'ganetespib', 'Geldanamycin': r'geldanamycin|17-?dmag',
 'Selpercatinib': r'selpercatinib|loxo-?292', 'Pralsetinib': r'pralsetinib|blu-?667', 'Encorafenib': r'encorafenib', 'Binimetinib': r'binimetinib|mek-?162', 'Cobimetinib': r'cobimetinib',
 'Regorafenib': r'regorafenib', 'Anlotinib': r'anlotinib', 'Apatinib': r'apatinib', 'Statin': r'simvastatin|lovastatin|atorvastatin|fluvastatin|rosuvastatin', 'Disulfiram': r'disulfiram',
 'Auranofin': r'auranofin', 'Curcumin': r'curcumin', 'Azacitidine/Decitabine': r'azacitidine|decitabine|5-?aza', 'Chloroquine': r'chloroquine', 'Bafilomycin': r'bafilomycin',
 'Thapsigargin': r'thapsigargin', 'Tunicamycin': r'tunicamycin', 'TGF-b': r'tgf-?β|tgf-?b\b|tgfb', 'TSH': r'\btsh\b', 'Radiation/RAI': r'irradiat|radiation|radioiodine|\bi-?131\b'}
EXTP = {k: re.compile(v) for k, v in EXT.items()}
STEM = re.compile(r'(?<![a-z0-9])[a-z]{4,}(?:inib|ciclib|parib|zomib|rafenib|lisib|metinib|tinib|degib|inostat)(?![a-z0-9])')

LINE = {'8305C': r'8305-?c\b', '8505C': r'8505-?c\b', 'ASH-3': r'\bash-?3\b', 'B-CPAP': r'\bb-?cpap\b', 'BHT-101': r'\bbht-?101\b', 'CAL-62': r'\bcal-?62\b',
        'FTC-133': r'\bftc-?133\b', 'HTC-C3': r'\bhtc-?c3\b', 'IHH-4': r'\bihh-?4\b', 'ML-1': r'\bml-?1\b', 'RO82-W-1': r'\bro-?82(?:-?w-?1)?\b', 'TT2609-C02': r'\btt-?2609', 'TT': r'\btt\b',
        'TPC-1': r'\btpc-?1\b', 'SW1736': r'\bsw-?1736\b', 'KTC-1': r'\bktc-?[123]\b', 'C643': r'\bc643\b', 'HTh7': r'\bhth-?7\b|\bhth ?7\b', 'HTh74': r'\bhth-?74\b',
        'FTC-236/238': r'\bftc-?23[68]\b', 'MZ-CRC-1': r'\bmz-?crc-?1\b', 'OCUT': r'\bocut-?[12]c?\b', 'Nthy-ori': r'\bnthy-?ori', 'THJ': r'\bthj-?(?:16|29)t\b', 'KHM-5M': r'\bkhm-?5m\b',
        'K1': r'\bk-?1\b', 'FRO': r'\bfro\b', 'ARO': r'\baro\b', 'WRO': r'\bwro\b', 'NPA': r'\bnpa(?:-?87)?\b', 'KAT-18': r'\bkat-?18\b', 'HTh83': r'\bhth-?83\b'}
AMBIG = {'TT', 'ML-1', 'K1', 'FRO', 'ARO', 'WRO', 'NPA'}
OURS = {'8305C', '8505C', 'ASH-3', 'B-CPAP', 'BHT-101', 'CAL-62', 'FTC-133', 'HTC-C3', 'IHH-4', 'ML-1', 'RO82-W-1', 'TT', 'TT2609-C02'}
LINEP = {k: re.compile(v) for k, v in LINE.items()}
CTRL = re.compile(r'vehicle|dmso|control|untreated|mock|ctrl|non-?treated|placebo|\bnt\b|\b0 ?(?:nm|µm|μm|um)\b|diluent')
GEN = re.compile(r'sirna|shrna|knock-?down|crispr|overexpress|transfect|lentivir|\bko\b|knock-?out|silenc')
TISS = re.compile(r'tumou?r|tissue|patient|biops|xenograft|\bmice\b|\bmouse\b|fnab|surgical|\bfresh')
DOSE = re.compile(r'(\d+(?:\.\d+)?)\s*(nm|µm|μm|um|mm)\b')
TIME = re.compile(r'(\d+(?:\.\d+)?)\s*(h|hr|hrs|hour|hours|d|day|days|min|mins|minutes)\b')

def parse_samples(text):
    S = []; cur = None
    for line in text.splitlines():
        if line.startswith('^SAMPLE'):
            cur = dict(acc=line.split('=', 1)[1].strip(), title='', src='', ch=[], prot='', desc='', plat='', supp=[]); S.append(cur)
        elif cur is not None and line.startswith('!Sample_'):
            k, _, v = line[8:].partition(' = ')
            if k == 'title': cur['title'] = v
            elif k.startswith('source_name'): cur['src'] = v
            elif k.startswith('characteristics'): cur['ch'].append(v)
            elif k.startswith('treatment_protocol'): cur['prot'] += ' ' + v
            elif k == 'description': cur['desc'] += ' ' + v
            elif k == 'platform_id': cur['plat'] = v
            elif k.startswith('supplementary_file'): cur['supp'].append(v)
    return S

rows = []
for f in sorted((d / 'soft').glob('GSE*.gsm.txt')):
    acc = f.name.split('.')[0]
    r = by_acc.get(acc, {})
    S = parse_samples(f.read_text(errors='replace'))
    if not S: continue
    ser_text = (str(r.get('title', '')) + ' ' + str(r.get('summary', ''))).lower()
    lab = [' | '.join([s['title'], s['src'], ' ; '.join(s['ch']), s['desc'][:200]]).lower() for s in S]
    prot = [s['prot'].lower() for s in S]
    all_lab = ' || '.join(lab)
    thyroid_ctx = bool(re.search(r'thyroid|medullary|anaplastic|papillary|follicular', ser_text + all_lab[:20000]))
    lines_s = Counter(); lines_ser = set()
    for k, p in LINEP.items():
        if k in AMBIG and not thyroid_ctx: continue
        n = sum(bool(p.search(t)) for t in lab)
        if n: lines_s[k] = n
        elif p.search(ser_text) or p.search(' '.join(prot)): lines_ser.add(k)
    panel_d = Counter(); ext_d = Counter(); stem_d = Counter(); panel_t = Counter(); ext_t = Counter()
    for t, tp, te in [(all_lab, panel_d, ext_d), (' '.join(prot), panel_d, ext_d), (ser_text, panel_t, ext_t)]:
        for n, p in PAT.items():
            if p.search(t): tp[n] += 1
        for n, p in EXTP.items():
            if p.search(t): te[n] += 1
        for m in STEM.finditer(t): stem_d[m.group(0)] += 1
    panel_ser = sorted(set(panel_t) - set(panel_d)); ext_ser = sorted(set(ext_t) - set(ext_d))
    def norm_label(s):
        t = (s['src'] or s['title']).lower()
        t = re.sub(r'\b(rep(?:licate)?|sample|biological|bio|tech|technical)[\s_-]*\d+\b', '', t)
        t = re.sub(r'[\s_,;-]*\d+$', '', t)
        return re.sub(r'\s+', ' ', t).strip()[:44]
    groups = Counter(norm_label(s) for s in S)
    known = ' '.join(k.lower() for k in list(panel_d) + list(ext_d))
    stem_only = [s for s in stem_d if s not in known and not any(s.startswith(k.lower()[:6]) for k in list(panel_d) + list(ext_d))]
    n_ctrl = sum(bool(CTRL.search(t)) for t in lab)
    doses = Counter(m.group(1) + m.group(2) for t in lab + prot for m in DOSE.finditer(t))
    times = Counter(m.group(1) + m.group(2)[0] for t in lab + prot for m in TIME.finditer(t))
    rows.append(dict(acc=acc, n=len(S), lines=','.join('%s:%d' % kv for kv in lines_s.most_common(6)), lines_series_text=','.join(sorted(lines_ser))[:40],
                     ours=int(any(k in OURS for k in lines_s) or any(k in OURS for k in lines_ser)), panel=','.join(sorted(panel_d))[:80], panel_ser=','.join(panel_ser)[:60], ext=','.join(sorted(ext_d))[:60], ext_ser=','.join(ext_ser)[:60], stems=','.join(stem_only[:4]), groups='; '.join('%s x%d' % kv for kv in groups.most_common(7))[:260],
                     ctrl=n_ctrl, genetic=int(bool(GEN.search(all_lab + ser_text))), tissue=int(bool(TISS.search(all_lab))), doses=','.join(k for k, _ in doses.most_common(4)),
                     times=','.join(k for k, _ in times.most_common(4)), old=int(acc in old_acc), plat=S[0]['plat'], pm=','.join(map(str, r.get('pubmedids', [])))[:24],
                     supp=str(r.get('suppfile', ''))[:24], title=str(r.get('title', ''))[:120]))
out = d / 'classified.tsv'
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t'); w.writeheader(); [w.writerow(x) for x in rows]
print('series classified:', len(rows), '->', out)
thy = [x for x in rows if x['lines'] or x['lines_series_text']]
dr = [x for x in thy if x['panel'] or x['panel_ser'] or x['ext'] or x['ext_ser'] or x['stems']]
plaus = [x for x in dr if x['ctrl'] > 0]
print('with a thyroid line named (samples or series text):', len(thy), '| + a drug token:', len(dr), '| + a control-like sample:', len(plaus))
def cls(x):
    p = bool(x['panel'] or x['panel_ser']); o = bool(x['ours'])
    return ('A' if p else 'B') if o else ('C' if p else 'D')
C = Counter(cls(x) for x in plaus)
print('classes among design-plausible series (A: our line + panel drug; B: our line + other drug; C: other line + panel drug; D: other + other):', dict(sorted(C.items())))
