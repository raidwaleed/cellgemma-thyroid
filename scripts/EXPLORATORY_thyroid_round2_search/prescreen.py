# EXPLORATORY (22 Dec 2026): search utility for the thyroid reality-check round 2 candidate search. Not part of any locked analysis. Reads public GEO metadata only (labels, no expression values).
import json, re, sys
from pathlib import Path
d = Path(sys.argv[1])
summ = json.load(open(d / 'summ' / 'series_esummary.json'))
src = json.load(open(d / 'summ' / 'series_sources.json'))
old = {x for x in re.split(r'[\s,]+', Path(sys.argv[2]).read_text()) if x}

UNAMB = r'8505c|8305c|b-?cpap|tpc-?1\b|sw-?1736|cal-?62|ftc-?133|ftc-?23[68]|ash-?3\b|bht-?101|ktc-?[123]\b|\bc643\b|hth-?7\b|hth ?7\b|ihh-?4|ro82|mz-?crc-?1|tt2609|htc-?c3|ocut-?[12]|nthy-?ori|thj-?(?:16|29)t|khm-?5m|8505-c'
TRT = r'treat|inhibit|drug|vehicle|dmso|compound|\bnm\b|\bum\b|µm|μm|dose|resistan|respons|therap|agonist|antagonist|\bnutlin|\bjq1|rapamycin|everolimus|vemurafenib|dabrafenib|selumetinib|trametinib|sorafenib|lenvatinib|vandetanib|cabozantinib|palbociclib|dinaciclib|niraparib|olaparib|vorinostat|panobinostat|bortezomib|doxorubicin|paclitaxel|cisplatin|metformin|retinoic|radiation|irradiat'
rows = []
for uid, r in summ.items():
    acc = r.get('accession', '')
    if not acc.startswith('GSE'):
        continue
    samples = r.get('samples') or []
    stext = ' | '.join(str(s.get('title', '')) for s in samples)
    text = ' '.join([str(r.get('title', '')), str(r.get('summary', '')), stext]).lower()
    n = int(r.get('n_samples') or 0)
    gt = str(r.get('gdstype', ''))
    human = 'sapiens' in str(r.get('taxon', '')).lower()
    expr = 'expression profiling' in gt.lower() or 'sequencing' in gt.lower() or 'array' in gt.lower()
    thy = bool(re.search(r'thyroid|' + UNAMB, text))
    unamb = sorted(set(m.group(0) for m in re.finditer(UNAMB, text)))
    trt = bool(re.search(TRT, text))
    rows.append(dict(acc=acc, n=n, gt=gt[:40], human=human, expr=expr, thy=thy, trt=trt, lines=','.join(unamb)[:60],
                     old=(uid in old), via_gsm=('via_GSM' in src.get(uid, [])), title=str(r.get('title', ''))[:110],
                     supp=str(r.get('suppfile', ''))[:30], gpl=str(r.get('gpl', ''))[:30], pm=','.join(map(str, r.get('pubmedids', [])))[:30]))
print('series with summaries:', len(rows))
H = [x for x in rows if x['human']]
print('human:', len(H), '| expression/array/sequencing type:', sum(x['expr'] for x in H))
sel = [x for x in H if x['expr'] and 4 <= x['n'] <= 600]
print('human, expression type, 4-600 samples:', len(sel))
print('  + thyroid word or unambiguous thyroid line anywhere in title/summary/sample titles:', sum(x['thy'] for x in sel))
cand = [x for x in sel if (x['thy'] and x['trt']) or x['via_gsm']]
print('  prescreened for label fetch (thyroid+treatment words, or hit at sample level):', len(cand), '| of those new vs earlier scan:', sum(not x['old'] for x in cand))
import csv
with open(d / 'prescreen.tsv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter='\t'); w.writeheader()
    for x in cand: w.writerow(x)
print('written:', d / 'prescreen.tsv')
