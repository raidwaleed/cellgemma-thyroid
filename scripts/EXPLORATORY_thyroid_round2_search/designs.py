# EXPLORATORY (22 Dec 2026): search utility for the thyroid reality-check round 2 candidate search. Not part of any locked analysis. Reads public GEO metadata only (labels, no expression values).
import json, re, sys
from collections import Counter
from pathlib import Path
d = Path(sys.argv[1])
summ = json.load(open(d / 'summ' / 'series_esummary.json'))
by = {r['accession']: r for r in summ.values() if str(r.get('accession', '')).startswith('GSE')}
KEEP = re.compile(r'^(cell line|treatment|agent|drug|compound|dose|concentration|time|duration|genotype|condition|group|stimul|vehicle|sample type|treated with|exposure|passage|cell type)', re.I)
for acc in sys.argv[2:]:
    r = by.get(acc, {})
    t = (d / 'soft' / (acc + '.gsm.txt')).read_text(errors='replace')
    blocks = t.split('^SAMPLE = ')[1:]
    groups = Counter()
    for b in blocks:
        ch = []; title = ''
        for l in b.splitlines():
            if l.startswith('!Sample_title = '): title = l[16:]
            elif l.startswith('!Sample_characteristics_ch1 = '):
                v = l[30:]; k = v.split(':', 1)[0].strip()
                if KEEP.match(k): ch.append(v.strip())
        groups[' ; '.join(ch)[:150] or ('(title) ' + re.sub(r'\d+$', '', title)[:60])] += 1
    print('=' * 6, acc, '| n', r.get('n_samples'), '|', str(r.get('gdstype', ''))[:26], '|', str(r.get('gpl', ''))[:10], '| supp', r.get('suppfile'), '| pm', r.get('pubmedids'))
    print('  T:', str(r.get('title', ''))[:150])
    print('  S:', re.sub(r'\s+', ' ', str(r.get('summary', '')))[:300])
    for g, c in groups.most_common(9): print('   %2dx %s' % (c, g))
