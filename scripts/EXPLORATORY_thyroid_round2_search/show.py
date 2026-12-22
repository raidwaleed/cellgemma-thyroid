# EXPLORATORY (22 Dec 2026): search utility for the thyroid reality-check round 2 candidate search. Not part of any locked analysis. Reads public GEO metadata only (labels, no expression values).
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline=''), delimiter='\t'))
def cls(x):
    p = bool(x['panel'] or x['panel_ser']); o = x['ours'] == '1'
    return ('A' if p else 'B') if o else ('C' if p else 'D')
sel = [x for x in rows if (x['lines'] or x['lines_series_text']) and (x['panel'] or x['panel_ser'] or x['ext'] or x['ext_ser'] or x['stems']) and int(x['ctrl']) > 0]
want = set(sys.argv[2]) if len(sys.argv) > 2 else set('ABCD')
for c in sorted(want):
    grp = [x for x in sel if cls(x) == c]
    print('=== class %s: %d series ===' % (c, len(grp)))
    for x in sorted(grp, key=lambda x: x['acc']):
        flags = ('G' if x['genetic'] == '1' else '-') + ('T' if x['tissue'] == '1' else '-') + ('*' if x['old'] == '1' else ' ')
        print('%s %-10s n=%-3s %s | L:%s%s | P:%s%s | X:%s%s%s | ctrl %s | %s | %s | %s' % (flags, x['acc'], x['n'], x['plat'][:8], x['lines'][:34], ('(+' + x['lines_series_text'][:14] + ')') if x['lines_series_text'] else '',
              x['panel'][:36], ('(s:' + x['panel_ser'][:28] + ')') if x['panel_ser'] else '', x['ext'][:26], ('(s:' + x['ext_ser'][:22] + ')') if x['ext_ser'] else '', ('|S:' + x['stems'][:22]) if x['stems'] else '', x['ctrl'], x['doses'][:14], x['times'][:12], x['title'][:64]))
        if len(sys.argv) > 3: print('      groups:', x['groups'][:230])
