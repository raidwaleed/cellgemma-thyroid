# EXPLORATORY (22 Dec 2026): search utility for the thyroid reality-check round 2 candidate search. Not part of any locked analysis. Reads public GEO metadata only (labels, no expression values).
import csv, sys, time, threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
d = Path(sys.argv[1]); out = d / 'soft'; out.mkdir(exist_ok=True)
rows = list(csv.DictReader(open(d / 'prescreen.tsv'), delimiter='\t'))
rows.sort(key=lambda r: int(r['n']))
accs = [r['acc'] for r in rows]
lock = threading.Lock(); st = dict(ok=0, fail=0, done=0)
def work(acc):
    f = out / (acc + '.gsm.txt')
    if f.exists() and f.stat().st_size > 0:
        with lock: st['ok'] += 1; st['done'] += 1
        return
    S = requests.Session(); good = False
    for a in range(4):
        try:
            r = S.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi', params=dict(acc=acc, targ='gsm', form='text', view='brief'), timeout=240)
            if r.status_code == 200 and len(r.content) > 50:
                f.write_bytes(r.content[:6_000_000]); good = True; break
        except Exception:
            pass
        time.sleep(2 * (a + 1))
    time.sleep(0.4)
    with lock:
        st['ok' if good else 'fail'] += 1; st['done'] += 1
        if st['done'] % 25 == 0: print(st['done'], '/', len(accs), 'ok', st['ok'], 'fail', st['fail'], flush=True)
with ThreadPoolExecutor(max_workers=3) as ex:
    list(ex.map(work, accs))
print('DONE ok', st['ok'], 'fail', st['fail'], flush=True)
