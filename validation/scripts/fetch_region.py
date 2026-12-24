#!/usr/bin/env python3
"""Hilfsskript (nicht Teil des Tools): holt aus einer entfernten 1000G-CRAM nur die Container
bestimmter Referenz-IDs per HTTP-Range und schreibt eine kleine, gültige CRAM-Datei.
Aufruf: fetch_region.py URL OUT.cram REFID[,REFID...]"""
import sys, gzip, urllib.request, os
url, out, ids = sys.argv[1], sys.argv[2], {int(x) for x in sys.argv[3].split(',')}
def get(u, rng=None):
    req = urllib.request.Request(u)
    if rng: req.add_header('Range', 'bytes=%d-%d' % rng)
    for i in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r: return r.read()
        except Exception as e:
            err = e
    raise err
crai = gzip.decompress(get(url + '.crai')).decode().split('\n')
rows = [l.split('\t') for l in crai if l]
offs = sorted({int(r[3]) for r in rows})
first = offs[0]
want = sorted({int(r[3]) for r in rows if int(r[0]) in ids})
nxt = {o: offs[i+1] if i+1 < len(offs) else None for i, o in enumerate(offs)}
# zusammenhängende Container zu Bereichen zusammenfassen
ranges = []
for o in want:
    e = nxt[o]
    if e is None: raise SystemExit('letzter Container ohne Ende')
    if ranges and ranges[-1][1] == o: ranges[-1][1] = e
    else: ranges.append([o, e])
tmp = out + '.part'
with open(tmp, 'wb') as f:
    f.write(get(url, (0, first - 1)))
    for a, b in ranges: f.write(get(url, (a, b - 1)))
    # CRAM-3.0-EOF-Container
    size = int(urllib.request.urlopen(urllib.request.Request(url, method='HEAD'), timeout=60).headers['Content-Length'])
    f.write(get(url, (size - 38, size - 1)))  # EOF-Container der Originaldatei
os.rename(tmp, out)
print(out, sum(b - a for a, b in ranges), 'bytes', len(want), 'containers')
