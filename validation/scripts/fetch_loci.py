#!/usr/bin/env python3
"""Helper (not part of the tool): fetch from a remote 1000G CRAM only the containers that overlap
the given regions (CRAI reference ids: chr1-22 = 0-21, chrX = 22, chrY = 23) by HTTP range and
write a small valid CRAM. usage: fetch_loci.py URL OUT.cram REGIONS.tsv (refid, start, end; 1-based)"""
import sys, gzip, urllib.request, os
url, out, regf = sys.argv[1], sys.argv[2], sys.argv[3]
regs = [tuple(int(x) for x in l.split()[:3]) for l in open(regf) if l.strip()]
def get(u, rng=None):
    req = urllib.request.Request(u)
    if rng: req.add_header('Range', 'bytes=%d-%d' % rng)
    err = None
    for i in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r: return r.read()
        except Exception as e: err = e
    raise err
rows = [l.split('\t') for l in gzip.decompress(get(url + '.crai')).decode().split('\n') if l]
offs = sorted({int(r[3]) for r in rows})
nxt = {o: offs[i + 1] if i + 1 < len(offs) else None for i, o in enumerate(offs)}
def hit(r):
    rid, s, span = int(r[0]), int(r[1]), int(r[2])
    return any(rid == a and s <= e and s + span >= b for a, b, e in regs)
want = sorted({int(r[3]) for r in rows if hit(r)})
ranges = []
for o in want:
    e = nxt[o]
    if e is None: raise SystemExit('last container has no end')
    if ranges and ranges[-1][1] == o: ranges[-1][1] = e
    else: ranges.append([o, e])
tmp = out + '.part'
with open(tmp, 'wb') as f:
    f.write(get(url, (0, offs[0] - 1)))
    for a, b in ranges: f.write(get(url, (a, b - 1)))
    size = int(urllib.request.urlopen(urllib.request.Request(url, method='HEAD'), timeout=60).headers['Content-Length'])
    f.write(get(url, (size - 38, size - 1)))
os.rename(tmp, out)
print(out, sum(b - a for a, b in ranges), 'bytes', len(want), 'containers')
