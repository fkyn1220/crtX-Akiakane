#!/usr/bin/env python3
"""screen35 step 2b: distance from crtZ to the crtX-containing chain
(core+X primaries chained at 10 kb -- anywhere in the observed 3 kb..194 kb
gap gives the same chaining), plus intervening-protein counts from the
GCF proteome headers for the ambiguous zone."""
import json, os, re
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')
S19 = os.path.join(ROOT, 'screen19', 'work')
loci = json.load(open(os.path.join(W, 'loci.json')))
T_CHAIN = 10000

def gap(a, b):
    if a['contig'] != b['contig']:
        return None
    return max(a['start'] - b['end'], b['start'] - a['end'], 0)

def chain_components(genes):
    """genes: {name: locus}; single-linkage on same contig at T_CHAIN."""
    names = list(genes)
    parent = {n: n for n in names}
    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]; n = parent[n]
        return n
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            d = gap(genes[a], genes[b])
            if d is not None and d <= T_CHAIN:
                parent[find(a)] = find(b)
    comps = defaultdict(list)
    for n in names:
        comps[find(n)].append(n)
    return list(comps.values())

HDR = re.compile(r'^>([^|]+)\|[^|]+\|([^:]+):(\d+)-(\d+)\(')
def proteome_index(acc):
    path = os.path.join(S19, 'genomes', f'{acc}.faa')
    idx = defaultdict(list)
    if not os.path.exists(path):
        return idx
    for line in open(path):
        m = HDR.match(line)
        if m:
            pid, contig, s, e = m.groups()
            idx[contig].append((int(s), int(e)))
    for c in idx:
        idx[c].sort()
    return idx

def intervening(idx, contig, a, b):
    """proteins strictly between intervals a and b on the contig."""
    lo = min(a['end'], b['end']); hi = max(a['start'], b['start'])
    if a['start'] <= b['end'] and b['start'] <= a['end']:
        return 0
    lo = max(a['end'], b['end']) if a['end'] < b['start'] else max(b['end'], a['end'])
    hi = min(a['start'], b['start']) if a['end'] < b['start'] else min(b['start'], a['start'])
    # interval between the two loci:
    left_end = min(a['end'], b['end']) if (a['start'] <= b['start']) else min(b['end'], a['end'])
    right_start = max(a['start'], b['start'])
    left_end = a['end'] if a['start'] <= b['start'] else b['end']
    right_start = b['start'] if a['start'] <= b['start'] else a['start']
    return sum(1 for s, e in idx.get(contig, []) if s >= left_end and e <= right_start)

rows = []
for acc, r in loci.items():
    if r['extract_status'] != 'ok':
        continue
    prim = {g: r['genes'][g]['primary'] for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtX')}
    prim = {g: v for g, v in prim.items() if v}
    if 'crtX' not in prim:
        rows.append((acc, r['species'], None, None, None)); continue
    comps = chain_components(prim)
    xcomp = next(c for c in comps if 'crtX' in c)
    xmembers = {g: prim[g] for g in xcomp}
    zloci = r['genes']['crtZ']['all_loci'] or ([r['genes']['crtZ']['primary']] if r['genes']['crtZ']['primary'] else [])
    best = None; bestpair = None
    for z in zloci:
        for g, v in xmembers.items():
            d = gap(z, v)
            if d is not None and (best is None or d < best):
                best = d; bestpair = (z, v, g)
    rows.append((acc, r['species'], best, bestpair, xmembers))

vals = sorted(d for *_, d, _, _ in [(a, s, dd, p, x) for a, s, dd, p, x in rows] if d is not None)
none_ct = sum(1 for *_, d, _, _ in [(a, s, dd, p, x) for a, s, dd, p, x in rows] if d is None)
print('crtZ-to-crtX-chain distance: same-contig', len(vals), ' different-contig:', none_ct)
b = Counter()
for v in vals:
    if v == 0: b['0'] += 1
    elif v <= 1000: b['1-1000'] += 1
    elif v <= 2000: b['1001-2000'] += 1
    elif v <= 5000: b['2001-5000'] += 1
    elif v <= 10000: b['5001-10000'] += 1
    elif v <= 50000: b['10001-50000'] += 1
    else: b['>50000'] += 1
for k in ['0', '1-1000', '1001-2000', '2001-5000', '5001-10000', '10001-50000', '>50000']:
    print(f'  {k}: {b[k]}')

print('\ncases with distance > 1000 bp: intervening proteins between crtZ and nearest chain gene')
for acc, sp, d, pair, xm in rows:
    if d is not None and d > 1000:
        z, v, g = pair
        idx = proteome_index(acc)
        n = intervening(idx, z['contig'], z, v)
        print(f'  {d:>7} bp  intervening={n:>3}  nearest={g}  {acc}  {sp}')
print('\ncases with distance 1-1000 bp: intervening proteins (sample check, all listed)')
for acc, sp, d, pair, xm in rows:
    if d is not None and 0 < d <= 1000:
        z, v, g = pair
        idx = proteome_index(acc)
        n = intervening(idx, z['contig'], z, v)
        print(f'  {d:>7} bp  intervening={n:>3}  nearest={g}  {acc}  {sp}')
print('\ndifferent-contig cases:')
for acc, sp, d, pair, xm in rows:
    if d is None:
        print('  ', acc, sp)
json.dump([{'accession': a, 'species': s, 'dz_chain': d} for a, s, d, _, _ in rows],
          open(os.path.join(W, 'dz_chain.json'), 'w'), ensure_ascii=False)
