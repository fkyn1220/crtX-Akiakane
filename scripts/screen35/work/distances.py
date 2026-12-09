#!/usr/bin/env python3
"""screen35 step 2: empirical distance distributions on the coordinate
basis, to fix the linkage threshold from data (not by convention).
For every extracted accession:
  * dZ  = gap (bp) from the closest crtZ locus to the nearest primary
          locus of crtE/B/I/Y/X on the same contig (None = no crtZ locus
          shares a contig with any cluster gene)
  * chain gaps between consecutive primary crt loci on crtX's contig
"""
import json, os
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')
loci = json.load(open(os.path.join(W, 'loci.json')))

def gap(a, b):
    """bp between two intervals (0 if overlapping/abutting)."""
    if a['contig'] != b['contig']:
        return None
    return max(a['start'] - b['end'], b['start'] - a['end'], 0)

dz = []
chain_gaps = []
for acc, r in loci.items():
    if r['extract_status'] != 'ok':
        continue
    prim = {g: r['genes'][g]['primary'] for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtX')}
    prim = {g: v for g, v in prim.items() if v}
    zloci = r['genes']['crtZ']['all_loci'] or ([r['genes']['crtZ']['primary']] if r['genes']['crtZ']['primary'] else [])
    best = None
    for z in zloci:
        for g, v in prim.items():
            d = gap(z, v)
            if d is not None and (best is None or d < best):
                best = d
    dz.append((acc, r['species'], best, len(zloci)))
    x = prim.get('crtX')
    if x:
        same = sorted([v for v in prim.values() if v['contig'] == x['contig']],
                      key=lambda v: v['start'])
        for a, b in zip(same, same[1:]):
            chain_gaps.append(max(b['start'] - a['end'], 0))

vals = sorted(d for _, _, d, _ in dz if d is not None)
none_ct = sum(1 for _, _, d, _ in dz if d is None)
print('accessions with crtZ locus on a cluster contig:', len(vals), ' different-contig/none:', none_ct)
print('\ndZ distribution (bp):')
buckets = Counter()
for v in vals:
    if v == 0: buckets['0'] += 1
    elif v <= 100: buckets['1-100'] += 1
    elif v <= 500: buckets['101-500'] += 1
    elif v <= 1000: buckets['501-1000'] += 1
    elif v <= 2000: buckets['1001-2000'] += 1
    elif v <= 5000: buckets['2001-5000'] += 1
    elif v <= 10000: buckets['5001-10000'] += 1
    elif v <= 50000: buckets['10001-50000'] += 1
    else: buckets['>50000'] += 1
for k in ['0', '1-100', '101-500', '501-1000', '1001-2000', '2001-5000', '5001-10000', '10001-50000', '>50000']:
    print(f'  {k}: {buckets[k]}')
print('\ndZ values between 1000 and 60000 (the ambiguous zone):')
for acc, sp, d, nz in dz:
    if d is not None and 1000 < d < 60000:
        print(f'  {d:>7}  {acc}  {sp}  (crtZ loci: {nz})')
print('\nchain gaps between primary crt loci on crtX contig:')
cg = Counter()
for v in chain_gaps:
    if v == 0: cg['0'] += 1
    elif v <= 100: cg['1-100'] += 1
    elif v <= 500: cg['101-500'] += 1
    elif v <= 1000: cg['501-1000'] += 1
    elif v <= 2000: cg['1001-2000'] += 1
    elif v <= 5000: cg['2001-5000'] += 1
    elif v <= 10000: cg['5001-10000'] += 1
    else: cg['>10000'] += 1
for k in ['0', '1-100', '101-500', '501-1000', '1001-2000', '2001-5000', '5001-10000', '>10000']:
    print(f'  {k}: {cg[k]}')
print('\nchain gaps > 2000 bp (detail):')
det = []
for acc, r in loci.items():
    if r['extract_status'] != 'ok':
        continue
    prim = {g: r['genes'][g]['primary'] for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtX')}
    prim = {g: v for g, v in prim.items() if v}
    x = prim.get('crtX')
    if not x:
        continue
    same = sorted([(g, v) for g, v in prim.items() if v['contig'] == x['contig']],
                  key=lambda gv: gv[1]['start'])
    for (g1, a), (g2, b) in zip(same, same[1:]):
        d = max(b['start'] - a['end'], 0)
        if d > 2000:
            det.append((d, acc, r['species'], g1, g2))
for d, acc, sp, g1, g2 in sorted(det, reverse=True):
    print(f'  {d:>8}  {acc}  {sp}  {g1}-{g2}')
json.dump({'dz': dz}, open(os.path.join(W, 'dz.json'), 'w'), ensure_ascii=False)
