#!/usr/bin/env python3
"""screen35 step 3b: per-case locus maps for all non-完全 main cases and
for the 1-10 kb crtZ-gap tail; intervening-protein products for the tail."""
import json, os, re
from collections import defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')
S19 = os.path.join(ROOT, 'screen19', 'work')
loci = json.load(open(os.path.join(W, 'loci.json')))
types = json.load(open(os.path.join(W, 'new_types35.json')))

def show(acc):
    r = loci[acc]
    print(f"== {acc} {r['species']}  GCF={r['gcf']} contigs={r['contigs']} N50={r['n50']}  -> {types[acc]['type']}")
    rows = []
    for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtZ', 'crtX'):
        e = r['genes'][g]
        ls = e['all_loci'] if g == 'crtZ' and e['all_loci'] else ([e['primary']] if e['primary'] else [])
        for i, l in enumerate(ls):
            rows.append((l['contig'], l['start'], g + ('' if i == 0 else f'#{i+1}'),
                         l['start'], l['end'], l['strand'], e['status'], round(l.get('bits', 0), 1)))
    for contig, _, g, s, e_, st, status, bits in sorted(rows):
        print(f"   {g:8} {contig}: {s}-{e_} ({'+' if st == 1 else '-'}) status={status} bits={bits}")
    print()

for acc, v in sorted(types.items()):
    if v['set'] == 'main' and v['type'] in ('部分クラスター型', 'crtX単独型') and v['genus'] != 'Leclercia':
        show(acc)

print('##### crtZ-gap tail (1000 < gap <= 10000): strand + intervening proteins #####')
HDR = re.compile(r'^>([^|]+)\|[^|]+\|([^:]+):(\d+)-(\d+)\((-?\d+)\)\s*(.*)$')
for acc, v in sorted(types.items()):
    if v.get('z_gap') and 1000 < v['z_gap'] <= 10000:
        r = loci[acc]
        z = min(r['genes']['crtZ']['all_loci'], key=lambda l: l['start'])
        # nearest chain gene = crtB primary in all these cases
        b = r['genes']['crtB']['primary']
        print(f"== {acc} {r['species']} gap={v['z_gap']} crtZ strand={z['strand']} crtB strand={b['strand']}")
        lo, hi = (z['end'], b['start']) if z['end'] < b['start'] else (b['end'], z['start'])
        path = os.path.join(S19, 'genomes', f'{acc}.faa')
        for line in open(path):
            m = HDR.match(line)
            if m and m.group(2) == z['contig']:
                s, e = int(m.group(3)), int(m.group(4))
                if s >= lo and e <= hi:
                    print(f"   intervening: {m.group(1)} {s}-{e} {m.group(6)[:90]}")
        print()
