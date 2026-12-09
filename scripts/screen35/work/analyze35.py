#!/usr/bin/env python3
"""screen35 step 4: cross-tab vs screen28, terminal-position recount on
coordinate-based gene arrays, and the ASR trait table."""
import csv, json, os
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')
loci = json.load(open(os.path.join(W, 'loci.json')))
types = json.load(open(os.path.join(W, 'new_types35.json')))

# ---------- cross-tab vs screen28 ----------
led28 = {}
with open(os.path.join(ROOT, 'screen28', '台帳_再判定.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        led28[r['accession']] = r
ct = Counter()
for acc, v in types.items():
    ct[(led28[acc]['new_type'], v['type'])] += 1
print('=== cross-tab screen28 (rows) x screen35 (cols) ===')
rows = sorted({a for a, _ in ct}); cols = sorted({b for _, b in ct})
print('screen28 \\ screen35\t' + '\t'.join(cols))
for a in rows:
    print(a + '\t' + '\t'.join(str(ct.get((a, b), 0)) for b in cols))

# ---------- screen35 ledger ----------
with open(os.path.join(ROOT, 'screen35', '台帳_再判定_座標ベース.tsv'), 'w', newline='') as f:
    wtr = csv.writer(f, delimiter='\t')
    wtr.writerow(['accession', 'species', 'set', 'family', 'genus', 'gcf',
                  'screen28_type', 'screen35_type', 'core_in_cluster',
                  'crtZ_gap_bp', 'crtZ_n_loci', 'basis'])
    for acc, v in sorted(types.items()):
        basis = ('RefSeq(GCF)座標: protein_matrix target + GCFプロテオームHMM全ヒット'
                 ' + tblastn包絡（DNAレベル遺伝子）')
        if v.get('special') == 'no_assembly':
            basis = '参照ゲノム（GCF）なし: 座標検証不能'
        elif v.get('special') == 'query_strain':
            basis = '登録配列 LC317091/LC317092 上は別アクセッション。ゲノム位置は未検証'
        elif v.get('special') == 'assembly_fragmented':
            basis = 'アセンブリ断片化（N50<10kb）により座位構造を解像不能'
        wtr.writerow([acc, v['species'], v['set'], v['family'], v['genus'], v['gcf'],
                      led28[acc]['new_type'], v['type'], v.get('core_in', ''),
                      v.get('z_gap', ''), v.get('z_n_loci', ''), basis])

# ---------- terminal position recount ----------
import re
CP = re.compile(r'CP\d{6}')

def gap(a, b, rec=None):
    if a['contig'] != b['contig']:
        return None
    lin = max(a['start'] - b['end'], b['start'] - a['end'], 0)
    if rec is not None and CP.search(a['contig']):
        L = (rec.get('contig_len_proxy') or {}).get(a['contig'])
        if L:
            lo, hi = (a, b) if a['start'] <= b['start'] else (b, a)
            wrap = (L - hi['end']) + lo['start']
            return min(lin, max(wrap, 0))
    return lin

def lin_gap(a, b):
    if a['contig'] != b['contig']:
        return None
    return max(a['start'] - b['end'], b['start'] - a['end'], 0)

T_CHAIN = 10000
term = {'terminal': 0, 'internal': 0}
patterns = Counter()
internal_cases = []
n_arrays = 0
for acc, v in types.items():
    if not v.get('z_linked'):
        continue
    r = loci[acc]
    prim = {g: r['genes'][g]['primary'] for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtX')}
    prim = {g: x for g, x in prim.items() if x}
    # X-chain members (same chaining as classify35)
    names = list(prim); parent = {n: n for n in names}
    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]; n = parent[n]
        return n
    wrapped = any(x['end'] - x['start'] > 2500 for x in prim.values())
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            d = gap(prim[a], prim[b], r)
            if d is not None and d <= T_CHAIN:
                parent[find(a)] = find(b)
                if lin_gap(prim[a], prim[b]) is not None and d < lin_gap(prim[a], prim[b]):
                    wrapped = True
    xmembers = {g: prim[g] for g in names if find(g) == find('crtX')}
    # linked crtZ locus: the one within T_LINK of the chain
    zloci = r['genes']['crtZ']['all_loci'] or [r['genes']['crtZ']['primary']]
    zlink = None; zd = None
    for z in zloci:
        for g, x in xmembers.items():
            d = gap(z, x, r)
            if d is not None and d <= 10000 and (zd is None or d < zd):
                zd = d; zlink = z
    members = dict(xmembers); members['crtZ'] = zlink
    arr = sorted([(x['start'], x['end'], g) for g, x in members.items()])
    order = [g for _, _, g in arr]
    if wrapped:
        # circular order: cut the circle at the largest inter-gene gap
        items = [(g, members[g]) for _, _, g in arr]
        gaps = []
        for i in range(len(items)):
            g1, l1 = items[i]; g2, l2 = items[(i + 1) % len(items)]
            gaps.append(gap(l1, l2, r) if i + 1 < len(items) else gap(l2, l1, r))
        cut = gaps.index(max(gaps))
        order = [g for g, _ in items[cut + 1:] + items[:cut + 1]]
        print('wrapped array:', acc, v['species'], '->', '-'.join(order))
    patterns['-'.join(order)] += 1
    n_arrays += 1
    if order[0] == 'crtZ' or order[-1] == 'crtZ':
        term['terminal'] += 1
    else:
        term['internal'] += 1
        internal_cases.append((acc, v['species'], '-'.join(order)))
print(f"\n=== terminal recount: arrays built {n_arrays}, terminal {term['terminal']}, internal {term['internal']} ===")
print('internal cases:')
for c in internal_cases:
    print('  ', c)
print('top patterns:')
for p, n in patterns.most_common(8):
    print(f'  {n:>4}  {p}')
print('n patterns:', len(patterns))

# ---------- ASR trait ----------
trait = {}
for acc, v in types.items():
    if v['set'] != 'main':
        continue
    if v.get('special') or v['type'] == '判定不能':
        continue
    trait[acc] = 1 if v.get('z_linked') else 0
print('\nASR trait (main): n =', len(trait), ' linked =', sum(trait.values()),
      ' non-linked =', len(trait) - sum(trait.values()))
print('non-linked by type:', Counter(types[a]['type'] for a in trait if trait[a] == 0))
with open(os.path.join(W, 'crtz_trait35.tsv'), 'w', newline='') as f:
    wtr = csv.writer(f, delimiter='\t')
    wtr.writerow(['accession', 'species', 'screen35_type', 'trait_linked'])
    for acc, t in sorted(trait.items()):
        wtr.writerow([acc, types[acc]['species'], types[acc]['type'], t])
json.dump({'terminal': term, 'n_arrays': n_arrays,
           'patterns': patterns.most_common(), 'internal_cases': internal_cases},
          open(os.path.join(W, 'terminal35.json'), 'w'), ensure_ascii=False, indent=1)
