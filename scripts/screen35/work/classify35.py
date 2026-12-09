#!/usr/bin/env python3
"""screen35 step 3: coordinate-based cluster-type classification.

Single evidence basis: RefSeq (GCF) representative-genome coordinates
(screen19 protein_matrix targets + GCF-proteome HMM all-hits + tblastn
envelopes for DNA-level genes). Submitter-annotation CDS sets are never
used. Presence arbitration is screen19's final status (unchanged).

Thresholds (fixed from the empirical distributions in distances.py /
distances2.py, see screen35/結果.md):
  T_CHAIN = 10,000 bp: chaining of primary crtE/B/I/Y/X loci into one
    cluster. Observed intra-cluster gaps <= 2,906 bp; next gap 194,116 bp.
  T_LINK  = 10,000 bp: crtZ counts as linked if any crtZ locus lies within
    this gap of the nearest crtX-chain gene on the same contig. Observed
    linked envelope 0..8,666 bp (<=8 intervening proteins, nearest gene
    crtB in every case); next value 267,604 bp (>30x jump).
  Reverse strand of crtZ is the standard configuration and is NOT
  evidence of separation.
"""
import json, os, re
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')
loci = json.load(open(os.path.join(W, 'loci.json')))
T_CHAIN = 10000
T_LINK = 10000
QUERY = 'BBA66854.1'
CP = re.compile(r'CP\d{6}')

def gap(a, b, rec=None):
    """bp gap between two loci; negative (overlap) -> 0. On complete
    circular replicons (CP accessions) the wrap-around distance across
    the origin is also considered (Pantoea sp. BRR-3P: crtX is annotated
    as an origin-spanning CDS and the cluster wraps the origin)."""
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

def chain(genes, t, rec=None):
    names = list(genes)
    parent = {n: n for n in names}
    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]; n = parent[n]
        return n
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            d = gap(genes[a], genes[b], rec)
            if d is not None and d <= t:
                parent[find(a)] = find(b)
    comps = defaultdict(list)
    for n in names:
        comps[find(n)].append(n)
    return list(comps.values())

def classify(r, t_link=T_LINK):
    prim = {g: r['genes'][g]['primary'] for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtX')}
    prim = {g: v for g, v in prim.items() if v}
    comps = chain(prim, T_CHAIN, r)
    xcomp = next((c for c in comps if 'crtX' in c), [])
    core_in = sum(1 for g in ('crtE', 'crtB', 'crtI', 'crtY') if g in xcomp)
    xmembers = {g: prim[g] for g in xcomp}
    zloci = r['genes']['crtZ']['all_loci'] or ([r['genes']['crtZ']['primary']] if r['genes']['crtZ']['primary'] else [])
    zst = r['genes']['crtZ']['status']
    z_present = zst in ('P', 'PD', 'D', 'Dfrag')
    best = None; best_z = None; via_secondary = False
    for z in zloci:
        for g, v in xmembers.items():
            d = gap(z, v, r)
            if d is not None and (best is None or d < best):
                best = d; best_z = z
    z_linked = best is not None and best <= t_link
    if z_linked and r['genes']['crtZ']['primary'] is not None:
        dprim = min((gap(r["genes"]["crtZ"]["primary"], v, r) for v in xmembers.values()), default=None)
        via_secondary = not (dprim is not None and dprim <= t_link)
    z_same_contig = best is not None
    if core_in == 4 and z_linked:
        typ = '完全クラスター型'
    elif core_in == 3 and z_linked:
        typ = 'ほぼ完全クラスター型'
    elif core_in >= 3 and z_present and not z_linked:
        typ = '分離型（crtZ分離）'
    elif core_in == 0 and not z_linked:
        typ = 'crtX単独型'
    else:
        typ = '部分クラスター型'
    return {'type': typ, 'core_in': core_in, 'xcomp': sorted(xcomp),
            'z_present': z_present, 'z_status': zst, 'z_linked': z_linked,
            'z_gap': best, 'z_same_contig': z_same_contig,
            'z_n_loci': len(zloci), 'z_via_secondary': via_secondary,
            'z_best_bits': (best_z or {}).get('bits')}

out = {}
for acc, r in loci.items():
    base = {'accession': acc, 'species': r['species'], 'set': r['set'],
            'family': r['family'], 'genus': r['genus'], 'gcf': r['gcf']}
    if acc == QUERY:
        base.update({'type': '登録配列上は分離・ゲノム位置未検証', 'special': 'query_strain'})
    elif r['extract_status'] != 'ok':
        base.update({'type': '検証不能', 'special': 'no_assembly'})
    elif r['n50'] is not None and r['n50'] < 10000 and classify(r)['type'] in (
            'crtX単独型', '分離型（crtZ分離）', '部分クラスター型'):
        # assembly shattered below cluster scale (Halomonas sp. 707D4:
        # 764 contigs, N50 6,372 bp; crtX sits at a contig edge). Types that
        # rest on OBSERVED adjacency (完全/ほぼ完全) are unaffected by
        # fragmentation, but types that rest on NON-adjacency cannot be
        # resolved: a contig break can hide the cluster. Only 707D4 hits
        # this rule (Rosenbergiella epipactidis, N50 7,971, is 完全 with
        # crtZ at gap 0 and keeps its type).
        c = classify(r)
        c.update({'type': '判定不能', 'special': 'assembly_fragmented',
                  'would_be_type': c['type']})
        base.update(c)
    else:
        base.update(classify(r))
    out[acc] = base

json.dump(out, open(os.path.join(W, 'new_types35.json'), 'w'), ensure_ascii=False, indent=1)

for s in ('main', 'beta'):
    c = Counter(v['type'] for v in out.values() if v['set'] == s)
    print(s, dict(c), ' total:', sum(c.values()))
print('\n--- non-完全 main cases (diagnostics) ---')
for acc, v in sorted(out.items()):
    if v['set'] == 'main' and v['type'] not in ('完全クラスター型',):
        print(json.dumps(v, ensure_ascii=False))
print('\n--- linkage via secondary crtZ copy ---')
for acc, v in out.items():
    if v.get('z_via_secondary'):
        print(' ', acc, v['species'], 'z_gap:', v['z_gap'], 'loci:', v['z_n_loci'], 'bits:', v['z_best_bits'])
print('\n--- sensitivity: types at T_LINK=2000 / 5000 (main) ---')
for t in (2000, 5000):
    c = Counter()
    for acc, r in loci.items():
        if r['set'] != 'main' or r['extract_status'] != 'ok' or acc == QUERY:
            continue
        c[classify(r, t)['type']] += 1
    print(' T =', t, dict(c))
