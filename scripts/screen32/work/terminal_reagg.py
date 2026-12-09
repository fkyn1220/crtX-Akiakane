#!/usr/bin/env python3
"""screen32 item 4: re-aggregate crtZ terminal placement by genus and family.
Rebuilds crt-gene arrays for the NEW linked set exactly as screen28's
rerun_analyses.py (array_f2 / array_gcf), saves per-accession arrays, then
aggregates: species level, genus level (screen23 representatives + per-genus
all-terminal fraction), family level.
"""
import csv, json, os, re
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W28 = os.path.join(ROOT, 'screen28', 'work')
OUT = os.path.join(ROOT, 'screen32', 'work')
CORE = ['crtE', 'crtB', 'crtI', 'crtY']
CUTOFF = {'crtE': 403, 'crtB': 300, 'crtI': 300, 'crtY': 300, 'crtZ': 150}

raw_hits = json.load(open(os.path.join(W28, 'prot_hits.json')))
new_rows = json.load(open(os.path.join(W28, 'new_types.json')))
fm = {r['accession']: r for r in json.load(open(os.path.join(ROOT, 'screen19', 'work', 'final_matrix.json')))}
pm = {r['accession']: r for r in json.load(open(os.path.join(ROOT, 'screen19', 'work', 'protein_matrix.json')))}
nb = {}
with open(os.path.join(ROOT, 'shared', 'neighbors.tsv')) as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        nb.setdefault(r['accession'], []).append(r)

def accepted(gene, bits):
    if bits >= CUTOFF[gene]:
        return 'P'
    if gene != 'crtZ' and bits >= 150:
        return 'PD'
    return None

def f2_genes(acc):
    out = {}
    for r in nb.get(acc, []):
        if r['is_crtx'] == '1':
            continue
        hits = raw_hits.get(f"{acc}|{r['protein_id']}")
        if not hits:
            continue
        cand = [(g, float(b)) for g, b in hits.items() if accepted(g, float(b))]
        if not cand:
            continue
        gene, bits = max(cand, key=lambda kv: kv[1])
        out.setdefault(gene, []).append({'protein_id': r['protein_id'],
                                         'rel': int(r['rel']), 'bits': bits})
    return out

def array_f2(acc):
    genes = f2_genes(acc)
    items = [(0, 'crtX')]
    for g, hs in genes.items():
        for h in hs:
            items.append((h['rel'], g))
    items.sort()
    return [g for _, g in items]

pat = re.compile(r'\|([^|]+):(\d+)-(\d+)\((-?\d+)\)$')
def array_gcf(acc):
    r = pm[acc]
    vd = r.get('crtx_verify_detail') or {}
    m = pat.search(vd.get('target', ''))
    if not m:
        return None
    items = [(int(m.group(2)), 'crtX')]
    f = fm[acc]
    for g in CORE + ['crtZ']:
        if f[f'{g}_status'] in ('P', 'PD'):
            mm = pat.search(r.get(f'{g}_target') or '')
            if mm:
                items.append((int(mm.group(2)), g))
    items.sort()
    win = set()
    for x in new_rows:
        if x['accession'] == acc:
            win = set(x['window_genes'].split(',')) if x['window_genes'] else set()
    return [g for _, g in items if g == 'crtX' or g in win]

def pos_cat(arr, gene):
    idx = [i for i, g in enumerate(arr) if g == gene]
    if not idx:
        return None
    n = len(arr)
    at_end = any(i in (0, n - 1) for i in idx)
    internal = any(i not in (0, n - 1) for i in idx)
    if at_end and internal:
        return '端+内部'
    return '端' if at_end else '内部'

ledger = {}
with open(os.path.join(ROOT, 'screen28', '台帳_再判定.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['set'] == 'main':
            ledger[r['accession']] = r

linked = [r for r in new_rows if r['set'] == 'main' and
          r['new_type'] in ('完全クラスター型', 'ほぼ完全クラスター型')]
per = []  # per-accession array + crtZ category
for r in linked:
    acc = r['accession']
    arr = array_f2(acc) if r['method'] == 'F2' else array_gcf(acc)
    if not arr or 'crtZ' not in arr:
        per.append({'accession': acc, 'array': None, 'crtZ_cat': None})
        continue
    per.append({'accession': acc, 'array': ' '.join(arr), 'crtZ_cat': pos_cat(arr, 'crtZ')})

with open(os.path.join(OUT, 'linked_arrays.tsv'), 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['accession', 'species', 'genus', 'family', 'new_type', 'array', 'crtZ_cat'])
    for p in per:
        led = ledger[p['accession']]
        w.writerow([p['accession'], led['species'], led['genus'], led['family'],
                    led['new_type'], p['array'] or '', p['crtZ_cat'] or ''])

built = [p for p in per if p['crtZ_cat']]
def is_end(cat): return cat in ('端', '端+内部')
n_end = sum(1 for p in built if is_end(p['crtZ_cat']))
print(f'species level: arrays {len(built)}, terminal {n_end} = {100*n_end/len(built):.1f}%')
print('crtZ_cat counts:', Counter(p['crtZ_cat'] for p in built))
internal = [p for p in built if not is_end(p['crtZ_cat'])]
for p in internal:
    print('  internal:', p['accession'], ledger[p['accession']]['species'], '|', p['array'])

# ---- genus level ----
reps = {}
with open(os.path.join(ROOT, 'screen23', 'work', 'representatives.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        reps[r['accession']] = r
print('representatives file rows:', len(reps), 'cols:', list(next(iter(reps.values())).keys()) if reps else None)
built_by_acc = {p['accession']: p for p in built}
rep_linked = [a for a in reps if a in built_by_acc]
rep_end = sum(1 for a in rep_linked if is_end(built_by_acc[a]['crtZ_cat']))
print(f'genus representatives: linked-with-array {len(rep_linked)}, terminal {rep_end}')

by_genus = defaultdict(list)
for p in built:
    by_genus[ledger[p['accession']]['genus']].append(p)
genus_stats = []
for g, ps in sorted(by_genus.items()):
    e = sum(1 for p in ps if is_end(p['crtZ_cat']))
    genus_stats.append((g, len(ps), e))
multi = [(g, n, e) for g, n, e in genus_stats if n >= 2]
all_term = sum(1 for g, n, e in multi if e == n)
print(f'genera with >=2 linked arrays: {len(multi)}, all-terminal genera: {all_term}')
print(f'genera with >=1: {len(genus_stats)}; total terminal across genus means: '
      f'{sum(e/n for g,n,e in genus_stats)/len(genus_stats)*100:.1f}% (unweighted mean of per-genus %)')

# ---- family level ----
by_fam = defaultdict(list)
for p in built:
    by_fam[ledger[p['accession']]['family']].append(p)
for fam, ps in sorted(by_fam.items(), key=lambda kv: -len(kv[1])):
    e = sum(1 for p in ps if is_end(p['crtZ_cat']))
    print(f'family {fam}: {e}/{len(ps)} = {100*e/len(ps):.1f}%')

json.dump({'species': {'arrays': len(built), 'terminal': n_end},
           'rep_linked': len(rep_linked), 'rep_terminal': rep_end,
           'genera_multi': len(multi), 'genera_all_terminal': all_term,
           'genus_stats': genus_stats,
           'family': {fam: [sum(1 for p in ps if is_end(p['crtZ_cat'])), len(ps)]
                      for fam, ps in by_fam.items()}},
          open(os.path.join(OUT, 'terminal_reagg.json'), 'w'), ensure_ascii=False, indent=1)
