#!/usr/bin/env python3
"""screen18 statistics: group comparisons of promoter metrics.

Primary comparison: C (standalone crtX own-promoter candidates) vs OP
(operon promoters driving cluster-internal crtX).
Secondary: B vs OP, C vs B. Descriptive: A, POS, NEG.
Continuous metrics: Mann-Whitney U (two-sided) + Cliff's delta.
Binary metrics (ext10, s9_pair detection, dist10 in 5-80): Fisher exact + rates.
BH correction across the primary C-vs-OP continuous-metric family.
Sensitivity: C restricted to Leclercia only / Gammaproteobacteria only /
excluding Sphingomonas, each vs OP.
"""
import csv, json, os
from collections import defaultdict
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact

WORK = os.path.expanduser('~/workspace/crtx-bacteria/screen18/work')
rows = list(csv.DictReader(open(os.path.join(WORK, 'metrics.tsv')), delimiter='\t'))
sets = defaultdict(list)
for r in rows:
    sets[r['set']].append(r)

CONT = ['pss', 'logodds', 'p_mm35', 'p_mm10', 'spacer_dev', 'dist10',
        'at_frac', 'up_at', 'best10_mm', 'best35_mm', 'region_len']
BIN = ['ext10', 's9_pair']


def vals(rs, key):
    out = []
    for r in rs:
        v = r.get(key, '')
        if v not in ('', None):
            out.append(float(v))
    return np.array(out)


def cliffs_delta(x, y):
    n, m = len(x), len(y)
    if n == 0 or m == 0:
        return None
    gt = sum(1 for a in x for b in y if a > b)
    lt = sum(1 for a in x for b in y if a < b)
    return (gt - lt) / (n * m)


def describe(rs, key):
    v = vals(rs, key)
    if len(v) == 0:
        return None
    return {'n': int(len(v)), 'median': float(np.median(v)),
            'q1': float(np.percentile(v, 25)), 'q3': float(np.percentile(v, 75)),
            'mean': float(np.mean(v))}


def compare(rs1, rs2, name1, name2):
    out = {'n1': len(rs1), 'n2': len(rs2), 'continuous': {}, 'binary': {}}
    for key in CONT:
        x, y = vals(rs1, key), vals(rs2, key)
        if len(x) >= 3 and len(y) >= 3:
            u, p = mannwhitneyu(x, y, alternative='two-sided')
            out['continuous'][key] = {
                f'{name1}': describe(rs1, key), f'{name2}': describe(rs2, key),
                'U': float(u), 'p': float(p),
                'cliffs_delta': cliffs_delta(x, y)}
    for key in BIN:
        a = int(sum(float(r[key]) for r in rs1 if r.get(key) not in ('', None)))
        b = int(sum(float(r[key]) for r in rs2 if r.get(key) not in ('', None)))
        n1 = sum(1 for r in rs1 if r.get(key) not in ('', None))
        n2 = sum(1 for r in rs2 if r.get(key) not in ('', None))
        if n1 and n2:
            odds, p = fisher_exact([[a, n1 - a], [b, n2 - b]])
            out['binary'][key] = {f'{name1}': f'{a}/{n1}', f'{name2}': f'{b}/{n2}',
                                  'odds_ratio': float(odds), 'p': float(p)}
    # dist10 within plausible range 5-80 bp
    def inrange(rs):
        v = [(float(r['dist10']), 5 <= float(r['dist10']) <= 80)
             for r in rs if r.get('dist10') not in ('', None)]
        return sum(1 for _, ok in v if ok), len(v)
    a, n1 = inrange(rs1)
    b, n2 = inrange(rs2)
    if n1 and n2:
        odds, p = fisher_exact([[a, n1 - a], [b, n2 - b]])
        out['binary']['dist10_in_5_80'] = {f'{name1}': f'{a}/{n1}',
                                           f'{name2}': f'{b}/{n2}',
                                           'odds_ratio': float(odds), 'p': float(p)}
    return out


def bh(pvals):
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m)
    prev = 1.0
    for i, idx in enumerate(order[::-1]):
        rank = m - i
        prev = min(prev, pvals[idx] * m / rank)
        adj[idx] = prev
    return adj


res = {}
res['C_vs_OP'] = compare(sets['C'], sets['OP'], 'C', 'OP')
res['B_vs_OP'] = compare(sets['B'], sets['OP'], 'B', 'OP')
res['C_vs_B'] = compare(sets['C'], sets['B'], 'C', 'B')

# BH across primary family (C vs OP continuous)
keys = list(res['C_vs_OP']['continuous'].keys())
ps = [res['C_vs_OP']['continuous'][k]['p'] for k in keys]
qs = bh(np.array(ps))
res['C_vs_OP']['BH_q'] = {k: float(q) for k, q in zip(keys, qs)}

# descriptive table for all sets
res['descriptive'] = {}
for s in ('C', 'B', 'OP', 'A', 'POS', 'NEG', 'X'):
    if s in sets:
        res['descriptive'][s] = {k: describe(sets[s], k) for k in CONT}
        for key in BIN:
            n = sum(1 for r in sets[s] if r.get(key) not in ('', None))
            a = int(sum(float(r[key]) for r in sets[s] if r.get(key) not in ('', None)))
            res['descriptive'][s][key + '_rate'] = f'{a}/{n}'

# sensitivity analyses
c_all = sets['C']
sens = {}
sens['C_Leclercia'] = [r for r in c_all if r['genus'] == 'Leclercia']
sens['C_Gammaproteobacteria'] = [r for r in c_all if r['taxon'] == 'Gammaproteobacteria']
sens['C_no_Sphingomonas'] = [r for r in c_all if r['genus'] != 'Sphingomonas']
sens['C_Sphingomonas_only'] = [r for r in c_all if r['genus'] == 'Sphingomonas']
res['sensitivity'] = {}
for name, sub in sens.items():
    if len(sub) >= 5:
        res['sensitivity'][name] = {'n': len(sub),
                                    'vs_OP': compare(sub, sets['OP'], name, 'OP')}
    else:
        res['sensitivity'][name] = {'n': len(sub), 'vs_OP': None}

json.dump(res, open(os.path.join(WORK, 'stats.json'), 'w'), indent=1)


def fmt(d):
    if d is None:
        return 'NA'
    return f"med {d['median']:.2f} (IQR {d['q1']:.2f}-{d['q3']:.2f}, n={d['n']})"


for comp in ('C_vs_OP', 'B_vs_OP', 'C_vs_B'):
    n1, n2 = ('C', 'OP') if comp == 'C_vs_OP' else ('B', 'OP') if comp == 'B_vs_OP' else ('C', 'B')
    print(f'==== {comp} ====')
    for k, v in res[comp]['continuous'].items():
        q = res['C_vs_OP'].get('BH_q', {}).get(k) if comp == 'C_vs_OP' else None
        print(f"  {k:12s} {n1}: {fmt(v[n1])} | {n2}: {fmt(v[n2])} | "
              f"p={v['p']:.3g} delta={v['cliffs_delta']:+.3f}" + (f" q={q:.3g}" if q is not None else ''))
    for k, v in res[comp]['binary'].items():
        print(f"  {k:12s} {n1}: {v[n1]} | {n2}: {v[n2]} | OR={v['odds_ratio']:.2f} p={v['p']:.3g}")
print('==== sensitivity (PSS and logodds only) ====')
for name, s in res['sensitivity'].items():
    if s['vs_OP']:
        for k in ('pss', 'logodds', 'p_mm10', 'p_mm35', 'dist10', 'at_frac'):
            v = s['vs_OP']['continuous'].get(k)
            if v:
                print(f"  {name} (n={s['n']}) {k:10s} med {v[name]['median']:.2f} vs OP {v['OP']['median']:.2f} "
                      f"p={v['p']:.3g} delta={v['cliffs_delta']:+.3f}")
        for k, v in s['vs_OP']['binary'].items():
            print(f"  {name} (n={s['n']}) {k:12s} {v[name]} vs OP {v['OP']} OR={v['odds_ratio']:.2f} p={v['p']:.3g}")
    else:
        print(f"  {name}: n={s['n']} too small")
print('==== descriptive PSS / logodds ====')
for s in ('C', 'B', 'OP', 'A', 'POS', 'NEG'):
    d = res['descriptive'][s]
    print(f"  {s:4s} PSS {fmt(d['pss'])} | logodds {fmt(d['logodds'])} | "
          f"s9_pair {d['s9_pair_rate']} | ext10 {d['ext10_rate']}")
