#!/usr/bin/env python3
"""screen33 part 4: host-tree uncertainty sensitivity (primary frame).
The GTDB bac120 species tree carries bootstrap supports as internal
node labels. We (a) tabulate supports overall and at key clades,
(b) contract internal edges with support < 80 / < 95 into polytomies
and rerun parsimony + ML model comparison + marginals on the
contracted tree (zero-length-equivalent: for ML a polytomy is exact),
and (c) draw 200 random binary resolutions of each contracted tree
(resolution edges have length 0) and look at the distribution of
parsimony outcomes, which is the part that genuinely varies across
resolutions. The extended-frame treefile carries no support labels,
so this treatment is primary-frame only (recorded as a limitation)."""
import os, sys, json, copy
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import fit_model, marginals, sankoff, sankoff_lex
from asr33_ext import BinTreePoly, tree_to_dict, contract_low_support, count_polytomies, resolve_random, dict_to_newick

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W = os.path.join(ROOT, 'screen33', 'work')

fr = pd.read_csv(os.path.join(W7, 'species_frame_primary.tsv'), sep='\t', dtype=str)
states_all = dict(zip(fr['tip'], fr['state'].astype(int)))
dtree = tree_to_dict(os.path.join(W7, 'host_tree_gtdb_sp_primary.treefile'))


def tipset(node):
    if node['tip'] is not None:
        return {node['tip']}
    s = set()
    for c in node['children']:
        s |= tipset(c)
    return s


def support_stats(node, acc):
    if node['children'] and node['support'] is not None:
        acc.append(node['support'])
    for c in node['children']:
        support_stats(c, acc)
    return acc


sup = np.array(support_stats(dtree, []))
out = {'support_distribution_primary': {
    'n_internal': int(len(sup)), 'lt50': int((sup < 50).sum()), 'lt70': int((sup < 70).sum()),
    'lt80': int((sup < 80).sum()), 'lt95': int((sup < 95).sum()), 'eq100': int((sup == 100).sum())}}
print('support stats:', out['support_distribution_primary'])

# support at key clades: find minimal node containing the family's tips
import gzip, re
sp_tax = {}
with gzip.open(os.path.join(W7, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        ms = re.search(r's__([^;]+)$', parts[1])
        if ms and ms.group(1) not in sp_tax:
            mf = re.search(r'f__([^;]+)', parts[1])
            sp_tax[ms.group(1)] = mf.group(1) if mf else ''
fr['family'] = fr['gtdb_species'].map(lambda s: sp_tax.get(s, ''))


def find_mrca_node(node, targets):
    ts = tipset(node)
    if not targets <= ts:
        return None
    for c in node['children']:
        r = find_mrca_node(c, targets)
        if r is not None:
            return r
    return node


key_support = {}
for fam, grp in fr.groupby('family'):
    if len(grp) >= 4:
        nd = find_mrca_node(dtree, set(grp['tip']))
        key_support[f'MRCA_family_{fam}'] = {'support': nd['support'], 'n_tips': int(len(grp))}
pos_tips = set(fr[fr['state'].astype(int) == 1]['tip'])
nd = find_mrca_node(dtree, pos_tips)
key_support['MRCA_all_positive'] = {'support': nd['support'], 'n_tips': int(len(pos_tips))}
out['key_clade_supports'] = key_support
print('key clade supports:', key_support)


def analyse_tree(tree, label):
    states = {t: states_all[t] for t in tree.tip_index}
    res = {}
    total, _ = sankoff(tree, states, 1.0, 1.0)
    lo, _ = sankoff(tree, states, np.inf, 1.0, root_state=1)
    go, _ = sankoff(tree, states, 1.0, np.inf, root_state=0)
    res['parsimony'] = {'total_steps': float(total), 'losses_only_root1': float(lo), 'gains_only_root0': float(go)}
    models = {}
    for kind in ('ER', 'ARD', 'H0', 'GAINONLY', 'ARD_root1', 'ARD_root0'):
        m = fit_model(tree, states, kind)
        m['AIC'] = 2 * m['k'] - 2 * m['loglik']
        models[kind] = m
    res['models'] = models
    bestaic = min(m['AIC'] for m in models.values())
    res['dAIC_H0_vs_best'] = models['H0']['AIC'] - bestaic
    res['dAIC_GAINONLY_vs_best'] = models['GAINONLY']['AIC'] - bestaic
    ard = models['ARD']
    marg = marginals(tree, states, ard['q01'], ard['q10'])
    res['root_P_ARD'] = float(marg[tree.root][1])
    fam_p = {}
    for fam, grp in fr.groupby('family'):
        if len(grp) >= 4:
            node = tree.mrca(grp['tip'].tolist())
            fam_p[fam] = float(marg[node][1])
    res['family_P_ARD'] = fam_p
    print(label, json.dumps({'parsimony': res['parsimony'], 'dAIC_H0': round(res['dAIC_H0_vs_best'], 2),
                             'dAIC_GAINONLY': round(res['dAIC_GAINONLY_vs_best'], 2),
                             'root_P': round(res['root_P_ARD'], 3),
                             'famP': {k: round(v, 3) for k, v in fam_p.items()}}, ensure_ascii=False))
    return res


for thr in (80, 95):
    contracted = contract_low_support(copy.deepcopy(dtree), thr)
    n_poly = count_polytomies(contracted)
    nwk = dict_to_newick(contracted, is_root=True)
    with open(os.path.join(W, f'host_primary_contracted{thr}.nwk'), 'w') as fh:
        fh.write(nwk)
    ptree = BinTreePoly(newick_str=nwk)
    out[f'contracted_{thr}'] = {'n_polytomies': n_poly, **analyse_tree(ptree, f'contracted<{thr}')}
    # random resolutions: parsimony distribution
    rng = np.random.default_rng(20261208)
    totals, los, gos, gains_rng = [], [], [], []
    for i in range(200):
        rt = resolve_random(copy.deepcopy(contracted), rng)
        rnwk = dict_to_newick(rt, is_root=True)
        rtree = BinTreePoly(newick_str=rnwk)
        states = {t: states_all[t] for t in rtree.tip_index}
        tot, _ = sankoff(rtree, states, 1.0, 1.0)
        _, gmin = sankoff_lex(rtree, states, 'min_gains')
        _, gmax = sankoff_lex(rtree, states, 'max_gains')
        lo, _ = sankoff(rtree, states, np.inf, 1.0, root_state=1)
        go, _ = sankoff(rtree, states, 1.0, np.inf, root_state=0)
        totals.append(float(tot))
        los.append(float(lo))
        gos.append(float(go))
        gains_rng.append((gmin, gmax))
    out[f'resolutions_{thr}'] = {
        'n': 200,
        'total_steps_min_med_max': [min(totals), float(np.median(totals)), max(totals)],
        'losses_only_root1_min_med_max': [min(los), float(np.median(los)), max(los)],
        'gains_only_root0_min_med_max': [min(gos), float(np.median(gos)), max(gos)],
        'gains_range_overall': [int(min(g[0] for g in gains_rng)), int(max(g[1] for g in gains_rng))]}
    print(f'resolutions<{thr}:', out[f'resolutions_{thr}'])

with open(os.path.join(W, 'treeunc33.json'), 'w') as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)
print('TREEUNC DONE')
