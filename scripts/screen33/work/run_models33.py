#!/usr/bin/env python3
"""screen33 part 1: root-fixed model comparison + root-prior sensitivity
of marginals, on screen7 primary (191) and screen24 extended (250) frames.
Same machinery (screen7 asr_lib) and frames as before; only the root
treatment varies."""
import os, sys, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import BinTree, fit_model, marginals
from asr33_ext import fit_ard_prior, fit_er_prior

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W24 = os.path.join(ROOT, 'screen24', 'work')
W = os.path.join(ROOT, 'screen33', 'work')

import gzip, re
sp_tax = {}
with gzip.open(os.path.join(W7, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        ms = re.search(r's__([^;]+)$', parts[1])
        if not ms:
            continue
        sp = ms.group(1)
        if sp not in sp_tax:
            mf = re.search(r'f__([^;]+)', parts[1])
            sp_tax[sp] = mf.group(1) if mf else ''

FRAMES = {
    'primary': (os.path.join(W7, 'host_tree_gtdb_sp_primary.treefile'),
                os.path.join(W7, 'species_frame_primary.tsv')),
    'extended': (os.path.join(W24, 'host_tree_gtdb_sp_extended.treefile'),
                 os.path.join(W24, 'species_frame_extended.tsv')),
}

PRIORS = {
    'stationary': 'stationary',
    'flat': [0.5, 0.5],
    'w_present_0.75': [0.25, 0.75],
    'w_absent_0.75': [0.75, 0.25],
    'fixed_present': [0.0, 1.0],
    'fixed_absent': [1.0, 0.0],
}


def load_frame(tree_path, frame_path):
    tree = BinTree(tree_path)
    fr = pd.read_csv(frame_path, sep='\t', dtype=str)
    states = {}
    for _, r in fr.iterrows():
        if r['tip'] in tree.tip_index:
            states[r['tip']] = int(r['state'])
    assert len(states) == len(tree.tip_index)
    return tree, fr, states


def key_nodes(tree, fr):
    fr = fr.copy()
    fr['family'] = fr['gtdb_species'].map(lambda s: sp_tax.get(s, ''))
    keys = {}
    for fam, grp in fr.groupby('family'):
        if len(grp) >= 4:
            keys[f'MRCA_family_{fam}'] = tree.mrca(grp['tip'].tolist())
    pos = fr[fr['state'].astype(int) == 1]['tip'].tolist()
    keys['MRCA_all_positive'] = tree.mrca(pos)
    sal = fr[fr['gtdb_species'].str.contains('Salinicola', na=False)]
    if len(sal):
        keys['MRCA_Salinicola'] = tree.mrca(sal['tip'].tolist())
    return keys


def run_frame(name):
    tree_path, frame_path = FRAMES[name]
    tree, fr, states = load_frame(tree_path, frame_path)
    print(f'\n===== {name}: {len(states)} tips, {sum(states.values())} pos =====')
    models = {}

    def add(kind, m, root_treatment):
        m = dict(m)
        m['AIC'] = 2 * m['k'] - 2 * m['loglik']
        m['root_treatment'] = root_treatment
        models[kind] = m
        print(f"{kind:12s} root={root_treatment:11s} q01={m['q01']:.4f} q10={m['q10']:.4f} "
              f"lnL={m['loglik']:.3f} AIC={m['AIC']:.2f}")

    add('ER', fit_model(tree, states, 'ER'), 'stationary')
    add('ER_flat', fit_er_prior(tree, states, [0.5, 0.5]), 'flat')
    add('ER_root1', fit_er_prior(tree, states, [0.0, 1.0]), 'fixed_1')
    add('ER_root0', fit_er_prior(tree, states, [1.0, 0.0]), 'fixed_0')
    add('ARD', fit_model(tree, states, 'ARD'), 'stationary')
    add('ARD_flat', fit_ard_prior(tree, states, [0.5, 0.5]), 'flat')
    add('ARD_root1', fit_model(tree, states, 'ARD_root1'), 'fixed_1')
    add('ARD_root0', fit_model(tree, states, 'ARD_root0'), 'fixed_0')
    add('H0', fit_model(tree, states, 'H0'), 'fixed_1_q01=0')
    add('GAINONLY', fit_model(tree, states, 'GAINONLY'), 'fixed_0_q10=0')

    comp = {}
    comp['within_root1_H0_vs_ARDroot1'] = {
        'dAIC_H0_minus_ARDroot1': models['H0']['AIC'] - models['ARD_root1']['AIC'],
        'LRT_2dlnL': 2 * (models['ARD_root1']['loglik'] - models['H0']['loglik'])}
    comp['within_root0_GAINONLY_vs_ARDroot0'] = {
        'dAIC_GAINONLY_minus_ARDroot0': models['GAINONLY']['AIC'] - models['ARD_root0']['AIC'],
        'LRT_2dlnL': 2 * (models['ARD_root0']['loglik'] - models['GAINONLY']['loglik'])}
    comp['H0_vs_ARD_stationary'] = {
        'dAIC_H0_minus_ARD': models['H0']['AIC'] - models['ARD']['AIC'],
        'LRT_2dlnL': 2 * (models['ARD']['loglik'] - models['H0']['loglik'])}
    best = min(models.values(), key=lambda m: m['AIC'])
    comp['best_AIC_model'] = min(models, key=lambda k: models[k]['AIC'])
    comp['best_AIC'] = best['AIC']
    print('comparisons:', json.dumps(comp, indent=1))

    # marginals under ARD rates, varying root prior
    ard = models['ARD']
    keys = key_nodes(tree, fr)
    marg_out = {}
    for pname, prior in PRIORS.items():
        marg = marginals(tree, states, ard['q01'], ard['q10'],
                         root_prior=prior if pname != 'stationary' else 'stationary')
        row = {'root': float(marg[tree.root][1])}
        for kname, node in keys.items():
            row[kname] = float(marg[node][1])
        marg_out[pname] = row
        print('marginals', pname, {k: round(v, 3) for k, v in row.items()})
    return {'frame': name, 'n_tips': len(states), 'n_pos': int(sum(states.values())),
            'models': models, 'comparisons': comp, 'marginals_ARD_by_prior': marg_out}


out = {}
for name in ('primary', 'extended'):
    out[name] = run_frame(name)
with open(os.path.join(W, 'asr33_models.json'), 'w') as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)
print('\nDONE')
