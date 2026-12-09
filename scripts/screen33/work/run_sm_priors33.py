#!/usr/bin/env python3
"""screen33 part 3b: stochastic mapping under ARD with different root
priors (stationary results already exist from screen7/screen24; here:
flat, fixed-present, fixed-absent). 500 maps each, seed 20261208."""
import os, sys, json, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import BinTree, fit_model, stochastic_map

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W24 = os.path.join(ROOT, 'screen24', 'work')
W = os.path.join(ROOT, 'screen33', 'work')

NMAPS = 500
out = {}
for frame in ('primary', 'extended'):
    if frame == 'primary':
        tree = BinTree(os.path.join(W7, 'host_tree_gtdb_sp_primary.treefile'))
        fr = pd.read_csv(os.path.join(W7, 'species_frame_primary.tsv'), sep='\t', dtype=str)
    else:
        tree = BinTree(os.path.join(W24, 'host_tree_gtdb_sp_extended.treefile'))
        fr = pd.read_csv(os.path.join(W24, 'species_frame_extended.tsv'), sep='\t', dtype=str)
    states = {r['tip']: int(r['state']) for _, r in fr.iterrows() if r['tip'] in tree.tip_index}
    ard = fit_model(tree, states, 'ARD')
    res = {'ARD_rates': {'q01': ard['q01'], 'q10': ard['q10']}}
    for pname, prior in (('flat', [0.5, 0.5]), ('fixed_present', [0.0, 1.0]), ('fixed_absent', [1.0, 0.0])):
        rng = np.random.default_rng(20261208)
        gs, ls = [], []
        t0 = time.time()
        for _ in range(NMAPS):
            g, l, _ = stochastic_map(tree, states, ard['q01'], ard['q10'], rng, root_prior=prior)
            gs.append(g)
            ls.append(l)
        res[pname] = {'gains_mean': float(np.mean(gs)), 'gains_ci95': [float(np.percentile(gs, 2.5)), float(np.percentile(gs, 97.5))],
                      'losses_mean': float(np.mean(ls)), 'losses_ci95': [float(np.percentile(ls, 2.5)), float(np.percentile(ls, 97.5))],
                      'n_maps': NMAPS}
        print(frame, pname, res[pname], f'{time.time() - t0:.0f}s', flush=True)
    out[frame] = res
with open(os.path.join(W, 'asr33_sm_priors.json'), 'w') as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)
print('SM DONE', flush=True)
