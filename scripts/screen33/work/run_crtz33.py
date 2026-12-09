#!/usr/bin/env python3
"""screen33 part 5: root-fixed sensitivity for the crtZ linkage trait
(screen29 new trait on the crtX gene tree).
- Parsimony: cost-ratio scan (incorporation cost vs separation cost)
  with the root fixed to linked (1) or non-linked (0).
- ML: attempts with asr_lib fits (screen7 found divergence on the old
  trait), a bounded optimizer, and a cladogram (unit branch lengths)
  variant; root-fixed variants included where they converge."""
import os, sys, json
import numpy as np
import pandas as pd
from scipy.optimize import minimize
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import BinTree, sankoff, fit_model, loglik, marginals

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W29 = os.path.join(ROOT, 'screen29', 'work')
W = os.path.join(ROOT, 'screen33', 'work')

tr = pd.read_csv(os.path.join(W29, 'crtz_trait29.tsv'), sep='\t', dtype=str)
trait = dict(zip(tr['accession'], tr['trait_linked'].astype(int)))

out = {}
for frame, tfile in (('A395', 'crtx_tree_crtz_trait29.treefile'),
                     ('B352', 'crtx_tree_crtz_trait29_frameB.treefile')):
    tree = BinTree(os.path.join(W29, tfile))
    states = {t: trait[t] for t in tree.tip_index if t in trait}
    print(f'\n== crtZ frame {frame}: {len(states)} tips, linked={sum(states.values())}')
    res = {'n_tips': len(states), 'n_linked': int(sum(states.values()))}
    # cost-ratio scan: sankoff(gain_cost=incorporation 0->1, loss_cost=separation 1->0)
    scan = {}
    for r in (0.34, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 3.6, 4.0, 5.0, 6.0):
        c1, _ = sankoff(tree, states, r, 1.0, root_state=1)
        c0, _ = sankoff(tree, states, r, 1.0, root_state=0)
        scan[f'inc/sep={r}'] = {'cost_root_linked': float(c1), 'cost_root_nonlinked': float(c0),
                                'preferred_root': 1 if c1 <= c0 else 0}
        print(f'  inc/sep={r}: root=linked {c1:.1f} vs root=nonlinked {c0:.1f}')
    # reverse direction: separation more costly
    for s in (2.0, 3.0):
        c1, _ = sankoff(tree, states, 1.0, s, root_state=1)
        c0, _ = sankoff(tree, states, 1.0, s, root_state=0)
        scan[f'sep/inc={s}'] = {'cost_root_linked': float(c1), 'cost_root_nonlinked': float(c0),
                                'preferred_root': 1 if c1 <= c0 else 0}
        print(f'  sep/inc={s}: root=linked {c1:.1f} vs root=nonlinked {c0:.1f}')
    res['parsimony_cost_scan'] = scan
    # break-even: smallest inc/sep ratio (0.05 grid) at which root=nonlinked stops losing
    breakeven = None
    for r in np.arange(1.0, 8.05, 0.05):
        c1, _ = sankoff(tree, states, float(r), 1.0, root_state=1)
        c0, _ = sankoff(tree, states, float(r), 1.0, root_state=0)
        if c0 < c1:
            breakeven = float(r)
            break
    res['breakeven_inc_sep_ratio'] = breakeven
    print('  break-even inc/sep ratio:', breakeven)
    out[frame] = res

# ML attempts on frame A (gene-tree branch lengths)
tree = BinTree(os.path.join(W29, 'crtx_tree_crtz_trait29.treefile'))
states = {t: trait[t] for t in tree.tip_index if t in trait}
ml = {}
for kind in ('ER', 'ARD', 'ARD_root1', 'ARD_root0'):
    try:
        m = fit_model(tree, states, kind)
        m['diverged'] = bool(max(m['q01'], m['q10']) > 1e3)
        ml[kind] = m
        print('ML', kind, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in m.items()})
    except Exception as e:
        ml[kind] = {'error': str(e)}
        print('ML', kind, 'FAILED', e)


def fit_bounded(tr, st, prior):
    def negll(x):
        return -loglik(tr, st, np.exp(x[0]), np.exp(x[1]), prior)
    best = None
    for s in ((0.02, 0.2), (0.5, 0.05), (0.1, 0.1), (2.0, 2.0)):
        r = minimize(negll, [np.log(s[0]), np.log(s[1])], method='L-BFGS-B',
                     bounds=[(-9, 9), (-9, 9)])
        if best is None or r.fun < best.fun:
            best = r
    return {'q01': float(np.exp(best.x[0])), 'q10': float(np.exp(best.x[1])), 'loglik': -float(best.fun), 'k': 2}


mlb = {}
for name, prior in (('ARD_stationary', 'stationary'), ('ARD_root1', [0.0, 1.0]), ('ARD_root0', [1.0, 0.0])):
    m = fit_bounded(tree, states, prior)
    m['hit_bound'] = bool(max(m['q01'], m['q10']) > np.exp(8.9))
    mlb[name] = m
    print('ML bounded', name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in m.items()})

# cladogram variant (unit branch lengths) — removes the gene-tree
# branch-length scale that made Mk rates explode in screen7
import copy
tree_cl = copy.deepcopy(tree)
for nd in tree_cl.nodes:
    if nd is not tree_cl.nodes[tree_cl.root]:
        nd['length'] = 1.0
mlc = {}
for name, prior in (('ARD_stationary', 'stationary'), ('ARD_root1', [0.0, 1.0]), ('ARD_root0', [1.0, 0.0])):
    m = fit_bounded(tree_cl, states, prior)
    mlc[name] = m
    print('ML cladogram', name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in m.items()})
m = mlc['ARD_stationary']
marg = marginals(tree_cl, states, m['q01'], m['q10'])
mlc['root_P_linked_cladogram_ARD'] = float(marg[tree_cl.root][1])
print('cladogram ARD root P(linked):', mlc['root_P_linked_cladogram_ARD'])

out['ML_gene_tree'] = ml
out['ML_gene_tree_bounded'] = mlb
out['ML_cladogram'] = mlc
with open(os.path.join(W, 'crtz33.json'), 'w') as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)
print('\nCRTZ DONE')
