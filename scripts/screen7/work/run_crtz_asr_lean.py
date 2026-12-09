#!/usr/bin/env python3
"""screen7 step 4 (lean rerun): crtZ-linkage ASR on the crtX gene tree +
Salinicola placement. Lean settings: NM maxiter 800, 2 starts, SM 300 reps,
no sankoff_lex (transition counts from SM)."""
import os, sys, json
import numpy as np
import pandas as pd
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asr_lib
from asr_lib import BinTree, sankoff, marginals, stochastic_map
from scipy.optimize import minimize

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')

def fit_fast(tree, states, kind):
    if kind == 'ER':
        f = lambda x: -asr_lib.loglik(tree, states, np.exp(x[0]), np.exp(x[0]), 'stationary')
        r = minimize(f, [np.log(0.05)], method='Nelder-Mead',
                     options={'xatol': 1e-5, 'fatol': 1e-6, 'maxiter': 800})
        q = float(np.exp(r.x[0]))
        return {'kind': kind, 'q01': q, 'q10': q, 'loglik': -float(r.fun), 'k': 1}
    prior = 'stationary' if kind == 'ARD' else ([0.0, 1.0] if kind == 'ARD_root1' else [1.0, 0.0])
    best = None
    for start in ([np.log(0.02), np.log(0.2)], [np.log(0.3), np.log(0.05)]):
        r = minimize(lambda x: -asr_lib.loglik(tree, states, np.exp(x[0]), np.exp(x[1]), prior),
                     start, method='Nelder-Mead',
                     options={'xatol': 1e-5, 'fatol': 1e-6, 'maxiter': 800})
        if best is None or r.fun < best.fun:
            best = r
    return {'kind': kind, 'q01': float(np.exp(best.x[0])), 'q10': float(np.exp(best.x[1])),
            'loglik': -float(best.fun), 'k': 2}

z = pd.read_csv(os.path.join(ROOT, 'screen8', 'work', 'crtz_genome_wide.tsv'), sep='\t', dtype=str)
trait = {}
for _, r in z.iterrows():
    if r['crtz_genome_status'] in ('in_window', 'in_window_hmm_only'):
        trait[r['accession']] = 1
    elif r['crtz_genome_status'] == 'elsewhere_in_genome':
        trait[r['accession']] = 0
print('trait accessions:', len(trait), 'linked:', sum(trait.values()), flush=True)

tree_path = os.path.join(ROOT, 'screen6', 'work', 'crtx_main_tree.treefile')
t = dendropy.Tree.get(path=tree_path, schema='newick', preserve_underscores=True)
tips = {nd.taxon.label for nd in t.leaf_node_iter()}
keep = tips & set(trait)
t.retain_taxa_with_labels(keep)
pruned = os.path.join(W, 'crtx_tree_crtz_trait.treefile')
t.write(path=pruned, schema='newick')
bt = BinTree(pruned)
states = {lab: trait[lab] for lab in bt.tip_index}
print('ASR tips:', len(states), 'linked:', sum(states.values()), flush=True)

total, _ = sankoff(bt, states, 1.0, 1.0)
loss_only, _ = sankoff(bt, states, np.inf, 1.0, root_state=1)
gain_only, _ = sankoff(bt, states, 1.0, np.inf, root_state=0)
print('parsimony: total', total, 'losses-only(root linked)', loss_only,
      'captures-only(root unlinked)', gain_only, flush=True)

models = {}
for kind in ('ER', 'ARD', 'ARD_root1', 'ARD_root0'):
    m = fit_fast(bt, states, kind)
    m['AIC'] = 2 * m['k'] - 2 * m['loglik']
    models[kind] = m
    print(kind, {k: round(v, 4) if isinstance(v, float) else v for k, v in m.items()}, flush=True)

marg = marginals(bt, states, models['ARD']['q01'], models['ARD']['q10'])
root_p = float(marg[bt.root][1])
print('root P(linked) ARD:', root_p, flush=True)
ledger = pd.read_csv(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv'), sep='\t', dtype=str)
acc2genus = dict(zip(ledger['accession'], ledger['genus']))
key = {}
for genus in ('Pantoea', 'Pseudomonas', 'Cronobacter', 'Erwinia', 'Enterobacter'):
    labs = [lab for lab in bt.tip_index if acc2genus.get(lab) == genus]
    if len(labs) >= 3:
        nd = bt.mrca(labs)
        key[f'MRCA_{genus}'] = {'P_linked': float(marg[nd][1]),
                                'n_tips_in_clade': len(bt.descendants_tips(nd)),
                                'n_genus_tips': len(labs)}
print(json.dumps(key), flush=True)

rng = np.random.default_rng(7)
gs, ls = [], []
for _ in range(300):
    g, l, _ = stochastic_map(bt, states, models['ARD']['q01'], models['ARD']['q10'], rng)
    gs.append(g); ls.append(l)
print('SM done', flush=True)
out = {'parsimony': {'total': total, 'losses_only_root_linked': loss_only,
                     'captures_only_root_unlinked': gain_only},
       'models': models, 'root_P_linked': root_p, 'key_nodes': key,
       'SM_ARD': {'captures_mean': float(np.mean(gs)), 'captures_ci95': [float(np.percentile(gs, 2.5)), float(np.percentile(gs, 97.5))],
                  'separations_mean': float(np.mean(ls)), 'separations_ci95': [float(np.percentile(ls, 2.5)), float(np.percentile(ls, 97.5))]}}
json.dump(out, open(os.path.join(W, 'crtz_linkage_asr.json'), 'w'), indent=1)
print(json.dumps(out, indent=1), flush=True)

# Salinicola placement
t2 = dendropy.Tree.get(path=tree_path, schema='newick', preserve_underscores=True)
acc2species = dict(zip(ledger['accession'], ledger['species']))
tipset = {nd.taxon.label for nd in t2.leaf_node_iter()}
sal_acc = [a for a, s in acc2species.items() if isinstance(s, str) and s.startswith('Salinicola') and a in tipset]
print('\nSalinicola accessions in main tree:', sal_acc, flush=True)
from collections import Counter
mrca = t2.mrca(taxon_labels=sal_acc)
desc = [nd.taxon.label for nd in mrca.leaf_iter()]
print('MRCA clade size:', len(desc), 'genera:', dict(Counter(acc2genus.get(d, '?') for d in desc)), flush=True)
parent = mrca.parent_node
if parent is not None:
    rest = [nd.taxon.label for nd in parent.leaf_iter() if nd.taxon.label not in set(desc)]
    print('rest of parent clade genera:', dict(Counter(acc2genus.get(d, '?') for d in rest)), flush=True)
json.dump({'salinicola_accessions': sal_acc, 'mrca_clade_size': len(desc),
           'mrca_genera': dict(Counter(acc2genus.get(d, '?') for d in desc))},
          open(os.path.join(W, 'salinicola_placement.json'), 'w'), indent=1)
