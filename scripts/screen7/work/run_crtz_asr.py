#!/usr/bin/env python3
"""screen7 step 4: (a) crtZ-linkage ASR on the crtX gene tree (hypothesis d);
(b) Salinicola placement in the crtX main tree vs host tree."""
import os, sys, json
import numpy as np
import pandas as pd
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import BinTree, sankoff, sankoff_lex, fit_model, marginals, stochastic_map

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')

z = pd.read_csv(os.path.join(ROOT, 'screen8', 'work', 'crtz_genome_wide.tsv'), sep='\t', dtype=str)
trait = {}
for _, r in z.iterrows():
    if r['crtz_genome_status'] in ('in_window', 'in_window_hmm_only'):
        trait[r['accession']] = 1
    elif r['crtz_genome_status'] == 'elsewhere_in_genome':
        trait[r['accession']] = 0
print('trait accessions:', len(trait), 'linked:', sum(trait.values()), 'unlinked:', len(trait) - sum(trait.values()))

tree_path = os.path.join(ROOT, 'screen6', 'work', 'crtx_main_tree.treefile')
t = dendropy.Tree.get(path=tree_path, schema='newick', preserve_underscores=True)
tips = {nd.taxon.label for nd in t.leaf_node_iter()}
keep = tips & set(trait)
print('main tree tips:', len(tips), 'with trait:', len(keep))
t.retain_taxa_with_labels(keep)
pruned = os.path.join(W, 'crtx_tree_crtz_trait.treefile')
t.write(path=pruned, schema='newick')

bt = BinTree(pruned)
states = {lab: trait[lab] for lab in bt.tip_index}
print('ASR tips:', len(states), 'linked:', sum(states.values()))
total, _ = sankoff(bt, states, 1.0, 1.0)
smin, gmin = sankoff_lex(bt, states, 'min_gains')
smax, gmax = sankoff_lex(bt, states, 'max_gains')
# here "gain" in sankoff_lex means 0->1 transition = unlinked->linked (capture of crtZ into cluster)
loss_only, _ = sankoff(bt, states, np.inf, 1.0, root_state=1)   # root linked, only separations
gain_only, _ = sankoff(bt, states, 1.0, np.inf, root_state=0)   # root unlinked, only captures
print('parsimony total steps:', total, '; captures among MPR:', gmin, '-', gmax,
      '; root-linked losses-only:', loss_only, '; root-unlinked captures-only:', gain_only)
models = {}
for kind in ('ER', 'ARD'):
    m = fit_model(bt, states, kind)
    m['AIC'] = 2 * m['k'] - 2 * m['loglik']
    models[kind] = m
    print(kind, m)
# H0-like variants for this trait: root fixed linked (ARD rates), root fixed unlinked
for kind in ('ARD_root1', 'ARD_root0'):
    m = fit_model(bt, states, kind)
    m['AIC'] = 2 * m['k'] - 2 * m['loglik']
    models[kind] = m
    print(kind, m)
marg = marginals(bt, states, models['ARD']['q01'], models['ARD']['q10'])
print('root P(linked) under ARD:', float(marg[bt.root][1]))
ledger = pd.read_csv(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv'), sep='\t', dtype=str)
acc2genus = dict(zip(ledger['accession'], ledger['genus']))
key = {}
for genus in ('Pantoea', 'Pseudomonas', 'Cronobacter', 'Erwinia', 'Enterobacter'):
    labs = [lab for lab in bt.tip_index if acc2genus.get(lab) == genus]
    if len(labs) >= 3:
        nd = bt.mrca(labs)
        key[f'MRCA_{genus}'] = {'P_linked': float(marg[nd][1]), 'n_tips_in_clade': len(bt.descendants_tips(nd)),
                                'n_genus_tips': len(labs)}
print(json.dumps(key, indent=1))
rng = np.random.default_rng(7)
gs, ls = [], []
for _ in range(500):
    g, l, _ = stochastic_map(bt, states, models['ARD']['q01'], models['ARD']['q10'], rng)
    gs.append(g); ls.append(l)
print('SM under ARD: captures (0->1) mean %.1f CI [%.0f, %.0f]; separations (1->0) mean %.1f CI [%.0f, %.0f]' % (
    np.mean(gs), np.percentile(gs, 2.5), np.percentile(gs, 97.5),
    np.mean(ls), np.percentile(ls, 2.5), np.percentile(ls, 97.5)))
json.dump({'parsimony': {'total': total, 'captures_range': [gmin, gmax], 'losses_only_root_linked': loss_only,
                         'captures_only_root_unlinked': gain_only},
           'models': models, 'root_P_linked': float(marg[bt.root][1]), 'key_nodes': key,
           'SM_ARD': {'captures_mean': float(np.mean(gs)), 'separations_mean': float(np.mean(ls))}},
          open(os.path.join(W, 'crtz_linkage_asr.json'), 'w'), indent=1)

# ---- Salinicola placement in crtX main tree ----
t2 = dendropy.Tree.get(path=tree_path, schema='newick', preserve_underscores=True)
acc2species = dict(zip(ledger['accession'], ledger['species']))
sal_acc = [a for a, s in acc2species.items() if isinstance(s, str) and s.startswith('Salinicola')]
sal_acc = [a for a in sal_acc if a in {nd.taxon.label for nd in t2.leaf_node_iter()}]
print('\nSalinicola accessions in main tree:', sal_acc)
mrca = t2.mrca(taxon_labels=sal_acc) if hasattr(t2, 'mrca') else None
if mrca is None:
    # dendropy older API
    mrca = t2.find_node_with_taxon_label(sal_acc[0])
    for a in sal_acc[1:]:
        mrca = t2.mrca(taxon_labels=[sal_acc[0], a]) if False else mrca
desc = [nd.taxon.label for nd in mrca.leaf_iter()]
from collections import Counter
genera = Counter(acc2genus.get(d, '?') for d in desc)
print('MRCA clade size:', len(desc), 'genera inside:', dict(genera))
parent = mrca.parent_node
if parent is not None:
    sib = [nd.taxon.label for nd in parent.leaf_iter() if nd.taxon.label not in set(desc)]
    print('sister+rest of parent clade genera:', dict(Counter(acc2genus.get(d, '?') for d in sib)))
