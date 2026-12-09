#!/usr/bin/env python3
"""screen35 step 5: crtZ-linkage parsimony ASR re-run with the
coordinate-based (screen35) trait. Same frame and machinery as
screen7/24/29 (crtX main tree pruned to trait-bearing tips; asr_lib
Sankoff):
  trait = 1 (linked)     coordinate-based: crtZ within 10 kb of the
                         crtX chain on the RefSeq genome (same contig)
  trait = 0 (non-linked) crtZ locus known and NOT linked (types:
                         crtX単独型 / 部分クラスター型; 分離型 = 0 species)
  excluded               検証不能 7 (no assembly) + 判定不能 1 (707D4)
                         + Akiakane query strain (special category)

Frames: A = all main-set tips with the screen35 trait (390);
        B = the 352 screen24b tips with the new trait (isolates the
            trait change from the frame change).
Per the screen33 lesson, results are reported as parsimony event
counts/frequencies; the root label itself is weakly identified under
mixed transitions and is not asserted.
"""
import os, sys, json
import numpy as np
import pandas as pd
import dendropy
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
from asr_lib import BinTree, sankoff, sankoff_lex
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')

tt = pd.read_csv(os.path.join(W, 'crtz_trait35.tsv'), sep='\t', dtype=str)
trait = {r['accession']: int(r['trait_linked']) for _, r in tt.iterrows()}
new_type = {r['accession']: r['screen35_type'] for _, r in tt.iterrows()}
species = {r['accession']: r['species'] for _, r in tt.iterrows()}
print('screen35 trait: n =', len(trait), ' linked =', sum(trait.values()),
      ' non-linked =', len(trait) - sum(trait.values()))
print('non-linked by type:', Counter(new_type[a] for a in trait if trait[a] == 0))
print('linked by type:', Counter(new_type[a] for a in trait if trait[a] == 1))

def pruned_tree(tip_labels, out_name):
    t = dendropy.Tree.get(path=os.path.join(ROOT, 'screen6', 'work', 'crtx_main_tree.treefile'),
                          schema='newick', preserve_underscores=True)
    tips = {nd.taxon.label for nd in t.leaf_node_iter()}
    keep = tips & set(tip_labels)
    t.retain_taxa_with_labels(keep)
    p = os.path.join(W, out_name)
    t.write(path=p, schema='newick')
    return p, len(keep)

def run_frame(tip_labels, tag, out_name):
    path, n = pruned_tree(tip_labels, out_name)
    bt = BinTree(path)
    states = {lab: trait[lab] for lab in bt.tip_index}
    total, _ = sankoff(bt, states, 1.0, 1.0)
    loss_only, _ = sankoff(bt, states, np.inf, 1.0, root_state=1)
    gain_only, _ = sankoff(bt, states, 1.0, np.inf, root_state=0)
    _, gmin = sankoff_lex(bt, states, 'min_gains')
    _, gmax = sankoff_lex(bt, states, 'max_gains')
    res = {'frame': tag, 'n_tips': len(states),
           'n_linked': int(sum(states.values())),
           'n_nonlinked': int(len(states) - sum(states.values())),
           'parsimony': {'total_steps': total,
                         'separations_only_root_linked': loss_only,
                         'captures_only_root_unlinked': gain_only,
                         'asymmetry_ratio_captures_per_separation': round(gain_only / loss_only, 3),
                         'gains_range_among_MPR': [gmin, gmax],
                         'losses_range_among_MPR': [int(total - gmax), int(total - gmin)]}}
    print(json.dumps(res, indent=1, ensure_ascii=False))
    return bt, states, res

btA, statesA, resA = run_frame(trait.keys(), 'A_all_screen35_tips', 'crtx_tree_crtz_trait35.treefile')

t24b = pd.read_csv(os.path.join(ROOT, 'screen24', 'work', 'crtz_trait24b.tsv'), sep='\t', dtype=str)
tips24b = [a for a in t24b['accession'] if a in trait]
print('frame B tips:', len(tips24b), 'of', len(t24b),
      '; without new trait:', [a for a in t24b['accession'] if a not in trait])
btB, statesB, resB = run_frame(tips24b, 'B_screen24b_tips_new_trait', 'crtx_tree_crtz_trait35_frameB.treefile')

def maximal_zero_clades(bt, states):
    all_zero = {}
    for i in bt.postorder:
        nd = bt.nodes[i]
        if nd['tip'] is not None:
            all_zero[i] = (states[nd['tip']] == 0)
        else:
            all_zero[i] = all(all_zero[c] for c in nd['children'])
    clades = []
    for i in bt.postorder:
        if not all_zero[i]:
            continue
        p = bt.nodes[i]['parent']
        if p == -1 or not all_zero[p]:
            clades.append(bt.descendants_tips(i))
    return clades

clades = maximal_zero_clades(btA, statesA)
print('maximal all-0 clades (frame A):', len(clades))
clade_info = []
for ci, tips in enumerate(clades):
    types = Counter(new_type[a] for a in tips)
    genera = Counter(species[a].split()[0] for a in tips)
    clade_info.append({'clade': ci + 1, 'n_tips': len(tips), 'types': dict(types),
                       'genera': dict(genera),
                       'members': [{'accession': a, 'species': species[a], 'type': new_type[a]} for a in tips]})
    print(f"  clade {ci+1}: {len(tips)} tips types={dict(types)} genera={dict(genera)}")

out = {'trait_source': 'screen35 coordinate-based classification (new_types35.json / crtz_trait35.tsv)',
       'excluded': {'検証不能_no_assembly': 7, '判定不能_fragmented': 1, 'Akiakane_query_strain': 1},
       'frameA': resA, 'frameB': resB,
       'nonlinked_clades_frameA': {'n_maximal_zero_clades': len(clades), 'clades': clade_info},
       'strict_separation': {'definition': 'core cluster (core_in>=3) present at crtX locus but crtZ not linked',
                             'n_species': 0, 'n_events': 0}}
json.dump(out, open(os.path.join(W, 'crtz_linkage_asr35.json'), 'w'), indent=1, ensure_ascii=False)
print('saved crtz_linkage_asr35.json')
