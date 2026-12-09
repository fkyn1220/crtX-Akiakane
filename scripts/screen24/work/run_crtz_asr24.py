#!/usr/bin/env python3
"""screen24 step A3: crtZ-linkage parsimony re-check on an expanded trait set.

screen7 used only screen8's genome-wide crtZ status (256 of 399 main-tree
tips). Here the trait is expanded with screen14's final cluster types
(post-screen19 knowledge: crtZ is present somewhere in every verified
genome, so 'not in the crtX window' == 'elsewhere in genome'):
  priority 1: screen8 crtz_genome_status (in_window* -> 1, elsewhere -> 0)
  priority 2: screen14 combined_new_types (has_crtZ / type)
  priority 3: subfamily_assignment cluster_type_screen2 (screen14-updated)
Excluded: types 判定不能/未判定, ambiguous partial types with truncated
windows, and accessions with no source.
"""
import os, sys, json
import pandas as pd
import dendropy
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
from asr_lib import BinTree, sankoff, sankoff_lex
import numpy as np

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen24', 'work')

sub = pd.read_csv(os.path.join(ROOT, 'screen6', 'work', 'subfamily_assignment.tsv'), sep='\t', dtype=str)
main_acc = sub[sub['subfamily'].isin(['SF1', 'SF_unassigned'])]['accession'].tolist()
type_s2 = dict(zip(sub['accession'], sub['cluster_type_screen2']))

z = pd.read_csv(os.path.join(ROOT, 'screen8', 'work', 'crtz_genome_wide.tsv'), sep='\t', dtype=str)
zstat = dict(zip(z['accession'], z['crtz_genome_status']))

new_types = json.load(open(os.path.join(ROOT, 'screen14', 'work', 'combined_new_types.json')))

def type_to_trait(t, has_crtz=None, truncated=False):
    if t is None or (isinstance(t, float) and pd.isna(t)):
        return None
    if '完全クラスター型' in t or 'ほぼ完全クラスター型' in t:
        return 1
    if 'Akiakane型' in t or 'crtX単独型' in t:
        return 0
    if '部分クラスター型' in t:
        if has_crtz is True:
            return 1
        if has_crtz is False and not truncated:
            return 0
        return None
    return None  # 判定不能 / 対象外 / C30文脈型 (superseded; handled via screen8)

trait, source = {}, {}
for a in main_acc:
    st = zstat.get(a)
    if st in ('in_window', 'in_window_hmm_only'):
        trait[a] = 1; source[a] = 'screen8_genome_wide'; continue
    if st == 'elsewhere_in_genome':
        trait[a] = 0; source[a] = 'screen8_genome_wide'; continue
    if a in new_types:
        e = new_types[a]
        v = type_to_trait(e.get('type'), e.get('has_crtZ'), e.get('truncated', False))
        if v is not None:
            trait[a] = v; source[a] = 'screen14_type'; continue
    v = type_to_trait(type_s2.get(a))
    if v is not None:
        trait[a] = v; source[a] = 'screen2_type_via_subfamily'; continue

from collections import Counter
print('trait accessions:', len(trait), 'linked:', sum(trait.values()),
      'non-linked:', len(trait) - sum(trait.values()))
print('by source:', Counter(source.values()))
excluded = [a for a in main_acc if a not in trait]
print('excluded:', len(excluded), excluded)

# agreement check: screen8 trait vs type-based trait where both exist
agree = disagree = 0
dis_list = []
for a in main_acc:
    st = zstat.get(a)
    s8 = 1 if st in ('in_window', 'in_window_hmm_only') else (0 if st == 'elsewhere_in_genome' else None)
    if s8 is None:
        continue
    v = None
    if a in new_types:
        e = new_types[a]
        v = type_to_trait(e.get('type'), e.get('has_crtZ'), e.get('truncated', False))
    if v is None:
        v = type_to_trait(type_s2.get(a))
    if v is None:
        continue
    if v == s8:
        agree += 1
    else:
        disagree += 1
        dis_list.append((a, s8, v))
print(f'screen8 vs type-based agreement on overlap: {agree} agree / {disagree} disagree')
for d in dis_list:
    print('  disagree:', d)

# ---- parsimony on crtX main tree ----
t = dendropy.Tree.get(path=os.path.join(ROOT, 'screen6', 'work', 'crtx_main_tree.treefile'),
                      schema='newick', preserve_underscores=True)
tips = {nd.taxon.label for nd in t.leaf_node_iter()}
keep = tips & set(trait)
print('tips in main tree with trait:', len(keep))
t.retain_taxa_with_labels(keep)
pruned = os.path.join(W, 'crtx_tree_crtz_trait24.treefile')
t.write(path=pruned, schema='newick')
bt = BinTree(pruned)
states = {lab: trait[lab] for lab in bt.tip_index}
total, _ = sankoff(bt, states, 1.0, 1.0)
loss_only, _ = sankoff(bt, states, np.inf, 1.0, root_state=1)
gain_only, _ = sankoff(bt, states, 1.0, np.inf, root_state=0)
steps_min_g, gains_min = sankoff_lex(bt, states, 'min_gains')
steps_max_g, gains_max = sankoff_lex(bt, states, 'max_gains')
out = {'n_tips': len(states), 'n_linked': int(sum(states.values())),
       'n_nonlinked': int(len(states) - sum(states.values())),
       'parsimony': {'total_steps': total,
                     'separations_only_root_linked': loss_only,
                     'captures_only_root_unlinked': gain_only,
                     'gains_range_among_MPR': [gains_min, gains_max],
                     'losses_range_among_MPR': [int(total - gains_max), int(total - gains_min)]},
       'trait_by_source': dict(Counter(source[a] for a in states)),
       'agreement_screen8_vs_type': {'agree': agree, 'disagree': disagree, 'disagreements': [list(x) for x in dis_list]},
       'excluded_accessions': excluded}
print(json.dumps(out, indent=1, ensure_ascii=False))
json.dump(out, open(os.path.join(W, 'crtz_linkage_asr24.json'), 'w'), indent=1, ensure_ascii=False)
pd.DataFrame([{'accession': a, 'trait_linked': trait[a], 'source': source[a]} for a in sorted(trait)]).to_csv(
    os.path.join(W, 'crtz_trait24.tsv'), sep='\t', index=False)
