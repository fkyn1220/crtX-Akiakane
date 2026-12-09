#!/usr/bin/env python3
"""screen24 step A3 (v2): crtZ-linkage parsimony with an HMM-evidence-only trait.

v1 used cluster types (product-name based) to fill the 143 accessions that
screen8 could not test, but the fill disagreed with screen8 on 74/246
overlapping accessions -- ALL in one direction (screen8 HMM = linked,
type = Akiakane/separated). Locus inspection (Chthonobacter: crtZ CDS
WP_181706668.1, 'sterol desaturase family protein', 262 bits, sitting
between crtE and crtB inside the cluster) showed the TYPE is wrong:
product-name identification misses crtZ annotated as sterol desaturase
(the screen15 failure mode). Independent check: of screen21's 148
protein_id-located 'Akiakane-type' loci, 147 have their HMM crtZ protein
inside the F2 +-15 kb window CDS set (neighbors.tsv).

v2 trait sources (priority order, HMM/locus evidence only):
  1. screen8 genome-wide HMM status (256 acc)
  2. screen21 distance: crtX located by protein_id, |dist| <= 15 kb -> 1
  3. screen16 verified solitary-type species (crtZ in separate pathway
     block, HMM + locus inspection) -> 0, matched by species name
  4. cluster type 完全/ほぼ完全 -> 1 (positive annotation ID of crtZ in
     window; the sterol-desaturase blind spot causes false negatives,
     not false positives)
  Akiakane/単独/部分 types are NOT used as evidence of separation.
"""
import os, sys, json
import pandas as pd, numpy as np
import dendropy
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
from asr_lib import BinTree, sankoff, sankoff_lex
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen24', 'work')

sub = pd.read_csv(os.path.join(ROOT, 'screen6', 'work', 'subfamily_assignment.tsv'), sep='\t', dtype=str)
main = sub[sub['subfamily'].isin(['SF1', 'SF_unassigned'])]
main_acc = main['accession'].tolist()
species_of = dict(zip(main['accession'], main['species']))
type_s2 = dict(zip(sub['accession'], sub['cluster_type_screen2']))
new_types = json.load(open(os.path.join(ROOT, 'screen14', 'work', 'combined_new_types.json')))
final_type = {}
for a in main_acc:
    if a in new_types:
        final_type[a] = new_types[a].get('type')
    else:
        final_type[a] = type_s2.get(a)

trait, source = {}, {}

z = pd.read_csv(os.path.join(ROOT, 'screen8', 'work', 'crtz_genome_wide.tsv'), sep='\t', dtype=str)
for _, r in z.iterrows():
    a = r['accession']
    if a not in set(main_acc):
        continue
    if r['crtz_genome_status'] in ('in_window', 'in_window_hmm_only'):
        trait[a] = 1; source[a] = 'screen8_genome_wide'
    elif r['crtz_genome_status'] == 'elsewhere_in_genome':
        trait[a] = 0; source[a] = 'screen8_genome_wide'

loci = pd.read_csv(os.path.join(ROOT, 'screen21', 'work', 'crtz_loci.tsv'), sep='\t', dtype=str)
loci['dist'] = pd.to_numeric(loci['dist_to_crtx_bp'], errors='coerce')
n21 = 0
for _, r in loci.iterrows():
    a = r['accession']
    if a in trait or a not in set(main_acc):
        continue
    if r['crtx_found'] == 'protein_id' and pd.notna(r['dist']):
        trait[a] = 1 if abs(r['dist']) <= 15000 else 0
        source[a] = 'screen21_distance'; n21 += 1

gm = pd.read_csv(os.path.join(ROOT, 'screen16', 'work', 'gene_matrix.tsv'), sep='\t', dtype=str)
solitary_species = set(gm[gm['type'] == '単独']['species'])
n16 = 0
for a in main_acc:
    if a not in trait and species_of.get(a) in solitary_species:
        trait[a] = 0; source[a] = 'screen16_verified_solitary'; n16 += 1

def is_linked_type(t):
    return t is not None and not (isinstance(t, float) and pd.isna(t)) and ('完全クラスター型' in t or 'ほぼ完全クラスター型' in t)
n4 = 0
for a in main_acc:
    if a not in trait and is_linked_type(final_type.get(a)):
        trait[a] = 1; source[a] = 'type_complete_positiveID'; n4 += 1

excluded = [a for a in main_acc if a not in trait]
print('trait accessions:', len(trait), 'linked:', sum(trait.values()), 'non-linked:', len(trait) - sum(trait.values()))
print('by source:', Counter(source.values()))
print('excluded:', len(excluded))

# cross-tab: final cluster type x HMM trait
ct = Counter()
for a in trait:
    t = final_type.get(a) or '不明'
    key = ('Akiakane型' if 'Akiakane' in t else '完全型' if t.startswith('完全') else 'ほぼ完全型' if 'ほぼ完全' in t
           else '単独型' if '単独' in t else '部分型' if '部分' in t else t)
    ct[(key, trait[a])] += 1
print('\ntype x trait:')
for k in sorted(ct):
    print(' ', k, ct[k])
ak = [a for a in trait if final_type.get(a) and 'Akiakane' in str(final_type[a])]
print('\ntyped-Akiakane with HMM trait:', len(ak), 'of which linked:', sum(trait[a] for a in ak))
ak_ex = [a for a in excluded if final_type.get(a) and 'Akiakane' in str(final_type[a])]
print('typed-Akiakane excluded (no HMM evidence):', len(ak_ex))

t = dendropy.Tree.get(path=os.path.join(ROOT, 'screen6', 'work', 'crtx_main_tree.treefile'),
                      schema='newick', preserve_underscores=True)
tips = {nd.taxon.label for nd in t.leaf_node_iter()}
keep = tips & set(trait)
t.retain_taxa_with_labels(keep)
pruned = os.path.join(W, 'crtx_tree_crtz_trait24b.treefile')
t.write(path=pruned, schema='newick')
bt = BinTree(pruned)
states = {lab: trait[lab] for lab in bt.tip_index}
total, _ = sankoff(bt, states, 1.0, 1.0)
loss_only, _ = sankoff(bt, states, np.inf, 1.0, root_state=1)
gain_only, _ = sankoff(bt, states, 1.0, np.inf, root_state=0)
_, gains_min = sankoff_lex(bt, states, 'min_gains')
_, gains_max = sankoff_lex(bt, states, 'max_gains')
out = {'n_tips': len(states), 'n_linked': int(sum(states.values())),
       'n_nonlinked': int(len(states) - sum(states.values())),
       'parsimony': {'total_steps': total, 'separations_only_root_linked': loss_only,
                     'captures_only_root_unlinked': gain_only,
                     'gains_range_among_MPR': [gains_min, gains_max],
                     'losses_range_among_MPR': [int(total - gains_max), int(total - gains_min)]},
       'trait_by_source': dict(Counter(source[a] for a in states)),
       'type_x_trait': {f'{k[0]}|{k[1]}': v for k, v in ct.items()},
       'typed_akiakane_with_trait': len(ak), 'typed_akiakane_linked': int(sum(trait[a] for a in ak)),
       'typed_akiakane_excluded': len(ak_ex),
       'excluded_accessions': excluded}
print(json.dumps(out, indent=1, ensure_ascii=False))
json.dump(out, open(os.path.join(W, 'crtz_linkage_asr24b.json'), 'w'), indent=1, ensure_ascii=False)
pd.DataFrame([{'accession': a, 'trait_linked': trait[a], 'source': source[a], 'final_type': final_type.get(a)} for a in sorted(trait)]).to_csv(
    os.path.join(W, 'crtz_trait24b.tsv'), sep='\t', index=False)
