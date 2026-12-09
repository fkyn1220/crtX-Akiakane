#!/usr/bin/env python3
"""screen24 step A1 (v2, lightweight): build extended frames + validate the
lightweight pruner against screen7's dendropy-pruned primary tree."""
import os, gzip, re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lwtree

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W = os.path.join(ROOT, 'screen24', 'work')

mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)
for c in ['crtX_bits', 'crtE_bits', 'crtB_bits', 'crtI_bits', 'crtY_bits', 'crtZ_bits']:
    mat[c] = pd.to_numeric(mat[c], errors='coerce')
g2s, sp_tax = {}, {}
with gzip.open(os.path.join(W7, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        acc, lin = parts[0], parts[1]
        m = re.search(r's__([^;]+)$', lin)
        if not m:
            continue
        gcf = acc[3:] if acc[:3] in ('RS_', 'GB_') else acc
        g2s[gcf] = m.group(1)
        if m.group(1) not in sp_tax:
            mf = re.search(r'f__([^;]+)', lin); mg = re.search(r'g__([^;]+)', lin); mo = re.search(r'o__([^;]+)', lin)
            sp_tax[m.group(1)] = {'family': mf.group(1) if mf else '', 'genus': mg.group(1) if mg else '',
                                  'order': mo.group(1) if mo else ''}
mat['gtdb_species'] = mat['genome'].map(g2s)

primary = pd.read_csv(os.path.join(W7, 'species_frame_primary.tsv'), sep='\t', dtype=str)
primary['state'] = primary['state'].astype(int)
pos_sp = set(primary[primary['state'] == 1]['gtdb_species'])
neg_sp = set(primary[primary['state'] == 0]['gtdb_species'])
label_of = dict(zip(primary['gtdb_species'], primary['tip']))

# ---- parse full GTDB sp tree once (lightweight) ----
tree = lwtree.parse_newick(os.path.join(W7, 'gtdb', 'bac120_r232.sp_labels.tree'))
tmap = lwtree.tip_map(tree)
print('full tree tips:', len(tmap))
label_of_tree = {}
for lab in tmap:
    m = re.match(r"s__(.+)$", lab)
    if m:
        label_of_tree[m.group(1)] = lab

# ---- validate pruner on the primary set ----
prim_labels = [label_of[sp] for sp in primary['gtdb_species']]
nw = lwtree.prune_newick(tree, prim_labels)
open(os.path.join(W, '_validate_primary.treefile'), 'w').write(nw + '\n')
sys.path.insert(0, W7)
from asr_lib import BinTree, sankoff
bt_new = BinTree(os.path.join(W, '_validate_primary.treefile'))
bt_old = BinTree(os.path.join(W7, 'host_tree_gtdb_sp_primary.treefile'))
states_old = {r['tip']: int(r['state']) for _, r in primary.iterrows()}
states_new = {r['tip']: int(r['state']) for _, r in primary.iterrows()}
s_old, _ = sankoff(bt_old, states_old, 1.0, 1.0)
s_new, _ = sankoff(bt_new, states_new, 1.0, 1.0)
tl_old = sum(bt_old.nodes[i]['length'] for i in range(bt_old.n))
tl_new = sum(bt_new.nodes[i]['length'] for i in range(bt_new.n))
print(f'validation: tips old={len(bt_old.tip_index)} new={len(bt_new.tip_index)}; '
      f'parsimony old={s_old} new={s_new}; total length old={tl_old:.4f} new={tl_new:.4f}')
assert len(bt_old.tip_index) == len(bt_new.tip_index) and s_old == s_new and abs(tl_old - tl_new) < 0.01
print('pruner validated against dendropy output')

# ---- Tier-B negative species ----
npath200 = (mat[['crtB_bits', 'crtI_bits', 'crtY_bits']] >= 200).sum(axis=1)
negB_genomes = mat[(npath200 >= 2) & (mat['crtX_bits'].isna() | (mat['crtX_bits'] < 150))]
sp_max_x = mat.groupby('gtdb_species')['crtX_bits'].max()
negB_sp = {}
for _, r in negB_genomes.dropna(subset=['gtdb_species']).iterrows():
    sp = r['gtdb_species']
    if sp_max_x.get(sp, 0) >= 150:
        continue
    negB_sp.setdefault(sp, []).append(r['genome'])
new_sp = sorted(set(negB_sp) - neg_sp - pos_sp)
print('Tier-B clean species:', len(negB_sp), '; NEW beyond primary:', len(new_sp))
missing = [sp for sp in new_sp if sp not in label_of_tree]
print('new species missing from sp tree:', missing)
new_sp = [sp for sp in new_sp if sp in label_of_tree]

# ---- nested determination ----
pos_nodes = [tmap[label_of[sp]] for sp in sorted(pos_sp)]
mrca_node = lwtree.mrca(tree, pos_nodes)
inside = set()
stack = [mrca_node]
while stack:
    i = stack.pop()
    if tree['label'][i]:
        inside.add(tree['label'][i])
    stack.extend(tree['children'][i])
nested_new = [sp for sp in new_sp if label_of_tree[sp] in inside]
print('nested new species:', len(nested_new), nested_new)
print('non-nested new species:', len(new_sp) - len(nested_new))

def build_frame(name, extra_species):
    rows = []
    for _, r in primary.iterrows():
        rows.append({'gtdb_species': r['gtdb_species'], 'state': int(r['state']),
                     'n_genomes_pos': r.get('n_genomes_pos', ''), 'n_genomes_neg': r.get('n_genomes_neg', ''),
                     'conflict': r.get('conflict', ''), 'tip': r['tip'], 'source': 'primary'})
    for sp in extra_species:
        rows.append({'gtdb_species': sp, 'state': 0, 'n_genomes_pos': 0,
                     'n_genomes_neg': len(negB_sp[sp]), 'conflict': False,
                     'tip': label_of_tree[sp], 'source': 'tierB_sens200'})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(W, f'species_frame_{name}.tsv'), sep='\t', index=False)
    nw = lwtree.prune_newick(tree, df['tip'].tolist())
    open(os.path.join(W, f'host_tree_gtdb_sp_{name}.treefile'), 'w').write(nw + '\n')
    print(f'{name}: species={len(df)} pos={int((df.state==1).sum())} neg={int((df.state==0).sum())}')
    return df

build_frame('extended', new_sp)
build_frame('extended_nested', nested_new)

prov = [{'gtdb_species': sp, 'family': sp_tax.get(sp, {}).get('family', ''),
         'order': sp_tax.get(sp, {}).get('order', ''),
         'n_negB_genomes': len(negB_sp[sp]), 'nested_in_positive_MRCA': sp in nested_new} for sp in new_sp]
pd.DataFrame(prov).to_csv(os.path.join(W, 'extended_new_negatives.tsv'), sep='\t', index=False)
print('done')
