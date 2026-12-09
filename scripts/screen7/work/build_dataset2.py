#!/usr/bin/env python3
"""screen7 step 1b: genome-frame ASR dataset on GTDB bac120 accession tree.

Frame: gamma reference genomes where the C40 pathway context is informative:
  state 1 = crtX detected at confirmed level (category crtX陽性（確実相当）)
  state 0 = true negative (pathway B/I/Y >=300 bits for >=2 genes, no crtX hit)
Sensitivity frames are also emitted:
  S1: + candidate/要検討 domain genomes as state 1
  S2: absence redefined with >=200 bits pathway cutoff (95 genomes per screen4)
"""
import os, gzip
import pandas as pd
import dendropy

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')

mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)
for c in ['crtX_bits', 'crtB_bits', 'crtI_bits', 'crtY_bits']:
    mat[c] = pd.to_numeric(mat[c], errors='coerce')

# GTDB taxonomy: GCF -> lineage
gtdb_tax = {}
with gzip.open(os.path.join(W, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        acc, lin = line.rstrip('\n').split('\t')[:2]
        gtdb_tax[acc] = lin

tree = dendropy.Tree.get(path=os.path.join(W, 'gtdb', 'bac120_r232.tree'), schema='newick', preserve_underscores=True)
tree_labels = {nd.taxon.label for nd in tree.leaf_node_iter()}
print('bac120 accession tree tips:', len(tree_labels))

def rs(gcf):
    return 'RS_' + gcf

def build(df, name):
    df = df.copy()
    df['tip'] = df['genome'].map(rs)
    df['in_gtdb'] = df['tip'].isin(tree_labels)
    df['gtdb_lineage'] = df['tip'].map(gtdb_tax)
    cov = df['in_gtdb'].mean()
    print(f'{name}: n={len(df)} in GTDB tree: {df["in_gtdb"].sum()} ({cov:.1%})')
    df.to_csv(os.path.join(W, f'asr_genomes_{name}.tsv'), sep='\t', index=False)
    keep = set(df[df['in_gtdb']]['tip'])
    t = dendropy.Tree.get(path=os.path.join(W, 'gtdb', 'bac120_r232.tree'), schema='newick', preserve_underscores=True)
    t.retain_taxa_with_labels(keep)
    t.write(path=os.path.join(W, f'host_tree_gtdb_{name}.treefile'), schema='newick')
    trait = df[df['in_gtdb']][['tip', 'state', 'organism', 'genome']]
    trait.to_csv(os.path.join(W, f'trait_{name}.tsv'), sep='\t', index=False)
    print(f'  pruned tree tips: {len(t.leaf_nodes())}; states: {trait["state"].value_counts().to_dict()}')
    return df

primary = pd.concat([
    mat[mat['category'] == 'crtX陽性（確実相当）'].assign(state=1),
    mat[mat['category'] == '真の陰性'].assign(state=0),
])[['genome', 'organism', 'tax_id', 'state', 'category']]
build(primary, 'primary')

s1 = pd.concat([
    mat[mat['category'].isin(['crtX陽性（確実相当）', 'crtX候補域', 'crtX要検討域'])].assign(state=1),
    mat[mat['category'] == '真の陰性'].assign(state=0),
])[['genome', 'organism', 'tax_id', 'state', 'category']]
build(s1, 'sens_cand')

npath200 = (mat[['crtB_bits', 'crtI_bits', 'crtY_bits']] >= 200).sum(axis=1)
abs200 = mat[(npath200 >= 2) & (mat['crtX_bits'].isna())]
print('absence >=200 genomes:', len(abs200))
s2 = pd.concat([
    mat[mat['category'] == 'crtX陽性（確実相当）'].assign(state=1),
    abs200.assign(state=0, category='真の陰性(>=200)'),
])[['genome', 'organism', 'tax_id', 'state', 'category']]
# a genome cannot be both; crtX-positive rows already excluded by crtX_bits.isna() condition
build(s2, 'sens_abs200')
