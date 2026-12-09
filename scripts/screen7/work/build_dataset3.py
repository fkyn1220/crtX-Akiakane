#!/usr/bin/env python3
"""screen7 step 1c: map census genomes -> GTDB species via taxonomy file,
build species-level frame on the GTDB sp_labels tree.

Rule (consistent with ledger v1.0 species rule):
  GTDB species state = 1 if any of its genomes is crtX confirmed-positive
                     = 0 if it has >=1 true-negative genome and no positive
  Conflicts (both + and - genomes in one GTDB species) are recorded and
  resolved as presence (state 1) in the primary frame.
"""
import os, gzip, re
import pandas as pd
import dendropy

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')

mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)
for c in ['crtX_bits', 'crtB_bits', 'crtI_bits', 'crtY_bits']:
    mat[c] = pd.to_numeric(mat[c], errors='coerce')

# GCF -> GTDB species (taxonomy file covers all GTDB genomes, RS_ and GB_)
g2s = {}
with gzip.open(os.path.join(W, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        acc, lin = parts[0], parts[1]
        m = re.search(r's__([^;]+)$', lin)
        if m:
            gcf = acc[3:] if acc[:3] in ('RS_', 'GB_') else acc
            g2s[gcf] = m.group(1)
print('taxonomy genomes parsed:', len(g2s))
mat['gtdb_species'] = mat['genome'].map(g2s)
print('census genomes with GTDB species:', mat['gtdb_species'].notna().sum(), '/', len(mat))

def frame(pos_cats, abs_selector, name):
    pos = mat[mat['category'].isin(pos_cats)]
    neg = mat[abs_selector(mat)]
    pos_sp = {}
    for _, r in pos.dropna(subset=['gtdb_species']).iterrows():
        pos_sp.setdefault(r['gtdb_species'], []).append(r['genome'])
    neg_sp = {}
    for _, r in neg.dropna(subset=['gtdb_species']).iterrows():
        neg_sp.setdefault(r['gtdb_species'], []).append(r['genome'])
    conflicts = sorted(set(pos_sp) & set(neg_sp))
    rows = []
    for sp, gs in sorted(pos_sp.items()):
        rows.append({'gtdb_species': sp, 'state': 1, 'n_genomes_pos': len(gs),
                     'n_genomes_neg': len(neg_sp.get(sp, [])), 'conflict': sp in conflicts})
    for sp, gs in sorted(neg_sp.items()):
        if sp in pos_sp:
            continue
        rows.append({'gtdb_species': sp, 'state': 0, 'n_genomes_pos': 0,
                     'n_genomes_neg': len(gs), 'conflict': False})
    df = pd.DataFrame(rows)
    print(f'{name}: species={len(df)} pos={sum(df.state==1)} neg={sum(df.state==0)} conflicts={len(conflicts)}')
    df.to_csv(os.path.join(W, f'species_frame_{name}.tsv'), sep='\t', index=False)
    return df

tree = dendropy.Tree.get(path=os.path.join(W, 'gtdb', 'bac120_r232.sp_labels.tree'),
                         schema='newick', preserve_underscores=True)
tip_labels = [nd.taxon.label for nd in tree.leaf_node_iter()]
label_of = {}
for lab in tip_labels:
    m = re.match(r"s__(.+)$", lab)
    if m:
        label_of[m.group(1)] = lab
print('sp tree tips:', len(tip_labels))

def prune(df, name):
    df = df.copy()
    df['tip'] = df['gtdb_species'].map(label_of)
    matched = df['tip'].notna()
    print(f'{name}: matched to sp tree {matched.sum()}/{len(df)}; unmatched:',
          df[~matched]['gtdb_species'].tolist()[:20])
    df.to_csv(os.path.join(W, f'species_frame_{name}.tsv'), sep='\t', index=False)
    t = dendropy.Tree.get(path=os.path.join(W, 'gtdb', 'bac120_r232.sp_labels.tree'),
                          schema='newick', preserve_underscores=True)
    t.retain_taxa_with_labels(set(df[matched]['tip']))
    t.write(path=os.path.join(W, f'host_tree_gtdb_sp_{name}.treefile'), schema='newick')
    print(f'  tree tips: {len(t.leaf_nodes())}')

primary = frame(['crtX陽性（確実相当）'], lambda m: m['category'] == '真の陰性', 'primary')
prune(primary, 'primary')
sens = frame(['crtX陽性（確実相当）', 'crtX候補域', 'crtX要検討域'],
             lambda m: m['category'] == '真の陰性', 'sens_cand')
prune(sens, 'sens_cand')
npath200 = (mat[['crtB_bits', 'crtI_bits', 'crtY_bits']] >= 200).sum(axis=1)
abs200 = frame(['crtX陽性（確実相当）'],
               lambda m: (npath200 >= 2) & (m['crtX_bits'].isna()), 'sens_abs200')
prune(abs200, 'sens_abs200')
