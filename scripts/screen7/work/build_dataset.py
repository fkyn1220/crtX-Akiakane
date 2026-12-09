#!/usr/bin/env python3
"""screen7 step 1: build presence/absence dataset + GTDB host tree.

Presence: gamma species with verdict_v1.0 == 確実 in ledger v1.0 (species level).
Absence (primary): genomes in screen4 gamma matrix with category 真の陰性
  (pathway genes B/I/Y >=300 bits for >=2 genes, no crtX) -> species level.
Absence (sensitivity): same with >=200 bits cutoff.
Host tree: GTDB r232 bac120 sp_labels tree pruned to matched species.
"""
import os, re, gzip, json
import pandas as pd
import dendropy

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')
os.makedirs(W, exist_ok=True)

ledger = pd.read_csv(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv'), sep='\t', dtype=str)
gamma = ledger[ledger['taxon_group'] == 'Gammaproteobacteria']
pres = gamma[gamma['verdict_v1.0'].str.startswith('確実')]
presence_species = sorted(pres['species'].unique())
print('gamma confirmed species:', len(presence_species))

mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)

def species_of(org):
    if not isinstance(org, str):
        return None
    org = org.replace('Candidatus ', 'Candidatus_')
    toks = org.split()
    if len(toks) < 2:
        return None
    g, s = toks[0], toks[1]
    if s.startswith('sp.') or s == 'sp':
        return None
    if g == 'Candidatus_':
        if len(toks) < 3:
            return None
        return 'Candidatus ' + toks[1] + ' ' + toks[2]
    return g + ' ' + s

def absence_species(cutoff):
    sub = mat.copy()
    for c in ['crtB_bits', 'crtI_bits', 'crtY_bits']:
        sub[c] = pd.to_numeric(sub[c], errors='coerce')
    sub['crtX_bits'] = pd.to_numeric(sub['crtX_bits'], errors='coerce')
    npath = ((sub[['crtB_bits', 'crtI_bits', 'crtY_bits']] >= cutoff).sum(axis=1))
    sel = sub[(npath >= 2) & (sub['crtX_bits'].isna())]
    spp = sorted({s for s in (species_of(o) for o in sel['organism']) if s})
    return spp, sel

abs_primary, sel_p = absence_species(300)
abs_sens, sel_s = absence_species(200)
print('true-negative species >=300:', len(abs_primary))
print('true-negative species >=200:', len(abs_sens))
overlap = set(abs_primary) & set(presence_species)
print('overlap presence/absence (should be small, strain diffs):', overlap)
# species that are confirmed-positive at species level win (ledger rule: any strain positive => species positive)
abs_primary = [s for s in abs_primary if s not in set(presence_species)]
abs_sens = [s for s in abs_sens if s not in set(presence_species)]
print('after removing positive species:', len(abs_primary), len(abs_sens))

# ---- GTDB tree ----
tree_path = os.path.join(W, 'gtdb', 'bac120_r232.sp_labels.tree')
tree = dendropy.Tree.get(path=tree_path, schema='newick', preserve_underscores=True)
tips = tree.leaf_node_iter()
label2node = {}
for nd in tree.leaf_node_iter():
    lab = nd.taxon.label  # e.g. s__Escherichia coli or s__Genus species_A
    m = re.match(r"s__(.+)$", lab)
    name = m.group(1) if m else lab
    base = re.sub(r'_[A-Z]$', '', name)
    label2node.setdefault(base, []).append(nd.taxon.label)
    label2node.setdefault(name, []).append(nd.taxon.label)
print('GTDB tips parsed')

def match(sp):
    if sp in label2node:
        return label2node[sp][0]
    return None

rows = []
for sp in presence_species:
    rows.append({'species': sp, 'state': 1, 'gtdb_label': match(sp), 'set': 'primary'})
for sp in abs_primary:
    rows.append({'species': sp, 'state': 0, 'gtdb_label': match(sp), 'set': 'primary'})
df = pd.DataFrame(rows)
print('primary set:', len(df), 'matched to GTDB:', df['gtdb_label'].notna().sum())
print('unmatched presence:', df[(df.state == 1) & df['gtdb_label'].isna()]['species'].tolist())
print('unmatched absence:', df[(df.state == 0) & df['gtdb_label'].isna()]['species'].tolist())
df.to_csv(os.path.join(W, 'asr_dataset_primary.tsv'), sep='\t', index=False)

sens_rows = [{'species': s, 'state': 0, 'gtdb_label': match(s)} for s in abs_sens]
pd.DataFrame(sens_rows).to_csv(os.path.join(W, 'asr_absence_sens200.tsv'), sep='\t', index=False)

keep = set(df[df['gtdb_label'].notna()]['gtdb_label'])
tree.retain_taxa_with_labels(keep)
tree.write(path=os.path.join(W, 'host_tree_gtdb_primary.treefile'), schema='newick')
print('pruned tree tips:', len(tree.leaf_nodes()))

# accession-labelled constraint tree for AU test on crtX alignment (399 main set)
acc = pres.set_index('species')['accession'].to_dict()
# main set accessions come from screen6 main_set (399 incl alpha). Use ledger gamma accessions.
rows2 = []
for sp in presence_species:
    lab = match(sp)
    if lab:
        rows2.append({'species': sp, 'accession': acc[sp], 'gtdb_label': lab})
df2 = pd.DataFrame(rows2)
df2.to_csv(os.path.join(W, 'gamma_species_accession_gtdb.tsv'), sep='\t', index=False)
tree2 = dendropy.Tree.get(path=tree_path, schema='newick', preserve_underscores=True)
tree2.retain_taxa_with_labels(set(df2['gtdb_label']))
lab2acc = dict(zip(df2['gtdb_label'], df2['accession']))
for nd in tree2.leaf_node_iter():
    nd.taxon.label = lab2acc[nd.taxon.label]
tree2.write(path=os.path.join(W, 'host_constraint_for_crtx.treefile'), schema='newick')
print('constraint tree tips (accessions):', len(tree2.leaf_nodes()))
print('gamma confirmed species without GTDB match:', len(presence_species) - len(df2))
