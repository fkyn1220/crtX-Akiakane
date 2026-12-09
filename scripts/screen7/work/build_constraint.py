#!/usr/bin/env python3
"""screen7 step 3 prep: build accession-level host constraint for the crtX
main tree (399 accessions) via ledger species -> census organism -> GTDB
species mapping, and set up AU tests."""
import os, re, json
import pandas as pd
import dendropy

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')

mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)
ledger = pd.read_csv(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv'), sep='\t', dtype=str)

# reuse GTDB species mapping built in build_dataset3 (recompute quickly from asr files is not stored;
# redo: read gamma matrix + taxonomy is heavy -> instead use species_frame files + organism matching)
def species_of(org):
    if not isinstance(org, str):
        return None
    toks = org.replace('Candidatus ', 'Candidatus_').split()
    if len(toks) < 2:
        return None
    if toks[1].startswith('sp.'):
        return None
    if toks[0] == 'Candidatus_':
        return 'Candidatus ' + toks[1] + ' ' + toks[2] if len(toks) > 2 else None
    return toks[0] + ' ' + toks[1]

# organism-species -> GTDB species: use the mapping implicit in species_frame files is species-level
# for GTDB species; instead derive from taxonomy via GCF is heavy. Use GTDB sp tree labels set and
# match ledger species names against GTDB species names directly (GTDB keeps many NCBI names),
# plus the strain->species route through matrix organisms for GTDB species assignment:
mat['sp_name'] = mat['organism'].map(species_of)
# We need GCF->GTDB species; it was computed in build_dataset3 but not saved per genome.
# Recompute only for GCFs present in the matrix (3753) using the taxonomy file (stream, match GCF set).
import gzip
want = set(mat['genome'])
g2s = {}
with gzip.open(os.path.join(W, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        acc = parts[0]
        gcf = acc[3:] if acc[:3] in ('RS_', 'GB_') else acc
        if gcf in want:
            m = re.search(r's__([^;]+)$', parts[1])
            if m:
                g2s[gcf] = m.group(1)
mat['gtdb_species'] = mat['genome'].map(g2s)
sp2gtdb = {}
for sp, grp in mat.dropna(subset=['gtdb_species']).groupby('sp_name'):
    sp2gtdb[sp] = grp['gtdb_species'].mode().iat[0]
print('NCBI species -> GTDB species mappings from census:', len(sp2gtdb))

main_acc = []
for line in open(os.path.join(ROOT, 'screen6', 'work', 'main_set.faa')):
    if line.startswith('>'):
        main_acc.append(line[1:].split()[0])
acc2species = dict(zip(ledger['accession'], ledger['species']))
rows = []
for a in main_acc:
    sp = acc2species.get(a)
    g = sp2gtdb.get(sp) if sp else None
    rows.append({'accession': a, 'species': sp, 'gtdb_species': g})
df = pd.DataFrame(rows)
print('main set accessions:', len(df), 'with GTDB species:', df['gtdb_species'].notna().sum())
df.to_csv(os.path.join(W, 'crtx_main_accession_gtdb.tsv'), sep='\t', index=False)

# constraint tree: GTDB sp tree pruned to GTDB species present, relabelled to accessions
tree = dendropy.Tree.get(path=os.path.join(W, 'gtdb', 'bac120_r232.sp_labels.tree'),
                         schema='newick', preserve_underscores=True)
labels = {}
for nd in tree.leaf_node_iter():
    lab = nd.taxon.label
    m = re.match(r"s__(.+)$", lab)
    labels[m.group(1) if m else lab] = lab
sub = df.dropna(subset=['gtdb_species'])
# one accession per GTDB species (first)
sub = sub.drop_duplicates('gtdb_species')
keep = [labels[g] for g in sub['gtdb_species'] if g in labels]
print('constraint taxa:', len(keep))
tree.retain_taxa_with_labels(set(keep))
g2acc = dict(zip(sub['gtdb_species'], sub['accession']))
for nd in tree.leaf_node_iter():
    m = re.match(r"s__(.+)$", nd.taxon.label)
    nd.taxon.label = g2acc[m.group(1) if m else nd.taxon.label]
tree.write(path=os.path.join(W, 'host_constraint_main.treefile'), schema='newick')
print('constraint tree written, tips:', len(tree.leaf_nodes()))
