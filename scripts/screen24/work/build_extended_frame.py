#!/usr/bin/env python3
"""screen24 step A1: build extended host-tree frames for ASR robustness.

Definitions (all from frozen screen4 gamma genome matrix):
- Positive species: primary frame (screen7) as-is: 191 GTDB species (164 pos / 27 neg).
  The primary negatives are exactly the GTDB species of screen4's strict
  true-negative genomes (category 真の陰性, pathway body >=2 of crtB/I/Y >=300 bits,
  no crtX hit >=150 bits): 35 genomes -> 34 mapped -> 27 species, all already
  in the primary frame (verified in fate35.tsv). 1 genome (GCF_029910555.1,
  Candidatus Psyllophila symbiotica) has no GTDB species assignment.
- Tier-B negatives (extension): screen4's own sensitivity definition
  (screen4 結果.md §5: cutoff relaxed to >=200 bits -> 95 genomes):
  genomes with >=2 of crtB/I/Y >=200 bits and crtX absent (<150 bits or no hit),
  aggregated to GTDB species; a species is excluded if ANY of its genomes has
  crtX >=150 bits (candidate/review zone or confirmed).
- extended frame        = primary + Tier-B species not already in primary.
- extended_nested frame = primary + Tier-B species whose tip lies within the
  MRCA clade of the 164 positive tips (adding them does not deepen the root).
"""
import os, gzip, re
import pandas as pd
import dendropy

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W = os.path.join(ROOT, 'screen24', 'work')
os.makedirs(W, exist_ok=True)

mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)
for c in ['crtX_bits', 'crtE_bits', 'crtB_bits', 'crtI_bits', 'crtY_bits', 'crtZ_bits']:
    mat[c] = pd.to_numeric(mat[c], errors='coerce')

g2s = {}
sp_tax = {}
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
            mf = re.search(r'f__([^;]+)', lin)
            mg = re.search(r'g__([^;]+)', lin)
            mo = re.search(r'o__([^;]+)', lin)
            sp_tax[m.group(1)] = {'family': mf.group(1) if mf else '',
                                  'genus': mg.group(1) if mg else '',
                                  'order': mo.group(1) if mo else ''}
mat['gtdb_species'] = mat['genome'].map(g2s)

# ---------- fate of the 35 strict true-negative genomes ----------
primary = pd.read_csv(os.path.join(W7, 'species_frame_primary.tsv'), sep='\t', dtype=str)
primary['state'] = primary['state'].astype(int)
pos_sp = set(primary[primary['state'] == 1]['gtdb_species'])
neg_sp = set(primary[primary['state'] == 0]['gtdb_species'])
label_of = dict(zip(primary['gtdb_species'], primary['tip']))

tn = mat[mat['category'] == '真の陰性'].copy()
def fate(r):
    if pd.isna(r['gtdb_species']):
        return 'GTDB種への写像なし（taxonomy に当該ゲノムなし）'
    if r['gtdb_species'] in neg_sp:
        return '主フレームに陰性として収録済み'
    if r['gtdb_species'] in pos_sp:
        return '同一GTDB種に陽性ゲノムがあり種レベルで陽性に吸収'
    return '主フレームに未収録'
tn['fate'] = tn.apply(fate, axis=1)
tn_out = tn[['genome', 'organism', 'gtdb_species', 'crtX_bits', 'crtB_bits', 'crtI_bits', 'crtY_bits', 'crtZ_bits', 'fate']]
tn_out.to_csv(os.path.join(W, 'fate35.tsv'), sep='\t', index=False)
print('fate of 35 strict TN genomes:')
print(tn['fate'].value_counts().to_string())

# ---------- Tier-B negative species ----------
npath200 = (mat[['crtB_bits', 'crtI_bits', 'crtY_bits']] >= 200).sum(axis=1)
negB_genomes = mat[(npath200 >= 2) & (mat['crtX_bits'].isna() | (mat['crtX_bits'] < 150))]
print('\nTier-B genomes (body>=200 x2, crtX<150/absent):', len(negB_genomes))
sp_max_x = mat.groupby('gtdb_species')['crtX_bits'].max()
negB_sp = {}
for _, r in negB_genomes.dropna(subset=['gtdb_species']).iterrows():
    sp = r['gtdb_species']
    if sp_max_x.get(sp, 0) >= 150:
        continue  # species has a candidate-or-better crtX genome somewhere
    negB_sp.setdefault(sp, []).append(r['genome'])
print('Tier-B species (clean):', len(negB_sp))
new_sp = sorted(set(negB_sp) - neg_sp - pos_sp)
print('NEW negative species beyond primary:', len(new_sp))

# ---------- GTDB sp tree labels ----------
tree_full = dendropy.Tree.get(path=os.path.join(W7, 'gtdb', 'bac120_r232.sp_labels.tree'),
                              schema='newick', preserve_underscores=True)
label_of_tree = {}
for nd in tree_full.leaf_node_iter():
    m = re.match(r"s__(.+)$", nd.taxon.label)
    if m:
        label_of_tree[m.group(1)] = nd.taxon.label
missing = [sp for sp in new_sp if sp not in label_of_tree]
print('new species without a tip in sp tree:', missing)
new_sp = [sp for sp in new_sp if sp in label_of_tree]

# ---------- nested determination ----------
pos_labels = [label_of[sp] for sp in sorted(pos_sp)]
mrca = tree_full.mrca(taxon_labels=pos_labels)
inside = {nd.taxon.label for nd in mrca.leaf_iter()}
nested_new = [sp for sp in new_sp if label_of_tree[sp] in inside]
print('new species nested within MRCA of positives:', len(nested_new), nested_new)
print('new species outside (deepen the root):', len(new_sp) - len(nested_new))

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
    t = dendropy.Tree.get(path=os.path.join(W7, 'gtdb', 'bac120_r232.sp_labels.tree'),
                          schema='newick', preserve_underscores=True)
    t.retain_taxa_with_labels(set(df['tip']))
    t.write(path=os.path.join(W, f'host_tree_gtdb_sp_{name}.treefile'), schema='newick')
    print(f'{name}: species={len(df)} pos={int((df.state==1).sum())} neg={int((df.state==0).sum())} tree tips={len(t.leaf_nodes())}')
    return df

ext = build_frame('extended', new_sp)
nes = build_frame('extended_nested', nested_new)

# provenance table for new species
prov = []
for sp in new_sp:
    prov.append({'gtdb_species': sp, 'family': sp_tax.get(sp, {}).get('family', ''),
                 'order': sp_tax.get(sp, {}).get('order', ''),
                 'n_negB_genomes': len(negB_sp[sp]),
                 'nested_in_positive_MRCA': sp in nested_new})
pd.DataFrame(prov).to_csv(os.path.join(W, 'extended_new_negatives.tsv'), sep='\t', index=False)
print('\nwrote species_frame_extended.tsv, species_frame_extended_nested.tsv, fate35.tsv, extended_new_negatives.tsv')
