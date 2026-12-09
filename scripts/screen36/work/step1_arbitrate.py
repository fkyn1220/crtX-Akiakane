#!/usr/bin/env python3
"""screen36 step 1: arbitrate every crtB / crtI seed sequence using screen8's
final family trees (rearb_synthase.treefile, rearb_desaturase.treefile).

Rule (mirrors screen8's own arbitration): a seed is on the CrtM (resp. CrtN)
side iff it falls inside the MRCA clade of the cleaned Swiss-Prot CrtM
(resp. CrtN) reference set in the family tree. Everything else is C40-side
(crtB / crtI), because the crtB / crtI references themselves are a broad
ancestral grade (non-monophyletic, as screen8 documented).
"""
import dendropy, json, csv, os

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen36', 'work')

def fasta_keys(p):
    keys = []
    for line in open(p):
        if line.startswith('>'):
            keys.append(line[1:].split()[0])
    return keys

def mrca_clade_leaves(tree, ref_labels):
    nodes = []
    for leaf in tree.leaf_node_iter():
        if leaf.taxon.label in ref_labels:
            nodes.append(leaf)
    assert len(nodes) == len(ref_labels), (len(nodes), len(ref_labels))
    mrca = tree.mrca(taxa=[n.taxon for n in nodes])
    return mrca, [l.taxon.label for l in mrca.leaf_iter()]

jobs = [
    # gene, seed aln, tree, wrong-family ref prefix, wrong name
    ('crtB', 'screen2/work/gene_seqs/crtB_aln.faa',
     'screen8/work/rearb_synthase.treefile', 'SP crtM', 'CrtM'),
    ('crtI', 'screen2/work/gene_seqs/crtI_aln.faa',
     'screen8/work/rearb_desaturase.treefile', 'SP crtN', 'CrtN'),
]

out = {}
for gene, aln, treepath, wrongprefix, wrongname in jobs:
    seeds = fasta_keys(os.path.join(ROOT, aln))
    tree = dendropy.Tree.get(path=os.path.join(ROOT, treepath), schema='newick')
    labels = [l.taxon.label for l in tree.leaf_node_iter()]
    refs_wrong = [l for l in labels if l.startswith(wrongprefix)]
    mrca, clade = mrca_clade_leaves(tree, set(refs_wrong))
    clade_set = set(clade)
    seed_set = set(seeds)
    inside = sorted(s for s in seeds if s in clade_set)
    nonref_inside = [l for l in clade if l not in refs_wrong]
    missing = [s for s in seeds if s not in set(labels)]
    out[gene] = {
        'n_seeds': len(seeds), 'n_refs_wrong': len(refs_wrong),
        'clade_size': len(clade), 'inside_wrong_clade': inside,
        'nonref_inside_clade': nonref_inside, 'seeds_missing_from_tree': missing,
        'support_of_mrca': mrca.label,
    }
    print(f"== {gene}: seeds={len(seeds)} {wrongname} refs={len(refs_wrong)} "
          f"MRCA clade size={len(clade)} support={mrca.label}")
    print(f"   seeds inside {wrongname} clade: {len(inside)} -> {inside}")
    print(f"   non-ref taxa inside clade: {nonref_inside}")
    print(f"   seeds missing from tree: {missing}")

with open(os.path.join(W, 'seed_arbitration.json'), 'w') as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)

with open(os.path.join(W, 'seed_arbitration.tsv'), 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['gene', 'seed_key_crtx_accession', 'verdict', 'reason'])
    for gene, _, _, _, wrongname in [(j[0], 0, 0, 0, j[4]) for j in jobs]:
        excl = set(out[gene]['inside_wrong_clade'])
        for s in fasta_keys(os.path.join(ROOT, dict(
            crtB='screen2/work/gene_seqs/crtB_aln.faa',
            crtI='screen2/work/gene_seqs/crtI_aln.faa')[gene])):
            if s in excl:
                w.writerow([gene, s, 'EXCLUDE', f'inside {wrongname} reference clade (screen8 final tree)'])
            else:
                w.writerow([gene, s, 'KEEP', 'outside ' + wrongname + ' clade (C40 side)'])
print('wrote seed_arbitration.tsv / .json')
