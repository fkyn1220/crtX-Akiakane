#!/usr/bin/env python3
"""screen36 step 1b: graded placement of every seed in screen8's final trees.

For each seed: (a) inside wrong-family MRCA clade? (b) size of the minimal
clade containing the seed and >=1 wrong-family ref, and whether that clade
also contains a correct-family ref; (c) nearest reference (patristic) and
its kind; (d) same minimal-clade test in screen2's ORIGINAL trees, to trace
the origin of screen30's '10 CrtN-side crtI seeds' statement.
"""
import dendropy, json, os, csv

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen36', 'work')

def keys(p):
    return [l[1:].split()[0] for l in open(p) if l.startswith('>')]

def load(p):
    t = dendropy.Tree.get(path=p, schema='newick')
    t.is_rooted = False
    return t

def leaf_map(tree):
    return {l.taxon.label: l for l in tree.leaf_node_iter()}

def mrca_node(tree, nodes):
    return tree.mrca(taxa=[n.taxon for n in nodes])

def clade_labels(node):
    return [l.taxon.label for l in node.leaf_iter()]

def min_clade_with(tree, seed_node, target_labels):
    """walk up from seed until the clade contains a target label; return (size, labels)."""
    node = seed_node
    while node is not None:
        labs = clade_labels(node)
        if any(l in target_labels for l in labs):
            return len(labs), labs
        node = node.parent_node
    return None, []

def patristic(tree, a, b):
    return tree.distance_matrix().path_distance(a.taxon, b.taxon) if False else None

jobs = [
    ('crtB', 'screen2/work/gene_seqs/crtB_aln.faa', 'SP crtM', 'SP crtB',
     'screen8/work/rearb_synthase.treefile', 'screen2/work/gene_seqs/synthase_tree.treefile'),
    ('crtI', 'screen2/work/gene_seqs/crtI_aln.faa', 'SP crtN', 'SP crtI',
     'screen8/work/rearb_desaturase.treefile', 'screen2/work/gene_seqs/desaturase_tree.treefile'),
]

rows = []
for gene, aln, wrongp, rightp, tree8, tree2 in jobs:
    seeds = keys(os.path.join(ROOT, aln))
    for tag, tp in [('screen8', tree8), ('screen2', tree2)]:
        tree = load(os.path.join(ROOT, tp))
        lm = leaf_map(tree)
        wrong = {l for l in lm if l.startswith(wrongp)}
        right = {l for l in lm if l.startswith(rightp)}
        if not wrong:
            print(gene, tag, 'no wrong refs in tree'); continue
        wmrca = mrca_node(tree, [lm[l] for l in wrong])
        wclade = set(clade_labels(wmrca))
        # patristic distances via node distance
        for s in seeds:
            if s not in lm:
                rows.append([gene, tag, s, 'NOT_IN_TREE', '', '', '', ''])
                continue
            inside = s in wclade
            size, labs = min_clade_with(tree, lm[s], wrong)
            has_right = any(l in right for l in labs) if labs else None
            # nearest refs by tree distance (edge-length)
            dn = tree.path_distance if hasattr(tree, 'path_distance') else None
            from dendropy.calculate.phylogeneticdistance import PhylogeneticDistanceMatrix
            rows.append([gene, tag, s, 'IN_WRONG_CLADE' if inside else 'outside',
                         size, has_right, '', ''])
    print(gene, 'done')

# nearest-ref analysis only for screen8 trees (patristic)
out = []
for gene, aln, wrongp, rightp, tree8, tree2 in jobs:
    seeds = keys(os.path.join(ROOT, aln))
    tree = load(os.path.join(ROOT, tree8))
    lm = leaf_map(tree)
    wrong = sorted(l for l in lm if l.startswith(wrongp))
    right = sorted(l for l in lm if l.startswith(rightp))
    pdm = tree.phylogenetic_distance_matrix()
    for s in seeds:
        if s not in lm:
            out.append([gene, s, 'NOT_IN_TREE', '', '']); continue
        dw = min(pdm.distance(lm[s].taxon, lm[r].taxon) for r in wrong)
        dr = min(pdm.distance(lm[s].taxon, lm[r].taxon) for r in right)
        near = 'wrong' if dw < dr else 'right'
        out.append([gene, s, near, round(dw, 3), round(dr, 3)])

with open(os.path.join(W, 'seed_nearest_ref.tsv'), 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['gene', 'seed_key', 'nearest_ref_kind', 'dist_to_wrong_ref', 'dist_to_right_ref'])
    w.writerows(out)
from collections import Counter
print(Counter((r[0], r[2]) for r in out))
for r in out:
    if r[2] == 'wrong':
        print('  nearest=wrong:', r)
