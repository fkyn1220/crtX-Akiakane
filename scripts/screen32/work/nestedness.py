#!/usr/bin/env python3
"""screen32 item 1: phylogenetic placement of the 16 separated crtZ in the
crtZ gene tree. For each: nearest neighbors (patristic), sister group,
smallest clade with >=6 tips and its composition; verdict nested / divergent
/ indeterminate.
"""
import csv, json, os
import dendropy

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
OUT = os.path.join(ROOT, 'screen32', 'work')
SEP = ['ALB64063.1', 'ALB68152.1', 'CBA33697.1', 'AAA21261.1', 'A0ABS5JEK7',
       'AMA45862.1', 'ONH52343.1', 'OCX24847.1', 'POF89159.1', 'SYX90666.1',
       'AIS18187.1', 'BBA66854.1', 'KQQ62835.1', 'KNC15972.1', 'KFE56476.1',
       'KPB71265.1']
ledger = {}
with open(os.path.join(ROOT, 'screen28', '台帳_再判定.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['set'] == 'main':
            ledger[r['accession']] = r

tree = dendropy.Tree.get(path=os.path.join(OUT, 'crtz_tree.treefile'),
                         schema='newick', preserve_underscores=True)
pdm = tree.phylogenetic_distance_matrix()
taxon = {t.label: t for t in tree.taxon_namespace}
leaf = {}
for node in tree.leaf_node_iter():
    leaf[node.taxon.label] = node

def tips_of(node):
    return [l.taxon.label for l in node.leaf_iter()]

results = []
for acc in SEP:
    led = ledger[acc]
    node = leaf[acc]
    dists = sorted(((pdm.distance(taxon[acc], taxon[o]), o) for o in taxon if o != acc))
    nn = dists[:10]
    nn_info = [{'acc': o, 'species': ledger[o]['species'], 'genus': ledger[o]['genus'],
                'family': ledger[o]['family'], 'type': ledger[o]['new_type'],
                'dist': round(d, 3)} for d, o in nn]
    # smallest clade containing acc with >=6 tips
    clade = None
    n = node
    while n.parent_node is not None:
        n = n.parent_node
        ts = tips_of(n)
        if len(ts) >= 6:
            clade = ts
            break
    comp = {}
    if clade:
        from collections import Counter
        comp = {'n_tips': len(clade),
                'types': dict(Counter(ledger[t]['new_type'] for t in clade)),
                'genera': dict(Counter(ledger[t]['genus'] for t in clade)),
                'families': dict(Counter(ledger[t]['family'] for t in clade))}
    # pendant branch length
    pendant = node.edge_length
    results.append({'accession': acc, 'species': led['species'], 'genus': led['genus'],
                    'family': led['family'], 'pendant_branch': round(pendant, 3) if pendant else None,
                    'nearest10': nn_info, 'smallest_clade6': comp})
    print(f"== {acc} {led['species']} [{led['genus']}/{led['family']}] pendant={results[-1]['pendant_branch']}")
    for x in nn_info[:5]:
        print(f"   nn {x['dist']:.3f} {x['species']} ({x['genus']}, {x['type']})")
    print('   clade6:', comp)

json.dump(results, open(os.path.join(OUT, 'nestedness.json'), 'w'), ensure_ascii=False, indent=1)

# mutual distances among the 16
print('\npairwise among separated (min distances):')
for acc in SEP:
    ds = sorted((pdm.distance(taxon[acc], taxon[o]), o) for o in SEP if o != acc)
    print(f"  {acc}: nearest separated = {ds[0][1]} ({ledger[ds[0][1]]['species']}) d={ds[0][0]:.3f}")
