#!/usr/bin/env python3
"""screen32 item 3: the three crtE-crtZ-crtB-crtI-crtY-crtX variant cases.
For each: window CDS layout (strands, products), intervening CDS between
crtZ and crtB, crt-gene strands; phylogenetic distribution on the crtX
main tree (pairwise patristic distances, MRCA clade size).
"""
import csv, json, os
from collections import defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W28 = os.path.join(ROOT, 'screen28', 'work')
CUTOFF = {'crtE': 403, 'crtB': 300, 'crtI': 300, 'crtY': 300, 'crtZ': 150}
raw_hits = json.load(open(os.path.join(W28, 'prot_hits.json')))

nb = defaultdict(list)
with open(os.path.join(ROOT, 'shared', 'neighbors.tsv')) as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        nb[r['accession']].append(r)

def accepted(gene, bits):
    if bits >= CUTOFF[gene]:
        return 'P'
    if gene != 'crtZ' and bits >= 150:
        return 'PD'
    return None

EXC = ['UPI0031F5A63A', 'WP_160418965.1', 'WP_210272665.1']
for acc in EXC:
    rows = sorted(nb[acc], key=lambda r: int(r['rel']))
    species = rows[0]['species']
    crtx = [r for r in rows if r['is_crtx'] == '1'][0]
    print(f'=== {acc} {species} (crtX strand {crtx["strand"]}) ===')
    crtpos = {}
    for r in rows:
        tag = ''
        if r['is_crtx'] == '1':
            tag = 'crtX'; crtpos['crtX'] = int(r['rel'])
        else:
            hits = raw_hits.get(f"{acc}|{r['protein_id']}")
            if hits:
                cand = [(g, float(b)) for g, b in hits.items() if accepted(g, float(b))]
                if cand:
                    tag = max(cand, key=lambda kv: kv[1])[0]
                    crtpos[tag] = int(r['rel'])
        rel = int(r['rel'])
        if -8 <= rel <= 8:
            print(f"  rel {rel:+d} strand {r['strand']} {tag or '-':5s} {r['product'][:60]}")
    if 'crtZ' in crtpos and 'crtB' in crtpos:
        lo, hi = sorted([crtpos['crtZ'], crtpos['crtB']])
        between = [r for r in rows if lo < int(r['rel']) < hi]
        print(f"  intervening CDS between crtZ (rel {crtpos['crtZ']}) and crtB (rel {crtpos['crtB']}): {len(between)}")
    print()

# --- phylogenetic distribution on crtX main tree ---
import dendropy
tree = dendropy.Tree.get(path=os.path.join(ROOT, 'screen6', 'work', 'crtx_main_tree.treefile'),
                         schema='newick', preserve_underscores=True)
labels = [t.taxon.label for t in tree.leaf_node_iter()]
print('crtX tree tips:', len(labels))
def find_tip(acc):
    hits = [l for l in labels if acc in l]
    return hits
for acc in EXC:
    print(acc, '->', find_tip(acc))
