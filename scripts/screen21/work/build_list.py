#!/usr/bin/env python3
"""Definitive Akiakane-type list (242) within the 399 main set.
Type resolution: main-list MD (screen14-updated) -> screen14 combined_new_types
-> subfamily_assignment fallback. Reproduces official counts:
Akiakane 242 / complete 85 / near-complete 42 / standalone 15 / partial 9 /
unjudged 3 / unclassifiable 3."""
import csv, json, os
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = f"{ROOT}/screen21/work"
assign = {r["accession"]: r for r in
          csv.DictReader(open(f"{ROOT}/screen6/work/subfamily_assignment.tsv"), delimiter="\t")}
main = [a for a, r in assign.items() if r['verdict'] == '確実']
md = {}
with open(f"{ROOT}/crtXリスト_ガンマプロテオバクテリア.md") as fh:
    for line in fh:
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) >= 8 and cells[2] and not cells[2].startswith("アクセッション"):
                md[cells[2]] = cells[7]
comb = json.load(open(f"{ROOT}/screen14/work/combined_new_types.json"))

def final_type(a):
    if a in md and md[a] and not md[a].startswith("対象外"):
        return md[a]
    if a in comb:
        return comb[a]['type']
    return assign[a]['cluster_type_screen2']

meta = {r['accession']: r for r in
        csv.DictReader(open(f"{ROOT}/shared/locus_metadata.tsv"), delimiter='\t')}
targets = {r['accession']: r for r in
           json.load(open(f"{ROOT}/screen19/work/targets.json"))}

rows = []
for acc in sorted(main):
    if not final_type(acc).startswith("Akiakane"):
        continue
    m, t = meta.get(acc, {}), targets.get(acc, {})
    gcf = t.get('gcf') or m.get('assembly') or ''
    gbff19 = f"{ROOT}/screen19/work/gbff/{gcf}/genomic.gbff" if gcf else ''
    gbff21 = f"{W}/gbff/{gcf}/genomic.gbff" if gcf else ''
    rows.append({
        'accession': acc,
        'species': m.get('species') or t.get('species') or assign[acc].get('species', ''),
        'family': m.get('family') or t.get('family', ''),
        'genus': m.get('genus') or t.get('genus', ''),
        'taxon_group': m.get('taxon_group') or t.get('taxon_group', ''),
        'nuc_acc': m.get('nuc_acc') or t.get('nuc_acc', ''),
        'mapped_protein': m.get('mapped_protein', ''),
        'gcf': gcf,
        'gbff_path': gbff19 if os.path.exists(gbff19) else (gbff21 if os.path.exists(gbff21) else ''),
    })
print("Akiakane n =", len(rows))
print("with GCF:", sum(1 for r in rows if r['gcf']),
      "| gbff available now:", sum(1 for r in rows if r['gbff_path']))
print("families:", Counter(r['family'] for r in rows).most_common(8))
with open(f"{W}/akiakane_list.tsv", 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t')
    w.writeheader(); w.writerows(rows)
json.dump(rows, open(f"{W}/akiakane_list.json", 'w'), indent=1, ensure_ascii=False)
missing = sorted(set(r['gcf'] for r in rows if r['gcf'] and not r['gbff_path']))
print("unique GCF to download:", len(missing))
open(f"{W}/gcfs_to_download.txt", 'w').write("\n".join(missing))
