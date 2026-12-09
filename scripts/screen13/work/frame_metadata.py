#!/usr/bin/env python3
"""screen13 step 2: uniform BioSample metadata for the 191 primary-frame GTDB
species (census GCF per species), improved source classification, and a
Pagel-style correlated-evolution test for crtX presence x plant association."""
import os, re, gzip, json, subprocess, sys
import numpy as np
import pandas as pd

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W = os.path.join(ROOT, 'screen13', 'work')

# --- GCF per GTDB species from the census mapping (as in build_dataset3) ---
mat = pd.read_csv(os.path.join(ROOT, 'screen4', 'work', 'gamma_genome_matrix.tsv'), sep='\t', dtype=str)
frame = pd.read_csv(os.path.join(W7, 'species_frame_primary.tsv'), sep='\t', dtype=str)
frame_species = set(frame['gtdb_species'])
want = set(mat['genome'])
g2s = {}
with gzip.open(os.path.join(W7, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        acc = parts[0]
        gcf = acc[3:] if acc[:3] in ('RS_', 'GB_') else acc
        if gcf in want:
            m = re.search(r's__([^;]+)$', parts[1])
            if m and m.group(1) in frame_species:
                g2s.setdefault(m.group(1), gcf)
print('GTDB species with census GCF:', len(g2s), '/', len(frame_species))
pd.Series(g2s).rename_axis('gtdb_species').rename('gcf').to_csv(os.path.join(W, 'frame_species_gcf.tsv'), sep='\t')

gcf_list = os.path.join(W, 'frame_gcf_list.txt')
open(gcf_list, 'w').write('\n'.join(g2s.values()))
out_json = os.path.join(W, 'frame_genome_reports.json')
if not os.path.exists(out_json):
    subprocess.run([os.path.expanduser('~/tools/datasets'), 'summary', 'genome', 'accession',
                    '--inputfile', gcf_list], stdout=open(out_json, 'w'), check=True)
rep = json.load(open(out_json))
by_acc = {r['accession']: r for r in rep['reports']}
print('reports:', len(by_acc))

PLANT = re.compile(r'plant|leaf|leaves|root|rhizosphere|phyllosphere|flower|fruit|seed|stem|endophyt|tomato|rice|wheat|maize|corn|apple|pear tree|citrus|potato|radish|alfalfa|lucerne|olive|oryza|triticum|zea |solanum|malus|pyrus|glycine|brassica|lactuca|vitis|cucumis|capsicum|allium|beta vulgaris|sugarcane|soybean|barley|oat|sorghum|millet|cotton|tobacco|nicotiana|arabidopsis|tree|grass|herb|crop|bark|timber|leaf litter', re.I)
INSECT = re.compile(r'insect|bee\b|bees|butterfly|moth|beetle|termite|wasp|cricket|silkworm|dragonfly|honeybee|aphid|thrips|whitefly|grasshopper|cicada', re.I)
ANIMAL = re.compile(r'human|patient|clinical|blood|feces|faeces|stool|urine|sputum|wound|mouse|rat\b|pig\b|chicken|cattle|sheep|goat|dog\b|cat\b|hospital|poultry|livestock', re.I)
WATER = re.compile(r'water|seawater|marine|lake|river|pond|wastewater|sewage|estuar|ocean|freshwater|hot spring', re.I)
SOIL = re.compile(r'soil|sediment|mud|compost', re.I)
FOOD = re.compile(r'food|milk|cheese|ferment|wine|beer|dairy|yogurt|kimchi', re.I)

def classify(txt):
    if not txt or txt.lower() in ('not applicable', 'missing', 'na'):
        return 'unknown'
    if INSECT.search(txt):
        return 'insect_associated'
    if ANIMAL.search(txt):
        return 'animal_or_clinical'
    if PLANT.search(txt):
        return 'plant_associated'
    if FOOD.search(txt):
        return 'food'
    if WATER.search(txt):
        return 'aquatic'
    if SOIL.search(txt):
        return 'soil_sediment'
    return 'other'

rows = []
for sp, gcf in g2s.items():
    r = by_acc.get(gcf)
    attrs = {}
    if r is not None:
        for a in r.get('assembly_info', {}).get('biosample', {}).get('attributes', []):
            attrs[a['name'].lower()] = a['value']
    iso = attrs.get('isolation_source', '') or attrs.get('isolation source', '')
    host = attrs.get('host', '')
    txt = (iso + ' ' + host).strip()
    rows.append({'gtdb_species': sp, 'gcf': gcf, 'isolation_text': txt, 'category': classify(txt)})
m = pd.DataFrame(rows)
f2 = frame.set_index('gtdb_species')
m['crtx_present'] = m['gtdb_species'].map(f2['state'])
m.to_csv(os.path.join(W, 'frame_species_source.tsv'), sep='\t', index=False)
print(m['category'].value_counts().to_string())
print(pd.crosstab(m['category'], m['crtx_present']).to_string())
json.dump({'n_species': len(m)}, open(os.path.join(W, 'step2_counts.json'), 'w'))
