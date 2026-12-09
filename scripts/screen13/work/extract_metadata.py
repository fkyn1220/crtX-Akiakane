#!/usr/bin/env python3
"""screen13 step 1: extract BioSample isolation-source metadata for the 247
F2 reference genomes from NCBI genome reports; keyword-classify source
categories. Honest coverage accounting."""
import os, json, re
import pandas as pd

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen13', 'work')
os.makedirs(W, exist_ok=True)
gm = pd.read_csv(os.path.join(ROOT, 'shared', 'genome_metadata.tsv'), sep='\t', dtype=str)
rep = json.load(open(os.path.join(ROOT, 'screen10', 'work', 'genomes', 'genome_reports.json')))
by_acc = {}
for r in rep['reports']:
    by_acc[r['accession']] = r

KEYS = ('isolation_source', 'isolation source', 'host', 'host scientific name',
        'geo_loc_name', 'geo loc name', 'env_medium', 'env_biome', 'environment',
        'sample type', 'isolation_source/isolation source')

rows = []
for _, g in gm.iterrows():
    r = by_acc.get(g['assembly'])
    attrs = {}
    if r is not None:
        bs = r.get('assembly_info', {}).get('biosample', {})
        for a in bs.get('attributes', []):
            attrs[a['name'].lower()] = a['value']
    iso = ''
    for k in KEYS:
        if k in attrs and attrs[k]:
            iso = attrs[k]
            break
    rows.append({'genome': g['assembly'], 'species': g['organism'], 'family': '',
                 'isolation_source_raw': iso,
                 'host_raw': attrs.get('host', '') or attrs.get('host scientific name', ''),
                 'geo_raw': attrs.get('geo_loc_name', '') or attrs.get('geo loc name', ''),
                 'n_attrs': len(attrs)})
df = pd.DataFrame(rows)

PLANT = re.compile(r'plant|leaf|leaves|root|rhizosphere|phyllosphere|flower|fruit|seed|stem|soil.*plant|endophyt|tomato|rice|wheat|maize|corn|apple|pear|citrus|sugarcane|potato|tree|grass|herb|vegetable|crop|branch|bark|wood', re.I)
INSECT = re.compile(r'insect|bee|butterfly|moth|beetle|fly\b|flies|termite|ant\b|wasp|cricket|silkworm|dragonfly|gut of|insecta|honey', re.I)
ANIMAL = re.compile(r'human|patient|clinical|blood|feces|faeces|stool|urine|sputum|wound|skin|mouse|rat|pig|chicken|cattle|cow|sheep|goat|dog|cat|animal|gut|intestine|vagina|lung|throat|hospital', re.I)
WATER = re.compile(r'water|seawater|marine|lake|river|pond|aquatic|wastewater|sewage|sediment.*water|estuar|ocean|sea\b|freshwater|hot spring|spring water', re.I)
SOIL = re.compile(r'soil|sediment|mud|compost', re.I)
FOOD = re.compile(r'food|milk|cheese|meat|ferment|wine|beer|juice|dairy|yogurt|sauce|pickl|kimchi', re.I)

def classify(row):
    s = (row['isolation_source_raw'] or '') + ' ' + (row['host_raw'] or '')
    if not s.strip():
        return 'unknown'
    if INSECT.search(s):
        return 'insect_associated'
    if ANIMAL.search(s):
        return 'animal_or_clinical'
    if PLANT.search(s):
        return 'plant_associated'
    if FOOD.search(s):
        return 'food'
    if WATER.search(s):
        return 'aquatic'
    if SOIL.search(s):
        return 'soil_sediment'
    return 'other'

df['source_category'] = df.apply(classify, axis=1)
df.to_csv(os.path.join(W, 'isolation_metadata.tsv'), sep='\t', index=False)
print('genomes:', len(df))
print('with any isolation_source text:', (df['isolation_source_raw'] != '').sum())
print(df['source_category'].value_counts().to_string())
print('\nspecies coverage:', df[df['source_category'] != 'unknown']['species'].nunique(), 'species with category /',
      df['species'].nunique(), 'total species')
print('\nexamples:')
print(df[df['isolation_source_raw'] != ''][['species', 'isolation_source_raw', 'source_category']].head(15).to_string())
