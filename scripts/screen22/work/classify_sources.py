#!/usr/bin/env python3
"""screen22 step 1: reclassify BioSample isolation-source text of the 191
primary-frame GTDB species (from screen13) into
animal / plant / soil / aquatic / other / unknown, with explicit rules.

Input text = BioSample 'isolation_source' + 'host' concatenated (screen13).
The literal values 'missing' / 'not applicable' are BioSample filler for
unrecorded attributes and are stripped before classification.

Rule order (first match wins), designed so that the *substrate organism*
beats the *surrounding matrix*:
  0. empty after filler stripping            -> unknown
  1. human clinical / feces / body sites      -> animal
  2. food & food-production matrices          -> other (food)
  3. animal hosts (vertebrate & invertebrate,
     incl. nematode / insect symbiont hosts)  -> animal
  4. aquatic qualifiers on sediments/waters   -> aquatic
  5. plant organs / rhizosphere / phyllosphere /
     plant host names                         -> plant
  6. waters (fresh/marine/drinking/saline)    -> aquatic
  7. soil / sediment / compost                -> soil
  8. anything else with real content          -> other
Manual overrides for individually inspected cases are in OVERRIDES and are
flagged in the output.
"""
import os, re, json
import pandas as pd

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W13 = os.path.join(ROOT, 'screen13', 'work')
W = os.path.join(ROOT, 'screen22', 'work')
os.makedirs(W, exist_ok=True)

FILLER = re.compile(r'\b(missing|not applicable|n/?a|not collected|unknown)\b', re.I)

HUMAN_CLIN = re.compile(
    r'homo sapiens|human|patient|clinical|blood|urine|sputum|feces|faeces|'
    r'fecal|stool|gut|abscess|biopsy|wound|lesion', re.I)
FOOD = re.compile(
    r'\bmilk\b|cheese|kimchi|\bmeat\b|fruit powder|parenteral|food|dairy|'
    r'powder production', re.I)
ANIMAL_HOST = re.compile(
    r'heterorhabditis|nematode|tenebrio|mealworm|acromyrmex|gallus|'
    r'spheniscus|rabbit|pika|\bfish|maccullochella|cow\b|pig\b|chicken|'
    r'insect|symbiont|skin\b|tibia|bone\b|muscle', re.I)
AQUATIC_CTX = re.compile(
    r'marine|sea\b|lake|ocean|salt lake|saltern|saline|estuar', re.I)
PLANT = re.compile(
    r'plant|leaf|leaves|rhizosph|phyllosphere|root|seed|flower|nectar|'
    r'stem|tree|orchard|diseased|crop|fruit\b', re.I)
# plant host Latin names seen in the frame (host attribute)
PLANT_HOST = re.compile(
    r'prunus|oryza|triticum|zea\b|solanum|malus|pyrus|glycine|brassica|'
    r'cucumis|allium|vitis|nicotiana|arabidopsis|gossypium|quercus|'
    r'eucalyptus|epipactis|metrosideros|avicennia|zamia|petasites|'
    r'medicago|paspalum|dracaena|citrus|oak\b', re.I)
WATER = re.compile(r'water|freshwater|pond|river|wastewater|sewage|spring', re.I)
SOIL = re.compile(r'soil|sediment|compost|mud', re.I)

# individually inspected overrides: gtdb_species -> (category, reason)
OVERRIDES = {
    # plant hosts written only as Latin/common names missed by keywords
    'Duffyella gerundensis': ('plant', 'host is Lolium perenne (ryegrass)'),
    'Aquipseudomonas cannabina': ('plant', 'source is Japanese radish'),
    'Chryseomonas rhizoryzae': ('plant', 'source is rice'),
    'Enterobacter barmai': ('plant', 'source is bamboo'),
    'Aquipseudomonas sp051132205': ('plant', 'host is Retama monosperma (shrub)'),
    'Aquipseudomonas boreofloridensis': ('plant', 'host is Citrullus lanatus (watermelon)'),
    'Pantoea cypripedii': ('plant', 'host is an orchid'),
    'Mixta alhagi': ('plant', 'host is Alhagi sparsifolia (shrub)'),
    'Vreelandella populi': ('plant', 'host is Populus euphratica (poplar)'),
    'Erwinia oleae': ('plant', 'olive knot (plant disease)'),
    'Salinicola aestuarinus': ('plant', 'host is Atriplex portulacoides (saltbush)'),
    'Phytohalomonas tamaricis': ('plant', 'host is Tamarix ramosissima'),
    'Pantoea phytobeneficialis': ('plant', 'host is Mimosa scabrella'),
    # animal hosts missed by keywords
    'Pantoea communis': ('animal', 'Atta (leafcutter ant) fungus garden'),
    'Chimaeribacter arupi': ('animal', 'associated with Drosophila'),
    'Aquipseudomonas typographi': ('animal', 'host is Ips typographus (bark beetle)'),
    'Aquipseudomonas bohemica': ('animal', 'host is a bark beetle'),
    'Vreelandella zhanjiangensis': ('animal', 'host is Hemicentrotus pulcherrimus (sea urchin)'),
    # corrections
    'Pantoea deleyi': ('other', 'mushroom = fungal fruiting body, not plant'),
    'Microbulbifer sp048323715': ('aquatic', 'shoal deposit = shallow-water sediment'),
}


def classify(txt):
    raw = ('' if txt is None or (isinstance(txt, float) and pd.isna(txt)) else str(txt)).strip()
    t = FILLER.sub(' ', raw).strip(' ,;')
    t = re.sub(r'\s+', ' ', t)
    if not t:
        return 'unknown', 'empty after filler removal'
    if HUMAN_CLIN.search(t):
        return 'animal', 'human clinical/feces/body-site keyword'
    if FOOD.search(t):
        return 'other', 'food matrix'
    if ANIMAL_HOST.search(t):
        return 'animal', 'animal host keyword'
    if AQUATIC_CTX.search(t) and (SOIL.search(t) or WATER.search(t) or
                                  'saltern' in t.lower() or 'saline' in t.lower()):
        return 'aquatic', 'aquatic-qualified sediment/water'
    if PLANT.search(t) or PLANT_HOST.search(t):
        return 'plant', 'plant organ/host keyword'
    if WATER.search(t) or AQUATIC_CTX.search(t):
        return 'aquatic', 'water keyword'
    if SOIL.search(t):
        return 'soil', 'soil/sediment keyword'
    if t.lower() in ('environmental',):
        return 'unknown', "bare 'environmental' (no habitat stated)"
    return 'other', 'content present but outside defined categories'


def main():
    fs = pd.read_csv(os.path.join(W13, 'frame_species_source.tsv'), sep='\t')
    out = []
    for _, r in fs.iterrows():
        cat, why = classify(r['isolation_text'])
        note = ''
        if r['gtdb_species'] in OVERRIDES:
            cat, note = OVERRIDES[r['gtdb_species']]
            why = 'manual override: ' + note
        out.append({'gtdb_species': r['gtdb_species'], 'gcf': r['gcf'],
                    'isolation_text': r['isolation_text'],
                    'old_category': r['category'], 'new_category': cat,
                    'rule': why, 'crtx_present': int(r['crtx_present'])})
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(W, 'reclassification_draft.tsv'), sep='\t', index=False)
    print(df['new_category'].value_counts().to_string())
    for cat in ['animal', 'plant', 'soil', 'aquatic', 'other', 'unknown']:
        sub = df[df.new_category == cat]
        print(f'\n===== {cat} ({len(sub)}) =====')
        for _, r in sub.iterrows():
            print(f"  [{r.crtx_present}] {r.gtdb_species} :: {r.isolation_text!r} :: {r.rule}")


if __name__ == '__main__':
    main()
