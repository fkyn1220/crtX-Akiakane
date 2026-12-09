#!/usr/bin/env python3
"""Parse fetched plasmid GenBank records: length, GC, whole-plasmid mobility
gene scan, plasmid name, copy-number mentions. Also crtX GC vs plasmid GC."""
import json, re, glob, os, csv

sets = json.load(open('sets.json'))
nb = json.load(open('../../screen2/work/neighborhoods.json'))

# crtX CDS sequences -> GC
cds = {}
name = None
for line in open('../../shared/crtx_cds.fna'):
    if line.startswith('>'):
        name = line[1:].split()[0]; cds[name] = []
    elif name:
        cds[name].append(line.strip())
cds = {k: ''.join(v) for k, v in cds.items()}

def gc(s):
    s = s.upper()
    return (s.count('G') + s.count('C')) / max(len(s), 1)

CATS = {
    'transposase/IS': re.compile(r'transposase|insertion sequence|transposon', re.I),
    'integrase/recombinase': re.compile(r'integrase|recombinase|resolvase|invertase', re.I),
    'conjugation/tra/trb': re.compile(r'conjugat|\btra[A-Z]\b|\btrb[A-Z]\b|type IV secretion|pilus|relaxase', re.I),
    'mob': re.compile(r'\bmob[A-Z]\b|mobilization', re.I),
    'replication/rep': re.compile(r'\brep[A-Z]?\b|replication initiation|plasmid.*replication|partition|\bpar[AB]\b', re.I),
}

results = {}
for prot in sets['PLAS']:
    nuc = nb[prot]['coded_by']['nuc_acc']
    path = f'plasmids/{nuc}.gb'
    rec = {'prot': prot, 'species': nb[prot]['species'], 'nuc_acc': nuc}
    if not os.path.exists(path):
        rec['error'] = 'fetch failed'
        results[prot] = rec
        continue
    txt = open(path).read()
    m = re.search(r'LOCUS\s+\S+\s+(\d+)\s+bp', txt)
    rec['length_bp'] = int(m.group(1)) if m else None
    m = re.search(r'/plasmid="([^"]+)"', txt)
    rec['plasmid_name'] = m.group(1) if m else None
    m = re.search(r'ORIGIN(.*?)//', txt, re.S)
    seq = re.sub(r'[^acgtACGT]', '', m.group(1)) if m else ''
    rec['seq_len_check'] = len(seq)
    rec['plasmid_gc'] = round(gc(seq), 4) if seq else None
    rec['crtx_gc'] = round(gc(cds[prot]), 4) if prot in cds else None
    # whole-record product scan
    products = re.findall(r'/product="([^"]+)"', txt)
    genes = re.findall(r'/gene="([^"]+)"', txt)
    rec['n_cds'] = len(products)
    hits = {}
    for c, pat in CATS.items():
        h = [p for p in products if pat.search(p)] + [g for g in genes if pat.search(g)]
        hits[c] = len(h)
    rec['mobility_whole_plasmid'] = hits
    # copy number mentions
    cm = re.findall(r'[^\n]*copy[^\n]*', txt, re.I)
    rec['copy_mentions'] = [c.strip()[:120] for c in cm if 'copy' in c.lower()][:5]
    results[prot] = rec

with open('plasmid_records.json', 'w') as f:
    json.dump(results, f, indent=1, ensure_ascii=False)
for prot, r in results.items():
    print(prot, r.get('species'), r.get('nuc_acc'), 'len=', r.get('length_bp'),
          'plasmid=', r.get('plasmid_name'), 'GC=', r.get('plasmid_gc'), 'crtX_GC=', r.get('crtx_gc'),
          'mob=', r.get('mobility_whole_plasmid'), 'err=', r.get('error'))
