#!/usr/bin/env python3
"""screen36 step 3d: rebuild screen28 window assignments with rebuilt
crtB / crtI profiles and re-run the type classification.

prot_hits variants: original screen28 prot_hits.json with crtB / crtI entries
replaced by hits from the rebuilt profiles' domtbls (same rule as
build_evidence.py: full-sequence E <= 1e-20, best bits per protein+gene).
The 'old' variant (my re-parse of the original profiles) must reproduce
screen28's new_types.tsv exactly -- pipeline validation.
Then classify.py (copied, only its workdir redirected) is run per variant
and the resulting types are compared accession by accession.
"""
import json, os, subprocess, sys, csv

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen36', 'work')
E_CUT = 1e-20

orig = json.load(open(f'{ROOT}/screen28/work/prot_hits.json'))

def parse_domtbl(path):
    hits = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        parts = f[0].split('|')
        if len(parts) < 3:
            continue
        key = f'{parts[0]}|{parts[1]}'
        ev, bits = float(f[6]), float(f[7])
        if ev <= E_CUT and (key not in hits or bits > hits[key]):
            hits[key] = bits
    return hits

variants = {}
for v in ['old', 'arb', 'ver']:
    ph = {k: dict(vv) for k, vv in orig.items()}
    for k in list(ph):
        ph[k].pop('crtB', None)
        ph[k].pop('crtI', None)
    for gene in ['crtB', 'crtI']:
        for key, bits in parse_domtbl(f'{W}/win_{gene}_{v}.domtbl').items():
            ph.setdefault(key, {})[gene] = bits
    ph = {k: vv for k, vv in ph.items() if vv}
    variants[v] = ph
    d = os.path.join(W, f'cls_{v}')
    os.makedirs(d, exist_ok=True)
    json.dump(ph, open(os.path.join(d, 'prot_hits.json'), 'w'))
    # evidence.json copied verbatim (GCF route unchanged: it derives from
    # screen19 protein_matrix, whose crtB/crtI calls are re-examined in
    # step3c; see report for the interaction note)
    subprocess.run(['cp', f'{ROOT}/screen28/work/evidence.json',
                    os.path.join(d, 'evidence.json')], check=True)
    src = open(f'{ROOT}/screen28/work/classify.py').read()
    src = src.replace("W = os.path.join(ROOT, 'screen28', 'work')",
                      f"W = r'{d}'")
    open(os.path.join(d, 'classify.py'), 'w').write(src)
    r = subprocess.run([sys.executable, os.path.join(d, 'classify.py')],
                       capture_output=True, text=True)
    print(f'--- classify[{v}] rc={r.returncode}')
    print(r.stdout.strip()[:600])
    if r.returncode != 0:
        print(r.stderr[-1500:])

def load_types(path):
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            out[row['accession']] = row
    return out

base = load_types(f'{ROOT}/screen28/work/new_types.tsv')
for v in ['old', 'arb', 'ver']:
    new = load_types(os.path.join(W, f'cls_{v}', 'new_types.tsv'))
    diffs = []
    for acc, r0 in base.items():
        r1 = new.get(acc)
        if r1 is None or r1['new_type'] != r0['new_type'] or r1['window_genes'] != r0['window_genes']:
            diffs.append((acc, r0['species'], r0['set'], r0['method'],
                          r0['window_genes'], r0['new_type'],
                          r1['window_genes'] if r1 else None,
                          r1['new_type'] if r1 else None))
    print(f'== {v}: accessions compared={len(base)} type/window-gene diffs={len(diffs)}')
    for d in diffs:
        print('   ', d)
    json.dump(diffs, open(f'{W}/window_diffs_{v}.json', 'w'), indent=1, ensure_ascii=False)
