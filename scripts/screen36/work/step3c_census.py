#!/usr/bin/env python3
"""screen36 step 3c: census rescoring comparison (screen19 main+beta sets).

For each species row with a proteome (407), extract the best hit (bits,
target protein) of old / arb / ver profiles from the concatenated search.
Sanity: old-profile best bits must reproduce protein_matrix bits.
Impact: apply screen19 protein-tier rules with the ORIGINAL cutoffs
(crtB >=500, crtI >=953 -> P-tier by score; >=150 bits -> locus-tier (PD)
candidate) and list every species whose tier or best-hit protein changes.
Final published statuses (final_matrix) are the reference; a tier change by
score does not automatically change the published call (PD/D rescues), so
each flagged case is annotated with its final status.
"""
import json, os, csv, sys

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen36', 'work')
GENE = sys.argv[1]           # crtB or crtI
CUTOFF = {'crtB': 500, 'crtI': 953}[GENE]

pm = {r['accession']: r for r in json.load(open(f'{ROOT}/screen19/work/protein_matrix.json'))}
fm = {r['accession']: r for r in json.load(open(f'{ROOT}/screen19/work/final_matrix.json'))}

def best_per_genome(tbl):
    best = {}
    for line in open(tbl):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        tgt = f[0]                       # ROWACC|orig header token(s)
        rowacc, _, prot = tgt.partition('|')
        ev, bits = float(f[4]), float(f[5])
        if rowacc not in best or bits > best[rowacc][1]:
            best[rowacc] = (prot, bits, ev)
    return best

res = {v: best_per_genome(f'{W}/census_{GENE}_{v}.tbl') for v in ['old', 'arb', 'ver']}

# sanity: old vs protein_matrix
mismatch = []
for acc, (prot, bits, ev) in res['old'].items():
    mb = pm[acc][f'{GENE}_bits']
    if mb is None or abs(mb - bits) > 0.15:
        mismatch.append((acc, pm[acc]['species'], mb, bits))
print(f"[{GENE}] old-profile reproduction: {len(res['old'])} genomes with hits; "
      f"bits mismatch vs protein_matrix: {len(mismatch)}")
for m in mismatch[:10]:
    print('   mismatch:', m)

def tier(bits):
    if bits is None:
        return 'none'
    if bits >= CUTOFF:
        return 'P-score'
    if bits >= 150:
        return 'PD-range'
    return 'below150'

rows_out = []
changes = {v: [] for v in ['arb', 'ver']}
for acc, r in pm.items():
    if acc not in res['old'] and acc not in res['arb'] and acc not in res['ver']:
        continue
    o = res['old'].get(acc)
    entry = {'accession': acc, 'species': r['species'], 'set': r['set'],
             'final_status': fm[acc][f'{GENE}_status'],
             'old_bits': o[1] if o else None, 'old_prot': o[0] if o else ''}
    for v in ['arb', 'ver']:
        n = res[v].get(acc)
        entry[f'{v}_bits'] = n[1] if n else None
        entry[f'{v}_prot'] = n[0] if n else ''
        t_old, t_new = tier(o[1] if o else None), tier(n[1] if n else None)
        prot_changed = (o[0] if o else '') != (n[0] if n else '')
        if t_old != t_new or prot_changed:
            changes[v].append((acc, r['species'], r['set'], fm[acc][f'{GENE}_status'],
                               o[1] if o else None, n[1] if n else None,
                               t_old, t_new, prot_changed,
                               o[0] if o else '', n[0] if n else ''))
    rows_out.append(entry)

for v in ['arb', 'ver']:
    print(f"[{GENE}] {v}: tier/protein changes: {len(changes[v])}")
    for c in changes[v]:
        print('   ', c)

with open(f'{W}/census_compare_{GENE}.tsv', 'w', newline='') as fh:
    wtr = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()), delimiter='\t')
    wtr.writeheader(); wtr.writerows(rows_out)
with open(f'{W}/census_changes_{GENE}.json', 'w') as fh:
    json.dump({'mismatch_old': mismatch, 'changes': changes}, fh, indent=1, ensure_ascii=False)
print(f'wrote census_compare_{GENE}.tsv / census_changes_{GENE}.json')
