#!/usr/bin/env python3
"""Build screen19 target table: 399 ledger-confirmed + beta16, with assembly anchors."""
import csv, json

led = {}
with open('../../screen4/台帳_v1.0_種レベル.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['verdict_v1.0'] == '確実':
            led[r['accession']] = r
loc = {}
with open('../../shared/locus_metadata.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        loc[r['accession']] = r
retry = {}
for r in json.load(open('../../screen14/work/retry22_results.json')):
    if r.get('retry_status') == 'ok':
        d = r['retry_detail']
        retry[r['accession']] = {'gcf': d.get('ipg_assembly'), 'nuc_acc': d.get('nuc_acc'),
                                 'mapped_protein': d.get('ipg_protein')}

rows = []
for acc, r in sorted(led.items(), key=lambda kv: kv[1]['species']):
    L = loc.get(acc, {})
    gcf = L.get('assembly') or ''
    nuc = L.get('nuc_acc') or ''
    mp = L.get('mapped_protein') or ''
    src = 'f2' if gcf else ''
    if not gcf and acc in retry:
        gcf = retry[acc]['gcf'] or ''
        nuc = retry[acc]['nuc_acc'] or nuc
        mp = retry[acc]['mapped_protein'] or mp
        src = 'screen14_ipg' if gcf else src
    rows.append({'set': 'main', 'accession': acc, 'species': r['species'],
                 'taxon_group': r['taxon_group'], 'family': r['family'], 'genus': r['genus'],
                 'ledger_bits': r['hmm_bits'], 'f2_status': L.get('f2_status', ''),
                 'mapped_protein': mp, 'nuc_acc': nuc, 'gcf': gcf, 'gcf_source': src})
with open('../../screen5/work_beta/beta16_full.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        rows.append({'set': 'beta', 'accession': r['protein'], 'species': r['organism'],
                     'taxon_group': 'Betaproteobacteria', 'family': 'Oxalobacteraceae',
                     'genus': r['organism'].split()[0], 'ledger_bits': r['hmm_bits'],
                     'f2_status': '', 'mapped_protein': r['protein'], 'nuc_acc': '',
                     'gcf': r['gcf'], 'gcf_source': 'screen5'})
json.dump(rows, open('targets.json', 'w'), indent=1, ensure_ascii=False)
from collections import Counter
print(Counter((r['set'], bool(r['gcf'])) for r in rows))
print('need resolve (nuc_acc):', sum(1 for r in rows if not r['gcf'] and r['nuc_acc']))
print('need resolve (no anchor):', [r['accession'] for r in rows if not r['gcf'] and not r['nuc_acc']])
print('unique GCF so far:', len(set(r['gcf'] for r in rows if r['gcf'])))
