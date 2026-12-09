#!/usr/bin/env python3
"""Phase C additional cohort (beta-proteobacteria): primary analysis of the
16 confirmed-domain hits from screen5 preliminary survey.
Distribution (taxonomy), cluster context from genomic gbff, basic stats,
and phylogenetic placement vs F3 representatives. Kept fully separate
from ledger v1.0."""
import os, json, subprocess, sys
import pandas as pd
from Bio import SeqIO

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen5', 'work_beta')
os.makedirs(W, exist_ok=True)
S5 = os.path.join(ROOT, 'screen5', 'work')

hits = json.load(open(os.path.join(S5, 'prelim_28216_eval.json')))
hits = [h for h in hits if h['hmm_bits'] >= 500]
print('beta confirmed hits:', len(hits))
for h in hits:
    h['gcf'], h['protein'] = h['accession'].split('|')

# organism names from the sub-sample reference list
ref = json.load(open(os.path.join(S5, 'ref_28216_sub.json')))
org = {}
def walk(o):
    if isinstance(o, dict):
        acc = o.get('accession') or o.get('assemblyAccession')
        name = (o.get('organism') or {}).get('organismName') if isinstance(o.get('organism'), dict) else o.get('organismName')
        if acc and name:
            org[acc] = name
        for v in o.values():
            walk(v)
    elif isinstance(o, list):
        for v in o:
            walk(v)
walk(ref)
for h in hits:
    h['organism'] = org.get(h['gcf'], '')
print('organisms resolved:', sum(1 for h in hits if h['organism']), '/', len(hits))

pd.DataFrame(hits).drop(columns=['seq']).to_csv(os.path.join(W, 'beta16_table.tsv'), sep='\t', index=False)
with open(os.path.join(W, 'beta16.faa'), 'w') as fh:
    for h in hits:
        fh.write(f">{h['protein']}|{h['gcf']}\n{h['seq']}\n")

# download gbff for the 16 assemblies
gcfs = sorted({h['gcf'] for h in hits})
with open(os.path.join(W, 'gcf_list.txt'), 'w') as fh:
    fh.write('\n'.join(gcfs))
pkg = os.path.join(W, 'gbff_package.zip')
if not os.path.exists(pkg):
    subprocess.run([os.path.expanduser('~/tools/datasets'), 'download', 'genome', 'accession',
                    '--inputfile', os.path.join(W, 'gcf_list.txt'), '--include', 'gbff',
                    '--filename', pkg], check=True, capture_output=True, text=True)
    print('downloaded gbff package')
subprocess.run(['unzip', '-o', '-q', pkg, '-d', os.path.join(W, 'pkg')], check=True)

import glob
gbffs = glob.glob(os.path.join(W, 'pkg', 'ncbi_dataset', 'data', '*', '*.gbff'))
print('gbff files:', len(gbffs))

CRT = {'crtE', 'crtB', 'crtI', 'crtY', 'crtZ', 'crtW', 'crtX', 'crtP', 'crtQ', 'crtO',
       'crtM', 'crtN', 'crtC', 'crtD', 'crtF', 'crtA', 'crtU', 'idi', 'fni'}
rows = []
for h in hits:
    cand = [g for g in gbffs if h['gcf'] in g]
    ctx = {'protein': h['protein'], 'gcf': h['gcf'], 'organism': h['organism'],
           'context_class': 'unresolved', 'neighbors': '', 'plasmid': ''}
    if cand:
        for rec in SeqIO.parse(cand[0], 'genbank'):
            cds = [f for f in rec.features if f.type == 'CDS']
            idx = None
            for i, f in enumerate(cds):
                pid = (f.qualifiers.get('protein_id') or [''])[0]
                if pid == h['protein'] or pid.split('.')[0] == h['protein'].split('.')[0]:
                    idx = i
                    break
            if idx is None:
                continue
            lo, hi = max(0, idx - 10), min(len(cds), idx + 11)
            names = []
            near_crt = []
            for j in range(lo, hi):
                f = cds[j]
                gene = (f.qualifiers.get('gene') or [''])[0]
                prod = (f.qualifiers.get('product') or [''])[0]
                tag = gene if gene else ''
                if j == idx:
                    names.append('crtX*')
                else:
                    names.append(tag if tag else '.')
                if j != idx and abs(j - idx) <= 6 and (gene in CRT):
                    near_crt.append(gene)
            ctx['neighbors'] = ' '.join(names)
            ctx['plasmid'] = 'plasmid' if 'plasmid' in rec.description.lower() else ''
            if any(g in near_crt for g in ('crtB', 'crtI', 'crtY', 'crtE', 'crtZ')):
                ctx['context_class'] = 'C40_cluster'
            elif near_crt:
                ctx['context_class'] = 'crt_nearby_only'
            else:
                ctx['context_class'] = 'no_crt_within_6CDS'
            break
    rows.append(ctx)
ctxdf = pd.DataFrame(rows)
ctxdf.to_csv(os.path.join(W, 'beta16_context.tsv'), sep='\t', index=False)
print(ctxdf['context_class'].value_counts().to_dict())
merged = pd.DataFrame(hits).drop(columns=['seq']).merge(ctxdf, on=['protein', 'gcf', 'organism'], how='left')
merged.to_csv(os.path.join(W, 'beta16_full.tsv'), sep='\t', index=False)
print(merged[['organism', 'hmm_bits', 'id_aki', 'length', 'motifs', 'context_class']].to_string())
