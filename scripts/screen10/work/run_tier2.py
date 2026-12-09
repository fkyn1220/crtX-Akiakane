#!/usr/bin/env python3
"""screen10 Tier 2: crtX CDS vs its own genome (247 F2 reference genomes).
Per genome: genome-wide CDS GC / GC3s / RSCU from all CDS; crtX metrics
from F2 CDS matched by assembly accession. Outlier = crtX deviating from
genome background (recent-transfer signature)."""
import os, glob, json
import numpy as np
import pandas as pd
from Bio import SeqIO
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen10', 'work')
CODONS = [a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG']
AA_OF = {}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, c in enumerate(CODONS):
    AA_OF[c] = aas[i]
SYN = {}
for c, a in AA_OF.items():
    if a != '*':
        SYN.setdefault(a, []).append(c)

def metrics(seqs):
    cnt = Counter()
    gc = gc3 = n = n3 = 0
    for s in seqs:
        s = s.upper()
        for i in range(0, len(s) - 2, 3):
            cod = s[i:i + 3]
            if len(cod) == 3 and cod in AA_OF and 'N' not in cod:
                cnt[cod] += 1
                gc += cod.count('G') + cod.count('C')
                n += 3
                gc3 += 1 if cod[2] in 'GC' else 0
                n3 += 1
    if n3 == 0:
        return None
    rscu = {}
    for a, cs in SYN.items():
        tot = sum(cnt[c] for c in cs)
        for c in cs:
            rscu[c] = (cnt[c] * len(cs) / tot) if tot else 0.0
    return {'gc': gc / n, 'gc3s': gc3 / n3, 'rscu': rscu, 'n_codons': n3}

# crtX CDS by accession
crtx = {}
for rec in SeqIO.parse(os.path.join(ROOT, 'shared', 'crtx_cds.fna'), 'fasta'):
    crtx[rec.id] = str(rec.seq)
lm = pd.read_csv(os.path.join(ROOT, 'shared', 'locus_metadata.tsv'), sep='\t', dtype=str)
acc2asm = dict(zip(lm['accession'], lm['assembly']))

rows = []
files = glob.glob(os.path.join(W, 'genomes', 'cds_all', 'ncbi_dataset', 'data', '*', 'cds_from_genomic.fna'))
print('genome CDS files:', len(files))
for f in files:
    gcf = f.split('/')[-2]
    seqs = [str(r.seq) for r in SeqIO.parse(f, 'fasta')]
    gm = metrics(seqs)
    if gm is None:
        continue
    accs = [a for a, g in acc2asm.items() if g == gcf and a in crtx]
    for a in accs:
        xm = metrics([crtx[a]])
        if xm is None:
            continue
        shared = [c for c in CODONS if c in gm['rscu'] and c in xm['rscu']]
        xv = np.array([xm['rscu'][c] for c in shared])
        gv = np.array([gm['rscu'][c] for c in shared])
        corr = float(np.corrcoef(xv, gv)[0, 1]) if xv.std() and gv.std() else np.nan
        dist = float(np.sqrt(((xv - gv) ** 2).sum()))
        rows.append({'accession': a, 'assembly': gcf,
                     'crtx_gc': xm['gc'], 'genome_gc': gm['gc'], 'd_gc': xm['gc'] - gm['gc'],
                     'crtx_gc3s': xm['gc3s'], 'genome_gc3s': gm['gc3s'],
                     'd_gc3s': xm['gc3s'] - gm['gc3s'],
                     'rscu_corr_genome': corr, 'rscu_dist_genome': dist})
df = pd.DataFrame(rows)
df.to_csv(os.path.join(W, 'tier2_crtx_vs_genome.tsv'), sep='\t', index=False)
print('matched crtX accessions:', len(df))
print(df[['d_gc', 'd_gc3s', 'rscu_corr_genome']].describe().round(4).to_string())
out = df[(df['d_gc'].abs() > 0.05) | (df['rscu_corr_genome'] < 0.5)]
print('\noutliers (|dGC|>0.05 or RSCU corr<0.5):', len(out))
lm2 = lm.set_index('accession')
out2 = out.copy()
out2['species'] = out2['accession'].map(lm2['species'])
out2['locus_type'] = out2['accession'].map(lm2['locus_type'])
print(out2[['accession', 'species', 'locus_type', 'd_gc', 'd_gc3s', 'rscu_corr_genome']].round(3).to_string())
json.dump({'n': len(df), 'median_d_gc': float(df['d_gc'].median()),
           'median_rscu_corr': float(df['rscu_corr_genome'].median()),
           'n_outliers': len(out)}, open(os.path.join(W, 'tier2_summary.json'), 'w'), indent=1)
