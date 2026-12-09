#!/usr/bin/env python3
"""screen10 Tier 2 (fast rewrite): crtX CDS vs its own genome for the 247
F2 reference genomes. Codon counting with numpy byte arrays."""
import os, glob, json
import numpy as np
import pandas as pd
from Bio import SeqIO

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen10', 'work')
CODONS = [a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG']
CODON_IDX = {c: i for i, c in enumerate(CODONS)}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
AA_OF = dict(zip(CODONS, aas))
SYN = {}
for c, a in AA_OF.items():
    if a != '*':
        SYN.setdefault(a, []).append(c)

def codon_counts(seqs):
    """Return (64,) codon count array using numpy."""
    total = np.zeros(64, dtype=np.int64)
    for s in seqs:
        b = s.upper().encode()
        n = (len(b) // 3) * 3
        if n == 0:
            continue
        arr = np.frombuffer(b[:n], dtype=np.uint8).reshape(-1, 3)
        # map bases T=0,C=1,A=2,G=3 to codon index in TCAG order
        lut = np.full(256, -1, dtype=np.int64)
        for i, ch in enumerate('TCAG'):
            lut[ord(ch)] = i
        idx = lut[arr]
        if (idx < 0).any():
            ok = (idx >= 0).all(axis=1)
            idx = idx[ok]
        code = idx[:, 0] * 16 + idx[:, 1] * 4 + idx[:, 2]
        total += np.bincount(code, minlength=64)
    return total

def metrics_from_counts(cnt):
    gc = 0; n = 0; gc3 = 0; n3 = 0
    for i, c in enumerate(CODONS):
        k = cnt[i]
        if k:
            gc += k * (c.count('G') + c.count('C'))
            n += 3 * k
            gc3 += k * (1 if c[2] in 'GC' else 0)
            n3 += k
    if n3 == 0:
        return None
    d = dict(zip(CODONS, cnt))
    rscu = {}
    for a, cs in SYN.items():
        tot = sum(d[c] for c in cs)
        for c in cs:
            rscu[c] = (d[c] * len(cs) / tot) if tot else 0.0
    return {'gc': gc / n, 'gc3s': gc3 / n3, 'rscu': rscu}


def read_fasta_seqs(path):
    seqs = []
    cur = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if cur:
                    seqs.append(''.join(cur))
                cur = []
            else:
                cur.append(line.strip())
    if cur:
        seqs.append(''.join(cur))
    return seqs

crtx = {}
for rec in SeqIO.parse(os.path.join(ROOT, 'shared', 'crtx_cds.fna'), 'fasta'):
    crtx[rec.id] = str(rec.seq)
lm = pd.read_csv(os.path.join(ROOT, 'shared', 'locus_metadata.tsv'), sep='\t', dtype=str)
acc2asm = dict(zip(lm['accession'], lm['assembly']))

rows = []
files = sorted(glob.glob(os.path.join(W, 'genomes', 'cds_all', 'ncbi_dataset', 'data', '*', 'cds_from_genomic.fna')))
print('genome CDS files:', len(files), flush=True)
for f in files:
    gcf = f.split('/')[-2]
    seqs = read_fasta_seqs(f)
    gm = metrics_from_counts(codon_counts(seqs))
    if gm is None:
        continue
    for a, g in acc2asm.items():
        if g == gcf and a in crtx:
            xm = metrics_from_counts(codon_counts([crtx[a]]))
            if xm is None:
                continue
            shared = [c for c in CODONS if AA_OF[c] != '*']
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
lm2 = lm.set_index('accession')
out2 = out.copy()
out2['species'] = out2['accession'].map(lm2['species'])
out2['locus_type'] = out2['accession'].map(lm2['locus_type'])
print('\noutliers (|dGC|>0.05 or RSCU corr<0.5):', len(out2))
print(out2[['accession', 'species', 'locus_type', 'd_gc', 'd_gc3s', 'rscu_corr_genome']].round(3).to_string())
json.dump({'n': len(df), 'median_d_gc': float(df['d_gc'].median()),
           'median_rscu_corr': float(df['rscu_corr_genome'].median()),
           'n_outliers': len(out2)}, open(os.path.join(W, 'tier2_summary.json'), 'w'), indent=1)
