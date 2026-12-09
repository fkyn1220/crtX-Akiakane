#!/usr/bin/env python3
"""screen10 tier 1: DNA-level metrics for crtX CDS (F2, 554 loci) and
same-window control genes (crtB, crtI, crtE, crtY, crtZ and all window CDS)
extracted from the frozen GenBank windows. No new data acquisition."""
import os, glob, json
import numpy as np
import pandas as pd
from Bio import SeqIO
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen10', 'work')
os.makedirs(W, exist_ok=True)
SHARED = os.path.join(ROOT, 'shared')

CODON_TABLE = {}
_bases = 'TCAG'
_aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, b1 in enumerate(_bases):
    for j, b2 in enumerate(_bases):
        for k, b3 in enumerate(_bases):
            CODON_TABLE[b1 + b2 + b3] = _aas[i * 16 + j * 4 + k]
FAMILIES = defaultdict(list)
for cod, aa in CODON_TABLE.items():
    if aa != '*':
        FAMILIES[aa].append(cod)
SYN_THIRD = [c for aa, cs in FAMILIES.items() if len(cs) > 1 for c in cs]

def metrics(seq):
    seq = seq.upper()
    n = len(seq) // 3
    codons = [seq[i * 3:i * 3 + 3] for i in range(n)]
    counts = Counter(c for c in codons if c in CODON_TABLE and CODON_TABLE[c] != '*')
    total = sum(counts.values())
    if total < 50:
        return None
    gc = sum(1 for ch in seq[:total * 3] if ch in 'GC') / (total * 3)
    gcpos = []
    for pos in range(3):
        s = [codons[i][pos] for i in range(total) if codons[i] in CODON_TABLE]
        gcpos.append(np.mean([1.0 if ch in 'GC' else 0.0 for ch in s]))
    gc3s_num = gc3s_den = 0
    for c, cnt in counts.items():
        if c in SYN_THIRD:
            gc3s_den += cnt
            if c[2] in 'GC':
                gc3s_num += cnt
    gc3s = gc3s_num / gc3s_den if gc3s_den else np.nan
    # RSCU
    rscu = {}
    for aa, cs in FAMILIES.items():
        tot = sum(counts.get(c, 0) for c in cs)
        for c in cs:
            rscu[c] = (counts.get(c, 0) * len(cs) / tot) if tot else 0.0
    # ENC (Wright 1991)
    def Fbar(k):
        vals = []
        for aa, cs in FAMILIES.items():
            if len(cs) != k:
                continue
            nn = sum(counts.get(c, 0) for c in cs)
            if nn > 1:
                p2 = sum((counts.get(c, 0) / nn) ** 2 for c in cs)
                vals.append((nn * p2 - 1) / (nn - 1))
        return np.mean(vals) if vals else np.nan
    f2, f3, f4, f6 = Fbar(2), Fbar(3), Fbar(4), Fbar(6)
    enc = 2 + 9 / f2 + 1 / f3 + 5 / f4 + 3 / f6 if all(np.isfinite([f2, f3, f4, f6])) else np.nan
    return {'n_codons': total, 'gc': gc, 'gc1': gcpos[0], 'gc2': gcpos[1], 'gc3': gcpos[2],
            'gc3s': gc3s, 'enc': enc, 'rscu': rscu, 'counts': dict(counts)}

def rscu_vec(rscu):
    return np.array([rscu.get(c, 0.0) for c in sorted(SYN_THIRD)])

# --- crtX CDS from F2 ---
crtx = {}
for rec in SeqIO.parse(os.path.join(SHARED, 'crtx_cds.fna'), 'fasta'):
    crtx[rec.id] = str(rec.seq)
print('crtX CDS:', len(crtx))

rows = []
win_bg = {}   # accession -> mean RSCU vector of non-crt window CDS
ctrl = {}     # accession -> {gene: metrics}
for path in glob.glob(os.path.join(SHARED, 'work', 'raw_windows', '*.gb')):
    acc = os.path.basename(path)[:-3]
    rec = SeqIO.read(path, 'genbank')
    seq = str(rec.seq)
    cds_feats = [f for f in rec.features if f.type == 'CDS']
    bg_rscus = []
    genes_here = {}
    for f in cds_feats:
        gene = (f.qualifiers.get('gene') or [''])[0].lower()
        pid = (f.qualifiers.get('protein_id') or [''])[0]
        dna = str(f.extract(rec.seq))
        if len(dna) % 3 or len(dna) < 150:
            continue
        m = metrics(dna)
        if m is None:
            continue
        if gene in ('crtb', 'crti', 'crte', 'crty', 'crtz') and gene not in genes_here:
            genes_here[gene] = m
        if gene not in ('crtx', 'crtb', 'crti', 'crte', 'crty', 'crtz', 'crtw'):
            bg_rscus.append(rscu_vec(m['rscu']))
    if bg_rscus:
        win_bg[acc] = np.mean(bg_rscus, axis=0)
    ctrl[acc] = genes_here
print('windows parsed:', len(ctrl))

for acc, dna in crtx.items():
    m = metrics(dna)
    if m is None:
        continue
    row = {'accession': acc, 'n_codons': m['n_codons'], 'gc': m['gc'], 'gc1': m['gc1'],
           'gc2': m['gc2'], 'gc3': m['gc3'], 'gc3s': m['gc3s'], 'enc': m['enc']}
    v = rscu_vec(m['rscu'])
    if acc in win_bg:
        bg = win_bg[acc]
        row['rscu_corr_window_bg'] = float(np.corrcoef(v, bg)[0, 1])
        row['rscu_dist_window_bg'] = float(np.sqrt(np.mean((v - bg) ** 2)))
    for g in ('crtb', 'crti', 'crte', 'crty', 'crtz'):
        if g in ctrl.get(acc, {}):
            gm = ctrl[acc][g]
            row[f'{g}_gc'] = gm['gc']
            row[f'{g}_gc3s'] = gm['gc3s']
            row[f'{g}_enc'] = gm['enc']
            gv = rscu_vec(gm['rscu'])
            row[f'rscu_corr_{g}'] = float(np.corrcoef(v, gv)[0, 1])
    rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(os.path.join(W, 'crtx_dna_metrics.tsv'), sep='\t', index=False)
print('crtX metrics rows:', len(df))
print(df[['gc', 'gc3s', 'enc', 'rscu_corr_window_bg']].describe().loc[['mean', '50%', 'min', 'max']].to_string())

# join annotations
loc = pd.read_csv(os.path.join(ROOT, 'screen8', 'work', 'locus_table.tsv'), sep='\t', dtype=str)
sub = pd.read_csv(os.path.join(ROOT, 'screen6', 'work', 'subfamily_assignment.tsv'), sep='\t', dtype=str)
ann = loc[['accession', 'species', 'verdict', 'family', 'genus', 'locus_type']].merge(
    sub[['accession', 'subfamily']], on='accession', how='left')
full = df.merge(ann, on='accession', how='left')
full.to_csv(os.path.join(W, 'crtx_dna_metrics_annot.tsv'), sep='\t', index=False)
print(full.groupby('locus_type')[['gc', 'gc3s', 'enc', 'rscu_corr_window_bg']].mean(numeric_only=True).to_string())
print(full.groupby('subfamily')[['gc', 'gc3s', 'enc']].mean(numeric_only=True).to_string())
sal = full[full['genus'] == 'Salinicola']
print('Salinicola rows:', len(sal))
print(sal[['accession', 'species', 'gc', 'gc3s', 'enc', 'rscu_corr_window_bg', 'crtb_gc', 'crti_gc']].to_string())
