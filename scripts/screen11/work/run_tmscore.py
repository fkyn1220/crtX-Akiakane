#!/usr/bin/env python3
"""screen11: pairwise TM-scores among AFDB CrtX models and reference GT
structures (MurG 1F0K GT-B, OleD 2IYF GT-B, SpsA 1QG8 GT-A), plus pLDDT
summaries. Uses tmtools (TM-align)."""
import os, glob
import numpy as np
import pandas as pd
from tmtools import tm_align
from tmtools.io import get_structure, get_residue_data

W = os.path.expanduser('~/workspace/crtx-bacteria/screen11/work/structures')
files = {
 'Q01330_Pseudescherichia_vulneris': 'AF-Q01330.pdb',
 'P21686_Pantoea_ananatis': 'AF-P21686.pdb',
 'E6Y470_Paracoccus_haeundaensis': 'AF-E6Y470.pdb',
 'A0AAC8VSF0_Cronobacter_universalis': 'AF-A0AAC8VSF0.pdb',
 'Q47843_Pantoea_agglomerans': 'AF-Q47843.pdb',
 'A0A1E7WJ55_Duganella_phyllosphaerae_beta': 'AF-A0A1E7WJ55.pdb',
 'P72650_Synechocystis_cyanobacteria': 'AF-P72650.pdb',
 '1F0K_MurG_GTB': '1F0K.pdb',
 '2IYF_OleD_GTB': '2IYF.pdb',
 '1QG8_SpsA_GTA': '1QG8.pdb',
}
data = {}
for name, fn in files.items():
    s = get_structure(os.path.join(W, fn))
    chains = list(s.get_chains())
    coords, seq = get_residue_data(chains[0])
    plddt = None
    if fn.startswith('AF-'):
        bs = []
        for atom in chains[0].get_atoms():
            if atom.get_name() == 'CA':
                bs.append(atom.get_bfactor())
        plddt = float(np.mean(bs)) if bs else None
    data[name] = {'coords': coords, 'seq': seq, 'len': len(seq), 'plddt': plddt}
    print(name, 'len', len(seq), 'mean pLDDT', None if plddt is None else round(plddt, 1))

names = list(data)
rows = []
for a in names:
    for b in names:
        if a >= b:
            continue
        r = tm_align(data[a]['coords'], data[b]['coords'], data[a]['seq'], data[b]['seq'])
        rows.append({'a': a, 'b': b, 'tm_norm_a': r.tm_norm_chain1, 'tm_norm_b': r.tm_norm_chain2,
                     'rmsd': r.rmsd})
df = pd.DataFrame(rows)
df.to_csv(os.path.join(W, '..', 'tmscore_matrix.tsv'), sep='\t', index=False)
piv = df.pivot(index='a', columns='b', values='tm_norm_a')
print('\nTM-score (normalized by row length):')
print(piv.round(3).to_string())
print('\nkey pairs:')
for _, r in df.iterrows():
    if '1F0K' in (r['a'], r['b']) or '1QG8' in (r['a'], r['b']) or '2IYF' in (r['a'], r['b']):
        print(f"  {r['a']} vs {r['b']}: TM={r['tm_norm_a']:.3f}/{r['tm_norm_b']:.3f} RMSD={r['rmsd']:.2f}")
