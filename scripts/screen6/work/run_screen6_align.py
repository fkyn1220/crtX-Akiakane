#!/usr/bin/env python3
"""screen6 part 2: MAFFT alignment of the main set, per-column conservation,
motif re-evaluation (screen1's 4 motif regions) for ALL positive sequences.
Run after run_screen6_stats.py. Subfamily-dependent steps are separate.
"""
import csv, json, os, re, subprocess
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen6', 'work')
import os as _os
_os.environ.setdefault('MAFFT_BINARIES', _os.path.expanduser('~/tools/mafft_x/usr/libexec/mafft'))
MAFFT = os.path.expanduser('~/tools/mafft_x/usr/bin/mafft')

MOTIFS = {
    'M1_P[GH]LPLP': re.compile(r'P[GH]LPLP'),
    'M2_FAS.GTLQG': re.compile(r'FAS.GTLQG'),
    'M3_HGG.NT': re.compile(r'HGG.NT'),
    'M4_DQPG': re.compile(r'DQPG'),
}

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def main():
    prots = read_fasta(os.path.join(SHARED, 'crtx_proteins.faa'))
    ledger = {r['accession']: r for r in csv.DictReader(open(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv')), delimiter='\t')}
    # motif scan on all positives
    mrows = []
    for acc, seq in prots.items():
        hits = {name: (1 if rx.search(seq) else 0) for name, rx in MOTIFS.items()}
        mrows.append({'accession': acc, 'species': ledger[acc]['species'],
                      'verdict': ledger[acc]['verdict_v1.0'], **hits,
                      'n_motifs': sum(hits.values())})
    with open(os.path.join(WORK, 'motif_scan_all.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(mrows[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(mrows)
    by_v = {}
    for r in mrows:
        by_v.setdefault(r['verdict'], Counter())[r['n_motifs']] += 1
    print('motif count distribution by verdict:', dict(by_v))

    # alignment of main set
    aln_path = os.path.join(WORK, 'main_set_aln.faa')
    if not os.path.exists(aln_path):
        with open(os.path.join(WORK, 'mafft.log'), 'w') as log:
            subprocess.run([MAFFT, '--auto', '--thread', '4',
                            os.path.join(WORK, 'main_set.faa')],
                           stdout=open(aln_path, 'w'), stderr=log, check=True)
    aln = read_fasta(aln_path)
    L = len(next(iter(aln.values())))
    print(f'alignment: {len(aln)} seqs x {L} columns')
    cons = []
    for i in range(L):
        col = [s[i] for s in aln.values()]
        nongap = [c for c in col if c != '-']
        cnt = Counter(nongap)
        top, topn = cnt.most_common(1)[0] if cnt else ('-', 0)
        cons.append({'column': i + 1, 'consensus': top,
                     'frac_consensus': round(topn / len(col), 4) if col else 0,
                     'frac_gap': round(1 - len(nongap) / len(col), 4),
                     'n_distinct_aa': len(cnt)})
    with open(os.path.join(WORK, 'column_conservation.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(cons[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(cons)
    hi = sum(1 for c in cons if c['frac_consensus'] >= 0.9 and c['frac_gap'] <= 0.1)
    print(f'highly conserved columns (>=90% consensus, <=10% gap): {hi}/{L}')
    # map motif positions on Akiakane query within alignment
    ak = 'BBA66854.1'
    if ak in aln:
        seq = prots[ak]
        # ungapped position -> alignment column
        pos2col = {}
        p = 0
        for ci, ch in enumerate(aln[ak]):
            if ch != '-':
                p += 1
                pos2col[p] = ci + 1
        motif_cols = {}
        for name, rx in MOTIFS.items():
            m = rx.search(seq)
            if m:
                motif_cols[name] = [pos2col[m.start() + 1], pos2col[m.end()]]
        json.dump(motif_cols, open(os.path.join(WORK, 'motif_columns_akiakane.json'), 'w'), indent=1)
        print('motif columns (Akiakane):', motif_cols)

if __name__ == '__main__':
    main()
