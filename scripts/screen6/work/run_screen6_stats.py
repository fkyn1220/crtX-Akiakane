#!/usr/bin/env python3
"""screen6: basic statistics + subfamily classification for CrtX (ledger v1.0).

Inputs (frozen): shared/crtx_proteins.faa, shared/locus_metadata.tsv,
  screen4 ledger v1.0, screen1 motif definitions, screen2 cluster types,
  screen3 expanded tree (tree3) for clade cross-check (gamma subset).
Outputs (screen6/work/): stats tables, alignment, conservation, clusters,
  subfamily assignment, variable residues, F3 representatives.
"""
import csv, json, os, re, subprocess, sys
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen6', 'work')
os.makedirs(WORK, exist_ok=True)
MMSEQS = os.path.expanduser('~/tools/mmseqs/bin/mmseqs')
MAFFT = os.path.expanduser('~/tools/mafft_x/usr/bin/mafft')

def read_fasta(path):
    seqs = {}
    name = None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def write_fasta(seqs, path):
    with open(path, 'w') as fh:
        for k, v in seqs.items():
            fh.write(f'>{k}\n{v}\n')

def main():
    ledger = {r['accession']: r for r in csv.DictReader(open(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv')), delimiter='\t')}
    prots = read_fasta(os.path.join(SHARED, 'crtx_proteins.faa'))
    print(f'proteins loaded: {len(prots)}')
    # ---- length / identity stats by stratum
    def strata(r):
        return (r['verdict_v1.0'], r['taxon_group'])
    rows = []
    for acc, seq in prots.items():
        r = ledger[acc]
        rows.append({'accession': acc, 'species': r['species'], 'verdict': r['verdict_v1.0'],
                     'taxon_group': r['taxon_group'], 'family': r['family'], 'genus': r['genus'],
                     'length_aa': len(seq), 'ledger_length_aa': r['length_aa'],
                     'hmm_bits': float(r['hmm_bits']) if r['hmm_bits'] else '',
                     'identity_vs_akiakane': r['identity_vs_akiakane'],
                     'cluster_type_screen2': r['cluster_type_screen2']})
    with open(os.path.join(WORK, 'basic_stats_per_seq.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    # summary stats
    import statistics as st
    summ = []
    for key in sorted(set((r['verdict'], r['taxon_group']) for r in rows)) + [('ALL', 'ALL')]:
        sel = rows if key == ('ALL', 'ALL') else [r for r in rows if (r['verdict'], r['taxon_group']) == key]
        lens = [r['length_aa'] for r in sel]
        full = [r for r in sel if 380 <= r['length_aa'] <= 480]
        summ.append({'stratum': f'{key[0]}/{key[1]}', 'n': len(sel),
                     'len_min': min(lens), 'len_median': st.median(lens), 'len_max': max(lens),
                     'n_full_length_380_480': len(full),
                     'n_shorter': sum(1 for x in lens if x < 380),
                     'n_longer': sum(1 for x in lens if x > 480)})
    with open(os.path.join(WORK, 'length_summary.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(summ)
    print('length summary done')

    # ---- main set: 確実 & full length
    main_accs = [r['accession'] for r in rows if r['verdict'] == '確実' and 380 <= r['length_aa'] <= 480]
    main_seqs = {a: prots[a] for a in main_accs}
    write_fasta(main_seqs, os.path.join(WORK, 'main_set.faa'))
    print(f'main set (確実, 380-480 aa): {len(main_seqs)}')

    # ---- MMseqs2 clustering at several thresholds
    cluster_results = {}
    for th in (0.9, 0.7, 0.5, 0.4, 0.3):
        tag = f'c{int(th*100)}'
        out = os.path.join(WORK, f'clusters_{tag}')
        tmp = os.path.join(WORK, f'tmp_{tag}')
        subprocess.run([MMSEQS, 'easy-cluster', os.path.join(WORK, 'main_set.faa'),
                        out, tmp, '--min-seq-id', str(th), '-c', '0.8',
                        '--cov-mode', '0', '--threads', '4'],
                       check=True, capture_output=True)
        cl = {}
        for line in open(out + '_cluster.tsv'):
            rep, mem = line.rstrip('\n').split('\t')
            cl[mem] = rep
        cluster_results[th] = cl
        reps = set(cl.values())
        sizes = Counter(cl.values())
        print(f'threshold {th}: {len(reps)} clusters; largest {sizes.most_common(3)}')
    with open(os.path.join(WORK, 'clusters_all_thresholds.json'), 'w') as fh:
        json.dump({str(k): v for k, v in cluster_results.items()}, fh)

    # pairwise identity distribution within main set via mmseqs search (sampled: use cluster rep all-vs-all + member-to-rep)
    # full all-vs-all with mmseqs easy-search
    db_res = os.path.join(WORK, 'allvall')
    subprocess.run([MMSEQS, 'easy-search', os.path.join(WORK, 'main_set.faa'),
                    os.path.join(WORK, 'main_set.faa'), db_res,
                    os.path.join(WORK, 'tmp_search'), '--threads', '4',
                    '-e', '1e-5', '--format-output', 'query,target,pident'],
                   check=True, capture_output=True)
    idents = []
    pair_id = {}
    for line in open(db_res + '.m8'):
        q, t, p = line.rstrip('\n').split('\t')
        if q < t:
            idents.append(float(p))
            pair_id[(q, t)] = float(p)
    idents.sort()
    import bisect
    bands = Counter()
    for x in idents:
        bands[f'{int(x//10)*10}-{int(x//10)*10+9}'] += 1
    with open(os.path.join(WORK, 'pairwise_identity_distribution.tsv'), 'w') as fh:
        fh.write('band_pct\tn_pairs\n')
        for b in sorted(bands):
            fh.write(f'{b}\t{bands[b]}\n')
    print(f'pairwise identities: n={len(idents)} median={st.median(idents):.1f} min={idents[0]:.1f} max={idents[-1]:.1f}')
    json.dump({f'{a}|{b}': v for (a, b), v in pair_id.items()}, open(os.path.join(WORK, 'pairwise_identity.json'), 'w'))

if __name__ == '__main__':
    main()
