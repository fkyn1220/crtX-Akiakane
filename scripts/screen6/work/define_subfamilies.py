#!/usr/bin/env python3
"""screen6 part 3a: define subfamilies from the CrtX ML tree (main set, 399).

Rationale (recorded in screen6/結果.md): MMseqs2 single-linkage clustering
chains the whole family into one cluster at <=50% identity (pairwise identity
median is 55%), so subfamilies are defined phylogenetically: maximal clades
with UFBoot >= 95 and SH-aLRT >= 80 containing >= 8 taxa. MMseqs 70% clusters
are cross-tabulated as an independent check.
Outputs: subfamily_assignment.tsv, subfamily_summary.tsv (same formats as the
clustering-based draft), tree_clades.json.
"""
import csv, json, os, sys
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen6', 'work')
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from newick_tools import parse_newick, tips  # noqa: E402

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def parse_support(s):
    """IQ-TREE node label 'SHaLRT/UFBoot' or single value -> (alrt, ufboot)."""
    if s is None:
        return (0.0, 0.0)
    if '/' in s:
        a, b = s.split('/', 1)
        try:
            return (float(a), float(b))
        except ValueError:
            return (0.0, 0.0)
    try:
        return (0.0, float(s))
    except ValueError:
        return (0.0, 0.0)

def main():
    tree = parse_newick(open(os.path.join(WORK, 'crtx_main_tree.treefile')).read())
    ledger = {r['accession']: r for r in csv.DictReader(open(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv')), delimiter='\t')}
    motifs = {r['accession']: r for r in csv.DictReader(open(os.path.join(WORK, 'motif_scan_all.tsv')), delimiter='\t')}
    prots = read_fasta(os.path.join(SHARED, 'crtx_proteins.faa'))
    clusters70 = json.load(open(os.path.join(WORK, 'clusters_all_thresholds.json')))['0.7']

    # collect candidate clades (post-order), then take maximal qualifying ones
    cands = []
    def rec(n):
        ts = tips(n)
        alrt, uf = parse_support(n.support)
        if len(ts) >= 8 and uf >= 95 and alrt >= 80:
            cands.append((set(ts), alrt, uf))
        for c in n.children:
            rec(c)
    rec(tree)
    # maximal: drop clades strictly contained in another candidate
    maximal = []
    for i, (ts, a, u) in enumerate(cands):
        if any(ts < other for j, (other, _, _) in enumerate(cands) if j != i):
            continue
        maximal.append((ts, a, u))
    maximal.sort(key=lambda x: -len(x[0]))
    print(f'qualifying maximal clades: {len(maximal)}')
    sf_of = {}
    sf_info = []
    for i, (ts, a, u) in enumerate(maximal, 1):
        sf = f'SF{i}'
        for m in ts:
            sf_of[m] = sf
        fams = Counter(ledger[m]['family'] for m in ts)
        genera = Counter(ledger[m]['genus'] for m in ts)
        ctypes = Counter(ledger[m]['cluster_type_screen2'] for m in ts if ledger[m]['cluster_type_screen2'] not in ('', '対象外（screen2）'))
        lens = sorted(len(prots[m]) for m in ts)
        c70 = Counter(clusters70.get(m, '') for m in ts)
        top70, top70n = c70.most_common(1)[0]
        sf_info.append({'subfamily': sf, 'n_members': len(ts),
                        'support_SHaLRT_UFBoot': f'{a}/{u}',
                        'top_families': '; '.join(f'{k}:{v}' for k, v in fams.most_common(3)),
                        'top_genera': '; '.join(f'{k}:{v}' for k, v in genera.most_common(3)),
                        'screen2_types': '; '.join(f'{k}:{v}' for k, v in ctypes.most_common(4)),
                        'len_min': lens[0], 'len_median': lens[len(lens) // 2], 'len_max': lens[-1],
                        'mmseqs70_dominant_cluster_share': f'{top70n}/{len(ts)}'})
        print(sf, len(ts), f'support {a}/{u}', 'families:', fams.most_common(2), 'mmseqs70 share:', f'{top70n}/{len(ts)}')
    assigned = sum(1 for v in sf_of.values())
    print(f'assigned to subfamilies: {assigned}/399; unassigned: {399 - assigned}')
    json.dump({'sf_of': sf_of}, open(os.path.join(WORK, 'tree_clades.json'), 'w'))
    assign = []
    for acc, r in ledger.items():
        if r['verdict_v1.0'] not in ('確実', '候補', '要検討'):
            continue
        assign.append({'accession': acc, 'species': r['species'], 'verdict': r['verdict_v1.0'],
                       'taxon_group': r['taxon_group'], 'family': r['family'], 'genus': r['genus'],
                       'subfamily': sf_of.get(acc, 'not_in_main_set' if acc not in prots or r['verdict_v1.0'] != '確実' else 'SF_unassigned'),
                       'motif_count': motifs.get(acc, {}).get('n_motifs', ''),
                       'cluster_type_screen2': r['cluster_type_screen2']})
    # fix: main-set members not in a qualifying clade -> SF_unassigned; non-main -> not_in_main_set
    main_set = set(read_fasta(os.path.join(WORK, 'main_set.faa')))
    for row in assign:
        if row['accession'] in main_set:
            row['subfamily'] = sf_of.get(row['accession'], 'SF_unassigned')
        else:
            row['subfamily'] = 'not_in_main_set'
    with open(os.path.join(WORK, 'subfamily_assignment.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(assign[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(assign)
    with open(os.path.join(WORK, 'subfamily_summary.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(sf_info[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(sf_info)

if __name__ == '__main__':
    main()
