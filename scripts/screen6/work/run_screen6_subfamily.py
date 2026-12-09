#!/usr/bin/env python3
"""screen6 part 3: subfamily definition, variable residues, F3 representatives.

Usage: run_screen6_subfamily.py <threshold>   (e.g. 0.5)
Subfamily = MMseqs2 cluster at the chosen identity threshold (coverage 0.8),
cross-tabulated against taxonomy, screen2 cluster types, and motif patterns.
Clusters with >=3 members get SF ids sorted by size; singletons/pairs are
labelled SF_rare (kept in the table, flagged as operational units).
Variable residues: alignment columns where one subfamily (>=10 members) has a
consensus residue >=80% that differs from the global consensus.
F3 representatives: per subfamily the medoid (highest mean pairwise identity
within the subfamily, from pairwise_identity.json), plus forced inclusions:
Akiakane query, functionally validated CrtX (Pantoea P21686/L0BH17 species
rows), C30-context 2 species, and the alpha 確実 (Chthonobacter).
"""
import csv, json, os, sys
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen6', 'work')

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
    th = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
    clusters = json.load(open(os.path.join(WORK, 'clusters_all_thresholds.json')))[str(th)]
    ledger = {r['accession']: r for r in csv.DictReader(open(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv')), delimiter='\t')}
    motifs = {r['accession']: r for r in csv.DictReader(open(os.path.join(WORK, 'motif_scan_all.tsv')), delimiter='\t')}
    prots = read_fasta(os.path.join(SHARED, 'crtx_proteins.faa'))
    by_rep = defaultdict(list)
    for mem, rep in clusters.items():
        by_rep[rep].append(mem)
    big = sorted([(rep, mems) for rep, mems in by_rep.items() if len(mems) >= 3],
                 key=lambda x: -len(x[1]))
    sf_of = {}
    sf_info = []
    for i, (rep, mems) in enumerate(big, 1):
        sf = f'SF{i}'
        for m in mems:
            sf_of[m] = sf
        fams = Counter(ledger[m]['family'] for m in mems)
        genera = Counter(ledger[m]['genus'] for m in mems)
        ctypes = Counter(ledger[m]['cluster_type_screen2'] for m in mems if ledger[m]['cluster_type_screen2'] not in ('', '対象外（screen2）'))
        lens = sorted(len(prots[m]) for m in mems)
        sf_info.append({'subfamily': sf, 'n_members': len(mems), 'representative_cluster_seed': rep,
                        'top_families': '; '.join(f'{k}:{v}' for k, v in fams.most_common(3)),
                        'top_genera': '; '.join(f'{k}:{v}' for k, v in genera.most_common(3)),
                        'screen2_types': '; '.join(f'{k}:{v}' for k, v in ctypes.most_common(4)),
                        'len_min': lens[0], 'len_median': lens[len(lens) // 2], 'len_max': lens[-1]})
    for m in clusters:
        sf_of.setdefault(m, 'SF_rare')
    # assignment for ALL positives: main-set members get SF; others = not in main set
    assign = []
    for acc, r in ledger.items():
        if r['verdict_v1.0'] not in ('確実', '候補', '要検討'):
            continue
        assign.append({'accession': acc, 'species': r['species'], 'verdict': r['verdict_v1.0'],
                       'taxon_group': r['taxon_group'], 'family': r['family'], 'genus': r['genus'],
                       'subfamily': sf_of.get(acc, 'not_in_main_set'),
                       'motif_count': motifs.get(acc, {}).get('n_motifs', ''),
                       'cluster_type_screen2': r['cluster_type_screen2']})
    with open(os.path.join(WORK, 'subfamily_assignment.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(assign[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(assign)
    with open(os.path.join(WORK, 'subfamily_summary.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(sf_info[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(sf_info)
    print(f'threshold {th}: {len(big)} subfamilies with >=3 members; '
          f'{sum(1 for v in sf_of.values() if v == "SF_rare")} rare/singleton members')

    # ---- variable residues from the main-set alignment
    aln = read_fasta(os.path.join(WORK, 'main_set_aln.faa'))
    L = len(next(iter(aln.values())))
    sf_members = defaultdict(list)
    for acc, sf in sf_of.items():
        if sf != 'SF_rare' and acc in aln:
            sf_members[sf].append(acc)
    var_rows = []
    for i in range(L):
        col = {a: s[i] for a, s in aln.items()}
        glob = Counter(c for c in col.values() if c != '-')
        if not glob:
            continue
        gtop, gn = glob.most_common(1)[0]
        for sf, mems in sf_members.items():
            if len(mems) < 10:
                continue
            sub = Counter(col[a] for a in mems if col[a] != '-')
            if not sub:
                continue
            stop, sn = sub.most_common(1)[0]
            frac = sn / sum(sub.values())
            if frac >= 0.8 and stop != gtop:
                var_rows.append({'column': i + 1, 'subfamily': sf, 'sf_residue': stop,
                                 'sf_frac': round(frac, 3), 'global_consensus': gtop,
                                 'n_sf_members': len(mems)})
    with open(os.path.join(WORK, 'variable_residues.tsv'), 'w', newline='') as fh:
        if var_rows:
            w = csv.DictWriter(fh, fieldnames=list(var_rows[0].keys()), delimiter='\t')
            w.writeheader(); w.writerows(var_rows)
    print(f'variable residue positions: {len(var_rows)}')

    # ---- F3 representatives: medoid per subfamily + forced inclusions
    pair = {}
    for k, v in json.load(open(os.path.join(WORK, 'pairwise_identity.json'))).items():
        a, b = k.split('|')
        pair[(a, b)] = v
        pair[(b, a)] = v
    def medoid(mems):
        best, bestscore = None, -1
        for m in mems:
            vals = [pair[(m, o)] for o in mems if o != m and (m, o) in pair]
            if vals:
                s = sum(vals) / len(vals)
                if s > bestscore:
                    best, bestscore = m, s
        return best
    reps = {}
    for sf, mems in sf_members.items():
        reps[medoid(mems)] = f'medoid of {sf} (n={len(mems)})'
    # also medoids for SF_rare groups are skipped; forced inclusions:
    forced = {'BBA66854.1': 'Akiakane query strain (Fukaya et al. 2018)',
              'SPZ08513.1': 'C30-context unresolved (P. luteola)',
              'STD15021.1': 'C30-context unresolved (C. universalis)'}
    for acc, why in forced.items():
        if acc in prots:
            reps[acc] = why
    # functionally validated: Pantoea ananatis / agglomerans rows in ledger
    for acc, r in ledger.items():
        if r['species'] in ('Pantoea ananatis', 'Pantoea agglomerans', 'Xanthobacter autotrophicus',
                            'Paracoccus haeundaensis') and acc in prots:
            reps.setdefault(acc, f'functionally reported in literature: {r["species"]}')
    # alpha confirmed
    for acc, r in ledger.items():
        if r['species'] == 'Chthonobacter rhizosphaerae' and acc in prots:
            reps.setdefault(acc, 'only alpha representative meeting strict criteria')
    with open(os.path.join(WORK, 'F3_representatives.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['accession', 'species', 'subfamily', 'reason'])
        for acc, why in sorted(reps.items()):
            w.writerow([acc, ledger[acc]['species'], sf_of.get(acc, 'not_in_main_set'), why])
    with open(os.path.join(WORK, 'F3_representatives.faa'), 'w') as fh:
        for acc in sorted(reps):
            fh.write(f'>{acc} {ledger[acc]["species"]}\n{prots[acc]}\n')
    print(f'F3 representatives: {len(reps)}')

if __name__ == '__main__':
    main()
