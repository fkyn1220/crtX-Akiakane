#!/usr/bin/env python3
"""screen6 part 3b: variable residues + F3 representative set, using the
tree-based subfamily assignment (subfamily_assignment.tsv).
Variable residues: alignment columns where a subfamily with >=10 members has
a consensus residue >=80% differing from the global consensus.
F3: medoid per subfamily (mean pairwise identity) + forced inclusions.
"""
import csv, json, os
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
    assign = {r['accession']: r['subfamily'] for r in csv.DictReader(open(os.path.join(WORK, 'subfamily_assignment.tsv')), delimiter='\t')}
    ledger = {r['accession']: r for r in csv.DictReader(open(os.path.join(ROOT, 'screen4', '台帳_v1.0_種レベル.tsv')), delimiter='\t')}
    prots = read_fasta(os.path.join(SHARED, 'crtx_proteins.faa'))
    aln = read_fasta(os.path.join(WORK, 'main_set_aln.faa'))
    L = len(next(iter(aln.values())))
    sf_members = defaultdict(list)
    for acc, sf in assign.items():
        if sf.startswith('SF') and sf != 'SF_unassigned' and acc in aln:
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
        else:
            fh.write('column\tsubfamily\tsf_residue\tsf_frac\tglobal_consensus\tn_sf_members\n')
    print(f'variable residue positions: {len(var_rows)}')
    # motif-region columns (Akiakane reference) overlap check
    motif_cols = json.load(open(os.path.join(WORK, 'motif_columns_akiakane.json')))
    motif_ranges = [(v[0], v[1], k) for k, v in motif_cols.items()]
    near = [r for r in var_rows if any(a - 5 <= r['column'] <= b + 5 for a, b, _ in motif_ranges)]
    print(f'variable residues within +-5 cols of a motif region: {len(near)}')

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
    forced = {'BBA66854.1': 'Akiakane query strain (Fukaya et al. 2018)',
              'SPZ08513.1': 'C30-context unresolved (P. luteola)',
              'STD15021.1': 'C30-context unresolved (C. universalis)'}
    for acc, why in forced.items():
        if acc in prots:
            reps[acc] = why
    for acc, r in ledger.items():
        if r['species'] in ('Pantoea ananatis', 'Pantoea agglomerans', 'Xanthobacter autotrophicus',
                            'Paracoccus haeundaensis') and acc in prots:
            reps.setdefault(acc, f'functionally reported in literature: {r["species"]}')
    for acc, r in ledger.items():
        if r['species'] == 'Chthonobacter rhizosphaerae' and acc in prots:
            reps.setdefault(acc, 'only alpha representative meeting strict criteria')
    with open(os.path.join(WORK, 'F3_representatives.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['accession', 'species', 'subfamily', 'reason'])
        for acc, why in sorted(reps.items()):
            w.writerow([acc, ledger[acc]['species'], assign.get(acc, 'not_in_main_set'), why])
    with open(os.path.join(WORK, 'F3_representatives.faa'), 'w') as fh:
        for acc in sorted(reps):
            fh.write(f'>{acc} {ledger[acc]["species"]}\n{prots[acc]}\n')
    print(f'F3 representatives: {len(reps)}')
    for acc, why in sorted(reps.items()):
        print(' ', acc, ledger[acc]['species'], '-', why)

if __name__ == '__main__':
    main()
