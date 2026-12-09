#!/usr/bin/env python3
"""screen21 metrics + statistics.

Computes screen18-identical promoter metrics for the separated-crtZ
upstream regions (set Z), reusing screen18's pair_metrics() and the
background base frequencies reconstructed by rebuilding screen18's exact
region pool (A/B/C/OP/POS/NEG). The recomputed C and OP metrics are
verified against screen18/work/metrics.tsv before the Z values are used.

Comparisons (Mann-Whitney U + Cliff's delta, Fisher for binary):
  primary   : Z vs OP   (BH correction across the continuous family)
  reference : Z vs C    (the other 'gene that left the cluster')
Descriptives for Z, OP, C, POS, NEG. Sensitivity: Z restricted to
Pseudomonadaceae, Erwiniaceae, or Gammaproteobacteria, vs OP.
"""
import csv, json, os, sys
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen21', 'work')
S18 = os.path.join(ROOT, 'screen18', 'work')
sys.path.insert(0, S18)
import run_screen18 as s18  # noqa: E402
from Bio import SeqIO  # noqa: E402


def rebuild_bg():
    """Rebuild screen18's region pool and pooled background frequencies."""
    groups = json.load(open(os.path.join(ROOT, 'screen9', 'work', 'groups.json')))['groups']
    status = json.load(open(os.path.join(ROOT, 'shared', 'work', 'fetch_status.json')))
    meta = {r['accession']: r for r in
            csv.DictReader(open(os.path.join(ROOT, 'shared', 'locus_metadata.tsv')),
                           delimiter='\t')}
    ups = s18.load_upstream_fna()
    seqs = []
    gname = {'A_cluster_internal': 'A', 'B_cluster_head': 'B',
             'C_standalone': 'C', 'X_other': 'X'}
    mine = {}
    for acc, grp in sorted(groups.items()):
        seq = s18.crtx_region(acc, meta, ups)
        if len(seq) < 20:
            continue
        seqs.append(seq)
        mine[(gname[grp], acc)] = seq
    op, _ = s18.extract_operon_promoters(groups, status)
    for acc, v in sorted(op.items()):
        seqs.append(v['seq'])
        mine[('OP', acc)] = v['seq']
    for rec in SeqIO.parse(os.path.join(ROOT, 'screen9', 'work', 'control_regions.fna'),
                           'fasta'):
        seqs.append(str(rec.seq))
    cnt = Counter()
    for s in seqs:
        cnt.update(c for c in s.upper() if c in 'ACGT')
    tot = sum(cnt.values())
    return {b: cnt[b] / tot for b in 'ACGT'}, mine


def main():
    bg, mine = rebuild_bg()
    print('background:', {b: round(bg[b], 4) for b in 'ACGT'})
    # verify recomputation against screen18 metrics.tsv
    ref = {(r['set'], r['accession']): r for r in
           csv.DictReader(open(os.path.join(S18, 'metrics.tsv')), delimiter='\t')}
    n_checked = n_match = 0
    for key in (('C', a) for a in [k[1] for k in ref if k[0] == 'C']):
        pass
    for (st, acc), seq in mine.items():
        if (st, acc) not in ref or st not in ('C', 'OP', 'B', 'A'):
            continue
        m = s18.pair_metrics(seq, bg)
        r = ref[(st, acc)]
        n_checked += 1
        if str(m.get('pss')) == str(r.get('pss')) and \
           str(m.get('logodds')) == str(r.get('logodds')):
            n_match += 1
    print(f'verification vs screen18 metrics.tsv: {n_match}/{n_checked} identical '
          f'(pss & logodds)')
    json.dump({'background': bg, 'verify_match': n_match, 'verify_n': n_checked},
              open(os.path.join(W, 'bg_and_verification.json'), 'w'), indent=1)

    # Z-group metrics
    loci = {r['accession']: r for r in
            csv.DictReader(open(os.path.join(W, 'crtz_loci.tsv')), delimiter='\t')}
    zseq = {}
    name = None
    for line in open(os.path.join(W, 'crtz_upstream.fna')):
        if line.startswith('>'):
            name = line[1:].strip()
            zseq[name] = []
        else:
            zseq[name].append(line.strip())
    zseq = {k: ''.join(v) for k, v in zseq.items()}
    meta = {r['accession']: r for r in
            csv.DictReader(open(os.path.join(ROOT, 'shared', 'locus_metadata.tsv')),
                           delimiter='\t')}
    zrows = []
    for acc, seq in sorted(zseq.items()):
        m = s18.pair_metrics(seq, bg)
        zrows.append({'set': 'Z', 'accession': acc, 'label': 'crtZ',
                      'genus': loci[acc]['genus'], 'taxon': loci[acc]['taxon_group'],
                      'family': loci[acc]['family'], **m})
    fields = ['set', 'accession', 'label', 'genus', 'taxon', 'family',
              'region_len', 'at_frac', 'best10_mm', 'best35_mm', 's9_pair',
              's9_pair_mm', 'p_mm35', 'p_mm10', 'p_spacer', 'spacer_dev',
              'ext10', 'dist10', 'up_at', 'logodds', 'pss', 'hex35', 'hex10']
    with open(os.path.join(W, 'metrics_z.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t',
                           extrasaction='ignore')
        w.writeheader()
        w.writerows(zrows)
    print('Z metrics rows:', len(zrows))

    # ---- statistics (mirrors stats_screen18.py) ----
    rows18 = list(csv.DictReader(open(os.path.join(S18, 'metrics.tsv')),
                                 delimiter='\t'))
    for r in rows18:
        r['family'] = meta.get(r['accession'], {}).get('family', '')
    sets = defaultdict(list)
    for r in rows18:
        sets[r['set']].append(r)
    sets['Z'] = zrows

    CONT = ['pss', 'logodds', 'p_mm35', 'p_mm10', 'spacer_dev', 'dist10',
            'at_frac', 'up_at', 'best10_mm', 'best35_mm', 'region_len']
    BIN = ['ext10', 's9_pair']

    def vals(rs, key):
        return np.array([float(r[key]) for r in rs
                         if r.get(key) not in ('', None)])

    def cliffs_delta(x, y):
        gt = sum(1 for a in x for b in y if a > b)
        lt = sum(1 for a in x for b in y if a < b)
        return (gt - lt) / (len(x) * len(y))

    def describe(rs, key):
        v = vals(rs, key)
        if len(v) == 0:
            return None
        return {'n': int(len(v)), 'median': float(np.median(v)),
                'q1': float(np.percentile(v, 25)),
                'q3': float(np.percentile(v, 75)), 'mean': float(np.mean(v))}

    def compare(rs1, rs2, n1, n2):
        out = {'n1': len(rs1), 'n2': len(rs2), 'continuous': {}, 'binary': {}}
        for key in CONT:
            x, y = vals(rs1, key), vals(rs2, key)
            if len(x) >= 3 and len(y) >= 3:
                u, p = mannwhitneyu(x, y, alternative='two-sided')
                out['continuous'][key] = {n1: describe(rs1, key),
                                          n2: describe(rs2, key),
                                          'U': float(u), 'p': float(p),
                                          'cliffs_delta': float(cliffs_delta(x, y))}
        for key in BIN:
            a = int(sum(float(r[key]) for r in rs1 if r.get(key) not in ('', None)))
            b = int(sum(float(r[key]) for r in rs2 if r.get(key) not in ('', None)))
            m1 = sum(1 for r in rs1 if r.get(key) not in ('', None))
            m2 = sum(1 for r in rs2 if r.get(key) not in ('', None))
            if m1 and m2:
                odds, p = fisher_exact([[a, m1 - a], [b, m2 - b]])
                out['binary'][key] = {n1: f'{a}/{m1}', n2: f'{b}/{m2}',
                                      'odds_ratio': float(odds), 'p': float(p)}

        def inrange(rs):
            v = [float(r['dist10']) for r in rs if r.get('dist10') not in ('', None)]
            return sum(1 for d in v if 5 <= d <= 80), len(v)
        a, m1 = inrange(rs1)
        b, m2 = inrange(rs2)
        if m1 and m2:
            odds, p = fisher_exact([[a, m1 - a], [b, m2 - b]])
            out['binary']['dist10_in_5_80'] = {n1: f'{a}/{m1}', n2: f'{b}/{m2}',
                                               'odds_ratio': float(odds),
                                               'p': float(p)}
        return out

    def bh(pvals):
        m = len(pvals)
        order = np.argsort(pvals)
        adj = np.empty(m)
        prev = 1.0
        for i, idx in enumerate(order[::-1]):
            rank = m - i
            prev = min(prev, pvals[idx] * m / rank)
            adj[idx] = prev
        return adj

    res = {}
    res['Z_vs_OP'] = compare(sets['Z'], sets['OP'], 'Z', 'OP')
    res['Z_vs_C'] = compare(sets['Z'], sets['C'], 'Z', 'C')
    keys = list(res['Z_vs_OP']['continuous'].keys())
    qs = bh(np.array([res['Z_vs_OP']['continuous'][k]['p'] for k in keys]))
    res['Z_vs_OP']['BH_q'] = {k: float(q) for k, q in zip(keys, qs)}
    res['descriptive'] = {}
    for s in ('Z', 'OP', 'C', 'POS', 'NEG'):
        res['descriptive'][s] = {k: describe(sets[s], k) for k in CONT}
        for key in BIN:
            n = sum(1 for r in sets[s] if r.get(key) not in ('', None))
            a = int(sum(float(r[key]) for r in sets[s]
                        if r.get(key) not in ('', None)))
            res['descriptive'][s][key + '_rate'] = f'{a}/{n}'
    sens = {}
    for fam in ('Pseudomonadaceae', 'Erwiniaceae'):
        sub = [r for r in sets['Z'] if r['family'] == fam]
        sub_op = [r for r in sets['OP'] if r['family'] == fam]
        sens[f'Z_{fam}_vs_OPall'] = {'n': len(sub),
                                     'vs': compare(sub, sets['OP'], 'Zsub', 'OP')
                                     if len(sub) >= 5 else None}
        sens[f'Z_{fam}_vs_OP_{fam}'] = {'n': len(sub), 'n_op': len(sub_op),
                                        'vs': compare(sub, sub_op, 'Zsub', 'OPsub')
                                        if len(sub) >= 5 and len(sub_op) >= 5 else None}
    zg = [r for r in sets['Z'] if r['taxon'] == 'Gammaproteobacteria']
    sens['Z_Gammaproteobacteria_vs_OPall'] = {
        'n': len(zg), 'vs': compare(zg, sets['OP'], 'Zsub', 'OP') if len(zg) >= 5 else None}
    res['sensitivity'] = sens
    json.dump(res, open(os.path.join(W, 'stats.json'), 'w'), indent=1)

    def fmt(d):
        return 'NA' if d is None else \
            f"med {d['median']:.2f} (IQR {d['q1']:.2f}-{d['q3']:.2f}, n={d['n']})"
    for comp, (n1, n2) in (('Z_vs_OP', ('Z', 'OP')), ('Z_vs_C', ('Z', 'C'))):
        print(f'==== {comp} ====')
        for k, v in res[comp]['continuous'].items():
            q = res['Z_vs_OP'].get('BH_q', {}).get(k) if comp == 'Z_vs_OP' else None
            print(f"  {k:12s} {n1}: {fmt(v[n1])} | {n2}: {fmt(v[n2])} | "
                  f"p={v['p']:.3g} delta={v['cliffs_delta']:+.3f}" +
                  (f" q={q:.3g}" if q is not None else ''))
        for k, v in res[comp]['binary'].items():
            print(f"  {k:16s} {n1}: {v[n1]} | {n2}: {v[n2]} | "
                  f"OR={v['odds_ratio']:.2f} p={v['p']:.3g}")
    print('==== sensitivity ====')
    for name, s in sens.items():
        if s.get('vs'):
            for k in ('pss', 'logodds', 'at_frac'):
                v = s['vs']['continuous'].get(k)
                if v:
                    print(f"  {name} (n={s['n']}) {k:8s} med {v['Zsub']['median']:.2f} "
                          f"vs {v['OP' if 'OP' in v else 'OPsub']['median']:.2f} "
                          f"p={v['p']:.3g} delta={v['cliffs_delta']:+.3f}")
        else:
            print(f"  {name}: n={s['n']} too small / no comparison")
    print('==== descriptive ====')
    for s in ('Z', 'OP', 'C', 'POS', 'NEG'):
        d = res['descriptive'][s]
        print(f"  {s:4s} PSS {fmt(d['pss'])} | logodds {fmt(d['logodds'])} | "
              f"s9_pair {d['s9_pair_rate']} | ext10 {d['ext10_rate']}")


if __name__ == '__main__':
    main()
