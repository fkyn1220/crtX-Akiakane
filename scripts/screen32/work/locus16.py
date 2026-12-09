#!/usr/bin/env python3
"""screen32: rigorous locus map for the 16 separated species using
reference-genome (GCF) coordinates for ALL crt genes (protein_matrix
targets; tblastn envelope for D-status crtZ). Computes crtZ's gap to the
nearest cluster gene, contig sharing, and strand relative to the cluster.
"""
import csv, json, os, re

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
OUT = os.path.join(ROOT, 'screen32', 'work')
SEP = ['ALB64063.1', 'ALB68152.1', 'CBA33697.1', 'AAA21261.1', 'A0ABS5JEK7',
       'AMA45862.1', 'ONH52343.1', 'OCX24847.1', 'POF89159.1', 'SYX90666.1',
       'AIS18187.1', 'BBA66854.1', 'KQQ62835.1', 'KNC15972.1', 'KFE56476.1',
       'KPB71265.1']
ledger = {}
with open(os.path.join(ROOT, 'screen28', '台帳_再判定.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        ledger[r['accession']] = r
gm = {r['accession']: r for r in csv.DictReader(open(os.path.join(ROOT, 'screen19', 'work', 'gene_matrix.tsv')), delimiter='\t')}
pm = {r['accession']: r for r in json.load(open(os.path.join(ROOT, 'screen19', 'work', 'protein_matrix.json')))}

def tp(t):
    if not t: return None
    m = re.match(r'([^|]+)\|([^|]+)\|([^:]+):(\d+)-(\d+)\((-?\d+)\)', t)
    if not m: return None
    pid, tag, contig, s, e, strand = m.groups()
    return {'pid': pid, 'contig': contig, 'start': int(s), 'end': int(e), 'strand': int(strand)}

out = []
for acc in SEP:
    g, p = gm[acc], pm[acc]
    genes = {}
    for gene in ('crtE', 'crtB', 'crtI', 'crtY'):
        genes[gene] = tp(p.get(f'{gene}_target', ''))
    genes['crtX'] = tp((p.get('crtx_verify_detail') or {}).get('target', ''))
    if acc == 'BBA66854.1':
        out.append({'accession': acc, 'species': ledger[acc]['species'],
                    'note': 'crtZ on separate accession LC317092.1; cluster on LC317091.1 (Fukaya et al. 2018 records). Genomic distance not measurable from the two records.'})
        continue
    if g['crtZ_status'] == 'D':
        tbl = os.path.join(ROOT, f'screen19/work/tblastn/{acc}_crtZ.tsv')
        rr = [l.rstrip('\n').split('\t') for l in open(tbl)]
        contig = rr[0][1]
        lo = min(min(int(x[5]), int(x[6])) for x in rr)
        hi = max(max(int(x[5]), int(x[6])) for x in rr)
        strand = 1 if int(rr[0][5]) < int(rr[0][6]) else -1
        z = {'pid': '(tblastn)', 'contig': contig, 'start': lo, 'end': hi, 'strand': strand}
    else:
        z = tp(p.get('crtZ_target', ''))
    cl = {k: v for k, v in genes.items() if v}
    same = {k: v for k, v in cl.items() if v['contig'] == z['contig']}
    rec = {'accession': acc, 'species': ledger[acc]['species'], 'genus': ledger[acc]['genus'],
           'crtZ_status': g['crtZ_status'], 'crtZ_bits': g['crtZ_bits'],
           'crtZ_locus': f"{z['contig']}:{z['start']}-{z['end']}({'+' if z['strand']==1 else '-'})",
           'cluster_contigs': sorted(set(v['contig'] for v in cl.values())),
           'n_cluster_genes_same_contig': len(same)}
    if same:
        gaps = {}
        for k, v in same.items():
            gap = max(z['start'], v['start']) - min(z['end'], v['end'])
            gaps[k] = gap if gap > 0 else 0  # 0 = overlap or abutting (<=0 raw)
            gaps[k] = max(z['start'] - v['end'], v['start'] - z['end']) if not (z['start'] <= v['end'] and v['start'] <= z['end']) else 0
        nearest = min(gaps, key=gaps.get)
        rec['nearest_cluster_gene'] = nearest
        rec['gap_bp'] = gaps[nearest]
        strands = {k: v['strand'] for k, v in same.items()}
        rec['cluster_strands'] = strands
        rec['crtZ_strand_vs_cluster'] = ('same' if all(s == z['strand'] for s in strands.values())
                                          else 'opposite-or-mixed')
        span_lo = min(v['start'] for v in same.values()); span_hi = max(v['end'] for v in same.values())
        rec['crtZ_position'] = ('inside cluster span' if span_lo <= z['start'] and z['end'] <= span_hi
                                else ('upstream' if z['end'] < span_lo else 'downstream'))
    else:
        rec['nearest_cluster_gene'] = None
        rec['gap_bp'] = None
        rec['crtZ_position'] = 'different contig from all cluster genes'
    out.append(rec)

with open(os.path.join(OUT, 'separated16_locus.tsv'), 'w', newline='') as f:
    keys = []
    for r in out:
        for k in r:
            if k not in keys: keys.append(k)
    w = csv.DictWriter(f, fieldnames=keys, delimiter='\t', extrasaction='ignore')
    w.writeheader()
    for r in out: w.writerow(r)
for r in out:
    print(r['accession'], r['species'], '|', r.get('crtZ_locus', r.get('note', '')),
          '| nearest:', r.get('nearest_cluster_gene'), 'gap:', r.get('gap_bp'),
          '| pos:', r.get('crtZ_position'), '| strand vs cluster:', r.get('crtZ_strand_vs_cluster'))
