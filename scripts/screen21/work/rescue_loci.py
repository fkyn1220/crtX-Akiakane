#!/usr/bin/env python3
"""Rescue the 4 protein-search-negative genomes: define the crtZ locus from
the tblastn results, find the annotated same-strand upstream CDS in the
GBFF, extract the upstream region with the standard rule, and append the
rows to crtz_loci.tsv / crtz_upstream.fna with status ok_tblastn_rescued."""
import csv, json, os
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen21', 'work')


def revcomp(s):
    return str(Seq(s).reverse_complement())


def main():
    lst = {r['accession']: r for r in json.load(open(os.path.join(W, 'akiakane_list.json')))}
    rows = list(csv.DictReader(open(os.path.join(W, 'crtz_loci.tsv')), delimiter='\t'))
    fields = list(rows[0].keys())
    by_acc = {r['accession']: r for r in rows}
    regions = {}
    for acc, row in list(by_acc.items()):
        if row['status'] != 'crtz_not_found':
            continue
        out = os.path.join(W, 'rescue', f'{acc}.fna.tblastn.tsv')
        hits = [l.split('\t') for l in open(out) if l.strip()]
        # cluster hits by (contig, strand, approx locus)
        loci = defaultdict(list)
        for h in hits:
            s, e = int(h[6]), int(h[7])
            strand = 1 if s < e else -1
            loci[(h[1], strand, min(s, e) // 2000)].append(h)
        summaries = []
        for (contig, strand, _), hs in loci.items():
            best = max(hs, key=lambda x: float(x[9]))
            qcov = set()
            for h in hs:
                qcov.update(range(int(h[4]), int(h[5]) + 1))
            summaries.append({'contig': contig, 'strand': strand,
                              'start': min(min(int(h[6]), int(h[7])) for h in hs),
                              'end': max(max(int(h[6]), int(h[7])) for h in hs),
                              'best_bits': float(best[9]), 'qcov': len(qcov),
                              'n_hits': len(hs)})
        summaries.sort(key=lambda d: -d['best_bits'])
        print(f'== {acc} {lst[acc]["species"]}: {len(summaries)} loci')
        for s in summaries[:4]:
            print(f"   {s['contig']} {s['start']}-{s['end']} strand {s['strand']} "
                  f"best {s['best_bits']:.0f} bits, query coverage {s['qcov']} aa, "
                  f"{s['n_hits']} hits")
        top = summaries[0]
        gcf = lst[acc]['gcf']
        path = ''
        for base in (os.path.join(ROOT, 'screen19', 'work', 'gbff'),
                     os.path.join(W, 'gbff')):
            p = os.path.join(base, gcf, 'genomic.gbff')
            if os.path.exists(p):
                path = p
        rec = None
        for r in SeqIO.parse(path, 'genbank'):
            if r.id == top['contig']:
                rec = r
                break
        seq = str(rec.seq)
        gs, ge, strand = top['start'] - 1, top['end'], top['strand']  # 0-based half-open
        cds = [f for f in rec.features if f.type == 'CDS'
               and f.location.strand == strand]
        up, dist = None, None
        if strand == 1:
            cand = [f for f in cds if int(f.location.end) <= gs]
            if cand:
                up = max(cand, key=lambda f: int(f.location.end))
                dist = gs - int(up.location.end)
            useq = seq[max(0, gs - 1000):gs]
        else:
            cand = [f for f in cds if int(f.location.start) >= ge]
            if cand:
                up = min(cand, key=lambda f: int(f.location.start))
                dist = int(up.location.start) - ge
            useq = revcomp(seq[ge:ge + 1000])
        if up is not None and dist is not None and dist >= 0:
            region = useq[-(min(300, dist + 30)):]
        else:
            region = useq[-300:]
        row.update({'status': 'ok_tblastn_rescued',
                    'crtz_bits': f"tblastn {top['best_bits']:.0f}",
                    'crtz_contig': top['contig'], 'crtz_start': gs + 1,
                    'crtz_end': ge, 'crtz_strand': strand,
                    'up_neighbor': (up.qualifiers.get('protein_id', ['']) or
                                    up.qualifiers.get('gene', ['']))[0] if up else '',
                    'up_product': up.qualifiers.get('product', [''])[0] if up else '',
                    'up_dist': dist if dist is not None else '',
                    'up_same_strand': 1 if up is not None else 0,
                    'region_len': len(region),
                    'crtx_found': row['crtx_found'] or 'not_located'})
        if len(region) >= 40:
            regions[acc] = region
        else:
            row['status'] = 'region_too_short'
        print(f"   -> rescued: upstream {row['up_product']!r} dist={dist} "
              f"region={len(region)} bp")
    with open(os.path.join(W, 'crtz_loci.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(W, 'crtz_upstream.fna'), 'a') as fh:
        for acc, s in regions.items():
            fh.write(f'>{acc}\n{s}\n')
    print('rescued regions:', len(regions))


if __name__ == '__main__':
    main()
