#!/usr/bin/env python3
"""screen21: locate the separated crtZ in each Akiakane-type genome (n=242),
extract its upstream region with the screen9/screen18 rule, and record the
upstream context.

Identification is sequence-based (screen15/16 lesson): CDS protein sequences
from the assembly GBFF are searched with the screen4 profiles
(crtE/crtB/crtI/crtY/crtZ). Calibrated cutoffs: crtZ >= 150 bits
(screen8/15/16), crtB/crtI/crtY >= 300 bits (screen4). crtE cross-reacts
broadly, so it is reported but never used alone to call a neighbour 'crt'.

Primary crtZ = best crtZ hit >= 150 bits. Additional hits >= 150 are
recorded as extra copies. crtX CDS is matched by protein_id ==
locus_metadata.mapped_protein (fallback: locus_metadata absolute
coordinates on the nuc_acc record).

Region rule (identical to screen9/screen18): gene-oriented upstream
sequence; if a same-strand upstream CDS exists with intergenic distance
d >= 0, region = last min(300, d+30) bp; else last 300 bp.
Regions < 40 bp are flagged and excluded from metrics (as screen18 OP).
"""
import csv, json, os, re, subprocess, sys
from collections import Counter

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen21', 'work')
HMMSEARCH = '/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin/hmmsearch'
PROFILES = {g: os.path.join(ROOT, 'screen4', 'work', 'profiles', f'{g}.hmm')
            for g in ('crtE', 'crtB', 'crtI', 'crtY', 'crtZ')}
CUTOFF = {'crtZ': 150.0, 'crtB': 300.0, 'crtI': 300.0, 'crtY': 300.0}

sys.path.insert(0, os.path.join(ROOT, '.venv', 'lib'))
from Bio import SeqIO  # noqa: E402
from Bio.Seq import Seq  # noqa: E402


def revcomp(s):
    return str(Seq(s).reverse_complement())


def gbff_path(row):
    gcf = row['gcf']
    if not gcf:
        return ''
    for base in (os.path.join(ROOT, 'screen19', 'work', 'gbff'),
                 os.path.join(W, 'gbff')):
        p = os.path.join(base, gcf, 'genomic.gbff')
        if os.path.exists(p):
            return p
    return ''


def run_hmm(profiles, fasta, tag):
    """Return {seqid: {gene: best full-sequence bits}}."""
    hits = {}
    for gene, prof in profiles.items():
        tbl = os.path.join(W, 'hmm', f'{tag}_{gene}.tbl')
        os.makedirs(os.path.dirname(tbl), exist_ok=True)
        subprocess.run([HMMSEARCH, '--tblout', tbl, '--noali', prof, fasta],
                       capture_output=True, text=True, check=True)
        for line in open(tbl):
            if line.startswith('#') or not line.strip():
                continue
            f = line.split()
            sid, bits = f[0], float(f[5])
            if sid not in hits or bits > hits[sid].get(gene, -1):
                hits.setdefault(sid, {})[gene] = bits
    return hits


def main():
    rows = json.load(open(os.path.join(W, 'akiakane_list.json')))
    meta = {r['accession']: r for r in
            csv.DictReader(open(os.path.join(ROOT, 'shared', 'locus_metadata.tsv')),
                           delimiter='\t')}
    out_rows, regions = [], {}
    fails = Counter()
    for i, row in enumerate(rows):
        acc = row['accession']
        rec_out = {'accession': acc, 'species': row['species'],
                   'family': row['family'], 'genus': row['genus'],
                   'taxon_group': row['taxon_group'], 'gcf': row['gcf'],
                   'status': '', 'n_crtz_hits': 0, 'crtz_bits': '',
                   'crtz_protein_id': '', 'crtz_contig': '', 'crtz_start': '',
                   'crtz_end': '', 'crtz_strand': '', 'crtz_copy_note': '',
                   'up_neighbor': '', 'up_product': '', 'up_crt_tag': '',
                   'up_dist': '', 'up_same_strand': '', 'region_len': '',
                   'dist_to_crtx_bp': '', 'crtx_found': ''}
        path = gbff_path(row)
        if not path:
            rec_out['status'] = 'no_gbff'
            fails['no_gbff'] += 1
            out_rows.append(rec_out)
            continue
        try:
            records = list(SeqIO.parse(path, 'genbank'))
        except Exception as e:
            rec_out['status'] = f'gbff_parse_error:{e}'
            fails['parse'] += 1
            out_rows.append(rec_out)
            continue
        # collect CDS with protein sequences
        cds = []  # dicts: rid, idx, start, end, strand, protein_id, gene, product, seq
        for rid, rec in enumerate(records):
            for f in rec.features:
                if f.type != 'CDS':
                    continue
                prot = f.qualifiers.get('translation', [None])[0]
                if not prot:
                    continue
                cds.append({'rid': rid, 'idx': len(cds),
                            'start': int(f.location.start),
                            'end': int(f.location.end),
                            'strand': f.location.strand,
                            'protein_id': f.qualifiers.get('protein_id', [''])[0],
                            'gene': f.qualifiers.get('gene', [''])[0],
                            'product': f.qualifiers.get('product', [''])[0],
                            'seq': prot})
        if not cds:
            rec_out['status'] = 'no_cds'
            fails['no_cds'] += 1
            out_rows.append(rec_out)
            continue
        fasta = os.path.join(W, 'hmm', f'{acc}.faa')
        os.makedirs(os.path.dirname(fasta), exist_ok=True)
        with open(fasta, 'w') as fh:
            for c in cds:
                fh.write(f">{c['idx']}\n{c['seq']}\n")
        hits = run_hmm(PROFILES, fasta, acc)
        os.remove(fasta)
        for c in cds:
            c['hmm'] = hits.get(str(c['idx']), {})
        z_hits = [c for c in cds if c['hmm'].get('crtZ', 0) >= CUTOFF['crtZ']]
        z_hits.sort(key=lambda c: -c['hmm']['crtZ'])
        rec_out['n_crtz_hits'] = len(z_hits)
        if not z_hits:
            # record best sub-threshold hit for transparency
            best = max(cds, key=lambda c: c['hmm'].get('crtZ', -1))
            rec_out['crtz_bits'] = best['hmm'].get('crtZ', '')
            rec_out['status'] = 'crtz_not_found'
            fails['crtz_not_found'] += 1
            out_rows.append(rec_out)
            continue
        z = z_hits[0]
        rec_out['crtz_bits'] = z['hmm']['crtZ']
        rec_out['crtz_protein_id'] = z['protein_id']
        rec = records[z['rid']]
        rec_out['crtz_contig'] = rec.id
        rec_out['crtz_start'] = z['start'] + 1
        rec_out['crtz_end'] = z['end']
        rec_out['crtz_strand'] = z['strand']
        if len(z_hits) > 1:
            rec_out['crtz_copy_note'] = ';'.join(
                f"{c['protein_id']}:{c['hmm']['crtZ']:.1f}bits@{rec.id if False else records[c['rid']].id}"
                for c in z_hits[1:])
        # crtX position: protein_id match, else locus_metadata coordinates
        m = meta.get(acc, {})
        want = (row['mapped_protein'] or '').split('.')[0]
        x = None
        for c in cds:
            if want and c['protein_id'].split('.')[0] == want:
                x = c
                break
        if x is not None:
            rec_out['crtx_found'] = 'protein_id'
            if x['rid'] == z['rid']:
                rec_out['dist_to_crtx_bp'] = min(
                    abs(z['start'] - x['end']), abs(x['start'] - z['end'])) \
                    if (z['end'] < x['start'] or x['end'] < z['start']) else 0
        elif m.get('nuc_acc') and m.get('crtx_abs_start'):
            rec_out['crtx_found'] = 'locus_metadata_coords'
            if rec.id == m['nuc_acc']:
                xs, xe = int(m['crtx_abs_start']) - 1, int(m['crtx_abs_end'])
                if z['end'] < xs or xe < z['start']:
                    rec_out['dist_to_crtx_bp'] = min(abs(z['start'] - xe),
                                                    abs(xs - z['end']))
                else:
                    rec_out['dist_to_crtx_bp'] = 0
        else:
            rec_out['crtx_found'] = 'not_located'
        # same-strand upstream neighbour of crtZ
        same = [c for c in cds if c['rid'] == z['rid'] and c['strand'] == z['strand']
                and c['idx'] != z['idx']]
        up = None
        if z['strand'] == 1:
            cand = [c for c in same if c['end'] <= z['start']]
            if cand:
                up = max(cand, key=lambda c: c['end'])
                dist = z['start'] - up['end']
            else:
                dist = None
        else:
            cand = [c for c in same if c['start'] >= z['end']]
            if cand:
                up = min(cand, key=lambda c: c['start'])
                dist = up['start'] - z['end']
            else:
                dist = None
        seq = str(rec.seq)
        if z['strand'] == 1:
            useq = seq[max(0, z['start'] - 1000):z['start']]
        else:
            useq = revcomp(seq[z['end']:z['end'] + 1000])
        if up is not None:
            rec_out['up_neighbor'] = up['protein_id'] or up['gene']
            rec_out['up_product'] = up['product']
            rec_out['up_dist'] = dist
            rec_out['up_same_strand'] = 1
            tags = [g for g in ('crtB', 'crtI', 'crtY', 'crtZ')
                    if up['hmm'].get(g, 0) >= CUTOFF[g]]
            rec_out['up_crt_tag'] = '+'.join(tags)
            region = useq[-(min(300, dist + 30)):] if dist >= 0 else useq[-300:]
        else:
            rec_out['up_same_strand'] = 0
            region = useq[-300:]
            rec_out['up_crt_tag'] = ''
        rec_out['region_len'] = len(region)
        if len(region) < 40:
            rec_out['status'] = 'region_too_short'
            fails['region_too_short'] += 1
        else:
            rec_out['status'] = 'ok'
            regions[acc] = region
        out_rows.append(rec_out)
        if i % 50 == 0:
            print(f'{i}/{len(rows)}', flush=True)
    fields = list(out_rows[0].keys())
    with open(os.path.join(W, 'crtz_loci.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
        w.writeheader()
        w.writerows(out_rows)
    with open(os.path.join(W, 'crtz_upstream.fna'), 'w') as fh:
        for acc, s in regions.items():
            fh.write(f'>{acc}\n{s}\n')
    print('status:', Counter(r['status'] for r in out_rows))
    print('fails:', dict(fails))
    print('regions extracted:', len(regions))


if __name__ == '__main__':
    main()
