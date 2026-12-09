#!/usr/bin/env python3
"""screen32 item 2: detail table for the 16 truly separated (Akiakane-type)
species: crtZ strand, flanking genes (synteny), distance to the crt cluster,
copy number. Sources: protein_matrix targets, genomes/*.faa coordinate
headers, tblastn coords (D cases), screen21 crtz_loci (copy numbers),
LC317092 record (query strain).
"""
import csv, json, os, re
from collections import OrderedDict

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
loci21 = {}
with open(os.path.join(ROOT, 'screen21', 'work', 'crtz_loci.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        loci21[r['accession']] = r

hdr_re = re.compile(r'^>([^|]+)\|([^|]+)\|([^:]+):(\d+)-(\d+)\((-?\d+)\)\s*(.*)$')

def parse_faa_headers(acc):
    path = os.path.join(ROOT, f'screen19/work/genomes/{acc}.faa')
    cds = []
    if not os.path.exists(path):
        return cds
    for line in open(path):
        if line.startswith('>'):
            m = hdr_re.match(line.rstrip('\n'))
            if m:
                pid, tag, contig, s, e, strand, rest = m.groups()
                prod = ''
                mp = re.search(r'product=(.*)$', rest)
                if mp: prod = mp.group(1)
                cds.append({'pid': pid, 'contig': contig, 'start': int(s),
                            'end': int(e), 'strand': int(strand), 'product': prod})
    return cds

def target_parse(t):
    if not t: return None
    m = re.match(r'([^|]+)\|([^|]+)\|([^:]+):(\d+)-(\d+)\((-?\d+)\)', t)
    if not m: return None
    pid, tag, contig, s, e, strand = m.groups()
    return {'pid': pid, 'contig': contig, 'start': int(s), 'end': int(e), 'strand': int(strand)}

rows = []
for acc in SEP:
    led, g, p = ledger[acc], gm[acc], pm[acc]
    row = {'accession': acc, 'species': led['species'], 'genus': led['genus'],
           'family': led['family'], 'crtZ_status': g['crtZ_status']}
    cds = parse_faa_headers(acc)
    xt = target_parse((p.get('crtx_verify_detail') or {}).get('target', ''))
    if acc == 'BBA66854.1':
        row.update({'crtZ_locus': 'LC317092.1:585-1055 (+), separate accession from cluster (LC317091.1)',
                    'crtZ_strand': '+ (on LC317092.1)', 'flank_up': 'LC317092.1 record: crtZ is the annotated CDS',
                    'flank_down': '', 'same_contig_as_cluster': 'no (separate accession)',
                    'dist_to_cluster': 'n/a (separate accession)', 'copies': '1 (query strain, by record)'})
        rows.append(row); continue
    zt = target_parse(p.get('crtZ_target', ''))
    if zt is None and g['crtZ_status'] == 'D':
        tbl = os.path.join(ROOT, f'screen19/work/tblastn/{acc}_crtZ.tsv')
        rr = [l.rstrip('\n').split('\t') for l in open(tbl)]
        contig = rr[0][1]
        lo = min(min(int(x[5]), int(x[6])) for x in rr)
        hi = max(max(int(x[5]), int(x[6])) for x in rr)
        strand = 1 if int(rr[0][5]) < int(rr[0][6]) else -1
        zt = {'pid': '(unannotated ORF)', 'contig': contig, 'start': lo, 'end': hi, 'strand': strand}
    row['crtZ_protein'] = zt['pid'] if zt else ''
    row['crtZ_locus'] = f"{zt['contig']}:{zt['start']}-{zt['end']}"
    row['crtZ_strand'] = '+' if zt['strand'] == 1 else '-'
    # flanks on the crtZ contig
    on = sorted([c for c in cds if c['contig'] == zt['contig']], key=lambda c: c['start'])
    up = [c for c in on if c['end'] < zt['start']][-2:]
    dn = [c for c in on if c['start'] > zt['end']][:2]
    fmt = lambda c: f"{c['product'][:45]} ({'+' if c['strand']==1 else '-'})"
    row['flank_up'] = ' ; '.join(fmt(c) for c in up)
    row['flank_down'] = ' ; '.join(fmt(c) for c in dn)
    if xt:
        row['crtX_contig'] = xt['contig']
        if xt['contig'] == zt['contig']:
            d = max(zt['start'], xt['start']) - min(zt['end'], xt['end'])
            row['same_contig_as_cluster'] = 'yes'
            row['dist_to_cluster'] = f'{max(d,0)} bp (crtZ-crtX gap)'
        else:
            row['same_contig_as_cluster'] = 'no'
            row['dist_to_cluster'] = f"different contig (assembly {g['contigs']} contigs)"
    l21 = loci21.get(acc)
    row['copies'] = l21['n_crtz_hits'] if l21 else 'see note'
    row['copy_note'] = (l21['crtz_copy_note'] if l21 else '')
    rows.append(row)

cols = ['accession', 'species', 'genus', 'family', 'crtZ_status', 'crtZ_protein',
        'crtZ_locus', 'crtZ_strand', 'flank_up', 'flank_down', 'crtX_contig',
        'same_contig_as_cluster', 'dist_to_cluster', 'copies', 'copy_note']
with open(os.path.join(OUT, 'separated16_detail.tsv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore')
    w.writeheader()
    for r in rows: w.writerow(r)
for r in rows:
    print(r['accession'], r['species'], '|', r.get('crtZ_locus', ''), r.get('crtZ_strand', ''),
          '| same contig:', r.get('same_contig_as_cluster', ''), '|', r.get('dist_to_cluster', ''),
          '| copies:', r.get('copies', ''))
    print('   up:', r.get('flank_up', '')[:130])
    print('   dn:', r.get('flank_down', '')[:130])
