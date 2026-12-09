#!/usr/bin/env python3
"""screen32 item 2 (final): detail table for the 16 separated species using
the verified crtZ coordinates from locus16 (protein target for P, tblastn
envelope for D). Flanks are re-derived from genomes/*.faa coordinate
headers around the CORRECT crtZ span.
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
loci21 = {}
with open(os.path.join(ROOT, 'screen21', 'work', 'crtz_loci.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        loci21[r['accession']] = r
locus = {}
with open(os.path.join(OUT, 'separated16_locus.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        locus[r['accession']] = r

hdr_re = re.compile(r'^>([^|]+)\|([^|]+)\|([^:]+):(\d+)-(\d+)\((-?\d+)\)\s*(.*)$')
def parse_faa(acc):
    path = os.path.join(ROOT, f'screen19/work/genomes/{acc}.faa')
    cds = []
    if not os.path.exists(path):
        return cds
    for line in open(path):
        if line.startswith('>'):
            m = hdr_re.match(line.rstrip('\n'))
            if m:
                pid, tag, contig, s, e, strand, rest = m.groups()
                mp = re.search(r'product=(.*)$', rest)
                cds.append({'pid': pid, 'contig': contig, 'start': int(s), 'end': int(e),
                            'strand': int(strand), 'product': mp.group(1) if mp else ''})
    return cds

def zcoords(acc):
    if gm[acc]['crtZ_status'] == 'D':
        rr = [l.rstrip('\n').split('\t') for l in open(os.path.join(ROOT, f'screen19/work/tblastn/{acc}_crtZ.tsv'))]
        contig = rr[0][1]
        lo = min(min(int(x[5]), int(x[6])) for x in rr)
        hi = max(max(int(x[5]), int(x[6])) for x in rr)
        strand = 1 if int(rr[0][5]) < int(rr[0][6]) else -1
        return contig, lo, hi, strand
    m = re.match(r'([^|]+)\|([^|]+)\|([^:]+):(\d+)-(\d+)\((-?\d+)\)', pm[acc].get('crtZ_target', ''))
    return m.group(3), int(m.group(4)), int(m.group(5)), int(m.group(6))

rows = []
for acc in SEP:
    led = ledger[acc]
    L = locus[acc]
    row = {'accession': acc, 'species': led['species'], 'genus': led['genus'],
           'family': led['family'], 'crtZ_evidence': gm[acc]['crtZ_status'],
           'crtZ_locus(GCF coords)': L.get('crtZ_locus', ''),
           'nearest_cluster_gene': L.get('nearest_cluster_gene', ''),
           'gap_to_cluster_bp': L.get('gap_bp', ''),
           'position_vs_cluster': L.get('crtZ_position', ''),
           'crtZ_strand_vs_cluster': L.get('crtZ_strand_vs_cluster', '')}
    if acc == 'BBA66854.1':
        row['flank_upstream'] = 'crtZ は LC317092.1 上の単独 CDS として登録（Fukaya et al. 2018）'
        row['flank_downstream'] = ''
        row['crtZ_copies'] = '1（登録上）'
        row['note'] = 'クラスターは別アクセッション LC317091.1。ゲノム上の距離は2つの登録からは測れない'
        rows.append(row); continue
    contig, zs, ze, zstrand = zcoords(acc)
    cds = parse_faa(acc)
    on = sorted([c for c in cds if c['contig'] == contig], key=lambda c: c['start'])
    up = [c for c in on if c['end'] < zs][-2:]
    dn = [c for c in on if c['start'] > ze][:2]
    fmt = lambda c: f"{c['product'][:42]} ({'+' if c['strand'] == 1 else '−'})"
    row['flank_upstream'] = ' ; '.join(fmt(c) for c in up)
    row['flank_downstream'] = ' ; '.join(fmt(c) for c in dn)
    l21 = loci21.get(acc)
    row['crtZ_copies'] = (l21['n_crtz_hits'] if l21 and l21['status'] == 'ok'
                          else '1（最良ヒット座位のみ確認）')
    row['note'] = (l21['crtz_copy_note'] if l21 else '')
    rows.append(row)

cols = ['accession', 'species', 'genus', 'family', 'crtZ_evidence', 'crtZ_locus(GCF coords)',
        'nearest_cluster_gene', 'gap_to_cluster_bp', 'position_vs_cluster',
        'crtZ_strand_vs_cluster', 'flank_upstream', 'flank_downstream', 'crtZ_copies', 'note']
with open(os.path.join(OUT, 'separated16_detail.tsv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore')
    w.writeheader()
    for r in rows: w.writerow(r)
print('written separated16_detail.tsv:', len(rows), 'rows')
for r in rows:
    print(r['accession'], r['species'], '| nearest', r['nearest_cluster_gene'], 'gap', r['gap_to_cluster_bp'],
          '| up:', r['flank_upstream'][:80], '| dn:', r['flank_downstream'][:80])
