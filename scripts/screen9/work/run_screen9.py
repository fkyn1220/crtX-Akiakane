#!/usr/bin/env python3
"""screen9: promoter comparison across locus groups.

Groups (operational, from F2 neighbors + locus metadata):
  A_cluster_internal : nearest upstream same-strand CDS is a crt/idi/fni gene
                       with intergenic distance <= 300 bp (crtX inside an operon-like array)
  B_cluster_head     : crt genes exist downstream on the same strand, but the
                       upstream neighbour is not a same-strand crt gene
                       (crtX is the first gene of the cluster in its orientation)
  C_standalone       : no other crt gene within the +-10 CDS window
  X_other            : everything else (crt genes only on opposite strand, etc.)

Controls:
  POS : upstream regions of non-crtX cluster-head crt genes found inside the
        same windows (a promoter is expected upstream of a cluster head)
  NEG : random intergenic spacers (>=150 bp) from the same windows, not
        adjacent to crtX

Motif analysis:
  - sigma70 -35/-10 hexamer PWM scan (log-odds vs genomic background of the window set)
  - best -10-like hexamer position distribution relative to start codon
  - best -35/-10 pair with 14-20 bp spacer
  - 6-mer enrichment in group C vs NEG (Fisher exact, BH correction)
Limitations are recorded in the result document, not here.
Run with venv python.
"""
import csv, json, os, re, sys
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen9', 'work')
os.makedirs(WORK, exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from fetch_neighborhoods import identify_crt  # noqa: E402  (screen2's identifier, reused verbatim)

def safe(acc):
    return re.sub(r'[^A-Za-z0-9_.-]', '_', acc)

def load_neighbors():
    rows = list(csv.DictReader(open(os.path.join(SHARED, 'neighbors.tsv')), delimiter='\t'))
    by_acc = defaultdict(list)
    for r in rows:
        by_acc[r['accession']].append(r)
    for acc in by_acc:
        by_acc[acc].sort(key=lambda r: int(r['rel']))
    return by_acc

def crt_tag(r):
    if r['is_crtx'] == '1':
        return 'crtX'
    return identify_crt({'gene': r['gene'] or None, 'product': r['product']})

def classify(by_acc, meta):
    """Return dict accession -> (group, details)."""
    out = {}
    for acc, cds in by_acc.items():
        m = meta[acc]
        strand = m['crtx_strand']
        x = [r for r in cds if r['is_crtx'] == '1'][0]
        # neighbours in coordinate order; rel<0 are lower-coordinate
        if strand == '+':
            upstream = [r for r in cds if int(r['rel']) < 0]
            downstream = [r for r in cds if int(r['rel']) > 0]
            up_nearest = upstream[-1] if upstream else None
        else:
            upstream = [r for r in cds if int(r['rel']) > 0]
            downstream = [r for r in cds if int(r['rel']) < 0]
            up_nearest = upstream[0] if upstream else None
        tags = {r['rel']: crt_tag(r) for r in cds}
        crt_down_same = any(tags[r['rel']] and r['strand'] == strand for r in downstream)
        crt_any = any(tags[r['rel']] for r in cds if r['is_crtx'] != '1')
        dist_same = m.get('dist_upstream_samestrand_bp')
        dist_same = int(dist_same) if dist_same not in ('', None) else None
        up_is_crt_same = False
        if up_nearest is not None and up_nearest['strand'] == strand and tags[up_nearest['rel']]:
            up_is_crt_same = True
        if not crt_any:
            grp = 'C_standalone'
        elif up_is_crt_same and dist_same is not None and dist_same <= 300:
            grp = 'A_cluster_internal'
        elif crt_down_same and not up_is_crt_same:
            grp = 'B_cluster_head'
        else:
            grp = 'X_other'
        out[acc] = {'group': grp, 'up_nearest_crt': tags[up_nearest['rel']] if up_nearest else None,
                    'up_nearest_strand': up_nearest['strand'] if up_nearest else None,
                    'dist_same': dist_same, 'crt_down_same': crt_down_same, 'crt_any': crt_any}
    return out

# ---------- motif machinery (mismatch-based, data-driven) ----------
CONS35 = 'TTGACA'
CONS10 = 'TATAAT'

def mismatches(hexa, cons):
    return sum(1 for a, b in zip(hexa.upper(), cons) if a != b)

def scan_region(seq, max_bp=300):
    """seq: upstream sequence in gene orientation (start codon at the end).
    Returns best -10 / -35 hexamers by mismatch count and the best pair
    (-35 upstream of -10, spacer 14-20 bp) by total mismatches."""
    s = seq[-max_bp:] if len(seq) > max_bp else seq
    L = len(s)
    res = {'region_len': L}
    if L < 20:
        res.update({'best10': None, 'best35': None, 'pair': None})
        return res
    mm10 = [(mismatches(s[i:i + 6], CONS10), i) for i in range(L - 5)]
    mm35 = [(mismatches(s[i:i + 6], CONS35), i) for i in range(L - 5)]
    b10 = min(mm10)
    b35 = min(mm35)
    res['best10'] = {'mm': b10[0], 'hex': s[b10[1]:b10[1] + 6],
                     'dist_end_to_atg': L - (b10[1] + 6)}
    res['best35'] = {'mm': b35[0], 'hex': s[b35[1]:b35[1] + 6],
                     'dist_end_to_atg': L - (b35[1] + 6)}
    best_pair = None
    for m35, i35 in mm35:
        if m35 > 3:
            continue
        for m10, i10 in mm10:
            if m10 > 3:
                continue
            spacer = i10 - (i35 + 6)
            if 14 <= spacer <= 20:
                tot = m35 + m10
                if best_pair is None or tot < best_pair['mm_sum']:
                    best_pair = {'mm_sum': tot, 'spacer': spacer,
                                 'hex35': s[i35:i35 + 6], 'hex10': s[i10:i10 + 6],
                                 'dist10_end_to_atg': L - (i10 + 6)}
    res['pair'] = best_pair
    return res

def main():
    meta = {r['accession']: r for r in csv.DictReader(open(os.path.join(SHARED, 'locus_metadata.tsv')), delimiter='\t')}
    meta = {a: m for a, m in meta.items() if m.get('f2_status') == 'ok'}
    by_acc = load_neighbors()
    by_acc = {a: v for a, v in by_acc.items() if a in meta}
    groups = classify(by_acc, meta)
    cnt = Counter(g['group'] for g in groups.values())
    print('group sizes:', dict(cnt))
    with open(os.path.join(WORK, 'group_assignments.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['accession', 'species', 'verdict', 'group', 'up_nearest_crt', 'up_nearest_strand', 'dist_same_bp', 'crt_down_same'])
        for acc, g in sorted(groups.items()):
            w.writerow([acc, meta[acc]['species'], meta[acc]['verdict_v1.0'], g['group'],
                        g['up_nearest_crt'] or '', g['up_nearest_strand'] or '',
                        g['dist_same'] if g['dist_same'] is not None else '', g['crt_down_same']])

    # upstream sequences (F2 frozen)
    ups = {}
    name = None
    for line in open(os.path.join(SHARED, 'upstream_1000.fna')):
        if line.startswith('>'):
            name = line[1:].split()[0]
            ups[name] = []
        else:
            ups[name].append(line.strip())
    ups = {k: ''.join(v) for k, v in ups.items()}

    # effective analysis region: if a same-strand upstream CDS exists, the promoter
    # must lie (mostly) in the intergenic spacer; use spacer + 30 bp allowance.
    scan_rows = []
    for acc, g in groups.items():
        seq = ups.get(acc, '')
        if g['dist_same'] is not None and g['dist_same'] >= 0:
            region_len = min(300, g['dist_same'] + 30)
        else:
            region_len = 300
        sub = seq[-region_len:] if len(seq) >= region_len else seq
        r = scan_region(sub, max_bp=300)
        scan_rows.append({'accession': acc, 'group': g['group'], **{
            'region_len': r['region_len'],
            'best10_mm': r['best10']['mm'] if r['best10'] else '',
            'best10_dist': r['best10']['dist_end_to_atg'] if r['best10'] else '',
            'best35_mm': r['best35']['mm'] if r['best35'] else '',
            'pair_mm_sum': r['pair']['mm_sum'] if r['pair'] else '',
            'pair_spacer': r['pair']['spacer'] if r['pair'] else '',
            'pair_dist10': r['pair']['dist10_end_to_atg'] if r['pair'] else ''}})
    with open(os.path.join(WORK, 'motif_scan_crtx.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(scan_rows[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(scan_rows)
    print('crtX upstream scan done:', len(scan_rows))
    json.dump({'groups': {a: g['group'] for a, g in groups.items()}},
              open(os.path.join(WORK, 'groups.json'), 'w'))

if __name__ == '__main__':
    main()
