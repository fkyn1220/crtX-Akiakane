#!/usr/bin/env python3
"""screen18: promoter-strength comparison.

Question (author): how does the own promoter of a standalone crtX (group C)
differ from the operon promoter that drives cluster-internal crtX, and can
expression strength be estimated from promoter sequence?

Sets:
  C   : crtX upstream regions, group C_standalone (screen9 groups, n=90)
  B   : crtX upstream regions, group B_cluster_head (n=150) -- crtX itself is
        the cluster head, so its upstream is also the operon promoter
  A   : crtX upstream regions, group A_cluster_internal (n=304) -- reference
        only (mostly the upstream gene's coding sequence, not a promoter)
  OP  : upstream region of the HEAD gene of the crtX-containing same-strand
        crt run, extracted for group A accessions from the raw GenBank
        windows -- the actual operon promoter driving cluster-internal crtX
  POS : screen9 positive controls (upstream of non-crtX cluster-head crt
        genes, one per window, n=453) -- reference
  NEG : screen9 negative controls (intergenic spacers, n=1077) -- background

Region extraction rules replicate screen9 exactly:
  crtX upstream: F2 upstream_1000.fna, truncated to min(300, spacer+30) when a
  same-strand upstream CDS exists with spacer >= 0, else last 300 bp.
  OP / POS: same truncation rule applied to the head gene in the .gb window;
  regions < 40 bp are dropped (as in screen9 POS).

Metrics per region (gene-oriented sequence, ATG at the 3' end):
  best10_mm / best35_mm : min mismatch of any hexamer vs TATAAT / TTGACA
  s9_pair               : screen9-definition pair exists (spacer 14-20, each
                          box mm <= 3); s9_pair_mm = its total mismatches
  scoring pair          : pair minimising mm35 + mm10 + 0.5*|spacer-17| over
                          spacer 13-21, no mismatch cutoff. Components:
                          p_mm35, p_mm10, p_spacer, spacer_dev=|spacer-17|,
                          ext10 (TG dinucleotide immediately 5' of the -10
                          hexamer), dist10 (bp from -10 hexamer end to ATG)
  at_frac               : AT fraction of the whole region
  up_at                 : AT fraction of the 50 bp immediately upstream of
                          the -35 hexamer (UP-element proxy; NA if <20 bp
                          available upstream of the -35 box)
  logodds               : simple consensus log-odds of the scoring pair:
                          per position log2(P_model(base)/P_bg(base)) with
                          P_model(consensus base)=0.70, others 0.10 each;
                          background = pooled base frequencies of all regions
  pss                   : composite promoter-strength score =
                          (6-p_mm35) + (6-p_mm10) - 0.5*spacer_dev
                          + (1 if ext10 else 0)
All scores are relative, sequence-only estimates. See screen18/結果.md.
Run with the project venv python.
"""
import csv, json, os, re, sys
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
S9 = os.path.join(ROOT, 'screen9', 'work')
WORK = os.path.join(ROOT, 'screen18', 'work')
RAW = os.path.join(SHARED, 'work', 'raw_windows')
os.makedirs(WORK, exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from fetch_neighborhoods import identify_crt  # noqa: E402

CONS35 = 'TTGACA'
CONS10 = 'TATAAT'


def safe(acc):
    return re.sub(r'[^A-Za-z0-9_.-]', '_', acc)


def mismatches(hexa, cons):
    return sum(1 for a, b in zip(hexa.upper(), cons) if a != b)


def revcomp(s):
    return str(Seq(s).reverse_complement())


# ---------------- region extraction ----------------

def load_upstream_fna():
    ups, name = {}, None
    for line in open(os.path.join(SHARED, 'upstream_1000.fna')):
        if line.startswith('>'):
            name = line[1:].split()[0]
            ups[name] = []
        else:
            ups[name].append(line.strip())
    return {k: ''.join(v) for k, v in ups.items()}


def crtx_region(acc, meta, ups):
    """Replicates run_screen9.py region extraction for a crtX accession."""
    seq = ups.get(acc, '')
    d = meta[acc].get('dist_upstream_samestrand_bp')
    d = int(d) if d not in ('', None) else None
    if d is not None and d >= 0:
        region_len = min(300, d + 30)
    else:
        region_len = 300
    return seq[-region_len:] if len(seq) >= region_len else seq


def upstream_of(seq, feat):
    start, end, strand = int(feat.location.start), int(feat.location.end), feat.location.strand
    if strand == 1:
        return str(seq[max(0, start - 1000):start])
    return revcomp(str(seq[end:end + 1000]))


def extract_operon_promoters(groups, status):
    """For group A accessions: walk from crtX upstream through the same-strand
    crt run in the .gb window; take the head gene's upstream region."""
    out = {}          # acc -> dict(seq, head_tag, run_len)
    fails = Counter()
    for acc, grp in sorted(groups.items()):
        if grp != 'A_cluster_internal':
            continue
        gb = os.path.join(RAW, safe(acc) + '.gb')
        if not os.path.exists(gb):
            fails['no_gb'] += 1
            continue
        try:
            rec = SeqIO.read(gb, 'genbank')
        except Exception:
            fails['gb_parse'] += 1
            continue
        seq = str(rec.seq)
        cds = sorted([f for f in rec.features if f.type == 'CDS'],
                     key=lambda f: (int(f.location.start), int(f.location.end)))
        tags = [identify_crt({'gene': f.qualifiers.get('gene', [None])[0],
                              'product': f.qualifiers.get('product', [''])[0]})
                for f in cds]
        prot = status.get(acc, {}).get('mapped_protein', acc).split('.')[0]
        xidx = None
        for i, f in enumerate(cds):
            if (f.qualifiers.get('protein_id', [''])[0]).split('.')[0] == prot:
                xidx = i
                break
        if xidx is None:
            fails['crtx_cds_not_found'] += 1
            continue
        strand = cds[xidx].location.strand
        # same-strand CDS in transcription order
        same = [i for i, f in enumerate(cds) if f.location.strand == strand]
        if strand == -1:
            same = same[::-1]
        pos = same.index(xidx)
        head_pos = pos
        while head_pos - 1 >= 0 and tags[same[head_pos - 1]]:
            head_pos -= 1
        if head_pos == pos:
            fails['head_is_crtx_itself'] += 1
            continue
        hidx = same[head_pos]
        run_len = pos - head_pos + 1
        # upstream same-strand neighbour of the head gene
        up_same = same[head_pos - 1] if head_pos - 1 >= 0 else None
        useq = upstream_of(seq, cds[hidx])
        if up_same is not None:
            f, u = cds[hidx], cds[up_same]
            if strand == 1:
                dist = int(f.location.start) - int(u.location.end)
            else:
                dist = int(u.location.start) - int(f.location.end)
            useq = useq[-(min(300, dist + 30)):] if dist >= 0 else useq[-300:]
        else:
            useq = useq[-300:]
        if len(useq) < 40:
            fails['region_too_short'] += 1
            continue
        out[acc] = {'seq': useq, 'head_tag': tags[hidx], 'run_len': run_len}
    return out, fails


# ---------------- metrics ----------------

def pair_metrics(seq, bg):
    """Return dict of promoter metrics for one gene-oriented region."""
    s = seq.upper()
    L = len(s)
    res = {'region_len': L}
    acgt = [c for c in s if c in 'ACGT']
    res['at_frac'] = round(sum(1 for c in acgt if c in 'AT') / len(acgt), 4) if acgt else ''
    if L < 30:
        return res
    mm10 = [(mismatches(s[i:i + 6], CONS10), i) for i in range(L - 5)]
    mm35 = [(mismatches(s[i:i + 6], CONS35), i) for i in range(L - 5)]
    res['best10_mm'] = min(m for m, _ in mm10)
    res['best35_mm'] = min(m for m, _ in mm35)
    # screen9-definition pair (spacer 14-20, each mm<=3, min total)
    s9 = None
    for m35, i35 in mm35:
        if m35 > 3:
            continue
        for m10, i10 in mm10:
            if m10 > 3:
                continue
            if 14 <= i10 - (i35 + 6) <= 20:
                tot = m35 + m10
                if s9 is None or tot < s9:
                    s9 = tot
    res['s9_pair'] = 1 if s9 is not None else 0
    res['s9_pair_mm'] = s9 if s9 is not None else ''
    # scoring pair: minimise mm35 + mm10 + 0.5*|spacer-17|, spacer 13-21
    best = None
    for m35, i35 in mm35:
        for m10, i10 in mm10:
            spacer = i10 - (i35 + 6)
            if 13 <= spacer <= 21:
                score = m35 + m10 + 0.5 * abs(spacer - 17)
                key = (score, m35 + m10, L - (i10 + 6))
                if best is None or key < best[0]:
                    best = (key, m35, i35, m10, i10, spacer)
    if best is None:
        return res
    _, m35, i35, m10, i10, spacer = best
    res['p_mm35'] = m35
    res['p_mm10'] = m10
    res['p_spacer'] = spacer
    res['spacer_dev'] = abs(spacer - 17)
    res['ext10'] = 1 if i10 >= 2 and s[i10 - 2:i10] == 'TG' else 0
    res['dist10'] = L - (i10 + 6)
    # UP-element proxy: AT fraction of <=50 bp immediately 5' of the -35 box
    if i35 >= 20:
        win = s[max(0, i35 - 50):i35]
        w = [c for c in win if c in 'ACGT']
        res['up_at'] = round(sum(1 for c in w if c in 'AT') / len(w), 4) if w else ''
    else:
        res['up_at'] = ''
    # simple consensus log-odds of the scoring pair
    def box_score(hexa, cons):
        tot = 0.0
        import math
        for base, cb in zip(hexa, cons):
            p_model = 0.70 if base == cb else 0.10
            tot += math.log2(p_model / bg.get(base, 0.25))
        return tot
    res['logodds'] = round(box_score(s[i35:i35 + 6], CONS35) +
                           box_score(s[i10:i10 + 6], CONS10), 3)
    res['pss'] = round((6 - m35) + (6 - m10) - 0.5 * abs(spacer - 17) +
                       (1 if res['ext10'] else 0), 2)
    res['hex35'] = s[i35:i35 + 6]
    res['hex10'] = s[i10:i10 + 6]
    return res


def main():
    groups = json.load(open(os.path.join(S9, 'groups.json')))['groups']
    status = json.load(open(os.path.join(SHARED, 'work', 'fetch_status.json')))
    meta = {r['accession']: r for r in
            csv.DictReader(open(os.path.join(SHARED, 'locus_metadata.tsv')), delimiter='\t')}
    ups = load_upstream_fna()

    regions = []  # dicts: set, accession, label, genus, taxon, seq
    gname = {'A_cluster_internal': 'A', 'B_cluster_head': 'B',
             'C_standalone': 'C', 'X_other': 'X'}
    for acc, grp in sorted(groups.items()):
        seq = crtx_region(acc, meta, ups)
        if len(seq) < 20:
            continue
        regions.append({'set': gname[grp], 'accession': acc, 'label': 'crtX',
                        'genus': meta[acc].get('genus', ''),
                        'taxon': meta[acc].get('taxon_group', ''), 'seq': seq})

    op, fails = extract_operon_promoters(groups, status)
    print('OP extracted:', len(op), 'fails:', dict(fails))
    print('OP head tags:', Counter(v['head_tag'] for v in op.values()))
    for acc, v in sorted(op.items()):
        regions.append({'set': 'OP', 'accession': acc, 'label': v['head_tag'],
                        'genus': meta[acc].get('genus', ''),
                        'taxon': meta[acc].get('taxon_group', ''), 'seq': v['seq']})

    # screen9 controls
    pos_by_acc = {}
    for rec in SeqIO.parse(os.path.join(S9, 'control_regions.fna'), 'fasta'):
        parts = rec.description.split('|')
        s = str(rec.seq)
        if parts[0] == 'POS':
            regions.append({'set': 'POS', 'accession': parts[1], 'label': parts[2],
                            'genus': '', 'taxon': '', 'seq': s})
            pos_by_acc.setdefault(parts[1], []).append((parts[2], s))
        elif parts[0] == 'NEG':
            regions.append({'set': 'NEG', 'accession': parts[1], 'label': '',
                            'genus': '', 'taxon': '', 'seq': s})
    # OP vs POS consistency: same accession + same head gene tag -> same seq?
    n_same = n_diff = n_na = 0
    for acc, v in op.items():
        cands = pos_by_acc.get(acc)
        if not cands:
            n_na += 1
            continue
        match = [s for tag, s in cands if tag == v['head_tag']]
        if not match:
            n_na += 1
        elif match[0] == v['seq']:
            n_same += 1
        else:
            n_diff += 1
    print(f'OP/POS consistency: identical={n_same} different={n_diff} no_match={n_na}')
    json.dump({'op_n': len(op), 'op_fails': dict(fails),
               'op_head_tags': dict(Counter(v['head_tag'] for v in op.values())),
               'op_pos_consistency': {'identical': n_same, 'different': n_diff,
                                      'no_match': n_na}},
              open(os.path.join(WORK, 'extraction_summary.json'), 'w'), indent=1)

    # background base frequencies over all regions
    cnt = Counter()
    for r in regions:
        cnt.update(c for c in r['seq'].upper() if c in 'ACGT')
    tot = sum(cnt.values())
    bg = {b: cnt[b] / tot for b in 'ACGT'}
    print('background:', {b: round(bg[b], 3) for b in 'ACGT'})

    rows = []
    for r in regions:
        m = pair_metrics(r['seq'], bg)
        rows.append({'set': r['set'], 'accession': r['accession'],
                     'label': r['label'], 'genus': r['genus'], 'taxon': r['taxon'],
                     **m})
    fields = ['set', 'accession', 'label', 'genus', 'taxon', 'region_len',
              'at_frac', 'best10_mm', 'best35_mm', 's9_pair', 's9_pair_mm',
              'p_mm35', 'p_mm10', 'p_spacer', 'spacer_dev', 'ext10', 'dist10',
              'up_at', 'logodds', 'pss', 'hex35', 'hex10']
    with open(os.path.join(WORK, 'metrics.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t',
                           extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    print('metrics rows:', len(rows), Counter(r['set'] for r in rows))


if __name__ == '__main__':
    main()
