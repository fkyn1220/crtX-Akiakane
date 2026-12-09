#!/usr/bin/env python3
"""screen9 part 2: control regions + statistics + k-mer enrichment.

POS control: upstream of non-crtX cluster-head crt genes inside the same windows.
NEG control: intergenic spacers >=150 bp in the same windows, not adjacent to crtX.
Statistics: Fisher exact tests comparing promoter-pair detection rates across
crtX groups and controls; 6-mer enrichment of group C vs NEG (Fisher + BH).
Run with venv python (Biopython, scipy).
"""
import csv, json, os, re, sys
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
from scipy.stats import fisher_exact

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen9', 'work')
RAW = os.path.join(SHARED, 'work', 'raw_windows')
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from fetch_neighborhoods import identify_crt  # noqa: E402
sys.path.insert(0, WORK)
from run_screen9 import scan_region  # noqa: E402

def safe(acc):
    return re.sub(r'[^A-Za-z0-9_.-]', '_', acc)

def revcomp(s):
    return str(Seq(s).reverse_complement())

def upstream_of(seq, feat):
    """Return (upstream_seq_gene_orientation, intergenic_len_same_strand)."""
    start, end, strand = int(feat.location.start), int(feat.location.end), feat.location.strand
    if strand == 1:
        return str(seq[max(0, start - 1000):start]), start
    return revcomp(str(seq[end:end + 1000])), len(seq) - end

def main():
    groups = json.load(open(os.path.join(WORK, 'groups.json')))['groups']
    status = json.load(open(os.path.join(SHARED, 'work', 'fetch_status.json')))
    pos_regions = []   # (acc, gene, seq)
    neg_regions = []   # (acc, seq)
    for acc, grp in groups.items():
        gb = os.path.join(RAW, safe(acc) + '.gb')
        if not os.path.exists(gb):
            continue
        try:
            rec = SeqIO.read(gb, 'genbank')
        except Exception:
            continue
        seq = str(rec.seq)
        cds = sorted([f for f in rec.features if f.type == 'CDS'],
                     key=lambda f: (int(f.location.start), int(f.location.end)))
        tags = []
        for f in cds:
            q = f.qualifiers
            tags.append(identify_crt({'gene': q.get('gene', [None])[0],
                                      'product': q.get('product', [''])[0]}))
        # find crtX index
        prot = status[acc].get('mapped_protein', acc).split('.')[0]
        xidx = None
        for i, f in enumerate(cds):
            if (f.qualifiers.get('protein_id', [''])[0]).split('.')[0] == prot:
                xidx = i
                break
        if xidx is None:
            continue
        # POS: non-crtX crt gene that is cluster head in its orientation
        for i, f in enumerate(cds):
            if i == xidx or not tags[i]:
                continue
            strand = f.location.strand
            # downstream same-strand crt?
            rng = range(i + 1, len(cds)) if strand == 1 else range(i - 1, -1, -1)
            down_crt = any(tags[j] and cds[j].location.strand == strand for j in rng)
            # upstream same-strand neighbour
            urng = range(i - 1, -1, -1) if strand == 1 else range(i + 1, len(cds))
            up_same = None
            for j in urng:
                if cds[j].location.strand == strand:
                    up_same = j
                    break
            up_is_crt = up_same is not None and bool(tags[up_same])
            if down_crt and not up_is_crt:
                useq, _ = upstream_of(seq, f)
                if up_same is not None:
                    gstart = int(f.location.start) if strand == 1 else None
                    if strand == 1:
                        dist = int(f.location.start) - int(cds[up_same].location.end)
                    else:
                        dist = int(cds[up_same].location.start) - int(f.location.end)
                    useq = useq[-(min(300, dist + 30)):] if dist >= 0 else useq[-300:]
                else:
                    useq = useq[-300:]
                if len(useq) >= 40:
                    pos_regions.append((acc, tags[i], useq))
                break  # one POS per window is enough
        # NEG: intergenic spacers >=150 bp not adjacent to crtX
        for i in range(len(cds) - 1):
            if i == xidx or i + 1 == xidx:
                continue
            a, b = cds[i], cds[i + 1]
            gap = int(b.location.start) - int(a.location.end)
            if gap >= 150:
                spacer = seq[int(a.location.end):int(b.location.start)]
                neg_regions.append((acc, spacer[-300:]))
            if len([n for n in neg_regions if n[0] == acc]) >= 2:
                break
    print(f'POS regions: {len(pos_regions)}; NEG regions: {len(neg_regions)}')
    with open(os.path.join(WORK, 'control_regions.fna'), 'w') as fh:
        for i, (acc, gene, s) in enumerate(pos_regions):
            fh.write(f'>POS|{acc}|{gene}|{i}\n{s}\n')
        for i, (acc, s) in enumerate(neg_regions):
            fh.write(f'>NEG|{acc}|{i}\n{s}\n')
    pos_scan = [scan_region(s) for _, _, s in pos_regions]
    neg_scan = [scan_region(s) for _, s in neg_regions]
    def pair_rate(scans, max_mm=3):
        n = len(scans)
        k = sum(1 for r in scans if r['pair'] and r['pair']['mm_sum'] <= max_mm)
        return k, n
    def box10_rate(scans, max_mm=1):
        n = len(scans)
        k = sum(1 for r in scans if r['best10'] and r['best10']['mm'] <= max_mm)
        return k, n
    # crtX groups
    rows = list(csv.DictReader(open(os.path.join(WORK, 'motif_scan_crtx.tsv')), delimiter='\t'))
    grp_rows = defaultdict(list)
    for r in rows:
        grp_rows[r['group']].append(r)
    def grp_pair_rate(rs, max_mm=3):
        n = len(rs)
        k = sum(1 for r in rs if r['pair_mm_sum'] != '' and int(r['pair_mm_sum']) <= max_mm)
        return k, n
    def grp_box10_rate(rs, max_mm=1):
        n = len(rs)
        k = sum(1 for r in rs if r['best10_mm'] != '' and int(r['best10_mm']) <= max_mm)
        return k, n
    summary = {}
    box10 = {}
    for g, rs in grp_rows.items():
        summary[g] = grp_pair_rate(rs)
        box10[g] = grp_box10_rate(rs)
    summary['POS_control'] = pair_rate(pos_scan)
    summary['NEG_control'] = pair_rate(neg_scan)
    box10['POS_control'] = box10_rate(pos_scan)
    box10['NEG_control'] = box10_rate(neg_scan)
    print('promoter-pair (mm_sum<=3) rates:', summary)
    print('strong -10 box (mm<=1) rates:', box10)
    tests = {}
    ref = summary.get('C_standalone')
    for g in ('A_cluster_internal', 'B_cluster_head', 'X_other', 'POS_control', 'NEG_control'):
        if g in summary and ref:
            a, n1 = summary[g]
            c, n2 = ref
            odds, p = fisher_exact([[a, n1 - a], [c, n2 - c]])
            tests[f'{g}_vs_C'] = {'odds_ratio': round(odds, 3), 'p': p}
    print('Fisher tests vs C:', tests)
    json.dump({'pair_rates_mm_le3': {k: {'with_pair': v[0], 'n': v[1]} for k, v in summary.items()},
               'strong_box10_rates_mm_le1': {k: {'with_box': v[0], 'n': v[1]} for k, v in box10.items()},
               'fisher_vs_C': tests},
              open(os.path.join(WORK, 'control_stats.json'), 'w'), indent=1)

    # ---- 6-mer enrichment: group C regions vs NEG
    ups = {}
    name = None
    for line in open(os.path.join(SHARED, 'upstream_1000.fna')):
        if line.startswith('>'):
            name = line[1:].split()[0]
            ups[name] = []
        else:
            ups[name].append(line.strip())
    ups = {k: ''.join(v) for k, v in ups.items()}
    meta = {r['accession']: r for r in csv.DictReader(open(os.path.join(SHARED, 'locus_metadata.tsv')), delimiter='\t')}
    c_seqs = []
    for acc, g in groups.items():
        if g != 'C_standalone':
            continue
        s = ups.get(acc, '')
        d = meta[acc].get('dist_upstream_samestrand_bp')
        if d not in ('', None) and int(d) >= 0:
            s = s[-(min(300, int(d) + 30)):]
        else:
            s = s[-300:]
        if len(s) >= 40:
            c_seqs.append(s)
    neg_seqs = [s for _, s in neg_regions if len(s) >= 40]
    def kmers(seqs, k=6):
        c = Counter()
        tot = 0
        for s in seqs:
            seen = set()
            for i in range(len(s) - k + 1):
                km = s[i:i + k].upper()
                if set(km) <= set('ACGT'):
                    seen.add(km)
            for km in seen:
                c[km] += 1
            tot += 1
        return c, tot
    cc, nc = kmers(c_seqs)
    cn, nn = kmers(neg_seqs)
    results = []
    for km, a in cc.items():
        b = cn.get(km, 0)
        if a + b < 10:
            continue
        odds, p = fisher_exact([[a, nc - a], [b, nn - b]])
        results.append((km, a, nc, b, nn, odds, p))
    results.sort(key=lambda x: x[6])
    # BH correction
    m = len(results)
    adj = []
    prev = 1.0
    for i, r in enumerate(sorted(results, key=lambda x: x[6], reverse=True)):
        rank = m - i
        q = min(prev, r[6] * m / rank)
        prev = q
        adj.append((r[0], q))
    qmap = dict(adj)
    with open(os.path.join(WORK, 'kmer_enrichment_C_vs_NEG.tsv'), 'w') as fh:
        fh.write('kmer\tin_C\tN_C\tin_NEG\tN_NEG\todds_ratio\tp\tq_BH\n')
        for km, a, n1, b, n2, odds, p in results[:100]:
            fh.write(f'{km}\t{a}\t{n1}\t{b}\t{n2}\t{odds:.2f}\t{p:.3g}\t{qmap[km]:.3g}\n')
    print(f'k-mer enrichment done: C regions={nc}, NEG regions={nn}, tested kmers={m}')
    print('top enriched:', [(r[0], r[1], r[3], round(r[5], 2)) for r in results[:10]])

if __name__ == '__main__':
    main()
