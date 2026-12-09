#!/usr/bin/env python3
"""screen8 part 1: locus classification for ALL F2 positives (extends screen2's
208 to the full ledger v1.0 positive set), mobile-element proximity scan,
plasmid flags, and local GC deviation (crtX CDS vs neighbouring CDSs).

Locus types follow the research-plan Phase 3 scheme, cross-tabulated with
screen2's types where available:
  T1 cluster-internal (core crt genes on both sides or >=3 core in window)
  T2 crtW-adjacent
  T3 cluster-proximal but separated (1-2 core genes in window)
  T4 isolated (no other crt gene in window)
  T5 plasmid-borne (flag, combined with the above)
  T6 fragment/pseudogene candidate (protein length <380 aa)
"""
import csv, os, re, sys
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen8', 'work')
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from fetch_neighborhoods import identify_crt  # noqa: E402

CORE = {'crtE', 'crtB', 'crtI', 'crtY'}
MOBILE_KEYS = ['transposase', 'insertion sequence', 'integrase', 'recombinase',
               'resolvase', 'phage', 'prophage', 'conjugative', 'mobilization',
               'plasmid', 'tra gene', 'mob gene', 'tnp', 'istb', 'is66', 'is3',
               'is4', 'is5', 'is21', 'is30', 'is91', 'is110', 'is200', 'is605',
               'is630', 'is701', 'is982', 'isl3', 'isp', 'transposon']

CANON = {'crte': 'crtE', 'crtb': 'crtB', 'crti': 'crtI', 'crty': 'crtY',
         'crtz': 'crtZ', 'crtw': 'crtW', 'crtm': 'crtM', 'crtn': 'crtN',
         'crtq': 'crtQ', 'crto': 'crtO', 'crtp': 'crtP', 'crta': 'crtA',
         'crtg': 'crtG', 'idi': 'idi', 'fni': 'fni', 'crt-like': 'crt-like'}

def base_tag(t):
    if t is None:
        return None
    t = t.replace('(prod)', '')
    return CANON.get(t.lower(), t)

def gc(s):
    s = s.upper()
    return round(100.0 * (s.count('G') + s.count('C')) / len(s), 2) if s else ''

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
    meta = {r['accession']: r for r in csv.DictReader(open(os.path.join(SHARED, 'locus_metadata.tsv')), delimiter='\t')}
    neigh = list(csv.DictReader(open(os.path.join(SHARED, 'neighbors.tsv')), delimiter='\t'))
    by_acc = defaultdict(list)
    for r in neigh:
        by_acc[r['accession']].append(r)
    cds_seqs = read_fasta(os.path.join(SHARED, 'crtx_cds.fna'))
    # neighbour CDS DNA is not stored; GC deviation uses protein-coding DNA of crtX
    # vs window DNA GC from raw GB (computed in part 1b). Here: crtX CDS GC only.
    out = []
    for acc, cds in sorted(by_acc.items()):
        m = meta.get(acc, {})
        if m.get('f2_status') != 'ok':
            continue
        cds.sort(key=lambda r: int(r['rel']))
        tags = {}
        for r in cds:
            if r['is_crtx'] == '1':
                tags[r['rel']] = 'crtX'
            else:
                tags[r['rel']] = base_tag(identify_crt({'gene': r['gene'] or None, 'product': r['product']}))
        core = {t for t in tags.values() if t in CORE}
        has_crtw = 'crtW' in tags.values()
        has_crtz = 'crtZ' in tags.values()
        others = [t for t in tags.values() if t and t != 'crtX']
        plen = int(m.get('protein_len_aa') or 0)
        if plen and plen < 380:
            ltype = 'T6_fragment'
        elif not others:
            ltype = 'T4_isolated'
        elif len(core) >= 3:
            ltype = 'T1_cluster'
        elif has_crtw and len(core) <= 2:
            ltype = 'T2_crtW_adjacent'
        elif len(core) >= 1:
            ltype = 'T3_proximal'
        else:
            ltype = 'T3_proximal'
        mobile = []
        for r in cds:
            if r['is_crtx'] == '1':
                continue
            p = (r['product'] or '').lower()
            g = (r['gene'] or '').lower()
            if any(k in p or k == g for k in MOBILE_KEYS):
                mobile.append(f"{r['rel']}:{r['gene'] or r['product'][:40]}")
        arrangement = []
        for r in cds:
            t = tags[r['rel']]
            arrow = '>' if r['strand'] == '+' else '<'
            label = t if t else (r['gene'] or '.')
            arrangement.append(f"{label}{arrow}")
        out.append({
            'accession': acc, 'species': m['species'], 'verdict': m['verdict_v1.0'],
            'taxon_group': m['taxon_group'], 'family': m['family'], 'genus': m['genus'],
            'locus_type': ltype,
            'screen2_type': m.get('cluster_type_screen2', ''),
            'core_genes_in_window': ','.join(sorted(core)),
            'crtZ_in_window': '1' if has_crtz else '0',
            'crtW_in_window': '1' if has_crtw else '0',
            'plasmid_by_definition': m.get('plasmid_by_definition', ''),
            'protein_len_aa': plen,
            'crtx_cds_gc_pct': gc(cds_seqs.get(acc, '')),
            'mobile_nearby': '; '.join(mobile),
            'n_mobile_nearby': len(mobile),
            'arrangement': ' '.join(arrangement),
        })
    with open(os.path.join(WORK, 'locus_table.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(out)
    print('locus types:', Counter(r['locus_type'] for r in out))
    print('plasmid-borne:', sum(1 for r in out if r['plasmid_by_definition'] == '1'))
    print('mobile nearby >=1:', sum(1 for r in out if r['n_mobile_nearby'] > 0))
    print('total classified:', len(out))

if __name__ == '__main__':
    main()
