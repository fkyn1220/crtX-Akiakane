#!/usr/bin/env python3
"""screen35 step 1: build per-accession crt gene loci on a SINGLE coordinate
basis -- the RefSeq (GCF) representative genome used by screen19.

Sources (all RefSeq-coordinate based; submitter annotation CDS sets are
never used):
  * presence arbitration: screen19 final_matrix.json (P/PD/D/Dfrag/A)
  * protein loci: screen19 protein_matrix.json targets
    (PID|TAG|CONTIG:START-END(STRAND)) -- the arbitrated best HMM hit
  * all HMM hits: screen19/work/hmm/{acc}_{gene}.tbl (tblout) against the
    GCF proteome; FASTA-style target names carry coordinates. Used to
    recover secondary crtZ copies (linkage must not hinge on best-hit only)
  * DNA-level loci for D/Dfrag genes: screen19/work/tblastn/{acc}_{gene}.tsv
    HSP envelopes per contig
  * crtX locus: protein_matrix crtx_verify_detail.target (BLAST best hit
    in the GCF proteome)
Output: work/loci.json
"""
import json, os, re
from collections import defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
S19 = os.path.join(ROOT, 'screen19', 'work')
OUT = os.path.join(ROOT, 'screen35', 'work')
GENES = ['crtE', 'crtB', 'crtI', 'crtY', 'crtZ']
STRONG = {'crtE': 403.0, 'crtB': 300.0, 'crtI': 300.0, 'crtY': 300.0, 'crtZ': 150.0}
FLOOR = 150.0  # PD floor used across the project (E <= 1e-20 & >=150 bits)

pm = {r['accession']: r for r in json.load(open(os.path.join(S19, 'protein_matrix.json')))}
fm = {r['accession']: r for r in json.load(open(os.path.join(S19, 'final_matrix.json')))}

TPAT = re.compile(r'^([^|]+)\|([^|]+)\|([^:]+):(\d+)-(\d+)\((-?\d+)\)$')

def parse_target(t):
    if not t:
        return None
    m = TPAT.match(t)
    if not m:
        return None
    pid, tag, contig, s, e, strand = m.groups()
    return {'pid': pid, 'tag': tag, 'contig': contig, 'start': int(s),
            'end': int(e), 'strand': int(strand), 'source': 'refseq_protein'}

def tbl_hits(acc, gene):
    """all HMM hits (tblout) for one accession/gene with coordinates."""
    path = os.path.join(S19, 'hmm', f'{acc}_{gene}.tbl')
    hits = []
    if not os.path.exists(path):
        return hits
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if len(f) < 8:
            continue
        loc = parse_target(f[0])
        if loc is None:
            continue
        try:
            ev, bits = float(f[4]), float(f[5])
        except ValueError:
            continue
        loc.update({'bits': bits, 'evalue': ev, 'source': 'hmm_tbl'})
        hits.append(loc)
    return hits

def tblastn_loci(acc, gene):
    """HSP envelopes per contig from screen19 tblastn output."""
    path = os.path.join(S19, 'tblastn', f'{acc}_{gene}.tsv')
    if not os.path.exists(path):
        return []
    by_contig = defaultdict(list)
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if len(f) < 9:
            continue
        try:
            contig = f[1]; s, e = int(f[5]), int(f[6]); bits = float(f[8])
        except ValueError:
            continue
        by_contig[contig].append((s, e, bits))
    loci = []
    for contig, hs in by_contig.items():
        mx = max(h[2] for h in hs)
        if mx < 60:
            continue
        lo = min(min(h[0], h[1]) for h in hs if h[2] >= 60)
        hi = max(max(h[0], h[1]) for h in hs if h[2] >= 60)
        best = max(hs, key=lambda h: h[2])
        loci.append({'pid': '(tblastn)', 'tag': '', 'contig': contig,
                     'start': lo, 'end': hi,
                     'strand': 1 if best[1] > best[0] else -1,
                     'bits': mx, 'source': 'tblastn'})
    return sorted(loci, key=lambda x: -x['bits'])

result = {}
for acc, r in fm.items():
    p = pm[acc]
    rec = {'accession': acc, 'species': r['species'], 'set': r['set'],
           'family': r.get('family'), 'genus': r.get('genus'),
           'gcf': r.get('gcf'), 'extract_status': p.get('extract_status'),
           'contigs': r.get('contigs'), 'n50': r.get('n50'),
           'genes': {}}
    # contig length proxy: max protein end per contig in the GCF proteome
    # (used only for circular-replicon wrap distances)
    contig_len = {}
    if p.get('extract_status') == 'ok':
        faa = os.path.join(S19, 'genomes', f'{acc}.faa')
        if os.path.exists(faa):
            for line in open(faa):
                if line.startswith('>'):
                    loc = parse_target(line[1:].split()[0])
                    if loc and loc['end'] > contig_len.get(loc['contig'], 0):
                        contig_len[loc['contig']] = loc['end']
    rec['contig_len_proxy'] = contig_len
    # crtX locus from verify detail (BLAST best hit in GCF proteome)
    vd = p.get('crtx_verify_detail') or {}
    rec['genes']['crtX'] = {'status': 'P' if p.get('extract_status') == 'ok' else None,
                            'verify': p.get('crtx_verify'),
                            'primary': parse_target(vd.get('target')),
                            'all_loci': []}
    for g in GENES:
        st = r[g + '_status']
        entry = {'status': st, 'primary': None, 'all_loci': []}
        if st in ('P', 'PD'):
            entry['primary'] = parse_target(p.get(g + '_target'))
            hits = [h for h in tbl_hits(acc, g) if h['bits'] >= FLOOR]
            entry['all_loci'] = hits
        elif st in ('D', 'Dfrag'):
            loci = tblastn_loci(acc, g)
            entry['all_loci'] = loci
            entry['primary'] = loci[0] if loci else None
        rec['genes'][g] = entry
    result[acc] = rec

json.dump(result, open(os.path.join(OUT, 'loci.json'), 'w'), ensure_ascii=False, indent=1)

# ---- sanity report ----
n_ok = sum(1 for r in result.values() if r['extract_status'] == 'ok')
print('accessions:', len(result), ' extracted ok:', n_ok)
miss_prim = []
for acc, r in result.items():
    if r['extract_status'] != 'ok':
        continue
    for g in GENES + ['crtX']:
        e = r['genes'][g]
        if e['status'] in ('P', 'PD', 'D', 'Dfrag') and e['primary'] is None:
            miss_prim.append((acc, g, e['status']))
print('present-but-no-primary-locus:', len(miss_prim))
for m in miss_prim:
    print('  ', m)
# does the primary locus pid appear among tbl hits for P/PD genes?
mism = 0
for acc, r in result.items():
    for g in GENES:
        e = r['genes'][g]
        if e['status'] in ('P', 'PD') and e['primary'] and e['all_loci']:
            if e['primary']['pid'] not in {h['pid'] for h in e['all_loci']}:
                mism += 1
                if mism <= 5:
                    print('primary-not-in-tbl:', acc, g, e['primary']['pid'],
                          [h['pid'] for h in e['all_loci']][:3])
print('primary pid not among >=150 tbl hits:', mism)
