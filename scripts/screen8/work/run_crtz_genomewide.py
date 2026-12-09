#!/usr/bin/env python3
"""screen8 part 2: is crtZ really absent, or just outside the +-10 CDS window?

For every F2-positive species whose source assembly (GCF) is known, search the
FULL proteome of that assembly with screen4's crtZ profile HMM.
Calibration: the same profile is first run against all in-window crtZ proteins
(positives by construction) to fix the score range of bona fide crtZ.
Status per species: in_window / elsewhere_in_genome / absent_from_proteome /
not_testable (no assembly or no local proteome file).
"""
import csv, json, os, subprocess, sys
from collections import Counter, defaultdict

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
SHARED = os.path.join(ROOT, 'shared')
WORK = os.path.join(ROOT, 'screen8', 'work')
HMMSEARCH = os.path.expanduser('~/workspace/dragonfly-hgt/screen6/hmmer-install/bin/hmmsearch')
CRTZ_HMM = os.path.join(ROOT, 'screen4', 'work', 'profiles', 'crtZ.hmm')
PROT_DIRS = [os.path.join(ROOT, 'screen3', 'work', 'proteomes'),
             os.path.join(ROOT, 'screen5', 'work', 'proteomes_28211')]
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from fetch_neighborhoods import identify_crt  # noqa: E402

CANON = {'crte': 'crtE', 'crtb': 'crtB', 'crti': 'crtI', 'crty': 'crtY',
         'crtz': 'crtZ', 'crtw': 'crtW', 'crtm': 'crtM', 'crtn': 'crtN',
         'crtq': 'crtQ', 'crto': 'crtO', 'crtp': 'crtP', 'idi': 'idi', 'fni': 'fni'}

def canon(t):
    if t is None:
        return None
    t = t.replace('(prod)', '')
    return CANON.get(t.lower(), t)

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def hmm_top(faa, tag):
    tbl = os.path.join(WORK, f'crtz_{tag}.tbl')
    subprocess.run([HMMSEARCH, '--tblout', tbl, '--noali', '-E', '1e-3',
                    CRTZ_HMM, faa], check=True, capture_output=True)
    hits = []
    for line in open(tbl):
        if line.startswith('#') or not line.strip():
            continue
        p = line.split()
        hits.append((p[0], float(p[5])))  # target name, full-seq bits
    return hits

def main():
    neigh = list(csv.DictReader(open(os.path.join(SHARED, 'neighbors.tsv')), delimiter='\t'))
    nprot = read_fasta(os.path.join(SHARED, 'neighbors_proteins.faa'))
    # calibration set: in-window crtZ proteins
    cal = {}
    for r in neigh:
        if r['is_crtx'] == '1':
            continue
        tag = canon(identify_crt({'gene': r['gene'] or None, 'product': r['product']}))
        if tag == 'crtZ':
            key = f"{r['accession']}|{r['protein_id']}|rel{r['rel']}"
            if key in nprot:
                cal[key] = nprot[key]
    cal_faa = os.path.join(WORK, 'crtz_calibration.faa')
    with open(cal_faa, 'w') as fh:
        for k, v in cal.items():
            fh.write(f'>{k}\n{v}\n')
    hits = hmm_top(cal_faa, 'calibration')
    scores = sorted(s for _, s in hits)
    print(f'calibration: {len(cal)} in-window crtZ proteins, {len(hits)} hits >=1e-3')
    if scores:
        print(f'  crtZ self-scores: min={scores[0]:.1f} median={scores[len(scores)//2]:.1f} max={scores[-1]:.1f}')
    cutoff = 300.0
    if scores and scores[0] < cutoff:
        cutoff = max(150.0, scores[0] - 20)
        print(f'  cutoff adjusted to {cutoff:.1f} based on calibration minimum')
    # in-window crtZ protein_ids per accession
    in_window = defaultdict(set)
    for r in neigh:
        if r['is_crtx'] == '1':
            continue
        tag = canon(identify_crt({'gene': r['gene'] or None, 'product': r['product']}))
        if tag == 'crtZ':
            in_window[r['accession']].add(r['protein_id'].split('.')[0])
    meta = {r['accession']: r for r in csv.DictReader(open(os.path.join(SHARED, 'locus_metadata.tsv')), delimiter='\t')}
    asm_path = os.path.join(SHARED, 'work', 'assembly_resolution.json')
    global ASM_RES
    ASM_RES = json.load(open(asm_path)) if os.path.exists(asm_path) else {}
    locus = {r['accession']: r for r in csv.DictReader(open(os.path.join(WORK, 'locus_table.tsv')), delimiter='\t')}
    out = []
    for acc, m in sorted(meta.items()):
        if m.get('f2_status') != 'ok':
            continue
        lt = locus.get(acc, {})
        row = {'accession': acc, 'species': m['species'], 'verdict': m['verdict_v1.0'],
               'locus_type': lt.get('locus_type', ''), 'screen2_type': m.get('cluster_type_screen2', ''),
               'assembly': m.get('assembly', ''), 'crtz_in_window': '1' if acc in in_window else '0'}
        gcf = m.get('assembly')
        pfile = None
        if gcf:
            for d in PROT_DIRS:
                cand = os.path.join(d, gcf + '.faa')
                if os.path.exists(cand):
                    pfile = cand
                    break
        if not pfile:
            res = ASM_RES.get(acc, {})
            if res.get('proteome'):
                pfile = res['proteome']
                row['assembly'] = res.get('assembly_accession', '')
        if not pfile:
            row['crtz_genome_status'] = 'not_testable'
            row['crtz_top_hit'] = ''
            row['crtz_top_bits'] = ''
            out.append(row)
            continue
        hits = hmm_top(pfile, 'tmp')
        top = max(hits, key=lambda x: x[1]) if hits else (None, 0.0)
        row['crtz_top_hit'] = top[0] or ''
        row['crtz_top_bits'] = f'{top[1]:.1f}' if top[0] else ''
        if acc in in_window:
            row['crtz_genome_status'] = 'in_window'
        elif top[0] and top[1] >= cutoff and top[0].split('.')[0] not in in_window.get(acc, set()):
            row['crtz_genome_status'] = 'elsewhere_in_genome'
        elif top[0] and 70.0 <= top[1] < cutoff:
            row['crtz_genome_status'] = 'weak_hit_only'
        else:
            row['crtz_genome_status'] = 'absent_from_proteome'
        out.append(row)
    with open(os.path.join(WORK, 'crtz_genome_wide.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter='\t')
        w.writeheader(); w.writerows(out)
    print('crtZ genome-wide status:', Counter(r['crtz_genome_status'] for r in out))
    sub = [r for r in out if r['screen2_type'].startswith('Akiakane')]
    print('among screen2 Akiakane-type:', Counter(r['crtz_genome_status'] for r in sub))

if __name__ == '__main__':
    main()
