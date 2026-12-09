#!/usr/bin/env python3
"""screen32: extract crtZ protein sequences for the main 399 set.
Sources:
- P status: protein from screen19/work/genomes/<acc>.faa via protein_matrix crtZ_target
- D status: genomic region from tblastn HSP coords in genomes/<acc>.fna, longest ORF translation
- query strain BBA66854.1: translation from screen21/work/akiakane_query_crtz.gb (LC317092.1)
- Dfrag / A (no assembly): skipped, recorded
"""
import csv, json, re, os, sys
from collections import OrderedDict

BASE = os.path.expanduser('~/workspace/crtx-bacteria')
OUT = os.path.join(BASE, 'screen32/work')
os.makedirs(OUT, exist_ok=True)

def read_fasta(path):
    seqs = OrderedDict()
    name, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name: seqs[name] = ''.join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name: seqs[name] = ''.join(buf)
    return seqs

# --- load tables ---
ledger = {}
with open(os.path.join(BASE, 'screen28/台帳_再判定.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['set'] == 'main':
            ledger[r['accession']] = r
gm = {}
with open(os.path.join(BASE, 'screen19/work/gene_matrix.tsv')) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['set'] == 'main':
            gm[r['accession']] = r
pm = {}
with open(os.path.join(BASE, 'screen19/work/protein_matrix.json')) as f:
    for r in json.load(f):
        if r.get('set') == 'main':
            pm[r['accession']] = r

CODON = {}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, a in enumerate(aas):
    CODON[bases[i//16] + bases[(i//4) % 4] + bases[i % 4]] = a

def translate(nt):
    return ''.join(CODON.get(nt[i:i+3], 'X') for i in range(0, len(nt) - 2, 3))

def revcomp(s):
    comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
    return s.translate(comp)[::-1]

def longest_orf(nt, min_aa=120):
    best = None
    for strand_seq in (nt, revcomp(nt)):
        for frame in range(3):
            prot = translate(strand_seq[frame:])
            for m in re.finditer(r'M[^*]*', prot):
                seg = m.group(0)
                if len(seg) >= min_aa and (best is None or len(seg) > len(best)):
                    best = seg
    return best

results = {}   # acc -> (seq, source_note)
for acc, led in ledger.items():
    status = gm[acc]['crtZ_status']
    if status == 'P':
        target = pm[acc].get('crtZ_target') or ''
        pid = target.split('|')[0]
        faa = os.path.join(BASE, f'screen19/work/genomes/{acc}.faa')
        seqs = read_fasta(faa)
        hit = None
        for h, s in seqs.items():
            if h.split('|')[0] == pid or h.split()[0] == pid:
                hit = s; hdr = h; break
        if hit:
            results[acc] = (hit.replace('*', ''), f'P: proteome {pid}')
        else:
            results[acc] = (None, f'P but protein {pid} not found in faa')
    elif status == 'D':
        tbl = os.path.join(BASE, f'screen19/work/tblastn/{acc}_crtZ.tsv')
        fna = os.path.join(BASE, f'screen19/work/genomes/{acc}.fna')
        rows = []
        with open(tbl) as f:
            for line in f:
                p = line.rstrip('\n').split('\t')
                if len(p) >= 8:
                    rows.append(p)
        contig = rows[0][1]
        lo = min(min(int(p[5]), int(p[6])) for p in rows)
        hi = max(max(int(p[5]), int(p[6])) for p in rows)
        genome = read_fasta(fna)
        gseq = None
        for h, s in genome.items():
            if h.split()[0] == contig:
                gseq = s; break
        if gseq is None:
            results[acc] = (None, f'D but contig {contig} not in fna')
            continue
        region = gseq[max(0, lo - 301): hi + 300]
        orf = longest_orf(region)
        if orf:
            results[acc] = (orf, f'D: ORF from tblastn region {contig}:{lo}-{hi}, {len(orf)} aa')
        else:
            results[acc] = (None, 'D but no ORF >=120 aa in region')
    elif acc == 'BBA66854.1':
        txt = open(os.path.join(BASE, 'screen21/work/akiakane_query_crtz.gb')).read()
        m = re.search(r'/translation="([A-Z\s]+)"', txt)
        seq = re.sub(r'\s+', '', m.group(1))
        results[acc] = (seq, 'query strain: LC317092.1 CDS translation')
    else:
        results[acc] = (None, f'no sequence (crtZ_status={status})')

with open(os.path.join(OUT, 'crtz_seqs.faa'), 'w') as f:
    for acc, (seq, note) in results.items():
        if seq:
            f.write(f'>{acc}\n{seq}\n')
with open(os.path.join(OUT, 'crtz_seq_metadata.tsv'), 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['accession', 'species', 'genus', 'family', 'new_type', 'seq_len', 'source'])
    for acc, led in ledger.items():
        seq, note = results[acc]
        w.writerow([acc, led['species'], led['genus'], led['family'], led['new_type'],
                    len(seq) if seq else 0, note])

n_ok = sum(1 for s, _ in results.values() if s)
print(f'total {len(results)}, with seq {n_ok}')
for acc, (seq, note) in results.items():
    if not seq:
        print('NO SEQ:', acc, ledger[acc]['species'], ledger[acc]['new_type'], '|', note)
sep = [a for a, l in ledger.items() if 'Akiakane' in l['new_type']]
print('separated 16 coverage:')
for a in sep:
    print(' ', a, ledger[a]['species'], 'len', len(results[a][0]) if results[a][0] else None, '|', results[a][1])
