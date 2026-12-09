#!/usr/bin/env python3
"""DNA-level (tblastn) check of the 4 genomes where no crtZ CDS reached the
HMM cutoff in the protein search. Uses screen16's crtZ seed panel (112 seqs)
as queries against the genome nucleotide sequence extracted from the GBFF."""
import csv, json, os, subprocess
from Bio import SeqIO

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen21', 'work')
BLAST = '/home/hatch/workspace/dragonfly-hgt/screen1/ncbi-blast-2.17.0+/bin'
rows = {r['accession']: r for r in
        csv.DictReader(open(os.path.join(W, 'crtz_loci.tsv')), delimiter='\t')}
lst = {r['accession']: r for r in json.load(open(os.path.join(W, 'akiakane_list.json')))}
targets = [a for a, r in rows.items() if r['status'] == 'crtz_not_found']
os.makedirs(os.path.join(W, 'rescue'), exist_ok=True)
for acc in targets:
    gcf = lst[acc]['gcf']
    path = ''
    for base in (os.path.join(ROOT, 'screen19', 'work', 'gbff'), os.path.join(W, 'gbff')):
        p = os.path.join(base, gcf, 'genomic.gbff')
        if os.path.exists(p):
            path = p
    fna = os.path.join(W, 'rescue', f'{acc}.fna')
    with open(fna, 'w') as fh:
        for rec in SeqIO.parse(path, 'genbank'):
            fh.write(f'>{rec.id}\n{rec.seq}\n')
    subprocess.run([f'{BLAST}/makeblastdb', '-in', fna, '-dbtype', 'nucl',
                    '-out', fna + '.db'], capture_output=True)
    out = fna + '.tblastn.tsv'
    subprocess.run([f'{BLAST}/tblastn', '-query',
                    os.path.join(ROOT, 'screen16', 'work', 'crtz_seeds.faa'),
                    '-db', fna + '.db', '-evalue', '1e-5', '-max_target_seqs', '5',
                    '-outfmt', '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore',
                    '-out', out], capture_output=True)
    hits = [l.split('\t') for l in open(out) if l.strip()]
    print(f'== {acc} {lst[acc]["species"]} ({gcf}): {len(hits)} tblastn hits (E<1e-5)')
    for h in sorted(hits, key=lambda x: -float(x[9]))[:5]:
        print(f'   q={h[0]} contig={h[1]} ident={h[2]}% len={h[3]} q={h[4]}-{h[5]} '
              f's={h[6]}-{h[7]} E={h[8]} bits={h[9]}')
