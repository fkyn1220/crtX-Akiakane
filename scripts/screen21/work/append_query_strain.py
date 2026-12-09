#!/usr/bin/env python3
"""Special case: the Akiakane query strain (BBA66854.1) has no assembly.
Its crtZ is registered as the standalone accession LC317092.1 (1,249 bp;
crtZ CDS 585..1055), which carries 584 bp of genuine upstream flank.
Extract the upstream region with the screen9/18 rule (no same-strand
upstream CDS annotated in the record -> last 300 bp) and append it to
crtz_loci.tsv / crtz_upstream.fna with an explicit flag."""
import csv, os
from Bio import SeqIO

W = os.path.expanduser('~/workspace/crtx-bacteria/screen21/work')
rec = SeqIO.read(os.path.join(W, 'akiakane_query_crtz.gb'), 'genbank')
cds = [f for f in rec.features if f.type == 'CDS'][0]
start = int(cds.location.start)
region = str(rec.seq)[max(0, start - 300):start]
rows = list(csv.DictReader(open(os.path.join(W, 'crtz_loci.tsv')), delimiter='\t'))
fields = list(rows[0].keys())
new = {k: '' for k in fields}
new.update({'accession': 'BBA66854.1', 'species': 'Pseudomonas sp. Akiakane',
            'family': 'Pseudomonadaceae', 'genus': 'Pseudomonas',
            'taxon_group': 'Gammaproteobacteria', 'gcf': '',
            'status': 'ok_query_strain_fragment', 'n_crtz_hits': 1,
            'crtz_protein_id': cds.qualifiers.get('protein_id', [''])[0],
            'crtz_contig': rec.id, 'crtz_start': start + 1,
            'crtz_end': int(cds.location.end), 'crtz_strand': cds.location.strand,
            'up_same_strand': 0, 'region_len': len(region),
            'crtx_found': 'separate_accession_LC317091.1'})
rows.append(new)
with open(os.path.join(W, 'crtz_loci.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
    w.writeheader(); w.writerows(rows)
with open(os.path.join(W, 'crtz_upstream.fna'), 'a') as fh:
    fh.write(f'>BBA66854.1\n{region}\n')
print('appended query strain; region len', len(region))
