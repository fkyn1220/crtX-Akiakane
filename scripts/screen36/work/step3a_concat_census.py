#!/usr/bin/env python3
"""screen36 step 3a (v2): build a genome-tagged concatenated proteome from
screen19/work/genomes/*.faa. The file stem IS the species row accession
(UniProt-style crtX accession); 407 files = all rows with an assembly
(415 - 8 no-assembly species).
Output: census_concat.faa (headers >ROWACC|orig_header), genome_map.tsv.
"""
import json, os, glob

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen36', 'work')
rows = json.load(open(os.path.join(ROOT, 'screen19', 'work', 'protein_matrix.json')))
want = {r['accession']: r for r in rows}

files = {}
for path in sorted(glob.glob(os.path.join(ROOT, 'screen19', 'work', 'genomes', '*.faa'))):
    stem = os.path.basename(path)[:-4]
    assert stem in want, stem
    files[stem] = path
print('rows:', len(want), 'proteome files:', len(files),
      'rows without file:', [a for a in want if a not in files])

with open(os.path.join(W, 'genome_map.tsv'), 'w') as out:
    out.write('row_accession\tspecies\tset\tproteome_file\n')
    for acc, r in want.items():
        out.write(f"{acc}\t{r['species']}\t{r['set']}\t{os.path.basename(files.get(acc, ''))}\n")

n = 0
with open(os.path.join(W, 'census_concat.faa'), 'w') as out:
    for acc, path in sorted(files.items()):
        with open(path) as fh:
            for line in fh:
                if line.startswith('>'):
                    out.write(f'>{acc}|{line[1:]}')
                    n += 1
                else:
                    out.write(line)
print('proteins written:', n)
