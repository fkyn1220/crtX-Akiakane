#!/usr/bin/env python3
"""screen8 part 3: C30-context re-arbitration with EXPANDED Swiss-Prot references.

Rebuilds screen2's synthase / desaturase family trees using screen2's full
sequence sets PLUS additional reviewed (Swiss-Prot) crtB/crtM/crtI/crtN
references fetched from UniProt, then re-runs the minimal-clade placement for
the two unresolved queries (Pseudomonas luteola SPZ08513.1, Cronobacter
universalis STD15021.1) and the two previously resolved ones as controls
(STQ61412.1, VDZ73934.1).
Trees: MAFFT -> trim >50% gap columns -> IQ-TREE LG+G4 UFBoot1000 SH-aLRT1000
(checkpointed; rerunning this script resumes IQ-TREE via its .ckp.gz).
"""
import json, os, re, subprocess, sys, time, urllib.request, urllib.parse

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
WORK = os.path.join(ROOT, 'screen8', 'work')
GS2 = os.path.join(ROOT, 'screen2', 'work', 'gene_seqs')
import os as _os
_os.environ.setdefault('MAFFT_BINARIES', _os.path.expanduser('~/tools/mafft_x/usr/libexec/mafft'))
MAFFT = os.path.expanduser('~/tools/mafft_x/usr/bin/mafft')
IQTREE = os.path.expanduser('~/tools/iqtree-2.3.6-Linux-intel/bin/iqtree2')
sys.path.insert(0, os.path.join(ROOT, 'screen2', 'work'))
from newick_tools import parse_newick, tips, find_clade  # noqa: E402

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def fetch_uniprot_refs(gene):
    # exact gene match + Bacteria only: a bare (gene:crtM) query also returns
    # unrelated entries (e.g. human MATN1), which would corrupt the reference set
    url = 'https://rest.uniprot.org/uniprotkb/search?' + urllib.parse.urlencode(
        {'query': f'(gene_exact:{gene}) AND (reviewed:true) AND (taxonomy_id:2)',
         'format': 'fasta', 'size': '500'})
    req = urllib.request.Request(url, headers={'User-Agent': 'crtx-screen8/1.0'})
    txt = urllib.request.urlopen(req, timeout=120).read().decode()
    out = {}
    for name, seq in read_fasta_str(txt).items():
        acc = name.split('|')[1] if '|' in name else name
        out[f'SP_{gene}__{acc}'] = seq
    return out

def read_fasta_str(txt):
    seqs, name = {}, None
    for line in txt.splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def trim_aln(aln, max_gap_frac=0.5):
    L = len(next(iter(aln.values())))
    keep = []
    for i in range(L):
        gaps = sum(1 for s in aln.values() if s[i] == '-') / len(aln)
        if gaps <= max_gap_frac:
            keep.append(i)
    return {k: ''.join(s[i] for i in keep) for k, s in aln.items()}, len(keep)

def write_fasta(seqs, path):
    with open(path, 'w') as fh:
        for k, v in seqs.items():
            fh.write(f'>{k}\n{v}\n')

def build_tree(family, base_faa, genes):
    tag = f'rearb_{family}'
    base_all = read_fasta(base_faa)
    # IMPORTANT: drop screen2's SP_ references and rebuild them fresh.
    # screen2's crtM reference set contains SP_crtM__P21941, which is human
    # matrilin-1 (MATN1_HUMAN) pulled in by a fuzzy UniProt gene query --
    # a mislabeled reference. Fresh refs use gene_exact + Bacteria + reviewed.
    merged = {k: v for k, v in base_all.items() if not k.startswith('SP_')}
    n_old_refs = len(base_all) - len(merged)
    new_refs = {}
    for g in genes:
        try:
            r = fetch_uniprot_refs(g)
        except Exception as e:
            print(f'UniProt fetch failed for {g}: {e}', flush=True)
            r = {}
        for k, v in r.items():
            if k not in merged:
                new_refs[k] = v
        time.sleep(0.3)
    merged.update(new_refs)
    print(f'{family}: base {len(merged) - len(new_refs)} non-ref seqs (dropped {n_old_refs} old SP refs) + {len(new_refs)} fresh SP refs = {len(merged)}', flush=True)
    faa = os.path.join(WORK, f'{tag}.faa')
    write_fasta(merged, faa)
    aln_path = os.path.join(WORK, f'{tag}_aln.faa')
    if not os.path.exists(aln_path):
        with open(os.path.join(WORK, f'{tag}_mafft.log'), 'w') as log:
            subprocess.run([MAFFT, '--auto', '--thread', '4', faa],
                           stdout=open(aln_path, 'w'), stderr=log, check=True)
    aln = read_fasta(aln_path)
    # no trimming: screen2's arbitration trees used the full MAFFT alignments
    # (747 / 698 columns); keep the same treatment for comparability
    trim_path = aln_path
    print(f'{family}: alignment used untrimmed ({len(next(iter(aln.values())))} columns)', flush=True)
    prefix = os.path.join(WORK, tag)
    treefile = prefix + '.treefile'
    if not os.path.exists(treefile):
        subprocess.run([IQTREE, '-s', trim_path, '-m', 'LG+G4', '-B', '1000',
                        '-alrt', '1000', '-nt', '2', '--prefix', prefix, '-redo'],
                       check=True, capture_output=True)
    return treefile

def placement(tree, query):
    best = [None]
    def rec(n):
        ts = tips(n)
        if query in ts:
            refs = [t for t in ts if t.startswith('SP_')]
            if refs and (best[0] is None or len(ts) < len(best[0][0])):
                best[0] = (ts, refs, n.support)
        for c in n.children:
            rec(c)
    rec(tree)
    if best[0] is None:
        return None
    ts, refs, sup = best[0]
    kinds = sorted({r.split('__')[0].replace('SP_', '') for r in refs})
    return {'clade_size': len(ts), 'ref_kinds': kinds, 'n_refs': len(refs), 'support': sup}

def main():
    results = {}
    syn_tree = build_tree('synthase', os.path.join(GS2, 'synthase_all.faa'), ['crtB', 'crtM'])
    des_tree = build_tree('desaturase', os.path.join(GS2, 'desaturase_all.faa'), ['crtI', 'crtN'])
    syn = parse_newick(open(syn_tree).read())
    des = parse_newick(open(des_tree).read())
    for q in ['SPZ08513.1', 'STQ61412.1', 'VDZ73934.1']:
        results[f'synthase:{q}'] = placement(syn, q)
        print('synthase', q, '->', results[f'synthase:{q}'], flush=True)
    for q in ['SPZ08513.1', 'STD15021.1', 'STQ61412.1', 'VDZ73934.1']:
        results[f'desaturase:{q}'] = placement(des, q)
        print('desaturase', q, '->', results[f'desaturase:{q}'], flush=True)
    for tree, a, b, nm in [(syn, 'SP_crtB__', 'SP_crtM__', 'synthase'),
                           (des, 'SP_crtI__', 'SP_crtN__', 'desaturase')]:
        for pref in (a, b):
            refs = [t for t in tips(tree) if t.startswith(pref)]
            m, size, sup = find_clade(tree, refs)
            results[f'{nm}:{pref}refs'] = {'monophyletic': m, 'MRCA_size': size, 'support': sup}
            print(nm, pref, 'monophyletic:', m, 'MRCA:', size, 'support:', sup, flush=True)
    json.dump(results, open(os.path.join(WORK, 'c30_rearbitration.json'), 'w'), ensure_ascii=False, indent=1)
    print('DONE')

if __name__ == '__main__':
    main()
