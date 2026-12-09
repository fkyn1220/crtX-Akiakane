#!/usr/bin/env python3
"""screen30: HMM threshold / sensitivity validation.
Uses only existing project data. Outputs JSON + TSV summaries into screen30/work/.
Does not modify any ledger/list files.
"""
import json, csv, subprocess, os, re, sys
from collections import defaultdict, Counter
import statistics as st

BASE = '/home/hatch/workspace/crtx-bacteria'
OUT = f'{BASE}/screen30/work'
HMMSEARCH = '/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin/hmmsearch'
PROFILES = {
    'crtX': f'{BASE}/screen1/work/crtx.hmm',
    'crtE': f'{BASE}/screen4/work/profiles/crtE.hmm',
    'crtB': f'{BASE}/screen4/work/profiles/crtB.hmm',
    'crtI': f'{BASE}/screen4/work/profiles/crtI.hmm',
    'crtY': f'{BASE}/screen4/work/profiles/crtY.hmm',
    'crtZ': f'{BASE}/screen4/work/profiles/crtZ.hmm',
}
THRESH = {'crtX': 150.0, 'crtZ': 150.0, 'crtB': 300.0, 'crtI': 300.0, 'crtY': 300.0, 'crtE': 403.0}

def read_fasta(path):
    d = {}
    name = None; seq = []
    try:
        fh = open(path)
    except FileNotFoundError:
        return d
    for line in fh:
        if line.startswith('>'):
            if name: d[name] = ''.join(seq)
            name = line[1:].strip().split()[0]; seq = []
        else:
            seq.append(line.strip())
    if name: d[name] = ''.join(seq)
    fh.close()
    return d

def read_fasta_desc(path):
    """id -> (full header, seq)"""
    d = {}
    name = None; hdr = None; seq = []
    fh = open(path)
    for line in fh:
        if line.startswith('>'):
            if name: d[name] = (hdr, ''.join(seq))
            hdr = line[1:].strip(); name = hdr.split()[0]; seq = []
        else:
            seq.append(line.strip())
    if name: d[name] = (hdr, ''.join(seq))
    fh.close()
    return d

def write_fasta(path, items):
    with open(path, 'w') as fh:
        for name, seq in items:
            fh.write(f'>{name}\n')
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i+60] + '\n')

def hmm_best(profile_path, fasta_path, tag):
    """Return dict target_id -> best full-sequence bit score (and E-value)."""
    dom = f'{OUT}/dom_{tag}.domtbl'
    subprocess.run([HMMSEARCH, '--noali', '-E', '100', '--domtblout', dom, profile_path, fasta_path],
                   check=True, capture_output=True, text=True)
    best = {}
    for line in open(dom):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        tid = f[0]
        ev = float(f[6]); sc = float(f[7])
        if tid not in best or sc > best[tid][0]:
            best[tid] = (sc, ev)
    return best

results = {}

# ---------------------------------------------------------------- panels
seed = read_fasta(f'{BASE}/screen1/work/hmm_seed.faa')
species_reps = {}
for r in json.load(open(f'{BASE}/screen1/work/species_reps.json')):
    species_reps[r['accession']] = r
uniref_members = {}
for r in json.load(open(f'{BASE}/screen1/work/uniref50_members.json')):
    if r.get('accession') and r.get('seq'):
        uniref_members[r['accession']] = r['seq']
alpha_hits = {}
_ac = json.load(open(f'{BASE}/screen5/work/alpha_classified.json'))
_ac_rows = _ac.get('candidates', []) if isinstance(_ac, dict) else _ac
for r in _ac_rows:
    if isinstance(r, dict) and r.get('accession') == 'WP_176695052.1':
        alpha_hits = r

crtx_panel = []  # (label, seq, seed_member, functional_note)
def add_crtx(label, seq, seed_member, note):
    if seq: crtx_panel.append((label, seq.replace('*', ''), seed_member, note))

add_crtx('P21686_Pantoea_ananatis_20D3', seed.get('P21686.1'), True, '機能確認済み・シード構成員（自己回収）')
add_crtx('BBA66854_Pseudomonas_sp_Akiakane', seed.get('BBA66854.1'), True, 'クエリ株。crtX 自体は機能未確認（対照）')
add_crtx('Q01330_Pseudescherichia_vulneris_Eho10', uniref_members.get('Q01330'), False, '機能確認済み・シード非構成員')
add_crtx('E6Y470_Paracoccus_haeundaensis', alpha_hits.get('seq'), False, '機能確認済み・シード非構成員（α）')
add_crtx('AAZ73128_DC260', species_reps.get('AAZ73128.1', {}).get('seq'), False, '環境分離株・クラスター単位の機能証拠')
add_crtx('AAZ73140_DC416', species_reps.get('AAZ73140.1', {}).get('seq'), False, '環境分離株・クラスター単位の機能証拠')
add_crtx('AAZ73147_DC413', seed.get('AAZ73147.1') or species_reps.get('AAZ73147.1', {}).get('seq'), True, '環境分離株・シード構成員')
add_crtx('PQX74685_Cronobacter_sakazakii', species_reps.get('PQX74685.1', {}).get('seq'), False, '種レベルの代表（機能確認株 BAA-894 そのものではない）')
write_fasta(f'{OUT}/crtx_panel.faa', [(l, s) for l, s, _, _ in crtx_panel])
best = hmm_best(PROFILES['crtX'], f'{OUT}/crtx_panel.faa', 'crtx_panel')
crtx_rows = []
for label, seq, seed_member, note in crtx_panel:
    sc, ev = best.get(label, (None, None))
    crtx_rows.append({'label': label, 'length': len(seq), 'bits': sc, 'evalue': ev,
                      'seed_member': seed_member, 'note': note,
                      'pass_150': (sc is not None and sc >= 150),
                      'pass_500': (sc is not None and sc >= 500)})
results['crtx_validated'] = crtx_rows

# ------------------------------------------------- cluster protein panel
cand = {}
for g in ['crtE', 'crtB', 'crtI', 'crtY', 'crtZ', 'crtM', 'crtN']:
    cand.update(read_fasta(f'{BASE}/screen2/work/gene_seqs/crt{g[3:]}_candidates.faa'))
refs = read_fasta(f'{BASE}/screen2/work/gene_seqs/references.faa')
neighbors = read_fasta(f'{BASE}/shared/neighbors_proteins.faa')
pool = {}
pool.update(cand); pool.update(neighbors)
for k, v in refs.items():
    pool[k] = v
# candidate files are keyed by the taxon's CrtX accession, not by the gene's protein id
gene_by_taxon = {}
for g in ['crtE', 'crtB', 'crtI', 'crtY', 'crtZ', 'crtM', 'crtN']:
    gene_by_taxon[g] = read_fasta(f'{BASE}/screen2/work/gene_seqs/{g}_candidates.faa')

taxon_map = json.load(open(f'{BASE}/screen2/work/gene_seqs/taxon_gene_pids.json'))
cluster_items = []  # (label, seq, intended_gene, strain)
def add_cluster(strain, gene, pid, crtx_acc=None):
    seq = pool.get(pid)
    if seq is None and crtx_acc:
        seq = gene_by_taxon.get(gene, {}).get(crtx_acc)
    if seq:
        cluster_items.append((f'{strain}|{gene}|{pid}', seq, gene, strain))
    else:
        cluster_items.append((f'{strain}|{gene}|{pid}', None, gene, strain))

for crtx_acc, strain in [('XIH30779.1', 'Pantoea_ananatis'), ('AAZ73128.1', 'DC260'),
                         ('AAZ73140.1', 'DC416'), ('AAZ73147.1', 'DC413')]:
    for gene, pid in taxon_map.get(crtx_acc, {}).items():
        if gene in ('crtE', 'crtB', 'crtI', 'crtY', 'crtZ'):
            add_cluster(strain, gene, pid, crtx_acc)
for gene, pid in taxon_map.get('BBA66854.1', {}).items():
    if gene in ('crtE', 'crtB', 'crtI', 'crtY'):
        add_cluster('Akiakane', gene, pid, 'BBA66854.1')
# Eho10 Swiss-Prot neighbours (crtY Q01331, crtZ Q01332) and arbitrated crtB/I (STQ61409/10)
swiss = read_fasta(f'{BASE}/screen2/work/gene_seqs/swissprot_refs.faa')
if 'SP_crtY__Q01331' in swiss:
    cluster_items.append(('Eho10|crtY|Q01331', swiss['SP_crtY__Q01331'], 'crtY', 'Eho10'))
if 'SP_crtZ__Q01332' in swiss:
    cluster_items.append(('Eho10|crtZ|Q01332', swiss['SP_crtZ__Q01332'], 'crtZ', 'Eho10'))
add_cluster('Eho10', 'crtB', 'STQ61409.1', 'STQ61412.1')   # annotated crtM; arbitrated crtB (screen8)
add_cluster('Eho10', 'crtI', 'STQ61410.1', 'STQ61412.1')   # annotated crtN; arbitrated crtI (screen8)
# fix gene lookup for the two arbitrated Eho10 proteins: they live in the crtM/crtN candidate files
_fixed = []
for label, seq, gene, strain in cluster_items:
    if seq is None and label.startswith('Eho10|crtB|'):
        seq = gene_by_taxon.get('crtM', {}).get('STQ61412.1')
    if seq is None and label.startswith('Eho10|crtI|'):
        seq = gene_by_taxon.get('crtN', {}).get('STQ61412.1')
    _fixed.append((label, seq, gene, strain))
cluster_items = _fixed

have = [(l, s) for l, s, _, _ in cluster_items if s]
write_fasta(f'{OUT}/cluster_panel.faa', have)
cluster_scores = {}
for g in ['crtE', 'crtB', 'crtI', 'crtY', 'crtZ']:
    cluster_scores[g] = hmm_best(PROFILES[g], f'{OUT}/cluster_panel.faa', f'cluster_{g}')
cluster_rows = []
for label, seq, gene, strain in cluster_items:
    if seq is None:
        cluster_rows.append({'label': label, 'intended_gene': gene, 'strain': strain, 'bits': None,
                             'note': '配列をプロジェクト内に取得できず'})
        continue
    sc, ev = cluster_scores[gene].get(label, (None, None))
    # cross-scores against the confusable partner profile
    cross = {}
    partner = {'crtB': 'crtI', 'crtI': 'crtB'}.get(gene)
    cluster_rows.append({'label': label, 'intended_gene': gene, 'strain': strain,
                         'length': len(seq), 'bits': sc, 'evalue': ev,
                         'pass_threshold': (sc is not None and sc >= THRESH[gene])})
results['cluster_panel'] = cluster_rows

# ------------------------------------------------- Swiss-Prot cross-matrix
write_fasta(f'{OUT}/swiss_panel.faa', list(swiss.items()))
cross = {}
for g in PROFILES:
    cross[g] = hmm_best(PROFILES[g], f'{OUT}/swiss_panel.faa', f'swiss_{g}')
groups = defaultdict(list)
for name in swiss:
    m = re.match(r'SP_(crt\w+)__', name)
    if m: groups[m.group(1)].append(name)
cross_summary = {}
for prof in PROFILES:
    cross_summary[prof] = {}
    for grp, names in sorted(groups.items()):
        vals = [cross[prof][n][0] for n in names if n in cross[prof]]
        cross_summary[prof][grp] = {'n': len(names), 'n_scored': len(vals),
                                    'min': min(vals) if vals else None,
                                    'median': st.median(vals) if vals else None,
                                    'max': max(vals) if vals else None}
results['swiss_cross'] = cross_summary
# detailed rows for the two confusable pairs
detail = []
for name in swiss:
    m = re.match(r'SP_(crt\w+)__', name)
    if not m: continue
    row = {'seq': name, 'true_family': m.group(1)}
    for prof in PROFILES:
        row[f'{prof}_bits'] = cross[prof].get(name, (None, None))[0]
    detail.append(row)
results['swiss_detail'] = detail

# ------------------------------------------------- negative genome panels
neg_genomes = {
    'Escherichia_coli_MG1655': f'{BASE}/screen3/work/proteomes/GCF_000005845.2.faa',
    'Pseudomonas_aeruginosa_PAO1': f'{BASE}/screen3/work/proteomes/GCF_000006765.1.faa',
}
neg_summary = {}
neg_top = {}
for gname, path in neg_genomes.items():
    desc = read_fasta_desc(path)
    neg_summary[gname] = {}
    neg_top[gname] = {}
    for prof in PROFILES:
        b = hmm_best(PROFILES[prof], path, f'neg_{gname}_{prof}')
        vals = sorted((v[0] for v in b.values()), reverse=True)
        neg_summary[gname][prof] = {
            'n_proteins': len(desc), 'n_hits_E100': len(vals),
            'max': vals[0] if vals else None,
            'n_ge_20': sum(1 for v in vals if v >= 20),
            'n_ge_150': sum(1 for v in vals if v >= 150),
            'n_ge_threshold': sum(1 for v in vals if v >= THRESH[prof]),
        }
        top = sorted(b.items(), key=lambda kv: -kv[1][0])[:5]
        neg_top[gname][prof] = [{'id': k, 'bits': v[0], 'header': desc.get(k, ('', ''))[0]} for k, v in top]
results['negative_genomes'] = neg_summary
results['negative_top'] = neg_top

# curated non-target subsets from negative genomes (annotation-based)
terms = {
    'crtX': ['glycosyltransferase', 'glucosyltransferase'],
    'crtZ': ['desaturase'],
    'crtE': ['prenyltransferase', 'diphosphate synthase', 'polyprenyl', 'octaprenyl', 'undecaprenyl', 'farnesyl'],
    'crtB': ['synthase'],
    'crtI': ['desaturase', 'dehydrogenase'],
    'crtY': ['cyclase'],
}
curated = {}
for gname, path in neg_genomes.items():
    desc = read_fasta_desc(path)
    for prof, keys in terms.items():
        sel = {k: v for k, v in desc.items() if any(t in v[0].lower() for t in keys)}
        if not sel: continue
        fa = f'{OUT}/cur_{gname}_{prof}.faa'
        write_fasta(fa, [(k, v[1]) for k, v in sel.items()])
        b = hmm_best(PROFILES[prof], fa, f'cur_{gname}_{prof}')
        vals = [v[0] for v in b.values()]
        curated.setdefault(prof, []).append({
            'genome': gname, 'n_selected': len(sel), 'n_scored': len(vals),
            'max': max(vals) if vals else None,
            'median': st.median(vals) if vals else None,
            'top': sorted(({'id': k, 'bits': v[0], 'header': sel[k][0]} for k, v in b.items()),
                          key=lambda r: -r['bits'])[:3]})
results['curated_nontarget'] = curated

# ------------------------------------------------- Paracoccus haeundaensis proteome (all genes)
para_path = f'{BASE}/screen5/work/proteomes_28211/GCF_006239215.1.faa'
para = {}
for prof in PROFILES:
    b = hmm_best(PROFILES[prof], para_path, f'para_{prof}')
    top = sorted(b.items(), key=lambda kv: -kv[1][0])[:3]
    para[prof] = [{'id': k, 'bits': v[0]} for k, v in top]
results['paracoccus_proteome_best'] = para

# ------------------------------------------------- threshold proximity
ledger = list(csv.DictReader(open(f'{BASE}/screen4/台帳_v1.0_種レベル.tsv'), delimiter='\t'))
def band(rows, valkey, T, frac=0.20):
    lo, hi = T * (1 - frac), T * (1 + frac)
    return [r for r in rows if r[valkey] not in ('', None) and lo <= float(r[valkey]) <= hi]

crtx_near = {}
for T in (150.0, 500.0):
    sel = band(ledger, 'hmm_bits', T)
    crtx_near[str(int(T))] = [{'species': r['species'], 'accession': r['accession'],
                               'bits': float(r['hmm_bits']), 'verdict': r['verdict_v1.0'],
                               'family': r['family'], 'genus': r['genus']} for r in sel]
results['crtx_near_threshold'] = crtx_near

gm = list(csv.DictReader(open(f'{BASE}/screen19/work/gene_matrix.tsv'), delimiter='\t'))
gene_near = {}
gene_dist = {}
for g, T in [('crtE', 403.0), ('crtB', 300.0), ('crtI', 300.0), ('crtY', 300.0), ('crtZ', 150.0)]:
    key = f'{g}_bits'; skey = f'{g}_status'
    vals = [float(r[key]) for r in gm if r[key] not in ('', None)]
    sel = [r for r in gm if r[key] not in ('', None) and T * 0.8 <= float(r[key]) <= T * 1.2]
    gene_dist[g] = {'n': len(vals), 'min': min(vals), 'p5': sorted(vals)[int(0.05 * len(vals))],
                    'median': st.median(vals), 'max': max(vals),
                    'n_below_threshold': sum(1 for v in vals if v < T)}
    gene_near[g] = {'n_in_band': len(sel),
                    'status_counts': Counter(r[skey] for r in sel),
                    'rows': [{'species': r['species'], 'bits': float(r[key]), 'status': r[skey],
                              'family': r['family']} for r in sel]}
    gene_near[g]['status_counts'] = dict(gene_near[g]['status_counts'])
results['gene_near_threshold'] = gene_near
results['gene_score_distribution_main'] = gene_dist

# per-family status fractions in main set (sensitivity by family)
fam_stats = {}
for g in ['crtE', 'crtB', 'crtI', 'crtY', 'crtZ']:
    skey = f'{g}_status'
    per = {}
    for fam, rows in defaultdict(list, {f: [r for r in gm if r['family'] == f] for f in set(r['family'] for r in gm)}).items():
        c = Counter(r[skey] for r in rows)
        per[fam] = {'n': len(rows), **dict(c)}
    fam_stats[g] = per
results['family_status_main'] = fam_stats

# alpha score distribution by family (candidates and above)
alpha_rows = _ac_rows
seen = {}
for r in alpha_rows:
    if isinstance(r, dict):
        seen[r['accession']] = r
alpha_fam = defaultdict(list)
for r in seen.values():
    alpha_fam[r.get('organism', '').split()[0]].append(r)  # genus proxy; family resolved below via taxonomy file
tax = {}
try:
    tax = json.load(open(f'{BASE}/screen5/work/alpha_taxonomy.json'))
except Exception:
    pass
results['alpha_crtx_by_genus'] = {g: {'n': len(v), 'max': max(x['hmm_bits'] for x in v),
                                     'median': st.median([x['hmm_bits'] for x in v])}
                                  for g, v in sorted(alpha_fam.items()) if len(v) >= 3}

# ------------------------------------------------- seed composition
def seed_comp(aln_path, verified_path=None):
    ids = [l[1:].strip().split()[0] for l in open(aln_path) if l.startswith('>')]
    inv = {}
    for crtx_acc, mp in taxon_map.items():
        for gene, pid in mp.items():
            inv[pid] = crtx_acc
    ledger_by_acc = {r['accession']: r for r in ledger}
    fams = Counter(); mapped = 0
    for i in ids:
        src = inv.get(i)
        row = ledger_by_acc.get(src) if src else ledger_by_acc.get(i)
        if row:
            mapped += 1; fams[row['family']] += 1
    out = {'n': len(ids), 'mapped_to_ledger': mapped, 'families': dict(fams.most_common())}
    if verified_path and os.path.exists(verified_path):
        vids = [l[1:].strip().split()[0] for l in open(verified_path) if l.startswith('>')]
        out['verified_subset_n'] = len(vids)
        out['aln_not_in_verified'] = len([i for i in ids if i not in set(vids)])
    return out

seed_info = {'crtX': {'n': 111, 'note': 'screen1 hmm_seed.faa (UniRef50/注釈ベース)'}}
for g in ['crtE', 'crtB', 'crtI', 'crtY']:
    seed_info[g] = seed_comp(f'{BASE}/screen2/work/gene_seqs/{g}_aln.faa',
                             f'{BASE}/screen2/work/gene_seqs/{g}.faa')
seed_info['crtZ'] = seed_comp(f'{BASE}/screen4/work/profiles/crtZ_aln.faa')
results['seed_composition'] = seed_info

with open(f'{OUT}/validation_summary.json', 'w') as fh:
    json.dump(results, fh, ensure_ascii=False, indent=1, default=str)
print('done')
print(json.dumps({k: (len(v) if isinstance(v, list) else 'obj') for k, v in results.items()}, ensure_ascii=False))
