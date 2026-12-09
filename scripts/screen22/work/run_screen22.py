#!/usr/bin/env python3
"""screen22: isolation-source reclassification x crtX presence / cluster type.

Merges the screen22 reclassification with
  - cluster type per species (main crtX list, bridged via census GCF ->
    NCBI organism name in screen13 genome reports; 'Candidatus ' stripped),
  - family per species (GTDB r232 taxonomy via census GCF),
then runs:
  * category (6) x crtX presence: chi-square permutation test + Cramer's V,
    per-category 2x2 Fisher (category vs rest) with BH correction,
  * focused animal-vs-rest Fisher test (the author's hypothesis),
  * positives only: category x Akiakane-type (binary), same machinery,
    plus the full cluster-type distribution per category (descriptive),
  * family stratification: family x category composition, crtX rate by
    family, and animal-vs-rest x crtX within the two largest families.
"""
import os, re, gzip, json
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W13 = os.path.join(ROOT, 'screen13', 'work')
W = os.path.join(ROOT, 'screen22', 'work')
rng = np.random.default_rng(20261207)

# ---------- merge ----------
df = pd.read_csv(os.path.join(W, 'reclassification_draft.tsv'), sep='\t')

rep = json.load(open(os.path.join(W13, 'frame_genome_reports.json')))
org = {r['accession']: r.get('organism', {}).get('organism_name', '')
       for r in rep['reports']}
df['ncbi_name'] = df['gcf'].map(org)

ml = {}
for line in open(os.path.join(ROOT, 'crtXリスト_ガンマプロテオバクテリア.md')):
    if line.startswith('|'):
        c = [x.strip() for x in line.strip().strip('|').split('|')]
        if len(c) >= 8 and c[0] and c[0] != '生物名（種）' and not c[0].startswith('---'):
            ml[c[0]] = c[7]


def base_name(n):
    n = re.sub(r'^Candidatus\s+', '', str(n))
    n = n.strip('[]')
    return ' '.join(n.split()[:2])


df['base'] = df['ncbi_name'].map(base_name)
df['genus'] = df['base'].str.split().str[0]


def lookup_type(ncbi, base):
    cands = [str(ncbi).strip(), 'Candidatus ' + base, base,
             str(ncbi).strip('[]'), ' '.join(str(ncbi).strip('[]').split()[:2])]
    for c in cands:
        if c in ml:
            return ml[c]
    return np.nan


df['cluster_type'] = [lookup_type(n, b) for n, b in zip(df['ncbi_name'], df['base'])]
# types recorded only in main-list bullets (screen14 additions, no table row)
BULLET_TYPES = {'Pseudomonas cannabina': 'Akiakane型（crtZ分離）',
                'Pseudomonas oryzihabitans': 'Akiakane型（crtZ分離）'}
df.loc[df['cluster_type'].isna() & df['base'].isin(BULLET_TYPES),
       'cluster_type'] = df['base'].map(BULLET_TYPES)
KNOWN_TYPES = {'完全クラスター型', 'ほぼ完全クラスター型', 'Akiakane型（crtZ分離）',
               'crtX単独型', '部分クラスター型'}
df.loc[~df['cluster_type'].isin(KNOWN_TYPES), 'cluster_type'] = np.nan
df['akiakane'] = np.where(df['cluster_type'] == 'Akiakane型（crtZ分離）', 1,
                          np.where(df['cluster_type'].notna(), 0, np.nan))

fam = {}
want = set(df['gcf'])
with gzip.open(os.path.join(ROOT, 'screen7', 'work', 'gtdb',
                            'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        p = line.rstrip('\n').split('\t')
        gcf = p[0][3:] if p[0][:3] in ('RS_', 'GB_') else p[0]
        if gcf in want:
            m = re.search(r'f__([^;]+)', p[1])
            fam[gcf] = m.group(1) if m else ''
df['family'] = df['gcf'].map(fam)
df.to_csv(os.path.join(W, 'reclassification.tsv'), sep='\t', index=False)

CATS = ['animal', 'plant', 'soil', 'aquatic', 'other', 'unknown']
res = {'n_species': int(len(df))}

# ---------- helpers ----------
def fisher_2x2(a, b, c, d):
    orr, p = stats.fisher_exact([[a, b], [c, d]])
    # Woolf CI for OR
    if min(a, b, c, d) > 0:
        se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        lo, hi = np.exp(np.log(orr) + np.array([-1.96, 1.96]) * se)
    else:
        lo, hi = np.nan, np.nan
    return float(orr), float(p), float(lo), float(hi)


def perm_chi2(tab, nrep=100000):
    tab = np.asarray(tab, dtype=float)
    chi2_obs = stats.chi2_contingency(tab, correction=False)[0]
    row = tab.sum(1, keepdims=True)
    col = tab.sum(0)
    tot = tab.sum()
    exp = row @ col.reshape(1, -1) / tot
    # permute column labels
    y = np.repeat(np.arange(tab.shape[1]), col.astype(int))
    x = np.repeat(np.arange(tab.shape[0]), row.sum(1).astype(int))
    cnt = 0
    for _ in range(nrep):
        yp = rng.permutation(y)
        t = np.zeros_like(tab)
        np.add.at(t, (x, yp), 1)
        if stats.chi2_contingency(t, correction=False)[0] >= chi2_obs - 1e-12:
            cnt += 1
    p = (cnt + 1) / (nrep + 1)
    k = min(tab.shape) - 1
    cramv = float(np.sqrt(chi2_obs / (tot * k))) if k > 0 else np.nan
    return float(chi2_obs), float(p), cramv


def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        prev = min(prev, p[order[i]] * n / rank)
        q[order[i]] = prev
    return q


def cat_tests(d, outcome, cats):
    """per-category (cat vs rest) x outcome Fisher tests + overall perm test."""
    tab = pd.crosstab(d['new_category'], d[outcome]).reindex(
        index=[c for c in cats if c in d['new_category'].unique()],
        columns=[0, 1], fill_value=0)
    chi2, pp, cv = perm_chi2(tab.values)
    rows = []
    for cat in tab.index:
        a = int(tab.loc[cat, 1]); b = int(tab.loc[cat, 0])
        c_ = int(tab[1].sum() - a); d_ = int(tab[0].sum() - b)
        orr, p, lo, hi = fisher_2x2(a, b, c_, d_)
        rows.append({'category': cat, 'n': a + b, 'pos': a, 'neg': b,
                     'pos_rate': a / (a + b) if a + b else np.nan,
                     'OR': orr, 'OR_lo': lo, 'OR_hi': hi, 'p': p})
    t = pd.DataFrame(rows)
    t['q_BH'] = bh(t['p'].values)
    return tab, {'chi2': chi2, 'perm_p': pp, 'cramers_v': cv}, t


# ---------- 1. category x crtX (all 191; primary = classified only) ----------
classified = df[df.new_category != 'unknown'].copy()
res['category_counts_all'] = df['new_category'].value_counts().to_dict()
res['category_counts_classified'] = classified['new_category'].value_counts().to_dict()
tab, overall, per = cat_tests(classified, 'crtx_present',
                              ['animal', 'plant', 'soil', 'aquatic', 'other'])
res['cat_x_crtx_table'] = {str(k): {str(kk): int(vv) for kk, vv in v.items()}
                           for k, v in tab.to_dict('index').items()}
res['cat_x_crtx_overall'] = overall
res['cat_x_crtx_per_category'] = per.to_dict('records')

# focused: animal vs rest
a = classified[(classified.new_category == 'animal')]
r_ = classified[(classified.new_category != 'animal')]
orr, p, lo, hi = fisher_2x2(int(a.crtx_present.sum()), int((a.crtx_present == 0).sum()),
                            int(r_.crtx_present.sum()), int((r_.crtx_present == 0).sum()))
res['animal_vs_rest'] = {'n_animal': int(len(a)), 'animal_pos': int(a.crtx_present.sum()),
                         'n_rest': int(len(r_)), 'rest_pos': int(r_.crtx_present.sum()),
                         'OR': orr, 'p': p, 'OR_lo': lo, 'OR_hi': hi}

# ---------- 2. positives only: category x Akiakane ----------
pos = classified[(classified.crtx_present == 1) & classified['akiakane'].notna()].copy()
res['pos_with_type'] = int(len(pos))
res['pos_classified_no_type'] = int(((classified.crtx_present == 1) &
                                     classified['akiakane'].isna()).sum())
tab2, overall2, per2 = cat_tests(pos, 'akiakane',
                                 ['animal', 'plant', 'soil', 'aquatic', 'other'])
res['cat_x_akiakane_table'] = {str(k): {str(kk): int(vv) for kk, vv in v.items()}
                               for k, v in tab2.to_dict('index').items()}
res['cat_x_akiakane_overall'] = overall2
res['cat_x_akiakane_per_category'] = per2.to_dict('records')
full = pd.crosstab(pos['new_category'], pos['cluster_type'])
res['full_type_by_category'] = {str(k): {str(kk): int(vv) for kk, vv in v.items()}
                                for k, v in full.to_dict('index').items()}

# ---------- 3. family stratification ----------
res['family_x_category'] = {
    str(k): {str(kk): int(vv) for kk, vv in v.items()}
    for k, v in pd.crosstab(classified['family'], classified['new_category']).to_dict('index').items()}
res['crtx_rate_by_family'] = {
    str(k): {'n': int(v['n']), 'pos_rate': float(v['r'])}
    for k, v in classified.groupby('family')['crtx_present'].agg(['size', 'mean']).rename(
        columns={'size': 'n', 'mean': 'r'}).to_dict('index').items()}
fam_tests = {}
for f in ['Enterobacteriaceae', 'Erwiniaceae', 'Pseudomonadaceae', 'Halomonadaceae']:
    sub = classified[classified.family == f]
    if len(sub) == 0:
        # Erwiniaceae is inside Enterobacteriaceae in GTDB r232 for this frame;
        # fall back to genus-level split below
        continue
    aa = sub[sub.new_category == 'animal']
    rr = sub[sub.new_category != 'animal']
    if len(aa) and len(rr) and aa.crtx_present.nunique() + rr.crtx_present.nunique() > 1:
        o, pp_, lo_, hi_ = fisher_2x2(int(aa.crtx_present.sum()), int((aa.crtx_present == 0).sum()),
                                      int(rr.crtx_present.sum()), int((rr.crtx_present == 0).sum()))
        fam_tests[f] = {'n': int(len(sub)), 'n_animal': int(len(aa)),
                        'animal_pos': int(aa.crtx_present.sum()),
                        'rest_pos': int(rr.crtx_present.sum()), 'n_rest': int(len(rr)),
                        'OR': o, 'p': pp_}
res['animal_within_family'] = fam_tests
# genus-level notes
gen = {}
for g in ['Pantoea', 'Photorhabdus', 'Cronobacter', 'Pseudomonas']:
    sub = classified[classified.genus == g]
    if len(sub):
        gen[g] = {'n': int(len(sub)),
                  'cats': sub['new_category'].value_counts().to_dict(),
                  'pos': int(sub.crtx_present.sum())}
res['genus_notes'] = gen
# animal category composition by family
res['animal_by_family'] = classified[classified.new_category == 'animal'][
    'family'].value_counts().to_dict()
res['animal_species'] = classified[classified.new_category == 'animal'][
    ['gtdb_species', 'family', 'isolation_text', 'crtx_present']].to_dict('records')
res['neg_species_by_category'] = classified[classified.crtx_present == 0][
    ['gtdb_species', 'new_category', 'family']].to_dict('records')

json.dump(res, open(os.path.join(W, 'stats.json'), 'w'), indent=1, ensure_ascii=False,
          default=str)
print(json.dumps({k: res[k] for k in ['category_counts_all', 'category_counts_classified',
                                       'cat_x_crtx_overall', 'animal_vs_rest',
                                       'pos_with_type', 'cat_x_akiakane_overall']},
                 indent=1, ensure_ascii=False, default=str))
print(per.to_string())
print(per2.to_string())
