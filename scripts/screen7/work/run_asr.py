#!/usr/bin/env python3
"""screen7 step 2: ASR + model comparison on GTDB host tree frames."""
import os, gzip, re, json, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import BinTree, sankoff, sankoff_lex, fit_model, marginals, stochastic_map

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen7', 'work')

# species -> (family, genus) from GTDB taxonomy
sp_tax = {}
with gzip.open(os.path.join(W, 'gtdb', 'bac120_taxonomy_r232.tsv.gz'), 'rt') as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        lin = parts[1]
        ms = re.search(r's__([^;]+)$', lin)
        if not ms:
            continue
        sp = ms.group(1)
        if sp not in sp_tax:
            mf = re.search(r'f__([^;]+)', lin)
            mg = re.search(r'g__([^;]+)', lin)
            mo = re.search(r'o__([^;]+)', lin)
            sp_tax[sp] = {'family': mf.group(1) if mf else '', 'genus': mg.group(1) if mg else '',
                          'order': mo.group(1) if mo else ''}

def run_frame(name):
    print(f'\n===== FRAME {name} =====')
    tree = BinTree(os.path.join(W, f'host_tree_gtdb_sp_{name}.treefile'))
    fr = pd.read_csv(os.path.join(W, f'species_frame_{name}.tsv'), sep='\t', dtype=str)
    fr['state'] = fr['state'].astype(int)
    states = {}
    for _, r in fr.iterrows():
        if r['tip'] in tree.tip_index:
            states[r['tip']] = int(r['state'])
    print('tips in tree:', len(states), ' presence:', sum(states.values()), ' absence:', len(states) - sum(states.values()))
    assert len(states) == len(tree.tip_index), (len(states), len(tree.tip_index))

    out = {'frame': name, 'n_tips': len(states), 'n_pos': int(sum(states.values()))}
    # parsimony
    total, _ = sankoff(tree, states, 1.0, 1.0)
    steps_min_g, gains_min = sankoff_lex(tree, states, 'min_gains')
    steps_max_g, gains_max = sankoff_lex(tree, states, 'max_gains')
    losses_only, _ = sankoff(tree, states, np.inf, 1.0, root_state=1)
    gains_only, _ = sankoff(tree, states, 1.0, np.inf, root_state=0)
    out['parsimony'] = {'total_steps': total, 'gains_range_among_MPR': [gains_min, gains_max],
                        'losses_range_among_MPR': [int(total - gains_max), int(total - gains_min)],
                        'losses_only_root1': losses_only, 'gains_only_root0': gains_only}
    print('parsimony:', out['parsimony'])
    # ML models
    models = {}
    for kind in ('ER', 'ARD', 'H0', 'GAINONLY'):
        m = fit_model(tree, states, kind)
        m['AIC'] = 2 * m['k'] - 2 * m['loglik']
        models[kind] = m
        print(kind, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in m.items()})
    out['models'] = models
    # stochastic mapping under ARD and ER
    rng = np.random.default_rng(20261207)
    sm = {}
    for kind in ('ARD', 'ER'):
        m = models[kind]
        gs, ls = [], []
        for _ in range(1000):
            g, l, _ = stochastic_map(tree, states, m['q01'], m['q10'], rng)
            gs.append(g); ls.append(l)
        sm[kind] = {'gains_mean': float(np.mean(gs)), 'gains_ci95': [float(np.percentile(gs, 2.5)), float(np.percentile(gs, 97.5))],
                    'losses_mean': float(np.mean(ls)), 'losses_ci95': [float(np.percentile(ls, 2.5)), float(np.percentile(ls, 97.5))]}
        print('stochastic mapping', kind, sm[kind])
    out['stochastic_mapping'] = sm
    # marginals at key nodes under ARD
    m = models['ARD']
    marg = marginals(tree, states, m['q01'], m['q10'])
    fr['family'] = fr['gtdb_species'].map(lambda s: sp_tax.get(s, {}).get('family', ''))
    fr['genus'] = fr['gtdb_species'].map(lambda s: sp_tax.get(s, {}).get('genus', ''))
    fr['order'] = fr['gtdb_species'].map(lambda s: sp_tax.get(s, {}).get('order', ''))
    key = {'root': float(marg[tree.root][1])}
    for fam, grp in fr.groupby('family'):
        if len(grp) >= 4:
            node = tree.mrca(grp['tip'].tolist())
            key[f'MRCA_family_{fam}'] = {'P_present': float(marg[node][1]), 'n_tips': int(len(grp)),
                                         'n_pos': int(grp['state'].sum())}
    for ordname, grp in fr.groupby('order'):
        if len(grp) >= 4:
            node = tree.mrca(grp['tip'].tolist())
            key[f'MRCA_order_{ordname}'] = {'P_present': float(marg[node][1]), 'n_tips': int(len(grp)),
                                            'n_pos': int(grp['state'].sum())}
    pos_tips = fr[fr['state'] == 1]['tip'].tolist()
    node = tree.mrca(pos_tips)
    key['MRCA_all_positive'] = {'P_present': float(marg[node][1]), 'n_tips': int(len(tree.descendants_tips(node)))}
    sal = fr[fr['genus'] == 'Salinicola']
    if len(sal):
        node = tree.mrca(sal['tip'].tolist())
        key['MRCA_Salinicola'] = {'P_present': float(marg[node][1]), 'n_tips': int(len(sal)),
                                  'n_pos': int(sal['state'].sum())}
    out['key_node_marginals_ARD'] = key
    print('key nodes:', json.dumps(key, indent=1)[:1200])
    fr.to_csv(os.path.join(W, f'species_frame_{name}_annot.tsv'), sep='\t', index=False)
    with open(os.path.join(W, f'asr_results_{name}.json'), 'w') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    return out

results = {}
for name in ('primary', 'sens_cand', 'sens_abs200'):
    results[name] = run_frame(name)
print('\nALL DONE')
