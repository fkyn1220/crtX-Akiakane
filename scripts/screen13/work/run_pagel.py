#!/usr/bin/env python3
"""screen13 step 3: Pagel (1994) correlated-evolution test between crtX
presence (X) and plant association (Y) on the GTDB host tree, primary frame,
species with classifiable source only. 4-state Mk: independent vs dependent."""
import os, sys, json
import numpy as np
import pandas as pd
import dendropy
from scipy.linalg import expm
from scipy.optimize import minimize
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
from asr_lib import BinTree

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen13', 'work')
m = pd.read_csv(os.path.join(W, 'frame_species_source.tsv'), sep='\t', dtype=str)
m = m[m['category'] != 'unknown'].copy()
m['plant'] = (m['category'] == 'plant_associated').astype(int)
m['crtx'] = m['crtx_present'].astype(int)
print('species for Pagel:', len(m), 'plant:', m['plant'].sum(), 'crtx+:', m['crtx'].sum())
print(pd.crosstab(m['crtx'], m['plant']))

tree = dendropy.Tree.get(path=os.path.join(ROOT, 'screen7', 'work', 'gtdb', 'bac120_r232.sp_labels.tree'),
                         schema='newick', preserve_underscores=True)
labels = {}
for nd in tree.leaf_node_iter():
    lab = nd.taxon.label
    labels[lab[3:] if lab.startswith('s__') else lab] = lab
keep = [labels[s] for s in m['gtdb_species'] if s in labels]
print('tree-matched:', len(keep))
tree.retain_taxa_with_labels(set(keep))
pruned = os.path.join(W, 'pagel_tree.treefile')
tree.write(path=pruned, schema='newick')

bt = BinTree(pruned)
state = {}
mm = m.set_index('gtdb_species')
for lab in bt.tip_index:
    sp = lab[3:] if lab.startswith('s__') else lab
    state[lab] = int(mm.loc[sp, 'crtx']) * 2 + int(mm.loc[sp, 'plant'])  # 0..3 (X*2+Y)

def loglik(Q):
    # 4-state pruning on BinTree (int node ids; branch length on child node)
    down = {}
    logscale = 0.0
    for node in bt.postorder:
        nd = bt.nodes[node]
        if nd['tip'] is not None:
            v = np.zeros(4); v[state[nd['tip']]] = 1.0
            down[node] = v
        else:
            v = np.ones(4)
            for ch in nd['children']:
                v = v * (expm(Q * bt.nodes[ch]['length']) @ down[ch])
            mx = v.max()
            if mx > 0:
                v = v / mx
                logscale += np.log(mx)
            down[node] = v
    return float(np.log(np.mean(down[bt.root])) + logscale)

def Q_ind(p):
    ax, bx, ay, by = p  # X: 0->1 ax, 1->0 bx ; Y likewise
    Q = np.zeros((4, 4))
    for s in range(4):
        x, y = s // 2, s % 2
        for (nx, ny, r) in ((1 - x, y, ax if x == 0 else bx), (x, 1 - y, ay if y == 0 else by)):
            Q[s, nx * 2 + ny] = r
    Q[np.diag_indices(4)] = -Q.sum(axis=1)
    return Q

def Q_dep(p):
    # rates: x gain depends on y (g0,g1), x loss (l0,l1), y gain (h0,h1), y loss (k0,k1)
    g0, g1, l0, l1, h0, h1, k0, k1 = p
    Q = np.zeros((4, 4))
    for s in range(4):
        x, y = s // 2, s % 2
        gx = g1 if y else g0
        lx = l1 if y else l0
        hy = h1 if x else h0
        ky = k1 if x else k0
        Q[s, (1 - x) * 2 + y] = gx if x == 0 else lx
        Q[s, x * 2 + (1 - y)] = hy if y == 0 else ky
    Q[np.diag_indices(4)] = -Q.sum(axis=1)
    return Q

def fit(Qfun, npar, starts=3):
    best = None
    rng = np.random.default_rng(3)
    for s in range(starts):
        x0 = rng.uniform(0.05, 3.0, npar) if s else np.full(npar, 0.5)
        res = minimize(lambda p: -loglik(Qfun(np.abs(p))), x0, method='Nelder-Mead',
                       options={'maxiter': 1500, 'xatol': 1e-3, 'fatol': 1e-4})
        if best is None or res.fun < best.fun:
            best = res
    return -best.fun, np.abs(best.x)

ll_ind, p_ind = fit(Q_ind, 4)
print('independent lnL:', ll_ind, 'rates (x01,x10,y01,y10):', np.round(p_ind, 3))
ll_dep, p_dep = fit(Q_dep, 8)
print('dependent   lnL:', ll_dep, 'rates (g0,g1,l0,l1,h0,h1,k0,k1):', np.round(p_dep, 3))
from scipy.stats import chi2
lrt = 2 * (ll_dep - ll_ind)
print('LRT = %.2f, df=4, p = %.3g' % (lrt, chi2.sf(lrt, 4)))
json.dump({'n': len(m), 'll_ind': ll_ind, 'll_dep': ll_dep, 'LRT': lrt,
           'p': float(chi2.sf(lrt, 4)), 'rates_ind': p_ind.tolist(), 'rates_dep': p_dep.tolist()},
          open(os.path.join(W, 'pagel_result.json'), 'w'), indent=1)
