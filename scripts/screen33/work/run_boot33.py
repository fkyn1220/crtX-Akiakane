#!/usr/bin/env python3
"""screen33 part 2: parametric bootstrap for boundary models.
Usage: run_boot33.py <frame> <null: H0|GAINONLY> <nreps>
Simulates tip states under the fitted null model (root fixed, one rate
on the boundary), refits null and ARD (stationary root prior, as in
screen7), and builds the null distribution of 2*dlnL. This avoids the
usual chi-square asymptotics, which are invalid when the null places a
rate on the parameter boundary (q01=0 or q10=0)."""
import os, sys, json, time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_lib import BinTree, fit_model, loglik
from asr33_ext import simulate_states

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W7 = os.path.join(ROOT, 'screen7', 'work')
W24 = os.path.join(ROOT, 'screen24', 'work')
W = os.path.join(ROOT, 'screen33', 'work')

frame, null, nreps = sys.argv[1], sys.argv[2], int(sys.argv[3])
if frame == 'primary':
    tree = BinTree(os.path.join(W7, 'host_tree_gtdb_sp_primary.treefile'))
    fr = pd.read_csv(os.path.join(W7, 'species_frame_primary.tsv'), sep='\t', dtype=str)
else:
    tree = BinTree(os.path.join(W24, 'host_tree_gtdb_sp_extended.treefile'))
    fr = pd.read_csv(os.path.join(W24, 'species_frame_extended.tsv'), sep='\t', dtype=str)
states_obs = {r['tip']: int(r['state']) for _, r in fr.iterrows() if r['tip'] in tree.tip_index}

null_fit = fit_model(tree, states_obs, null)
ard_fit = fit_model(tree, states_obs, 'ARD')
obs_stat = 2 * (ard_fit['loglik'] - null_fit['loglik'])
print(f'{frame}/{null}: null q01={null_fit["q01"]:.4f} q10={null_fit["q10"]:.4f} '
      f'lnL={null_fit["loglik"]:.3f}; ARD lnL={ard_fit["loglik"]:.3f}; observed 2dlnL={obs_stat:.3f}',
      flush=True)

root_state = 1 if null == 'H0' else 0


def fit_null_fast(states):
    return fit_model(tree, states, null)


def fit_ard_warm(states):
    def negll(x):
        return -loglik(tree, states, np.exp(x[0]), np.exp(x[1]), 'stationary')
    best = None
    for s in ((ard_fit['q01'], ard_fit['q10']), (0.05, null_fit['q10'] if null_fit['q10'] > 0 else 0.2)):
        r = minimize(negll, [np.log(s[0]), np.log(s[1])], method='Nelder-Mead',
                     options={'xatol': 1e-5, 'fatol': 1e-7, 'maxiter': 1500})
        if best is None or r.fun < best.fun:
            best = r
    return -float(best.fun)


rng = np.random.default_rng(20261208)
stats, degen, validate = [], 0, []
t0 = time.time()
for i in range(nreps):
    sim = simulate_states(tree, null_fit['q01'], null_fit['q10'], root_state, rng)
    if len(set(sim.values())) < 2:
        degen += 1
        stats.append(0.0)
        continue
    try:
        ln_null = fit_null_fast(sim)['loglik']
        ln_ard = fit_ard_warm(sim)
        stat = max(0.0, 2 * (ln_ard - ln_null))
    except Exception:
        stat = 0.0
    stats.append(stat)
    if i < 25:  # validate warm-start ARD against the full 3-start fit
        full = fit_model(tree, sim, 'ARD')['loglik']
        validate.append(abs(full - ln_ard))
    if (i + 1) % 100 == 0:
        print(f'  {i + 1}/{nreps} elapsed {time.time() - t0:.0f}s', flush=True)

stats = np.array(stats)
p_emp = (1 + int((stats >= obs_stat).sum())) / (1 + nreps)
out = {'frame': frame, 'null': null, 'nreps': nreps, 'degenerate_reps': degen,
       'null_params': {'q01': null_fit['q01'], 'q10': null_fit['q10'], 'loglik': null_fit['loglik']},
       'ard_loglik_obs': ard_fit['loglik'], 'observed_2dlnL': obs_stat,
       'boot_mean': float(stats.mean()), 'boot_sd': float(stats.std()),
       'boot_q95': float(np.percentile(stats, 95)), 'boot_max': float(stats.max()),
       'empirical_p': p_emp,
       'warmstart_max_abs_err_first25': float(max(validate)) if validate else None,
       'elapsed_s': time.time() - t0}
with open(os.path.join(W, f'boot33_{frame}_{null}.json'), 'w') as fh:
    json.dump(out, fh, indent=1)
np.save(os.path.join(W, f'boot33_{frame}_{null}_stats.npy'), stats)
print(json.dumps(out, indent=1), flush=True)
print('BOOT DONE', flush=True)
