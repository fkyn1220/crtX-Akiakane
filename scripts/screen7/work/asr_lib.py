#!/usr/bin/env python3
"""Binary-trait ASR toolkit: Fitch/Sankoff parsimony, Mk-model ML
(ER / ARD / constrained), marginal ancestral probabilities, and
stochastic mapping by uniformization. Pure numpy/scipy on top of
dendropy tree parsing."""
import numpy as np
from scipy.optimize import minimize

class BinTree:
    def __init__(self, newick_path):
        import dendropy
        t = dendropy.Tree.get(path=newick_path, schema='newick', preserve_underscores=True)
        t.resolve_polytomies()
        # index nodes in postorder
        self.nodes = []          # dicts: parent, children, length, tip_label or None
        def build(dn, parent):
            idx = len(self.nodes)
            self.nodes.append({'parent': parent, 'children': [],
                               'length': float(dn.edge_length) if dn.edge_length else 0.0,
                               'tip': dn.taxon.label if dn.is_leaf() else None})
            for ch in dn.child_node_iter():
                ci = build(ch, idx)
                self.nodes[idx]['children'].append(ci)
            return idx
        self.root = build(t.seed_node, -1)
        self.n = len(self.nodes)
        self.postorder = []
        def po(i):
            for c in self.nodes[i]['children']:
                po(c)
            self.postorder.append(i)
        po(self.root)
        self.preorder = self.postorder[::-1]
        self.tip_index = {self.nodes[i]['tip']: i for i in range(self.n) if self.nodes[i]['tip']}

    def mrca(self, labels):
        """node index of MRCA of tip labels (labels must exist)."""
        paths = []
        for lab in labels:
            i = self.tip_index[lab]
            path = []
            while i != -1:
                path.append(i)
                i = self.nodes[i]['parent']
            paths.append(path[::-1])
        common = paths[0]
        for p in paths[1:]:
            k = 0
            while k < len(common) and k < len(p) and common[k] == p[k]:
                k += 1
            common = common[:k]
        return common[-1]

    def descendants_tips(self, i):
        out = []
        stack = [i]
        while stack:
            j = stack.pop()
            if self.nodes[j]['tip']:
                out.append(self.nodes[j]['tip'])
            stack.extend(self.nodes[j]['children'])
        return out

# ---------- parsimony ----------
def sankoff(tree, states, gain_cost, loss_cost, root_state=None):
    """states: dict tip_label -> 0/1. Returns (min cost, DP table).
    Cost of transition 0->1 is gain_cost, 1->0 is loss_cost."""
    INF = np.inf
    dp = [None] * tree.n
    for i in tree.postorder:
        nd = tree.nodes[i]
        if nd['tip'] is not None:
            v = np.array([INF, INF])
            v[states[nd['tip']]] = 0.0
            dp[i] = v
        else:
            v = np.zeros(2)
            for s in (0, 1):
                tot = 0.0
                for c in nd['children']:
                    trans = np.array([0.0 if s == 0 else loss_cost,
                                      gain_cost if s == 0 else 0.0])
                    tot += np.min(dp[c] + trans)
                v[s] = tot
            dp[i] = v
    if root_state is None:
        return float(np.min(dp[tree.root])), dp
    return float(dp[tree.root][root_state]), dp

def sankoff_lex(tree, states, mode):
    """Lexicographic Sankoff: primary = total steps, secondary = gains
    (mode='min_gains' or 'max_gains'). Costs are (steps, gains) pairs
    compared lexicographically; implemented as steps*BIG +/- gains."""
    BIG = 1000.0
    sign = 1.0 if mode == 'min_gains' else -1.0
    def combine(steps, gains):
        return steps * BIG + sign * gains
    dp = [None] * tree.n
    for i in tree.postorder:
        nd = tree.nodes[i]
        if nd['tip'] is not None:
            v = np.array([np.inf, np.inf])
            v[states[nd['tip']]] = 0.0
            dp[i] = v
        else:
            v = np.zeros(2)
            for s in (0, 1):
                tot = 0.0
                for c in nd['children']:
                    cands = []
                    for sc in (0, 1):
                        step = 0 if sc == s else 1
                        gain = 1 if (s == 0 and sc == 1) else 0
                        cands.append(dp[c][sc] + combine(step, gain))
                    tot += min(cands)
                v[s] = tot
            dp[i] = v
    best = np.min(dp[tree.root])
    steps = int(round(best / BIG))
    rem = best - steps * BIG
    gains = int(round(rem * sign))
    return steps, gains

# ---------- Mk likelihood ----------
def trans_probs(q01, q10, t):
    q = q01 + q10
    if q <= 0:
        return np.eye(2)
    e = np.exp(-q * t)
    pi0, pi1 = q10 / q, q01 / q
    return np.array([[pi0 + pi1 * e, pi1 * (1 - e)],
                     [pi0 * (1 - e), pi1 + pi0 * e]])

def down_likelihoods(tree, states, q01, q10):
    """Returns (loglik, down) where down[i] = partial likelihood vector
    (scaled) at node i, and scales accumulated."""
    down = [None] * tree.n
    logscale = 0.0
    for i in tree.postorder:
        nd = tree.nodes[i]
        if nd['tip'] is not None:
            v = np.zeros(2)
            v[states[nd['tip']]] = 1.0
            down[i] = v
        else:
            v = np.ones(2)
            for c in nd['children']:
                P = trans_probs(q01, q10, tree.nodes[c]['length'])
                v = v * (P @ down[c])
            s = v.max()
            if s > 0:
                v = v / s
                logscale += np.log(s)
            down[i] = v
    return down, logscale

def loglik(tree, states, q01, q10, root_prior):
    down, logscale = down_likelihoods(tree, states, q01, q10)
    rv = down[tree.root]
    if isinstance(root_prior, str):
        if root_prior == 'flat':
            prior = np.array([0.5, 0.5])
        elif root_prior == 'stationary':
            q = q01 + q10
            prior = np.array([q10 / q, q01 / q]) if q > 0 else np.array([0.5, 0.5])
    else:
        prior = np.array(root_prior, dtype=float)
    tot = float(prior @ rv)
    return np.log(tot) + logscale if tot > 0 else -np.inf

def fit_model(tree, states, kind):
    """kind: 'ER', 'ARD', 'H0' (q01=0, root=1), 'GAINONLY' (q10=0, root=0),
    'ARD_root1' (ARD rates, root fixed 1), 'ARD_root0'."""
    def negll(x, root_prior):
        return -loglik(tree, states, np.exp(x[0]), np.exp(x[1]), root_prior)
    if kind == 'ER':
        f = lambda x: -loglik(tree, states, np.exp(x[0]), np.exp(x[0]), 'stationary')
        r = minimize(f, [np.log(0.05)], method='Nelder-Mead',
                     options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 2000})
        q = float(np.exp(r.x[0]))
        return {'kind': kind, 'q01': q, 'q10': q, 'loglik': -float(r.fun), 'k': 1}
    if kind in ('ARD', 'ARD_root1', 'ARD_root0'):
        prior = 'stationary' if kind == 'ARD' else ([0.0, 1.0] if kind == 'ARD_root1' else [1.0, 0.0])
        best = None
        for start in ([np.log(0.02), np.log(0.2)], [np.log(0.5), np.log(0.05)], [np.log(0.1), np.log(0.1)]):
            r = minimize(lambda x: negll(x, prior), start, method='Nelder-Mead',
                         options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 3000})
            if best is None or r.fun < best.fun:
                best = r
        return {'kind': kind, 'q01': float(np.exp(best.x[0])), 'q10': float(np.exp(best.x[1])),
                'loglik': -float(best.fun), 'k': 2}
    if kind == 'H0':
        f = lambda x: -loglik(tree, states, 0.0, np.exp(x[0]), [0.0, 1.0])
        r = minimize(f, [np.log(0.2)], method='Nelder-Mead',
                     options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 2000})
        return {'kind': kind, 'q01': 0.0, 'q10': float(np.exp(r.x[0])), 'loglik': -float(r.fun), 'k': 1}
    if kind == 'GAINONLY':
        f = lambda x: -loglik(tree, states, np.exp(x[0]), 0.0, [1.0, 0.0])
        r = minimize(f, [np.log(0.2)], method='Nelder-Mead',
                     options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 2000})
        return {'kind': kind, 'q01': float(np.exp(r.x[0])), 'q10': 0.0, 'loglik': -float(r.fun), 'k': 1}
    raise ValueError(kind)

def marginals(tree, states, q01, q10, root_prior='stationary'):
    """Marginal posterior state probabilities for all nodes (up-down pass)."""
    down, _ = down_likelihoods(tree, states, q01, q10)
    if root_prior == 'stationary':
        q = q01 + q10
        prior = np.array([q10 / q, q01 / q]) if q > 0 else np.array([0.5, 0.5])
    elif root_prior == 'flat':
        prior = np.array([0.5, 0.5])
    else:
        prior = np.array(root_prior, dtype=float)
    up = [None] * tree.n
    up[tree.root] = prior
    marg = [None] * tree.n
    marg[tree.root] = prior * down[tree.root]
    marg[tree.root] /= marg[tree.root].sum()
    for i in tree.preorder:
        for c in tree.nodes[i]['children']:
            P = trans_probs(q01, q10, tree.nodes[c]['length'])
            # contribution to child from parent side: sum over parent states of
            # up[i][s] * prod over siblings (P_sib @ down[sib]) * P[s, child_state]
            sib = np.ones(2)
            for c2 in tree.nodes[i]['children']:
                if c2 != c:
                    P2 = trans_probs(q01, q10, tree.nodes[c2]['length'])
                    sib = sib * (P2 @ down[c2])
            base = up[i] * sib  # proportional to likelihood of rest given node i state
            up_c = base @ P
            up_c = up_c / up_c.sum() if up_c.sum() > 0 else up_c
            up[c] = up_c
            m = up_c * down[c]
            marg[c] = m / m.sum() if m.sum() > 0 else m
    return marg

# ---------- stochastic mapping (uniformization) ----------
def _sample_branch_history(a, b, t, q01, q10, rng):
    """Sample a CTMC path on a branch of length t from state a to state b;
    return (n_gains, n_losses). Uniformization with endpoint conditioning."""
    if t <= 0:
        return (0, 0)
    Q = np.array([[-q01, q01], [q10, -q10]])
    omega = max(q01, q10) * 1.05 + 1e-9
    R = np.eye(2) + Q / omega
    lam = omega * t
    # distribution of number of virtual events N given endpoints
    max_n = int(lam + 12 * np.sqrt(lam + 1) + 20)
    ns = np.arange(0, max_n + 1)
    from scipy.stats import poisson
    pmf = poisson.pmf(ns, lam)
    Rn = np.eye(2)
    powers = [Rn.copy()]
    for _ in range(max_n):
        Rn = Rn @ R
        powers.append(Rn.copy())
    w = np.array([pmf[k] * powers[k][a, b] for k in range(max_n + 1)])
    if w.sum() <= 0:
        return (0, 0)
    w = w / w.sum()
    n = int(rng.choice(ns, p=w))
    if n == 0:
        return (0, 0)
    # forward-backward sampling of embedded chain states s_0..s_n, s_0=a, s_n=b
    # forward probs
    fwd = np.zeros((n + 1, 2))
    fwd[0, a] = 1.0
    for k in range(n):
        fwd[k + 1] = fwd[k] @ R
    states_path = [0] * (n + 1)
    states_path[n] = b
    for k in range(n, 0, -1):
        probs = fwd[k - 1] * R[:, states_path[k]]
        s = probs.sum()
        if s <= 0:
            states_path[k - 1] = states_path[k]
        else:
            states_path[k - 1] = int(rng.choice([0, 1], p=probs / s))
    gains = sum(1 for k in range(n) if states_path[k] == 0 and states_path[k + 1] == 1)
    losses = sum(1 for k in range(n) if states_path[k] == 1 and states_path[k + 1] == 0)
    return (gains, losses)

def stochastic_map(tree, states, q01, q10, rng, root_prior='stationary'):
    down, _ = down_likelihoods(tree, states, q01, q10)
    if root_prior == 'stationary':
        q = q01 + q10
        prior = np.array([q10 / q, q01 / q]) if q > 0 else np.array([0.5, 0.5])
    else:
        prior = np.array(root_prior, dtype=float)
    node_state = {}
    rp = prior * down[tree.root]
    node_state[tree.root] = int(rng.choice([0, 1], p=rp / rp.sum()))
    gains = losses = 0
    for i in tree.preorder:
        for c in tree.nodes[i]['children']:
            nd = tree.nodes[c]
            if nd['tip'] is not None:
                node_state[c] = states[nd['tip']]
            else:
                P = trans_probs(q01, q10, nd['length'])
                probs = P[node_state[i]] * down[c]
                node_state[c] = int(rng.choice([0, 1], p=probs / probs.sum()))
            g, l = _sample_branch_history(node_state[i], node_state[c], nd['length'], q01, q10, rng)
            gains += g
            losses += l
    return gains, losses, node_state
