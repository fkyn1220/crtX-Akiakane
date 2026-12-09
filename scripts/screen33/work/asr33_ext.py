#!/usr/bin/env python3
"""screen33 extensions to screen7's asr_lib:
- BinTreePoly: BinTree variant that does NOT resolve polytomies.
- fit_er_prior / fit_ard_prior: Mk fits with arbitrary root prior.
- simulate_states: unconditional forward CTMC simulation of tip states.
- dict-tree utilities for support-based contraction + random resolutions.
"""
import numpy as np
from scipy.optimize import minimize
import sys, os
sys.path.insert(0, os.path.expanduser('~/workspace/crtx-bacteria/screen7/work'))
from asr_lib import loglik, trans_probs  # noqa: E402


class BinTreePoly:
    """Same node layout as asr_lib.BinTree but keeps polytomies."""

    def __init__(self, newick_path=None, newick_str=None):
        import dendropy
        if newick_str is not None:
            t = dendropy.Tree.get(data=newick_str, schema='newick', preserve_underscores=True)
        else:
            t = dendropy.Tree.get(path=newick_path, schema='newick', preserve_underscores=True)
        self.nodes = []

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


def fit_ard_prior(tree, states, prior, starts=((0.02, 0.2), (0.5, 0.05), (0.1, 0.1))):
    def negll(x):
        return -loglik(tree, states, np.exp(x[0]), np.exp(x[1]), prior)
    best = None
    for s in starts:
        r = minimize(negll, [np.log(s[0]), np.log(s[1])], method='Nelder-Mead',
                     options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 3000})
        if best is None or r.fun < best.fun:
            best = r
    return {'q01': float(np.exp(best.x[0])), 'q10': float(np.exp(best.x[1])),
            'loglik': -float(best.fun), 'k': 2}


def fit_er_prior(tree, states, prior, starts=(0.05, 0.5, 0.01)):
    def negll(x):
        q = np.exp(x[0])
        return -loglik(tree, states, q, q, prior)
    best = None
    for s in starts:
        r = minimize(negll, [np.log(s)], method='Nelder-Mead',
                     options={'xatol': 1e-6, 'fatol': 1e-8, 'maxiter': 2000})
        if best is None or r.fun < best.fun:
            best = r
    q = float(np.exp(best.x[0]))
    return {'q01': q, 'q10': q, 'loglik': -float(best.fun), 'k': 1}


def simulate_states(tree, q01, q10, root_state, rng):
    """Unconditional forward simulation; returns dict tip_label -> state."""
    node_state = {tree.root: root_state}
    states = {}
    for i in tree.preorder:
        for c in tree.nodes[i]['children']:
            P = trans_probs(q01, q10, tree.nodes[c]['length'])
            p = P[node_state[i]]
            node_state[c] = int(rng.choice([0, 1], p=p / p.sum()))
            if tree.nodes[c]['tip'] is not None:
                states[tree.nodes[c]['tip']] = node_state[c]
    return states


# ---------- dict-tree utilities (support contraction / resolution) ----------
def tree_to_dict(path):
    import dendropy
    t = dendropy.Tree.get(path=path, schema='newick', preserve_underscores=True)

    def conv(dn):
        sup = None
        if not dn.is_leaf() and dn.label:
            try:
                sup = float(str(dn.label).split(':')[0])
            except ValueError:
                sup = None
        return {'tip': dn.taxon.label if dn.is_leaf() else None,
                'length': float(dn.edge_length) if dn.edge_length else 0.0,
                'support': sup,
                'children': [conv(c) for c in dn.child_node_iter()]}

    return conv(t.seed_node)


def contract_low_support(node, thr):
    """Merge internal child nodes with support < thr into their parent
    (children are lifted; the contracted edge length is dropped)."""
    new_children = []
    for c in node['children']:
        c = contract_low_support(c, thr)
        if c['children'] and c['support'] is not None and c['support'] < thr:
            new_children.extend(c['children'])
        else:
            new_children.append(c)
    node['children'] = new_children
    return node


def count_polytomies(node):
    n = 1 if len(node['children']) > 2 else 0
    return n + sum(count_polytomies(c) for c in node['children'])


def resolve_random(node, rng):
    """Randomly resolve polytomies with zero-length internal edges."""
    ch = [resolve_random(c, rng) for c in node['children']]
    if len(ch) <= 2:
        node['children'] = ch
        return node
    groups = ch[:]
    rng.shuffle(groups)
    while len(groups) > 2:
        a = groups.pop()
        b = groups.pop()
        groups.append({'tip': None, 'length': 0.0, 'support': None, 'children': [a, b]})
        rng.shuffle(groups)
    node['children'] = groups
    return node


def dict_to_newick(node, is_root=False):
    if node['tip'] is not None:
        return "'%s':%.6f" % (node['tip'], node['length'])
    inner = ','.join(dict_to_newick(c) for c in node['children'])
    if is_root:
        return '(%s);' % inner
    return '(%s):%.6f' % (inner, node['length'])
