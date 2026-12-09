#!/usr/bin/env python3
"""Lightweight Newick tools for the GTDB bac120 tree (avoids dendropy's
memory blow-up on ~70k-tip trees). Arrays: parent, children, length, label."""
import re

def parse_newick(path):
    """Stack-based parser. Handles quoted labels (which may contain ':'
    and ';'), bare support values after ')', and quoted internal labels."""
    txt = open(path).read().strip()
    parent, children, length, label = [], [], [], []
    def new_node(par):
        parent.append(par); children.append([]); length.append(0.0); label.append(None)
        return len(parent) - 1
    root = new_node(-1)
    stack = [root]
    last = root  # node that a following ':length' belongs to
    i, n = 0, len(txt)
    def read_length(i):
        # txt[i] == ':' -> returns (value, next_i)
        j = i + 1
        while j < n and txt[j] not in ',();':
            j += 1
        return float(txt[i + 1:j]), j
    def skip_label(i):
        # internal label after ')': quoted or bare; returns next_i (at ':' or delimiter)
        if i < n and txt[i] == "'":
            return txt.index("'", i + 1) + 1
        j = i
        while j < n and txt[j] not in ':,();':
            j += 1
        return j
    while i < n:
        ch = txt[i]
        if ch == '(':
            node = new_node(stack[-1])
            children[stack[-1]].append(node)
            stack.append(node)
            last = node
            i += 1
        elif ch == ',':
            i += 1
        elif ch == ')':
            last = stack.pop()
            i += 1
            i = skip_label(i)
            if i < n and txt[i] == ':':
                v, i = read_length(i)
                length[last] = v
        elif ch == ';':
            break
        elif ch == "'":
            j = txt.index("'", i + 1)
            node = new_node(stack[-1])
            children[stack[-1]].append(node)
            label[node] = txt[i + 1:j]
            last = node
            i = j + 1
            if i < n and txt[i] == ':':
                v, i = read_length(i)
                length[node] = v
        elif ch in ' \n\r\t':
            i += 1
        else:
            j = i
            while j < n and txt[j] not in ':,();':
                j += 1
            node = new_node(stack[-1])
            children[stack[-1]].append(node)
            label[node] = txt[i:j].strip()
            last = node
            i = j
            if i < n and txt[i] == ':':
                v, i = read_length(i)
                length[node] = v
    return {'parent': parent, 'children': children, 'length': length, 'label': label, 'root': root}

def tip_map(tree):
    return {tree['label'][i]: i for i in range(len(tree['label'])) if tree['label'][i]}

def ancestors(tree, node):
    out = []
    i = node
    while i != -1:
        out.append(i)
        i = tree['parent'][i]
    return out

def mrca(tree, nodes):
    common = ancestors(tree, nodes[0])
    for nd in nodes[1:]:
        anc = set(ancestors(tree, nd))
        common = [a for a in common if a in anc]
    return common[0]  # deepest common ancestor (ancestors are leaf->root order)

def prune_newick(tree, keep_labels):
    """Return Newick string pruned to keep_labels, suppressing unary nodes
    (branch lengths summed), labels single-quoted."""
    keep = set(keep_labels)
    # mark nodes to retain: tips in keep + their ancestors
    retain = set()
    for lab, idx in tip_map(tree).items():
        if lab in keep:
            i = idx
            while i != -1 and i not in retain:
                retain.add(i)
                i = tree['parent'][i]
    def emit(i, acc_len):
        kids = [c for c in tree['children'][i] if c in retain]
        if not kids:
            return f"'{tree['label'][i]}':{acc_len + tree['length'][i]:.10g}"
        parts = []
        for c in kids:
            parts.append(emit(c, 0.0))
        # unary suppression handled by caller passing accumulated length;
        # here internal node: if single child, merge
        if len(parts) == 1 and tree['label'][i] is None and i != tree['root']:
            # strip the child's own trailing length and re-add combined
            return parts[0]
        return '(' + ','.join(parts) + f"):{acc_len + tree['length'][i]:.10g}"
    # The simple emit above does not sum unary lengths correctly; do an
    # explicit two-pass approach instead.
    def build(i):
        """returns (newick_without_own_length, total_length_to_parent)"""
        kids = [c for c in tree['children'][i] if c in retain]
        if not kids:
            return (f"'{tree['label'][i]}'", tree['length'][i])
        subs = [build(c) for c in kids]
        if len(subs) == 1 and tree['label'][i] is None and i != tree['root']:
            s, l = subs[0]
            return (s, l + tree['length'][i])
        inner = ','.join(f"{s}:{l:.10g}" for s, l in subs)
        return ('(' + inner + ')', tree['length'][i])
    body, _ = build(tree['root'])
    return body + ';'
