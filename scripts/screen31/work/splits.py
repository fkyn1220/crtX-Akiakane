import re, sys, json
def parse(s):
    s = s.strip().rstrip(';')
    toks = re.findall(r'\(|\)|,|:[^,()]+|[^,():]+', s)
    pos = 0
    def node():
        nonlocal pos
        children = []; support = None
        if toks[pos] == '(':
            pos += 1
            while True:
                children.append(node())
                if toks[pos] == ',': pos += 1; continue
                if toks[pos] == ')': pos += 1; break
            if pos < len(toks) and not toks[pos].startswith(':') and toks[pos] not in (',', ')', '('):
                support = toks[pos]; pos += 1
            if pos < len(toks) and toks[pos].startswith(':'): pos += 1
            taxa = frozenset().union(*[c[0] for c in children]) if children else frozenset()
            return (taxa, children, support)
        else:
            name = toks[pos]; pos += 1
            if pos < len(toks) and toks[pos].startswith(':'): pos += 1
            return (frozenset([name]), [], None)
    return node()
def splitmap(tree_str):
    root = parse(tree_str)
    alltaxa = root[0]
    out = {}
    def walk(n):
        taxa, children, sup = n
        for c in children:
            s = c[0]
            if 1 < len(s) < len(alltaxa):
                key = min(s, alltaxa - s, key=lambda x: (len(x), sorted(x)))
                out[key] = c[2]
            walk(c)
    walk(root)
    return alltaxa, out
def load1(fn):
    return open(fn).read().strip().split(';')[0] + ';'
def sup_parse(s):
    # IQ-TREE treefile labels: 'SH-aLRT/UFBoot' e.g. '99.5/100' or single value
    if s is None: return (None, None)
    parts = s.split('/')
    try:
        if len(parts) == 2: return (float(parts[0]), float(parts[1]))
        return (None, float(parts[0]))
    except ValueError:
        return (None, None)
if __name__ == '__main__':
    a_fn, b_fn, a_name, b_name = sys.argv[1:5]
    ta, sa = splitmap(load1(a_fn))
    tb, sb = splitmap(load1(b_fn))
    assert ta == tb, 'taxa mismatch'
    shared = set(sa) & set(sb)
    only_a = {k: v for k, v in sa.items() if k not in sb}
    only_b = {k: v for k, v in sb.items() if k not in sa}
    # a split in A conflicts with B if B has a split that is incompatible (overlapping but neither nested nor disjoint)
    def conflicts(split, other):
        s = set(split)
        comp = set(ta) - s
        hits = []
        for o in other:
            o = set(o)
            if (s & o) and not (s <= o or o <= s or s <= (set(ta)-o) or (set(ta)-o) <= s or not (s & (set(ta)-o)) or not (o & comp)):
                pass
            inter1 = s & o; inter2 = s & (set(ta)-o); inter3 = comp & o; inter4 = comp & (set(ta)-o)
            if inter1 and inter2 and inter3 and inter4:
                hits.append(o)
        return hits
    res = {'n_taxa': len(ta), 'splits_A': len(sa), 'splits_B': len(sb), 'shared': len(shared),
           'RF': len(only_a) + len(only_b)}
    def supported(d, min_alrt=80, min_ufb=95):
        out = []
        for k, v in d.items():
            alrt, ufb = sup_parse(v)
            if (alrt is not None and alrt >= min_alrt) or (ufb is not None and ufb >= min_ufb):
                out.append((k, v))
        return out
    conf_a = []
    for k, v in supported(only_a):
        hits = conflicts(k, sb)
        if hits: conf_a.append({'split_size': len(k), 'support': v, 'taxa': sorted(k), 'n_conflicting_in_other': len(hits)})
    conf_b = []
    for k, v in supported(only_b):
        hits = conflicts(k, sa)
        if hits: conf_b.append({'split_size': len(k), 'support': v, 'taxa': sorted(k), 'n_conflicting_in_other': len(hits)})
    res[f'supported_conflicts_in_{a_name}'] = sorted(conf_a, key=lambda d: -d['split_size'])
    res[f'supported_conflicts_in_{b_name}'] = sorted(conf_b, key=lambda d: -d['split_size'])
    print(json.dumps(res, indent=1, ensure_ascii=False))
