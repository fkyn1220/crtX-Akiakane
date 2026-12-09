# Build candidate-tree files (2 topologies each) for pairwise AU tests.
# Topologies (branch lengths are re-optimized by IQ-TREE in --trees mode):
#   X  = crtX ML tree (screen7 crtX_ML.treefile)
#   CL = cluster tree crtE+B+I+Y (screen7 cluster_ML.treefile) -- used in screen7/24 AU
#   B, I, BI = built in this screen (tree_crtB.treefile etc.)
def first_tree(fn):
    txt = open(fn).read().strip()
    return txt.split(';')[0] + ';'
trees = {
    'X': first_tree('../../screen7/work/au/crtX_ML.treefile'),
    'CL': first_tree('../../screen7/work/au/cluster_ML.treefile'),
    'B': first_tree('tree_crtB.treefile'),
    'I': first_tree('tree_crtI.treefile'),
    'BI': first_tree('tree_crtBI.treefile'),
}
import json
json.dump({k: len(v) for k, v in trees.items()}, open('tree_sources.json', 'w'), indent=1)
pairs = {
    'B_vs_I_onB': ('B', 'I'), 'B_vs_I_onI': ('I', 'B'),
    'B_vs_X_onB': ('B', 'X'), 'B_vs_X_onX': ('X', 'B'),
    'I_vs_X_onI': ('I', 'X'), 'I_vs_X_onX': ('X', 'I'),
    'B_vs_BI_onB': ('B', 'BI'), 'B_vs_BI_onBI': ('BI', 'B'),
    'I_vs_BI_onI': ('I', 'BI'), 'I_vs_BI_onBI': ('BI', 'I'),
    'X_vs_BI_onX': ('X', 'BI'), 'X_vs_BI_onBI': ('BI', 'X'),
    'repro_fwd_onX': ('X', 'CL'), 'repro_rev_onBI': ('CL', 'X'),
}
for name, (a, b) in pairs.items():
    with open(f'trees_{name}.txt', 'w') as f:
        f.write(trees[a] + '\n' + trees[b] + '\n')
print('wrote', len(pairs), 'tree files')
