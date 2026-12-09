#!/usr/bin/env python3
"""screen36 step 3b: panel score comparison old vs rebuilt (arb / ver)
profiles for crtB and crtI.
Panels: verified cluster sequences (positives), Swiss-Prot reference panel
(crtB/crtM/crtI/crtN separation), negative proteomes (E. coli / PAO1 best hit).
"""
import os, statistics, json

W = os.path.expanduser('~/workspace/crtx-bacteria/screen36/work')

def tbl_scores(path):
    """target -> (evalue, bits) best per target from hmmsearch tblout."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        tgt, ev, bits = f[0], float(f[4]), float(f[5])
        if tgt not in out or bits > out[tgt][1]:
            out[tgt] = (ev, bits)
    return out

def summ(vals):
    if not vals:
        return 'n=0'
    return (f"n={len(vals)} min={min(vals):.1f} med={statistics.median(vals):.1f} "
            f"max={max(vals):.1f}")

report = {}
for gene, wrong in [('crtB', 'crtM'), ('crtI', 'crtN')]:
    for ver in ['old', 'arb', 'ver']:
        cl = tbl_scores(f'{W}/panel_cluster_{gene}_{ver}.tbl')
        sw = tbl_scores(f'{W}/panel_swiss_{gene}_{ver}.tbl')
        pos = [b for t, (e, b) in cl.items() if f'|{gene}|' in t]
        sw_right = [b for t, (e, b) in sw.items() if t.startswith(f'SP_{gene}__')]
        sw_wrong = [b for t, (e, b) in sw.items() if t.startswith(f'SP_{wrong}__')]
        sw_other = [b for t, (e, b) in sw.items()
                    if not t.startswith(f'SP_{gene}__') and not t.startswith(f'SP_{wrong}__')]
        neg_e = tbl_scores(f'{W}/neg_ecoli_{gene}_{ver}.tbl')
        neg_p = tbl_scores(f'{W}/neg_pao1_{gene}_{ver}.tbl')
        negmax = max([b for e, b in neg_e.values()] + [b for e, b in neg_p.values()], default=0)
        key = f'{gene}/{ver}'
        report[key] = {
            'cluster_pos': [min(pos), statistics.median(pos), max(pos), len(pos)] if pos else None,
            'swiss_right_min': min(sw_right) if sw_right else None,
            'swiss_wrong_max': max(sw_wrong) if sw_wrong else None,
            'swiss_wrong_all': sorted([round(b, 1) for b in sw_wrong], reverse=True),
            'swiss_other_max': max(sw_other) if sw_other else None,
            'neg_proteome_max': negmax,
        }
        print(f"== {key}")
        print(f"   verified cluster positives: {summ(pos)}")
        print(f"   Swiss {gene} refs: {summ(sw_right)}")
        print(f"   Swiss {wrong} refs (non-target): {summ(sw_wrong)}")
        print(f"   Swiss other families max: {max(sw_other) if sw_other else None}")
        print(f"   negative proteomes best hit: {negmax:.1f}")

json.dump(report, open(f'{W}/panel_summary.json', 'w'), indent=1)
print('wrote panel_summary.json')
