#!/usr/bin/env python3
"""Check genomic neighborhood of candidate CrtX proteins via NCBI eutils.
For each protein accession: elink protein->nuccore, fetch feature table,
locate the CDS, and list gene names of neighboring CDSs within +/-6 genes."""
import json, sys, time, urllib.request, urllib.parse

EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'

def get(url, timeout=120):
    req = urllib.request.Request(url, headers={'User-Agent': 'crtx-screen/1.0'})
    return urllib.request.urlopen(req, timeout=timeout).read().decode('utf-8', 'ignore')

def elink_nuccore(acc):
    url = EUTILS + 'elink.fcgi?' + urllib.parse.urlencode(
        {'dbfrom': 'protein', 'db': 'nuccore', 'id': acc, 'retmode': 'json'})
    d = json.loads(get(url))
    try:
        return d['linksets'][0]['linksetdbs'][0]['links']
    except Exception:
        return []

def feature_table(nuc_id):
    url = EUTILS + 'efetch.fcgi?' + urllib.parse.urlencode(
        {'db': 'nuccore', 'id': nuc_id, 'rettype': 'ft', 'retmode': 'text'})
    return get(url)

def parse_ft(ft_text, protein_acc):
    """Return (target_cds_index, [gene names in order], target_location) from feature table text."""
    lines = ft_text.splitlines()
    cds = []  # list of dicts: loc, gene, product, protein_id
    cur = None
    for ln in lines:
        if ln.startswith('>Feature'):
            continue
        parts = ln.split('\t')
        if len(parts) >= 3 and parts[2] == 'CDS':
            cur = {'loc': (parts[0], parts[1]), 'gene': None, 'product': None, 'protein_id': None}
            cds.append(cur)
        elif cur is not None and len(parts) >= 5:
            key, val = parts[3], parts[4]
            if key == 'gene': cur['gene'] = val
            elif key == 'product': cur['product'] = val
            elif key == 'protein_id': cur['protein_id'] = val
    base_acc = protein_acc.split('.')[0]
    for i, c in enumerate(cds):
        pid = c['protein_id'] or ''
        if protein_acc in pid or base_acc in pid:
            lo = max(0, i - 6); hi = min(len(cds), i + 7)
            neigh = []
            for j in range(lo, hi):
                if j == i: continue
                g = cds[j]['gene'] or (cds[j]['product'] or '')[:40]
                neigh.append(g)
            return {'index': i, 'total_cds': len(cds), 'neighbors': neigh,
                    'neighbor_products': [(cds[j]['gene'], cds[j]['product']) for j in range(lo, hi) if j != i],
                    'loc': c['loc'], 'gene': c['gene']}
    return None

def main(accs_file, out_file):
    accs = [l.strip() for l in open(accs_file) if l.strip()]
    import os
    results = {}
    if os.path.exists(out_file):
        results = json.load(open(out_file))
    accs = [a for a in accs if a not in results or str(results[a].get('status', '')).startswith('error')]
    for acc in accs:
        try:
            nucs = elink_nuccore(acc)
            if not nucs:
                results[acc] = {'status': 'no_nuccore_link'}
                continue
            found = None
            for nuc in nucs[:3]:
                ft = feature_table(nuc)
                res = parse_ft(ft, acc)
                if res:
                    res['nuccore'] = nuc
                    found = res
                    break
                time.sleep(0.35)
            results[acc] = found if found else {'status': 'cds_not_found', 'nuccore_tried': nucs[:3]}
        except Exception as e:
            results[acc] = {'status': f'error: {e}'}
        print(acc, results[acc].get('status', 'ok'), flush=True)
        json.dump(results, open(out_file, 'w'), ensure_ascii=False, indent=1)
        time.sleep(0.35)
    json.dump(results, open(out_file, 'w'), ensure_ascii=False, indent=1)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
