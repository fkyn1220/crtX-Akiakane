#!/usr/bin/env python3
"""Parse hmmsearch tblout + blastp panel results into a per-genome best-hit matrix."""
import csv, json, os, glob

def best_hmm(path):
    best = None
    if not os.path.exists(path):
        return None
    for line in open(path):
        if line.startswith("#"):
            continue
        p = line.split(None, 18)
        if len(p) < 19:
            continue
        rec = {"target": p[0], "evalue": float(p[4]), "bits": float(p[5]),
               "desc": p[18].strip()}
        if best is None or rec["bits"] > best["bits"]:
            best = rec
    return best

def count_hmm(path, min_bits):
    n = 0
    if not os.path.exists(path):
        return 0
    for line in open(path):
        if line.startswith("#"):
            continue
        p = line.split(None, 18)
        if len(p) >= 6 and float(p[5]) >= min_bits:
            n += 1
    return n

def best_blast(path):
    best = None
    if not os.path.exists(path):
        return None
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 7:
            continue
        rec = {"query": p[0], "target": p[1], "pident": float(p[2]),
               "aln_len": int(p[3]), "qlen": int(p[4]),
               "evalue": float(p[5]), "bits": float(p[6])}
        rec["qcov"] = rec["aln_len"] / rec["qlen"]
        if best is None or rec["bits"] > best["bits"]:
            best = rec
    return best

rows = []
for r in csv.DictReader(open("targets.tsv"), delimiter="\t"):
    label = r["label"]
    row = {"label": label, "type": r["type"], "species": r["species"]}
    for g in ["crtE", "crtB", "crtI", "crtY", "crtZ"]:
        b = best_hmm(f"hmm/{label}_{g}.tbl")
        row[g] = b
    row["P450_best"] = best_hmm(f"hmm/{label}_P450.tbl")
    row["P450_count_ge50"] = count_hmm(f"hmm/{label}_P450.tbl", 50.0)
    for panel in ["crtw", "fni", "idi_type1"]:
        row[panel] = best_blast(f"blastout/{label}_{panel}.tsv")
    rows.append(row)

json.dump(rows, open("protein_search_results.json", "w"), indent=1, ensure_ascii=False)

hdr = ["label", "type", "crtE_bits", "crtB_bits", "crtI_bits", "crtY_bits", "crtZ_bits",
       "crtZ_target_desc", "crtw_bits", "crtw_pid", "fni_bits", "idi1_bits", "P450_n"]
with open("protein_matrix.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(hdr)
    for row in rows:
        def bits(g):
            return f"{row[g]['bits']:.1f}" if row[g] else "-"
        w.writerow([row["label"], row["type"], bits("crtE"), bits("crtB"), bits("crtI"),
                    bits("crtY"), bits("crtZ"),
                    row["crtZ"]["desc"] if row["crtZ"] else "-",
                    f"{row['crtw']['bits']:.1f}" if row["crtw"] else "-",
                    f"{row['crtw']['pident']:.1f}" if row["crtw"] else "-",
                    f"{row['fni']['bits']:.1f}" if row["fni"] else "-",
                    f"{row['idi_type1']['bits']:.1f}" if row["idi_type1"] else "-",
                    row["P450_count_ge50"]])
for row in rows:
    def bits(g):
        return "%.0f" % row[g]['bits'] if row[g] else "-"
    def bbits(k):
        return "%.0f" % row[k]['bits'] if row[k] else "-"
    print("%-30s %s E:%5s B:%5s I:%5s Y:%5s Z:%5s W:%5s fni:%5s idi1:%5s" % (
        row['label'][:28], row['type'], bits('crtE'), bits('crtB'), bits('crtI'),
        bits('crtY'), bits('crtZ'), bbits('crtw'), bbits('fni'), bbits('idi_type1')))
