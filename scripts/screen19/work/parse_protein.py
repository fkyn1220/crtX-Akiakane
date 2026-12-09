#!/usr/bin/env python3
"""Parse protein-level results into a draft matrix + review list.

Cutoffs (screen16 calibration): crtE 403, crtB 500, crtI 953, crtY 410, crtZ 150 bits.
Status per gene: 'P' = >=cutoff; 'cand' = significant hit below cutoff (E<=1e-20);
'neg' = no significant protein hit. cand/neg go to tblastn + panel review.
"""
import csv, json, os, re

CUTOFF = {"crtE": 403.0, "crtB": 500.0, "crtI": 953.0, "crtY": 410.0, "crtZ": 150.0}
GENES = ["crtE", "crtB", "crtI", "crtY", "crtZ"]

targets = json.load(open("targets.json"))

def label_of(r):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", r["accession"])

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

def best_blast(path):
    best = None
    if not os.path.exists(path):
        return None
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 7:
            continue
        rec = {"query": p[0], "target": p[1], "pident": float(p[2]), "aln_len": int(p[3]),
               "qlen": int(p[4]), "evalue": float(p[5]), "bits": float(p[6])}
        rec["qcov"] = rec["aln_len"] / rec["qlen"]
        if best is None or rec["bits"] > best["bits"]:
            best = rec
    return best

rows, review = [], []
for r in targets:
    label = label_of(r)
    stats = {}
    sp = f"genomes/{label}_stats.json"
    if os.path.exists(sp):
        stats = json.load(open(sp))
    row = {"accession": r["accession"], "species": r["species"], "set": r["set"],
           "taxon_group": r["taxon_group"], "family": r["family"], "gcf": r["gcf"],
           "label": label,
           "contigs": stats.get("contigs"), "n50": stats.get("n50"),
           "total_bp": stats.get("total_bp"), "n_proteins": stats.get("n_proteins"),
           "extract_status": stats.get("status", "not_extracted")}
    # crtX verification
    v = {}
    vp = f"verify/{label}_crtx.json"
    if os.path.exists(vp):
        v = json.load(open(vp))
    b = v.get("best")
    if b and b["pident"] >= 99.5 and b["qcov"] >= 0.98:
        row["crtx_verify"] = "exact" if b["pident"] == 100.0 and b["qcov"] == 1.0 else "near"
    elif b and b["pident"] >= 90 and b["qcov"] >= 0.8:
        row["crtx_verify"] = "weak"
    else:
        row["crtx_verify"] = "fail"
    row["crtx_verify_detail"] = b
    bx = best_hmm(f"hmm/{label}_crtX.tbl")
    row["crtX_bits"] = bx["bits"] if bx else None
    for g in GENES:
        hit = best_hmm(f"hmm/{label}_{g}.tbl")
        row[f"{g}_bits"] = hit["bits"] if hit else None
        row[f"{g}_target"] = hit["target"] if hit else ""
        row[f"{g}_evalue"] = hit["evalue"] if hit else None
        if hit and hit["bits"] >= CUTOFF[g]:
            row[f"{g}_status"] = "P"
        elif hit and hit["evalue"] <= 1e-20:
            row[f"{g}_status"] = "cand"
            review.append({"label": label, "accession": r["accession"],
                           "species": r["species"], "gene": g, "reason": "below_cutoff",
                           "bits": hit["bits"], "evalue": hit["evalue"],
                           "target": hit["target"]})
        else:
            row[f"{g}_status"] = "neg"
            review.append({"label": label, "accession": r["accession"],
                           "species": r["species"], "gene": g, "reason": "protein_negative",
                           "bits": hit["bits"] if hit else None,
                           "evalue": hit["evalue"] if hit else None, "target": ""})
    w = best_blast(f"blastout/{label}_crtw.tsv")
    row["crtW_bits"] = w["bits"] if w else None
    row["crtW_pident"] = w["pident"] if w else None
    row["crtW_qcov"] = w["qcov"] if w else None
    if w and w["bits"] >= 100 and w["qcov"] >= 0.6:
        row["crtW_status"] = "P"
    elif w and w["bits"] >= 50:
        row["crtW_status"] = "cand"
        review.append({"label": label, "accession": r["accession"], "species": r["species"],
                       "gene": "crtW", "reason": "borderline_panel",
                       "bits": w["bits"], "evalue": w["evalue"], "target": w["target"]})
    else:
        row["crtW_status"] = "neg"
        review.append({"label": label, "accession": r["accession"], "species": r["species"],
                       "gene": "crtW", "reason": "protein_negative",
                       "bits": w["bits"] if w else None,
                       "evalue": w["evalue"] if w else None, "target": ""})
    if row["crtx_verify"] in ("weak", "fail"):
        review.append({"label": label, "accession": r["accession"], "species": r["species"],
                       "gene": "crtX_verify", "reason": row["crtx_verify"],
                       "bits": b["bits"] if b else None,
                       "evalue": b["evalue"] if b else None, "target": ""})
    rows.append(row)

json.dump(rows, open("protein_matrix.json", "w"), indent=1, ensure_ascii=False)
json.dump(review, open("review_list.json", "w"), indent=1, ensure_ascii=False)
from collections import Counter
for g in GENES + ["crtW"]:
    print(g, Counter(r[f"{g}_status"] for r in rows))
print("crtx_verify", Counter(r["crtx_verify"] for r in rows))
print("review items:", len(review))
