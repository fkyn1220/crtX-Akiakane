#!/usr/bin/env python3
"""Rough CCO/CCD-family screen (supplement): hmmsearch with the locally built
CCO_family profile (14 reviewed seeds, self-scores 469-602 bits) on every
extracted proteome. Classification: candidate >=150 bits & E<=1e-20;
weak = E<=1e-5 below that; none otherwise. Protein-level only.
"""
import json, os, re, subprocess
from concurrent.futures import ThreadPoolExecutor

HMMSEARCH = "/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin/hmmsearch"
targets = json.load(open("targets.json"))
os.makedirs("cco/out", exist_ok=True)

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

def process(r):
    label = label_of(r)
    faa = f"genomes/{label}.faa"
    if not os.path.exists(faa):
        return None
    out = f"cco/out/{label}.tbl"
    if not os.path.exists(out):
        subprocess.run([HMMSEARCH, "--tblout", out, "-E", "10", "cco/cco.hmm", faa],
                       capture_output=True, text=True, timeout=900)
    b = best_hmm(out)
    if b and b["bits"] >= 150 and b["evalue"] <= 1e-20:
        cls = "candidate"
    elif b and b["evalue"] <= 1e-5:
        cls = "weak"
    else:
        cls = "none"
    return {"accession": r["accession"], "species": r["species"], "set": r["set"],
            "cco_class": cls, "cco_bits": b["bits"] if b else None,
            "cco_evalue": b["evalue"] if b else None,
            "cco_target": b["target"] if b else "",
            "cco_desc": b["desc"] if b else ""}

todo = [r for r in targets if os.path.exists(f"genomes/{label_of(r)}.faa")]
print(f"{len(todo)} proteomes for CCO screen", flush=True)
rows = []
with ThreadPoolExecutor(max_workers=3) as ex:
    for rec in ex.map(process, todo):
        if rec:
            rows.append(rec)
json.dump(rows, open("cco/cco_results.json", "w"), indent=1, ensure_ascii=False)
from collections import Counter
print(Counter(r["cco_class"] for r in rows))
print("CCO DONE")
