#!/usr/bin/env python3
"""DNA-level (tblastn) follow-up for protein-negative / borderline gene x target combos
listed in review_list.json, plus crtX assembly-verification fallback.
Seed panels: screen16 calibration sets (large panels subsampled to <=40 queries).
"""
import json, os, subprocess
from concurrent.futures import ThreadPoolExecutor

BLAST = "/home/hatch/workspace/dragonfly-hgt/screen1/ncbi-blast-2.17.0+/bin"
PANELS = {"crtE": "../../screen16/work/calib_crtE.faa",
          "crtB": "../../screen16/work/calib_crtB.faa",
          "crtI": "../../screen16/work/calib_crtI.faa",
          "crtY": "../../screen16/work/calib_crtY.faa",
          "crtZ": "../../screen16/work/crtz_seeds.faa",
          "crtW": "../../screen16/work/crtw_panel.faa"}
MAXQ = 40

def load_faa(path):
    out, name, seq = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                out.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        out.append((name, "".join(seq)))
    return out

os.makedirs("tblastn", exist_ok=True)
os.makedirs("panels", exist_ok=True)
panel_files = {}
for g, path in PANELS.items():
    seqs = load_faa(path)
    if len(seqs) > MAXQ:
        step = len(seqs) / MAXQ
        seqs = [seqs[int(i * step)] for i in range(MAXQ)]
    pf = f"panels/{g}_panel.faa"
    with open(pf, "w") as fh:
        for name, seq in seqs:
            fh.write(f">{name}\n{seq}\n")
    panel_files[g] = pf

review = json.load(open("review_list.json"))
targets = {r["accession"]: r for r in json.load(open("targets.json"))}
by_label = {}
for item in review:
    by_label.setdefault(item["label"], []).append(item)

def run(cmd):
    subprocess.run(cmd, capture_output=True, text=True, timeout=1800)

def process(label):
    items = by_label[label]
    fna = f"genomes/{label}.fna"
    if not os.path.exists(fna):
        return label, "no_genome"
    db = f"tblastn/db_{label}"
    if not os.path.exists(db + ".ndb"):
        run([f"{BLAST}/makeblastdb", "-in", fna, "-dbtype", "nucl", "-out", db])
    genes = sorted(set(i["gene"] for i in items if i["gene"] != "crtX_verify"))
    for g in genes:
        out = f"tblastn/{label}_{g}.tsv"
        if not os.path.exists(out):
            run([f"{BLAST}/tblastn", "-query", panel_files[g], "-db", db,
                 "-max_target_seqs", "20", "-evalue", "1e-5",
                 "-outfmt", "6 qseqid sseqid pident length qlen sstart send evalue bitscore",
                 "-out", out])
    if any(i["gene"] == "crtX_verify" for i in items):
        out = f"tblastn/{label}_crtXverify.tsv"
        qf = f"refq/{label}.faa"
        if os.path.exists(qf) and not os.path.exists(out):
            run([f"{BLAST}/tblastn", "-query", qf, "-db", db,
                 "-max_target_seqs", "20", "-evalue", "1e-5",
                 "-outfmt", "6 qseqid sseqid pident length qlen sstart send evalue bitscore",
                 "-out", out])
    return label, "ok"

print(f"{len(by_label)} labels need tblastn", flush=True)
done = 0
with ThreadPoolExecutor(max_workers=3) as ex:
    for label, status in ex.map(process, sorted(by_label)):
        done += 1
        if done % 20 == 0:
            print(f"{done}/{len(by_label)}", flush=True)
print("TBLASTN DONE")
