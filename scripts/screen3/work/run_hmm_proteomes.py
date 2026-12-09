#!/usr/bin/env python3
"""Concatenate all downloaded proteomes into one FASTA with genome-tagged headers
(>GENOME|PROTEINACC ...), then run a single hmmsearch with crtx.hmm (E<=10).
Outputs combined_hmm.tbl and proteome_hmm_hits.tsv."""
import os, subprocess

HMMER = "/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin"
S1 = "/home/hatch/workspace/crtx-bacteria/screen1/work"
WORK = os.path.dirname(os.path.abspath(__file__))
PDIR = os.path.join(WORK, "proteomes")
COMBINED = os.path.join(WORK, "combined_proteomes.faa")

if not os.path.exists(COMBINED):
    nprot = 0
    with open(COMBINED, "w") as out:
        for fn in sorted(os.listdir(PDIR)):
            if not fn.endswith(".faa"):
                continue
            genome = fn[:-4]
            for line in open(os.path.join(PDIR, fn), errors="replace"):
                if line.startswith(">"):
                    acc = line[1:].split()[0]
                    out.write(f">{genome}|{acc}\n")
                    nprot += 1
                else:
                    out.write(line)
    print(f"combined proteome: {nprot} proteins", flush=True)

tbl = os.path.join(WORK, "combined_hmm.tbl")
if not os.path.exists(tbl):
    subprocess.run([f"{HMMER}/hmmsearch", "-E", "10", "--cpu", "2", "--tblout", tbl,
                    f"{S1}/crtx.hmm", COMBINED], check=True)
    print("hmmsearch done", flush=True)

rows = []
for line in open(tbl):
    if line.startswith("#"):
        continue
    p = line.split()
    if len(p) >= 6:
        genome, prot = p[0].split("|", 1)
        rows.append((genome, prot, float(p[4]), float(p[5])))
with open(os.path.join(WORK, "proteome_hmm_hits.tsv"), "w") as f:
    f.write("genome\tprotein\tevalue\tbits\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
print(f"total HMM hits (E<=10): {len(rows)}")
for thr in (150, 300, 500):
    print(f"hits bits>={thr}: {sum(1 for r in rows if r[3] >= thr)}")
print(f"genomes with bits>=300 hit: {len(set(r[0] for r in rows if r[3] >= 300))}")
print(f"genomes with bits>=150 hit: {len(set(r[0] for r in rows if r[3] >= 150))}")
