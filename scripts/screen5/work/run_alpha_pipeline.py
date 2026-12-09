#!/usr/bin/env python3
"""screen5 alpha pipeline: combine proteomes_28211 -> hmmsearch (crtx.hmm, E<=10)
-> extract hits >=100 bits -> evaluate.py -> classify (screen1 rules, in_clade=None)
-> species-level dedup. Mirrors screen3's proteome route exactly."""
import json, os, subprocess, sys
WORK = os.path.dirname(os.path.abspath(__file__))
HMMER = "/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin"
S1 = "/home/hatch/workspace/crtx-bacteria/screen1/work"
PDIR = os.path.join(WORK, "proteomes_28211")
COMBINED = os.path.join(WORK, "combined_alpha.faa")

if not os.path.exists(COMBINED):
    n = 0
    with open(COMBINED, "w") as out:
        for fn in sorted(os.listdir(PDIR)):
            if not fn.endswith(".faa"): continue
            genome = fn[:-4]
            for line in open(os.path.join(PDIR, fn), errors="replace"):
                if line.startswith(">"):
                    out.write(f">{genome}|{line[1:].split()[0]}\n"); n += 1
                else:
                    out.write(line)
    print(f"combined alpha proteome: {n} proteins", flush=True)

tbl = os.path.join(WORK, "alpha_hmm.tbl")
if not os.path.exists(tbl):
    subprocess.run([f"{HMMER}/hmmsearch", "-E", "10", "--cpu", "3", "--tblout", tbl,
                    f"{S1}/crtx.hmm", COMBINED], check=True)
    print("hmmsearch done", flush=True)

hits = []
for line in open(tbl):
    if line.startswith("#"): continue
    p = line.split()
    if len(p) >= 6 and float(p[5]) >= 100:
        hits.append(p[0])
print(f"hits >=100 bits: {len(hits)}", flush=True)

hitset = set(hits)
hits_faa = os.path.join(WORK, "alpha_hits.faa")
if not os.path.exists(hits_faa):
    keep = False
    with open(hits_faa, "w") as out:
        for line in open(COMBINED):
            if line.startswith(">"):
                keep = line[1:].split()[0] in hitset
            if keep: out.write(line)
    print("hits fasta written", flush=True)

ev_json = os.path.join(WORK, "alpha_hits_eval.json")
if not os.path.exists(ev_json):
    subprocess.run([sys.executable, os.path.join(WORK, "evaluate.py"), hits_faa, ev_json], check=True)
print("evaluation done", flush=True)
