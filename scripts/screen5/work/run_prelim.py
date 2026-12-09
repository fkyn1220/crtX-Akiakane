#!/usr/bin/env python3
"""Preliminary survey for one taxon: combine proteomes_<taxid>_sub, hmmsearch crtx.hmm,
summarize best-hit bits per genome; evaluate hits >=150 bits with evaluate.py."""
import json, os, subprocess, sys
WORK = os.path.dirname(os.path.abspath(__file__))
HMMER = "/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin"
S1 = "/home/hatch/workspace/crtx-bacteria/screen1/work"
taxid = sys.argv[1]
pdir = os.path.join(WORK, f"proteomes_{taxid}_sub")
combined = os.path.join(WORK, f"combined_{taxid}.faa")
if not os.path.exists(combined):
    n = 0
    with open(combined, "w") as out:
        for fn in sorted(os.listdir(pdir)):
            if not fn.endswith(".faa"): continue
            genome = fn[:-4]
            for line in open(os.path.join(pdir, fn), errors="replace"):
                if line.startswith(">"):
                    out.write(f">{genome}|{line[1:].split()[0]}\n"); n += 1
                else: out.write(line)
    print(f"{taxid}: combined {n} proteins", flush=True)
tbl = os.path.join(WORK, f"prelim_{taxid}.tbl")
if not os.path.exists(tbl):
    subprocess.run([f"{HMMER}/hmmsearch", "-E", "10", "--cpu", "3", "--tblout", tbl,
                    f"{S1}/crtx.hmm", combined], check=True, capture_output=True)
    print(f"{taxid}: hmmsearch done", flush=True)
best = {}
for line in open(tbl):
    if line.startswith("#"): continue
    p = line.split()
    g = p[0].split("|")[0]; b = float(p[5])
    if g not in best or b > best[g][0]: best[g] = (b, p[0])
refs = {g["accession"]: g for g in json.load(open(os.path.join(WORK, f"ref_{taxid}_sub.json")))}
rows = [{"genome": g, "organism": refs.get(g, {}).get("organism_name"),
         "best_bits": round(b, 1), "protein": prot.split("|", 1)[1]}
        for g, (b, prot) in sorted(best.items(), key=lambda kv: -kv[1][0])]
json.dump(rows, open(os.path.join(WORK, f"prelim_{taxid}_best.json"), "w"), ensure_ascii=False, indent=1)
from collections import Counter
c = Counter(">=500" if r["best_bits"] >= 500 else "300-500" if r["best_bits"] >= 300 else
            "150-300" if r["best_bits"] >= 150 else "100-150" if r["best_bits"] >= 100 else "<100" for r in rows)
print(f"{taxid}: genomes with any hit: {len(rows)}; bands: {dict(c)}")
for r in rows[:10]: print("   ", r["best_bits"], r["organism"], r["protein"])
# evaluate hits >=150
hits150 = [r for r in rows if r["best_bits"] >= 150]
if hits150:
    want = {f"{r['genome']}|{r['protein']}" for r in hits150}
    faa = os.path.join(WORK, f"prelim_{taxid}_hits.faa")
    if not os.path.exists(faa):
        keep = False
        with open(faa, "w") as out:
            for line in open(combined):
                if line.startswith(">"): keep = line[1:].split()[0] in want
                if keep: out.write(line)
    ev = os.path.join(WORK, f"prelim_{taxid}_eval.json")
    if not os.path.exists(ev):
        subprocess.run([sys.executable, os.path.join(WORK, "evaluate.py"), faa, ev], check=True)
    print(f"{taxid}: evaluated {len(hits150)} hits >=150 bits", flush=True)
