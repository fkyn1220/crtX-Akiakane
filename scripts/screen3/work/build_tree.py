#!/usr/bin/env python3
"""Build expanded tree: screen1 tree seqs (224) + new full-length candidates with HMM>=500
(from UniParc + proteome hits). MAFFT --auto, IQ-TREE LG+G4, UFBoot/SH-aLRT 1000.
Then compute membership in the validated clade (smallest clade containing
BBA66854.1, XIH30779.1, STQ61412.1, AAA21261.1) -> tree_clade.json keyed by accession
and by PROT|GENOME for proteome hits."""
import json, os, re, subprocess

WORK = os.path.dirname(os.path.abspath(__file__))
S1 = "/home/hatch/workspace/crtx-bacteria/screen1/work"
MAFFT = "/home/hatch/tools/mafft_x/usr/bin/mafft"
IQTREE = "/home/hatch/tools/iqtree-2.3.6-Linux-intel/bin/iqtree2"

seqs = {}   # label -> seq
for line in open(f"{S1}/tree_seqs.faa"):
    if line.startswith(">"):
        cur = line[1:].strip()
        seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
print("screen1 tree seqs:", len(seqs))

new = {}  # label -> (key_for_clade_json, seq)
for e in json.load(open(os.path.join(WORK, "uniparc_eval.json"))):
    if (e["hmm_bits"] or 0) >= 500 and 380 <= e["length"] <= 480:
        new[e["accession"]] = (e["accession"], e["seq"])
for e in json.load(open(os.path.join(WORK, "proteome_hits_eval.json"))):
    if (e["hmm_bits"] or 0) >= 500 and 380 <= e["length"] <= 480:
        label = e["accession"].replace("|", "__")
        new[label] = (e["accession"], e["seq"])
print("new candidates for tree:", len(new))

allseqs = dict(seqs)
for label, (key, s) in new.items():
    if label not in allseqs:
        allseqs[label] = s
faa = os.path.join(WORK, "tree3_seqs.faa")
with open(faa, "w") as f:
    for k, s in allseqs.items():
        f.write(f">{k}\n{s}\n")
print("total tree seqs:", len(allseqs))

aln = os.path.join(WORK, "tree3_aln.faa")
if not os.path.exists(aln):
    with open(aln, "w") as out:
        env = dict(os.environ)
        env["MAFFT_BINARIES"] = "/home/hatch/tools/mafft_x/usr/libexec/mafft"
        subprocess.run([MAFFT, "--auto", "--thread", "2", faa], stdout=out, check=True, env=env)
    print("mafft done")

prefix = os.path.join(WORK, "tree3")
if not os.path.exists(prefix + ".treefile"):
    subprocess.run([IQTREE, "-s", aln, "-m", "LG+G4", "-bb", "1000", "-alrt", "1000",
                    "-nt", "2", "--prefix", prefix, "-redo"], check=True)
    print("iqtree done")

# --- clade membership (same method as screen1 classify.py) ---
tree = open(prefix + ".treefile").read().strip()
tokens = re.findall(r"\(|\)|,|:|[^(),:;]+|;", tree)
def parse(toks):
    stack = [[]]
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "(":
            newl = []
            stack[-1].append(newl); stack.append(newl); i += 1
        elif t == ")":
            stack.pop(); i += 1
            while i < len(toks) and toks[i] not in (",", ")", ";", "("):
                i += 1
        elif t == ",":
            i += 1
        elif t == ":":
            i += 2
        elif t == ";":
            i += 1
        else:
            stack[-1].append(t); i += 1
            if i < len(toks) and toks[i] == ":":
                i += 2
    return stack[0]
root = parse(tokens)
clades = []
def rec(n):
    if isinstance(n, list):
        s = set()
        for x in n:
            s |= rec(x)
        clades.append(s)
        return s
    return {n}
rec(root)
def acc_of_label(lab):
    return lab.split("__")[0]
target = {"BBA66854.1", "XIH30779.1", "STQ61412.1", "AAA21261.1"}
best = None
for s in clades:
    accs = {acc_of_label(l) for l in s}
    if target <= accs and (best is None or len(accs) < len(best)):
        best = accs
print("validated clade size (accessions):", len(best) if best else None)

clade_json = {}
labels_in_clade = set()
for s in clades:
    if best is not None and {acc_of_label(l) for l in s} == best:
        labels_in_clade = s
        break
for label, (key, s) in new.items():
    clade_json[key] = label in labels_in_clade
    prot, genome = key.split("|") if "|" in key else (key, None)
    if genome:
        clade_json[key] = label in labels_in_clade
json.dump(clade_json, open(os.path.join(WORK, "tree_clade.json"), "w"), indent=1)
print("clade membership for new seqs:", sum(1 for v in clade_json.values() if v), "in /",
      sum(1 for v in clade_json.values() if not v), "out")
