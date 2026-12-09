#!/usr/bin/env python3
"""Evaluate candidate CrtX sequences with screen1's exact pipeline:
HMM bits (crtx.hmm), BLASTP identity vs Akiakane (BBA66854.1) and Pantoea (P21686) queries, motifs.
Usage: evaluate.py input.faa output.json
FASTA headers: >ACCESSION ... (first token = accession)."""
import json, re, subprocess, sys, os

HMMER = "/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin"
BLAST = "/home/hatch/workspace/dragonfly-hgt/screen1/ncbi-blast-2.17.0+/bin"
S1 = "/home/hatch/workspace/crtx-bacteria/screen1/work"
WORK = os.path.dirname(os.path.abspath(__file__))

faa, out_json = sys.argv[1], sys.argv[2]
tag = os.path.basename(faa).replace(".faa", "")

seqs = {}
name = None
for line in open(faa):
    if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = []
    elif name:
        seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}

# --- HMM ---
tbl = os.path.join(WORK, f"{tag}_hmm.tbl")
subprocess.run([f"{HMMER}/hmmsearch", "-E", "10", "--tblout", tbl,
                f"{S1}/crtx.hmm", faa],
               capture_output=True, text=True)
hmm = {}
for line in open(tbl):
    if line.startswith("#"):
        continue
    p = line.split()
    if len(p) >= 6:
        hmm[p[0]] = (float(p[4]), float(p[5]))  # full E-value, full bits

# --- BLASTP ---
db = os.path.join(WORK, f"{tag}_db")
subprocess.run([f"{BLAST}/makeblastdb", "-in", faa, "-dbtype", "prot", "-out", db],
               capture_output=True, text=True)
blast = {}
for qname, qfile in [("aki", f"{S1}/query_akiakane_crtX.faa"), ("pan", f"{S1}/ref_P21686.faa")]:
    r = subprocess.run([f"{BLAST}/blastp", "-query", qfile, "-db", db,
                        "-outfmt", "6 sseqid pident evalue length qlen",
                        "-evalue", "10", "-max_target_seqs", "100000"],
                       capture_output=True, text=True)
    for line in r.stdout.strip().split("\n"):
        if not line:
            continue
        sid, pid, ev, aln, qlen = line.split("\t")
        cur = blast.setdefault(sid, {})
        if qname not in cur or float(ev) < cur[qname][1]:
            cur[qname] = (float(pid), float(ev))

MOTIFS = [r"P[GH]LPLP", r"FAS.GTLQG", r"HGG.NT", r"DQPG"]
out = []
for acc, seq in seqs.items():
    b = blast.get(acc, {})
    out.append({
        "accession": acc,
        "length": len(seq),
        "seq": seq,
        "hmm_evalue": hmm.get(acc, (None, None))[0],
        "hmm_bits": hmm.get(acc, (None, None))[1],
        "id_aki": b.get("aki", (None, None))[0],
        "ev_aki": b.get("aki", (None, None))[1],
        "id_pan": b.get("pan", (None, None))[0],
        "ev_pan": b.get("pan", (None, None))[1],
        "motifs": sum(1 for m in MOTIFS if re.search(m, seq)),
    })
json.dump(out, open(out_json, "w"), ensure_ascii=False, indent=1)
print(f"{tag}: {len(out)} sequences evaluated")
