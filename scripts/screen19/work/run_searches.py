#!/usr/bin/env python3
"""Per-target searches (screen16 protocol):
- hmmsearch: crtX (screen1 profile), crtE/B/I/Y/Z (screen4 profiles) on proteome
- blastp: crtW panel on proteome
- crtX reference-sequence verification: blastp of the species' own crtX reference
  sequence against its assembly proteome (assembly-consistency check)
Outputs per-target JSON in verify/ and hmm/*.tbl, blastout/*.tsv.
"""
import json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HMMSEARCH = "/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin/hmmsearch"
BLAST = "/home/hatch/workspace/dragonfly-hgt/screen1/ncbi-blast-2.17.0+/bin"
PROF = "../../screen4/work/profiles"
CRTX_HMM = "../../screen1/work/crtx.hmm"
CRTW_PANEL = "../../screen16/work/crtw_panel.faa"
GENES = ["crtE", "crtB", "crtI", "crtY", "crtZ"]

targets = json.load(open("targets.json"))

# crtX reference sequences: F2 shared file covers 577; beta16 file covers beta.
refseqs = {}
def load_faa(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)

for acc, seq in load_faa("../../shared/crtx_proteins.faa"):
    refseqs[acc] = seq
for acc, seq in load_faa("../../screen5/work_beta/beta16.faa"):
    # beta16.faa headers are protein|GCF
    refseqs[acc.split("|")[0]] = seq

os.makedirs("hmm", exist_ok=True)
os.makedirs("blastout", exist_ok=True)
os.makedirs("blastdb", exist_ok=True)
os.makedirs("verify", exist_ok=True)
os.makedirs("refq", exist_ok=True)

def label_of(r):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", r["accession"])

def run(cmd):
    subprocess.run(cmd, capture_output=True, text=True, timeout=900)

def process(r):
    label = label_of(r)
    faa = f"genomes/{label}.faa"
    if not os.path.exists(faa):
        return label, "no_proteome"
    # HMM searches
    for g in GENES:
        out = f"hmm/{label}_{g}.tbl"
        if not os.path.exists(out):
            run([HMMSEARCH, "--tblout", out, "-E", "10", f"{PROF}/{g}.hmm", faa])
    out = f"hmm/{label}_crtX.tbl"
    if not os.path.exists(out):
        run([HMMSEARCH, "--tblout", out, "-E", "10", CRTX_HMM, faa])
    # blast db (protein)
    db = f"blastdb/{label}"
    if not os.path.exists(db + ".pdb"):
        run([f"{BLAST}/makeblastdb", "-in", faa, "-dbtype", "prot", "-out", db])
    # crtW panel blastp
    out = f"blastout/{label}_crtw.tsv"
    if not os.path.exists(out):
        run([f"{BLAST}/blastp", "-query", CRTW_PANEL, "-db", db, "-max_target_seqs", "5",
             "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore", "-out", out])
    # crtX verification blastp
    ref = refseqs.get(r["accession"]) or refseqs.get(r.get("mapped_protein", ""))
    vout = f"verify/{label}_crtx.json"
    if ref and not os.path.exists(vout):
        qf = f"refq/{label}.faa"
        with open(qf, "w") as fh:
            fh.write(f">{r['accession']}\n{ref}\n")
        bout = f"verify/{label}_crtx.tsv"
        run([f"{BLAST}/blastp", "-query", qf, "-db", db, "-max_target_seqs", "5",
             "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore", "-out", bout])
        best = None
        if os.path.exists(bout):
            for line in open(bout):
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:
                    continue
                rec = {"target": p[1], "pident": float(p[2]), "aln_len": int(p[3]),
                       "qlen": int(p[4]), "evalue": float(p[5]), "bits": float(p[6])}
                rec["qcov"] = rec["aln_len"] / rec["qlen"]
                if best is None or rec["bits"] > best["bits"]:
                    best = rec
        json.dump({"accession": r["accession"], "ref_len": len(ref), "best": best},
                  open(vout, "w"), indent=1)
    return label, "ok"

todo = [r for r in targets if os.path.exists(f"genomes/{label_of(r)}.faa")]
print(f"{len(todo)} targets with proteomes", flush=True)
done = 0
with ThreadPoolExecutor(max_workers=3) as ex:
    for label, status in ex.map(process, todo):
        done += 1
        if done % 50 == 0:
            print(f"{done}/{len(todo)}", flush=True)
print("SEARCHES DONE")
missing_ref = [r["accession"] for r in targets
               if r["accession"] not in refseqs and r.get("mapped_protein") not in refseqs]
print("targets without crtX ref seq:", missing_ref)
