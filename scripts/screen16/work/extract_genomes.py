#!/usr/bin/env python3
"""Extract genome DNA + proteome + assembly stats from GBFF for screen16 (24 targets).

Also verifies assembly consistency: the F2-mapped crtX protein accession must be
present in the extracted proteome of the resolved assembly.
"""
import json, sys, glob, os
from Bio import SeqIO

targets = {}
for line in open("targets.tsv"):
    if line.startswith("label"):
        continue
    p = line.rstrip("\n").split("\t")
    targets[p[0]] = {"type": p[1], "species": p[2], "crtx_acc": p[3],
                     "mapped_protein": p[4], "nuc_acc": p[5]}
asm = {}
for r in json.load(open("assemblies.json")):
    res = r.get("resolution") or {}
    asm[r["label"]] = res.get("accession")

def n50(lengths):
    s = sorted(lengths, reverse=True)
    total = sum(s); acc = 0
    for L in s:
        acc += L
        if acc >= total / 2:
            return L
    return 0

os.makedirs("genomes", exist_ok=True)
summary = []
for label, t in targets.items():
    gcf = asm[label]
    path = f"gbff/ncbi_dataset/data/{gcf}/genomic.gbff"
    records = list(SeqIO.parse(path, "genbank"))
    dna_out = open(f"genomes/{label}.fna", "w")
    prot_out = open(f"genomes/{label}.faa", "w")
    stats = {"label": label, "gcf": gcf, "species": t["species"], "type": t["type"],
             "contigs": len(records),
             "total_bp": sum(len(r.seq) for r in records),
             "n50": n50([len(r.seq) for r in records]),
             "n_proteins": 0, "crtx_found": False, "crtx_locus": None}
    for rec in records:
        SeqIO.write(rec, dna_out, "fasta")
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            q = feat.qualifiers
            prot = q.get("translation", [None])[0]
            if not prot:
                continue
            pid = q.get("protein_id", [""])[0]
            locus = q.get("locus_tag", [""])[0]
            gene = q.get("gene", [""])[0]
            product = q.get("product", [""])[0]
            start = int(feat.location.start) + 1
            end = int(feat.location.end)
            strand = feat.location.strand
            prot_out.write(f">{pid}|{locus}|{rec.id}:{start}-{end}({strand}) "
                           f"gene={gene} product={product}\n{prot}\n")
            stats["n_proteins"] += 1
            if pid == t["mapped_protein"]:
                stats["crtx_found"] = True
                stats["crtx_locus"] = {
                    "contig": rec.id, "contig_len": len(rec.seq),
                    "start": start, "end": end, "strand": strand,
                    "dist_to_nearest_end": min(start - 1, len(rec.seq) - end),
                    "locus_tag": locus}
    dna_out.close(); prot_out.close()
    json.dump(stats, open(f"genomes/{label}_stats.json", "w"), indent=1)
    summary.append(stats)
    print(label, gcf, "contigs:", stats["contigs"], "total:", stats["total_bp"],
          "N50:", stats["n50"], "proteins:", stats["n_proteins"],
          "crtX_in_proteome:", stats["crtx_found"], flush=True)
json.dump(summary, open("genomes/summary.json", "w"), indent=1)
print("ALL DONE")
