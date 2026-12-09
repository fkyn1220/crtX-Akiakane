#!/usr/bin/env python3
"""Extract proteome + genome + stats per target from GBFF (screen16 method, generalized).

Label = crtX accession sanitized. Output: genomes/<label>.faa / .fna / _stats.json
FASTA headers carry protein_id|locus_tag|contig:start-end(strand) so HMM hits map to loci.
"""
import json, os, re, sys
from Bio import SeqIO

targets = json.load(open("targets.json"))
SHARD = int(sys.argv[1]) if len(sys.argv) > 1 else 0
NSHARD = int(sys.argv[2]) if len(sys.argv) > 2 else 1

def label_of(r):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", r["accession"])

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
for idx, r in enumerate(targets):
    if idx % NSHARD != SHARD:
        continue
    label = label_of(r)
    gcf = r["gcf"]
    stats_path = f"genomes/{label}_stats.json"
    if os.path.exists(stats_path):
        summary.append(json.load(open(stats_path)))
        continue
    if not gcf:
        summary.append({"label": label, "accession": r["accession"], "species": r["species"],
                        "set": r["set"], "gcf": "", "status": "no_assembly"})
        continue
    path = f"gbff/{gcf}/genomic.gbff"
    if not os.path.exists(path):
        summary.append({"label": label, "accession": r["accession"], "species": r["species"],
                        "set": r["set"], "gcf": gcf, "status": "gbff_missing"})
        continue
    records = list(SeqIO.parse(path, "genbank"))
    dna_out = open(f"genomes/{label}.fna", "w")
    prot_out = open(f"genomes/{label}.faa", "w")
    stats = {"label": label, "accession": r["accession"], "species": r["species"],
             "set": r["set"], "taxon_group": r["taxon_group"], "gcf": gcf,
             "gcf_source": r.get("gcf_source", ""), "status": "ok",
             "contigs": len(records),
             "total_bp": sum(len(rec.seq) for rec in records),
             "n50": n50([len(rec.seq) for rec in records]),
             "n_proteins": 0, "crtx_protein_in_proteome": False}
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
            try:
                start = int(feat.location.start) + 1
                end = int(feat.location.end)
                strand = feat.location.strand
            except Exception:
                start = end = 0; strand = 0
            prot_out.write(f">{pid}|{locus}|{rec.id}:{start}-{end}({strand}) "
                           f"gene={gene} product={product}\n{prot}\n")
            stats["n_proteins"] += 1
            if pid and (pid == r["accession"] or pid == r.get("mapped_protein")):
                stats["crtx_protein_in_proteome"] = True
    dna_out.close(); prot_out.close()
    json.dump(stats, open(stats_path, "w"), indent=1, ensure_ascii=False)
    summary.append(stats)
    print(label, gcf, "contigs:", stats["contigs"], "N50:", stats["n50"],
          "proteins:", stats["n_proteins"], flush=True)
outname = "genomes/summary.json" if NSHARD == 1 else f"genomes/summary_shard{SHARD}.json"
json.dump(summary, open(outname, "w"), indent=1, ensure_ascii=False)
ok = sum(1 for s in summary if s.get("status") == "ok")
print(f"EXTRACT DONE shard{SHARD}: {ok}/{len(summary)} ok")
