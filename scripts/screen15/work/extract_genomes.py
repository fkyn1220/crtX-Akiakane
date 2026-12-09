#!/usr/bin/env python3
"""Extract genome DNA + proteome + assembly stats from GBFF for screen15."""
import json, sys
from Bio import SeqIO

TARGETS = {
    "GCF_030770395.1": "Telluria_beijingensis",
    "GCF_034659755.1": "Massilia_phyllosphaerae",
    "GCF_000382345.1": "Massilia_niastensis_ctrl",
}
CRTX = {  # crtX protein accessions from beta16_full.tsv
    "GCF_030770395.1": "WP_306395950.1",
    "GCF_034659755.1": "WP_323143204.1",
    "GCF_000382345.1": "WP_020652233.1",
}

def n50(lengths):
    s = sorted(lengths, reverse=True)
    total = sum(s); acc = 0
    for L in s:
        acc += L
        if acc >= total / 2:
            return L
    return 0

for gcf, label in TARGETS.items():
    path = f"gbff/ncbi_dataset/data/{gcf}/genomic.gbff"
    records = list(SeqIO.parse(path, "genbank"))
    dna_out = open(f"{label}.fna", "w")
    prot_out = open(f"{label}.faa", "w")
    stats = {"gcf": gcf, "label": label, "contigs": len(records),
             "total_bp": sum(len(r.seq) for r in records),
             "n50": n50([len(r.seq) for r in records]),
             "lengths": sorted([len(r.seq) for r in records], reverse=True),
             "n_proteins": 0, "crtx_locus": None}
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
            if pid == CRTX[gcf]:
                stats["crtx_locus"] = {
                    "contig": rec.id, "contig_len": len(rec.seq),
                    "start": start, "end": end, "strand": strand,
                    "dist_to_nearest_end": min(start - 1, len(rec.seq) - end),
                    "locus_tag": locus}
    dna_out.close(); prot_out.close()
    json.dump(stats, open(f"{label}_stats.json", "w"), indent=1)
    print(label, "contigs:", stats["contigs"], "total:", stats["total_bp"],
          "N50:", stats["n50"], "proteins:", stats["n_proteins"],
          "crtX:", stats["crtx_locus"])
