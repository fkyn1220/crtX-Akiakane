#!/usr/bin/env python3
"""Final classification per gene x species, merging protein HMM/panel results,
tblastn DNA-level follow-up, locus support, crtX assembly verification, CCO screen.

Gene status: P = protein >= cutoff; PD = protein divergent but locus-supported;
D = DNA-level (tblastn) confirmed; A = absent (protein- and DNA-negative);
U = undetermined (borderline evidence, needs author-level judgement).
"""
import json, os, re
from collections import Counter, defaultdict

GENES = ["crtE", "crtB", "crtI", "crtY", "crtZ"]
pm = {r["accession"]: r for r in json.load(open("protein_matrix.json"))}
targets = json.load(open("targets.json"))

# ---- locus coordinates of every protein hit, parsed from proteome headers
def parse_locus(target_header):
    # header: pid|locus|contig:start-end(strand) ...
    m = re.search(r"\|([^|]+):(\d+)-(\d+)\((-?\d+)\)", target_header or "")
    if not m:
        return None
    return {"contig": m.group(1), "start": int(m.group(2)), "end": int(m.group(3))}

# ---- tblastn parsing: merged query coverage per (label, gene)
def tblastn_best(path):
    """Return best (query) merged coverage record across subjects."""
    if not os.path.exists(path):
        return None
    hsps = defaultdict(list)
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        q, s = p[0], p[1]
        hsps[(q, s)].append({"pident": float(p[2]), "length": int(p[3]),
                             "qlen": int(p[4]), "sstart": int(p[5]), "send": int(p[6]),
                             "evalue": float(p[7]), "bits": float(p[8])})
    best = None
    for (q, s), hs in hsps.items():
        qlen = hs[0]["qlen"]
        # approximate query coverage: total aligned length / qlen (HSPs may overlap;
        # cap at 1.0) using the single best HSP plus non-identical extra HSPs is
        # complex; use sum of lengths of HSPs with bits>=50 capped by qlen.
        cov = min(1.0, sum(h["length"] for h in hs if h["bits"] >= 50) / qlen)
        b = max(hs, key=lambda h: h["bits"])
        rec = {"query": q, "subject": s, "cov": cov, "pident": b["pident"],
               "bits": b["bits"], "evalue": b["evalue"], "qlen": qlen,
               "n_hsp": len(hs)}
        if best is None or rec["bits"] > best["bits"]:
            best = rec
    return best

cco = {}
if os.path.exists("cco/cco_results.json"):
    cco = {r["accession"]: r for r in json.load(open("cco/cco_results.json"))}

rows = []
for r in targets:
    acc = r["accession"]
    p = pm.get(acc, {})
    label = re.sub(r"[^A-Za-z0-9_.-]", "_", acc)
    row = {"accession": acc, "species": r["species"], "set": r["set"],
           "taxon_group": r["taxon_group"], "family": r["family"], "genus": r["genus"],
           "gcf": r["gcf"], "gcf_source": r.get("gcf_source", ""),
           "contigs": p.get("contigs"), "n50": p.get("n50"),
           "total_bp": p.get("total_bp"), "n_proteins": p.get("n_proteins"),
           "crtx_verify": p.get("crtx_verify", "not_run"),
           "crtX_bits": p.get("crtX_bits")}
    # confirmed loci for proximity checks (crtX + P-status genes)
    loci = []
    # crtX locus from verification best target or HMM target: use HMM tbl target via protein matrix? stored target only for genes; use verify detail
    vd = p.get("crtx_verify_detail") or {}
    if vd.get("target"):
        L = parse_locus(vd["target"])
        if L:
            loci.append(L)
    gene_loci = {}
    for g in GENES:
        t = p.get(f"{g}_target", "")
        L = parse_locus(t)
        gene_loci[g] = L
        if p.get(f"{g}_status") == "P" and L:
            loci.append(L)
    for g in GENES + ["crtW"]:
        st = p.get(f"{g}_status")
        row[f"{g}_bits"] = p.get(f"{g}_bits")
        final = None
        tb = None
        if st == "P":
            final = "P"
        else:
            tb = tblastn_best(f"tblastn/{label}_{g}.tsv")
            if st == "cand":
                # locus support?
                L = gene_loci.get(g)
                near = False
                if L:
                    for o in loci:
                        if o["contig"] == L["contig"] and \
                           abs((L["start"] + L["end"]) / 2 - (o["start"] + o["end"]) / 2) <= 20000:
                            near = True
                if near:
                    final = "PD"
                elif tb and tb["cov"] >= 0.7 and tb["pident"] >= 28:
                    final = "PD"  # DNA strongly supports the divergent homolog
                else:
                    final = "U"
            else:  # neg at protein level
                if tb and tb["cov"] >= 0.7 and tb["pident"] >= 28:
                    final = "D"
                elif tb and tb["cov"] >= 0.4 and tb["pident"] >= 22:
                    final = "U"
                else:
                    final = "A"
        row[f"{g}_status"] = final
        row[f"{g}_tblastn"] = tb
    # crtX verification DNA fallback
    if row["crtx_verify"] in ("weak", "fail"):
        tb = tblastn_best(f"tblastn/{label}_crtXverify.tsv")
        if tb and tb["pident"] >= 99 and tb["cov"] >= 0.95:
            row["crtx_verify"] = "dna_exact"
        row["crtx_verify_tblastn"] = tb
    c = cco.get(acc)
    row["cco_class"] = c["cco_class"] if c else "not_run"
    row["cco_bits"] = c["cco_bits"] if c else None
    row["cco_desc"] = c["cco_desc"] if c else ""
    # Manual adjudication (documented in 結果.md):
    # Pantoea sp. R102 crtZ: tblastn hits from all seeds converge on a single
    # ~170 bp window ending 1 bp before the end of contig NZ_SDFT01000026.1
    # (17,199 bp), best 100% identity / 56 aa / E=6.7e-33 -> crtZ truncated at
    # contig edge in a 313-contig assembly. Call: fragment-confirmed (Dfrag).
    if acc == "UPI0010A7A19E":
        row["crtZ_status"] = "Dfrag"
    row["note"] = ""
    if acc == "UPI0010A7A19E":
        row["note"] = "crtZはコンティグ端の断片（100%一致56aa）でのみ確認。アセンブリ313 contigs/N50 23.7kbと高度に断片化"
    if acc == "AAA21261.1":
        row["note"] = "種代表ゲノム（別株FDAARGOS 1447）で判定。crtX自体はHMM 732 bitsで確認"
    if acc == "CAZ90574.1":
        row["note"] = "基準株LMG 23732Tのアセンブリ。crtXはDNAレベルで99.8%一致・全長確認"
    # species classification
    if not r["gcf"]:
        row["class"] = "判定不能（アセンブリなし）"
    elif any(row[f"{g}_status"] == "U" for g in GENES):
        row["class"] = "判定不能（境界例）"
    elif all(row[f"{g}_status"] in ("P", "PD", "D", "Dfrag") for g in GENES):
        row["class"] = "経路完備（断片確認を含む）" if any(
            row[f"{g}_status"] == "Dfrag" for g in GENES) else "経路完備"
    elif row["crtZ_status"] == "A" and all(row[f"{g}_status"] in ("P", "PD", "D")
                                           for g in ["crtE", "crtB", "crtI", "crtY"]):
        row["class"] = "crtZのみ欠落"
    elif any(row[f"{g}_status"] == "A" for g in ["crtE", "crtB", "crtI", "crtY"]):
        row["class"] = "上流遺伝子欠落"
    else:
        row["class"] = "その他"
    rows.append(row)

json.dump(rows, open("final_matrix.json", "w"), indent=1, ensure_ascii=False)

hdr = ["accession", "species", "set", "taxon_group", "family", "genus", "gcf", "gcf_source",
       "contigs", "n50", "n_proteins", "crtx_verify", "crtX_bits",
       "crtE_status", "crtE_bits", "crtB_status", "crtB_bits", "crtI_status", "crtI_bits",
       "crtY_status", "crtY_bits", "crtZ_status", "crtZ_bits", "crtW_status", "crtW_bits",
       "cco_class", "cco_bits", "class", "note"]
with open("gene_matrix.tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for row in rows:
        fh.write("\t".join("" if row.get(k) is None else str(row.get(k)) for k in hdr) + "\n")

for s in ["main", "beta"]:
    sub = [r for r in rows if r["set"] == s]
    print(f"== {s} (n={len(sub)}) ==")
    print(" class:", Counter(r["class"] for r in sub))
    for g in GENES + ["crtW"]:
        print(f" {g}:", Counter(r[f"{g}_status"] for r in sub))
    print(" crtx_verify:", Counter(r["crtx_verify"] for r in sub))
    print(" cco:", Counter(r["cco_class"] for r in sub))
print("FINALIZE DONE")
