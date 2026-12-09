#!/usr/bin/env python3
"""Resolve assembly (GCF/GCA) for each target via nuccore accession -> elink -> assembly esummary."""
import json, time, urllib.request, urllib.parse, csv, sys

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "screen16-resolve/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)

def resolve(nuc_acc):
    acc = nuc_acc.replace("NZ_", "")
    q = urllib.parse.quote(f"{acc}[Accession]")
    s = get(f"{BASE}esearch.fcgi?db=nuccore&term={q}&retmode=json")
    ids = s["esearchresult"]["idlist"]
    if not ids:
        # try without version
        base = acc.split(".")[0]
        q = urllib.parse.quote(f"{base}[Accession]")
        s = get(f"{BASE}esearch.fcgi?db=nuccore&term={q}&retmode=json")
        ids = s["esearchresult"]["idlist"]
    if not ids:
        return None
    time.sleep(0.4)
    uid = ids[0]
    l = get(f"{BASE}elink.fcgi?dbfrom=nuccore&db=assembly&id={uid}&retmode=json")
    time.sleep(0.4)
    asm_ids = []
    for ls in l.get("linksets", []):
        for d in ls.get("linksetdbs", []):
            if d["dbto"] == "assembly":
                asm_ids = d["links"]
    if not asm_ids:
        return {"nuccore_uid": uid, "assembly_uid": None}
    summ = get(f"{BASE}esummary.fcgi?db=assembly&id={asm_ids[0]}&retmode=json")
    time.sleep(0.4)
    doc = summ["result"][asm_ids[0]]
    return {
        "nuccore_uid": uid, "assembly_uid": asm_ids[0],
        "accession": doc.get("assemblyaccession"),
        "name": doc.get("assemblyname"),
        "organism": doc.get("organism"),
        "level": doc.get("assemblylevel"),
        "contig_count": doc.get("contig_count"),
        "total_length": doc.get("total_length"),
        "n50": doc.get("contig_n50"),
        "refseq_category": doc.get("refseq_category"),
        "ftppath_refseq": doc.get("ftppath_refseq"),
        "ftppath_genbank": doc.get("ftppath_genbank"),
    }

rows = list(csv.DictReader(open("targets.tsv"), delimiter="\t"))
out = []
for r in rows:
    try:
        res = resolve(r["nuc_acc"])
    except Exception as e:
        res = {"error": str(e)}
    r2 = dict(r); r2["resolution"] = res
    out.append(r2)
    print(r["label"], "->", (res or {}).get("accession"), (res or {}).get("level"),
          "contigs:", (res or {}).get("contig_count"), flush=True)
json.dump(out, open("assemblies.json", "w"), indent=1, ensure_ascii=False)
print("done")
