#!/usr/bin/env python3
"""Collect all reference-genome accessions for txid1236 from NCBI Datasets v2alpha."""
import json, time, urllib.request

BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/1236/dataset_report"
accs = []
token = None
page = 0
while True:
    url = f"{BASE}?page_size=1000&filters.reference_only=true"
    if token:
        url += f"&page_token={urllib.parse.quote(token)}"
    req = urllib.request.Request(url, headers={"User-Agent": "crtx-screen3/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        d = json.load(r)
    page += 1
    for rep in d.get("reports", []):
        accs.append({
            "accession": rep["accession"],
            "organism_name": rep.get("organism", {}).get("organism_name"),
            "tax_id": rep.get("organism", {}).get("tax_id"),
            "assembly_level": rep.get("assembly_info", {}).get("assembly_level"),
            "source": rep.get("source_database"),
        })
    token = d.get("next_page_token")
    print(f"page {page}: cumulative {len(accs)}, next_token={'yes' if token else 'no'}", flush=True)
    if not token:
        break
    time.sleep(0.4)

json.dump(accs, open("reference_genomes.json", "w"), ensure_ascii=False, indent=1)
print("total reference genomes:", len(accs))
