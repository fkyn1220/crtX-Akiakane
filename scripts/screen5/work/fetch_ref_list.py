#!/usr/bin/env python3
"""Fetch NCBI Datasets reference-genome report for a taxon (arg: taxid, outname)."""
import json, sys, time, urllib.request
taxid, outname = sys.argv[1], sys.argv[2]
BASE = f"https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/{taxid}/dataset_report"
infos, token, page = [], None, 0
while True:
    url = f"{BASE}?page_size=1000&filters.reference_only=true"
    if token: url += f"&page_token={token}"
    req = urllib.request.Request(url, headers={"User-Agent": "crtx-screen5/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        d = json.load(r)
    page += 1
    for rep in d.get("reports", []):
        infos.append({
            "accession": rep["accession"],
            "organism_name": rep.get("organism", {}).get("organism_name"),
            "tax_id": rep.get("organism", {}).get("tax_id"),
            "assembly_name": rep.get("assembly_info", {}).get("assembly_name"),
            "assembly_level": rep.get("assembly_info", {}).get("assembly_level"),
        })
    token = d.get("next_page_token")
    print(f"page {page}: cumulative {len(infos)}", flush=True)
    if not token: break
    time.sleep(0.4)
json.dump(infos, open(outname, "w"), ensure_ascii=False, indent=1)
print("total:", len(infos))
