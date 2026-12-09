#!/usr/bin/env python3
"""Fetch assembly_name for all reference genomes, then download protein.faa.gz
from NCBI FTP directly (concurrent, resumable)."""
import gzip, json, os, time, urllib.request, urllib.parse, urllib.error
from concurrent.futures import ThreadPoolExecutor

WORK = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(WORK, "proteomes")
os.makedirs(OUTDIR, exist_ok=True)
BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/1236/dataset_report"

# --- step 1: reports with assembly_name ---
info_path = os.path.join(WORK, "reference_genomes_full.json")
if os.path.exists(info_path):
    infos = json.load(open(info_path))
else:
    infos, token, page = [], None, 0
    while True:
        url = f"{BASE}?page_size=1000&filters.reference_only=true"
        if token:
            url += f"&page_token={urllib.parse.quote(token)}"
        req = urllib.request.Request(url, headers={"User-Agent": "crtx-screen3/1.0"})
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
        print(f"report page {page}: {len(infos)}", flush=True)
        if not token:
            break
        time.sleep(0.4)
    json.dump(infos, open(info_path, "w"), ensure_ascii=False, indent=1)
print("genomes:", len(infos), flush=True)

def ftp_url(info):
    acc = info["accession"]
    num = acc.split("_")[1].split(".")[0]  # 000006945
    path = "/".join([num[0:3], num[3:6], num[6:9]])
    dirname = urllib.parse.quote(f"{acc}_{info['assembly_name']}")
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{path}/{dirname}/{acc}_{urllib.parse.quote(info['assembly_name'])}_protein.faa.gz"

def fetch(info):
    acc = info["accession"]
    dest = os.path.join(OUTDIR, acc + ".faa")
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return (acc, "have")
    url = ftp_url(info)
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "crtx-screen3/1.0"})
            with urllib.request.urlopen(req, timeout=180) as r:
                data = r.read()
            text = gzip.decompress(data).decode("utf-8", "replace")
            if not text.startswith(">"):
                return (acc, "bad-content")
            with open(dest, "w") as f:
                f.write(text)
            return (acc, "ok")
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return (acc, "404")
            time.sleep(3 * (attempt + 1))
        except Exception:
            time.sleep(3 * (attempt + 1))
    return (acc, "failed")

results = {}
with ThreadPoolExecutor(max_workers=10) as ex:
    for i, (acc, status) in enumerate(ex.map(fetch, infos)):
        results[acc] = status
        if (i + 1) % 500 == 0:
            print(f"{i+1}/{len(infos)}", flush=True)

from collections import Counter
print(Counter(results.values()))
json.dump(results, open(os.path.join(WORK, "proteome_download_status.json"), "w"), indent=1)
