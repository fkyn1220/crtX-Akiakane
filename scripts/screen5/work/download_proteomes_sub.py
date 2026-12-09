#!/usr/bin/env python3
"""Download protein.faa for reference genomes listed in ref_<taxid>.json via NCBI FTP.
Usage: download_proteomes.py <taxid>  (resumable; per-genome files in proteomes_<taxid>/)"""
import gzip, json, os, sys, time, urllib.request, urllib.parse, urllib.error
from concurrent.futures import ThreadPoolExecutor
from collections import Counter

WORK = os.path.dirname(os.path.abspath(__file__))
taxid = sys.argv[1]
infos = json.load(open(os.path.join(WORK, f"ref_{taxid}_sub.json")))
OUTDIR = os.path.join(WORK, f"proteomes_{taxid}_sub")
os.makedirs(OUTDIR, exist_ok=True)

def ftp_url(info):
    acc = info["accession"]
    num = acc.split("_")[1].split(".")[0]
    path = "/".join([num[0:3], num[3:6], num[6:9]])
    an = info["assembly_name"]
    dirname = urllib.parse.quote(f"{acc}_{an}")
    fname = f"{acc}_{urllib.parse.quote(an)}_protein.faa.gz"
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{path}/{dirname}/{fname}"

def fetch(info):
    acc = info["accession"]
    dest = os.path.join(OUTDIR, acc + ".faa")
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return (acc, "have")
    for attempt in range(3):
        try:
            req = urllib.request.Request(ftp_url(info), headers={"User-Agent": "crtx-screen5/1.0"})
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
            print(f"{taxid}: {i+1}/{len(infos)}", flush=True)
print(taxid, Counter(results.values()))
json.dump(results, open(os.path.join(WORK, f"download_status_{taxid}.json"), "w"), indent=1)
