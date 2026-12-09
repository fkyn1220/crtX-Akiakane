#!/usr/bin/env python3
"""Download GBFFs directly from NCBI FTP (deterministic path + dir listing fallback).
Skips assemblies already present. 3 parallel workers, retries.
"""
import gzip, json, os, re, urllib.request
from concurrent.futures import ThreadPoolExecutor

targets = json.load(open("targets.json"))
need = sorted(set(r["gcf"] for r in targets if r["gcf"]))
todo = [g for g in need if not os.path.exists(f"gbff/{g}/genomic.gbff")]
print(f"{len(todo)} to download via FTP", flush=True)
H = {"User-Agent": "screen19-ftp/1.0"}

def fetch(url, binary=False, timeout=300):
    req = urllib.request.Request(url, headers=H)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()

def digit_path(acc):
    prefix, rest = acc.split("_", 1)
    digits = rest.split(".")[0]
    return f"{prefix}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}"

def one(acc):
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{digit_path(acc)}/"
    try:
        listing = fetch(base).decode("utf-8", "replace")
        subs = re.findall(r'href="(' + re.escape(acc) + r'[^"/]*)/"', listing)
        if not subs:
            return acc, "no_subdir"
        sub = subs[0]
        url = f"{base}{sub}/{sub}_genomic.gbff.gz"
        data = fetch(url)
        raw = gzip.decompress(data)
        if b"LOCUS" not in raw[:2000]:
            return acc, "bad_content"
        os.makedirs(f"gbff/{acc}", exist_ok=True)
        with open(f"gbff/{acc}/genomic.gbff", "wb") as fh:
            fh.write(raw)
        return acc, "ok"
    except Exception as e:
        return acc, f"err:{e}"

results = {}
done = 0
with ThreadPoolExecutor(max_workers=3) as ex:
    for acc, status in ex.map(one, todo):
        results[acc] = status
        done += 1
        if done % 50 == 0:
            ok = sum(1 for v in results.values() if v == "ok")
            print(f"{done}/{len(todo)} (ok {ok})", flush=True)
fails = {a: s for a, s in results.items() if s != "ok"}
json.dump(fails, open("ftp_failures.json", "w"), indent=1)
print("FTP DONE. fails:", len(fails))
for a, s in fails.items():
    print("FAIL:", a, s)
