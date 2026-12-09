#!/usr/bin/env python3
"""Download protein.faa for assemblies of selected taxa (strain-level re-check).
Tries GCF path, falls back to GCA path. Resumable."""
import gzip, json, os, time, urllib.request, urllib.parse, urllib.error
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
WORK = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(WORK, "taxon_assemblies.json")))
targets = []
sel = {"Siccibacter turicensis": 999, "Siccibacter colletis": 999, "Nitrosococcus oceani": 999,
       "Kushneria phosphatilytica": 999, "Larsenimonas salina": 999, "Marinimicrobium locisalis": 999,
       "Atlantibacter hermannii": 30}
for taxon, cap in sel.items():
    reps = d.get(taxon, {}).get("reports", [])
    reps = sorted(reps, key=lambda r: (0 if r["accession"].startswith("GCF") else 1, r["accession"]))
    targets += reps[:cap]
print("targets:", len(targets))
OUTDIR = os.path.join(WORK, "taxon_proteomes"); os.makedirs(OUTDIR, exist_ok=True)
def urls(rep):
    acc, an = rep["accession"], rep["name"]
    num = acc.split("_")[1].split(".")[0]
    path = "/".join([num[0:3], num[3:6], num[6:9]])
    src = acc[:3]
    dirname = urllib.parse.quote(f"{acc}_{an}")
    fname = f"{acc}_{urllib.parse.quote(an)}_protein.faa.gz"
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{src}/{path}/{dirname}/{fname}"
def fetch(rep):
    acc = rep["accession"]
    dest = os.path.join(OUTDIR, acc + ".faa")
    if os.path.exists(dest) and os.path.getsize(dest) > 0: return (acc, "have")
    for attempt in range(2):
        try:
            req = urllib.request.Request(urls(rep), headers={"User-Agent": "crtx-screen4/1.0"})
            with urllib.request.urlopen(req, timeout=180) as r: data = r.read()
            text = gzip.decompress(data).decode("utf-8", "replace")
            if not text.startswith(">"): return (acc, "bad-content")
            open(dest, "w").write(text)
            return (acc, "ok")
        except urllib.error.HTTPError as e:
            if e.code == 404: return (acc, "404")
            time.sleep(3)
        except Exception:
            time.sleep(3)
    return (acc, "failed")
results = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for acc, st in ex.map(fetch, targets): results[acc] = st
print(Counter(results.values()))
json.dump(results, open(os.path.join(WORK, "taxon_download_status.json"), "w"), indent=1)
