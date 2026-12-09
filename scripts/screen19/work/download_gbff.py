#!/usr/bin/env python3
"""Download GBFF for every resolved GCF via datasets CLI (skip existing)."""
import json, os, subprocess, sys, zipfile

DATASETS = "/home/hatch/tools/datasets"
targets = json.load(open("targets.json"))
res = {}
if os.path.exists("nuc_resolution.json"):
    res = json.load(open("nuc_resolution.json"))
for r in targets:
    if not r["gcf"] and r["nuc_acc"] in res and res[r["nuc_acc"]].get("gcf"):
        r["gcf"] = res[r["nuc_acc"]]["gcf"]
        r["gcf_source"] = "elink_nuccore_assembly"
        r["assembly_level_eutils"] = res[r["nuc_acc"]].get("level")
json.dump(targets, open("targets.json", "w"), indent=1, ensure_ascii=False)

gcfs = sorted(set(r["gcf"] for r in targets if r["gcf"]))
print(f"{len(gcfs)} unique GCF to fetch", flush=True)
os.makedirs("gbff", exist_ok=True)
fails = []
for i, gcf in enumerate(gcfs):
    out = f"gbff/{gcf}.zip"
    gbff = f"gbff/{gcf}/genomic.gbff"
    if os.path.exists(gbff):
        continue
    if not os.path.exists(out):
        p = subprocess.run([DATASETS, "download", "genome", "accession", gcf,
                            "--include", "gbff", "--filename", out],
                           capture_output=True, text=True, timeout=600)
        if p.returncode != 0:
            fails.append((gcf, p.stderr[-300:]))
            print("FAIL dl", gcf, p.stderr[-200:], flush=True)
            continue
    try:
        with zipfile.ZipFile(out) as z:
            for name in z.namelist():
                if name.endswith("genomic.gbff"):
                    os.makedirs(f"gbff/{gcf}", exist_ok=True)
                    with z.open(name) as src, open(gbff, "wb") as dst:
                        dst.write(src.read())
        os.remove(out)
    except Exception as e:
        fails.append((gcf, str(e)))
        print("FAIL unzip", gcf, e, flush=True)
    if i % 50 == 0:
        print(f"{i}/{len(gcfs)}", flush=True)
print("DONE downloads; fails:", len(fails))
for g, e in fails:
    print("FAILED:", g, e)
