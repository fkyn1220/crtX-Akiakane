#!/usr/bin/env python3
"""Download GBFF for GCFs in gcfs_to_download.txt via datasets CLI (skip existing)."""
import os, subprocess, zipfile

W = os.path.expanduser('~/workspace/crtx-bacteria/screen21/work')
DATASETS = "/home/hatch/tools/datasets"
gcfs = [l.strip() for l in open(f"{W}/gcfs_to_download.txt") if l.strip()]
print(f"{len(gcfs)} GCF to fetch", flush=True)
fails = []
for i, gcf in enumerate(gcfs):
    out = f"{W}/gbff/{gcf}.zip"
    gbff = f"{W}/gbff/{gcf}/genomic.gbff"
    if os.path.exists(gbff):
        continue
    if not os.path.exists(out):
        p = subprocess.run([DATASETS, "download", "genome", "accession", gcf,
                            "--include", "gbff", "--filename", out],
                           capture_output=True, text=True, timeout=900)
        if p.returncode != 0:
            fails.append((gcf, p.stderr[-200:]))
            print("FAIL dl", gcf, p.stderr[-150:], flush=True)
            continue
    try:
        with zipfile.ZipFile(out) as z:
            for name in z.namelist():
                if name.endswith("genomic.gbff"):
                    os.makedirs(f"{W}/gbff/{gcf}", exist_ok=True)
                    with z.open(name) as src, open(gbff, "wb") as dst:
                        dst.write(src.read())
        os.remove(out)
    except Exception as e:
        fails.append((gcf, str(e)))
        print("FAIL unzip", gcf, e, flush=True)
    if i % 25 == 0:
        print(f"{i}/{len(gcfs)}", flush=True)
print("DONE; fails:", len(fails), flush=True)
for g, e in fails:
    print("FAILED:", g, e, flush=True)
