#!/usr/bin/env python3
"""Batch-download GBFFs still missing from both screen21 and screen19 dirs
(one datasets call per 60 accessions)."""
import os, subprocess, zipfile

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = f"{ROOT}/screen21/work"
DATASETS = "/home/hatch/tools/datasets"
gcfs = [l.strip() for l in open(f"{W}/gcfs_to_download.txt") if l.strip()]

def have(g):
    return os.path.exists(f"{W}/gbff/{g}/genomic.gbff") or \
           os.path.exists(f"{ROOT}/screen19/work/gbff/{g}/genomic.gbff")

todo = [g for g in gcfs if not have(g)]
print(f"todo {len(todo)} of {len(gcfs)}", flush=True)
BATCH = 20
for i in range(0, len(todo), BATCH):
    batch = todo[i:i + BATCH]
    out = f"{W}/gbff/batch_{i//BATCH}.zip"
    if not os.path.exists(out):
        p = subprocess.run([DATASETS, "download", "genome", "accession", *batch,
                            "--include", "gbff", "--filename", out],
                           capture_output=True, text=True, timeout=1800)
        if p.returncode != 0:
            print("BATCH FAIL", i, p.stderr[-200:], flush=True)
            continue
    with zipfile.ZipFile(out) as z:
        for name in z.namelist():
            if name.endswith("genomic.gbff"):
                g = name.split("/")[-2]
                os.makedirs(f"{W}/gbff/{g}", exist_ok=True)
                with z.open(name) as src, open(f"{W}/gbff/{g}/genomic.gbff", "wb") as dst:
                    dst.write(src.read())
    os.remove(out)
    print(f"batch {i//BATCH} done; present {sum(1 for g in gcfs if have(g))}/{len(gcfs)}",
          flush=True)
print("DONE. still missing:", [g for g in gcfs if not have(g)], flush=True)
