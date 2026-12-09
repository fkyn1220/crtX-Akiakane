#!/usr/bin/env python3
"""Batch-download GBFFs: one datasets call per ~80 accessions (much faster than per-accession).
Also unpacks the beta16 GBFFs already on disk in screen5's package.
"""
import json, os, subprocess, zipfile

DATASETS = "/home/hatch/tools/datasets"
targets = json.load(open("targets.json"))
need = sorted(set(r["gcf"] for r in targets if r["gcf"]))
have = set()
for g in need:
    if os.path.exists(f"gbff/{g}/genomic.gbff"):
        have.add(g)
print(f"need {len(need)}, already have {len(have)}", flush=True)

# beta16 from existing package
beta_gcf = set(r["gcf"] for r in targets if r["set"] == "beta")
pkg = "../../screen5/work_beta/gbff_package.zip"
if os.path.exists(pkg):
    with zipfile.ZipFile(pkg) as z:
        for name in z.namelist():
            parts = name.split("/")
            if name.endswith("genomic.gbff") and len(parts) >= 2:
                g = parts[-2]
                if g in beta_gcf and g not in have:
                    os.makedirs(f"gbff/{g}", exist_ok=True)
                    with z.open(name) as src, open(f"gbff/{g}/genomic.gbff", "wb") as dst:
                        dst.write(src.read())
                    have.add(g)
    print(f"after beta unpack: {len(have)}", flush=True)

todo = [g for g in need if g not in have]
BATCH = 80
fails = []
for i in range(0, len(todo), BATCH):
    batch = todo[i:i + BATCH]
    out = f"gbff/batch_{i//BATCH}.zip"
    p = subprocess.run([DATASETS, "download", "genome", "accession", *batch,
                        "--include", "gbff", "--filename", out],
                       capture_output=True, text=True, timeout=1800)
    if p.returncode != 0:
        print("BATCH FAIL", i, p.stderr[-200:], flush=True)
        fails.extend(batch)
        continue
    with zipfile.ZipFile(out) as z:
        for name in z.namelist():
            if name.endswith("genomic.gbff"):
                g = name.split("/")[-2]
                os.makedirs(f"gbff/{g}", exist_ok=True)
                with z.open(name) as src, open(f"gbff/{g}/genomic.gbff", "wb") as dst:
                    dst.write(src.read())
    os.remove(out)
    done = sum(1 for g in need if os.path.exists(f"gbff/{g}/genomic.gbff"))
    print(f"batch {i//BATCH}: gbff present {done}/{len(need)}", flush=True)

missing = [g for g in need if not os.path.exists(f"gbff/{g}/genomic.gbff")]
print("DONE. missing:", len(missing))
for g in missing:
    print("MISSING:", g)
