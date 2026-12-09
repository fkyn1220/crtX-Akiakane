#!/usr/bin/env python3
"""Download protein FASTA for all 3753 reference genomes (txid1236) via NCBI Datasets CLI.
Batches of 100 accessions; extracts protein.faa per accession into proteomes/."""
import json, os, subprocess, time, zipfile

WORK = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(WORK, "proteomes")
os.makedirs(OUTDIR, exist_ok=True)
CLI = os.path.join(WORK, "datasets_cli")

refs = json.load(open(os.path.join(WORK, "reference_genomes.json")))
accs = [r["accession"] for r in refs]
BATCH = 100
log = open(os.path.join(WORK, "download_proteomes.log"), "a")

def have(acc):
    return os.path.exists(os.path.join(OUTDIR, acc + ".faa"))

todo = [a for a in accs if not have(a)]
log.write(f"total {len(accs)}, already have {len(accs)-len(todo)}, todo {len(todo)}\n"); log.flush()

for bi in range(0, len(todo), BATCH):
    batch = todo[bi:bi+BATCH]
    with open(os.path.join(WORK, "batch_accs.txt"), "w") as f:
        f.write("\n".join(batch) + "\n")
    zip_path = os.path.join(WORK, "batch_cli.zip")
    if os.path.exists(zip_path):
        os.remove(zip_path)
    ok = False
    for attempt in range(3):
        try:
            p = subprocess.run(
                [CLI, "download", "genome", "accession", "--inputfile",
                 os.path.join(WORK, "batch_accs.txt"), "--include", "protein",
                 "--filename", zip_path],
                cwd=WORK, capture_output=True, text=True, timeout=1800)
            zf = zipfile.ZipFile(zip_path)
            got = 0
            for n in zf.namelist():
                if n.endswith("protein.faa"):
                    acc = n.split("/")[-2]
                    with open(os.path.join(OUTDIR, acc + ".faa"), "wb") as f:
                        f.write(zf.read(n))
                    got += 1
            log.write(f"batch {bi//BATCH}: requested {len(batch)}, protein.faa extracted {got}\n"); log.flush()
            ok = True
            break
        except Exception as e:
            log.write(f"batch {bi//BATCH} attempt {attempt} failed: {e}\n"); log.flush()
            time.sleep(15 * (attempt + 1))
    if not ok:
        log.write(f"batch {bi//BATCH} GAVE UP\n"); log.flush()
    time.sleep(1)

n = len([f for f in os.listdir(OUTDIR) if f.endswith(".faa")])
log.write(f"DONE. proteome files: {n}\n"); log.flush()
print("DONE", n)
