#!/usr/bin/env python3
"""Re-fetch the raw inputs of the crtX study from NCBI.

The raw proteomes / genome records (~40 GB) are NOT redistributed in
this repository. This script re-downloads them from NCBI using the
accession lists frozen in this package, following the same routes the
original analysis used:

  * Proteomes of all census genomes  -> NCBI Datasets CLI
    (`datasets download genome accession ... --include protein`),
    batched 100 accessions at a time (as in screen3).
  * Representative-genome GBFF files for the 399 main-set species
    -> NCBI Datasets CLI with `--include gbff` (the original screen19
    used direct NCBI FTP paths; the Datasets route is equivalent and
    better supported today).

Inputs (in this repository):
  * data/ledger_v1.0_genome_level.tsv  -- column `genome` lists the
    7,397 census assemblies (GCF_*).
  * data/species_ledger.tsv            -- representative assembly
    accession for each of the 399 main-set species.

Freeze and caveat
-----------------
The original downloads were made on **2026-12-06** (ledger freeze).
NCBI records are living data: assemblies are versioned, annotations
are revised, and reference-genome status changes. Re-fetching today
will therefore NOT necessarily reproduce the exact byte content used
in the original analysis, and small differences in gene calls are
possible for borderline cases. The frozen ledgers, scores and
coordinates in `data/` are the authoritative record of the analysis
as published; this script exists so that the pipeline itself can be
re-run end to end.

Requirements: NCBI Datasets CLI v2 (`datasets`) on PATH,
https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/

Usage:
  python3 refetch_inputs.py proteomes [--outdir DIR] [--batch 100]
  python3 refetch_inputs.py gbff      [--outdir DIR] [--batch 50]
  python3 refetch_inputs.py list      # print accession counts only
"""
import argparse, csv, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")


def read_accessions(tsv, column):
    path = os.path.join(DATA, tsv)
    accs = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = (row.get(column) or "").strip()
            if acc.startswith(("GCF_", "GCA_")):
                accs.append(acc)
    # de-duplicate, keep order
    return list(dict.fromkeys(accs))


def download(accessions, include, outdir, batch):
    os.makedirs(outdir, exist_ok=True)
    todo = [a for a in accessions
            if not os.path.exists(os.path.join(outdir, a))]
    print(f"{len(accessions)} accessions, {len(todo)} to download")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        zpath = os.path.join(outdir, "_batch.zip")
        cmd = ["datasets", "download", "genome", "accession",
               *chunk, "--include", include, "--filename", zpath]
        for attempt in range(3):
            if subprocess.run(cmd).returncode == 0 and os.path.exists(zpath):
                break
        else:
            print("FAILED batch at", chunk[0], file=sys.stderr)
            continue
        with zipfile.ZipFile(zpath) as z:
            for name in z.namelist():
                # layout: ncbi_dataset/data/<ACC>/...
                parts = name.split("/")
                if len(parts) >= 4 and parts[2] == "data":
                    acc = parts[3]
                    dest = os.path.join(outdir, acc)
                    os.makedirs(dest, exist_ok=True)
                    target = os.path.join(dest, os.path.basename(name))
                    with z.open(name) as src, open(target, "wb") as dst:
                        dst.write(src.read())
        os.remove(zpath)
        print(f"done {min(i + batch, len(todo))}/{len(todo)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("what", choices=["proteomes", "gbff", "list"])
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--batch", type=int, default=100)
    args = ap.parse_args()

    census = read_accessions("ledger_v1.0_genome_level.tsv", "genome")
    reps = []
    # species_ledger column name for the representative assembly
    with open(os.path.join(DATA, "species_ledger.tsv"), newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        col = next((c for c in reader.fieldnames
                    if "assembly" in c.lower() or "accession" in c.lower()),
                   None)
        if col:
            for row in reader:
                acc = (row.get(col) or "").strip()
                if acc.startswith(("GCF_", "GCA_")):
                    reps.append(acc)
    reps = list(dict.fromkeys(reps))

    if args.what == "list":
        print(f"census genomes (ledger): {len(census)}")
        print(f"main-set representative assemblies: {len(reps)}")
        return
    if args.what == "proteomes":
        download(census, "protein",
                 args.outdir or "refetched_proteomes", args.batch)
    else:
        download(reps, "gbff",
                 args.outdir or "refetched_gbff", args.batch)


if __name__ == "__main__":
    main()
