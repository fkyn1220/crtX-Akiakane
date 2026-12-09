# Raw-data inventory — what is NOT in this repository, and where it lives

The working directory of the study holds ≈40 GB of downloaded and
derived raw data. GitHub cannot host this (100 MB per-file limit,
repository size limits), so the raw data are **not** in this
repository. They are inventoried here so that the author can deposit
them in a large-file archive (e.g. Zenodo) and so that third parties
can see exactly what the frozen inputs consisted of. The deposit
procedure is in `REPRODUCE.md` ("Archiving the raw data").

All paths are relative to the project working directory
(`crtx-bacteria/`). Sizes measured 2026-12-08.

## Downloaded sequence data (re-obtainable from NCBI)

| Location | Size | Contents |
|---|---|---|
| `screen3/work/proteomes/` | 5.3 GB | Protein FASTA for the γ reference genomes (txid 1236), one file per accession |
| `screen3/work/combined_proteomes.faa` | 4.8 GB | Concatenated γ proteomes used for the proteome-wide HMM search |
| `screen5/work/proteomes_28211/` | 4.9 GB | Protein FASTA for the α reference genomes (txid 28211) |
| `screen5/work/combined_alpha.faa` | 4.3 GB | Concatenated α proteomes |
| `screen5/work/proteomes_201174_sub/`, `proteomes_28216/`, `proteomes_28216_sub/`, `proteomes_976_sub/` and matching `combined_*.faa` | ≈4.6 GB | Sub-lineage proteome sets for the β/other-phylum pre-screens |
| `screen19/work/gbff/` | 4.7 GB | GenBank flat files of representative genomes for the main-set census |
| `screen19/work/genomes/`, `verify/`, `tblastn/`, `blastout/` | ≈3.9 GB | Extracted genome/protein files and search outputs of the screen19 census |
| `screen15/work/gbff/` | 47 MB | GenBank files for the two β species of the crtZ annotation-trap check |
| `screen4/work/` (downloads) | ≈0.2 GB | Taxon proteome downloads for profile building and ledger consolidation |

## Derived working data (regenerable from the downloads + scripts)

| Location | Size | Contents |
|---|---|---|
| `screen10/work/` | 1.5 GB | Codon-usage tier inputs/outputs |
| `screen21/work/` | 821 MB | Separated-crtZ locus downloads and promoter metrics inputs |
| `screen16/work/` | 611 MB | Cutoff-calibration search outputs |
| `shared/` (incl. `shared/work/`) | 454 MB | Frozen shared inputs (F2): neighbourhood CDS sets, `neighbors.tsv`, `neighbors_proteins.faa`, crtX CDS/protein sets, upstream sequences |
| `screen7/work/`, `screen8/work/`, `screen6/work/`, `screen20/work/`, other screens | ≈0.1 GB | ASR, locus and tree working files not already in `results/` |
| `figures/` | 15 MB | Rendered figures (PNG/PDF/SVG); regenerable from `scripts/screen25–29/` |

## Not data

| Location | Size | Note |
|---|---|---|
| `.venv/`, `screen15/work/venv/` | ≈0.5 GB | Python environments — excluded from the repository; see `environment.yml` |
| `screen*/work/__pycache__/` | small | Byte-compiled caches — excluded |

## Summary

- Total working directory: ≈40 GB.
- Of that, downloaded sequence data ≈33 GB, derived working data
  ≈3.5 GB, environments and miscellanea the remainder.
- Everything needed to *audit* the published numbers (ledgers,
  scores, coordinates, trees, all scripts, all intermediate tables)
  is in this repository (≈45 MB). The raw data above are needed
  only to *re-run* the pipeline from zero; they can also be
  re-downloaded from NCBI with `scripts/refetch_inputs.py`, subject
  to the database-drift caveat in `REPRODUCE.md`.
