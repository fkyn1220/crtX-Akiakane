# REPRODUCE — re-running the crtX study from scratch

This document walks a third party through the full pipeline, from
downloading the input genomes to regenerating every headline number
and figure of the manuscript. At each stage it lists **inputs**, the
**script(s)** to run (all under `scripts/`, organised by the internal
analysis step `screenN`), representative **commands**, and the
**outputs** — which can be checked against the frozen copies in
`data/`, `trees/`, `alignments/` and `results/`.

Two honesty notes before starting:

1. The frozen inputs were downloaded on **2026-12-06**. NCBI records
   change over time, so a fresh download (Step 1) may differ in detail
   from the frozen snapshot; the ledgers in `data/` are the
   authoritative record of the analysis as published.
2. The cluster typing went through three generations (product-name
   based → HMM + submitter-CDS loci → reference-genome coordinates).
   Only the final, coordinate-based values (screen35) are used in
   this package; see `docs/correction_summary.md`.

## Step 0 — Environment and reference data

- Install the environment in `environment.yml` (HMMER 3.4, MAFFT
  7.526, IQ-TREE 2.3.6, Python 3.12 stack, NCBI Datasets CLI).
- Download the GTDB **r232** bac120 species tree and taxonomy
  (host phylogeny; https://data.gtdb.ecogenomic.org/releases/).

## Step 1 — Input acquisition (proteomes and genomes)

- **Script**: `scripts/refetch_inputs.py` (this package), which
  follows the original routes: `scripts/screen3/download_proteomes.py`
  (Datasets CLI, γ/α reference proteomes), `scripts/screen4/`
  (taxon proteome lists), `scripts/screen19/download_*.py`
  (representative-genome GBFF via NCBI FTP).
- **Commands**:
  ```
  python3 scripts/refetch_inputs.py list       # accession counts
  python3 scripts/refetch_inputs.py proteomes  # 7,397 census genomes
  python3 scripts/refetch_inputs.py gbff       # 399 representative genomes
  ```
- **Output**: per-accession protein FASTA / GBFF files (not in repo).

## Step 2 — crtX census and ledger freeze

- **Inputs**: reference proteomes (Step 1); seed CrtX sequences.
- **Scripts**: `scripts/screen3/` (proteome-wide HMM search:
  `run_hmm_proteomes.py`, `classify_screen3.py`), `scripts/screen4/`
  (α/γ ledger consolidation, `evaluate.py`), `scripts/screen5/`
  (α-proteobacterial search and β pre-screen).
- **Commands** (representative):
  ```
  hmmbuild crtx.hmm seed_crtx.faa
  hmmsearch -E 1e-5 --domtblout out.domtbl crtx.hmm proteomes.faa
  ```
  The shipped profiles are in `hmm/`; rebuilding them is optional.
- **Outputs**: `data/ledger_v1.0_species_level.tsv` (595 species:
  399 confirmed / 141 candidate / 37 to-review / 18 suspected FP) and
  `data/ledger_v1.0_genome_level.tsv` (7,397 genome rows). Grading
  rules: `docs/methods.md` §2–3.

## Step 3 — Pathway-gene census of the main set (screen19)

- **Inputs**: 399 representative genomes (Step 1); profiles
  `hmm/crtE.hmm … crtZ.hmm`, `hmm/cco.hmm`, `hmm/crtW_panel.faa`.
- **Scripts**: `scripts/screen19/build_targets.py` →
  `extract_genomes.py` → `run_searches.py` → `run_tblastn.py`
  (DNA-level follow-up of protein negatives) → `run_cco.py` →
  `finalize.py`. Supporting checks: `scripts/screen16/`
  (cutoff calibration), `scripts/screen15/` (crtZ annotation trap,
  first sighting).
- **Outputs**: `data/gene_calls.tsv` (399 × 7 genes, with scores,
  coordinates, call codes P/PD/D/Dfrag/A/U) and
  `data/beta_gene_calls.tsv`. Call rules: `docs/methods.md` §4.

## Step 4 — Cluster typing (screen35, coordinate-based; final)

- **Inputs**: the screen19 census products (arbitrated presence
  calls, best-hit protein loci in the RefSeq representative
  proteomes, all HMM hits ≥150 bits, tBLASTn envelopes for
  DNA-level calls); profiles `hmm/crt*.hmm`.
- **Scripts**: `scripts/screen35/work/extract_loci.py` (extract
  every crt locus from reference-genome coordinates),
  `scripts/screen35/work/classify35.py` (operational definitions,
  `docs/methods.md` §5: chains joined at ≤10 kb gaps; crtZ linked
  if within 10 kb of the nearest cluster gene; opposite strand is
  the standard configuration, not a separation),
  `scripts/screen35/work/analyze35.py` (cross-tabulation against
  the previous typing, terminal-position recount: 385/387 = 99.5 %).
- **Outputs**: `data/cluster_types.tsv` (previous type → final type
  per species, with the coordinate basis per row).
- Earlier typings (product-name based; HMM over submitter-CDS
  windows) are superseded and are not part of this package; the
  traps that invalidated them are documented in
  `docs/annotation_trap_examples.md`.

## Step 5 — CrtX phylogeny and subfamilies (screen6)

- **Inputs**: 399 CrtX protein sequences (`alignments/crtx_main_set.faa`).
- **Scripts**: `scripts/screen6/run_screen6_align.py` (MAFFT +
  trimming), `run_screen6_stats.py`, `run_screen6_subfamily.py` +
  `define_subfamilies.py`, `run_screen6_f3.py` (representative set).
- **Commands**:
  ```
  mafft --auto crtx_main_set.faa > crtx_main_set_aln.faa   # 545 cols
  # trim to 428 columns (see run_screen6_align.py)
  iqtree2 -s crtx_main_set_trim.faa -m LG+G4 \
          --ufboot 1000 --alrt 1000                        # LogL -75183.53
  ```
- **Outputs**: `trees/crtx_main_tree.treefile`,
  `alignments/crtx_main_set_trim.faa`, `data/f3_representatives.tsv`
  (+ `.faa`). Subfamily rule (UFBoot ≥95, SH-aLRT ≥80, ≥8 members)
  yields exactly SF1 (392); see `docs/methods.md` §6.

## Step 6 — Ancestral-state reconstruction (screens 7, 24, 33, 35)

- **Inputs**: GTDB host trees (`trees/host_tree_*.treefile`), trait
  files (`trees/trait_primary.tsv`, `trees/crtz_trait35.tsv`,
  `data/trait_matrix.tsv`).
- **Scripts**: `scripts/screen7/work/asr_lib.py` (custom Sankoff
  parsimony) + `run_asr.py`; `scripts/screen24/work/run_asr24.py`
  (extended 250-species frame); `scripts/screen33/` (root-fixed
  models, boundary-corrected tests, prior and tree-uncertainty
  sensitivity; result tables in `results/screen33/`);
  `scripts/screen35/work/run_asr35.py` (linkage ASR on the final
  coordinate-based trait).
- **Outputs**: crtX presence — parsimony 11 steps, stochastic mapping
  gains ≈4.4 / losses ≈12.2, gain-only model rejected; crtZ linkage —
  root=linked 5 steps vs root=unlinked 45 steps (asymmetry ratio
  9.0), strictly defined separation events 0, the 5 inferred losses
  all at the crtX locus.

## Step 7 — Tree-incongruence (AU) tests (screens 7, 24, 31)

- **Inputs**: `alignments/crtX_aln118.faa`,
  `alignments/crtBI_aln118.faa` (118 shared taxa), split by gene into
  `alignments/crtB_aln118.faa` and `alignments/crtI_aln118.faa`.
- **Scripts**: `scripts/screen24/` (bidirectional AU),
  `scripts/screen31/` (`prep_trees.py`, `run_au.sh`, `run_au2.sh`,
  `splits.py` — independent crtB and crtI trees, matched taxa;
  result tables in `results/screen31/`).
- **Result**: on the matched 118 taxa, crtX, crtB and crtI have
  mutually significantly different histories: every pair rejects the
  other's tree in both directions (ΔlogL 210–529;
  `results/screen31/au_results.tsv`). crtB and crtI themselves reject
  each other (ΔlogL 300.18 / 378.34), so the crtB+crtI concatenated
  tree is not a neutral summary of the cluster: it is a crtI-leaning
  compromise — not rejected on the crtI alignment (p-AU = 0.088,
  ΔlogL 45.52) but rejected on the crtB alignment. The earlier
  screen7/24 comparison (crtX vs the crtE+B+I+Y cluster tree) was
  reproduced with ΔlogL identical to two decimal places
  (193.49 / 184.57). p-AU point estimates vary between runs in the
  extreme tail; ΔlogL and the rejection conclusions are the stable
  quantities and are what the manuscript reports.

## Step 8 — Validation and targeted checks (screens 30, 32)

- **HMM threshold validation**: `scripts/screen30/run_validation.py`
  → `results/screen30/` (recovery of functionally verified positives,
  non-target discrimination, per-family sensitivity).
- **crtZ origin / separated-case audit**:
  `scripts/screen32/extract_crtz.py`, `nestedness.py`, `locus16.py`,
  `detail16.py`, `exceptions3.py`, `terminal_reagg.py` →
  `results/screen32/` (per-case detail table, nestedness,
  terminal-position re-aggregation by genus/family).

## Step 9 — Figures

- **Scripts**: `scripts/screen38/work/build_tree_matrix_figure38.py`
  (399-tip tree + trait matrix; also writes `data/trait_matrix.tsv`),
  `build_main_tree_figure38.py` (layered main tree),
  `build_cluster_arrow_figure38.py` (cluster-type gene-order
  diagrams), `build_genus_grouped_figure38.py` and
  `build_genus_grouped_figure38_revised.py` (genus-grouped tree;
  the revision applies the support-collapsed cleaned tree),
  `build_trait38.py` (genus-level trait summary).
- **Inputs**: `trees/crtx_main_tree.treefile`, `data/trait_matrix.tsv`,
  `data/species_ledger.tsv`, `data/cluster_types.tsv`.

## Archiving the raw data (author task)

The raw inputs (≈40 GB, inventoried in `docs/raw_data_inventory.md`)
cannot live in this Git repository. To make the frozen snapshot
itself permanently available:

1. **Bundle** the raw-data directories into a small number of
   compressed archives, one per inventory group, e.g.
   ```
   tar --zstd -cf crtx_raw_screen3_proteomes.tar.zst screen3/work/proteomes screen3/work/combined_proteomes.faa
   tar --zstd -cf crtx_raw_screen5_proteomes.tar.zst screen5/work/proteomes_28211 screen5/work/combined_alpha.faa screen5/work/proteomes_*_sub screen5/work/combined_*.faa
   tar --zstd -cf crtx_raw_screen19_gbff.tar.zst    screen19/work/gbff screen19/work/genomes
   tar --zstd -cf crtx_raw_shared_f2.tar.zst       shared
   sha256sum crtx_raw_*.tar.zst > crtx_raw_checksums.sha256
   ```
2. **Deposit** the bundles and the checksum file in a large-file
   archive — Zenodo accepts deposits up to 50 GB per record and
   issues a DOI. (Uploading requires the author's own account, so
   this step is intentionally left to the author.)
3. **Link** the archive DOI from this repository's README and from
   the manuscript's data-availability statement, so that the chain
   manuscript → this repository (code + derived data) → archive
   (raw snapshot) is complete.

Until the deposit exists, `scripts/refetch_inputs.py` re-downloads
the inputs from NCBI — with the caveat that current NCBI records may
differ in detail from the 2026-12-06 freeze.

## Supplementary (not main-text results)

- **Promoter-motif analyses**: `scripts/screen9/`, `scripts/screen18/`,
  `scripts/screen21/`; results in `results/screen9/`, `results/screen18/`,
  `results/screen21/`. These were downgraded by the authors: they
  support only the Supplementary Material and the Limitations
  section, **not** any main-text claim (see README and
  `docs/methods.md` §9).
- Secondary analyses that feed manuscript-reported results (codon
  usage screen10, structure comparison screen11, ecology screens
  13/22, plasmid attribution screen20, representative/sensitivity
  screen23, C30-context arbitration screen8) are included under
  `scripts/screenN/`. Exploratory steps that feed no manuscript
  number or figure are not part of the public package (see README,
  "Scope of this package").
