# MANIFEST — reproducibility package contents

Public layer only (see README, "Scope of this package"): the final
data, the scripts of the steps that generate the manuscript's
numbers and figures, and the documentation needed to re-derive and
audit them. Internal working records (audit documents, exploratory
steps, intermediate per-step files) are retained by the author and
are not part of this package.

## data/

| File | Rows | Source | Role |
|---|---|---|---|
| ledger_v1.0_species_level.tsv | 595 | screen3/4/5, frozen v1.0 | Species-level crtX census ledger |
| ledger_v1.0_genome_level.tsv | 7,397 | screen3/4, frozen v1.0 | Genome-level census ledger |
| species_ledger.tsv | 399 | integrated (ledger v1.0, screen6, screen19) | Main-set species ledger (taxonomy, SF, assembly). Its screen28-era type column is superseded by `cluster_types.tsv` |
| gene_calls.tsv | 2,793 | screen19 | Per-gene calls with HMM scores and coordinates (399 × 7 genes) |
| cluster_types.tsv | 415 | screen35 (verbatim) | Final coordinate-based cluster typing, previous → final type with per-row basis |
| trait_matrix.tsv | 399 | screen38 (from screen35 typing + screen19 census) | Trait matrix behind the figures |
| f3_representatives.tsv | 9 | screen6 | F3 representative CrtX set |
| beta_cohort.tsv / beta_gene_calls.tsv | 16 / 112 | screen5 + screen19 | β-cohort layer, kept separate from the main set |
| alpha_candidates.tsv | 170 | ledger v1.0 | α candidate layer (detection-limit audit) |

## hmm/

Profile HMMs used for the searches (crtX, crtE/B/I/Y/Z, cco), the
calibrated crtW BLAST panel (`crtW_panel.faa`), and the screen36
arbitrated-seed rebuilds (`crtB_arb.hmm`, `crtI_arb.hmm`;
score-identical to the shipped profiles). The crtX seed set is also
included: `crtX_seed.faa` (the 111 seed sequences) and
`crtX_seed_aln.faa` (the seed alignment from which `crtX.hmm` was
built with hmmbuild, HMMER 3.4).

## alignments/

CrtX sequence set and alignments (raw / MAFFT / trimmed), the two
118-taxon AU-test alignments, F3 representative sequences.

## trees/

| File | Source | Role |
|---|---|---|
| crtx_main_tree.treefile | screen6 | CrtX main tree (399 tips, LG+G4) |
| host_tree_gtdb_sp_primary.treefile | GTDB r232 | Host tree, primary ASR frame (191 species) |
| host_tree_gtdb_sp_extended.treefile | GTDB r232 / screen24 | Host tree, extended frame (250 species) |
| trait_primary.tsv | screen7 | crtX presence trait for the primary frame |
| crtx_tree_crtz_trait35.treefile | screen35 | CrtX tree pruned to the 390 trait-bearing tips |
| crtz_trait35.tsv | screen35 | Final coordinate-based linkage trait |
| crtB_tree_118.treefile / crtI_tree_118.treefile | screen31 | Independent crtB and crtI ML trees (matched 118 taxa) |
| crtBI_tree_118.treefile | screen31 | Concatenated crtB+crtI ML tree (matched 118 taxa) |

## scripts/

`refetch_inputs.py` (re-download of inputs from the frozen
accession lists) plus, under `scripts/screenN/work/`, the scripts
of the steps in the final generation path:

| Step | Role in the final form |
|---|---|
| screen3, screen4, screen5 | crtX census and ledger consolidation (γ, α, β pre-screen) |
| screen6 | CrtX phylogeny, subfamilies, F3 representatives |
| screen7, screen24 | ASR library, primary/extended frames, AU tests |
| screen8 | C30-context arbitration (dataset boundary) |
| screen9, screen18, screen21 | Promoter-motif analyses (downgraded; supplementary / Limitations) |
| screen10, screen11 | Codon-usage and structure comparisons |
| screen13, screen22 | Ecology / isolation-source analyses |
| screen15, screen16 | Annotation-trap first sighting; cutoff calibration |
| screen19 | Pathway-gene census of the main set |
| screen20 | Plasmid/chromosome attribution |
| screen23 | Genus representatives and complete-genome sensitivity set |
| screen30 | HMM threshold validation |
| screen31 | Independent crtB/crtI trees and matched-taxon AU tests |
| screen32 | Coordinate audit of the "separated" crtZ cases |
| screen33 | ASR sensitivity analyses |
| screen35 | Final coordinate-based typing and linkage ASR |
| screen36 | crtB/crtI profile rebuild from arbitrated seeds (validation) |
| screen38 | Figure generation (all five figures) and trait-table build |

## results/

Frozen outputs of the steps whose results the manuscript reports:
screen9 / screen18 / screen21 (promoter analyses: summaries and
result tables), screen30 (threshold validation), screen31 (AU-test
results: summary, au_results.tsv, split-conflict tables), screen32 (per-case coordinate audit), screen33 (ASR
sensitivity), screen35 (final typing outputs: summary,
terminal-position counts, linkage ASR), screen36 (profile-rebuild
validation).

## docs/

| File | Role |
|---|---|
| methods.md | Thresholds and calibration, operational definitions, software, provenance |
| data_dictionary.md | Column definitions and caveats for every data file |
| traceability.md | Every headline number and figure → generating script, inputs, frozen output |
| annotation_trap_examples.md | Worked examples of the three annotation traps (methodological evidence) |
| correction_summary.md | How the cluster typing was revised; which values are final |
| raw_data_inventory.md | Inventory of the raw sequence data (not redistributed) and its archiving route |

## Root files

`README.md` (overview and scope), `REPRODUCE.md` (step-by-step
re-run guide), `environment.yml` (software versions),
`LICENSE.md` (data CC BY 4.0 / code MIT / HMM CC BY 4.0),
`checksums.sha256` (SHA-256 of every file; regenerated at release
finalisation).
