# Bacterial crtX reproducibility package

Data and code to reproduce the comparative-genomics analysis of **crtX**
(zeaxanthin glucosyltransferase) distribution and evolution in
Proteobacteria, accompanying a manuscript in preparation by
**Yuki Fukaya** (independent researcher).

Starting point of the study is *Pseudomonas* sp. Akiakane, a carotenoid
producer isolated from dragonfly excrement (Fukaya et al. 2018,
*Biosci Biotechnol Biochem* 82:1043–1052), whose crt cluster has the
unusual feature that **crtZ lies outside the cluster**. This package lets
any third party re-derive every gene call, cluster classification and
phylogenetic result in the manuscript from the frozen inputs.

## Headline numbers (all re-derivable from this package)

- Census: 7,397 NCBI reference genomes (γ-Proteobacteria 3,753 +
  α-Proteobacteria 3,644; 7,171 actually searched), frozen 2026-12-06.
- Main set: **399 species** with a high-confidence crtX (γ 398 + α 1).
- Cluster types (final, coordinate-based, screen35): complete
  cluster 368, nearly complete 3, partial 3, crtX-alone 16,
  undetermined 1, unverifiable 7, and 1 dedicated category (the
  assembly-less query strain). Linked types total 371 of the 390
  coordinate-resolvable species (95.1 %); a verified crtZ-only
  separation occurs **0** times.
- crtZ sits at a cluster terminus in 385/387 linked clusters (99.5 %).
- Ancestral-state reconstruction favours a linked ancestral state
  (parsimony 5 vs 45 steps) and differential loss over repeated gain
  for crtX itself.

## Layout

| Path | Contents |
|---|---|
| `data/` | Species ledger, per-gene calls with HMM scores and coordinates, cluster-type reclassification, trait matrix, β-cohort and α-candidate layers, frozen v1.0 ledgers (species level **and** genome level, 7,397 rows) |
| `hmm/` | Profile HMMs used for the searches (crtX, crtE/B/I/Y/Z, cco) and the calibrated crtW BLAST panel |
| `alignments/` | CrtX sequence sets and alignments (raw, MAFFT, trimmed), AU-test alignments, F3 representative sequences |
| `trees/` | CrtX main tree, GTDB host trees, crtZ-linkage ASR tree and trait files, AU-test trees (crtB / crtI / concatenated, 118 taxa) |
| `scripts/` | The analysis scripts of the steps that generate the manuscript's numbers and figures, organised by step under `scripts/screenN/` — including the figure-generation scripts (screen38) and the promoter analyses (screens 9/18/21) — plus `refetch_inputs.py` for re-downloading the inputs |
| `results/` | Frozen outputs for the steps whose results the manuscript reports: the validation and sensitivity screens (30–33), the coordinate-based typing (screen35), the profile-rebuild validation (screen36), and the promoter analyses (screens 9/18/21) |
| `docs/annotation_trap_examples.md` | Worked examples of the three annotation traps behind the methodological claim (HMM + coordinate-based calls) |
| `docs/correction_summary.md` | Short summary of how the cluster typing was revised and which values are final |
| `REPRODUCE.md` | Step-by-step instructions to re-run the whole study from raw downloads, with commands |
| `environment.yml` | Software environment specification (tool and library versions) |
| `docs/methods.md` | Thresholds and their calibration, operational definitions, software versions, data provenance |
| `docs/data_dictionary.md` | Column-by-column definitions and known caveats for every data file |
| `docs/traceability.md` | Every headline number and figure mapped to the script and inputs that generated it |
| `MANIFEST.md` | Every file, its source analysis step, and its role |
| `checksums.sha256` | SHA-256 of every file in the package |

## Scope of this package

The package is deliberately two-tiered. **Included** is everything
needed to reproduce and verify the study in its final form: the
frozen final data, the scripts of every step that generates a
manuscript number or figure (see `docs/traceability.md`), the
reproduction guide, the worked examples of the annotation traps
behind the methodological claim (`docs/annotation_trap_examples.md`),
and a short summary of the corrections the typing went through
(`docs/correction_summary.md`). **Not included** are the project's
internal working records: the external-audit documents and response
plans, the author's running consideration list, exploratory
analyses that feed no manuscript result, and the mass of
intermediate per-step files. Those are retained in full by the
author but are not part of the public record. The raw sequence data
are likewise not redistributed (too large for GitHub; inventoried
in `docs/raw_data_inventory.md`, with an archiving procedure in
`REPRODUCE.md`), and Python virtual environments / byte-compiled
caches are excluded as third-party code (specified in
`environment.yml`). Nothing in the package states the concrete
content of the author's unpublished hypotheses for a future paper.
This repository is prepared for release simultaneously with the
bioRxiv preprint of the manuscript.

In particular, the promoter-motif analyses
(screens 9/18/21, in `scripts/screen9/`, `scripts/screen18/`,
`scripts/screen21/` and `results/screen9/`, `results/screen18/`,
`results/screen21/`) were **downgraded by the authors** — they
correspond to the Supplementary Material and the Limitations
section, not to any main-text result — and are included as part of
that final form, with their downgraded status stated in place.

## Raw data

The raw proteomes and genome records (~40 GB) are not redistributed
here. They can be re-downloaded from NCBI with
`scripts/refetch_inputs.py`, which uses the accession lists frozen
in `data/` (freeze date 2026-12-06); see `REPRODUCE.md` Step 1.
Note that NCBI records change over time, so a re-download may differ
in detail from the frozen snapshot. The full inventory of the raw
data (what exists, where, and how large) is in
`docs/raw_data_inventory.md`, and the procedure for depositing the
frozen snapshot in a large-file archive such as Zenodo (which
issues a DOI) is in `REPRODUCE.md`, section "Archiving the raw
data". The frozen derived data in this repository are the
authoritative record of the published analysis.

## Reproduction workflow

1. **Census** — search reference-genome proteomes with `hmm/crtX.hmm`
   (HMMER 3.4); apply the ledger criteria of `docs/methods.md` to obtain
   the 399-species main set (`data/ledger_v1.0_species_level.tsv` is the
   frozen result).
2. **Pathway census** — for each main-set species, score crtE/B/I/Y/Z/W
   against a representative genome (`scripts/screen19/work/run_searches.py`,
   `scripts/screen19/work/finalize.py`); calls and scores land in `data/gene_calls.tsv`.
3. **Cluster typing** — derive locus structure from reference-genome
   coordinates plus DNA-level confirmation (never from annotation
   product names or submitter CDS sets) and classify with the
   operational definitions in `docs/methods.md`
   (`scripts/screen35/work/extract_loci.py`, `classify35.py`, `analyze35.py`);
   result: `data/cluster_types.tsv`.
4. **Phylogeny** — align the 399 CrtX sequences (MAFFT), trim, and run
   IQ-TREE (LG+G4, UFBoot 1000 / SH-aLRT 1000)
   (`scripts/screen6/work/run_screen6_*.py`); result: `trees/crtx_main_tree.treefile`.
5. **Ancestral-state reconstruction** — Sankoff parsimony and ML model
   comparison on the GTDB host tree (`scripts/screen7/work/asr_lib.py`,
   `scripts/screen7/work/run_asr.py`) and on the CrtX tree for the crtZ-linkage
   trait (`scripts/screen35/work/run_asr35.py` with `trees/crtz_trait35.tsv`).

## Caveats a re-user should know

- Gene presence/absence was **never** decided from annotation product
  names, and locus structure never from submitter CDS sets. Three
  layers of annotation traps were found and corrected before the
  typing stabilised; see `docs/annotation_trap_examples.md` for the
  worked examples and `docs/correction_summary.md` for how the
  headline values changed.
- 8 of the 399 species have no assembly and could not be censused at
  genome level; their rows are flagged in the data dictionary.
- Absence claims in the manuscript are restricted to species verified
  at genome/DNA level, per the policy documented in `docs/methods.md`.

## Citation

Manuscript in preparation. Please cite this repository together with:
Fukaya Y, et al. (2018) *Biosci Biotechnol Biochem* 82(6):1043–1052
(the Akiakane strain study).

## Licence

Licence terms as decided by the author:

- Data (`data/`, `alignments/`, `trees/`, `results/`): CC BY 4.0
- Code (`scripts/`): MIT
- HMM profiles (`hmm/`): CC BY 4.0

See `LICENSE.md`.
