# Methods — thresholds, definitions, provenance

This document records the decision rules behind every value in `data/`,
so that the classification can be re-run and audited. Analysis steps are
referred to by their internal step names (screenN), which also appear in
`MANIFEST.md`.

## 1. Data sources and freeze

- **Population**: NCBI reference genomes, Gammaproteobacteria
  (txid 1236) 3,753 and Alphaproteobacteria (txid 28211) 3,644 —
  7,397 genomes total. Proteomes were retrieved and searched for 7,171
  of them; 226 (γ 6 + α 220) could not be retrieved and are recorded as
  unsearched in the frozen ledger.
- **Freeze**: the species ledger (F1) and the call criteria (F0) were
  frozen on **2026-12-06** as ledger v1.0
  (`data/ledger_v1.0_species_level.tsv`, 595 species-level rows:
  confirmed 399 / candidate 141 / to-review 37 / suspected false
  positive 18).
- **Species-level rule**: a species is positive if crtX is confirmed in
  any of its strains; strain-level presence/absence is kept separately
  in the genome-level ledger (not included in this package).
- **Host phylogeny**: GTDB release **r232**, bac120 species tree.

## 2. crtX census (screen1/3/4/5)

- Profile HMM for crtX (`hmm/crtX.hmm`) built from verified CrtX
  sequences; searched against all retrieved reference proteomes
  (HMMER 3.4).
- Species were graded confirmed / candidate / to-review / suspected
  false positive by score, length and neighbourhood context; borderline
  cases were resolved by re-searching all assemblies of the species.
- The **main set** = the 399 confirmed species (γ 398 + α 1,
  *Chthonobacter rhizosphaerae*).

## 3. Pathway profiles (screen4) and calibration

- Profiles for crtE/B/I/Y/Z (`hmm/crt*.hmm`) were built from verified
  sequences (crtE 130, crtB 32, crtI 179, crtY 189, crtZ 111 sequences).
- Screen4 calibration on crtX-positive genomes: a ≥300-bit cutoff
  reproduced 204/211 known-positive genomes for crtI (score
  distribution bimodal); crtY ≥300 reproduced 198, crtB ≥300
  reproduced 190. "Pathway present" at genome level was defined as
  ≥2 of crtB/crtI/crtY at ≥300 bits (crtE cross-reacts broadly with the
  GGPP-synthase family and crtZ was treated as auxiliary at this stage).

## 4. Genome-level census of the main set (screen19)

Each main-set species was scored against one representative genome
(assembly accessions in `data/species_ledger.tsv`).

- **Cutoffs** (calibrated in screen16): crtE ≥403, crtB ≥500,
  crtI ≥953, crtY ≥410, crtZ ≥150 bits.
- **tblastn follow-up**: every gene negative or below cutoff at protein
  level was re-checked against the assembly DNA (599 species×gene
  reviews). A DNA-level call requires coverage ≥0.7 and identity ≥28 %.
- **Call codes**:
  - `P` — HMM at or above cutoff.
  - `PD` — below cutoff but significant (E ≤ 1e-20) **and** located
    within 20 kb of a confirmed crt locus on the same contig
    ("divergent, locus-supported").
  - `D` — protein-negative but a full-length tblastn hit
    (unannotated ORF etc.).
  - `Dfrag` — confirmed only as a DNA fragment (contig edge).
  - `A` — absent at both protein and DNA level.
  - `U` — borderline, held for review.
- **crtW** was assessed by BLASTP against a calibrated 12-sequence
  panel (`hmm/crtW_panel.faa`, significance ≈ ≥150 bits equivalent),
  with tblastn confirmation of negatives.
- Annotation product names were **not** used for any call (crtZ is
  routinely annotated "sterol desaturase family protein").

## 5. Cluster typing (screen35) — reference-genome coordinates only

Two earlier typings were superseded (see
`docs/correction_summary.md` and `docs/annotation_trap_examples.md`):
a product-name-based typing, and an HMM typing whose locus evidence
still rested on submitter-annotated CDS sets — which in a subset of
genomes lack the reverse-strand crtZ ORF altogether, manufacturing
apparent "separations". The final typing of all 399 main-set species
(+16 β-cohort) uses a single evidence base: **reference-genome
(RefSeq) coordinates plus DNA-level confirmation**, with gene
identity from profile HMMs throughout:

- **Evidence**: the screen19 census products — the arbitrated
  presence calls (§4), the best-hit protein loci in the RefSeq
  representative proteome, all HMM hits ≥150 bits (so that second
  crtZ copies are not missed), and tBLASTn envelopes for genes
  confirmed at DNA level only (D/Dfrag calls).
- **Operational definitions**:
  - *Chain (cluster)* — main loci of crtE/B/I/Y/X joined by
    single-linkage on the same contig with gaps ≤ **T_CHAIN =
    10,000 bp**. The component containing crtX is the crtX cluster.
    (Empirical basis: the largest observed intra-cluster gap is
    2,906 bp; the next value jumps to 194,116 bp.)
  - *Linked* — any crtZ locus on the same contig within
    **T_LINK = 10,000 bp** of the nearest cluster gene. (Linked
    cases measure 0–8,666 bp; the next value is 267,604 bp.) A crtZ
    on the opposite strand is **not** evidence of separation — that
    is the standard configuration.
  - *complete cluster* — core (crtE/B/I/Y in chain) = 4 and linked.
  - *nearly complete* — core = 3 and linked.
  - *separated (crtZ only)* — core ≥3, crtZ present but not linked.
    **Final count: 0** among verifiable cases.
  - *crtX alone* — core = 0 and not linked.
  - *partial* — all remaining resolvable configurations.
  - *undetermined* — loci exist but the assembly is too fragmented
    to resolve the structure (rule: N50 < 10 kb assemblies cannot
    support a type that rests on non-adjacency).
  - *unverifiable* — no reference genome (7 species).
  - *Akiakane dedicated category* — the query strain has no
    assembly; on the deposited sequences its crtZ is on a separate
    accession, but its genomic position is unverifiable, so it is
    not counted as a separation.
  - Circular replicons are handled with wrap-around distances.
- **Sensitivity**: lowering T_LINK to 2,000 bp creates at most 3
  "separated" cases (0.8 %); the conclusions do not depend on the
  threshold choice.

## 6. Phylogeny and subfamilies (screen6)

- 399 CrtX sequences aligned with MAFFT 7.526 (545 columns), trimmed
  to 428 columns by removing columns with a gap fraction above 0.5;
  IQ-TREE 2.3.6, model LG+G4, UFBoot 1000 /
  SH-aLRT 1000; final log-likelihood −75183.53.
- Subfamilies were defined *a priori* as maximal clades with
  UFBoot ≥95, SH-aLRT ≥80 and ≥8 members. Exactly one such clade
  exists: **SF1 (392 members)**; the 7 *Cronobacter* species fall
  outside it (`SF_unassigned` in the ledger).

## 7. Ancestral-state reconstruction (screen7/24/33/35)

- crtX presence/absence: Sankoff parsimony and ML model comparison on
  the GTDB host tree. Primary frame 191 GTDB species (164 positive /
  27 negative); an extended frame (250 species, 34 % negatives,
  screen24) left all conclusions unchanged and strengthened the
  rejection of a gain-only model (ΔAIC 96 → 144). Stochastic mapping
  (ARD): mean gains 4.4, mean losses 12.2. The root state remains
  uncertain (0.16–0.35); claims are stated at family level and below.
- crtZ linkage: parsimony on the CrtX tree pruned to the 390
  trait-bearing tips (screen35, coordinate-based trait): root =
  linked (losses only) **5 steps** vs root = unlinked (gains only)
  **45 steps** (asymmetry ratio 9.0). All most-parsimonious
  reconstructions have zero gains; the 19 non-linked tips are
  explained by 5 loss events, all of them changes at the crtX locus
  itself — strictly defined separation events (crtZ alone leaving a
  cluster) number **0**. Following the screen33 sensitivity
  analyses, conclusions are stated as event counts and frequencies,
  not as a determination of the root state.
- AU tests (IQ-TREE, matched 118 shared taxa; screen31): crtX, crtB
  and crtI have mutually significantly different histories — every
  pair rejects the other's tree in both directions (ΔlogL 210–529).
  crtB and crtI also reject each other (ΔlogL 300.18 / 378.34), so no
  single "cluster tree" exists: the crtB+crtI concatenated tree is a
  crtI-leaning compromise (not rejected on the crtI alignment,
  p-AU = 0.088; rejected on the crtB alignment), and tree comparisons
  in this study are therefore made gene by gene. p-AU point estimates
  vary between runs in the extreme tail, so ΔlogL and the rejection
  conclusions are reported rather than exact p-AU values. Gene-tree reconciliation
  (e.g. GeneRax) was not performed: accession-level species trees
  could be built for only 168/394 sequences, and partial species
  trees did not yield interpretable reconciliations.

## 8. Software

| Tool | Version | Use |
|---|---|---|
| HMMER | 3.4 (Aug 2023) | profile-HMM searches |
| MAFFT | 7.526 | CrtX alignment |
| IQ-TREE | 2.3.6 | ML trees, UFBoot/SH-aLRT, AU test |
| GTDB | r232 | host species tree and taxonomy |
| Python 3 | — | census, typing and ASR scripts in `scripts/` (ASR parsimony is a custom Sankoff implementation, `scripts/screen7/work/asr_lib.py`) |

## 9. Known limitations recorded by the authors

- 8 main-set species have no assembly; genome-level census was
  impossible for them (see data dictionary).
- The α-Proteobacteria profile sensitivity is limited (the
  functionally characterised *Paracoccus haeundaensis* CrtX scores
  298.6 bits and falls in the to-review band); "crtX is almost absent
  from α" is **not** claimed.
- β-cohort crtE calls are all PD: the γ-calibrated 403-bit cutoff is
  not reached, a documented profile bias.
- Promoter-motif analyses (screens 9/18/21) were downgraded to
  supplementary material; the original screen21 result was retracted
  as an artefact of the pre-revision typing.
