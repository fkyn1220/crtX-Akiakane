# Data dictionary

All files are UTF-8, tab-separated, with a header row. Empty fields mean
"not present in the source data" — values were never imputed. Japanese
cluster-type names are kept as in the analysis, with English glosses
below.

Cluster-type glossary (final, screen35 typing):
完全クラスター型 = complete cluster · ほぼ完全クラスター型 = nearly
complete · crtX単独型 = crtX alone · 部分クラスター型 = partial ·
判定不能 = undetermined · 検証不能 = unverifiable (no reference
genome) · 登録配列上は分離・ゲノム位置未検証 = separated on the
deposited sequences, genomic position unverified (dedicated
category for the assembly-less query strain). The older label
Akiakane型（crtZ分離） appears only in superseded columns.

## data/species_ledger.tsv — main set, 399 rows

One row per main-set species, keyed by the CrtX protein accession.

| Column | Definition | Source |
|---|---|---|
| species / family / genus | Species name and taxonomy as used in the analysis | screen35 reclassification table |
| taxon_group | Gammaproteobacteria / Alphaproteobacteria | screen19 census |
| crtx_protein_accession | Accession of the representative CrtX sequence | ledger v1.0 |
| crtx_length_aa | Length of that CrtX (aa) | ledger v1.0 |
| crtx_hmm_bits_ledger_v1.0 | crtX HMM score in the original census search (screen3/4). Differs from the screen19 re-verification score in `gene_calls.tsv` because the searched proteome sets differ | ledger v1.0 |
| identity_vs_akiakane | Identity / E-value of the CrtX against the Akiakane query, as recorded at census time | ledger v1.0 |
| assembly_accession | Representative genome assembly (GCF) used for the screen19 census | screen19 |
| assembly_contigs / assembly_n50 | Assembly statistics of that genome | screen19 |
| subfamily_screen6 | SF1 or SF_unassigned (7 *Cronobacter* spp.) | screen6 |
| cluster_type_screen28 | Cluster type of the superseded screen28 round (HMM + submitter-CDS loci). **Not** the final type — the authoritative final typing is `data/cluster_types.tsv` (screen35) | screen28 |
| cluster_type_pre_screen28 | Superseded product-name-based type, kept for audit | screen14 era |
| complete_genome | "yes" for the 46 main-set species whose representative assembly is a complete genome | trait matrix (screen38), cross-checked against screen23 |
| replicon_screen29 | Chromosome / plasmid call where determined (208 of the wider set were assessed; blank = not assessed) | screen20 |
| pathway_class_screen19 | Census verdict for the pathway as a whole (e.g. 経路完備 = pathway complete) | screen19 |

## data/gene_calls.tsv — main set, 399 × 7 = 2,793 rows

Long format: one row per species × gene
(crtE, crtB, crtI, crtY, crtZ, crtX, crtW).

| Column | Definition |
|---|---|
| set / species / crtx_accession | Cohort (main), species, key accession |
| gene | Gene scored |
| call | Final call code: P / PD / D / Dfrag / A / U (see methods §4). For crtX the call is "P" for every row by construction — crtX presence is the inclusion criterion of the main set; the informative values are the score and coordinates |
| hmm_bits | HMM bit score of the best hit in the representative genome (screen19). Empty when the call rests on tblastn only (most D calls), when the gene is absent, or when the species has no assembly |
| hmm_evalue | E-value of that hit, where retained in the sources |
| protein_accession / locus_tag | Protein accession and locus tag of the best hit |
| contig / start / end / strand | Coordinates of the best hit in the representative assembly (1-based, inclusive) |
| evidence_source | Which analysis produced the row's evidence |

Coverage in the main set (of 399 rows per gene): call filled 399/399 for
every gene; bit score filled — crtE 391, crtB 379, crtI 391, crtY 390,
crtZ 389, crtX 391, crtW 391; coordinates filled — crtE/B/I/Y/Z 379–391,
crtX 396, **crtW 0** (see caveats).

### Caveats specific to gene_calls.tsv

1. **The 8 assembly-less species** (Enterobacter sp. C2,
   Enterobacteriaceae bacterium DC260/DC413/DC416, Pantoea sp. C1B1Y,
   *Pseudomonas* sp. Akiakane (query strain), *Pseudomonas* sp.
   ME-P-057, *Pseudomonas* sp. URMO17WK12:I4) have call "A" for every
   gene in the screen19 matrix. Here "A" means **the census could not
   be performed** (no representative genome), not verified absence.
   In the final (screen35) typing, 7 of them are 検証不能
   (unverifiable — no reference genome) and the query strain is in
   the dedicated Akiakane category. Do not use these rows as
   absence evidence.
2. **D / Dfrag calls** rest on tblastn, so `hmm_bits`, `protein_accession`
   and coordinates may be empty even though the gene is present.
3. **crtW**: calls and scores come from a BLASTP panel search
   (main set: P 2, U 2, A 395). Per-hit protein accessions and
   coordinates were not retained in the source files, so those columns
   are empty for all crtW rows.
4. **crtX coordinates** are missing for 3 species with no assembly at
   all (Enterobacter sp. C2 and the two *Pseudomonas* sp. accessions
   UPI002553C297 / UPI0004BA3714).
5. Query strain BBA66854.1 is listed as "Pseudomonas sp." in the
   ledger/screen28 sources and as "Pseudomonas sp. Akiakane" in the
   screen19 matrix. This package follows the ledger name; the strain
   is the same.

## data/cluster_types.tsv — 415 rows (main 399 + β 16)

The final, coordinate-based reclassification table (screen35):
accession, species, set, family, genus, representative assembly
(GCF), the superseded screen28 type, the **final screen35 type**,
core genes in the cluster chain, the crtZ gap (bp) to the nearest
cluster gene, the number of crtZ loci, and a human-readable `basis`
string per row describing the coordinate evidence.

## data/trait_matrix.tsv — 399 rows

The trait matrix behind the summary figures (screen38): per
species — cluster type (short label of the final screen35 type),
per-gene calls for crtE/B/I/Y (P/PD/D), crtZ position
(クラスター内 = linked to the cluster / 別座位 = at a separate
locus / 不明 = unknown), crtW presence, CCO candidate presence,
complete-genome flag, replicon.

## data/beta_cohort.tsv — 16 rows · data/beta_gene_calls.tsv — 112 rows

The β-Proteobacteria additional cohort (Oxalobacteraceae-centred),
kept strictly separate from the main set. All 16 are complete-cluster
type under the final coordinate-based typing (screen35). `beta_gene_calls.tsv` has the same
schema as `gene_calls.tsv`. Note: all β crtE calls are PD (the
γ-calibrated cutoff is not reached — a documented profile bias).

## data/alpha_candidates.tsv — 170 rows

The α-Proteobacteria candidate layer from ledger v1.0
(candidate 127 / to-review 32 / suspected false positive 11),
**excluding** the single confirmed α species (*Chthonobacter
rhizosphaerae*, which is in the main set). These rows were *not*
carried into the main analyses; they are published so the detection
limit in α is auditable.

## data/ledger_v1.0_species_level.tsv — 595 rows

The frozen v1.0 species ledger, verbatim: every species-level crtX
candidate from the census (γ + α), with census score, identity to the
query, screen2-era cluster type and the v1.0 verdict. This is an
early record; cluster types here are superseded by
`data/cluster_types.tsv`.

## data/f3_representatives.tsv · alignments/f3_representatives.faa

The frozen F3 representative CrtX set (9 sequences) used for the
structural comparisons, with the selection rationale per sequence.

## trees/

| File | Content |
|---|---|
| crtx_main_tree.treefile | ML tree of the 399 main-set CrtX sequences (IQ-TREE, LG+G4, UFBoot/SH-aLRT in node labels) |
| host_tree_gtdb_sp_primary.treefile | GTDB r232 host tree pruned to the 191-species primary ASR frame |
| host_tree_gtdb_sp_extended.treefile | Same, extended 250-species frame (screen24) |
| crtx_tree_crtz_trait35.treefile | CrtX tree pruned to the 390 tips used for the crtZ-linkage ASR (final trait) |
| crtB_tree_118.treefile / crtI_tree_118.treefile | Independent ML trees of crtB and crtI on the matched 118 shared taxa (screen31, IQ-TREE, LG+G4, UFBoot/SH-aLRT in node labels) |
| crtBI_tree_118.treefile | ML tree of the concatenated crtB+crtI alignment on the same 118 taxa (screen31); a crtI-leaning compromise, not a neutral cluster summary (see docs/traceability.md row 10) |
| crtz_trait35.tsv | The coordinate-based linkage trait per tip used in that ASR |
| trait_primary.tsv | crtX presence/absence per tip for the primary ASR frame |

## alignments/

| File | Content |
|---|---|
| crtx_main_set.faa | The 399 CrtX sequences, unaligned |
| crtx_main_set_aln.faa | MAFFT alignment (545 columns) |
| crtx_main_set_trim.faa | Trimmed alignment (428 columns) used for the main tree |
| crtBI_aln118.faa / crtX_aln118.faa | The 118-shared-taxon alignments used for the AU tests |
| crtB_aln118.faa / crtI_aln118.faa | The concatenated alignment split by gene (columns 1–392 = crtB, 393–907 = crtI); inputs for the independent crtB and crtI trees (screen31) |
| f3_representatives.faa | F3 representative sequences |

## hmm/

`crtX.hmm` (census profile), `crtE/B/I/Y/Z.hmm` (pathway
profiles, screen4), `cco.hmm` (carotenoid-cleavage-oxygenase family
profile, screen19), `crtW_panel.faa` (the 12 calibrated crtW reference
sequences used for the BLASTP panel, screen15/16), and
`crtB_arb.hmm` / `crtI_arb.hmm` (the screen36 profiles rebuilt from
phylogenetically arbitrated seeds; score-identical to the shipped
crtB/crtI profiles on all validation sets — see traceability row 16).
