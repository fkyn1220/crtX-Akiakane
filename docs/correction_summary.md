# Correction summary — how the cluster typing was revised

Short record of why the cluster classification in this package
differs from the study's earlier internal versions, and which
values are final. The worked examples behind each revision are in
`docs/annotation_trap_examples.md`.

## Three generations of the typing

1. **Product-name based.** Cluster membership was read from the
   annotation (gene symbols and product names) of each genome.
2. **HMM + submitter-CDS loci.** Gene identity was assigned by
   profile-HMM scores, but the locus evidence still came from the
   submitter-annotated CDS sets of the frozen neighbourhood data.
3. **Reference-genome coordinates (final).** Gene identity by
   profile HMMs; locus structure from reference-genome (RefSeq)
   coordinates plus DNA-level (tBLASTn) confirmation only.
   Submitter CDS sets are not used.

Each generation found a systematic error in the previous one (the
three layers of `docs/annotation_trap_examples.md`). **All numbers
in this package — and in the manuscript — are the generation-3
(coordinate-based) values.** Earlier values are not reproduced
here; they survive only in the project's internal records.

## What changed, in summary

- **Linkage became overwhelming.** What first looked like a
  dataset in which crtZ is frequently separated from the cluster
  resolved, step by step, into the opposite picture: in the final
  typing, complete or nearly complete linked clusters account for
  **95.1 %** of the 390 main-set species whose locus structure can
  be resolved from coordinates.
- **Verified crtZ separation went to zero.** No case remains in
  which crtZ alone is separated from an otherwise complete cluster
  and that separation can be verified in reference coordinates.
  The non-linked minority is instead dominated by the mirror-image
  configuration — crtX alone sitting away from an intact pathway
  cluster (the Leclercia pattern). The single unverifiable case,
  the query strain Akiakane (no assembly), is kept in a dedicated
  category and is not counted as a separation.
- **Terminal placement of crtZ was stable.** crtZ sits at a cluster
  terminus in **385/387 (99.5 %)** of linked clusters in the final
  typing — the one headline value that barely moved across all
  revisions, and the exceptions are two derived crtE–crtZ–crtB
  variant arrays.
- **The evolutionary asymmetry strengthened.** Parsimony
  reconstruction of the linkage trait on the final typing needs
  **5 steps** if the ancestor was linked (losses only) versus
  **45 steps** if it was unlinked (gains only), an asymmetry ratio
  of 9.0. Strictly defined separation events (crtZ alone leaving a
  cluster) number **zero**; the five inferred losses are all
  changes at the crtX locus itself. Consistent with the
  sensitivity analyses, the manuscript states this conclusion in
  terms of event counts and frequencies, not as a determination of
  the root state itself.
- **Nothing else moved.** The crtX census (399 confirmed species),
  the pathway census (all 391 evaluable genomes carry
  crtE/B/I/Y/Z), the CrtX phylogeny and SF1, and the
  presence/absence ancestral reconstruction for crtX itself were
  unaffected by the typing revisions.
