# Annotation traps — worked examples

The manuscript's methodological claim is that gene presence/absence
and locus structure must be judged from **profile-HMM scores and
reference-genome coordinates**, never from annotation product names
or from submitter-supplied CDS sets. This document collects the
concrete cases that forced that rule. They are the worked examples
behind the claim; each case names the analysis step (screen) that
documented it.

Three layers of the same failure mode were found, in the order they
were discovered.

## Layer 1 — Product names misidentify the gene (screens 15, 24, 28)

A crtZ copy annotated with a generic product name is invisible to
any product-name-based census.

- **β-cohort false absences (screen15).** *Telluria beijingensis*
  and *Massilia phyllosphaerae* were first reported as lacking crtZ
  entirely. Re-searching the RefSeq proteome of the **same assembly**
  with the crtZ profile HMM recovered crtZ at 310.7 and 296.1 bits
  (calibrated cutoff 150 bits), and DNA-level tBLASTn confirmed a
  single locus in each genome — in both cases at the end of a
  complete carotenoid cluster. The gene had been annotated
  **"sterol desaturase family protein"**. The "absence" was an
  artefact of the product name.
- **Same failure at scale in the γ main set (screens 24, 28).**
  Whenever the HMM-plus-locus evidence disagreed with the earlier
  product-name-based cluster typing, the disagreement was one-sided:
  crtZ copies sitting inside the cluster, annotated "sterol
  desaturase family protein", had been scored as absent from the
  window. *Erwinia pyri*, for example, carries the complete array
  crtE–crtX–crtY–crtI–crtB–crtZ, with the crtZ product name exactly
  as above. crtE copies were missed the same way, annotated e.g.
  "polyprenyl synthetase family protein".

## Layer 2 — The searched proteome is not the assembly's proteome (screen15)

A genome-wide search is only as complete as the protein set fed to
it. In the β-cohort case above, the proteome originally used for the
genome-wide search did **not** match the RefSeq proteome of the same
assembly (protein counts 5,213 / 5,384 in the files used, vs 5,173 /
5,867 in the RefSeq proteomes of the same assemblies) and simply did
not contain the crtZ ORF. A "not found" result therefore said
something about the input file, not about the genome. All final
calls in this package are tied to the representative (RefSeq)
assembly recorded in the ledger.

## Layer 3 — The submitter CDS set lacks the ORF (screens 32, 35)

Even an HMM-plus-locus typing can inherit annotation gaps if its
locus evidence is built from the **submitter's annotated CDS set**.
The window-based re-typing (screen28) still rested on those sets.

- **The "separated" cases that were not separated (screen32).**
  Each of the 16 cases classified as "crtZ separated" was re-checked
  against reference-genome (RefSeq) coordinates. Of the 15 cases
  that could be checked this way, **all 15** had crtZ on the same
  contig as the cluster, adjacent to crtB (13 cases) or crtI
  (2 cases): 13 at 0 bp (overlapping/adjacent) and 2 at ≈870 bp,
  in every case on the opposite strand — which is the standard
  configuration of the carotenoid cluster since Misawa et al.
  (1990), not a separation. The window typing had called them
  separated because the submitter's CDS set for the frozen
  neighbourhood did not contain that reverse-strand crtZ ORF at all,
  although RefSeq annotation of the same assembly does.
- **Whether a case was caught depended on the submitter.**
  In the linked control *Cronobacter malonaticus*, the submitter
  had registered the same ORF as "beta-carotene hydroxylase", so
  the window typing captured it. The typing difference between
  "linked" and "separated" was thus, in these cases, a difference
  in submitter annotation completeness.
- **A complete cluster read as separated (screens 24, 32).**
  *Chthonobacter rhizosphaerae* (the single high-confidence
  α-proteobacterial member of the main set) carries the complete
  array crtE–crtZ–crtB–crtI–crtY–crtX in reference coordinates,
  but had passed through two rounds of typing as a separated or
  partial case because of layers 1 and 3 combined.
- **The one case that remains unverifiable.** The query strain
  *Pseudomonas* sp. Akiakane itself has no genome assembly; on the
  deposited sequences (LC317091 / LC317092) its crtZ lies on a
  separate accession. Its genomic position cannot be verified, so
  the final typing keeps it in a dedicated category
  ("separated on the deposited sequences; genomic position
  unverified") instead of counting it as a separation.

## Consequence for the final typing (screen35)

The final classification therefore uses a single evidence base:
reference-genome (RefSeq) coordinates plus DNA-level confirmation,
with gene identity assigned by profile HMMs. Submitter CDS sets and
product names are not used at any step. Under that typing, no
verified case of a crtZ-only separation from an otherwise complete
cluster remains (see `docs/correction_summary.md`).
