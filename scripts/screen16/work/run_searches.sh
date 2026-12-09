#!/bin/bash
HMMSEARCH=/home/hatch/workspace/dragonfly-hgt/screen6/hmmer-install/bin/hmmsearch
BLAST=/home/hatch/workspace/dragonfly-hgt/screen1/ncbi-blast-2.17.0+/bin
PROF=../../screen4/work/profiles
mkdir -p hmm blastout
for faa in genomes/*.faa; do
  label=$(basename "$faa" .faa)
  for g in crtE crtB crtI crtY crtZ; do
    $HMMSEARCH --tblout hmm/${label}_${g}.tbl -E 10 $PROF/$g.hmm "$faa" > /dev/null 2>&1
  done
  $HMMSEARCH --tblout hmm/${label}_P450.tbl -E 10 PF00067.hmm "$faa" > /dev/null 2>&1
  for panel in crtw fni idi_type1; do
    $BLAST/blastp -query ${panel}_panel.faa -db blastdb/${label} -max_target_seqs 5 \
      -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" \
      -out blastout/${label}_${panel}.tsv 2>/dev/null
  done
done
echo SEARCHES-DONE
