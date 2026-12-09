#!/bin/bash
IQ=/home/hatch/tools/iqtree-2.3.6-Linux-intel/bin/iqtree2
cd "$(dirname "$0")"
run() { # name alignment treefile
  $IQ -s "$2" --trees "$3" -m LG+G4 --test 10000 --test-au -nt 2 --prefix "au_$1" -redo > "au_$1.stdout" 2>&1
  echo "done $1"
}
run B_vs_I_onB   crtB_aln118.faa  trees_B_vs_I_onB.txt
run B_vs_I_onI   crtI_aln118.faa  trees_B_vs_I_onI.txt
run B_vs_X_onB   crtB_aln118.faa  trees_B_vs_X_onB.txt
run B_vs_X_onX   crtX_aln118.faa  trees_B_vs_X_onX.txt
run I_vs_X_onI   crtI_aln118.faa  trees_I_vs_X_onI.txt
run I_vs_X_onX   crtX_aln118.faa  trees_I_vs_X_onX.txt
run B_vs_BI_onB  crtB_aln118.faa  trees_B_vs_BI_onB.txt
run B_vs_BI_onBI crtBI_aln118.faa trees_B_vs_BI_onBI.txt
run I_vs_BI_onI  crtI_aln118.faa  trees_I_vs_BI_onI.txt
run I_vs_BI_onBI crtBI_aln118.faa trees_I_vs_BI_onBI.txt
run X_vs_BI_onX  crtX_aln118.faa  trees_X_vs_BI_onX.txt
run X_vs_BI_onBI crtBI_aln118.faa trees_X_vs_BI_onBI.txt
run repro_fwd_onX crtX_aln118.faa trees_repro_fwd_onX.txt
run repro_rev_onBI crtBI_aln118.faa trees_repro_rev_onBI.txt
echo ALL_AU_DONE
