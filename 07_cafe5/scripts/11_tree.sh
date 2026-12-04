#!/bin/bash
cd /path/to/home/PfragilePinui/CAFE5/03_arbol
IQ=/path/to/home/miniconda3/envs/phylogenomics/bin/iqtree2
D=../01_orthofinder/Results_Dec02
cp $D/Species_Tree/SpeciesTree_rooted.txt of_topology.nwk
ALN=$D/MultipleSequenceAlignments/SpeciesTreeAlignment.fa
OUT=Pyoeliiyoelii17X,PbergheiANKA,Pchabaudichabaudi,PvinckeivinckeiCY
$IQ -s $ALN -m JTT+F+G4 -te of_topology.nwk -o $OUT --date-root -1 --date-tip 0 -T 24 --prefix dated; echo "DATE_EXIT $?"
$IQ -s $ALN -m JTT+F+G4 -B 1000 -o $OUT -T 8 --prefix control_ML; echo "CONTROL_EXIT $?"
