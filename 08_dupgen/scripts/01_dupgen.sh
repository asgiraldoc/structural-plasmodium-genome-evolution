#!/bin/bash
export PATH=/path/to/home/DupGen_finder:$PATH
D=/path/to/home/OrthoFinder_source/scripts_of/bin/diamond
cd /path/to/home/PfragilePinui/DupGen; P=$PWD/prep; W=$PWD/analysis; B=$W/diamond; mkdir -p $B
SEA="Pfragile PcoatH PknowlesiA1H1 PknowlesiH PknowlesiMalayanPk1A PcynM PcyBerok Pinui PvSY43 PvSY56 PvMHC087 PvivaxPAM PvivaxPw1 PvivaxP01"
ALL=$(ls $P/*.pep | xargs -n1 basename | sed 's/.pep//' | grep -v -e '^Hmajoris$' -e '^PrelictumSGS1like$')
for s in $ALL PrelictumSGS1like; do $D makedb --in $P/$s.pep -d $B/$s --quiet; done
aln(){ [ -s $B/$1_vs_$2.blast ] && return; $D blastp -q $P/$1.pep -d $B/$2 -o $B/$1_vs_$2.tmp --outfmt 6 --sensitive --max-target-seqs 5 --evalue 1e-10 -p 8 --quiet && mv $B/$1_vs_$2.tmp $B/$1_vs_$2.blast; }
export -f aln; export B P D
{ for t in $ALL; do echo "$t $t"; echo "$t PrelictumSGS1like"; done; for t in $SEA; do echo "$t Pgonderi"; done; } | xargs -P 4 -L1 bash -c 'aln $0 $1'
dg(){ set=$1; T=$2; O=$3; d=$4; R=$W/$set/$T/d$d; rm -rf $R; mkdir -p $R/data
 cp $P/$T.gff $R/data/$T.gff; cp $B/${T}_vs_$T.blast $R/data/$T.blast
 cat $P/$T.gff $P/$O.gff > $R/data/${T}_$O.gff; cp $B/${T}_vs_$O.blast $R/data/${T}_$O.blast
 ( cd $R && DupGen_finder-unique.pl -i data -t $T -c $O -o out -d $d -s 50 > dupgen.log 2>&1 ) || echo FAIL $set $T $d; }
export -f dg; export W
{ for d in 5 10 15 20; do for t in $SEA; do echo "A $t Pgonderi $d"; done; for t in $ALL; do echo "B $t PrelictumSGS1like $d"; done; done; } | xargs -P 12 -L1 bash -c 'dg $0 $1 $2 $3'
echo PIPELINE_DONE
