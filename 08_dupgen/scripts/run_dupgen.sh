#!/bin/bash
export PATH=/path/to/home/DupGen_finder:$PATH
cd /path/to/home/PfragilePinui/DupGen
OUTG=Pgonderi
CONFIGS=("d05_s50:-d 5 -s 50" "d10_s50:-d 10 -s 50" "d15_s50:-d 15 -s 50" "d20_s50:-d 20 -s 50")
for T in Pfragile Pinui PcyBerok PcynM PcoatH PknowlesiA1H1 PknowlesiH PknowlesiMalayanPk1A PvivaxP01 PvivaxPAM PvivaxPw1 PvMHC087 PvSY43 PvSY56; do
  for C in "${CONFIGS[@]}"; do
    name=${C%%:*}; flags=${C#*:}
    R=runs/$T/$name; mkdir -p $R/data; 
    cp prep/$T.gff $R/data/$T.gff
    cp blast/${T}_vs_${T}.blast $R/data/$T.blast
    cat prep/$T.gff prep/$OUTG.gff > $R/data/${T}_$OUTG.gff
    cp blast/${T}_vs_$OUTG.blast $R/data/${T}_$OUTG.blast
    ( cd $R && DupGen_finder.pl -i data -t $T -c $OUTG -o out $flags > dupgen.log 2>&1 )
    echo "$T $name: $(ls $R/out 2>/dev/null | wc -l) files"
  done
done
