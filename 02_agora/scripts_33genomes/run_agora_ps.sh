#!/usr/bin/env bash
REF_GENOME="ancGenomes/basic-workflow/ancGenome.N0.list.bz2"
REF_GENES="ancGenes/all/ancGenes.N0.list.bz2"
AGORA_SCRIPT="$HOME/Agora/src/misc.compareGenomes1.py"
mkdir -p ps-50 ps-20
for f in genes/genes.*.list.bz2; do
  o=$(basename "$f" .list.bz2); echo "modern: $o"
  $AGORA_SCRIPT "$f" "$REF_GENOME" "$REF_GENES" -mode=drawKaryotype +karyo:roundedChr -minChrSize=50 > ps-50/$o.ps
done
for f in ancGenomes/basic-workflow/ancGenome.N*.list.bz2; do
  o=$(basename "$f" .list.bz2); echo "ancestral: $o"
  $AGORA_SCRIPT "$f" "$REF_GENOME" "$REF_GENES" -mode=drawKaryotype +karyo:roundedChr -minChrSize=20 > ps-20/$o.ps
done
