#!/usr/bin/env bash
set -o pipefail
source ~/miniconda3/etc/profile.d/conda.sh && conda activate agora
cd "$1"; source clades.env
A=$HOME/Agora/src
REF=ancGenomes/basic-workflow/ancGenome.${NODE_ROOT}.list.bz2
REFG=ancGenes/all/ancGenes.${NODE_ROOT}.list.bz2

echo "### 1. AGORA basic"
python $A/agora-basic.py SpTree/SpTree.nwk "orthologyGroups/orthologyGroups.%s.list.bz2" "data/genes.%s.list" \
  -nbThreads=24 > agora_basic.log 2>&1 || { echo "AGORA basic falló"; exit 1; }

echo "### 2. Ortólogos vs raíz (tsv)"
mkdir -p tsv_orthologues
for f in genes/genes.*.list.bz2; do o=$(basename $f .list.bz2)
  python $A/misc.compareGenomes1.py $f $REF $REFG -mode=printOrthologuesList -minChrSize=50 > tsv_orthologues/${o}_orthologues.tsv
done

echo "### 3. Ortólogos por clado"
clade() { # nombre nodo etiqueta patrones...
  local name=$1 node=$2 lab=$3; shift 3; mkdir -p clade_orthologues/$name
  for p in "$@"; do for f in genes/genes.$p.list.bz2; do [ -f $f ] || continue; o=$(basename $f .list.bz2)
    python $A/misc.compareGenomes.py $f ancGenomes/basic-workflow/ancGenome.$node.list.bz2 ancGenes/all/ancGenes.$node.list.bz2 \
      -mode=printOrthologuesList -minChrSize=50 > clade_orthologues/$name/${o}_vs_$lab.tsv
  done; done; }
clade Laverania $NODE_LAV PFAL 'Pfalciparum*' PpraefalciparumG01 PreichenowiCDC PblacklockiG01 PadleriG01 PbillcollinsiG01 PgaboniSY75
clade Rodent $NODE_ROD PBANKA PbergheiANKA Pchabaudichabaudi PvinckeivinckeiCY Pyoeliiyoelii17X
clade Vivax_Knowlesi $NODE_VIV PKNH 'Pknowlesi*' 'Pvivax*' Pfragile Pinui PcynM PcoatH Pgonderi PmalariaeUG01 Poc221 Pow222 PbrasilianumBolivianI

echo "### 4. Cariotipos (.ps)"
mkdir -p ps-50 ps-20
for f in genes/genes.*.list.bz2; do o=$(basename $f .list.bz2)
  python $A/misc.compareGenomes1.py $f $REF $REFG -mode=drawKaryotype +karyo:roundedChr -minChrSize=50 > ps-50/$o.ps; done
for f in ancGenomes/basic-workflow/ancGenome.N*.list.bz2; do o=$(basename $f .list.bz2)
  python $A/misc.compareGenomes1.py $f $REF $REFG -mode=drawKaryotype +karyo:roundedChr -minChrSize=20 > ps-20/$o.ps; done

echo "### 5. Reordenamientos vs raíz"
OUT=analisis_reordenamientos_N0; mkdir -p $OUT
for g in genes/*.list.bz2 ancGenomes/basic-workflow/*.list.bz2; do b=$(basename $g .list.bz2)
  python $A/mis3.py $g $REF $REFG -minChrSize=50 -mode=identifyRearrangements > $OUT/$b.log 2>&1; done
{ echo -e "Genoma\tFusiones_Fisiones\tTraslocaciones\tInversiones"
  for l in $OUT/*.log; do b=$(basename $l .log)
    fu=$(grep "Fusión/Fisión detectados" $l | awk '{print $NF}'); tr=$(grep "Traslocaciones Intercromosómicas detectadas" $l | awk '{print $NF}'); iv=$(grep "Inversiones detectadas" $l | awk '{print $NF}')
    echo -e "$b\t${fu:-0}\t${tr:-0}\t${iv:-0}"; done; } > $OUT/resumen_final.tsv

echo "### 6. Breakpoints hijo->padre"
mkdir -p breakpoints
while read child parent; do
  if [[ $child =~ ^N ]]; then st=ancGenomes/basic-workflow/ancGenome.$child.list.bz2; og=ancGenes/all/ancGenes.$child.list.bz2
  else st=genes/genes.$child.list.bz2; og=ancGenes/all/ancGenes.$parent.list.bz2; fi
  python $A/misc.compareGenomes.py $st ancGenomes/basic-workflow/ancGenome.$parent.list.bz2 $og -mode=printOrthologousChrom -minChrSize=50 \
    > breakpoints/breakpoints_${child}_vs_${parent}.tsv
done < pairs.txt
echo "### FIN"
