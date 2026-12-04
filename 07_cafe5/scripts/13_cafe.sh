#!/bin/bash
cd /path/to/home/PfragilePinui/CAFE5/04_cafe
C=/path/to/home/miniconda3/envs/phylogenomics/bin/cafe5
F=../02_tabla/familias_moderadas.tsv; T=tree_ultrametric.nwk
export OMP_NUM_THREADS=1
$C -i $F -t $T -e -c 24 -o error_model > error_model.log 2>&1; echo "ERROR_EXIT $?"
E=$(ls error_model/Base_error_model.txt) || exit 1
run(){ m=$1; r=$2; case $m in base) a="";; base_p) a="-p";; k2) a="-k 2";; k2_p) a="-k 2 -p";; k3) a="-k 3";; k3_p) a="-k 3 -p";; esac
 /path/to/home/miniconda3/envs/phylogenomics/bin/cafe5 -i ../02_tabla/familias_moderadas.tsv -t tree_ultrametric.nwk -eerror_model/Base_error_model.txt $a -c 1 -o runs/${m}_r$r > runs/${m}_r$r.log 2>&1; echo "$m r$r exit $?"; }
export -f run; mkdir -p runs
for m in base base_p k2 k2_p k3 k3_p; do for r in 1 2 3 4 5; do echo "$m $r"; done; done | xargs -P 24 -L1 bash -c 'run $0 $1'
echo CAFE_DONE
