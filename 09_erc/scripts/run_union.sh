#!/usr/bin/env bash
set -eo pipefail
ERC=/path/to/home/PfragilePinui/ERC; M=$HOME/.local/share/mamba/envs
name=$1; clade=$2; thr=$3
minr=10; [ $clade = all ] && minr=16
W=$ERC/v2/union/$name; cd $W
cp $ERC/*.py $ERC/*.R . ; rm -f gen_jobs.py
cp $ERC/maps_$clade.csv Species_mapping.csv
export PATH=$M/ERCnet_env/bin:$PATH
echo "[$(date)] Phylogenomics"
./Phylogenomics.py -j union -o $W/OFview/ -p 3 -r $minr -l 100 -s -n 0 -m $thr < /dev/null
n=$(ls OUT_union/DLCpar/*_NODES_BL.txt 2>/dev/null | wc -l)
[ $n -gt 0 ] || { echo "ERROR: Phylogenomics no genero arboles"; exit 1; }
echo "[$(date)] DLCpar ($n familias)"
( export PATH=$M/dlcpar_py27/bin:$PATH; ./GTST_reconciliation.py -j union < /dev/null )
r=$(ls OUT_union/DLCpar/*.dlcpar.locus.recon | wc -l)
echo "familias=$n reconciliadas=$r"
[ $r -eq $n ] || echo "AVISO: faltan $((n-r)) reconciliaciones"
echo "[$(date)] UNION_DONE"
