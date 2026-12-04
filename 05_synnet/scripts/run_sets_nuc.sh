#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"; export IN_DIR=$PWD/input_nuc TAG=_nuc
REF=SynNetBuild_nuc_k3s10m5
for set in "3 5 25" "3 10 10"; do read k s m <<< "$set"
  python3 link_diamond.py $REF SynNetBuild_nuc_k${k}s${s}m${m} input_nuc/species_map.tsv
  bash run_build.sh $k $s $m 30
done
bash run_build.sh 6 10 5 30            # k=6: diamond nuevo
for set in "3 5 25" "3 10 10" "6 10 5"; do read k s m <<< "$set"; bash run_downstream_generic.sh $k $s $m & done
wait; echo FIN_SETS
