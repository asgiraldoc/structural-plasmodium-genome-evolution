#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); B=$HERE/SynNetBuild_k3s10m5; N=SynNet-k3s10m5
cd $B
awk '{print $3,$4}' $N > ${N}_2cols
echo "[$(date +%T)] aristas: $(wc -l < ${N}_2cols)"
~/miniconda3/envs/r-env/bin/Rscript $HERE/infomap_cluster.r ${N}_2cols ${N}_2cols_infoclusters
echo "[$(date +%T)] infomap terminado"
python3 $HERE/profile_to_phylip.py ${N}_2cols_infoclusters $HERE/species_map.tsv ${N}_profile 2
mkdir -p iqtree && cp ${N}_profile.phy iqtree/profile.phy && cd iqtree
~/miniconda3/envs/synnet_env/bin/iqtree2 -s profile.phy -st MORPH -m MFP+ASC -B 1000 --alrt 1000 -T 20 -o Hmajoris --prefix synnet_k3s10m5
echo "[$(date +%T)] FIN_IQTREE"
