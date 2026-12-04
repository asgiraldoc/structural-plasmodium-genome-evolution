#!/bin/bash
set -euo pipefail
K=${1:-3}; S=${2:-10}; M=${3:-5}; TAG=${TAG:-}
HERE=$(cd "$(dirname "$0")" && pwd); IN=${IN_DIR:-$HERE/input}
B=$HERE/SynNetBuild${TAG}_k${K}s${S}m${M}; N=SynNet${TAG}-k${K}s${S}m${M}; cd $B
awk '{print $3,$4}' $N > ${N}_2cols
echo "[$(date +%T)] aristas: $(wc -l < ${N}_2cols)"
~/miniconda3/envs/r-env/bin/Rscript $HERE/infomap_cluster.r ${N}_2cols ${N}_2cols_infoclusters 2>&1 | grep -v -E 'deprecated|Please use|Warning message'
python3 $HERE/profile_to_phylip.py ${N}_2cols_infoclusters $IN/species_map.tsv ${N}_profile 2
mkdir -p iqtree && cp ${N}_profile.phy iqtree/profile.phy && cd iqtree
~/miniconda3/envs/synnet_env/bin/iqtree2 -s profile.phy -st MORPH -m MFP+ASC -B 1000 --alrt 1000 -T 20 -o Hmajoris --prefix synnet${TAG}_k${K}s${S}m${M} > iqtree_stdout.log 2>&1
echo "[$(date +%T)] FIN_IQTREE"
