#!/bin/bash
set -euo pipefail
export PATH=$HOME/miniconda3/envs/synnet_env/bin:$PATH
K=${1:-3}; S=${2:-30}; M=${3:-3}; P=${4:-30}
HERE=$(cd "$(dirname "$0")" && pwd); IN=${IN_DIR:-$HERE/input}; TAG=${TAG:-}
OUT=$HERE/SynNetBuild${TAG}_k${K}s${S}m${M}; mkdir -p $OUT/diamondDB; cd $OUT
mapfile -t SP < <(cut -f1 $IN/species_map.tsv)
echo "[$(date +%T)] especies: ${#SP[@]}  k=$K s=$S m=$M p=$P"
for i in "${SP[@]}"; do [ -f diamondDB/$i.dmnd ] || diamond makedb --in $IN/$i.pep -d diamondDB/$i -p 8 --quiet; done
jobs_list=(); for i in "${SP[@]}"; do for j in "${SP[@]}"; do [ -s ${i}_${j}.done ] || jobs_list+=("$i $j"); done; done
echo "[$(date +%T)] diamond blastp: ${#jobs_list[@]} comparaciones"
[ ${#jobs_list[@]} -gt 0 ] && printf '%s\n' "${jobs_list[@]}" | xargs -P 8 -L 1 bash -c 'diamond blastp -q '$IN'/$0.pep -d diamondDB/$1 -o $0_$1 -p 4 --max-hsps 1 -k '$K' --quiet && echo ok > $0_$1.done' || true
echo "[$(date +%T)] diamond terminado"
for i in "${SP[@]}"; do cp -f ${i}_${i} $i.blast; cp -f $IN/$i.bed $i.gff; done
printf '%s\n' "${SP[@]}" | xargs -P $P -I{} bash -c 'MCScanX {} -s '$S' -m '$M' > {}.mcscanx.log 2>&1'
echo "[$(date +%T)] MCScanX intra terminado"
pairs=(); for a in $(seq 0 $((${#SP[@]}-2))); do for b in $(seq $((a+1)) $((${#SP[@]}-1))); do pairs+=("${SP[a]} ${SP[b]}"); done; done
printf '%s\n' "${pairs[@]}" | xargs -P $P -L 1 bash -c 'i=$0; j=$1; cat ${i}_${j} ${j}_${i} > ${i}_${j}.blast; cat '$IN'/$i.bed '$IN'/$j.bed > ${i}_${j}.gff; MCScanX -a -b 2 ${i}_${j} -s '$S' -m '$M' > ${i}_${j}.mcscanx.log 2>&1'
echo "[$(date +%T)] MCScanX inter terminado"
python3 $HERE/collinearity_to_network.py $OUT SynNet${TAG}-k${K}s${S}m${M}
echo "[$(date +%T)] FIN_SYNNET"
