#!/usr/bin/env bash
ERC=/path/to/home/PfragilePinui/ERC; cd $ERC
P=$HOME/.local/share/mamba/envs/ERCnet_env/bin/python3
clade=$1; thr=$2
v2/scripts/run_union.sh full_$clade $clade $thr > v2/logs/full_$clade.log 2>&1
grep -q UNION_DONE v2/logs/full_$clade.log || { echo "[$(date)] union $clade FALLO"; exit 1; }
echo "[$(date)] union $clade lista; derivando jobs"
awk -F'\t' -v c=$clade '$1==c && $4!="-"{print $2}' jobs.tsv | xargs -P 3 -I{} $P v2/scripts/derive_job.py full_$clade {} 4
echo "[$(date)] FULL_DONE $clade"
