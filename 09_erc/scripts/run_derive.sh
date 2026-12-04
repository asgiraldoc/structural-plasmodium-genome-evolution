#!/usr/bin/env bash
cd /path/to/home/PfragilePinui/ERC
P=$HOME/.local/share/mamba/envs/ERCnet_env/bin/python3
awk -F'\t' '$4!="-"{print $1, $2}' jobs.tsv | xargs -P 7 -n 2 sh -c '$0 v2/scripts/derive_job.py full_$1 $2 4 || echo "FALLO $2"' $P
echo "[$(date)] DERIVE_DONE"
