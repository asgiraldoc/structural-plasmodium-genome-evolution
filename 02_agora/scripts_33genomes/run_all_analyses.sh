#!/usr/bin/env bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate agora
cd "$(dirname "$0")"
mkdir -p tsv_orthologues && ./run_agora_tsv.sh && mv genes.*_orthologues.tsv tsv_orthologues/
./run_agora_clado_tsv.sh
./run_agora_ps.sh
./countingRearrengements.sh
