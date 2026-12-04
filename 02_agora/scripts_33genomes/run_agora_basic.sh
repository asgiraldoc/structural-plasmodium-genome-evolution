#!/usr/bin/env bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate agora
cd "$(dirname "$0")"
python ~/Agora/src/agora-basic.py SpTree/SpTree.nwk \
  "orthologyGroups/orthologyGroups.%s.list.bz2" "data/genes.%s.list" \
  -nbThreads=24 > agora_basic.log 2>&1
