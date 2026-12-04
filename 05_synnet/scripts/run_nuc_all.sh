#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"; export IN_DIR=$PWD/input_nuc TAG=_nuc
bash run_build.sh 3 10 5 30
python3 - <<'PY'
import os
A='SynNetBuild_nuc_k3s10m5'; B='SynNetBuild_nuc_k3s30m3'; os.makedirs(B+'/diamondDB',exist_ok=True)
for f in os.listdir(A+'/diamondDB'):
    if not os.path.exists(B+'/diamondDB/'+f): os.link(A+'/diamondDB/'+f,B+'/diamondDB/'+f)
sp=[l.split('\t')[0] for l in open('input_nuc/species_map.tsv')]
for i in sp:
    for j in sp:
        for e in ('','.done'):
            s='%s/%s_%s%s'%(A,i,j,e); d='%s/%s_%s%s'%(B,i,j,e)
            if os.path.exists(s) and not os.path.exists(d): os.link(s,d)
PY
bash run_build.sh 3 30 3 30
bash run_downstream_generic.sh 3 10 5 &
bash run_downstream_generic.sh 3 30 3 &
wait; echo FIN_NUC_ALL
