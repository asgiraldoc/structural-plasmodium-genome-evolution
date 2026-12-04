#!/bin/bash
export PATH=/path/to/home/miniconda3/envs/phylogenomics/bin:$PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd /path/to/home/PfragilePinui/CAFE5
ulimit -n 100000 2>/dev/null || ulimit -n $(ulimit -Hn)
orthofinder -f proteomes -t 32 -a 8 -M msa -S diamond -A mafft -T fasttree -o "$PWD/01_orthofinder"
echo "OF_EXIT $?"
