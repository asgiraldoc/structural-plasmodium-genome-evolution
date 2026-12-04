#!/usr/bin/env bash
source ~/miniconda3/etc/profile.d/conda.sh && conda activate infernal_env
export PATH=/path/to/home/PfragilePinui/chromsyn_project/tools:$PATH
LIN=/path/to/home/PcoatPknow/pangenomes/chromsyn_project/busco/busco_downloads/lineages/plasmodium_odb12
cd /path/to/home/PfragilePinui/chromsyn_project/genomes
for g in Pfragile Pinui; do
  busco -i $g.fasta -o run_$g -m genome -l $LIN --cpu 16 -f
  cp run_$g/run_plasmodium_odb12/full_table.tsv ../busco_runs/$g.busco5.tsv
done
echo FIN_BUSCO
