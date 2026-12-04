#!/usr/bin/env bash
source ~/miniconda3/etc/profile.d/conda.sh
P=/path/to/home/PfragilePinui/chromsyn_project
TELO=/path/to/home/PcoatPknow/pangenomes/chromsyn_project/newRun06072025/chromsyn_project/telociraptor/code/telociraptor.py
LIN=/path/to/home/PcoatPknow/pangenomes/chromsyn_project/busco/busco_downloads/lineages/plasmodium_odb12
cd $P/genomes
for g in Pfragile Pinui; do
  echo "== $g telociraptor"; conda activate base
  python $TELO seqin=$g.fasta basefile=../telociraptor_results/$g i=-1 tweak=F telonull=T
  echo "== $g tidk"; conda activate pggb_env
  tidk find -c Haemosporida -w 2000 -d ../tidk_results -o $g $g.fasta
  cp ../tidk_results/${g}_telomeric_repeat_windows.tsv ../tidk_results/$g.tidk.csv
  echo "== $g busco"; conda activate genomeasm_busco
  busco -i $g.fasta -o run_$g -m genome -l $LIN --cpu 8 -f
  cp run_$g/run_plasmodium_odb12/full_table.tsv ../busco_runs/$g.busco5.tsv
done
echo FIN_NEW
