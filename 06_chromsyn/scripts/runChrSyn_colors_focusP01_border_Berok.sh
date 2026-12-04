#!/bin/bash
P=/path/to/home/PfragilePinui/chromsyn_project
cd $P/results
SCRIPT=$P/scripts/chromsyn_labels/chromsyn_colors_border.R
for V in "" _Pkm; do
  ~/miniconda3/envs/r-env/bin/Rscript $SCRIPT basefile=chromsyn_nuclear_colors_focusP01_border_Berok_ygap2_ftsize1.5$V sequences=$P/fofn_short/sequences_nuc_clade$V.fofn ft=$P/fofn_short/features$V.fofn \
    gaps=$P/fofn_short/gaps$V.fofn busco=$P/fofn_short/busco$V.fofn tidk=$P/fofn_short/tidk$V.fofn focus=Pv_P01 orient=focus seqsort=focus ticks=0.1e7 labels=T namesize=0.6 labelsize=0.8 ypad=0.25 \
    ygap=2 pdfwidth=15 pdfheight=9 chromfill=Clade ftsize=1.5 opacity=0.15 > chromsyn_nuclear_colors_focusP01_border_Berok_ygap2_ftsize1.5$V.log 2>&1 &
done
wait; echo FIN_CHROMSYN
