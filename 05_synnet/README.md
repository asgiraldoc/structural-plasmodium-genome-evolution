# SynNet: synteny networks

SynNet (Zhao & Schranz) turns pairwise collinear blocks (DIAMOND + MCScanX) into a network whose nodes
are genes and whose edges are syntenic relationships. Infomap clusters the network; the presence/absence
of each cluster per species is a phylogenomic profile, used for a maximum likelihood tree
(IQ-TREE, morphological model with ascertainment bias correction).

Parameter sets are written `k s m` (DIAMOND hits, minimum anchors, maximum gaps): 3/10/5, 3/30/3,
3/5/25, 3/10/10 and 6/10/5, with the main comparisons on the 14 nuclear chromosomes.

Order: `prep_pepbed.py`, `run_nuc_all.sh`, `run_sets_nuc.sh`, `figures_synnet.py`.
Based on [SynNet-Pipeline](https://github.com/zhaotao1987/SynNet-Pipeline).
