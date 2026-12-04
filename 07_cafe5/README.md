# CAFE5: gene family evolution

CAFE5 models gene family gain and loss along a time scaled species tree with a birth-death process,
estimating the rate (lambda) and identifying significant expansions and contractions.

**Question:** do the PIR repertoires of *P. fragile* and *P. inui* reflect two independent reductions?
The data set has 19 genomes (14 nuclear chromosomes).

Steps (`scripts/`, numbered): OrthoFinder; PIR marking (Pfam PF05795, PF06022) and validation against
proteins, DNA and GFF; ultrametric tree (IQ-TREE + LSD2, relative time, root = 1); CAFE5 model fitting
(base and gamma models, with and without a Poisson root distribution, replicate runs);
parsimony reconstruction and figures.
