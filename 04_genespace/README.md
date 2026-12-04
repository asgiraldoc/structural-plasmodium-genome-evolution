# GENESPACE: synteny and orthology

GENESPACE combines OrthoFinder orthogroups with MCScanX collinearity to define syntenic orthologs and
pan-gene sets, and draws riparian plots. Run with hierarchical orthogroups, ploidy 1 and *P. vivax* P01
as reference.

- `scripts/run_genespace33.R`: main run.
- `scripts/patch_genespace.R`: fix for a failure when a genome pair has no collinear blocks.
- `scripts/plots33_clado.R`: clade level plots.
