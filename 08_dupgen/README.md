# DupGen_finder: modes of gene duplication

DupGen_finder (Qiao et al. 2019) classifies duplicate genes using homology and collinearity with an outgroup:
tandem (TD), proximal (PD), transposed (TRD) and dispersed (DSD) duplicates, plus whole genome duplicates.
Settings: DIAMOND `--sensitive`, `DupGen_finder-unique.pl -s 50 -d 10`; sensitivity with d = 5, 15, 20.

**Design:** set A, 14 genomes with *P. gonderi* as outgroup; set B, 31 genomes with *P. relictum* as outgroup.
InterProScan annotation, hypergeometric enrichment per species and mode (BH FDR), Cochran's Q across species,
with and without variant multigene families.

Order: `prep_inputs.py`, `01_dupgen.sh`, `02_stats.py`, `03_figuras.py`, `04_summary_figure.py`.
