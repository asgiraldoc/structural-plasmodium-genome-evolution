# AGORA: ancestral genome reconstruction

AGORA (Muffato et al.) infers the gene content and gene order of ancestral genomes from extant gene orders
and gene orthology. Here, OrthoFinder hierarchical orthogroups and the rooted species tree are the input to
`agora-basic.py`. Extant and ancestral genomes are then compared to count fusions/fissions,
translocations and inversions.

- `scripts_33genomes/`: run with 33 genomes.
- `scripts_paper/`: reusable setup and analysis for alternative species sets.
- `custom_agora_scripts/`: modified comparison scripts, to be placed in `Agora/src/`.
