# ERC: evolutionary rate covariation

ERC tests whether the evolutionary rates of two gene families vary together across the branches of a species
tree, which suggests functional association. [ERCnet](https://github.com/EvanForsythe/ERCnet) handles
duplicated families through gene tree / species tree reconciliation and builds networks of covarying families.

- A priori gene lists: DupGen categories (d = 10, s = 50; nuclear genes) per species.
- Two species sets: `sea` (outgroup *P. gonderi*) and `all` (outgroup *P. relictum*).
- Filters: `-p 3`, `-r 10` (sea) or `16` (all), `-l 100`, root node N0; branch-by-branch ERC.
- Alignments, trees and DLCpar reconciliations are computed once on the union of families; per species and category jobs are derived from it.

ERCnet itself is not redistributed: clone it and use the wrappers in `scripts/`.
