# Structural Plasmodium genome evolution

Methods and code for a comparative study of structural genome evolution in *Plasmodium*:
hybrid genome assembly followed by ancestral genome reconstruction, pangenome graphs, synteny,
gene family evolution, gene duplication and evolutionary rate covariation.

This repository documents methods only; results will be reported in the associated publication.

## Focal genomes

The four genomes below were assembled with the same hybrid pipeline ([01_genome_assembly](01_genome_assembly/)).

| Genome | Label in scripts |
|---|---|
| *P. fragile* (Sri Lanka) | `Pfragile` |
| *P. inui shortti* | `Pinui` |
| *P. cynomolgi* Berok | `PcyBerok`, `PcynBerok`, `Pcyn_Berok` |
| *P. coatneyi* Hackeri | `PcoatH`, `Pcoatneyi` |

Comparative analyses use up to 33 genomes (*Plasmodium* spp. plus *Haemoproteus majoris*);
each method uses its own subset. The list is in `05_synnet/metadata/species.tsv`.

## Contents

| Folder | Method | Question addressed |
|---|---|---|
| [01_genome_assembly](01_genome_assembly/) | Hybrid ONT + Illumina pipeline | Genome sequences |
| [02_agora](02_agora/) | AGORA | Ancestral gene order and rearrangements |
| [03_pggb](03_pggb/) | PGGB / ODGI | Chromosome pangenome graphs, centromeres |
| [04_genespace](04_genespace/) | GENESPACE | Synteny constrained orthology, riparian plots |
| [05_synnet](05_synnet/) | SynNet | Synteny networks and microsynteny phylogeny |
| [06_chromsyn](06_chromsyn/) | ChromSyn | Chromosome level synteny |
| [07_cafe5](07_cafe5/) | CAFE5 | Gene family and PIR repertoire evolution |
| [08_dupgen](08_dupgen/) | DupGen_finder | Modes of gene duplication and their functions |
| [09_erc](09_erc/) | ERCnet | Evolutionary rate covariation networks |
| [10_genebridge](10_genebridge/) | GeneBridge | Rooting of orthologous groups |

## Workflow

```mermaid
flowchart LR
  R[ONT + Illumina reads] --> A[Hybrid assembly] --> N[Annotation]
  N --> O[OrthoFinder orthogroups, HOGs, species tree]
  N --> P[PGGB]
  N --> C[ChromSyn]
  N --> S[SynNet]
  N --> D[DupGen_finder]
  O --> AG[AGORA]
  O --> G[GENESPACE]
  O --> CF[CAFE5]
  O --> GB[GeneBridge]
  O --> E[ERCnet]
  D --> E
```

Annotation of *P. fragile* and *P. inui* was done with Companion (v2.2.11), using *P. knowlesi* H and
*P. inui* San Antonio 1 as references, respectively.

## Software

| Tool | Version |
|---|---|
| OrthoFinder | 2.5.5 |
| PGGB / ODGI | 0.7.2 / 0.9.0 |
| MCScanX | 1.0.0 |
| DIAMOND | 2.1.10 / 2.1.11 |
| IQ-TREE | 2.3.3 / 2.4.0 |
| CAFE5 | 5.1.0 |
| tidk | 0.2.65 |
| BUSCO | 5.8.2 (assembly QC) |
| InterProScan | 5.69-101.0 |
| R | 4.4.3 |

## Running the code

These are the scripts as they were run, not a single portable workflow.

- Replace `/path/to/home` with your own paths.
- Raw reads, assemblies, proteomes, alignments, intermediate files and results are not included.
- Full line comments were removed from most analysis scripts (they were written in Spanish);
  each folder README describes the steps. Some log messages, column names and file names are still in Spanish.
