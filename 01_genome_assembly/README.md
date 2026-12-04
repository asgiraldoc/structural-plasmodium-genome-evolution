# Hybrid genome assembly

A Flask web application (`app_assembly.py`, `pipeline/`) that runs a hybrid Oxford Nanopore + Illumina
paired end assembly. Build the environment with `env/setup_env.sh` and start with `run.sh`
(set `SERVER_HOSTNAME` to the address users reach the server at).

| Step | Tool | Purpose |
|---|---|---|
| Read QC | FastQC, seqkit | Read quality and statistics |
| Trimming | fastplong, fastp | Long and short read filtering |
| Host removal | minimap2, Bowtie2, samtools | Remove host reads (e.g. *Macaca mulatta*, GCA_049350105.2) |
| Long read assembly | Flye | Draft assembly |
| Polishing | BWA-MEM2, Pilon | Correction with short reads |
| Hybrid assembly | SPAdes | Short reads + ONT, polished draft as trusted contigs |
| Evaluation | QUAST, BUSCO, MultiQC | Contiguity and completeness |

## Application to the study genomes

The same workflow was applied to *P. fragile* (Sri Lanka), *P. inui shortti*, *P. cynomolgi* Berok and
*P. coatneyi* Hackeri: read QC and trimming, host read removal, Flye assembly, Pilon polishing,
SPAdes hybrid assembly and evaluation. Step parameters are configurable per genome
(see `pipeline/steps.py`).
