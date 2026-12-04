# PGGB: pangenome graphs

The PanGenome Graph Builder produces reference free variation graphs from all-versus-all alignment
(wfmash), graph induction (seqwish) and graph smoothing (smoothxg). One graph was built per nuclear
chromosome (1-14) with 12 haplotypes: `-n 12 -p 85 -s 5000 -S`.

1. `scripts/build_chr.py`: per chromosome FASTA files with PanSN names.
2. `scripts/run_pggb.sh`: graph construction.
3. `scripts/extractCentromeres.sh`: ODGI extraction of centromeric subgraphs, with length and GC content.
