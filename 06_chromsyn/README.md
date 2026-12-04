# ChromSyn: chromosome level synteny

ChromSyn (Edwards et al.) plots synteny between chromosomes using shared single copy BUSCO genes, with
telomeres, assembly gaps and other features. Inputs: BUSCO (plasmodium_odb12), Telociraptor (telomeres
and gaps) and tidk (telomeric repeats).

- `scripts/run_new_genomes.sh`: inputs for new genomes.
- `scripts/runChrSyn_colors_focusP01_border_Berok.sh`: final figure (nuclear chromosomes, *P. vivax* P01 focus).
- `scripts/chromsyn_labels/`: ChromSyn with custom colors and labels (modified third party code).
