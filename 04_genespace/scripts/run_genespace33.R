#!/usr/bin/env Rscript


wd           <- "/path/to/home/PfragilePinui/rGeneSpace/gsWD33"
path2mcscanx <- "/path/to/home/MCScanX/"     # el que tiene MCScanX_h
nCores       <- 16                              # la maquina tiene 32
refGenome    <- "PvivaxP01"                     # referencia para los riparian

ripSubset <- c("PvivaxP01", "PvSY56", "PknowlesiH", "PcynM",
               "PcoatH", "Pgonderi", "Pfragile", "Pinui")

suppressPackageStartupMessages(library(GENESPACE))

source("/path/to/home/PfragilePinui/rGeneSpace/patch_genespace.R")

stopifnot(dir.exists(file.path(wd, "bed")), dir.exists(file.path(wd, "peptide")))

cat("\n#################### 1. init_genespace ####################\n")
gpar <- init_genespace(
  wd           = wd,
  path2mcscanx = path2mcscanx,
  nCores       = nCores,
  ploidy       = 1,        # los ensamblajes son haploides (1 copia por cromosoma)
  useHOGs      = TRUE,     # orthogrupos jerarquicos (recomendado)
  dotplots     = "check")  # omite dotplots con >10k facetas (Poc221/Pow222)

cat("\n#################### 2. run_genespace ####################\n")
out <- run_genespace(gsParam = gpar, overwrite = FALSE)

cat("\n#################### 3. riparian plots ####################\n")
ripDir <- file.path(wd, "riparian")

invisible(plot_riparian(
  gsParam    = out,
  refGenome  = refGenome,
  useRegions = TRUE,
  pdfFile    = file.path(ripDir,
                         sprintf("riparian_all33_ref-%s.pdf", refGenome))))

ripSubset <- intersect(ripSubset, out$genomeIDs)
if (length(ripSubset) >= 2) {
  invisible(plot_riparian(
    gsParam    = out,
    refGenome  = refGenome,
    genomeIDs  = ripSubset,
    useRegions = TRUE,
    useOrder   = TRUE,
    pdfFile    = file.path(ripDir,
                           sprintf("riparian_subset_ref-%s.pdf", refGenome))))
}

cat("\n#################### 4. resumen ####################\n")
cat("genomeIDs (orden del arbol de especies):\n  ",
    paste(out$genomeIDs, collapse = ", "), "\n\n")
cat("Resultados en", wd, ":\n",
    " /results/combBed.txt                        bed combinado + orthogrupos\n",
    " /results/syntenicBlock_coordinates.csv      coordenadas de bloques\n",
    " /results/gsParams.rda                       objeto gsParam (recargable)\n",
    " /syntenicHits/                              hits blast anotados\n",
    " /pangenes/                                  pan-genoma\n",
    " /dotplots/                                  dotplots pareados\n",
    " /riparian/                                  riparian plots\n\n")

sink(file.path(wd, "results", "sessionInfo.txt")); print(sessionInfo()); sink()
cat("LISTO.\n")

