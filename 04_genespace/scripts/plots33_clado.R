#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(GENESPACE)
  library(ggplot2)
  library(data.table)
})

options(datatable.keepLeadingZeros = TRUE)

wd <- "/path/to/home/PfragilePinui/rGeneSpace/gsWD33"

load(file.path(wd, "results", "gsParams.rda"), verbose = TRUE)

ripDir <- file.path(wd, "riparian")          # where the _phasedBlks.csv live

ripOut <- file.path(wd, "riparian_clado")
dir.create(ripOut, showWarnings = FALSE)

RECALC <- FALSE

SKIP <- c()            # e.g. c("Hmajoris") to drop the outgroup

CLADES <- list(
  Hmajoris     = c("Hmajoris"),
  Prelictum    = c("PrelictumSGS1like"),
  Laverania    = c("Pfalciparum7G8", "Pfalciparum3D7", "PpraefalciparumG01",
                   "PreichenowiCDC", "PbillcollinsiG01", "PblacklockiG01",
                   "PgaboniSY75", "PadleriG01"),
  rodents      = c("Pyoeliiyoelii17X", "PbergheiANKA", "Pchabaudichabaudi",
                   "PvinckeivinckeiCY"),
  Pmal_ovales  = c("PbrasilianumBolivianI", "PmalariaeUG01", "Pow222", "Poc221"),
  Pgonderi     = c("Pgonderi"),
  Pfragile     = c("Pfragile"),
  Pcoatneyi    = c("PcoatH"),
  Pknowlesi    = c("PknowlesiH", "PknowlesiA1H1", "PknowlesiMalayanPk1A"),
  Pcynomolgi   = c("PcynM", "PcynBerok"),
  Pinui        = c("Pinui"),
  Pvivax_like  = c("PvSY56", "PvSY43"),
  Pvivax       = c("PvivaxP01", "PvivaxPAM", "PvivaxPw1", "PvMHC087"))
CLADE_OF <- rep(names(CLADES), lengths(CLADES)); names(CLADE_OF) <- unlist(CLADES)
stopifnot(setequal(names(CLADE_OF), gsParam$genomeIDs), !anyDuplicated(names(CLADE_OF)))
k <- names(CLADES) != "Pmal_ovales"
CLADES[k] <- lapply(CLADES[k], function(g) intersect(gsParam$genomeIDs, g))
CLADE_ORDER <- unlist(CLADES, use.names = FALSE)
GIDS <- setdiff(CLADE_ORDER, SKIP)
if (length(SKIP))
  cat("Skipping:", paste(SKIP, collapse = ", "),
      "->", length(GIDS), "genomes\n")


BG <- "white"          # "white" or "transparent"

light_theme <- theme(
  panel.background = element_rect(fill = if (BG == "white") "white" else NA,
                                  colour = NA),
  plot.background  = element_rect(fill = if (BG == "white") "white" else NA,
                                  colour = NA),
  axis.text.y      = element_text(colour = "black"),
  axis.title.x     = element_text(colour = "black"))

COSM <- list(
  chrFill        = "grey95",   # chromosome fill
  chrBorderCol   = "grey30",   # border + scale-bar text
  braidAlpha     = 0.6,        # worth raising on white (default .5)
  minChrLen2plot = 50,         # in gene rank, since useOrder = TRUE
  addThemes      = light_theme)

PNG <- TRUE            # besides the PDF, write a 300 dpi PNG (handy for slides)

rip <- function(name, ..., height = NULL, width = 8, png = PNG) {
  dots <- list(...)
  args <- utils::modifyList(COSM, dots)

  if (isFALSE(dots$useOrder) && is.null(dots$minChrLen2plot))
    args$minChrLen2plot <- 1e5

  if (is.null(dots$genomeIDs)) args$genomeIDs <- GIDS

  if (!is.null(args$refGenome) && !args$refGenome %in% args$genomeIDs) {
    message("-- skipped ", name, ": reference '", args$refGenome,
            "' is not in genomeIDs (did you skip it?)")
    return(invisible(NULL))
  }

  args$gsParam <- gsParam
  args$pdfFile <- NULL

  pdf(NULL)                                   # null device
  res <- try(do.call(plot_riparian, args), silent = FALSE)
  dev.off()
  if (inherits(res, "try-error")) {
    message("!! failed: ", name)
    return(invisible(NULL))
  }

  p <- res$plotData$ggplotObj
  gids <- if (!is.null(args$genomeIDs)) args$genomeIDs else gsParam$genomeIDs
  if (is.null(height)) height <- max(3, sqrt(length(gids)) * 2)

  ggsave(file.path(ripOut, paste0(name, ".pdf")), p,
         width = width, height = height, device = cairo_pdf, bg = BG)
  if (png)
    ggsave(file.path(ripOut, paste0(name, ".png")), p,
           width = width, height = height, dpi = 300, bg = BG)

  cat("  ->", name, "\n")
  invisible(res)
}

rip_filtered <- function(name, refGenome,
                         minGenes = NULL,     # e.g. 20
                         minKb    = NULL,     # e.g. 100
                         ...) {
  bf <- file.path(ripDir, sprintf("%s_phasedBlks.csv", refGenome))

  if (!file.exists(bf)) {
    pdf(NULL)
    plot_riparian(gsParam = gsParam, refGenome = refGenome,
                  forceRecalcBlocks = TRUE, pdfFile = NULL)
    dev.off()
  }

  blk <- fread(bf)
  bak <- sub("\\.csv$", ".full.csv", bf)
  if (!file.exists(bak)) fwrite(blk, bak)          # back up the full set
  n0  <- nrow(blk)

  keep <- rep(TRUE, nrow(blk))
  if (!is.null(minGenes)) keep <- keep & blk$nHits1 >= minGenes
  if (!is.null(minKb))    keep <- keep & (abs(blk$endBp1 - blk$startBp1) >= minKb * 1000)
  blk <- blk[keep]
  cat(sprintf("%s: %d -> %d blocks (minGenes=%s, minKb=%s)\n",
              refGenome, n0, nrow(blk),
              ifelse(is.null(minGenes), "-", minGenes),
              ifelse(is.null(minKb), "-", minKb)))

  fwrite(blk, bf)                                   # the CSV plot_riparian reads
  on.exit(fwrite(fread(bak), bf), add = TRUE)       # on exit, restore the full one
  rip(name, refGenome = refGenome, forceRecalcBlocks = FALSE, ...)
}

cat("\n== orden por clado ==\n")
for (n in names(CLADES)) cat(sprintf("%-12s %s\n", n, paste(CLADES[[n]], collapse = ", ")))

need <- function(g) !file.exists(file.path(ripDir, sprintf("%s_phasedBlks.csv", g)))

for (ref in c("PvivaxP01", "Pfalciparum3D7")) {
  rip(sprintf("all33_ref-%s_geneOrder", ref), refGenome = ref,
      useRegions = TRUE, useOrder = TRUE, chrLabFontSize = 2.5,
      forceRecalcBlocks = need(ref), height = 11)
  rip(sprintf("all33_ref-%s_bp", ref), refGenome = ref,
      useRegions = TRUE, useOrder = FALSE, minChrLen2plot = 2e5,
      chrLabFontSize = 2.5, forceRecalcBlocks = need(ref), height = 11)
}

rip("all33_ref-PvivaxP01_partialLabels", refGenome = "PvivaxP01",
    useRegions = TRUE, chrLabFontSize = 2.5,
    labelTheseGenomes = c("PvivaxP01", "PcynM", "PknowlesiH", "PcoatH",
                          "Pfalciparum3D7", "PbergheiANKA",
                          "PrelictumSGS1like", "Hmajoris"),
    forceRecalcBlocks = need("PvivaxP01"), height = 11)

rip("noHmajoris_ref-PvivaxP01", refGenome = "PvivaxP01",
    genomeIDs = setdiff(GIDS, "Hmajoris"), useRegions = TRUE, useOrder = TRUE,
    chrLabFontSize = 2.5, forceRecalcBlocks = need("PvivaxP01"), height = 11)

subsets <- list(
  Laverania_vs_Prelictum = c("Prelictum", "Laverania"),
  rodents_Pmal_ovales    = c("rodents", "Pmal_ovales"),
  vivax_knowlesi_clade   = c("Pgonderi", "Pfragile", "Pcoatneyi", "Pknowlesi",
                             "Pcynomolgi", "Pinui", "Pvivax_like", "Pvivax"))
for (s in names(subsets)) {
  g   <- unlist(CLADES[subsets[[s]]], use.names = FALSE)
  ref <- if (s == "Laverania_vs_Prelictum") "Pfalciparum3D7" else
         if (s == "rodents_Pmal_ovales")   "PbergheiANKA"    else "PvivaxP01"
  rip(sprintf("clade_%s_ref-%s", s, ref), refGenome = ref, genomeIDs = g,
      useRegions = TRUE, useOrder = TRUE, chrLabFontSize = 3,
      forceRecalcBlocks = need(ref))
}

rip_filtered("all33_blocks_min20genes", refGenome = "PvivaxP01",
             minGenes = 20, chrLabFontSize = 2.5, height = 11)

cat("\nDone. PDFs and PNGs in", ripOut, "\n")
