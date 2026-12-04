library(dplyr); library(tibble); library(ape); library(GeneBridge)

ogdata    <- read.delim("ogdata_formateado_final.tsv", header = TRUE, sep = "\t")
plottree  <- readLines("scripts/plottree.txt")
phyloTree <- read.tree(text = plottree)
refs <- c("Pfragile", "PcoatH", "PknowlesiH", "Pinui", "PcynM", "PcyBerok", "PvivaxP01")

set.seed(1)
results <- list()
for (ref in refs) {
  message("== ", ref)
  gbr <- newBridge(ogdata = ogdata, phyloTree = phyloTree, refsp = ref)
  gbr <- runBridge(gbr, threshold = 0.5)
  gbr <- runPermutation(gbr, nPermutations = 1000)
  res <- getBridge(gbr, what = "results")
  res$AdjPvalue <- p.adjust(res$Pvalue, method = "BH")
  res <- res %>% rownames_to_column("OG_ID") %>%
    mutate(logP = -log10(Pvalue), Root = as.factor(Root),
           Significant = ifelse(AdjPvalue < 0.05, "Significant", "Not Significant"))
  results[[ref]] <- list(gbr = gbr, res = res)
  saveRDS(results, "genebridge_results.rds")   # guarda tras cada referencia
}
message("DONE")
