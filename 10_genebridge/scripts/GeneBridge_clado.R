
library(ggplot2)
library(dplyr)
library(tibble)
library(patchwork)
library(ggplotify)
library(ape)
library(GeneBridge)
library(ggrepel)

ogdata   <- read.delim("ogdata_formateado_final.tsv", header = TRUE, sep = "\t")
plottree <- "(Pgonderi,((Pfragile,(PcoatH,(PknowlesiMalayanPk1A,(PknowlesiA1H1,PknowlesiH)))),((Pinui,(PcyBerok,PcynM)),((PvSY43,PvSY56),(PvivaxPw1,(PvivaxPAM,(PvivaxP01,PvMHC087)))))));"
phyloTree <- read.tree(text = plottree)

refs <- c(
  Pfragile  = "P. fragile",
  Pinui     = "P. inui",
  PcyBerok  = "P. cynomolgi Berok",
  PcynM     = "P. cynomolgi M",
  PcoatH    = "P. coatneyi H",
  PknowlesiH = "P. knowlesi H",
  PvivaxP01 = "P. vivax P01"
)

ogs_to_label <- c()

set.seed(1)

run_bridge_plot <- function(ref, label) {
  gbr <- newBridge(ogdata = ogdata, phyloTree = phyloTree, refsp = ref)
  gbr <- runBridge(gbr, threshold = 0.5)
  gbr <- runPermutation(gbr, nPermutations = 1000)
  res <- getBridge(gbr, what = "results")
  res$AdjPvalue <- p.adjust(res$Pvalue, method = "BH")

  res_pro <- res %>%
    rownames_to_column(var = "OG_ID") %>%
    mutate(logP = -log10(Pvalue),
           Root = as.factor(Root),
           Significant = ifelse(AdjPvalue < 0.05, "Significant", "Not Significant"))

  sig    <- filter(res_pro, Significant == "Significant")
  nonsig <- filter(res_pro, Significant == "Not Significant")
  write.csv(sig, paste0("significant_data_", ref, ".csv"), row.names = FALSE)

  data_to_label <- filter(res_pro, OG_ID %in% ogs_to_label)
  y_threshold <- -log10(max(res$Pvalue[res$AdjPvalue < 0.05], na.rm = TRUE))

  roots_all <- sort(unique(as.numeric(as.character(res_pro$Root))))
  pal <- c("#0072B2", "#009E73", "#D55E00", "#CC79A7", "#F0E442", "#56B4E9",
           "#E69F00", "#999999", "grey70", "grey85", "grey90", "grey95")
  color_map <- setNames(pal[seq_along(roots_all)], as.character(roots_all))

  counts <- sig %>% count(Root, name = "n")
  dynamic_labels <- setNames(paste0("Node ", counts$Root, " (", counts$n, ")"), counts$Root)
  if ("1" %in% names(dynamic_labels))
    dynamic_labels["1"] <- paste0("REF (", counts$n[counts$Root == "1"], ")")
  legend_order <- sort(unique(as.numeric(as.character(sig$Root))))

  main_plot <- ggplot() +
    geom_jitter(data = nonsig, aes(x = Dscore, y = logP, color = Root),
                alpha = 0.5, size = 1.5, width = 0.01, height = 0.05) +
    geom_jitter(data = sig, aes(x = Dscore, y = logP, color = Root),
                alpha = 0.8, size = 2, width = 0.01, height = 0.05) +
    scale_color_manual(name = "Root Node (#OG/node)", values = color_map,
                       labels = dynamic_labels, breaks = legend_order) +
    scale_fill_manual(values = color_map, guide = "none") +
    geom_hline(yintercept = y_threshold, linetype = "dashed", color = "firebrick") +
    annotate("text", x = 0.25, y = y_threshold + 0.1, label = "Adj. P-value = 0.05",
             color = "firebrick", size = 3.5, hjust = 0) +
    labs(title = bquote(paste("Inferred Gene Origins for ", .(nrow(sig)), " Orthogroups in ", italic(.(label)))),
         x = "Dscore (Root Stability)", y = expression(-log[10]("P-value"))) +
    ggrepel::geom_label_repel(data = data_to_label,
                              aes(x = Dscore, y = logP, label = OG_ID, fill = Root),
                              box.padding = 0.6, point.padding = 0.3, segment.color = "grey50",
                              size = 3, max.overlaps = Inf, color = "black",
                              label.size = 0, alpha = 0.85) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(color = "gray30", margin = margin(b = 10)),
          axis.title = element_text(face = "bold", size = 11),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "grey20"),
          legend.title = element_text(face = "bold"),
          legend.position = c(0.99, 0.015), legend.justification = c("right", "bottom"),
          legend.background = element_rect(fill = "white", color = "lightgray")) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 4)))

  tree_plot <- as.grob(function()
    plotBridgeTree(gbr, plot.lcas = TRUE, cex.lab = 0.8, cex.nodes = 1,
                   adj.tips = c(.7, .5), lab.offset = 0.5)
  )

  final <- main_plot + inset_element(tree_plot, left = 0.02, bottom = 0.6, right = 0.5, top = .99)
  ggsave(paste0(ref, "_analysis.svg"), plot = final, device = grDevices::svg, width = 12, height = 8, units = "in")
  list(gbr = gbr, res = res_pro, plot = final)
}

results <- Map(run_bridge_plot, names(refs), unname(refs))
final_plots <- lapply(results, `[[`, "plot")

super_figure <- wrap_plots(final_plots, ncol = 1)
ggsave("super_figure.png", plot = super_figure,
       width = 12, height = 7.5 * length(final_plots), units = "in", dpi = 300, limitsize = FALSE)

ggsave("super_figure.svg", plot = super_figure, device = grDevices::svg,
       width = 12, height = 7.5 * length(final_plots), units = "in", limitsize = FALSE)
saveRDS(lapply(results, function(x) x[c("gbr", "res")]), "genebridge_results.rds")
