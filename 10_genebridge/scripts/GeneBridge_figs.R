
library(ggplot2); library(dplyr); library(patchwork); library(ggplotify); library(ape)
library(GeneBridge)

results <- readRDS("genebridge_results.rds")
refs    <- names(results)                         # orden filogenetico (ver compute)
phyloTree <- read.tree(text = readLines("scripts/plottree.txt"))

labs_sp <- c(Pfragile = "P. fragile", PcoatH = "P. coatneyi H", PknowlesiH = "P. knowlesi H",
             Pinui = "P. inui", PcynM = "P. cynomolgi M", PcyBerok = "P. cynomolgi Berok",
             PvivaxP01 = "P. vivax P01")

dat <- bind_rows(lapply(refs, function(r) {
  d <- results[[r]]$res
  d$ref <- r
  d$RootN <- as.numeric(as.character(d$Root))
  d$Level <- ifelse(d$RootN == max(d$RootN), "Deepest",
                    as.character(d$RootN))
  d
})) %>% mutate(ref = factor(ref, levels = refs),
               refLab = factor(labs_sp[as.character(ref)], levels = labs_sp[refs]))

lev_order <- c(as.character(1:8), "Deepest")
cols <- c("1" = "#0072B2", "2" = "#009E73", "3" = "#D55E00", "4" = "#CC79A7",
          "5" = "#E69F00", "6" = "#56B4E9", "7" = "#F0E442", "8" = "#8C564B",
          "Deepest" = "grey80")
lev_lab <- c("1" = "1 (REF)", setNames(as.character(2:8), as.character(2:8)),
             "Deepest" = "Deepest (conserved)")
dat$Level <- factor(dat$Level, levels = lev_order)
present <- intersect(lev_order, unique(as.character(dat$Level)))

col_scale <- scale_color_manual(name = "Origin node\n(1 = reference,\nhigher = older)",
                                values = cols, breaks = present, labels = lev_lab[present],
                                drop = FALSE)
fill_scale <- scale_fill_manual(name = "Origin node\n(1 = reference,\nhigher = older)",
                                values = cols, breaks = present, labels = lev_lab[present],
                                drop = FALSE)

sig <- dat %>% filter(Significant == "Significant")
y_thr <- sig %>% group_by(ref) %>% summarise(y = -log10(max(Pvalue)), .groups = "drop")

theme_clean <- theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), panel.border = element_rect(color = "grey20"),
        axis.title = element_text(face = "bold"), legend.title = element_text(face = "bold"),
        plot.title = element_text(color = "gray30"))

save_both <- function(p, name, w, h) {
  ggsave(paste0(name, ".svg"), p, device = grDevices::svg, width = w, height = h,
         limitsize = FALSE)
  ggsave(paste0(name, ".png"), p, width = w, height = h, dpi = 200, limitsize = FALSE)
}

pt_scale <- 1
volcano_one <- function(r, inset = TRUE) {
  d <- filter(dat, ref == r)
  s <- filter(d, Significant == "Significant")
  p <- ggplot() +
    geom_jitter(data = filter(d, Significant != "Significant"),
                aes(Dscore, logP, color = Level), alpha = .5, size = 1.5 * pt_scale, width = .01, height = .05) +
    geom_jitter(data = s, aes(Dscore, logP, color = Level), alpha = .8, size = 2 * pt_scale,
                width = .01, height = .05) +
    col_scale +
    geom_hline(yintercept = y_thr$y[y_thr$ref == r], linetype = "dashed", color = "firebrick") +
    labs(title = bquote(paste("Inferred Gene Origins for ", .(nrow(s)), " Orthogroups in ",
                              italic(.(labs_sp[r])))),
         x = "Dscore (Root Stability)", y = expression(-log[10]("P-value"))) +
    theme_clean + theme(legend.position = c(.99, .015), legend.justification = c("right", "bottom"),
                        legend.background = element_rect(fill = "white", color = "lightgray")) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 4)))
  if (inset) {
    g <- results[[r]]$gbr
    tr <- as.grob(function() plotBridgeTree(g, plot.lcas = TRUE, cex.lab = .8, cex.nodes = 1,
                                            adj.tips = c(.7, .5), lab.offset = .5))
    p <- p + inset_element(tr, left = .02, bottom = .6, right = .5, top = .99)
  }
  p
}
orig <- wrap_plots(lapply(refs, volcano_one), ncol = 1)
save_both(orig, "fig_original", 12, 7.5 * length(refs))
message("ok original")

pt_scale <- 0.5
panels <- lapply(refs, function(r) {
  volcano_one(r, inset = FALSE) + theme(legend.position = "none") +
    ggtitle(labs_sp[r]) +
    theme(plot.title = element_text(face = "italic", size = 9),
          axis.title = element_text(face = "bold", size = 7.5),
          axis.text = element_text(size = 6.5),
          plot.margin = margin(3, 6, 3, 3))
})
tip_col <- ifelse(phyloTree$tip.label %in% refs, "#0072B2",
                  ifelse(phyloTree$tip.label == "Pgonderi", "firebrick", "grey30"))
tree_grob <- as.grob(function() {
  par(mar = c(1, 1, 1, 1))
  dep <- max(node.depth(phyloTree))
  plot.phylo(phyloTree, type = "cladogram", cex = 0.8, tip.color = tip_col, edge.width = 1.2,
             label.offset = 0.1, x.lim = c(0, dep * 2.1))
  usr <- par("usr")
  text(usr[1], usr[4], "Species tree\nblue = reference", adj = c(0, 1), cex = 0.75, font = 2)
})
dummy <- ggplot(data.frame(x = 1, y = 1, Level = factor(present, levels = lev_order)),
                aes(x, y, color = Level)) + geom_point() +
  scale_color_manual(name = "Origin node (1 = REF, higher = older)", values = cols,
                     breaks = present, labels = lev_lab[present]) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE, title.position = "top", override.aes = list(size = 3))) +
  theme_void(base_size = 8) +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold", hjust = .5),
        legend.margin = margin(6, 0, 0, 0))
gt  <- ggplotGrob(dummy)
leg <- gt$grobs[[which(grepl("^guide-box", sapply(gt$grobs, function(g) g$name)))[1]]]
grid_panels <- wrap_plots(c(panels, list(wrap_elements(full = tree_grob))), ncol = 2)
A <- grid_panels / wrap_elements(full = leg) + plot_layout(heights = c(30, 2.4))
save_both(A, "fig_A_grid", 8.27, 11.69)   # A4 vertical
message("ok A")

cnt <- sig %>% count(refLab, Level) %>% group_by(refLab) %>% mutate(prop = n / sum(n))
bg  <- cnt %>% filter(Level == "Deepest") %>% select(refLab, bg = n)
cnt_nb <- cnt %>% filter(Level != "Deepest") %>%
  mutate(refLab = factor(refLab, levels = rev(levels(refLab))))
lab_bg <- bg %>% mutate(refLab = factor(refLab, levels = levels(cnt_nb$refLab)),
                        txt = paste0("conserved background: ", format(bg, big.mark = ",")))
mx <- cnt_nb %>% group_by(refLab) %>% summarise(t = sum(n), .groups = "drop")
B <- ggplot(cnt_nb, aes(n, refLab, fill = Level)) +
  geom_col(width = .7, color = "white", linewidth = .3) +
  geom_text(aes(label = n), position = position_stack(vjust = .5), size = 3.2,
            color = "black", check_overlap = TRUE) +
  geom_text(data = left_join(lab_bg, mx, by = "refLab"),
            aes(x = t, y = refLab, label = txt), inherit.aes = FALSE, hjust = -0.05,
            size = 3, color = "grey40") +
  scale_fill_manual(name = "Origin node\n(1 = reference,\nhigher = older)", values = cols,
                    breaks = setdiff(present, "Deepest"), labels = lev_lab[setdiff(present, "Deepest")]) +
  scale_x_continuous(expand = expansion(mult = c(0, .35))) +
  labs(title = "Orthogroups by origin node (deepest/conserved node excluded)",
       x = "Number of orthogroups", y = NULL) +
  theme_clean + theme(axis.text.y = element_text(face = "italic"))
save_both(B, "fig_B_barras", 11, 5)
message("ok B")

Cpl <- ggplot(dat, aes(Dscore, logP, color = Level)) +
  geom_point(data = filter(dat, Level == "Deepest"), size = .6, alpha = .4) +
  geom_point(data = filter(dat, Level != "Deepest"), size = 1.1, alpha = .8) +
  geom_hline(data = y_thr %>% mutate(refLab = factor(labs_sp[as.character(ref)], levels = labs_sp[refs])),
             aes(yintercept = y), linetype = "dashed", color = "firebrick", linewidth = .4) +
  facet_wrap(~refLab, ncol = 4) + col_scale +
  labs(title = "Inferred gene origins, all reference species",
       x = "Dscore (Root Stability)", y = expression(-log[10]("P-value"))) +
  theme_clean + theme(strip.text = element_text(face = "italic"),
                      strip.background = element_rect(fill = "grey95"),
                      legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 4, alpha = 1)))
save_both(Cpl, "fig_C_facet", 16, 8)
message("ok C")
