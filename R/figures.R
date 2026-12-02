source("R/controls.R")
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript R/figures.R DEPENDENCY POST_HOC_CONSERVATION OUT")
write_directory(args[3], function(out) {
  theme_set(theme_minimal(base_size = 13) + theme(
    plot.title = element_text(face = "bold", size = 17), plot.title.position = "plot",
    panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
    legend.position = "bottom", plot.margin = margin(12, 20, 12, 12)))
  d <- subset(read.delim(file.path(args[1], "targets.tsv")), included & is.finite(gene_effect))
  rho <- with(d, cor(effect_norm, gene_effect, method = "spearman"))
  p <- ggplot(d, aes(gene_effect, effect_norm, color = cells)) +
    geom_point(size = .85, alpha = .65) +
    scale_y_log10(breaks = c(10, 20, 40, 80, 160)) +
    scale_color_viridis_c(transform = "log10", breaks = c(25, 100, 400, 1600), option = "C",
                          guide = guide_colorbar(barwidth = grid::unit(7, "cm"))) +
    labs(title = "K562 transcriptional response and dependency",
         subtitle = sprintf("Registered Test A   ·   %s targets   ·   Spearman ρ = %.3f",
                            format(nrow(d), big.mark = ","), rho),
         x = "DepMap gene effect (more negative = stronger dependency)",
         y = "Effect norm (log scale)", color = "Cells per target")
  ggsave(file.path(out, "H1.png"), p, width = 8.4, height = 5.2, dpi = 180, bg = "white")

  s <- read.delim(file.path(args[2], "scores.tsv"))
  cut <- median(s$k562_cells)
  groups <- list(All = seq_len(nrow(s)), High = which(s$k562_cells >= cut), Low = which(s$k562_cells < cut))
  labels <- c("Registered cohort", sprintf("Post hoc · K562 ≥%g cells", cut), sprintf("Post hoc · K562 <%g cells", cut))
  labels <- paste0(labels, "\n", lengths(groups), " targets")
  panels <- lapply(seq_along(groups), function(i) {
    null <- read.delim(file.path(args[2], paste0("null_", names(groups)[i], ".tsv")))$score
    obs <- s$score[groups[[i]]]
    data.frame(panel = labels[i], type = rep(c("Same target", "Random pair"), c(length(obs), length(null))),
               score = c(obs, null))
  })
  v <- do.call(rbind, panels)
  v$panel <- factor(v$panel, levels = labels)
  bounds <- aggregate(score ~ panel, subset(v, type == "Random pair"), quantile, probs = .95)
  p <- ggplot(v, aes(score, color = type)) +
    stat_ecdf(linewidth = .8) + facet_wrap(~panel, nrow = 1) +
    geom_vline(data = bounds, aes(xintercept = score), linetype = 2, color = "grey35", linewidth = .5) +
    scale_color_manual(values = c("Same target" = "#176258", "Random pair" = "#aa520c")) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1)) +
    labs(title = "Cross-cell-line conservation of transcriptional response",
         subtitle = "Each dashed line marks the 95th percentile of 10,000 random pairs drawn within that panel.",
         x = "Pearson correlation between K562 and RPE1 profiles", y = "Cumulative fraction", color = NULL)
  ggsave(file.path(out, "H3.png"), p, width = 10, height = 4.9, dpi = 180, bg = "white")
})
