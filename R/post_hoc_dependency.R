source("R/dependency.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: Rscript R/post_hoc_dependency.R GWPS DEPENDENCY FIRST_METRICS OUT")
write_directory(args[4], function(out) {
  bulk <- args[1]
  d <- read.delim(file.path(args[2], "targets.tsv"))
  first <- read.delim(args[3])
  stopifnot(setequal(d$target_id, first$target_id))
  first$gene_effect <- d$gene_effect[match(first$target_id, d$target_id)]
  first <- subset(first, included & is.finite(gene_effect))
  d <- subset(d, included & is.finite(gene_effect))
  b <- subset(d, !low_expression)
  rank_residual_cor <- function(design) {
    residuals <- lm.fit(design, cbind(rank(b$effect_norm), rank(b$gene_effect)))$residuals
    cor(residuals[, 1], residuals[, 2])
  }
  diagnostics <- c(norm_cells = with(b, cor(effect_norm, cells, method = "spearman")),
    dependency_cells = with(b, cor(gene_effect, cells, method = "spearman")),
    unadjusted = correlation(b, FALSE), cells_only = rank_residual_cor(cbind(1, rank(b$cells))),
    registered = correlation(b, TRUE), cells_spline = rank_residual_cor(cbind(1,
      splines::ns(rank(b$cells), df = 4), rank(b$baseline_log_cpm), rank(b$knockdown))))

  samples <- read.delim(file.path(bulk, "samples.tsv"))
  genes <- read.delim(file.path(bulk, "genes.tsv"))
  nt <- samples$target_id == "non-targeting"
  n <- samples$cells[nt]
  controls <- read_counts(file.path(bulk, "counts.i32"), genes$gene_id, samples$target_id)[, nt]
  pooled <- rowSums(controls)
  expressed <- pooled / sum(pooled) * 1e6 >= 10
  squared <- vapply(seq_along(n), function(i) {
    fold_change(controls[, i], pooled - controls[, i])[expressed]^2
  }, numeric(sum(expressed)))
  total <- colSums(squared)
  d <- subset(d, cells >= min(n) & cells <= max(n))
  sizes <- sort(unique(d$cells))
  neighbors <- lapply(sizes, function(size) order(abs(log(n / size))))
  size_index <- match(d$cells, sizes)
  positions <- match(d$target_id, rownames(squared))
  stopifnot(length(n) >= 101)
  write_tsv(data.frame(metric = names(diagnostics), rho = unname(diagnostics)), file.path(out, "diagnostics.tsv"))
  write_tsv(data.frame(cells = n, norm = sqrt(total)), file.path(out, "non_targeting.tsv"))
  estimates <- function(x) {
    measurable <- subset(x, !low_expression)
    data.frame(test = c("A", "B"), targets = c(nrow(x), nrow(measurable)),
               rho = c(correlation(x, FALSE), correlation(measurable, TRUE)))
  }
  summary <- rbind(cbind(metric = "first_profile", estimates(first)),
                   cbind(metric = "raw_common_support", estimates(d)))
  for (width in c(51, 31, 101)) {
    floor <- vapply(seq_len(nrow(d)), function(i) {
      ix <- neighbors[[size_index[i]]][seq_len(width)]
      ss <- total[ix]
      if (!is.na(positions[i])) ss <- ss - squared[positions[i], ix]
      unname(quantile(sqrt(ss), 0.95))
    }, numeric(1))
    stopifnot(all(is.finite(floor)), all(floor > 0))
    calibrated <- d
    calibrated$effect_norm <- d$effect_norm / floor
    summary <- rbind(summary, cbind(metric = paste0("nearest_", width), estimates(calibrated)))
    if (width == 51) {
      b <- subset(calibrated, !low_expression)
      ci <- rbind(bootstrap(calibrated), bootstrap(b, TRUE))
      write_tsv(cbind(test = c("A", "B"), ci), file.path(out, "calibrated_intervals.tsv"))
      write_tsv(data.frame(target_id = d$target_id, cells = d$cells, norm = d$effect_norm,
                           control_95 = floor, ratio = calibrated$effect_norm),
                file.path(out, "calibrated_targets.tsv"))
      ratio <- calibrated$effect_norm
    }
  }
  write_tsv(summary, file.path(out, "H1.tsv"))

  sets <- gene_sets()
  groups <- lapply(1:2, function(i) {
    side <- if (i == 1) `<=` else `>=`
    p <- c(.25, .75)[i]
    select <- function(x) d$target_id[side(d$gene_effect, quantile(d$gene_effect, p)) & side(x, quantile(x, p))]
    raw <- select(d$effect_norm)
    calibrated <- select(ratio)
    for (metric in c("raw", "calibrated")) {
      ids <- if (metric == "raw") raw else calibrated
      tab <- enrichment(sets, ids, d$target_id)
      write_tsv(subset(tab, padj < .05), file.path(out, paste0("H2_group", i, "_", metric, ".tsv")))
    }
    data.frame(group = i, raw = length(raw), calibrated = length(calibrated),
               shared = length(intersect(raw, calibrated)))
  })
  write_tsv(do.call(rbind, groups), file.path(out, "H2_groups.tsv"))
})
