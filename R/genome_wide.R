source("R/conservation.R")

genome_response <- function(bulk, controls, out) {
  require_controls(controls)
  stopifnot(!file.exists(out))
  s <- read.delim(file.path(bulk, "samples.tsv"))
  genes <- read.delim(file.path(bulk, "genes.tsv"))
  counts <- read_counts(file.path(bulk, "counts.i32"), genes$gene_id, s$target_id)
  measured <- filterByExpr(counts, group = s$target_id)
  ctrl <- rowSums(counts[, s$target_id == "non-targeting", drop = FALSE])
  baseline <- ctrl / sum(ctrl)
  expressed <- baseline * 1e6 >= 10
  targets <- which(s$target_id != "non-targeting")
  q <- s[targets, c("target_id", "target", "profile", "cells")]
  q$pass_cells <- q$cells >= 25
  q$low_expression <- !q$target_id %in% genes$gene_id[measured]
  pos <- match(q$target_id, names(ctrl))
  q$baseline_log_cpm <- as.numeric(cpm(matrix(ctrl), log = TRUE, prior.count = 2))[pos]
  q$knockdown <- q$effect_norm <- NA_real_
  for (i in seq_along(targets)) {
    x <- counts[, targets[i]]
    if (!q$low_expression[i]) {
      stopifnot(baseline[pos[i]] > 0)
      q$knockdown[i] <- 1 - (x[pos[i]] / sum(x)) / baseline[pos[i]]
    }
    if (q$pass_cells[i]) {
      fc <- fold_change(x, ctrl)
      q$effect_norm[i] <- sqrt(sum(fc[expressed & genes$gene_id != q$target_id[i]]^2))
    }
  }
  q$included <- q$pass_cells & (q$low_expression | q$knockdown >= 0.5)
  stopifnot(!anyDuplicated(q$target_id), all(is.finite(q$effect_norm[q$pass_cells])),
            all(is.finite(q$knockdown[!q$low_expression])))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  write_tsv(q, out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) stop("Usage: Rscript R/genome_wide.R BULK CONTROLS OUT")
  do.call(genome_response, as.list(args))
}
