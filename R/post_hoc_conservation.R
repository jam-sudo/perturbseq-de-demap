source("R/conservation.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("Usage: Rscript R/post_hoc_conservation.R COUNTS DE CONSERVATION DRAWS OUT")
write_directory(args[5], function(out) {
  registered <- read.delim(file.path(args[3], "scores_0.5.tsv"))
  ids <- registered$target_id

  profiles <- function(name) {
    screen <- read_screen(file.path(args[1], name), file.path(args[2], name))
    qc <- read.delim(file.path(args[3], paste0(name, "_targets.tsv")))
    folder <- file.path(args[4], name)
    genes <- screen$genes$gene_id
    stopifnot(identical(genes, read.delim(file.path(folder, "genes.tsv"))$gene_id),
              identical(qc$target_id, screen$qc$target_id))
    control <- rowSums(screen$control)
    expressed <- control / sum(control) * 1e6 >= 10
    eligible <- qc$target_id[qc$included]
    fc <- vapply(eligible, function(id) fold_change(screen$pooled[, id], control), numeric(length(control)))
    markers <- lapply(c("CDKN1A", "MDM2"), function(symbol) {
      gene <- genes[screen$genes$gene == symbol]
      stopifnot(length(gene) <= 1)
      x <- if (length(gene)) fc[gene, setdiff(ids, gene)] else numeric()
      data.frame(screen = name, gene = symbol, targets = length(x), median_logFC = median(x),
                 fraction_positive = if (length(x)) mean(x > 0) else NA_real_)
    })
    draws <- read.delim(file.path(folder, "controls.tsv"))
    counts <- read_counts(file.path(folder, "controls.i32"), genes, seq_len(nrow(draws)))
    draws$norm <- vapply(seq_len(nrow(draws)), function(i) {
      x <- counts[, i]
      stopifnot(all(x >= 0), all(x <= control))
      sqrt(sum(fold_change(x, control - x)[expressed]^2))
    }, numeric(1))
    stopifnot(all(table(draws$cells) == 200))
    floors <- aggregate(norm ~ cells, draws, quantile, probs = .95)
    write_tsv(floors, file.path(out, paste0(name, "_floors.tsv")))
    cells <- setNames(rowSums(qc[, c("cells_rep1", "cells_rep2", "cells_rep3")]), qc$target_id)
    floor <- exp(approx(log(floors$cells), log(floors$norm), log(cells))$y)
    list(qc = qc, folds = fc[expressed, ], control = control, cells = cells, size_floor = floor,
         markers = do.call(rbind, markers))
  }
  k <- profiles("K562")
  r <- profiles("RPE1")
  write_tsv(rbind(k$markers, r$markers), file.path(out, "markers.tsv"))
  cells <- k$cells[ids]
  high <- cells >= median(cells)
  groups <- list(All = ids, High = ids[high], Low = ids[!high])
  tests <- lapply(names(groups), function(group) {
    fit <- compare_profiles(k, r, groups[[group]], .5)
    if (group == "All") {
      stopifnot(max(abs(fit$scores$score - registered$score)) < 1e-12,
                abs(fit$summary$null_95 - read.delim(file.path(args[3], "summary.tsv"))$null_95[1]) < 1e-12)
    }
    write_tsv(fit$null, file.path(out, paste0("null_", group, ".tsv")))
    cbind(group = group, fit$summary)
  })
  write_tsv(data.frame(registered, k562_cells = unname(cells), rpe1_cells = unname(r$cells[ids])),
            file.path(out, "scores.tsv"))
  genes <- intersect(rownames(k$folds), rownames(r$folds))
  set.seed(20261117)
  pairs <- replicate(10000, sample(ids, 2))
  within_screen <- lapply(list(K562 = k, RPE1 = r), function(s) {
    x <- pair_scores(s$folds[genes, ], pairs)
    c(median = median(x), p95 = unname(quantile(x, .95)))
  })
  write_tsv(data.frame(screen = names(within_screen), do.call(rbind, within_screen)), file.path(out, "within_screen.tsv"))

  folder <- file.path(args[4], "K562")
  subsample <- read.delim(file.path(folder, "subsample.tsv"))
  counts <- read_counts(file.path(folder, "subsample.i32"), names(k$control), subsample$target_id)
  stopifnot(setequal(groups$High, subsample$target_id), all(table(subsample$target_id) == 20))
  subsample$score <- vapply(seq_len(nrow(subsample)), function(i) {
    id <- subsample$target_id[i]
    keep <- genes[genes != id]
    cor(fold_change(counts[, i], k$control)[keep], r$folds[keep, id])
  }, numeric(1))
  write_tsv(subsample, file.path(out, "downsampled_scores.tsv"))

  above_floor <- function(s) {
    q <- s$qc
    q$target_id[which(q$included & q$effect_norm > s$size_floor)]
  }
  shared <- intersect(above_floor(k), above_floor(r))
  fit <- compare_profiles(k, r, shared, .5)
  write_tsv(fit$scores, file.path(out, "size_specific_scores.tsv"))
  write_tsv(rbind(do.call(rbind, tests), cbind(group = "Size_specific_floor", fit$summary)), file.path(out, "H3.tsv"))
})
