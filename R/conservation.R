source("R/controls.R")

require_controls <- function(root) {
  for (screen in c("K562", "RPE1")) {
    x <- read.delim(file.path(root, screen, "checks.tsv"))
    stopifnot(identical(x$control, c("pseudo_perturbations", "median_knockdown", "proteasome", "HSPA5_UPR")),
              all(x$pass[1:3]), isTRUE(x$pass[4]) ||
                (is.na(x$pass[4]) && x$skip_reason[4] %in% c("excluded_by_section_4", "absent_from_library")))
  }
}

screen_response <- function(bulk, de, draws) {
  s <- read_screen(bulk, de)
  ctrl <- rowSums(s$control)
  expressed <- ctrl / sum(ctrl) * 1e6 >= 10
  qc <- s$qc
  ids <- qc$target_id[qc$pass_cells & (qc$low_expression | qc$knockdown >= 0.3)]
  folds <- vapply(ids, function(id) fold_change(s$pooled[, id], ctrl)[expressed],
                  numeric(sum(expressed)))
  norms <- vapply(ids, function(id) sqrt(sum(folds[rownames(folds) != id, id]^2)), numeric(1))
  qc$effect_norm <- norms[qc$target_id]
  pseudo <- read_counts(draws, s$genes$gene_id, rep(1:200, each = 3))
  noise <- vapply(1:200, function(i) {
    counts <- rowSums(pseudo[, (3*i-2):(3*i)])
    sqrt(sum(fold_change(counts, ctrl - counts)[expressed]^2))
  }, numeric(1))
  stopifnot(all(is.finite(norms)), all(is.finite(noise)))
  list(qc = qc, folds = folds, noise = noise, floor = unname(quantile(noise, 0.95)))
}

gene_sets <- function() {
  h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  bp <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
  sets <- rbind(h, bp)
  split(sets$ensembl_gene, sets$gs_name)
}

enrichment <- function(sets, selected, universe) {
  tab <- as.data.frame(fgsea::fora(sets, selected, universe, minSize = 10, maxSize = 500))
  tab$overlapGenes <- vapply(tab$overlapGenes, paste, collapse = ",", character(1))
  tab[order(tab$padj, tab$pathway), ]
}

conservation <- function(k, r, cutoff) {
  eligible <- function(s) {
    q <- s$qc
    kd <- (!is.na(q$knockdown) & q$knockdown >= cutoff) | (cutoff != 0.8 & q$low_expression)
    q$target_id[q$pass_cells & kd & !is.na(q$effect_norm) & q$effect_norm > s$floor]
  }
  ids <- intersect(eligible(k), eligible(r))
  compare_profiles(k, r, ids, cutoff)
}

compare_profiles <- function(k, r, ids, cutoff) {
  genes <- intersect(rownames(k$folds), rownames(r$folds))
  stopifnot(length(ids) >= 2L, length(genes) > 2L)
  a <- k$folds[genes, ids, drop = FALSE]
  b <- r$folds[genes, ids, drop = FALSE]
  score <- function(i, j) {
    keep <- !(genes %in% ids[c(i, j)])
    cor(a[keep, i], b[keep, j])
  }
  observed <- vapply(seq_along(ids), function(i) score(i, i), numeric(1))
  set.seed(20261117)
  pairs <- replicate(10000, sample.int(length(ids), 2))
  null <- vapply(seq_len(ncol(pairs)), function(i) score(pairs[1, i], pairs[2, i]), numeric(1))
  stopifnot(all(is.finite(c(observed, null))))
  limit <- unname(quantile(null, 0.95))
  share <- mean(observed > limit)
  list(null = data.frame(k562 = ids[pairs[1, ]], rpe1 = ids[pairs[2, ]], score = null),
       scores = data.frame(target_id = ids, target = k$qc$target[match(ids, k$qc$target_id)], score = observed),
       summary = data.frame(knockdown_cutoff = cutoff, targets = length(ids),
         median_score = median(observed), null_95 = limit, fraction_above_null = share,
         supported = median(observed) > limit && share >= 0.5))
}

run_conservation <- function(bulk, de, draws, controls, out) {
  require_controls(controls)
  stopifnot(!dir.exists(out))
  s <- lapply(c("K562", "RPE1"), function(screen) screen_response(file.path(bulk, screen),
    file.path(de, screen), file.path(draws, screen, "draws.i32")))
  cutoffs <- c(0.5, 0.3, 0.7, 0.8)
  tests <- lapply(cutoffs, function(kd) conservation(s[[1]], s[[2]], kd))
  scores <- tests[[1]]$scores
  bottom <- scores$target_id[scores$score <= quantile(scores$score, 0.1)]
  ora <- enrichment(gene_sets(), bottom, scores$target_id)
  dir.create(out, recursive = TRUE)
  for (i in 1:2) {
    name <- c("K562", "RPE1")[i]
    write_tsv(s[[i]]$qc, file.path(out, paste0(name, "_targets.tsv")))
    write_tsv(data.frame(draw = 1:200, effect_norm = s[[i]]$noise), file.path(out, paste0(name, "_noise.tsv")))
  }
  for (i in seq_along(tests)) write_tsv(tests[[i]]$scores, file.path(out, paste0("scores_", cutoffs[i], ".tsv")))
  write_tsv(ora[ora$padj < 0.05, ], file.path(out, "bottom_decile_enrichment.tsv"))
  write_tsv(do.call(rbind, lapply(tests, "[[", "summary")), file.path(out, "summary.tsv"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5L) stop("Usage: Rscript R/conservation.R BULK DE DRAWS CONTROLS OUT")
  do.call(run_conservation, as.list(args))
}
