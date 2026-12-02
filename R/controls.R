source("R/pseudobulk_de.R")

read_counts <- function(path, genes, samples) {
  n <- as.double(length(genes)) * length(samples)
  stopifnot(file.size(path) == 4 * n)
  matrix(readBin(path, integer(), n, size = 4L, endian = "little"),
         nrow = length(genes), dimnames = list(genes, samples))
}

read_screen <- function(bulk, de) {
  samples <- read.delim(file.path(bulk, "samples.tsv"))
  genes <- read.delim(file.path(de, "genes.tsv"))
  stopifnot(identical(genes$gene_id, read.delim(file.path(bulk, "genes.tsv"))$gene_id))
  counts <- read_counts(file.path(bulk, "counts.i32"), genes$gene_id, samples$target_id)
  ctrl <- which(samples$target_id == "non-targeting")
  ctrl <- ctrl[order(samples$replicate[ctrl])]
  stopifnot(identical(samples$replicate[ctrl], 1:3))
  list(genes = genes, control = counts[, ctrl], pooled = t(rowsum(t(counts), samples$target_id)),
       qc = read.delim(file.path(de, "targets.tsv")))
}

fold_change <- function(counts, control) {
  profile <- cpm(cbind(control, counts), log = TRUE, prior.count = 2)
  profile[, 2] - profile[, 1]
}

pair_scores <- function(folds, pairs) {
  vapply(seq_len(ncol(pairs)), function(i) {
    ids <- pairs[, i]
    keep <- !(rownames(folds) %in% ids)
    cor(folds[keep, ids[1]], folds[keep, ids[2]])
  }, numeric(1))
}

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
}

write_directory <- function(path, write_files) {
  if (file.exists(path)) stop("Output already exists: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile(".results-", tmpdir = dirname(path))
  stopifnot(dir.create(stage))
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  write_files(stage)
  if (file.exists(path) || !file.rename(stage, path)) stop("Could not publish ", path)
}

check_controls <- function(screen, bulk, de, draws, out, workers) {
  stopifnot(screen %in% c("K562", "RPE1"), workers >= 1, !dir.exists(out))
  s <- read_screen(bulk, de)
  qc <- s$qc
  pseudo <- read_counts(draws, s$genes$gene_id, rep(1:200, each = 3))
  de_count <- function(i) {
    sample <- pseudo[, (3*i-2):(3*i)]
    rest <- s$control - sample
    stopifnot(all(rest >= 0))
    counts <- cbind(rest, sample)[s$genes$tested, ]
    colnames(counts) <- NULL
    sum(fit_de(counts)$FDR < 0.05)
  }
  hits <- parallel::mclapply(1:200, de_count, mc.cores = workers)
  stopifnot(all(vapply(hits, function(n) is.numeric(n) && length(n) == 1, logical(1))))
  hits <- unlist(hits)
  kd <- median(qc$knockdown[qc$pass_cells], na.rm = TRUE)
  expected <- c(K562 = 0.855, RPE1 = 0.916)[[screen]]
  ids <- qc$target_id[qc$included]
  ctrl <- rowSums(s$control)
  expressed <- ctrl / sum(ctrl) * 1e6 >= 10
  folds <- vapply(ids, function(id) fold_change(s$pooled[, id], ctrl)[expressed],
                  numeric(sum(expressed)))
  subunits <- qc$target_id[qc$included & grepl("^PSM[AB][1-7]$", qc$target)]
  proteasome <- median(pair_scores(folds, combn(subunits, 2)))
  set.seed(20261117)
  null <- pair_scores(folds, replicate(10000, sample(ids, 2)))
  limit <- unname(quantile(null, 0.95))
  hspa <- qc[qc$target == "HSPA5" & qc$included, ]
  skip <- if (nrow(hspa)) NA_character_ else if (any(qc$target == "HSPA5")) "excluded_by_section_4" else "absent_from_library"
  enrichment <- data.frame()
  es <- padj <- NA_real_
  if (nrow(hspa)) {
    stopifnot(nrow(hspa) == 1L)
    tab <- readRDS(file.path(de, "by_target", paste0(hspa$target_id, ".rds")))
    tab <- tab[rownames(tab) != hspa$target_id, ]
    stats <- setNames(sign(tab$logFC) * sqrt(tab$F), rownames(tab))
    h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
    set.seed(20261117)
    enrichment <- as.data.frame(fgsea::fgseaMultilevel(split(h$ensembl_gene, h$gs_name),
      sort(stats, decreasing = TRUE), nproc = 1))
    enrichment$leadingEdge <- NULL
    upr <- enrichment[enrichment$pathway == "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", ]
    stopifnot(nrow(upr) == 1L)
    es <- upr$ES
    padj <- upr$padj
  }
  checks <- data.frame(control = c("pseudo_perturbations", "median_knockdown", "proteasome", "HSPA5_UPR"),
    value = c(mean(hits <= 10), kd, proteasome, es), reference = c(0.95, expected, limit, NA),
    adjusted_p = c(NA, NA, NA, padj),
    pass = c(mean(hits <= 10) >= 0.95, abs(kd - expected) <= 0.10, proteasome > limit,
             if (nrow(hspa)) es > 0 && padj < 0.05 else NA))
  checks$skip_reason <- c(NA, NA, NA, skip)
  stopifnot(all(is.finite(checks$value[1:3])), !nrow(hspa) || all(is.finite(c(es, padj))))
  dir.create(out, recursive = TRUE)
  write_tsv(data.frame(draw = 1:200, de_genes = hits), file.path(out, "pseudo_de.tsv"))
  if (nrow(enrichment)) write_tsv(enrichment, file.path(out, "hallmark.tsv"))
  write_tsv(checks, file.path(out, "checks.tsv"))
  print(checks)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 6L) stop("Usage: Rscript R/controls.R SCREEN BULK DE DRAWS OUT WORKERS")
  check_controls(args[1], args[2], args[3], args[4], args[5], as.integer(args[6]))
}
