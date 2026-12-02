suppressPackageStartupMessages(library(edgeR))

fit_de <- function(counts) {
  design <- model.matrix(~ replicate + condition,
                         data.frame(replicate = factor(rep(1:3, 2)),
                                    condition = rep(c("control", "perturbed"), each = 3)))
  y <- normLibSizes(DGEList(counts))
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  table <- glmQLFTest(fit, coef = "conditionperturbed")$table
  stopifnot(all(is.finite(table$PValue)))
  table$FDR <- p.adjust(table$PValue, method = "BH")
  table
}

run_de <- function(input, output, workers = 1L) {
  if (file.exists(output)) stop("Output already exists: ", output)
  if (is.na(workers) || workers < 1L) stop("Expected a positive worker count")
  read_tsv <- function(name) {
    read.delim(file.path(input, name), quote = "", na.strings = character())
  }
  samples <- read_tsv("samples.tsv")
  genes <- read_tsv("genes.tsv")
  stopifnot(!anyDuplicated(genes$gene_id), !anyDuplicated(samples[c("target_id", "replicate")]),
            all(samples$replicate %in% 1:3), all(samples$cells > 0))
  path <- file.path(input, "counts.i32")
  n <- nrow(genes) * as.double(nrow(samples))
  if (file.size(path) != 4 * n) stop("Count matrix and metadata dimensions differ")
  counts <- matrix(readBin(path, integer(), n = n, size = 4L, endian = "little"),
                   nrow = nrow(genes), dimnames = list(genes$gene_id, NULL))
  libraries <- colSums(counts)
  stopifnot(all(counts >= 0L), all(libraries > 0))
  keep <- filterByExpr(counts, group = samples$target_id)
  if (!any(keep)) stop("No genes passed filterByExpr")
  index <- split(seq_len(nrow(samples)), samples$target_id)
  controls <- index[["non-targeting"]]
  controls <- controls[order(samples$replicate[controls])]
  if (length(controls) != 3L || any(samples$cells[controls] < 10L)) {
    stop("At least ten non-targeting cells are required in each replicate")
  }
  targets <- setdiff(names(index), "non-targeting")
  if (!all(grepl("^[A-Za-z0-9_.-]+$", targets))) stop("Invalid target identifier")
  cells <- xtabs(cells ~ target_id + factor(replicate, levels = 1:3), data = samples)
  qc <- data.frame(target_id = targets, target = samples$target[match(targets, samples$target_id)],
                   cells_rep1 = as.integer(cells[targets, 1]), cells_rep2 = as.integer(cells[targets, 2]),
                   cells_rep3 = as.integer(cells[targets, 3]))
  qc$pass_cells <- apply(cells[targets, , drop = FALSE], 1L, min) >= 10L
  baseline <- rowSums(counts[, controls, drop = FALSE]) / sum(libraries[controls])
  qc$low_expression <- !targets %in% genes$gene_id[keep]
  qc$knockdown <- vapply(targets, function(id) {
    if (!id %in% names(baseline)[keep]) return(NA_real_)
    if (baseline[[id]] == 0) stop("Undefined knockdown for expressed target ", id)
    cols <- index[[id]]
    1 - sum(counts[id, cols]) / sum(libraries[cols]) / baseline[[id]]
  }, numeric(1))
  qc$included <- qc$pass_cells & (qc$low_expression | qc$knockdown >= 0.5)
  counts <- counts[keep, , drop = FALSE]
  if (!dir.exists(dirname(output))) dir.create(dirname(output), recursive = TRUE)
  stage <- tempfile(".de-", tmpdir = dirname(output))
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  dir.create(file.path(stage, "by_target"))
  fit_target <- function(id) {
    cols <- index[[id]]
    cols <- c(controls, cols[order(samples$replicate[cols])])
    table <- fit_de(counts[, cols, drop = FALSE])
    saveRDS(table, file.path(stage, "by_target", paste0(id, ".rds")))
    sum(table$FDR < 0.05 & rownames(table) != id)
  }
  selected <- targets[qc$included]
  hits <- parallel::mclapply(selected, fit_target, mc.cores = workers)
  failed <- !vapply(hits, function(x) is.numeric(x) && length(x) == 1L, logical(1))
  if (any(failed)) stop("DE failed: ", hits[[which(failed)[1]]])
  qc$de_genes <- NA_integer_
  qc$de_genes[qc$included] <- unlist(hits, use.names = FALSE)
  write_tsv <- function(x, name) {
    write.table(x, file.path(stage, name), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  write_tsv(qc, "targets.tsv")
  write_tsv(transform(genes, tested = keep), "genes.tsv")
  if (file.exists(output) || !file.rename(stage, output)) stop("Could not publish ", output)
  invisible(qc)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 2:3) stop("Usage: Rscript R/pseudobulk_de.R INPUT OUTPUT [WORKERS]")
  run_de(args[1], args[2], if (length(args) == 3L) as.integer(args[3]) else 1L)
}
