source("R/conservation.R")

correlation <- function(d, partial) {
  if (!partial) return(cor(d$effect_norm, d$gene_effect, method = "spearman"))
  covariates <- cbind(1, rank(d$cells), rank(d$baseline_log_cpm), rank(d$knockdown))
  residuals <- lm.fit(covariates, cbind(rank(d$effect_norm), rank(d$gene_effect)))$residuals
  cor(residuals[, 1], residuals[, 2])
}

bootstrap <- function(d, partial = FALSE) {
  stopifnot(nrow(d) > 3, all(is.finite(d$effect_norm)), all(is.finite(d$gene_effect)))
  set.seed(20261117)
  draws <- replicate(2000, correlation(d[sample.int(nrow(d), replace = TRUE), ], partial))
  stopifnot(all(is.finite(draws)))
  ci <- unname(quantile(draws, c(0.025, 0.975)))
  data.frame(targets = nrow(d), rho = correlation(d, partial), lower = ci[1], upper = ci[2])
}

read_effects <- function(model_file, effect_file) {
  m <- read.csv(model_file, check.names = FALSE)
  e <- data.table::fread(effect_file, check.names = FALSE, data.table = FALSE)
  model_ids <- e[[1]]
  k562 <- "ACH-000551"
  stopifnot(!anyDuplicated(model_ids), !anyDuplicated(m$ModelID), k562 %in% model_ids,
            any(m$ModelID == k562 & gsub("[^A-Z0-9]", "", toupper(m$CellLineName)) == "K562"))
  names_cols <- intersect(c("CellLineName", "StrippedCellLineName", "CCLEName", "Aliases",
                            "ModelName", "Comments"), names(m))
  rpe <- Reduce(`|`, lapply(m[names_cols], function(x) grepl("RPE[ _-]*1([^0-9]|$)", x, ignore.case = TRUE)))
  rpe_ids <- m$ModelID[rpe]
  if ("ParentModelID" %in% names(m)) repeat {
    children <- setdiff(m$ModelID[m$ParentModelID %in% rpe_ids], rpe_ids)
    if (!length(children)) break
    rpe_ids <- c(rpe_ids, children)
  }
  matches <- intersect(rpe_ids, model_ids)
  genes <- names(e)[-1]
  stopifnot(all(grepl(" \\([0-9]+\\)$", genes)))
  symbols <- sub(" \\([0-9]+\\)$", "", genes)
  entrez <- sub(".* \\(([0-9]+)\\)$", "\\1", genes)
  stopifnot(!anyDuplicated(entrez))
  extract <- function(id) setNames(as.numeric(unlist(e[match(id, model_ids), -1L], use.names = FALSE)), entrez)
  list(symbols = setNames(symbols, entrez), k562 = extract(k562),
       rpe1 = lapply(setNames(matches, matches), extract),
       model_check = data.frame(ModelID = rpe_ids, cell_line = m$CellLineName[match(rpe_ids, m$ModelID)],
                                has_effect_row = rpe_ids %in% model_ids))
}

depmap_ids <- function(targets, hgnc, symbols) {
  map <- hgnc[nzchar(hgnc$ensembl_gene_id) & nzchar(hgnc$entrez_id), ]
  ambiguous <- map$ensembl_gene_id[duplicated(map$ensembl_gene_id)]
  if (any(targets$target_id %in% ambiguous)) stop("Ambiguous HGNC Ensembl ID in study targets")
  ids <- map$entrez_id[match(targets$target_id, map$ensembl_gene_id)]
  missing <- is.na(ids)
  if (any(targets$target[missing] %in% symbols[duplicated(symbols)])) stop("Ambiguous DepMap gene symbol")
  ids[missing] <- names(symbols)[match(targets$target[missing], symbols)]
  if (anyDuplicated(ids[ids %in% names(symbols)])) stop("Multiple study targets map to one DepMap gene")
  ids
}

run_dependency <- function(metrics, models, effects, h3, controls, out,
                           hgnc_file = "data/raw/hgnc_complete_set.txt") {
  require_controls(controls)
  stopifnot(!file.exists(out))
  d <- read.delim(metrics)
  dep <- read_effects(models, effects)
  hgnc <- data.table::fread(hgnc_file, select = c("ensembl_gene_id", "entrez_id"),
                            colClasses = "character", na.strings = NULL, data.table = FALSE)
  d$entrez_id <- depmap_ids(d, hgnc, dep$symbols)
  d$gene_effect <- unname(dep$k562[d$entrez_id])
  cutoffs <- c(0.5, 0.3, 0.7)
  summaries <- lapply(cutoffs, function(cutoff) {
    pass <- d$pass_cells & (d$low_expression | d$knockdown >= cutoff)
    cohort <- d[pass & is.finite(d$gene_effect), ]
    a <- bootstrap(cohort)
    b <- bootstrap(cohort[!cohort$low_expression, ], partial = TRUE)
    data.frame(knockdown_cutoff = cutoff, test = c("A", "B"), rbind(a, b),
               supported = a$upper < 0 && b$upper < 0)
  })
  cohort <- d[d$included & is.finite(d$gene_effect), ]
  q <- c(0.25, 0.75)
  dep_q <- quantile(cohort$gene_effect, q)
  norm_q <- quantile(cohort$effect_norm, q)
  cohort$group <- NA_integer_
  cohort$group[cohort$gene_effect <= dep_q[1] & cohort$effect_norm <= norm_q[1]] <- 1L
  cohort$group[cohort$gene_effect >= dep_q[2] & cohort$effect_norm >= norm_q[2]] <- 2L
  sets <- gene_sets()
  ora <- lapply(1:2, function(group) {
    ids <- cohort$target_id[which(cohort$group == group)]
    enrichment(sets, ids, cohort$target_id)
  })
  rpe <- NULL
  if (length(dep$rpe1)) {
    cons <- read.delim(h3)
    ids <- depmap_ids(cons, hgnc, dep$symbols)
    rpe <- do.call(rbind, lapply(names(dep$rpe1), function(model) {
      delta <- abs(dep$k562[ids] - dep$rpe1[[model]][ids])
      x <- data.frame(effect_norm = cons$score, gene_effect = unname(delta))
      cbind(model_id = model, bootstrap(x[is.finite(x$gene_effect), ]))
    }))
  }
  dir.create(out, recursive = TRUE)
  write_tsv(d, file.path(out, "targets.tsv"))
  write_tsv(do.call(rbind, summaries), file.path(out, "H1.tsv"))
  write_tsv(cohort[!is.na(cohort$group), c("target_id", "target", "gene_effect", "effect_norm", "group")],
            file.path(out, "discordant_targets.tsv"))
  for (i in 1:2) write_tsv(ora[[i]][ora[[i]]$padj < 0.05, ], file.path(out, paste0("H2_group", i, ".tsv")))
  write_tsv(dep$model_check, file.path(out, "RPE1_models.tsv"))
  if (!is.null(rpe)) write_tsv(rpe, file.path(out, "RPE1_dependency.tsv"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 6L) stop("Usage: Rscript R/dependency.R METRICS MODELS EFFECTS H3_SCORES CONTROLS OUT")
  do.call(run_dependency, as.list(args))
}
