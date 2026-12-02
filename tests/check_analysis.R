source("R/dependency.R")

set.seed(16)
n <- 80
d <- data.frame(cells = sample(25:120, n), baseline_log_cpm = rnorm(n), knockdown = runif(n))
d$effect_norm <- d$cells + rnorm(n, sd = 20)
d$gene_effect <- -d$effect_norm
b <- bootstrap(d, TRUE)
stopifnot(all.equal(c(b$rho, b$lower, b$upper), rep(-1, 3)))

a <- matrix(1:15, nrow = 5, dimnames = list(letters[1:5], c("a", "b", "c")))
a["a", "a"] <- 500
a["b", "b"] <- -500
stopifnot(pair_scores(a, matrix(c("a", "b"), nrow = 2)) == 1)
keep <- colnames(a)
s <- list(qc = data.frame(target_id = keep, target = toupper(keep), pass_cells = TRUE,
          low_expression = c(FALSE, TRUE, FALSE), knockdown = c(.9, NA, .85), effect_norm = 3),
          folds = a, floor = 2)
stopifnot(identical(conservation(s, s, .5)$scores$target_id, keep),
          identical(conservation(s, s, .8)$scores$target_id, c("a", "c")))
tmp <- tempfile()
dir.create(tmp)
models <- data.frame(ModelID = c("ACH-000551", "parent", "child"), CellLineName = c("K-562", "RPE-1", "subclone"),
                     ParentModelID = c(NA, NA, "parent"))
write.csv(models, file.path(tmp, "Model.csv"), row.names = FALSE)
effects <- data.frame(ModelID = c("ACH-000551", "parent", "child"), check.names = FALSE,
                      "MYC (4609)" = c(-1, -.2, -.5))
write.csv(effects, file.path(tmp, "effects.csv"), row.names = FALSE)
x <- read_effects(file.path(tmp, "Model.csv"), file.path(tmp, "effects.csv"))
stopifnot(identical(names(x$rpe1), c("parent", "child")), x$k562[["4609"]] == -1,
          x$rpe1$parent[["4609"]] == -.2, x$rpe1$child[["4609"]] == -.5)
genes <- data.frame(target_id = c("ENSG1", "unmapped"), target = c("old_name", "AB"))
map <- data.frame(ensembl_gene_id = "ENSG1", entrez_id = "4609")
stopifnot(identical(depmap_ids(genes, map, c(x$symbols, "21" = "AB")), c("4609", "21")))
unlink(tmp, recursive = TRUE)

fit <- compare_profiles(s, s, c("a", "c"), .5)
stopifnot(nrow(fit$null) == 10000, all(fit$null$k562 != fit$null$rpe1),
          setequal(fit$null$rpe1, fit$scores$target_id),
          isTRUE(all.equal(unname(quantile(fit$null$score, .95)), fit$summary$null_95)))
