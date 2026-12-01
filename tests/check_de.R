suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
samples <- read.delim(file.path(args[1], "samples.tsv"))
genes <- read.delim(file.path(args[1], "genes.tsv"))
counts <- matrix(readBin(file.path(args[1], "counts.i32"), integer(),
                         n = nrow(genes) * nrow(samples), endian = "little"),
                 nrow = nrow(genes), dimnames = list(genes$gene_id, NULL))
keep <- filterByExpr(counts, group = samples$target_id)
cols <- which(samples$target_id %in% c("strong", "non-targeting"))
meta <- samples[cols, ]
design <- model.matrix(~ factor(replicate) + target_id, meta)
y <- normLibSizes(DGEList(counts[keep, cols]))
fit <- glmQLFit(estimateDisp(y, design), design)
ref <- topTags(glmQLFTest(fit, coef = "target_idstrong"), n = Inf, sort.by = "none")$table
actual <- readRDS(file.path(args[2], "by_target", "strong.rds"))
qc <- read.delim(file.path(args[2], "targets.tsv"))
stopifnot(isTRUE(all.equal(actual, ref)), actual["strong", "FDR"] < 0.05,
          actual["g2", "logFC"] > 0,
          qc$de_genes[qc$target_id == "strong"] == sum(ref$FDR < 0.05) - 1L)
