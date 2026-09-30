#!/usr/bin/env Rscript
# Fit one replicated two-group count contrast with edgeR + limma-voom.

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: fit_aim2_geo.R counts.csv metadata.csv reference_id output.csv")
counts_path <- args[[1]]
metadata_path <- args[[2]]
reference_id <- args[[3]]
output_path <- args[[4]]

counts_table <- read.csv(counts_path, check.names = FALSE)
gene_column <- names(counts_table)[[1]]
gene_ids <- as.character(counts_table[[gene_column]])
counts <- as.matrix(counts_table[, -1, drop = FALSE])
storage.mode(counts) <- "integer"
rownames(counts) <- gene_ids
metadata <- read.csv(metadata_path, stringsAsFactors = FALSE)
metadata <- metadata[match(colnames(counts), metadata$sample), ]
if (anyNA(metadata$sample) || !identical(metadata$sample, colnames(counts))) stop("Count/metadata sample mismatch")
metadata$group <- factor(metadata$group, levels = c("control", "treated"))
if (any(table(metadata$group) < 3L)) stop("At least three biological replicates are required per group")

dge <- DGEList(counts = counts)
keep <- filterByExpr(dge, group = metadata$group)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
design <- model.matrix(~ metadata$group)
fit <- eBayes(lmFit(voom(dge, design, plot = FALSE), design), robust = TRUE)
result <- topTable(fit, coef = "metadata$grouptreated", number = Inf, sort.by = "none")
result[[gene_column]] <- rownames(result)
result$reference_id <- reference_id
result$n_control <- sum(metadata$group == "control")
result$n_treated <- sum(metadata$group == "treated")
result <- result[, c("reference_id", gene_column, "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "n_control", "n_treated")]
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write.csv(result, output_path, row.names = FALSE, na = "")
