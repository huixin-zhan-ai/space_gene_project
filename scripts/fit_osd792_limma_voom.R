#!/usr/bin/env Rscript

# Fit the proposal-specified OSD-792 factorial model with edgeR/limma-voom.
# This script is invoked by analyze_aim1.py and has one responsibility: produce
# moderated gene-level radiation, microgravity, and interaction statistics.

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: fit_osd792_limma_voom.R <processed_data_dir> <output_dir>")
}

data_dir <- args[[1]]
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

counts_path <- file.path(data_dir, "GLDS-688_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv")
runsheet_path <- file.path(data_dir, "GLDS-688_rna_seq_bulkRNASeq_v2_runsheet.csv")
annotation_path <- file.path(data_dir, "GLDS-688_rna_seq_differential_expression_GLbulkRNAseq.csv")

counts <- read.csv(counts_path, row.names = 1, check.names = FALSE)
runsheet <- read.csv(runsheet_path, check.names = FALSE)
annotation <- read.csv(annotation_path, check.names = FALSE)

sample_names <- runsheet[["Sample Name"]]
if (!all(sample_names %in% colnames(counts))) {
  stop("Counts matrix and OSD-792 runsheet sample names do not agree")
}
counts <- counts[, sample_names, drop = FALSE]

metadata <- data.frame(
  sample = sample_names,
  radiation = as.integer(runsheet[["Factor Value[Ionizing Radiation]"]] != "non-irradiated"),
  microgravity = as.integer(runsheet[["Factor Value[Microgravity Simulation]"]] != "1G on Earth"),
  stringsAsFactors = FALSE
)
metadata$interaction <- metadata$radiation * metadata$microgravity
rownames(metadata) <- metadata$sample

design <- model.matrix(~ radiation * microgravity, data = metadata)
colnames(design) <- c("intercept", "radiation", "microgravity", "interaction")

dge <- DGEList(counts = as.matrix(counts))
group <- interaction(metadata$radiation, metadata$microgravity, drop = TRUE)
keep <- filterByExpr(dge, group = group, min.count = 10)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")

voom_fit <- voom(dge, design, plot = FALSE)
fit <- lmFit(voom_fit, design)
fit <- eBayes(fit, robust = TRUE)

effects <- c("radiation", "microgravity", "interaction")
result <- data.frame(
  ENSEMBL = rownames(fit$coefficients),
  ave_logCPM = fit$Amean,
  stringsAsFactors = FALSE
)

for (effect in effects) {
  index <- match(effect, colnames(fit$coefficients))
  result[[paste0("beta_", effect)]] <- fit$coefficients[, index]
  result[[paste0("t_", effect)]] <- fit$t[, index]
  result[[paste0("pvalue_", effect)]] <- fit$p.value[, index]
  result[[paste0("fdr_", effect)]] <- p.adjust(fit$p.value[, index], method = "BH")
}

annotation_columns <- c("ENSEMBL", "SYMBOL", "GENENAME", "ENTREZID")
annotation <- annotation[!duplicated(annotation$ENSEMBL), annotation_columns]
annotation <- annotation[match(result$ENSEMBL, annotation$ENSEMBL), ]
result <- cbind(result, annotation[, setdiff(annotation_columns, "ENSEMBL"), drop = FALSE])

effect_fdr <- as.matrix(result[, paste0("fdr_", effects)])
effect_size <- abs(as.matrix(result[, paste0("beta_", effects)]))
eligible <- effect_fdr < 0.05 & effect_size >= 0.30
effect_labels <- c("radiation-dominant", "microgravity-dominant", "interaction-dominant")
classification <- rep("non-responsive", nrow(result))
dominant_index <- max.col(ifelse(eligible, effect_size, -Inf), ties.method = "first")
has_effect <- rowSums(eligible) > 0
classification[has_effect] <- effect_labels[dominant_index[has_effect]]
result$atlas_classification <- classification
result$n_supported_effects <- rowSums(eligible)
result$multi_axis_response <- rowSums(eligible) > 1

result <- result[order(result$atlas_classification, result$fdr_microgravity), ]
write.csv(result, file.path(output_dir, "disentanglement_atlas_gene_level.csv"), row.names = FALSE)
write.csv(metadata, file.path(output_dir, "osd792_design_matrix.csv"), row.names = FALSE)

sample_qc <- data.frame(
  sample = colnames(dge),
  library_size = dge$samples$lib.size,
  TMM_normalization_factor = dge$samples$norm.factors,
  effective_library_size = dge$samples$lib.size * dge$samples$norm.factors,
  stringsAsFactors = FALSE
)
write.csv(sample_qc, file.path(output_dir, "osd792_limma_voom_sample_qc.csv"), row.names = FALSE)

summary <- data.frame(
  metric = c("input_features", "features_after_filterByExpr", paste0("classification_", effect_labels), "classification_non-responsive", "multi_axis_response"),
  value = c(
    nrow(counts),
    nrow(result),
    as.integer(table(factor(result$atlas_classification, levels = c(effect_labels, "non-responsive")))),
    sum(result$multi_axis_response)
  )
)
write.csv(summary, file.path(output_dir, "osd792_limma_voom_summary.csv"), row.names = FALSE)

sink(file.path(output_dir, "limma_voom_session_info.txt"))
sessionInfo()
sink()

cat("limma-voom model complete:", nrow(result), "features retained\n")
