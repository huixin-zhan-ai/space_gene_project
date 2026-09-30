#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: fit_aim2_osd295.R <processed_data_dir> <output_dir>")
}

data_dir <- args[[1]]
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

counts <- read.csv(
  file.path(data_dir, "GLDS-295_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv"),
  row.names = 1,
  check.names = FALSE
)
runsheet <- read.csv(
  file.path(data_dir, "GLDS-295_rna_seq_bulkRNASeq_v2_runsheet.csv"),
  check.names = FALSE
)
annotation <- read.csv(
  file.path(data_dir, "GLDS-295_rna_seq_differential_expression_GLbulkRNAseq.csv"),
  check.names = FALSE
)

samples <- runsheet[["Sample Name"]]
if (!all(samples %in% colnames(counts))) {
  stop("Counts matrix and OSD-295 runsheet sample names do not agree")
}
counts <- counts[, samples, drop = FALSE]

age <- ifelse(runsheet[["Factor Value[Age]"]] == "6 month", "adult", "aged")
loading <- ifelse(
  runsheet[["Factor Value[Hindlimb Unloading]"]] == "Normally Loaded Control",
  "control",
  ifelse(
    runsheet[["Factor Value[Hindlimb Reloading Duration]"]] == "3 day",
    "reloaded",
    "unloaded"
  )
)
metadata <- data.frame(
  sample = samples,
  age = age,
  loading = loading,
  group = factor(paste(age, loading, sep = "_")),
  stringsAsFactors = FALSE
)
rownames(metadata) <- metadata$sample

design <- model.matrix(~ 0 + group, data = metadata)
colnames(design) <- sub("^group", "", colnames(design))
required_groups <- c("adult_control", "adult_unloaded", "aged_control")
if (!all(required_groups %in% colnames(design))) {
  stop("Expected OSD-295 groups were not found")
}

dge <- DGEList(counts = as.matrix(counts))
keep <- filterByExpr(dge, design = design, min.count = 10)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
v <- voom(dge, design, plot = FALSE)
fit <- lmFit(v, design)
contrast_matrix <- makeContrasts(
  osd295_unloading_adult = adult_unloaded - adult_control,
  osd295_aging_control = aged_control - adult_control,
  levels = design
)
fit <- contrasts.fit(fit, contrast_matrix)
fit <- eBayes(fit, robust = TRUE)

annotation_columns <- intersect(c("ENSEMBL", "SYMBOL", "GENENAME", "ENTREZID"), colnames(annotation))
annotation <- annotation[!duplicated(annotation$ENSEMBL), annotation_columns, drop = FALSE]

records <- list()
for (contrast in colnames(contrast_matrix)) {
  table <- topTable(fit, coef = contrast, number = Inf, sort.by = "none")
  table$ENSEMBL <- rownames(table)
  table <- merge(table, annotation, by = "ENSEMBL", all.x = TRUE, sort = FALSE)
  table$reference_id <- contrast
  table$effect_definition <- ifelse(
    contrast == "osd295_unloading_adult",
    "adult hindlimb unloaded minus adult normally loaded control",
    "aged normally loaded control minus adult normally loaded control"
  )
  table <- table[, c(
    "reference_id", "effect_definition", "ENSEMBL", setdiff(annotation_columns, "ENSEMBL"),
    "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"
  )]
  records[[contrast]] <- table
}
signatures <- do.call(rbind, records)
rownames(signatures) <- NULL
write.csv(signatures, file.path(output_dir, "osd295_reference_signatures_gene_level.csv"), row.names = FALSE)
write.csv(metadata, file.path(output_dir, "osd295_design.csv"), row.names = FALSE)
write.csv(
  data.frame(group = names(table(metadata$group)), n = as.integer(table(metadata$group))),
  file.path(output_dir, "osd295_group_counts.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(metric = c("input_features", "features_after_filterByExpr"), value = c(nrow(counts), nrow(dge))),
  file.path(output_dir, "osd295_model_summary.csv"),
  row.names = FALSE
)
session_text <- capture.output(sessionInfo())
session_text <- sub("BLAS/LAPACK: .*libopenblasp-r([0-9.]+)\\.so;  LAPACK", "BLAS/LAPACK: Conda OpenBLAS \\1; LAPACK", session_text)
writeLines(session_text, file.path(output_dir, "osd295_session_info.txt"))
cat("OSD-295 Aim 2 signatures complete:", nrow(dge), "features retained\n")
