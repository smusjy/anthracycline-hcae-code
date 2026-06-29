args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else getwd()
source(file.path(script_dir, "_common.R"))

tcga_expr_path <- path_project("data", "raw", "transcriptomics", "tcga_fpkm_matrix.rds")
tcga_annotation_path <- path_project("data", "raw", "transcriptomics", "tcga_sample_annotation.csv")
gene_sets_path <- path_project("data", "raw", "transcriptomics", "gene_sets.rds")
ror_path <- path_project("data", "raw", "transcriptomics", "cancer_type_ror.csv")

if (all(file.exists(c(tcga_expr_path, tcga_annotation_path, gene_sets_path, ror_path)))) {
  expr_fpkm <- readRDS(tcga_expr_path)
  annotation <- read_table_auto(tcga_annotation_path)
  gene_sets <- readRDS(gene_sets_path)
  cancer_ror <- read_table_auto(ror_path)

  expr_tpm <- fpkm_to_tpm(expr_fpkm)
  scores <- run_ssgsea(expr_tpm, gene_sets)
  scores_by_cancer <- mean_pathway_score_by_group(scores, annotation, sample_col = "sample_id", group_col = "cancer_type")

  pathway <- "Prostacyclin Signalling Through Prostacyclin Receptor"
  correlation <- correlate_pathway_with_ror(scores_by_cancer, cancer_ror, pathway = pathway)

  write_table(
    correlation$data,
    path_project("results", "tables", "tcga_prostacyclin_ror_correlation.csv")
  )
  write_table(
    data.frame(pathway = pathway, spearman_r = correlation$estimate, p_value = correlation$p_value),
    path_project("results", "tables", "tcga_prostacyclin_correlation_summary.csv")
  )
} else {
  message("Transcriptomic inputs were not found. See README for expected optional inputs.")
}

ranked_gene_paths <- list.files(
  path_project("data", "raw", "transcriptomics"),
  pattern = "ranked_genes.*\\.rds$",
  full.names = TRUE
)

if (length(ranked_gene_paths) > 0 && file.exists(gene_sets_path)) {
  gene_sets <- readRDS(gene_sets_path)
  for (ranked_path in ranked_gene_paths) {
    ranked <- readRDS(ranked_path)
    fgsea_result <- run_fgsea_ranked(ranked, gene_sets)
    out_name <- paste0(tools::file_path_sans_ext(basename(ranked_path)), "_fgsea.csv")
    write_table(as.data.frame(fgsea_result), path_project("results", "tables", out_name))
  }
}
