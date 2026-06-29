fpkm_to_tpm <- function(fpkm_matrix) {
  fpkm_matrix <- as.matrix(fpkm_matrix)
  scale <- colSums(fpkm_matrix, na.rm = TRUE) / 1e6
  sweep(fpkm_matrix, 2, scale, "/")
}

run_ssgsea <- function(expr_matrix, gene_sets) {
  ensure_packages("GSVA")
  if ("gsvaParam" %in% getNamespaceExports("GSVA")) {
    param <- GSVA::gsvaParam(as.matrix(expr_matrix), gene_sets, kcdf = "Gaussian")
    return(GSVA::gsva(param))
  }
  GSVA::gsva(as.matrix(expr_matrix), gene_sets, method = "ssgsea", kcdf = "Gaussian")
}

mean_pathway_score_by_group <- function(score_matrix, sample_annotation, sample_col, group_col) {
  require_columns(sample_annotation, c(sample_col, group_col), "sample_annotation")
  common <- intersect(colnames(score_matrix), sample_annotation[[sample_col]])
  score_matrix <- score_matrix[, common, drop = FALSE]
  annotation <- sample_annotation[match(common, sample_annotation[[sample_col]]), , drop = FALSE]

  groups <- sort(unique(stats::na.omit(annotation[[group_col]])))
  out <- sapply(groups, function(g) {
    rowMeans(score_matrix[, annotation[[group_col]] == g, drop = FALSE], na.rm = TRUE)
  })
  as.data.frame(out, check.names = FALSE)
}

correlate_pathway_with_ror <- function(pathway_scores,
                                       ror_table,
                                       pathway,
                                       cancer_col = "cancer_type",
                                       ror_col = "ROR") {
  require_columns(ror_table, c(cancer_col, ror_col), "ror_table")
  if (!(pathway %in% rownames(pathway_scores))) {
    stop("Pathway not found in score matrix: ", pathway, call. = FALSE)
  }

  score <- data.frame(
    cancer_type = colnames(pathway_scores),
    pathway_score = as.numeric(pathway_scores[pathway, ]),
    stringsAsFactors = FALSE
  )
  names(score)[1] <- cancer_col
  merged <- merge(ror_table, score, by = cancer_col)
  test <- stats::cor.test(merged[[ror_col]], merged$pathway_score, method = "spearman", exact = FALSE)
  list(data = merged, estimate = unname(test$estimate), p_value = test$p.value)
}

run_fgsea_ranked <- function(ranked_vector, gene_sets, min_size = 10, max_size = 500) {
  ensure_packages("fgsea")
  ranked_vector <- ranked_vector[is.finite(ranked_vector)]
  ranked_vector <- sort(ranked_vector, decreasing = TRUE)
  fgsea::fgsea(
    pathways = gene_sets,
    stats = ranked_vector,
    minSize = min_size,
    maxSize = max_size
  )
}

