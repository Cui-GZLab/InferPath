#' Transform and filter an expression matrix
#'
#' Converts TPM-like expression to `log2(TPM + 1)` and retains genes whose
#' transformed expression exceeds a detection threshold in a minimum number of
#' samples. The InferPath defaults reproduce the original stage-level filter:
#' `log2(TPM + 1) > 1` in at least two samples.
#'
#' @param expression A genes-by-samples numeric matrix or data frame.
#' @param log_input Whether `expression` is already log2(x + 1) transformed.
#' @param detection_threshold Detection threshold on the transformed scale.
#' @param min_samples Minimum number of detected samples per gene.
#'
#' @return A numeric genes-by-samples matrix.
#' @export
preprocess_expression <- function(expression, log_input = FALSE,
                                  detection_threshold = 1, min_samples = 2) {
  x <- assert_matrix_like(expression, "expression")
  assert_number(detection_threshold, "detection_threshold")
  min_samples <- assert_count(min_samples, "min_samples")
  if (min_samples > ncol(x)) {
    abort_inferpath("'min_samples' cannot exceed the number of samples.")
  }
  if (!log_input && any(x < 0, na.rm = TRUE)) {
    abort_inferpath("Non-log expression values must be non-negative.")
  }
  if (!log_input) x <- log2(x + 1)
  keep <- rowSums(x > detection_threshold, na.rm = TRUE) >= min_samples
  x <- x[keep, , drop = FALSE]
  incomplete <- !stats::complete.cases(x)
  if (any(incomplete)) {
    warning("Removing genes containing missing or non-finite expression values.")
    x <- x[!incomplete, , drop = FALSE]
  }
  if (!nrow(x)) abort_inferpath("No genes remain after expression filtering.")
  x
}

#' Define expressed background genes in a target domain
#'
#' @param expression_log A log2(x + 1)-transformed genes-by-samples matrix.
#' @param target_samples Sample identifiers belonging to the target domain.
#' @param detection_threshold Detection threshold; default 1.
#' @param min_samples Minimum number of target samples; default 3.
#' @param uppercase Convert symbols to upper case for NicheNet v1 matching.
#'
#' @return A character vector of background gene symbols.
#' @export
get_background_genes <- function(expression_log, target_samples,
                                 detection_threshold = 1, min_samples = 3,
                                 uppercase = TRUE) {
  x <- assert_matrix_like(expression_log, "expression_log")
  target_samples <- intersect(target_samples, colnames(x))
  if (!length(target_samples)) {
    abort_inferpath("None of the target samples occurs in 'expression_log'.")
  }
  min_samples <- assert_count(min_samples, "min_samples")
  if (min_samples > length(target_samples)) {
    abort_inferpath("'min_samples' exceeds the number of target samples.")
  }
  detected <- rowSums(
    x[, target_samples, drop = FALSE] > detection_threshold,
    na.rm = TRUE
  ) >= min_samples
  genes <- rownames(x)[detected]
  if (uppercase) genes <- canonical_gene(genes)
  unique(genes)
}

#' Define the target-domain gene set of interest
#'
#' Differentially expressed genes are ordered by decreasing `avg_log2FC`, the
#' first `top_n` entries are selected, and symbols present in the NicheNet
#' ligand-target matrix are retained.
#'
#' @param degs A data frame containing `domain`, `gene`, and `avg_log2FC`.
#' @param target_domain Target-domain identifier.
#' @param ligand_target_matrix NicheNet matrix with target genes in rows.
#' @param top_n Maximum number of DEGs; default 1000.
#'
#' @return A character vector of upper-case gene symbols.
#' @export
get_geneset_of_interest <- function(degs, target_domain,
                                    ligand_target_matrix, top_n = 1000) {
  required <- c("domain", "gene", "avg_log2FC")
  if (!is.data.frame(degs) || !all(required %in% names(degs))) {
    abort_inferpath("'degs' must contain: ", paste(required, collapse = ", "), ".")
  }
  top_n <- assert_count(top_n, "top_n")
  m <- assert_matrix_like(ligand_target_matrix, "ligand_target_matrix")
  index <- which(as.character(degs$domain) == as.character(target_domain))
  if (!length(index)) return(character())
  index <- index[order(-as.numeric(degs$avg_log2FC[index]), seq_along(index))]
  index <- index[seq_len(min(top_n, length(index)))]
  genes <- unique(canonical_gene(degs$gene[index]))
  intersect(genes, rownames(m))
}
