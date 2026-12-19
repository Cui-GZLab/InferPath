#' Construct stage-transition regulons from pySCENIC adjacencies
#'
#' @param adjacency A pySCENIC adjacency data frame or CSV path containing `TF`,
#'   `target`, and `importance` columns.
#' @param stage_transition Transition label appended as `TF__stage_transition`.
#' @param importance_cutoff Retain TF-target edges with importance strictly
#'   greater than this value; default 1.
#' @param auc_regulons Optional TF identifiers present in the AUCell output.
#'   If supplied, regulons are restricted to these identifiers.
#'
#' @return A named list of target-gene vectors.
#' @export
construct_pyscenic_regulons <- function(adjacency, stage_transition,
                                        importance_cutoff = 1,
                                        auc_regulons = NULL) {
  if (is.character(adjacency) && length(adjacency) == 1L) {
    adjacency <- utils::read.csv(adjacency, stringsAsFactors = FALSE)
  }
  required <- c("TF", "target", "importance")
  if (!is.data.frame(adjacency) || !all(required %in% names(adjacency))) {
    abort_inferpath("'adjacency' must contain TF, target, and importance columns.")
  }
  if (length(stage_transition) != 1L || is.na(stage_transition) ||
      !nzchar(stage_transition)) {
    abort_inferpath("'stage_transition' must be one non-empty string.")
  }
  assert_number(importance_cutoff, "importance_cutoff")
  keep <- adjacency$importance > importance_cutoff
  adjacency <- adjacency[keep, , drop = FALSE]
  tfs <- unique(as.character(adjacency$TF))
  if (!is.null(auc_regulons)) {
    auc_regulons <- sub("\\(\\+\\)$", "", as.character(auc_regulons))
    tfs <- intersect(tfs, auc_regulons)
  }
  regulons <- lapply(tfs, function(tf) {
    unique(as.character(adjacency$target[adjacency$TF == tf]))
  })
  names(regulons) <- paste0(tfs, "__", stage_transition)
  regulons
}

#' Integrate NicheNet targets with pySCENIC regulons
#'
#' For each stage-associated regulon containing at least one active NicheNet
#' target, InferPath calculates (i) the fraction of all regulon targets present
#' among active targets and (ii) mean regulon AUCell activity across target
#' domain samples. By default, regulon-target pairs above the third quartile of
#' the pair-level target-fraction distribution are retained. This reproduces
#' the original implementation, in which a regulon's fraction is repeated for
#' each of its active targets before calculating the quartile.
#'
#' @param active_matrix Target-by-ligand matrix from
#'   `filter_ligand_target_links`.
#' @param regulons Named list of regulon target-gene vectors.
#' @param regulon_auc Regulon-by-sample AUCell matrix.
#' @param target_samples Samples belonging to the target domain.
#' @param stage Optional fixed string used to select stage-associated regulons,
#'   e.g. `"E5.5"` selects names containing that string.
#' @param regulon_quantile Pair-level target-fraction quantile; default 0.75.
#' @param filter Whether to apply the strict `ratio > quantile` filter.
#'
#' @return A list containing all and selected regulon-target pairs, regulon
#'   scores, the numerical threshold, and matched target lists.
#' @export
integrate_regulons <- function(active_matrix, regulons, regulon_auc,
                               target_samples, stage = NULL,
                               regulon_quantile = 0.75, filter = TRUE) {
  m <- assert_matrix_like(active_matrix, "active_matrix", require_names = FALSE)
  if (!is.list(regulons) || is.null(names(regulons)) ||
      any(!nzchar(names(regulons)))) {
    abort_inferpath("'regulons' must be a fully named list of gene vectors.")
  }
  if (anyDuplicated(names(regulons))) abort_inferpath("Regulon names must be unique.")
  auc <- assert_matrix_like(regulon_auc, "regulon_auc")
  assert_number(regulon_quantile, "regulon_quantile", 0, 1)
  if (!is.null(stage)) {
    regulons <- regulons[grepl(stage, names(regulons), fixed = TRUE)]
  }
  missing_samples <- setdiff(target_samples, colnames(auc))
  if (length(missing_samples)) {
    abort_inferpath("Target samples absent from 'regulon_auc': ",
                    paste(utils::head(missing_samples), collapse = ", "), ".")
  }
  active_targets <- canonical_gene(rownames(m))
  if (!length(active_targets) || !length(regulons)) {
    return(list(all_pairs = data.frame(), selected_pairs = data.frame(),
                scores = data.frame(), threshold = NA_real_,
                target_only = list(), retained_regulons = list()))
  }
  target_only <- lapply(regulons, function(genes) {
    intersect(canonical_gene(genes), active_targets)
  })
  target_only <- target_only[lengths(target_only) > 0L]
  if (!length(target_only)) {
    return(list(all_pairs = data.frame(), selected_pairs = data.frame(),
                scores = data.frame(), threshold = NA_real_,
                target_only = target_only, retained_regulons = list()))
  }
  missing_regulons <- setdiff(names(target_only), rownames(auc))
  if (length(missing_regulons)) {
    abort_inferpath("Regulons absent from 'regulon_auc': ",
                    paste(utils::head(missing_regulons), collapse = ", "), ".")
  }
  retained <- regulons[names(target_only)]
  scores <- data.frame(
    regulon = names(retained),
    n_shared_targets = lengths(target_only),
    n_regulon_targets = lengths(retained),
    regulon_target_ratio = lengths(target_only) / lengths(retained),
    regulon_mean_auc = rowMeans(
      auc[names(retained), target_samples, drop = FALSE], na.rm = FALSE
    ),
    stringsAsFactors = FALSE
  )
  pairs <- lapply(names(target_only), function(regulon) {
    data.frame(
      target_gene = target_only[[regulon]], regulon = regulon,
      stringsAsFactors = FALSE
    )
  })
  pairs <- bind_rows_base(pairs)
  score_index <- match(pairs$regulon, scores$regulon)
  pairs <- cbind(pairs, scores[score_index, setdiff(names(scores), "regulon"),
                               drop = FALSE])
  rownames(pairs) <- NULL
  threshold <- unname(stats::quantile(pairs$regulon_target_ratio,
                                      probs = regulon_quantile,
                                      na.rm = TRUE, type = 7))
  selected <- if (filter) {
    pairs[pairs$regulon_target_ratio > threshold, , drop = FALSE]
  } else {
    pairs
  }
  list(
    all_pairs = pairs, selected_pairs = selected, scores = scores,
    threshold = threshold, target_only = target_only,
    retained_regulons = retained
  )
}
