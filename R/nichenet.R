#' Sparsify a NicheNet ligand-target network
#'
#' Reproduces the numerical filtering in
#' `nichenetr::prepare_ligand_target_visualization`: the global quantile of the
#' input link weights is calculated, lower scores in the full prior matrix are
#' set to zero, and all-zero target rows and ligand columns are removed. The
#' returned matrix can therefore contain positive prior links among retained
#' ligands and targets beyond the input top-250 link list.
#'
#' @param weighted_links Data frame with `ligand`, `target`, and `weight`.
#' @param ligand_target_matrix NicheNet prior matrix (targets in rows).
#' @param quantile_cutoff Global weight quantile; default 0.25.
#'
#' @return A target-by-ligand regulatory-potential matrix and its threshold.
#' @export
filter_ligand_target_links <- function(weighted_links, ligand_target_matrix,
                                       quantile_cutoff = 0.25) {
  required <- c("ligand", "target", "weight")
  if (!is.data.frame(weighted_links) || !all(required %in% names(weighted_links))) {
    abort_inferpath("'weighted_links' must contain ligand, target, and weight columns.")
  }
  m <- assert_matrix_like(ligand_target_matrix, "ligand_target_matrix")
  assert_number(quantile_cutoff, "quantile_cutoff", 0, 1)
  weighted_links <- weighted_links[stats::complete.cases(weighted_links), , drop = FALSE]
  if (!nrow(weighted_links)) {
    return(list(matrix = matrix(numeric(), nrow = 0, ncol = 0),
                threshold = NA_real_))
  }
  threshold <- unname(stats::quantile(weighted_links$weight,
                                      probs = quantile_cutoff,
                                      na.rm = TRUE, type = 7))
  ligands <- unique(as.character(weighted_links$ligand))
  targets <- unique(as.character(weighted_links$target))
  if (!all(ligands %in% colnames(m)) || !all(targets %in% rownames(m))) {
    abort_inferpath("Weighted links contain symbols absent from the prior matrix.")
  }
  prior <- m
  prior[prior < threshold] <- 0
  active <- prior[targets, ligands, drop = FALSE]
  keep_targets <- rowSums(active, na.rm = TRUE) > 0
  keep_ligands <- colSums(active, na.rm = TRUE) > 0
  active <- active[keep_targets, keep_ligands, drop = FALSE]
  list(matrix = active, threshold = threshold)
}

#' Run NicheNet for one ordered source-target domain pair
#'
#' Uses all CellChat-derived candidate ligands represented in the prior model;
#' no ligand-activity cutoff is applied. Ligand activity is evaluated with
#' NicheNet's corrected AUPR and other native metrics. Target links are the
#' intersection of the gene set of interest and each ligand's top prior targets,
#' followed by global quantile sparsification.
#'
#' @inheritParams get_geneset_of_interest
#' @param lr_pairs CellChat significant L-R table.
#' @param source_domain Source-domain identifier.
#' @param expression_log Preprocessed log-expression matrix.
#' @param domains Named sample-domain vector (names are sample identifiers).
#' @param ligand_target_matrix NicheNet prior matrix.
#' @param top_n_degs Maximum number of target-domain DEGs; default 1000.
#' @param n_targets Number of top prior targets per ligand; default 250.
#' @param quantile_cutoff Global ligand-target weight quantile; default 0.25.
#' @param min_background_samples Minimum detected target samples; default 3.
#' @param detection_threshold Detection threshold; default 1.
#'
#' @return A list with inputs, activities, weighted links, and active matrix.
#' @export
run_nichenet_pair <- function(lr_pairs, source_domain, target_domain,
                              expression_log, domains, degs,
                              ligand_target_matrix, top_n_degs = 1000,
                              n_targets = 250, quantile_cutoff = 0.25,
                              min_background_samples = 3,
                              detection_threshold = 1) {
  require_suggested("nichenetr", "NicheNet ligand activity inference")
  x <- assert_matrix_like(expression_log, "expression_log")
  m <- assert_matrix_like(ligand_target_matrix, "ligand_target_matrix")
  required <- c("source", "target", "ligand")
  if (!is.data.frame(lr_pairs) || !all(required %in% names(lr_pairs))) {
    abort_inferpath("'lr_pairs' must contain source, target, and ligand columns.")
  }
  if (is.null(names(domains)) || anyNA(domains)) {
    abort_inferpath("'domains' must be a fully named, non-missing sample-domain vector.")
  }
  pair <- lr_pairs[
    as.character(lr_pairs$source) == as.character(source_domain) &
      as.character(lr_pairs$target) == as.character(target_domain) &
      as.character(lr_pairs$source) != as.character(lr_pairs$target), , drop = FALSE]
  pair$ligand_key <- canonical_gene(pair$ligand)
  pair <- pair[pair$ligand_key %in% colnames(m), , drop = FALSE]
  if (!nrow(pair)) {
    return(list(status = "no_supported_ligands", lr_pairs = pair,
                ligand_activities = NULL, weighted_links = empty_weighted_links(),
                active_matrix = matrix(numeric(), nrow = 0, ncol = 0),
                threshold = NA_real_))
  }
  target_samples <- names(domains)[as.character(domains) == as.character(target_domain)]
  background <- get_background_genes(
    x, target_samples, detection_threshold = detection_threshold,
    min_samples = min_background_samples, uppercase = TRUE
  )
  geneset <- get_geneset_of_interest(degs, target_domain, m, top_n = top_n_degs)
  if (!length(geneset)) {
    return(list(status = "no_geneset", lr_pairs = pair,
                background_genes = background, geneset = geneset,
                ligand_activities = NULL, weighted_links = empty_weighted_links(),
                active_matrix = matrix(numeric(), nrow = 0, ncol = 0),
                threshold = NA_real_))
  }
  ligands <- unique(pair$ligand_key)
  activities <- nichenetr::predict_ligand_activities(
    geneset = geneset, background_expressed_genes = background,
    ligand_target_matrix = m, potential_ligands = ligands,
    single = TRUE
  )
  n_targets <- assert_count(n_targets, "n_targets")
  links <- lapply(activities$test_ligand, function(ligand) {
    as.data.frame(nichenetr::get_weighted_ligand_target_links(
      ligand = ligand, geneset = geneset,
      ligand_target_matrix = m, n = n_targets
    ), stringsAsFactors = FALSE)
  })
  links <- bind_rows_base(links)
  if (is.null(links)) links <- empty_weighted_links()
  links <- links[stats::complete.cases(links), , drop = FALSE]
  filtered <- filter_ligand_target_links(links, m, quantile_cutoff)
  status <- if (nrow(filtered$matrix)) "ok" else "no_active_links"
  list(
    status = status, source_domain = source_domain,
    target_domain = target_domain, lr_pairs = pair,
    background_genes = background, geneset = geneset,
    ligand_activities = as.data.frame(activities),
    weighted_links = links, active_matrix = filtered$matrix,
    threshold = filtered$threshold
  )
}
