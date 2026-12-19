#' Run the complete InferPath integration algorithm
#'
#' @param expression TPM-like genes-by-samples matrix (or an already
#'   log-transformed matrix when `log_input = TRUE`).
#' @param meta Sample metadata. Sample identifiers are taken from `sample_col`
#'   when present, otherwise from row names.
#' @param degs Domain-level differential-expression table.
#' @param ligand_target_matrix NicheNet ligand-target prior matrix.
#' @param regulons Named list of pySCENIC regulon target genes.
#' @param regulon_auc Regulon-by-sample AUCell matrix.
#' @param stage Fixed string selecting samples (`stage_col`), stage DEGs
#'   (`stg.clus` when present), and stage-associated regulons.
#' @param sample_col,domain_col,stage_col Metadata column names.
#' @param cellchat Optional precomputed CellChat object. Supplying it skips
#'   communication inference but preserves all downstream InferPath steps.
#' @param database Optional CellChat database; defaults to `CellChatDB.mouse`.
#' @param log_input Whether expression is already log2(x + 1) transformed.
#' @param workers CellChat workers; default 1.
#' @param top_n_degs Maximum target-domain DEGs; default 1000.
#' @param n_targets Top prior targets per ligand; default 250.
#' @param ligand_target_quantile Global ligand-target weight quantile; default
#'   0.25.
#' @param regulon_quantile Regulon-target pair fraction quantile; default 0.75.
#' @param min_cells Minimum samples per domain for CellChat; default 3.
#' @param pval_threshold CellChat significance threshold; default 0.05.
#' @param nboot CellChat permutations; default 100.
#' @param seed_use CellChat random seed; default 1.
#' @param detection_threshold Expression detection threshold; default 1.
#' @param min_samples_stage Stage-level detection count; default 2.
#' @param min_samples_target Target-domain detection count; default 3.
#' @param output_dir Optional directory in which to save standardized outputs.
#' @param verbose Print pair-level progress.
#'
#' @return An `inferpath_result` object containing parameters, CellChat output,
#'   pair-level results, complete paths, graph edges, and provenance.
#' @export
infer_path <- function(expression, meta, degs, ligand_target_matrix,
                       regulons, regulon_auc, stage,
                       sample_col = "stname", domain_col = "domain",
                       stage_col = "orig.ident", cellchat = NULL,
                       database = NULL, log_input = FALSE, workers = 1,
                       top_n_degs = 1000, n_targets = 250,
                       ligand_target_quantile = 0.25,
                       regulon_quantile = 0.75, min_cells = 3,
                       pval_threshold = 0.05, nboot = 100, seed_use = 1,
                       detection_threshold = 1, min_samples_stage = 2,
                       min_samples_target = 3, output_dir = NULL,
                       verbose = TRUE) {
  if (!is.data.frame(meta)) abort_inferpath("'meta' must be a data frame.")
  if (!domain_col %in% names(meta)) abort_inferpath("Missing metadata column '", domain_col, "'.")
  ids <- sample_ids(meta, sample_col)
  rownames(meta) <- ids
  if (!is.null(stage_col) && stage_col %in% names(meta)) {
    selected <- !is.na(meta[[stage_col]]) &
      grepl(stage, as.character(meta[[stage_col]]), fixed = TRUE)
    meta <- meta[selected, , drop = FALSE]
  }
  if (!nrow(meta)) abort_inferpath("No samples match the requested stage.")
  expression <- assert_matrix_like(expression, "expression")
  common <- intersect(rownames(meta), colnames(expression))
  if (!length(common)) abort_inferpath("No stage samples match expression columns.")
  meta <- meta[common, , drop = FALSE]
  expression <- expression[, common, drop = FALSE]
  expression_log <- preprocess_expression(
    expression, log_input = log_input,
    detection_threshold = detection_threshold, min_samples = min_samples_stage
  )
  degs_stage <- degs
  if ("stg.clus" %in% names(degs)) {
    degs_stage <- degs[grepl(stage, as.character(degs$stg.clus), fixed = TRUE), , drop = FALSE]
  }

  if (is.null(cellchat)) {
    if (verbose) message("InferPath: running CellChat")
    cc <- run_cellchat(
      expression_log, meta, degs_stage, database = database,
      domain_col = domain_col, min_cells = min_cells,
      pval_threshold = pval_threshold, nboot = nboot,
      seed_use = seed_use, workers = workers
    )
    cellchat <- cc$cellchat
    interactions <- cc$interactions
  } else {
    require_suggested("CellChat", "reading a precomputed CellChat object")
    interactions <- CellChat::subsetCommunication(cellchat, thresh = pval_threshold)
  }
  pathways <- extract_cellchat_pathways(cellchat)
  prior <- assert_matrix_like(ligand_target_matrix, "ligand_target_matrix")
  lr <- interactions
  lr$ligand_key <- canonical_gene(lr$ligand)
  lr <- lr[lr$source != lr$target & lr$ligand_key %in% colnames(prior), , drop = FALSE]
  if (!nrow(lr)) abort_inferpath("No inter-domain CellChat ligands occur in the NicheNet matrix.")
  domains <- stats::setNames(as.character(meta[[domain_col]]), rownames(meta))
  pair_id <- paste(lr$source, lr$target, sep = "__")
  first <- !duplicated(pair_id)
  pair_keys <- pair_id[first]
  sources <- as.character(lr$source[first])
  targets <- as.character(lr$target[first])

  pair_results <- vector("list", length(pair_keys))
  names(pair_results) <- pair_keys
  path_list <- vector("list", length(pair_keys))
  for (i in seq_along(pair_keys)) {
    if (verbose) message("InferPath: ", pair_keys[i], " (", i, "/", length(pair_keys), ")")
    nn <- run_nichenet_pair(
      lr, sources[i], targets[i], expression_log, domains, degs_stage,
      prior, top_n_degs = top_n_degs, n_targets = n_targets,
      quantile_cutoff = ligand_target_quantile,
      min_background_samples = min_samples_target,
      detection_threshold = detection_threshold
    )
    target_samples <- names(domains)[domains == targets[i]]
    reg <- integrate_regulons(
      nn$active_matrix, regulons, regulon_auc, target_samples,
      stage = stage, regulon_quantile = regulon_quantile, filter = TRUE
    )
    paths <- build_signal_paths(
      nn$lr_pairs, nn$active_matrix, nn$ligand_activities,
      reg$selected_pairs, sources[i], targets[i]
    )
    pair_results[[i]] <- list(nichenet = nn, regulons = reg, paths = paths)
    path_list[[i]] <- paths
  }
  non_empty <- vapply(path_list, nrow, integer(1)) > 0L
  paths <- if (any(non_empty)) {
    bind_rows_base(path_list[non_empty])
  } else {
    empty_paths()
  }
  parameters <- list(
    stage = stage, top_n_degs = top_n_degs, n_targets = n_targets,
    ligand_target_quantile = ligand_target_quantile,
    regulon_quantile = regulon_quantile, min_cells = min_cells,
    pval_threshold = pval_threshold, nboot = nboot, seed_use = seed_use,
    detection_threshold = detection_threshold,
    min_samples_stage = min_samples_stage,
    min_samples_target = min_samples_target,
    cellchat_type = "triMean", cellchat_raw_use = TRUE,
    cellchat_population_size = TRUE, cellchat_Kh = 0.5,
    cellchat_hill_n = 1
  )
  provenance <- list(
    InferPath = utils::packageVersion("InferPath"),
    CellChat = package_version_or_na("CellChat"),
    nichenetr = package_version_or_na("nichenetr"),
    R = R.version.string,
    nichenet_prior = list(
      version = "v1", doi = "10.5281/zenodo.3260758",
      expected_md5 = "f62e1efc681eb85176467eda05502aa0",
      dimensions = dim(prior)
    ),
    analysis_time = Sys.time()
  )
  result <- list(
    parameters = parameters, cellchat = cellchat, interactions = interactions,
    pathways = pathways, pair_results = pair_results, paths = paths,
    edges = path_edges(paths), provenance = provenance
  )
  class(result) <- "inferpath_result"
  if (!is.null(output_dir)) save_inferpath(result, output_dir)
  result
}

#' Print an InferPath result summary
#' @param x An `inferpath_result` object.
#' @param ... Unused.
#' @export
print.inferpath_result <- function(x, ...) {
  cat("InferPath result\n")
  cat("  Stage:", x$parameters$stage, "\n")
  cat("  Domain pairs:", length(x$pair_results), "\n")
  cat("  Complete evidence paths:", nrow(x$paths), "\n")
  cat("  Ligands:", length(unique(x$paths$ligand)),
      " Receptors:", length(unique(x$paths$receptor)),
      " Targets:", length(unique(x$paths$target_gene)),
      " Regulons:", length(unique(x$paths$regulon)), "\n")
  invisible(x)
}

#' Save standardized InferPath outputs
#'
#' @param result An `inferpath_result` object.
#' @param output_dir Destination directory (created recursively).
#'
#' @return Invisibly, the normalized output directory path.
#' @export
save_inferpath <- function(result, output_dir) {
  if (!methods::is(result, "inferpath_result")) {
    abort_inferpath("'result' must be an inferpath_result object.")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  saveRDS(result, file.path(output_dir, "inferpath_result.rds"))
  utils::write.csv(result$paths, file.path(output_dir, "evidence_paths.csv"),
                   row.names = FALSE, na = "")
  utils::write.csv(result$edges, file.path(output_dir, "evidence_edges.csv"),
                   row.names = FALSE, na = "")
  utils::write.csv(result$pathways$all,
                   file.path(output_dir, "cellchat_pathways_all.csv"), row.names = FALSE)
  utils::write.csv(result$pathways$filtered,
                   file.path(output_dir, "cellchat_pathways_filtered.csv"), row.names = FALSE)
  saveRDS(result$parameters, file.path(output_dir, "parameters.rds"))
  saveRDS(result$provenance, file.path(output_dir, "provenance.rds"))
  utils::capture.output(utils::sessionInfo(),
                        file = file.path(output_dir, "sessionInfo.txt"))
  pair_dir <- file.path(output_dir, "domain_pairs")
  dir.create(pair_dir, showWarnings = FALSE)
  for (key in names(result$pair_results)) {
    pair <- result$pair_results[[key]]
    safe_key <- gsub("[^A-Za-z0-9_.-]", "_", key)
    current <- file.path(pair_dir, safe_key)
    dir.create(current, showWarnings = FALSE)
    if (!is.null(pair$nichenet$ligand_activities)) {
      utils::write.csv(pair$nichenet$ligand_activities,
                       file.path(current, "ligand_activities.csv"), row.names = FALSE)
    }
    utils::write.csv(pair$nichenet$weighted_links,
                     file.path(current, "weighted_ligand_target_links.csv"),
                     row.names = FALSE)
    saveRDS(pair$nichenet$active_matrix,
            file.path(current, "active_ligand_target_matrix.rds"))
    utils::write.csv(pair$regulons$all_pairs,
                     file.path(current, "regulon_target_pairs_all.csv"),
                     row.names = FALSE)
    utils::write.csv(pair$regulons$selected_pairs,
                     file.path(current, "regulon_target_pairs_selected.csv"),
                     row.names = FALSE)
    utils::write.csv(pair$paths, file.path(current, "evidence_paths.csv"),
                     row.names = FALSE, na = "")
  }
  invisible(output_dir)
}
