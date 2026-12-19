#' Infer domain-domain communication with CellChat
#'
#' Runs CellChat with the parameters used by the original InferPath analysis.
#' Domain-level DEGs are supplied as CellChat features before overexpressed
#' ligand-receptor interactions are identified.
#'
#' @param expression_log A preprocessed genes-by-samples log-expression matrix.
#' @param meta Sample metadata. Row names must match expression columns.
#' @param degs Domain-level DEG table with `domain`, `gene`, and `avg_log2FC`.
#' @param database A CellChat database. Defaults to `CellChatDB.mouse`.
#' @param domain_col Metadata column containing domain labels.
#' @param min_cells Minimum samples per domain; default 3.
#' @param pval_threshold Significance threshold; default 0.05.
#' @param nboot Number of CellChat permutations; default 100.
#' @param seed_use CellChat permutation seed; default 1.
#' @param workers Number of future workers; default 1 (sequential).
#'
#' @return A list with the CellChat object and significant L-R interactions.
#' @export
run_cellchat <- function(expression_log, meta, degs, database = NULL,
                         domain_col = "domain", min_cells = 3,
                         pval_threshold = 0.05, nboot = 100, seed_use = 1,
                         workers = 1) {
  require_suggested("CellChat", "CellChat communication inference")
  x <- assert_matrix_like(expression_log, "expression_log")
  if (!is.data.frame(meta) || !domain_col %in% names(meta)) {
    abort_inferpath("'meta' must be a data frame containing '", domain_col, "'.")
  }
  if (is.null(rownames(meta)) || anyDuplicated(rownames(meta))) {
    abort_inferpath("'meta' must have unique sample identifiers as row names.")
  }
  common <- intersect(colnames(x), rownames(meta))
  if (length(common) < 2L) {
    abort_inferpath("Fewer than two samples match between expression and metadata.")
  }
  x <- x[, common, drop = FALSE]
  meta <- meta[common, , drop = FALSE]
  if (anyNA(meta[[domain_col]])) abort_inferpath("Domain labels cannot be missing.")
  required <- c("domain", "gene", "avg_log2FC")
  if (!is.data.frame(degs) || !all(required %in% names(degs))) {
    abort_inferpath("'degs' must contain: ", paste(required, collapse = ", "), ".")
  }
  min_cells <- assert_count(min_cells, "min_cells")
  nboot <- assert_count(nboot, "nboot")
  workers <- assert_count(workers, "workers")
  assert_number(pval_threshold, "pval_threshold", 0, 1,
                lower_open = TRUE, upper_open = TRUE)

  if (is.null(database)) database <- getExportedValue("CellChat", "CellChatDB.mouse")
  meta_cc <- data.frame(
    labels = as.character(meta[[domain_col]]), sample = common,
    row.names = common, stringsAsFactors = FALSE
  )
  cellchat <- CellChat::createCellChat(object = x, meta = meta_cc, group.by = "labels")
  cellchat <- CellChat::setIdent(cellchat, ident.use = "labels")
  cellchat@DB <- database
  cellchat <- CellChat::subsetData(cellchat)

  feature_info <- data.frame(
    clusters = degs$domain, features = degs$gene,
    pvalues = if ("p_val" %in% names(degs)) degs$p_val else NA_real_,
    logFC = degs$avg_log2FC,
    pct.1 = if ("pct.1" %in% names(degs)) degs$pct.1 else NA_real_,
    pct.2 = if ("pct.2" %in% names(degs)) degs$pct.2 else NA_real_,
    pvalues.adj = if ("p_val_adj" %in% names(degs)) degs$p_val_adj else NA_real_,
    stringsAsFactors = FALSE
  )
  cellchat@var.features[[1]] <- feature_info$features
  cellchat@var.features[[2]] <- feature_info
  names(cellchat@var.features)[seq_len(2)] <- c("features", "features.info")
  cellchat <- CellChat::identifyOverExpressedInteractions(cellchat)

  if (workers > 1L) require_suggested("future", "parallel CellChat inference")
  if (requireNamespace("future", quietly = TRUE)) {
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    if (workers == 1L) {
      future::plan(future::sequential)
    } else if (.Platform$OS.type == "windows") {
      future::plan(future::multisession, workers = workers)
    } else {
      future::plan(future::multicore, workers = workers)
    }
  }

  cellchat <- CellChat::computeCommunProb(
    cellchat, type = "triMean", raw.use = TRUE, population.size = TRUE,
    do.fast = TRUE, nboot = nboot, seed.use = as.integer(seed_use),
    Kh = 0.5, n = 1
  )
  cellchat <- CellChat::filterCommunication(cellchat, min.cells = min_cells)
  interactions <- CellChat::subsetCommunication(cellchat, thresh = pval_threshold)
  cellchat <- CellChat::computeCommunProbPathway(cellchat, thresh = pval_threshold)
  cellchat <- CellChat::aggregateNet(cellchat, thresh = pval_threshold)
  list(cellchat = cellchat, interactions = interactions)
}

#' Extract and filter CellChat pathway-level interactions
#'
#' For each pathway, probabilities are min-max scaled over all ordered domain
#' pairs. Filtered results satisfy probability > 0.01 and scaled probability >
#' 0.8 by default, with autocrine interactions removed. This pathway summary is
#' a separate global display filter; it does not replace the L-R significance
#' filter used to construct downstream paths.
#'
#' @param cellchat A CellChat object after `computeCommunProbPathway`.
#' @param prob_min Minimum unscaled pathway probability; default 0.01.
#' @param scaled_min Minimum within-pathway scaled probability; default 0.8.
#' @param exclude_autocrine Remove interactions with identical source and target.
#'
#' @return A list containing `all` positive and `filtered` pathway tables.
#' @export
extract_cellchat_pathways <- function(cellchat, prob_min = 0.01,
                                      scaled_min = 0.8,
                                      exclude_autocrine = TRUE) {
  if (!methods::is(cellchat, "CellChat")) abort_inferpath("'cellchat' must be a CellChat object.")
  probability <- methods::slot(cellchat, "netP")$prob
  if (is.null(probability) || !length(probability)) {
    abort_inferpath("The CellChat object contains no pathway probabilities.")
  }
  pieces <- lapply(seq_len(dim(probability)[3]), function(i) {
    tab <- as.data.frame(as.table(probability[, , i, drop = FALSE][, , 1]),
                         stringsAsFactors = FALSE)
    names(tab) <- c("source", "target", "prob")
    tab$signal <- dimnames(probability)[[3]][i]
    tab$scale_sig <- minmax(tab$prob)
    tab
  })
  all_paths <- bind_rows_base(pieces)
  all_paths <- all_paths[all_paths$prob > 0, , drop = FALSE]
  all_paths$pairs <- paste(all_paths$source, all_paths$target, sep = "__")
  keep <- all_paths$prob > prob_min & all_paths$scale_sig > scaled_min
  if (exclude_autocrine) keep <- keep & all_paths$source != all_paths$target
  list(all = all_paths, filtered = all_paths[keep, , drop = FALSE])
}
