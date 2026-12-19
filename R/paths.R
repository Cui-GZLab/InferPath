#' Convert an active ligand-target matrix to long format
#'
#' @param active_matrix Target-by-ligand regulatory-potential matrix.
#'
#' @return Positive ligand-target edges with upper-case matching keys.
#' @export
active_matrix_to_edges <- function(active_matrix) {
  m <- assert_matrix_like(active_matrix, "active_matrix")
  if (!length(m)) {
    return(data.frame(ligand_key = character(), target_gene = character(),
                      nichenet_weight = numeric()))
  }
  tab <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
  names(tab) <- c("target_gene", "ligand_key", "nichenet_weight")
  tab <- tab[is.finite(tab$nichenet_weight) & tab$nichenet_weight > 0, , drop = FALSE]
  tab$target_gene <- canonical_gene(tab$target_gene)
  tab$ligand_key <- canonical_gene(tab$ligand_key)
  rownames(tab) <- NULL
  tab
}

#' Build ligand-receptor-target-regulon evidence paths
#'
#' A candidate path is retained only when its L-R interaction is significant in
#' CellChat, its ligand-target edge is positive after NicheNet sparsification,
#' and its target-regulon pair passes the regulon filter. Each row preserves an
#' evidence vector rather than an arbitrary composite score: CellChat
#' probability, NicheNet corrected AUPR and regulatory potential, regulon target
#' fraction, and mean AUCell activity.
#'
#' @param lr_pairs CellChat significant L-R interactions.
#' @param active_matrix Active NicheNet target-by-ligand matrix.
#' @param ligand_activities Optional NicheNet ligand-activity table.
#' @param regulon_pairs Selected pairs from `integrate_regulons`.
#' @param source_domain Source-domain identifier.
#' @param target_domain Target-domain identifier.
#'
#' @return A data frame with one row per complete evidence path.
#' @export
build_signal_paths <- function(lr_pairs, active_matrix, ligand_activities = NULL,
                               regulon_pairs, source_domain, target_domain) {
  required_lr <- c("source", "target", "ligand", "receptor", "prob", "pval")
  if (!is.data.frame(lr_pairs) || !all(required_lr %in% names(lr_pairs))) {
    abort_inferpath("'lr_pairs' lacks required CellChat columns.")
  }
  required_reg <- c("target_gene", "regulon", "regulon_target_ratio",
                    "regulon_mean_auc")
  if (!is.data.frame(regulon_pairs) || !all(required_reg %in% names(regulon_pairs))) {
    abort_inferpath("'regulon_pairs' lacks required integration columns.")
  }
  if (!nrow(regulon_pairs)) return(empty_paths())
  lr <- lr_pairs[
    as.character(lr_pairs$source) == as.character(source_domain) &
      as.character(lr_pairs$target) == as.character(target_domain), , drop = FALSE]
  lr$ligand_key <- canonical_gene(lr$ligand)
  active <- active_matrix_to_edges(active_matrix)
  if (!nrow(lr) || !nrow(active)) return(empty_paths())
  joined <- merge(lr, active, by = "ligand_key", all = FALSE,
                  sort = FALSE, suffixes = c("", ".active"))
  regulon_pairs$target_gene <- canonical_gene(regulon_pairs$target_gene)
  joined <- merge(joined, regulon_pairs, by = "target_gene", all = FALSE,
                  sort = FALSE)
  if (!nrow(joined)) return(empty_paths())

  activities <- NULL
  if (!is.null(ligand_activities) && nrow(ligand_activities)) {
    required_activity <- c("test_ligand", "aupr_corrected")
    if (!all(required_activity %in% names(ligand_activities))) {
      abort_inferpath("Ligand activities must contain test_ligand and aupr_corrected.")
    }
    activities <- ligand_activities
    activities$ligand_key <- canonical_gene(activities$test_ligand)
    keep <- intersect(c("ligand_key", "auroc", "aupr", "aupr_corrected", "pearson"),
                      names(activities))
    activities <- activities[, keep, drop = FALSE]
    names(activities)[names(activities) != "ligand_key"] <- paste0(
      "ligand_", names(activities)[names(activities) != "ligand_key"]
    )
    joined <- merge(joined, activities, by = "ligand_key", all.x = TRUE,
                    sort = FALSE)
  }
  if (!"ligand_aupr_corrected" %in% names(joined)) {
    joined$ligand_aupr_corrected <- NA_real_
  }

  paths <- data.frame(
    source_domain = as.character(joined$source),
    target_domain = as.character(joined$target),
    ligand = as.character(joined$ligand),
    receptor = as.character(joined$receptor),
    target_gene = as.character(joined$target_gene),
    regulon = as.character(joined$regulon),
    cellchat_prob = as.numeric(joined$prob),
    cellchat_pval = as.numeric(joined$pval),
    ligand_aupr_corrected = as.numeric(joined$ligand_aupr_corrected),
    nichenet_weight = as.numeric(joined$nichenet_weight),
    regulon_target_ratio = as.numeric(joined$regulon_target_ratio),
    regulon_mean_auc = as.numeric(joined$regulon_mean_auc),
    stringsAsFactors = FALSE
  )
  optional <- c("pathway_name", "interaction_name", "interaction_name_2",
                "annotation", "evidence")
  for (column in intersect(optional, names(joined))) {
    paths[[column]] <- as.character(joined[[column]])
  }
  extra_activity <- intersect(c("ligand_auroc", "ligand_aupr", "ligand_pearson"),
                              names(joined))
  for (column in extra_activity) paths[[column]] <- as.numeric(joined[[column]])
  paths <- unique(paths)
  paths <- paths[order(paths$ligand, paths$receptor, paths$target_gene,
                       paths$regulon), , drop = FALSE]
  rownames(paths) <- NULL
  paths
}

#' Convert evidence paths to a four-layer edge table
#'
#' Edge scores are evidence-specific and are not directly comparable across
#' edge types: CellChat probability for L-R, NicheNet regulatory potential for
#' receptor-target display edges, and regulon target fraction for
#' regulon-target edges. Receptor-target edges are a visual contraction of the
#' shared ligand association, not claims of direct receptor-to-gene biochemistry.
#'
#' @param paths Output from `build_signal_paths`.
#'
#' @return A directed edge table with node identifiers prefixed by layer.
#' @export
path_edges <- function(paths) {
  if (!is.data.frame(paths) || !nrow(paths)) {
    return(data.frame(from = character(), to = character(),
                      edge_type = character(), score = numeric()))
  }
  lr <- data.frame(
    from = paste0("L:", paths$ligand), to = paste0("R:", paths$receptor),
    edge_type = "ligand_receptor", score = paths$cellchat_prob,
    stringsAsFactors = FALSE
  )
  rt <- data.frame(
    from = paste0("R:", paths$receptor), to = paste0("T:", paths$target_gene),
    edge_type = "receptor_target", score = paths$nichenet_weight,
    stringsAsFactors = FALSE
  )
  gt <- data.frame(
    from = paste0("REG:", paths$regulon), to = paste0("T:", paths$target_gene),
    edge_type = "regulon_target", score = paths$regulon_target_ratio,
    stringsAsFactors = FALSE
  )
  unique(rbind(lr, rt, gt))
}
