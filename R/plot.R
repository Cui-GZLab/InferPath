#' Plot a four-layer InferPath evidence network
#'
#' @param paths Output from `build_signal_paths`.
#' @param label_size Node-label size passed to `ggplot2::geom_text`.
#'
#' @return A ggplot object. Edge widths are scaled within, never across,
#'   evidence types.
#' @export
plot_signal_paths <- function(paths, label_size = 3) {
  if (!is.data.frame(paths) || !nrow(paths)) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "No inferred paths") +
             ggplot2::theme_void())
  }
  edges <- path_edges(paths)
  node_spec <- list(
    data.frame(node = paste0("L:", unique(paths$ligand)), label = unique(paths$ligand),
               type = "Ligand", x = 1, stringsAsFactors = FALSE),
    data.frame(node = paste0("R:", unique(paths$receptor)), label = unique(paths$receptor),
               type = "Receptor", x = 2, stringsAsFactors = FALSE),
    data.frame(node = paste0("T:", unique(paths$target_gene)), label = unique(paths$target_gene),
               type = "Target gene", x = 3.5, stringsAsFactors = FALSE),
    data.frame(node = paste0("REG:", unique(paths$regulon)), label = unique(paths$regulon),
               type = "Regulon", x = 5, stringsAsFactors = FALSE)
  )
  nodes <- bind_rows_base(node_spec)
  max_nodes <- max(table(nodes$type))
  nodes$y <- unsplit(lapply(split(nodes$node, nodes$type), function(ids) {
    n <- length(ids)
    seq((n - 1) / 2, -(n - 1) / 2, by = -1)
  }), nodes$type)
  reg_stats <- unique(paths[, c("regulon", "regulon_target_ratio",
                                "regulon_mean_auc")])
  nodes$ratio <- reg_stats$regulon_target_ratio[match(sub("^REG:", "", nodes$node),
                                                       reg_stats$regulon)]
  nodes$auc <- reg_stats$regulon_mean_auc[match(sub("^REG:", "", nodes$node),
                                                 reg_stats$regulon)]
  nodes$point_size <- ifelse(nodes$type == "Regulon",
                             3 + 7 * minmax(nodes$auc), 4)

  from_index <- match(edges$from, nodes$node)
  to_index <- match(edges$to, nodes$node)
  edges$x <- nodes$x[from_index]
  edges$y <- nodes$y[from_index]
  edges$xend <- nodes$x[to_index]
  edges$yend <- nodes$y[to_index]
  edges$width <- unsplit(lapply(split(edges$score, edges$edge_type), function(score) {
    scaled <- minmax(score)
    0.25 + 1.25 * scaled
  }), edges$edge_type)

  palette <- c("Ligand" = "#F08080", "Receptor" = "#DEB887",
               "Target gene" = "#9ACD32", "Regulon" = "#9370DB")
  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend,
                   linewidth = width, linetype = edge_type),
      colour = "grey45", alpha = 0.55,
      arrow = grid::arrow(length = grid::unit(0.08, "inches")),
      lineend = "round", show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = x, y = y, colour = type, size = point_size)
    ) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(x = x, y = y, label = label),
      size = label_size, vjust = -0.8
    ) +
    ggplot2::scale_colour_manual(values = palette, name = "Node type") +
    ggplot2::scale_size_identity() +
    ggplot2::scale_linetype_manual(
      values = c("ligand_receptor" = "solid", "receptor_target" = "dotted",
                 "regulon_target" = "solid")
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "bottom",
      plot.margin = ggplot2::margin(20, 80, 20, 80)
    )
}

utils::globalVariables(c(
  "x", "y", "xend", "yend", "width", "edge_type", "type", "point_size",
  "label"
))
