test_that("pySCENIC adjacencies are filtered and named", {
  adjacency <- data.frame(
    TF = c("TF1", "TF1", "TF2"), target = c("G1", "G2", "G3"),
    importance = c(2, 1, 3)
  )
  regulons <- construct_pyscenic_regulons(adjacency, "E5.5_E5.75")
  expect_equal(names(regulons), c("TF1__E5.5_E5.75", "TF2__E5.5_E5.75"))
  expect_equal(regulons[[1]], "G1")
})

test_that("regulon integration and path construction preserve evidence", {
  data(inferpath_example)
  integrated <- integrate_regulons(
    inferpath_example$active_matrix, inferpath_example$regulons,
    inferpath_example$regulon_auc, c("t1", "t2", "t3"),
    stage = "E5.5", regulon_quantile = 0.75, filter = FALSE
  )
  expect_equal(nrow(integrated$all_pairs), 3)
  expect_equal(integrated$threshold, 1)
  paths <- build_signal_paths(
    inferpath_example$lr_pairs, inferpath_example$active_matrix,
    inferpath_example$ligand_activities, integrated$selected_pairs,
    "S", "T"
  )
  expect_equal(nrow(paths), 6)
  expect_true(all(c("TF1__E5.5_E5.75", "TF2__E5.25_E5.5") %in% paths$regulon))
  expect_equal(paths$cellchat_prob[paths$ligand == "L1"][1], 0.04)
  expect_equal(paths$ligand_aupr_corrected[paths$ligand == "L1"][1], 0.4)
  edges <- path_edges(paths)
  expect_setequal(unique(edges$edge_type),
                  c("ligand_receptor", "receptor_target", "regulon_target"))
  expect_s3_class(plot_signal_paths(paths), "ggplot")
})

test_that("strict pair-level quartile filtering is applied", {
  active <- matrix(1, nrow = 1, dimnames = list("G", "L"))
  regulons <- list("A__E5.5" = c("G", "X"), "B__E5.5" = "G")
  auc <- matrix(c(0.1, 0.2), nrow = 2,
                dimnames = list(names(regulons), "t"))
  integrated <- integrate_regulons(active, regulons, auc, "t",
                                   regulon_quantile = 0.75)
  expect_equal(integrated$threshold, 0.875)
  expect_equal(integrated$selected_pairs$regulon, "B__E5.5")
})
