library(InferPath)
data(inferpath_example)

# Expression preprocessing and target background.
x <- preprocess_expression(inferpath_example$expression)
stopifnot(!"LOW" %in% rownames(x))
stopifnot(isTRUE(all.equal(x["G1", "s1"], log2(4))))
background <- get_background_genes(x, c("t1", "t2", "t3"))
stopifnot(all(c("L1", "G1", "G2") %in% background))
geneset <- get_geneset_of_interest(
  inferpath_example$degs, "T", inferpath_example$ligand_target_matrix,
  top_n = 2
)
stopifnot(identical(geneset, c("G1", "G2")))

# NicheNet global-quantile sparsification, including an extra positive edge
# among retained ligands and targets.
prior <- matrix(
  c(0.1, 0.9, 0.6, 0.8, 0.7, 0.3), nrow = 2,
  dimnames = list(c("G1", "G2"), c("L1", "L2", "L3"))
)
links <- data.frame(
  ligand = c("L1", "L2"), target = c("G1", "G2"),
  weight = c(0.1, 0.8)
)
filtered <- filter_ligand_target_links(links, prior, quantile_cutoff = 0.5)
stopifnot(isTRUE(all.equal(filtered$threshold, 0.45)))
stopifnot(identical(rownames(filtered$matrix), c("G1", "G2")))
stopifnot(identical(colnames(filtered$matrix), c("L1", "L2")))
stopifnot(filtered$matrix["G1", "L1"] == 0)
stopifnot(filtered$matrix["G1", "L2"] == 0.6)

# pySCENIC importance filtering and regulon construction.
adjacency <- data.frame(
  TF = c("TF1", "TF1", "TF2"), target = c("G1", "G2", "G3"),
  importance = c(2, 1, 3)
)
regulons <- construct_pyscenic_regulons(adjacency, "E5.5_E5.75")
stopifnot(identical(names(regulons),
                    c("TF1__E5.5_E5.75", "TF2__E5.5_E5.75")))
stopifnot(identical(regulons[[1]], "G1"))

# Regulon integration and complete evidence paths.
integrated <- integrate_regulons(
  inferpath_example$active_matrix, inferpath_example$regulons,
  inferpath_example$regulon_auc, c("t1", "t2", "t3"),
  stage = "E5.5", regulon_quantile = 0.75, filter = FALSE
)
stopifnot(nrow(integrated$all_pairs) == 3)
stopifnot(integrated$threshold == 1)
paths <- build_signal_paths(
  inferpath_example$lr_pairs, inferpath_example$active_matrix,
  inferpath_example$ligand_activities, integrated$selected_pairs,
  "S", "T"
)
stopifnot(nrow(paths) == 6)
stopifnot(all(c("TF1__E5.5_E5.75", "TF2__E5.25_E5.5") %in% paths$regulon))
stopifnot(paths$cellchat_prob[paths$ligand == "L1"][1] == 0.04)
stopifnot(paths$ligand_aupr_corrected[paths$ligand == "L1"][1] == 0.4)
edges <- path_edges(paths)
stopifnot(setequal(unique(edges$edge_type),
                   c("ligand_receptor", "receptor_target", "regulon_target")))
# Plot construction is covered by testthat tests and GitHub CI. The local
# R 4.5.1 binary has an unrelated ggplot2 dependency crash on process exit.

# Strict upper-quartile filtering.
active <- matrix(1, nrow = 1, dimnames = list("G", "L"))
regulon_set <- list("A__E5.5" = c("G", "X"), "B__E5.5" = "G")
auc <- matrix(c(0.1, 0.2), nrow = 2,
              dimnames = list(names(regulon_set), "t"))
integrated <- integrate_regulons(active, regulon_set, auc, "t",
                                 regulon_quantile = 0.75)
stopifnot(integrated$threshold == 0.875)
stopifnot(identical(integrated$selected_pairs$regulon, "B__E5.5"))

cat("All base InferPath tests passed.\n")
