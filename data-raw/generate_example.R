dir.create("data", showWarnings = FALSE)

expression <- matrix(
  c(0, 2, 3, 4, 3, 0,
    3, 3, 2, 2, 2, 2,
    0, 0, 0, 0, 0, 0,
    2, 2, 2, 2, 2, 2),
  nrow = 4, byrow = TRUE,
  dimnames = list(c("L1", "G1", "LOW", "G2"),
                  c("s1", "s2", "t1", "t2", "t3", "t4"))
)
meta <- data.frame(
  stname = colnames(expression),
  domain = c("S", "S", "T", "T", "T", "T"),
  orig.ident = rep("E5.5_demo", 6),
  row.names = colnames(expression)
)
degs <- data.frame(
  stg.clus = rep("E5.5_1", 3),
  domain = rep("T", 3), gene = c("G1", "G2", "G3"),
  avg_log2FC = c(2, 1.5, 1), p_val = 0.001,
  pct.1 = 1, pct.2 = 0, p_val_adj = 0.01
)
ligand_target_matrix <- matrix(
  c(0.8, 0.2, 0.1,
    0.6, 0.7, 0.0,
    0.4, 0.1, 0.9),
  nrow = 3, byrow = TRUE,
  dimnames = list(c("G1", "G2", "G3"), c("L1", "L2", "L3"))
)
lr_pairs <- data.frame(
  source = c("S", "S"), target = c("T", "T"),
  ligand = c("L1", "L2"), receptor = c("R1", "R2"),
  prob = c(0.04, 0.03), pval = c(0.01, 0.02),
  pathway_name = c("DEMO", "DEMO"),
  interaction_name = c("L1_R1", "L2_R2")
)
active_matrix <- matrix(
  c(0.8, 0.2, 0.6, 0.7, 0.0, 0.0),
  nrow = 2,
  dimnames = list(c("G1", "G2"), c("L1", "L2", "L3"))
)
ligand_activities <- data.frame(
  test_ligand = c("L1", "L2", "L3"),
  auroc = c(0.8, 0.7, 0.2),
  aupr = c(0.8, 0.7, 0.3),
  aupr_corrected = c(0.4, 0.2, -0.1),
  pearson = c(0.5, 0.3, -0.1)
)
regulons <- list(
  "TF1__E5.5_E5.75" = c("G1", "G4", "G5"),
  "TF2__E5.25_E5.5" = c("G1", "G2"),
  "TF3__E5.5_E5.75" = c("G3", "G6")
)
regulon_auc <- matrix(
  c(0.7, 0.8, 0.9,
    0.5, 0.6, 0.7,
    0.1, 0.2, 0.3),
  nrow = 3, byrow = TRUE,
  dimnames = list(names(regulons), c("t1", "t2", "t3"))
)

inferpath_example <- list(
  expression = expression, meta = meta, degs = degs,
  ligand_target_matrix = ligand_target_matrix,
  lr_pairs = lr_pairs, active_matrix = active_matrix,
  ligand_activities = ligand_activities, regulons = regulons,
  regulon_auc = regulon_auc
)
save(inferpath_example, file = "data/inferpath_example.rda", compress = "xz")
