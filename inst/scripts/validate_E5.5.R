#!/usr/bin/env Rscript

# Validate the dependency-light InferPath integration steps against the
# original E5.5_Epi -> E5.5_exVE reference output.
# Usage: Rscript validate_E5.5.R /path/to/inferPath_source

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "inferPath_source"
test_data <- file.path(root, "test_data")
reference <- file.path(root, "reference_results")
pair <- "E5.5_Epi__E5.5_exVE"
pair_dir <- file.path(reference, pair)

required <- c(test_data, reference)
if (!all(dir.exists(required))) {
  stop("Supply the InferPath source directory containing test_data and reference_results.")
}

suppressPackageStartupMessages(library(InferPath))
meta <- read.csv(
  file.path(test_data, "E3.5__E8.75_S17_3551s.domain_New.color.metaAll.scadj.34_NameUpdate2606.csv"),
  row.names = 1, check.names = FALSE
)
regulons <- readRDS(file.path(
  test_data, "E3.5_E8.75_s17.regulon.stage_geneTarget.ls.4678.rds"
))
regulon_auc <- readRDS(file.path(
  test_data, "regulon_stage.s17_MGI.phenotype_AUC_4678_3544s.auc.rds"
))
active <- readRDS(file.path(
  pair_dir,
  "active_ligand_target_links.nichenat_nichenet.cellchat.Domain.log2TPM_E5.5_181126_pairs.E5.5_Epi__E5.5_exVE_topDEG44.rds"
))
activities <- readRDS(file.path(
  pair_dir,
  "ligand_activities.nichenat_nichenet.cellchat.Domain.log2TPM_E5.5_181126_pairs.E5.5_Epi__E5.5_exVE_topDEG44.rds"
))
interactions <- read.csv(
  file.path(reference, "cellchat.Domain.DEGs.log2TPM.E5.5_181126121.df.net.all.csv"),
  row.names = 1, check.names = FALSE
)

samples <- rownames(meta)[meta$domain == "E5.5_exVE"]
integrated <- integrate_regulons(
  active, regulons, regulon_auc, samples,
  stage = "E5.5", regulon_quantile = 0.75, filter = TRUE
)
expected_regulons <- read.csv(
  file.path(pair_dir, "target.regulons.E5.5_exVEratio.aveAuc.csv"),
  row.names = 1, check.names = FALSE
)
expected_regulons$target_gene <- toupper(expected_regulons$targetGene)
actual_regulons <- integrated$all_pairs
actual_regulons <- actual_regulons[order(actual_regulons$regulon,
                                         actual_regulons$target_gene), ]
expected_regulons <- expected_regulons[order(expected_regulons$regulon,
                                             expected_regulons$target_gene), ]
stopifnot(nrow(actual_regulons) == nrow(expected_regulons))
stopifnot(identical(actual_regulons$regulon, expected_regulons$regulon))
stopifnot(identical(actual_regulons$target_gene, expected_regulons$target_gene))
stopifnot(isTRUE(all.equal(
  actual_regulons$regulon_target_ratio, expected_regulons$ratio.tar,
  tolerance = 1e-12
)))
stopifnot(isTRUE(all.equal(
  actual_regulons$regulon_mean_auc, expected_regulons$ave.auc,
  tolerance = 1e-12
)))

paths <- build_signal_paths(
  interactions, active, activities, integrated$selected_pairs,
  "E5.5_Epi", "E5.5_exVE"
)
expected_paths <- readRDS(file.path(
  pair_dir, "sigflow.regulon.filterE5.5_Epi__E5.5_exVE.rds"
))
stopifnot(nrow(paths) == nrow(expected_paths))
stopifnot(setequal(paths$receptor, expected_paths$receptor))
stopifnot(setequal(paths$regulon, expected_paths$regulon))
stopifnot(setequal(toupper(paths$target_gene), toupper(expected_paths$targetGene)))
stopifnot(isTRUE(all.equal(sort(paths$nichenet_weight),
                           sort(expected_paths$prob.lig_tar),
                           tolerance = 1e-12)))

cat("E5.5 reference validation passed\n")
cat("  Regulon-target pairs:", nrow(integrated$all_pairs), "\n")
cat("  Selected regulons:", length(unique(integrated$selected_pairs$regulon)), "\n")
cat("  Complete paths:", nrow(paths), "\n")
cat("  Pair-level ratio threshold:", integrated$threshold, "\n")
