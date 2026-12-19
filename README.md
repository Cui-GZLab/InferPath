# InferPath

InferPath is a standalone R package for integrating **CellChat** ligand–receptor communication, **NicheNet** ligand activity and ligand–target regulatory potential, and **pySCENIC/AUCell** regulon evidence into directed ligand–receptor–target–regulon paths.

The package formalizes the original analysis script as reusable functions with explicit inputs, outputs, thresholds, provenance, unit tests, and reference-result validation. It deliberately keeps evidence-specific scores separate instead of introducing an uncalibrated global path probability.

## Algorithm at a glance

For an ordered source–target domain pair, a candidate path is returned only when:

1. the ligand–receptor interaction passes CellChat's permutation threshold;
2. the ligand–target link remains positive after NicheNet top-target selection and global quantile sparsification; and
3. the target–regulon pair passes the regulon target-fraction filter.

Each path contains:

- CellChat communication probability and permutation P value;
- NicheNet AUROC, AUPR, corrected AUPR, Pearson correlation, and regulatory potential;
- regulon target fraction and mean target-domain AUCell activity.

Receptor-to-target edges in the four-layer display are contractions of shared ligand evidence, not assertions of direct receptor-to-gene biochemical interactions.

## Installation

### Local source checkout

```r
install.packages("remotes")
remotes::install_local("InferPath", dependencies = TRUE)
```

### GitHub

```r
remotes::install_github("Cui-GZLab/InferPath", dependencies = TRUE)
```

CellChat and nichenetr are optional at installation time so that the integration and filtering functions remain usable with precomputed results. They are required by `run_cellchat()`, `run_nichenet_pair()`, and the end-to-end `infer_path()` wrapper.

```r
remotes::install_github("sqjin/CellChat@v1.5.0")
remotes::install_github("saeyslab/nichenetr@v2.0.0")
```

The manuscript analyses used **CellChat v1.5.0**, **nichenetr v2.0.0**, **pySCENIC v0.12.0**, and **AUCell v1.16.0**. The nichenetr package version is distinct from the version of the NicheNet prior matrix below.

## NicheNet prior model

The manuscript analysis uses **NicheNet v1**, not v2:

```r
url <- "https://zenodo.org/record/3260758/files/ligand_target_matrix.rds"
ligand_target_matrix <- readRDS(url(url))
```

- DOI: `10.5281/zenodo.3260758`
- Dimensions: 25,345 target genes × 688 ligands
- Expected MD5: `f62e1efc681eb85176467eda05502aa0`

The 118 MB matrix and the 760 MB manuscript test dataset are intentionally not committed to the R package.

## Quick example with precomputed component results

```r
library(InferPath)
data(inferpath_example)

integrated <- integrate_regulons(
  active_matrix = inferpath_example$active_matrix,
  regulons = inferpath_example$regulons,
  regulon_auc = inferpath_example$regulon_auc,
  target_samples = c("t1", "t2", "t3"),
  stage = "E5.5",
  regulon_quantile = 0.75,
  filter = FALSE
)

paths <- build_signal_paths(
  lr_pairs = inferpath_example$lr_pairs,
  active_matrix = inferpath_example$active_matrix,
  ligand_activities = inferpath_example$ligand_activities,
  regulon_pairs = integrated$selected_pairs,
  source_domain = "S",
  target_domain = "T"
)

paths
edges <- path_edges(paths)
plot_signal_paths(paths)
```

## End-to-end analysis

```r
result <- infer_path(
  expression = tpm_matrix,                 # genes × samples
  meta = sample_metadata,                  # stname, domain, orig.ident
  degs = domain_degs,                      # domain, gene, avg_log2FC, ...
  ligand_target_matrix = ligand_target_matrix,
  regulons = regulon_list,                 # TF__stage1_stage2
  regulon_auc = auc_matrix,                # regulons × samples
  stage = "E5.5",
  top_n_degs = 1000,
  n_targets = 250,
  ligand_target_quantile = 0.25,
  regulon_quantile = 0.75,
  min_cells = 3,
  pval_threshold = 0.05,
  nboot = 100,
  seed_use = 1,
  output_dir = "InferPath_results"
)

result
head(result$paths)
save_inferpath(result, "InferPath_results")
```

To avoid rerunning CellChat, pass its completed object through `cellchat =`. All downstream steps, parameters, and outputs remain available.

## Importing pySCENIC adjacencies

```r
regulons <- construct_pyscenic_regulons(
  adjacency = "E5.5_E5.75.adj.csv",
  stage_transition = "E5.5_E5.75",
  importance_cutoff = 1,
  auc_regulons = rownames(auc_matrix)
)
```

Edges are retained only when `importance > 1`; the cutoff is strict.

## Main functions

| Function | Purpose |
|---|---|
| `preprocess_expression()` | log2(TPM + 1) transformation and detection filtering |
| `run_cellchat()` | explicit-parameter CellChat inference |
| `extract_cellchat_pathways()` | pathway-level min–max scaling and display filtering |
| `get_background_genes()` | target-domain expressed background |
| `get_geneset_of_interest()` | ordered, top-N DEG selection |
| `run_nichenet_pair()` | ligand activity and target inference for one domain pair |
| `filter_ligand_target_links()` | exact global-quantile prior sparsification |
| `construct_pyscenic_regulons()` | import and filter pySCENIC adjacencies |
| `integrate_regulons()` | target fractions, mean AUC, and upper-quartile filtering |
| `build_signal_paths()` | complete evidence-path table |
| `path_edges()` | four-layer graph edges |
| `plot_signal_paths()` | layered network visualization |
| `save_inferpath()` | standardized CSV/RDS/provenance export |

## Reproducibility and validation

```r
# Core unit tests
testthat::test_local(".")

# Validate integration against original E5.5 reference files
source(system.file("scripts/validate_E5.5.R", package = "InferPath"))
```

The validation script accepts the source root as its first command-line argument when run with `Rscript`. It verifies 34 candidate regulon–target pairs, nine selected regulons, and 18 complete paths for `E5.5_Epi → E5.5_exVE`, together with numerical agreement for target fractions and mean AUC.

## Manuscript material

Revised Methods and a draft response to Reviewer 14 are included under `inst/manuscript/`. The Methods section records all component versions, analysis parameters, the NicheNet prior-matrix provenance, and the InferPath software DOI.

## Citation and software archive

If you use InferPath, please cite the archived software release:

> Cui, G. (2026). *InferPath: Formal Integration of Ligand-Receptor-Target-Regulon Evidence Paths* (R package version 0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25404368

- GitHub release: [InferPath v0.1.0](https://github.com/Cui-GZLab/InferPath/releases/tag/v0.1.0)
- Zenodo archive: [10.5281/zenodo.25404368](https://doi.org/10.5281/zenodo.25404368)

The same citation is available within R through `citation("InferPath")`.

## License

MIT © Guizhong Cui and InferPath contributors
