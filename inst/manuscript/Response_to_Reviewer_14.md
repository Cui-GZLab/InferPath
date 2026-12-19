# Draft response to Reviewer 14

We thank the reviewer for identifying that the original description did not adequately formalize InferPath or provide a standalone implementation. We have now (i) rewritten the Methods to define the inputs, candidate-path graph, evidence-specific scoring functions, and all filtering rules mathematically; (ii) supplied a standalone, documented R package implementing the complete integration procedure and standardized path/edge outputs; and (iii) added unit tests and an E5.5 reference-validation script.

The revised Methods section now explicitly reports the versions of all major software components: CellChat v1.5.0, nichenetr v2.0.0, pySCENIC v0.12.0, and AUCell v1.16.0. It also distinguishes the nichenetr package version from the separately versioned NicheNet v1 ligand–target prior matrix. The CellChat settings are reported in detail (`CellChatDB.mouse`; triMean; `raw.use = TRUE`; `population.size = TRUE`; 100 permutations; seed 1; `Kh = 0.5`; Hill coefficient 1; minimum three samples per domain; and \(P < 0.05\)). The revised text additionally reports the NicheNet background and DEG definitions, the top-1,000 DEG limit, `n = 250` prior targets per ligand, the 0.25 global ligand–target weight quantile, the pySCENIC `importance > 1` filter, and the strict upper-quartile regulon filter. The NicheNet prior is unambiguously identified by its Zenodo record (3260758), dimensions, and MD5 checksum.

InferPath returns a five-component evidence vector for each path—CellChat probability, NicheNet corrected AUPR, NicheNet regulatory potential, regulon target fraction, and mean AUCell activity—instead of combining non-commensurable quantities into an unjustified global score. We have also clarified that all NicheNet-evaluated ligands are retained without an activity cutoff, that the regulon quantile is calculated over candidate regulon–target pairs, and that receptor-to-target display edges are not claims of direct biochemical interactions. These revisions make the integration procedure fully reproducible while preserving the numerical results of the original E5.5 analysis.

The standalone InferPath R package (v0.1.0), including its documentation, tests, reproduction instructions, revised Methods, and this response, is available at https://github.com/Cui-GZLab/InferPath. The corresponding software release has been archived on Zenodo and is citable at https://doi.org/10.5281/zenodo.25404368.

## 中文提交前检查

- 已补入原分析使用的 CellChat 1.5.0、nichenetr 2.0.0、pySCENIC 0.12.0 和 AUCell 1.16.0。
- 已明确区分 nichenetr 软件包版本与 NicheNet v1 先验矩阵版本，避免将二者混淆。
- 已补入维护者 Guizhong Cui、机构邮箱、GitHub 仓库和 Zenodo 软件 DOI（10.5281/zenodo.25404368）。
- 新文本不再声称 InferPath 显式重建了细胞内中间节点，因为现有代码没有调用 NicheNet 的 ligand-to-TF signaling-path 功能。
- 原方法中“top-ranked ligands”的表述已改为“all evaluated ligands”，与代码一致。
- 原方法未说明 0.25 分位数稀疏化会保留矩阵中额外的正权重边，新文本已明确。
- E5.5 验证结果：34 条候选 regulon–target 边、9 个筛选后 regulon、18 条完整路径；数值与参考结果一致。
