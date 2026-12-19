# The cell–cell interaction pathway inference algorithm—InferPath

InferPath is a deterministic integration algorithm that links intercellular communication to downstream transcriptional regulation through a four-layer directed evidence graph with ligand → receptor, receptor → target (a display contraction), and regulon → target edges. It combines CellChat-derived ligand–receptor (L–R) communication, NicheNet-derived ligand activity and ligand–target regulatory potential, and pySCENIC-derived regulon structure and activity. The receptor-to-target edges in this graph are visual contractions of the shared ligand association and do not represent newly inferred direct biochemical interactions or explicitly reconstructed intracellular intermediates.

## Input and formal graph definition

For a developmental stage, let the genes-by-samples expression matrix be \(X\), the ordered source and target domains be \(s\) and \(t\), and the precomputed domain-level differentially expressed genes (DEGs) be \(D\). Additional inputs are a CellChat L–R database, the NicheNet ligand–target prior matrix \(M\), stage-associated pySCENIC regulons \(\mathcal{R}\), and their sample-level AUCell activity matrix \(A\). For each ordered domain pair \((s,t)\), InferPath evaluates candidate paths

\[
\pi=(l,r,g,q),\qquad l\rightarrow r\rightarrow g\leftarrow q,
\]

where \(l\) is a source ligand, \(r\) is its receptor in the target domain, \(g\) is a NicheNet-supported target gene, and \(q\) is a pySCENIC regulon containing \(g\). A path is returned only when all three evidence links—CellChat L–R communication, NicheNet ligand–target regulation, and regulon–target membership—pass the filters below. Each path is annotated with an evidence vector rather than an arbitrary composite probability:

\[
S(\pi)=\left(C_{stl r},A^{\mathrm{NicheNet}}_l,W_{lg},E_q,\bar A_{q,t}\right),
\]

representing CellChat communication probability, NicheNet corrected area under the precision–recall curve (AUPR), NicheNet ligand–target regulatory potential, regulon target fraction, and mean target-domain AUCell activity, respectively. These component scores are retained separately because they measure different evidence and are not directly commensurable.

## CellChat-based communication inference

Expression values were transformed as \(\log_2(X+1)\), and genes expressed above 1 on this scale in at least two samples of the analysed stage were retained. CellChat (v1.5.0) was run with the mouse L–R database distributed with that release (`CellChatDB.mouse`; 2,019 interaction records). Precomputed domain-level DEGs were supplied as CellChat variable features before `identifyOverExpressedInteractions`. Communication probabilities were calculated using `computeCommunProb` with `type = "triMean"`, `raw.use = TRUE`, `population.size = TRUE`, `do.fast = TRUE`, `nboot = 100`, `seed.use = 1`, `Kh = 0.5`, and Hill coefficient `n = 1`. Communication involving domains with fewer than three samples was excluded by `filterCommunication(min.cells = 3)`. L–R interactions with CellChat permutation \(P < 0.05\) were retained using `subsetCommunication`, and pathway-level probabilities and aggregated networks were obtained with `computeCommunProbPathway` and `aggregateNet`, respectively, using the same 0.05 threshold.

For the separate pathway-level summary plot, the probability \(P_{stk}\) for pathway \(k\) was min–max scaled across all ordered domain pairs within that pathway:

\[
\widetilde P_{stk}=\frac{P_{stk}-\min_{s',t'}P_{s't'k}}
{\max_{s',t'}P_{s't'k}-\min_{s',t'}P_{s't'k}}.
\]

Pathway interactions were displayed when \(P_{stk}>0.01\), \(\widetilde P_{stk}>0.8\), and \(s\neq t\). This pathway-level display filter was not substituted for the L–R-level \(P\)-value filter used in downstream path construction. Autocrine L–R interactions were excluded from downstream analysis.

## NicheNet ligand activity and target inference

For each ordered pair \((s,t)\), candidate ligands were CellChat-supported ligands represented in the NicheNet prior matrix. Target-domain background genes were defined as genes with \(\log_2(\mathrm{TPM}+1)>1\) in at least three target-domain samples. DEGs in the target domain were ordered by decreasing `avg_log2FC`; up to the first 1,000 genes were selected and restricted to genes present in the prior matrix, yielding the gene set of interest \(G_t\). Gene symbols were converted to upper case for matching to the human-symbol NicheNet prior model.

Ligand activities were calculated using `predict_ligand_activities(..., single = TRUE)` in nichenetr (v2.0.0). AUROC, AUPR, corrected AUPR, and Pearson correlation were retained. All evaluated ligands were carried forward; no additional ligand-activity threshold was applied. For every ligand \(l\), `get_weighted_ligand_target_links` was used with `n = 250` to obtain the set \(H_l=G_t\cap\operatorname{Top250}(l)\), with weights \(W_{lg}=M_{gl}\). After combining all ligands and removing missing links, a global threshold \(\tau\) was defined as the 0.25 quantile (R type-7 quantile) of the weights in \(H=\bigcup_l H_l\). Following `prepare_ligand_target_visualization(cutoff = 0.25)`, entries below \(\tau\) in the prior matrix were set to zero; the matrix was restricted to the ligands and targets represented in \(H\), and all-zero ligand columns and target rows were removed. Positive entries in this sparsified matrix defined the active ligand–target links. Consequently, positive prior links among retained ligands and targets can be present in the final matrix even if they were not themselves members of \(H\).

The exact prior model was the NicheNet v1 ligand–target matrix (25,345 target genes × 688 ligands), downloaded from Zenodo record 3260758 (DOI: 10.5281/zenodo.3260758; `ligand_target_matrix.rds`; MD5 `f62e1efc681eb85176467eda05502aa0`).

## pySCENIC regulon integration and path filtering

pySCENIC (v0.12.0) was used to reconstruct regulons independently for pairs of adjacent developmental stages. TF–target adjacencies with `importance > 1` were retained and restricted to TFs represented in the AUCell output. Each regulon was labelled as `TF__stage1_stage2`; regulons whose labels contained the analysed stage were considered. Sample-level regulon activities were quantified using AUCell (v1.16.0).

Let \(T_{st}\) denote the active NicheNet target genes for a domain pair and \(G_q\) the complete target list of regulon \(q\). Only regulons with \(G_q\cap T_{st}\neq\varnothing\) were considered. For each such regulon, InferPath calculated the target fraction and mean target-domain activity as

\[
E_q=\frac{|G_q\cap T_{st}|}{|G_q|},\qquad
\bar A_{q,t}=\frac{1}{n_t}\sum_{i\in t}A_{qi},
\]

where \(n_t\) is the number of target-domain samples. For the original InferPath analysis, the filtering threshold was the 0.75 quantile of \(E_q\) over all candidate regulon–target pairs \((q,g)\), with \(E_q\) repeated for each active target \(g\) in that regulon. Pairs satisfying the strict criterion \(E_q>Q_{0.75}\) were retained. Finally, complete paths were constructed by joining the filtered CellChat L–R table, active NicheNet ligand–target matrix, and filtered regulon–target pairs by ligand and target-gene identifiers.

## Implementation and reproducibility

InferPath is implemented as a standalone R package (v0.1.0) with documented functions for expression preprocessing, CellChat inference, NicheNet analysis, pySCENIC adjacency import, regulon integration, evidence-path construction, visualization, and standardized export. The manuscript analyses used CellChat (v1.5.0), nichenetr (v2.0.0), pySCENIC (v0.12.0), and AUCell (v1.16.0). The nichenetr package version is distinct from the version of the NicheNet v1 prior matrix described above. The package returns complete path and edge tables, all component scores, numerical thresholds, analysis parameters, package versions, and `sessionInfo()`. Unit tests cover the filtering and integration rules, and a reference-validation script reproduces the E5.5 regulon statistics and path counts from the original analysis. The source code and reproduction instructions are available at https://github.com/Cui-GZLab/InferPath, and the archived InferPath v0.1.0 software release is available at https://doi.org/10.5281/zenodo.25404368.
