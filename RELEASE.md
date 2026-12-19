# GitHub release procedure

1. Confirm the recorded release information:
   - Maintainer: Guizhong Cui (`cui_guizhong@gzlab.ac.cn`).
   - Repository: `https://github.com/Cui-GZLab/InferPath`.
   - Original component versions: nichenetr 2.0.0, pySCENIC 0.12.0, and AUCell 1.16.0.
2. Initialize or update the GitHub repository and push the package root as the repository root.
3. Verify locally:

   ```sh
   R CMD build .
   R CMD check --as-cran InferPath_0.1.0.tar.gz
   ```

4. Run the E5.5 validation against the external source data.
5. Create and push tag `v0.1.0`.
6. Create a GitHub release titled `InferPath v0.1.0`, copy `NEWS.md` into the notes, and attach `InferPath_0.1.0.tar.gz`.
7. Optionally archive the same release in Zenodo and add the resulting software DOI to the manuscript.

## Local validation status

- Source installation: passed.
- Core unit tests: passed (25 testthat assertions plus equivalent base-R checks).
- `R CMD check --no-manual --ignore-vignettes`: **Status: OK**; CellChat and nichenetr were unavailable Suggested packages and were therefore not checked.
- E5.5 reference validation: passed (34 candidate regulon–target pairs, 9 selected regulons, 18 complete paths, with numerical agreement).
- Full NicheNet execution: not validated locally because nichenetr 2.2.1.1 crashed during lazy loading in the local R 4.5.1 environment.
- Plotting and vignette execution: delegated to the clean GitHub CI environment because the local R/ggplot2 dependency combination crashes on process exit after successful assertions.

No GitHub push or public release has been performed by the local packaging workflow; these steps require the owner's repository and authorization.
