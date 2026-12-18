# BayesCNet (development version)

## New features

* `EstimateSigma2OT()` estimates the cell type covariance `Sigma2` from data
  using empirical optimal transport (2-Wasserstein distances between cell
  types in PCA space, exponential kernel). It is a data-driven alternative to
  `AddCellTypeHierarchy()` when no cell type hierarchy is available.

## Bug fixes and improvements

* The promoter region is now a symmetric window of TSS +/- 500 bp.
  Previously it was `[TSS - 500, TSS]`, which is upstream only for genes on
  the + strand and falls inside the gene body for genes on the - strand
  (the annotation has no strand information).
* The importance score now matches the published definition: posterior
  mean divided by posterior variance, `Pmean / Pvar`, with its sign kept.
  Previously it was `abs(Pmean) / sqrt(Pvar)`. Larger positive values
  indicate stronger evidence for a linkage.
* Posterior expectation of the noise variance now follows the model
  specification, `sigma2_n = b_n / (alpha_n - 2)` with
  `sigma2 ~ IG(alpha_0 / 2, b_0 / 2)`. Posterior means are unchanged;
  posterior variances change by a factor of about N / (N - 1).
* `RunBayesCNet()` is about 20x faster: closed-form prior precision, one
  Cholesky factorisation per gene, peaks parsed once, and no full posterior
  covariance is formed.
* The SURE weight for `Sigma1` no longer produces `NaN` when the number of
  peaks is greater than or equal to the number of metacells, and the
  fallback no longer fails with an undefined variable.
* Gene expression and accessibility rows are explicitly aligned by cell type
  inside the model, so results no longer depend on metacell column order.
* A gene that fails no longer aborts the whole run. It is skipped with a
  warning.
* Parallel inference uses forked workers on Unix instead of copying the full
  object to each worker.
* Peak names in `chr_start_end`, `chr-start-end` and `chr:start-end` formats
  are all supported.
* Seurat, Signac and igraph functions are now called with explicit
  namespaces, so `CreateBayesCNetFromMatrices()` and
  `AddVariableGenes(method = "markers")` work without attaching Seurat and
  Signac. Deprecated igraph calls were replaced.
* `RunBayesCNet()` checks that `Sigma2` covers every cell type in the data.

# BayesCNet 0.1.0

* Added a `NEWS.md` file to track changes to the package.
