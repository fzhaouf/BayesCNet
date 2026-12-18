# Unit tests for BayesCNet package

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Small synthetic BayesCNet object built directly (no Seurat/WNN needed).
# Genes sit at known TSSs on chr1 and peaks are placed around them.
make_test_object <- function(cells_per_type = c(TypeA = 60, TypeB = 60, TypeC = 40),
                             n_genes = 5, peaks_per_gene = 8, seed = 1) {
  set.seed(seed)
  cell_types <- rep(names(cells_per_type), cells_per_type)
  n_cells <- length(cell_types)
  cell_names <- paste0("Cell", seq_len(n_cells))

  tss <- seq(1e6, by = 2e6, length.out = n_genes)
  genes <- paste0("Gene", seq_len(n_genes))
  peak_starts <- as.vector(sapply(tss, function(t) {
    c(t - 400, t + seq_len(peaks_per_gene - 1) * 5000)
  }))
  peaks <- paste0("chr1-", peak_starts, "-", peak_starts + 300)

  # Cell-type-specific accessibility and expression driven by the peaks
  ct_shift <- setNames(seq(0.1, 0.4, length.out = length(cells_per_type)),
                       names(cells_per_type))
  atac <- matrix(rbinom(length(peaks) * n_cells, 1,
                        prob = rep(ct_shift[cell_types], each = length(peaks))),
                 nrow = length(peaks),
                 dimnames = list(peaks, cell_names))
  rna <- matrix(rpois(n_genes * n_cells, 3), nrow = n_genes,
                dimnames = list(genes, cell_names))
  for (g in seq_len(n_genes)) {
    rows <- ((g - 1) * peaks_per_gene + 2):(g * peaks_per_gene)
    rna[g, ] <- rna[g, ] + rpois(n_cells, 5 * colSums(atac[rows[1:2], ]))
  }

  emb <- cbind(rnorm(n_cells, mean = as.integer(factor(cell_types)) * 5),
               rnorm(n_cells))
  dimnames(emb) <- list(cell_names, c("UMAP_1", "UMAP_2"))

  new("BayesCNet",
      RNA = rna,
      ATAC = atac,
      cell_metadata = data.frame(cell_type = cell_types, row.names = cell_names),
      cell_embeddings = emb,
      embedding_type = "umap")
}

test_annotation <- function(n_genes = 5) {
  data.frame(gene = paste0("Gene", seq_len(n_genes)),
             chr = "chr1",
             tss = seq(1e6, by = 2e6, length.out = n_genes),
             stringsAsFactors = FALSE)
}

# Independent implementation of the model in the Supplementary Notes,
# written with explicit inverses so it does not share code with the package.
naive_bayescnet <- function(Y, Z, ct, Sigma2, lambda = 1e-6, a0 = 1, b0 = 1) {
  ct_levels <- unique(ct)
  C <- length(ct_levels); P <- ncol(Z); N <- nrow(Z)
  X <- as.matrix(Matrix::bdiag(lapply(ct_levels, function(c) Z[ct == c, , drop = FALSE])))
  Y <- unlist(lapply(ct_levels, function(c) Y[ct == c]))
  Zs <- do.call(rbind, lapply(ct_levels, function(c) Z[ct == c, , drop = FALSE]))
  s <- svd(Sigma2[ct_levels, ct_levels])
  S_half <- s$u %*% diag(sqrt(s$d)) %*% t(s$v)
  K <- kronecker(S_half, diag(P))
  Xt <- X %*% K
  r <- residuals(lm(Y ~ Zs - 1))
  w <- max(sum(r^2) / (P * var(r)) - 1, 0.01)
  Sigma1 <- w * solve(t(Zs) %*% Zs + lambda * diag(P))
  V0 <- kronecker(diag(C), Sigma1)
  Vn <- solve(solve(V0) + t(Xt) %*% Xt)
  gn <- Vn %*% (t(Xt) %*% Y)
  an <- a0 + N
  bn <- as.numeric(b0 + sum(Y^2) - t(gn) %*% solve(Vn) %*% gn)
  s2 <- bn / (an - 2)
  list(mean = matrix(K %*% gn, P, C),
       var = matrix(diag(K %*% (s2 * Vn) %*% t(K)), P, C))
}

# ---------------------------------------------------------------------------
# Object creation and preparation
# ---------------------------------------------------------------------------

test_that("BayesCNet object can be created from a Seurat object", {
  skip_if_not_installed("Seurat")
  obj <- make_test_object()
  so <- suppressWarnings(Seurat::CreateSeuratObject(counts = obj@RNA))
  so[["ATAC"]] <- suppressWarnings(Seurat::CreateAssayObject(counts = obj@ATAC))
  so$celltype <- obj@cell_metadata$cell_type
  so[["umap"]] <- Seurat::CreateDimReducObject(embeddings = obj@cell_embeddings,
                                               key = "UMAP_", assay = "RNA")

  bcnet <- suppressWarnings(CreateBayesCNet(so, cell_type_col = "celltype"))

  expect_s4_class(bcnet, "BayesCNet")
  expect_equal(dim(GetRNA(bcnet)), dim(obj@RNA))
  expect_equal(dim(GetATAC(bcnet)), dim(obj@ATAC))
  expect_equal(nrow(GetCellMetadata(bcnet)), ncol(obj@RNA))
  expect_equal(bcnet@embedding_type, "umap")
})

test_that("Cell type hierarchy produces a valid Sigma2", {
  bcnet <- make_test_object()
  edges <- c("Root", "TypeA", "Root", "Mid", "Mid", "TypeB", "Mid", "TypeC")
  bcnet <- AddCellTypeHierarchy(bcnet, edges, lambda = 1.0)

  S <- bcnet@cell_type_hierarchy$sigma2
  expect_equal(bcnet@cell_type_hierarchy$method, "hierarchy")
  expect_s3_class(bcnet@cell_type_hierarchy$graph, "igraph")
  expect_setequal(rownames(S), c("TypeA", "TypeB", "TypeC"))
  expect_equal(unname(diag(S)), rep(1, 3))
  expect_true(isSymmetric(unname(S)))
  expect_gt(min(eigen(S, symmetric = TRUE)$values), 0)
  # Siblings under "Mid" are more related than cousins
  expect_gt(S["TypeB", "TypeC"], S["TypeA", "TypeB"])
})

test_that("Gene annotation validation works", {
  bcnet <- make_test_object()
  bcnet <- AddGeneAnnotation(bcnet, test_annotation())
  expect_equal(nrow(bcnet@gene_annotation), 5)

  bad_annot <- data.frame(gene = "Gene1", chromosome = "chr1")
  expect_error(AddGeneAnnotation(bcnet, bad_annot), "missing required columns")
})

test_that("Aggregation parameters are validated", {
  bcnet <- make_test_object()
  expect_error(AggregateByKNN(bcnet, k = 50), "Cell types with fewer than k cells")
  expect_error(AggregateByKNN(bcnet, k = 5, max_overlap = 1.5),
               "max_overlap must be between 0 and 1")
})

test_that("IsReadyForInference works correctly", {
  bcnet <- make_test_object()
  expect_false(suppressMessages(IsReadyForInference(bcnet)))

  bcnet <- AddCellTypeHierarchy(bcnet, c("Root", "TypeA", "Root", "TypeB",
                                         "Root", "TypeC"))
  bcnet <- AddGeneAnnotation(bcnet, test_annotation())
  bcnet <- AggregateByKNN(bcnet, k = 10)
  bcnet <- AddVariableGenes(bcnet, method = "custom", genes = paste0("Gene", 1:5))
  expect_true(suppressMessages(IsReadyForInference(bcnet)))
})

# ---------------------------------------------------------------------------
# Inference correctness
# ---------------------------------------------------------------------------

test_that("Peak overlap handles '-', '_' and ':' formats", {
  peaks <- c("chr1_100_200", "chr1-300-400", "chr1:500-600", "chr2_100_200")
  expect_equal(find_overlapping_coordinates(peaks, "chr1_150_550"),
               c("chr1_100_200", "chr1-300-400", "chr1:500-600"))
  expect_equal(find_overlapping_coordinates(peaks, "chr1_201_299"), character(0))
  expect_equal(find_overlapping_coordinates(peaks, "chr1_200_200"), "chr1_100_200")
})

test_that("process_gene_inference matches the Supplementary Notes formulas", {
  set.seed(42)
  cts <- c("A", "B", "C")
  ct <- rep(cts, c(12, 9, 7))
  N <- length(ct)
  peaks <- paste0("chr1_", seq(1000, by = 1000, length.out = 6), "_",
                  seq(1000, by = 1000, length.out = 6) + 200)
  atac <- matrix(rpois(6 * N, 4), nrow = 6, dimnames = list(peaks, NULL))
  rna <- matrix(rnorm(N, 10) + 0.5 * atac[2, ], nrow = 1, dimnames = list("G", NULL))
  Sigma2 <- matrix(c(1, .6, .3, .6, 1, .4, .3, .4, 1), 3, dimnames = list(cts, cts))
  gi <- data.frame(gene = "G", chr = "chr1", tss = 50000, stringsAsFactors = FALSE)

  res <- process_gene_inference(1, gi, rna, atac, ct, Sigma2, window = 1e5)
  ref <- naive_bayescnet(rna[1, ], t(atac), ct, Sigma2)

  expect_equal(nrow(res), 6 * 3)
  for (j in seq_along(cts)) {
    r <- res[res$CellType == cts[j], ]
    expect_equal(r$Pmean, ref$mean[, j], tolerance = 1e-6)
    expect_equal(r$Pvar, ref$var[, j], tolerance = 1e-6)
  }
  expect_equal(res$Importance, res$Pmean / res$Pvar)
})

test_that("Promoter is the peak overlapping TSS +/- 500 bp", {
  set.seed(11)
  ct <- rep(c("A", "B"), c(12, 12))
  # Peak 1 lies just downstream of the TSS (50000); others are distal
  peaks <- c("chr1_50200_50400", "chr1_60000_60300", "chr1_70000_70300",
             "chr1_80000_80300")
  atac <- matrix(rpois(4 * 24, 4), nrow = 4, dimnames = list(peaks, NULL))
  rna <- matrix(rnorm(24, 5), nrow = 1, dimnames = list("G", NULL))
  Sigma2 <- matrix(c(1, .5, .5, 1), 2, dimnames = list(c("A", "B"), c("A", "B")))
  gi <- data.frame(gene = "G", chr = "chr1", tss = 50000, stringsAsFactors = FALSE)

  res <- process_gene_inference(1, gi, rna, atac, ct, Sigma2, window = 1e5)
  expect_true(all(res$Peak1 == "chr1_50200_50400"))
  expect_false("chr1_50200_50400" %in% res$Peak2)
})

test_that("process_gene_inference is invariant to metacell column order", {
  set.seed(7)
  ct <- rep(c("A", "B"), c(10, 10))
  peaks <- paste0("chr1_", c(1000, 3000, 5000), "_", c(1200, 3200, 5200))
  atac <- matrix(rpois(3 * 20, 4), nrow = 3, dimnames = list(peaks, NULL))
  rna <- matrix(rnorm(20, 5) + atac[1, ], nrow = 1, dimnames = list("G", NULL))
  Sigma2 <- matrix(c(1, .5, .5, 1), 2, dimnames = list(c("A", "B"), c("A", "B")))
  gi <- data.frame(gene = "G", chr = "chr1", tss = 50000, stringsAsFactors = FALSE)

  perm <- sample(20)
  r1 <- process_gene_inference(1, gi, rna, atac, ct, Sigma2, window = 1e5)
  r2 <- process_gene_inference(1, gi, rna[, perm, drop = FALSE],
                               atac[, perm], ct[perm], Sigma2, window = 1e5)
  r2 <- r2[match(paste(r1$CellType, r1$Peak2), paste(r2$CellType, r2$Peak2)), ]
  expect_equal(r1$Pmean, r2$Pmean, tolerance = 1e-8)
  expect_equal(r1$Pvar, r2$Pvar, tolerance = 1e-8)
})

test_that("SURE weight is finite and floored when P >= N", {
  set.seed(1)
  Z <- matrix(rpois(10 * 15, 3), 10, 15)
  expect_equal(estimate_sure_weight(Z, rnorm(10)), 0.01)
  Z <- matrix(rpois(50 * 5, 3), 50, 5)
  w <- estimate_sure_weight(Z, rnorm(50))
  expect_true(is.finite(w) && w >= 0.01)
})

test_that("RunBayesCNet runs end-to-end and validates Sigma2 cell types", {
  bcnet <- make_test_object()
  bcnet <- AddCellTypeHierarchy(bcnet, c("Root", "TypeA", "Root", "TypeB",
                                         "Root", "TypeC"))
  bcnet <- AddGeneAnnotation(bcnet, test_annotation())
  bcnet <- AggregateByKNN(bcnet, k = 10)
  bcnet <- AddVariableGenes(bcnet, method = "custom", genes = paste0("Gene", 1:5))

  out <- RunBayesCNet(bcnet, window = 50000, verbose = FALSE)
  res <- out@inference_results
  expect_setequal(unique(res$CellType), c("TypeA", "TypeB", "TypeC"))
  expect_true(all(is.finite(res$Pmean)) && all(res$Pvar > 0))
  expect_equal(nrow(GetCellTypeSpecificNetwork(out, "TypeA", top_n = 3)), 3)

  if (.Platform$OS.type == "unix") {
    out2 <- RunBayesCNet(bcnet, window = 50000, cores = 2, verbose = FALSE)
    expect_equal(out2@inference_results, res)
  }

  bad <- bcnet
  bad@cell_type_hierarchy$sigma2 <- bad@cell_type_hierarchy$sigma2[1:2, 1:2]
  expect_error(RunBayesCNet(bad, verbose = FALSE), "missing from Sigma2")
})

# ---------------------------------------------------------------------------
# Sigma2 by empirical optimal transport
# ---------------------------------------------------------------------------

test_that("Empirical W2 distance is exact for known cases", {
  skip_if_not_installed("transport")
  set.seed(3)
  X <- matrix(rnorm(40 * 3), 40, 3)
  shift <- c(3, -1, 2)
  # Translation: W2 equals the norm of the shift
  expect_equal(wasserstein2_empirical(X, sweep(X, 2, shift, "+")),
               sqrt(sum(shift^2)), tolerance = 1e-8)
  # Identical clouds (in a different order) are at distance 0
  expect_equal(wasserstein2_empirical(X, X[sample(40), ]), 0, tolerance = 1e-8)
  # Unequal sample sizes agree with transport::wasserstein
  Y <- matrix(rnorm(25 * 3, 1), 25, 3)
  ref <- transport::wasserstein(transport::wpp(X, rep(1 / 40, 40)),
                                transport::wpp(Y, rep(1 / 25, 25)), p = 2)
  expect_equal(wasserstein2_empirical(X, Y), ref, tolerance = 1e-6)
})

test_that("estimate_sigma2_ot recovers cell type proximity", {
  skip_if_not_installed("transport")
  set.seed(5)
  centers <- list(A = c(0, 0, 0), B = c(1, 0, 0), C = c(8, 8, 0))
  ct <- rep(names(centers), c(30, 25, 20))
  data <- sapply(ct, function(k) centers[[k]] + rnorm(3, sd = 0.3))
  res <- estimate_sigma2_ot(data, ct, celltypes_levels = c("C", "A", "B"),
                            n_pcs = 3, verbose = FALSE)
  S <- res$Sigma2

  expect_equal(rownames(S), c("C", "A", "B"))
  expect_equal(unname(diag(S)), rep(1, 3))
  expect_true(isSymmetric(S))
  expect_gt(min(eigen(S, symmetric = TRUE)$values), 0)
  expect_gt(S["A", "B"], S["A", "C"])
  expect_gt(S["A", "B"], S["B", "C"])
  expect_equal(res$lambda, median(res$distance[upper.tri(res$distance)]))
  expect_equal(S["A", "C"], exp(-res$distance["A", "C"] / res$lambda))

  res2 <- estimate_sigma2_ot(data, ct, n_pcs = 3, lambda = 2, verbose = FALSE)
  expect_equal(res2$lambda, 2)
})

test_that("nearest_pd_correlation repairs non-PD matrices", {
  S <- matrix(c(1, .9, -.9, .9, 1, .9, -.9, .9, 1), 3)
  out <- nearest_pd_correlation(S)
  expect_true(out$adjusted)
  expect_gt(min(eigen(out$matrix, symmetric = TRUE)$values), 0)
  expect_equal(diag(out$matrix), rep(1, 3))
})

test_that("EstimateSigma2OT integrates with the BayesCNet workflow", {
  skip_if_not_installed("transport")
  bcnet <- make_test_object()
  bcnet <- AddGeneAnnotation(bcnet, test_annotation())
  expect_error(EstimateSigma2OT(bcnet), "AggregateByKNN")

  bcnet <- AggregateByKNN(bcnet, k = 10)
  bcnet <- EstimateSigma2OT(bcnet, assay = "atac", n_pcs = 5, verbose = FALSE)
  h <- bcnet@cell_type_hierarchy
  expect_equal(h$method, "ot")
  expect_setequal(rownames(h$sigma2), c("TypeA", "TypeB", "TypeC"))
  expect_equal(unname(diag(h$sigma2)), rep(1, 3))
  expect_gt(min(eigen(h$sigma2, symmetric = TRUE)$values), 0)

  # Aggregated data is log1p-transformed by default
  manual <- estimate_sigma2_ot(log1p(bcnet@aggregated_data$atac),
                               h$cell_types[match(
                                 bcnet@aggregated_data$cell_assignments[
                                   , ncol(bcnet@aggregated_data$cell_assignments)],
                                 h$cell_types)],
                               celltypes_levels = h$cell_types,
                               n_pcs = 5, verbose = FALSE)
  expect_equal(h$sigma2, manual$Sigma2)

  # User-supplied single-cell data, with subsampling
  bc2 <- EstimateSigma2OT(bcnet, data = t(bcnet@cell_embeddings),
                          cell_types = bcnet@cell_metadata$cell_type,
                          n_pcs = 2, max_samples_per_type = 30, verbose = FALSE)
  expect_equal(bc2@cell_type_hierarchy$source, "user-supplied data")
  expect_error(EstimateSigma2OT(bcnet, data = t(bcnet@cell_embeddings)),
               "cell_types must be provided")
  expect_error(EstimateSigma2OT(bcnet, data = t(bcnet@cell_embeddings)[, 1:60],
                                cell_types = rep("TypeA", 60)),
               "have no samples")

  bcnet <- AddVariableGenes(bcnet, method = "custom", genes = paste0("Gene", 1:5))
  expect_true(suppressMessages(IsReadyForInference(bcnet)))
  out <- RunBayesCNet(bcnet, window = 50000, verbose = FALSE)
  expect_gt(nrow(out@inference_results), 0)
  expect_output(show(out), "optimal transport")
})
