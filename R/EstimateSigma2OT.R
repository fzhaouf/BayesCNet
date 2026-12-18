#' Estimate Sigma2 using empirical optimal transport
#'
#' Data-driven alternative to \code{\link{AddCellTypeHierarchy}} for when no
#' biological cell type hierarchy is available. Cell type relationships
#' (\eqn{\Sigma_2}) are estimated from the data:
#' \enumerate{
#'   \item Samples (metacells by default) are projected onto the top
#'     \code{n_pcs} principal components.
#'   \item For every pair of cell types \eqn{(i, j)}, the empirical
#'     2-Wasserstein distance \eqn{d_{OT}(i, j)} between their point clouds is
#'     computed by exact optimal transport with uniform weights and squared
#'     Euclidean ground cost (Waddington-OT style; Schiebinger et al. 2019).
#'   \item Distances are converted to a correlation-type matrix with an
#'     exponential kernel, \eqn{\Sigma_2(i, j) = \exp(-d_{OT}(i, j) / \tau)},
#'     with unit diagonal. By default \eqn{\tau} is the median off-diagonal
#'     distance.
#' }
#' The kernel of a Wasserstein distance is not guaranteed to be positive
#' definite, so if needed the matrix is projected to the nearest positive
#' definite matrix (eigenvalue flooring) and rescaled to unit diagonal.
#'
#' The result is stored in the same slot used by
#' \code{AddCellTypeHierarchy}, so \code{\link{RunBayesCNet}} uses it directly.
#'
#' @param object A BayesCNet object. Unless \code{data} is supplied,
#'   \code{\link{AggregateByKNN}} must have been run.
#' @param assay Which aggregated modality to use: \code{"rna"} (default) or
#'   \code{"atac"}. Ignored when \code{data} is supplied.
#' @param data Optional matrix (features x samples) to use instead of the
#'   aggregated data, e.g. single-cell expression or a transposed embedding
#'   such as \code{t(Embeddings(seurat, "pca"))}. Requires \code{cell_types}.
#' @param cell_types Cell type label for each column of \code{data}.
#' @param features Optional subset of features (rownames) used for PCA.
#' @param n_pcs Number of principal components (default: 10).
#' @param lambda Kernel bandwidth \eqn{\tau}. Default \code{NULL} uses the
#'   median off-diagonal OT distance.
#' @param log_transform Apply \code{log1p} before PCA. Defaults to \code{TRUE}
#'   for aggregated data and \code{FALSE} for user-supplied \code{data}.
#' @param max_samples_per_type Cell types with more samples than this are
#'   randomly subsampled before OT (exact OT scales super-linearly).
#'   Default 1000; use \code{Inf} to disable.
#' @param seed Random seed for subsampling (default: 123).
#' @param verbose Print progress messages (default: TRUE).
#'
#' @return Updated BayesCNet object. \code{object@cell_type_hierarchy} contains
#'   \code{sigma2}, the OT distance matrix \code{ot_distance}, the bandwidth
#'   \code{lambda}, and \code{method = "ot"}.
#' @export
#'
#' @examples
#' \dontrun{
#' bcnet <- AggregateByKNN(bcnet, k = 50)
#' bcnet <- EstimateSigma2OT(bcnet, assay = "rna", n_pcs = 10)
#' bcnet@cell_type_hierarchy$sigma2
#'
#' # Or from a joint embedding of single cells (e.g. WNN/PCA)
#' bcnet <- EstimateSigma2OT(bcnet,
#'                           data = t(Embeddings(seurat_obj, "pca")[, 1:30]),
#'                           cell_types = seurat_obj$celltype)
#' }
EstimateSigma2OT <- function(object,
                             assay = c("rna", "atac"),
                             data = NULL,
                             cell_types = NULL,
                             features = NULL,
                             n_pcs = 10,
                             lambda = NULL,
                             log_transform = is.null(data),
                             max_samples_per_type = 1000,
                             seed = 123,
                             verbose = TRUE) {

  if (!inherits(object, "BayesCNet")) {
    stop("object must be a BayesCNet object")
  }
  assay <- match.arg(assay)
  # Evaluate the default (which depends on 'data') before 'data' is reassigned
  force(log_transform)

  if (is.null(data)) {
    if (length(object@aggregated_data) == 0) {
      stop("Data not aggregated. Run AggregateByKNN() first, ",
           "or supply 'data' and 'cell_types'.")
    }
    data <- object@aggregated_data[[assay]]
    assignments <- object@aggregated_data$cell_assignments
    cell_types <- assignments[, ncol(assignments)]
    source_label <- paste0("aggregated ", assay)
  } else {
    if (is.null(cell_types)) {
      stop("cell_types must be provided when data is supplied")
    }
    source_label <- "user-supplied data"
  }
  cell_types <- as.character(cell_types)

  # Cell types that inference will need
  required_ct <- NULL
  if (length(object@aggregated_data) > 0) {
    assignments <- object@aggregated_data$cell_assignments
    required_ct <- unique(assignments[, ncol(assignments)])
  } else if (nrow(object@cell_metadata) > 0) {
    required_ct <- unique(object@cell_metadata$cell_type)
  }
  if (!is.null(required_ct)) {
    missing_ct <- setdiff(required_ct, unique(cell_types))
    if (length(missing_ct) > 0) {
      stop("Cell types in the object have no samples in 'data': ",
           paste(missing_ct, collapse = ", "))
    }
  }
  celltypes_levels <- if (!is.null(required_ct)) {
    c(required_ct, setdiff(unique(cell_types), required_ct))
  } else {
    unique(cell_types)
  }

  if (!is.null(features)) {
    features <- intersect(features, rownames(data))
    if (length(features) < 2) {
      stop("Fewer than 2 of the requested features found in data")
    }
    data <- data[features, , drop = FALSE]
  }
  data <- as.matrix(data)
  if (log_transform) {
    if (any(data < 0, na.rm = TRUE)) {
      stop("log_transform = TRUE but data contains negative values")
    }
    data <- log1p(data)
  }

  if (verbose) {
    message("Estimating Sigma2 by empirical optimal transport (",
            source_label, ")...")
  }

  ot <- estimate_sigma2_ot(
    data_mat = data,
    celltype = cell_types,
    celltypes_levels = celltypes_levels,
    n_pcs = n_pcs,
    lambda = lambda,
    max_samples_per_type = max_samples_per_type,
    seed = seed,
    verbose = verbose
  )

  object@cell_type_hierarchy <- list(
    method = "ot",
    sigma2 = ot$Sigma2,
    ot_distance = ot$distance,
    lambda = ot$lambda,
    n_pcs = ot$n_pcs,
    variance_explained = ot$variance_explained,
    pd_adjusted = ot$pd_adjusted,
    source = source_label,
    cell_types = rownames(ot$Sigma2)
  )

  object@parameters$sigma2_method <- "ot"
  object@parameters$ot_lambda <- ot$lambda
  object@parameters$ot_n_pcs <- ot$n_pcs
  object@parameters$ot_source <- source_label

  if (verbose) message("Sigma2 estimated for ", nrow(ot$Sigma2), " cell types")

  return(object)
}

#' Estimate Sigma2 from data with empirical optimal transport (internal)
#'
#' @param data_mat Matrix, features x samples
#' @param celltype Cell type label per sample (column)
#' @param celltypes_levels Cell type order of the output (default: sorted)
#' @param n_pcs Number of principal components
#' @param lambda Kernel bandwidth; NULL = median off-diagonal distance
#' @param max_samples_per_type Subsample cell types larger than this
#' @param seed Random seed for subsampling
#' @param verbose Print messages
#'
#' @return List with Sigma2, distance, lambda, n_pcs, variance_explained,
#'   pd_adjusted
#' @keywords internal
estimate_sigma2_ot <- function(data_mat, celltype, celltypes_levels = NULL,
                               n_pcs = 10, lambda = NULL,
                               max_samples_per_type = Inf,
                               seed = 123, verbose = TRUE) {

  if (!requireNamespace("transport", quietly = TRUE)) {
    stop("Package 'transport' is required for EstimateSigma2OT(). ",
         "Install it with install.packages('transport').")
  }

  data_mat <- as.matrix(data_mat)
  if (ncol(data_mat) != length(celltype)) {
    stop("Number of columns in data (", ncol(data_mat),
         ") must equal length of cell_types (", length(celltype), ")")
  }
  if (anyNA(data_mat)) stop("data contains NA values")

  if (is.null(celltypes_levels)) {
    ct_labels <- sort(unique(celltype))
  } else {
    ct_labels <- celltypes_levels
    missing_ct <- setdiff(unique(celltype), ct_labels)
    if (length(missing_ct) > 0) {
      stop("Cell types in data not in celltypes_levels: ",
           paste(missing_ct, collapse = ", "))
    }
  }
  n_celltypes <- length(ct_labels)
  if (n_celltypes < 2) {
    stop("Need at least 2 cell types, found: ", n_celltypes)
  }

  # Sample indices per cell type, subsampling very large groups
  set.seed(seed)
  idx_list <- lapply(ct_labels, function(ct) {
    idx <- which(celltype == ct)
    if (length(idx) == 0) stop("Cell type '", ct, "' has no samples")
    if (length(idx) > max_samples_per_type) {
      idx <- sort(sample(idx, max_samples_per_type))
    }
    idx
  })
  names(idx_list) <- ct_labels
  sample_sizes <- lengths(idx_list)

  if (verbose) {
    message("  Samples per cell type: ",
            paste(paste0(ct_labels, "=", sample_sizes), collapse = ", "))
  }

  # PCA on all retained samples jointly (samples x features)
  all_idx <- unlist(idx_list, use.names = FALSE)
  X <- t(data_mat[, all_idx, drop = FALSE])
  X <- X[, apply(X, 2, stats::var) > 0, drop = FALSE]
  if (ncol(X) == 0) stop("All features have zero variance")

  max_pcs <- min(nrow(X) - 1, ncol(X))
  if (n_pcs > max_pcs) {
    warning("n_pcs (", n_pcs, ") exceeds the maximum possible (", max_pcs,
            "). Using ", max_pcs, ".")
    n_pcs <- max_pcs
  }

  pca <- stats::prcomp(X, center = TRUE, scale. = FALSE, rank. = n_pcs)
  scores <- pca$x[, seq_len(n_pcs), drop = FALSE]
  var_explained <- sum(pca$sdev[seq_len(n_pcs)]^2) / sum(pca$sdev^2)
  if (verbose) {
    message("  PCA: ", n_pcs, " PCs explain ",
            round(100 * var_explained, 1), "% of variance")
  }

  group <- rep(seq_len(n_celltypes), times = sample_sizes)
  scores_by_ct <- lapply(seq_len(n_celltypes),
                         function(i) scores[group == i, , drop = FALSE])

  # Pairwise empirical 2-Wasserstein distances
  if (verbose) {
    message("  Computing ", n_celltypes * (n_celltypes - 1) / 2,
            " pairwise Wasserstein distances...")
  }
  D <- matrix(0, n_celltypes, n_celltypes,
              dimnames = list(ct_labels, ct_labels))
  for (i in seq_len(n_celltypes - 1)) {
    for (j in (i + 1):n_celltypes) {
      D[i, j] <- D[j, i] <- wasserstein2_empirical(scores_by_ct[[i]],
                                                   scores_by_ct[[j]])
    }
  }

  off_diag <- D[upper.tri(D)]
  if (is.null(lambda)) {
    lambda <- stats::median(off_diag)
    if (verbose) {
      message("  Auto-selected lambda = ", signif(lambda, 4),
              " (median OT distance)")
    }
  }
  if (!is.finite(lambda) || lambda <= 0) {
    stop("lambda must be positive (got ", lambda, "). Cell types may be ",
         "indistinguishable in the chosen representation.")
  }

  Sigma2 <- exp(-D / lambda)
  diag(Sigma2) <- 1

  pd <- nearest_pd_correlation(Sigma2)
  if (pd$adjusted && verbose) {
    message("  Sigma2 was not positive definite (min eigenvalue ",
            signif(pd$min_eigen, 3), "); projected to nearest PD matrix")
  }
  Sigma2 <- pd$matrix

  if (verbose) {
    message("  OT distance range: [", signif(min(off_diag), 4), ", ",
            signif(max(off_diag), 4), "]")
    message("  Sigma2 off-diagonal range: [",
            round(min(Sigma2[upper.tri(Sigma2)]), 3), ", ",
            round(max(Sigma2[upper.tri(Sigma2)]), 3), "]")
  }

  list(Sigma2 = Sigma2, distance = D, lambda = lambda, n_pcs = n_pcs,
       variance_explained = var_explained, pd_adjusted = pd$adjusted)
}

#' Empirical 2-Wasserstein distance between two point clouds (internal)
#'
#' Exact OT with uniform weights and squared Euclidean cost, solved with
#' \code{transport::transport}. Integer masses (n2 per source point, n1 per
#' target point) are used so that total masses match exactly.
#'
#' @param X1,X2 Matrices (points x dimensions)
#'
#' @return \eqn{W_2 = \sqrt{\min_\pi \sum \pi_{ij} \|x_i - y_j\|^2}}
#' @keywords internal
wasserstein2_empirical <- function(X1, X2) {
  n1 <- nrow(X1)
  n2 <- nrow(X2)
  # Squared Euclidean cost matrix (n1 x n2)
  cost <- outer(rowSums(X1^2), rowSums(X2^2), "+") - 2 * tcrossprod(X1, X2)
  cost[cost < 0] <- 0

  if (n1 == 1 || n2 == 1) {
    return(sqrt(mean(cost)))
  }

  # transport() prints solver progress to stdout; keep it quiet
  utils::capture.output(
    plan <- suppressMessages(
      transport::transport(rep(n2, n1), rep(n1, n2), costm = cost,
                           method = "shortsimplex")
    )
  )
  total <- sum(cost[cbind(plan$from, plan$to)] * plan$mass) / (n1 * n2)
  sqrt(max(total, 0))
}

#' Project a symmetric matrix to the nearest PD correlation-type matrix
#'
#' @param S Symmetric matrix with unit diagonal
#' @param eps Relative eigenvalue floor
#'
#' @return List with matrix, adjusted (logical), min_eigen
#' @keywords internal
nearest_pd_correlation <- function(S, eps = 1e-6) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  min_eig <- min(e$values)
  floor_val <- eps * max(e$values)
  if (min_eig >= floor_val) {
    return(list(matrix = S, adjusted = FALSE, min_eigen = min_eig))
  }
  vals <- pmax(e$values, floor_val)
  M <- e$vectors %*% (vals * t(e$vectors))
  d <- sqrt(diag(M))
  M <- M / outer(d, d)
  M <- (M + t(M)) / 2
  diag(M) <- 1
  dimnames(M) <- dimnames(S)
  list(matrix = M, adjusted = TRUE, min_eigen = min_eig)
}
