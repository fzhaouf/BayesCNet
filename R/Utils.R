# This file contains helper functions for BayesCNet

#' Parse peak names into genomic coordinates
#'
#' Accepts "chr_start_end", "chr-start-end" or "chr:start-end".
#'
#' @param peaks Character vector of peak names
#'
#' @return Data frame with columns chr, start, end
#' @keywords internal
parse_peak_coordinates <- function(peaks) {
  m <- regmatches(peaks, regexec("^(.+)[_:-]([0-9]+)[_-]([0-9]+)$", peaks))
  ok <- lengths(m) == 4
  out <- data.frame(chr = rep(NA_character_, length(peaks)),
                    start = rep(NA_real_, length(peaks)),
                    end = rep(NA_real_, length(peaks)),
                    stringsAsFactors = FALSE)
  if (any(ok)) {
    parts <- do.call(rbind, m[ok])
    out$chr[ok] <- parts[, 2]
    out$start[ok] <- as.numeric(parts[, 3])
    out$end[ok] <- as.numeric(parts[, 4])
  }
  out
}

#' Find overlapping genomic coordinates
#'
#' @param peak_list Character vector of peaks in format "chr_start_end"
#' @param target_region Target region in same format
#' @param peak_coords Optional pre-parsed coordinates of \code{peak_list}
#'   (output of \code{parse_peak_coordinates}); avoids re-parsing per gene.
#'
#' @return Character vector of overlapping peaks
#' @keywords internal
find_overlapping_coordinates <- function(peak_list, target_region,
                                         peak_coords = NULL) {
  target <- parse_peak_coordinates(target_region)
  if (is.null(peak_coords)) {
    peak_coords <- parse_peak_coordinates(peak_list)
  }

  # Closed-interval overlap on the same chromosome
  overlapping <- !is.na(peak_coords$chr) &
    peak_coords$chr == target$chr &
    peak_coords$start <= target$end &
    peak_coords$end >= target$start

  return(peak_list[overlapping])
}

#' Estimate size factors for matrix normalization
#'
#' @param mat Count matrix
#'
#' @return Numeric vector of size factors
#' @keywords internal
estimateSizeFactorsForMatrix <- function(mat) {
  # Simple library size normalization
  # Can be replaced with more sophisticated methods
  col_sums <- colSums(mat)
  size_factors <- col_sums / stats::median(col_sums)
  return(size_factors)
}

#' Process a single gene for Bayesian inference
#'
#' Implements the conjugate normal-inverse-gamma model of BayesCNet
#' (Supplementary Notes, Zhao et al.):
#' \deqn{Y = \tilde{X} g + E,\quad \tilde{X} = X(\Sigma_2^{1/2} \otimes I_P)}
#' \deqn{g | \sigma^2 \sim N(0, \sigma^2 (I_C \otimes \Sigma_1)),\quad
#'       \sigma^2 \sim IG(\alpha_0/2, b_0/2)}
#' with \eqn{\Sigma_1 = w (Z^T Z + \lambda I_P)^{-1}} (empirical g-prior,
#' \eqn{w} from the SURE-type weight) and posterior
#' \eqn{V_n = (V_0^{-1} + \tilde{X}^T \tilde{X})^{-1}},
#' \eqn{g_n = V_n \tilde{X}^T Y},
#' \eqn{\sigma^2_n = b_n / (\alpha_n - 2)}. The importance score is the
#' posterior mean divided by the posterior variance (signed; larger positive
#' values indicate stronger evidence for an enhancer-gene linkage).
#'
#' @param gene_idx Gene index
#' @param gene_info Data frame with gene information
#' @param data_rna RNA data matrix
#' @param data_atac ATAC data matrix
#' @param cell_types_vector Cell type assignments
#' @param Sigma2_est Estimated covariance matrix
#' @param window Regulatory window size
#' @param regularization Regularization parameter
#' @param peak_coords Optional pre-parsed coordinates of \code{rownames(data_atac)}
#' @param Sigma2_sqrt Optional precomputed symmetric square root of
#'   \code{Sigma2_est} (already ordered by cell type)
#' @param alpha_0,b_0 Inverse-gamma hyperparameters (default 1, 1)
#' @param promoter_window Half-width (bp) of the promoter region centred on
#'   the TSS (default 500, i.e. TSS +/- 500 bp). A peak overlapping it is
#'   used as the promoter (Peak1) and excluded from candidate enhancers.
#'
#' @return Data frame with inference results
#' @keywords internal
process_gene_inference <- function(
    gene_idx,
    gene_info,
    data_rna,
    data_atac,
    cell_types_vector,
    Sigma2_est,
    window = 250000,
    regularization = 1e-6,
    peak_coords = NULL,
    Sigma2_sqrt = NULL,
    alpha_0 = 1,
    b_0 = 1,
    promoter_window = 500
) {

  # Extract gene information
  gene_name <- gene_info$gene[gene_idx]
  chr <- gene_info$chr[gene_idx]
  tss <- gene_info$tss[gene_idx]

  # Check if gene exists in RNA data
  if (!gene_name %in% rownames(data_rna)) {
    return(NULL)
  }

  # Define promoter (TSS +/- promoter_window, strand-agnostic) and
  # regulatory region (TSS +/- window)
  promoter <- paste0(chr, "_", max(tss - promoter_window, 1), "_",
                     tss + promoter_window)
  reg_start <- max(tss - window, 1)
  reg_end <- tss + window
  regulatory_region <- paste0(chr, "_", reg_start, "_", reg_end)

  # Get peaks in regulatory region
  potential_peaks <- rownames(data_atac)
  if (is.null(peak_coords)) {
    peak_coords <- parse_peak_coordinates(potential_peaks)
  }
  promoter_peaks <- find_overlapping_coordinates(potential_peaks, promoter,
                                                 peak_coords)
  if (length(promoter_peaks) != 1) {
    promoter_peaks <- promoter
  }

  enhancer_peaks <- find_overlapping_coordinates(potential_peaks,
                                                 regulatory_region,
                                                 peak_coords)
  enhancer_peaks <- setdiff(enhancer_peaks, promoter_peaks)

  if (length(enhancer_peaks) < 2) {
    return(NULL)
  }

  # Order metacells by cell type so that Y, the stacked design Z and the
  # block-diagonal design X all share the same row order.
  celltypes_order <- unique(cell_types_vector)
  ct_factor <- factor(cell_types_vector, levels = celltypes_order)
  row_order <- order(ct_factor)
  ct_sorted <- ct_factor[row_order]

  Y <- as.numeric(data_rna[gene_name, row_order])
  Z <- t(as.matrix(data_atac[match(enhancer_peaks, potential_peaks),
                             row_order, drop = FALSE]))   # N x P (stacked X)

  C <- length(celltypes_order)
  P <- ncol(Z)
  N <- nrow(Z)

  # Block-diagonal design X (N x CP); block c holds the rows of cell type c
  X_block <- matrix(0, nrow = N, ncol = C * P)
  ct_idx <- as.integer(ct_sorted)
  for (c in seq_len(C)) {
    rows <- which(ct_idx == c)
    X_block[rows, ((c - 1) * P + 1):(c * P)] <- Z[rows, , drop = FALSE]
  }

  # Sigma2^{1/2} (ordered to match celltypes_order)
  if (is.null(Sigma2_sqrt)) {
    Sigma2_sqrt <- symmetric_sqrt(Sigma2_est[celltypes_order, celltypes_order,
                                             drop = FALSE])
  }
  SigIp <- kronecker(Sigma2_sqrt, diag(P))
  tilde_X <- X_block %*% SigIp

  # ---- Sigma1: empirical g-prior, Sigma1 = w (Z'Z + lambda I)^{-1} ----
  ZtZ <- crossprod(Z)
  w_SURE <- estimate_sure_weight(Z, Y)
  Sigma1_inv <- (ZtZ + regularization * diag(P)) / w_SURE

  # ---- Posterior of g (g0 = 0) ----
  # V0^{-1} = I_C (x) Sigma1^{-1};  A = V0^{-1} + tilde_X' tilde_X;  Vn = A^{-1}
  A <- kronecker(diag(C), Sigma1_inv) + crossprod(tilde_X)
  A <- (A + t(A)) / 2
  XtY <- crossprod(tilde_X, Y)
  cholA <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(cholA)) {
    V_n <- chol2inv(cholA)
  } else {
    V_n <- solve(A)
  }
  g_n <- as.numeric(V_n %*% XtY)

  # ---- Posterior of sigma^2: IG(alpha_n/2, b_n/2) ----
  # alpha_n = alpha_0 + N;  b_n = b_0 + Y'Y - g_n' Vn^{-1} g_n  (g0 = 0)
  alpha_n <- alpha_0 + N
  b_n <- b_0 + sum(Y^2) - sum(g_n * XtY)
  b_n <- max(b_n, b_0)  # guard against round-off; b_n >= b_0 analytically
  mean_sigma2 <- b_n / (alpha_n - 2)

  # ---- Back-transform to B = (Sigma2^{1/2} (x) I_P) g ----
  B_posterior_mean <- matrix(as.numeric(SigIp %*% g_n), nrow = P, ncol = C)
  # diag( SigIp (sigma2_n Vn) SigIp' ) without forming the full covariance
  B_posterior_var <- mean_sigma2 * rowSums((SigIp %*% V_n) * SigIp)
  B_posterior_var <- matrix(B_posterior_var, nrow = P, ncol = C)

  # Format results
  results_all <- vector("list", C)
  for (j in seq_len(C)) {
    results_all[[j]] <- data.frame(
      CellType = celltypes_order[j],
      Gene = gene_name,
      Peak1 = promoter_peaks[1],
      Peak2 = enhancer_peaks,
      Pmean = B_posterior_mean[, j],
      Pvar = B_posterior_var[, j],
      # Bayesian importance score (paper): L_c = B_n[, c] / diag(Sigma_c)
      Importance = B_posterior_mean[, j] / B_posterior_var[, j],
      stringsAsFactors = FALSE
    )
  }

  return(do.call(rbind, results_all))
}

#' SURE-type scaling weight for the empirical g-prior
#'
#' Computes \eqn{w = RSS_{OLS} / (P \hat\sigma^2) - 1}, floored at 0.01, as in
#' the published BayesCNet implementation. When the OLS fit interpolates the
#' data (P >= N, so RSS = 0) the ratio is undefined; its analytic value
#' \eqn{(N-1)/P - 1 \le 0} implies the floor, which is returned.
#'
#' @param Z Stacked design matrix (N x P)
#' @param Y Response vector (length N)
#' @param floor Minimum weight (default 0.01)
#'
#' @return Scalar weight
#' @keywords internal
estimate_sure_weight <- function(Z, Y, floor = 0.01) {
  P <- ncol(Z)
  N <- nrow(Z)
  qr_Z <- qr(Z)
  if (qr_Z$rank >= N) {
    return(floor)
  }
  residuals <- qr.resid(qr_Z, Y)
  sigma_hat_sq <- stats::var(residuals)
  w <- sum(residuals^2) / (P * sigma_hat_sq) - 1
  if (!is.finite(w)) {
    return(floor)
  }
  max(w, floor)
}

#' Symmetric square root of a symmetric positive (semi-)definite matrix
#'
#' @param S Symmetric matrix
#'
#' @return Symmetric matrix R with R %*% R = S (dimnames preserved)
#' @keywords internal
symmetric_sqrt <- function(S) {
  S <- as.matrix(S)
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  if (min(e$values) < -1e-8 * max(abs(e$values))) {
    stop("Sigma2 is not positive semi-definite (min eigenvalue = ",
         signif(min(e$values), 3), ").")
  }
  vals <- pmax(e$values, 0)
  R <- e$vectors %*% (sqrt(vals) * t(e$vectors))
  R <- (R + t(R)) / 2
  dimnames(R) <- dimnames(S)
  R
}

#' Aggregate a single cell type
#'
#' @param rna_data RNA count matrix for one cell type
#' @param atac_data ATAC count matrix for one cell type
#' @param cell_coord Cell coordinates for this cell type
#' @param k_neigh Number of neighbors
#' @param max_overlap Maximum overlap allowed
#' @param seed Random seed
#' @param verbose Print messages
#'
#' @return List with aggregated data
#' @keywords internal
aggregate_single_celltype <- function(rna_data, atac_data, cell_coord,
                                      k_neigh = 50, max_overlap = 0.8,
                                      seed = 123, verbose = FALSE) {

  n_cells <- nrow(cell_coord)

  if (n_cells <= k_neigh) {
    # If fewer cells than k, aggregate all cells into one metacell
    if (verbose) message("    Fewer cells than k, creating single metacell")

    rna_agg <- rowSums(rna_data)
    rna_agg <- matrix(rna_agg, ncol = 1)
    rownames(rna_agg) <- rownames(rna_data)

    atac_agg <- rowSums(atac_data > 0)  # Binarize ATAC
    atac_agg <- matrix(atac_agg, ncol = 1)
    rownames(atac_agg) <- gsub("-", "_", rownames(atac_data))

    cell_sample <- matrix(1:n_cells, nrow = 1)

  } else {
    # KNN aggregation
    if (verbose) message("    Running KNN aggregation")

    # Find k nearest neighbors
    nn_map <- as.data.frame(FNN::knn.index(cell_coord, k = (k_neigh - 1)))
    rownames(nn_map) <- rownames(cell_coord)
    nn_map$agg_cell <- 1:nrow(nn_map)
    good_choices <- 1:nrow(nn_map)

    # Sample cells with minimal overlap
    set.seed(seed)
    choice <- sample(good_choices, size = 1)
    chosen <- good_choices[choice]
    good_choices <- good_choices[-choice]

    it <- 0
    max_it <- n_cells / ((1 - max_overlap) * k_neigh)

    while (length(good_choices) > 0 && it < max_it) {
      it <- it + 1
      choice <- sample(seq_along(good_choices), size = 1)
      new_chosen <- c(chosen, good_choices[choice])
      good_choices <- good_choices[-choice]

      # Get current cell samples
      cell_sample_temp <- nn_map[new_chosen, -ncol(nn_map)]

      # Check overlap
      if (nrow(cell_sample_temp) > 1) {
        combs <- expand.grid(1:(length(new_chosen)-1), length(new_chosen))
        shared <- apply(combs, 1, function(x) {
          cells1 <- unlist(cell_sample_temp[x[1], ])
          cells2 <- unlist(cell_sample_temp[x[2], ])
          length(intersect(cells1, cells2))
        })

        if (max(shared) < max_overlap * k_neigh) {
          chosen <- new_chosen
        }
      } else {
        chosen <- new_chosen
      }
    }

    # Aggregate selected cells
    cell_sample <- as.matrix(nn_map[chosen, -ncol(nn_map)])
    n_metacells <- length(chosen)

    # Aggregate RNA
    rna_agg <- matrix(0, nrow = nrow(rna_data), ncol = n_metacells)
    rownames(rna_agg) <- rownames(rna_data)
    for (i in 1:n_metacells) {
      cell_indices <- c(chosen[i], unlist(cell_sample[i, ]))
      rna_agg[, i] <- rowSums(rna_data[, cell_indices, drop = FALSE])
    }

    # Aggregate ATAC (binarized)
    atac_agg <- matrix(0, nrow = nrow(atac_data), ncol = n_metacells)
    rownames(atac_agg) <- gsub("-", "_", rownames(atac_data))
    for (i in 1:n_metacells) {
      cell_indices <- c(chosen[i], unlist(cell_sample[i, ]))
      atac_agg[, i] <- rowSums(atac_data[, cell_indices, drop = FALSE] > 0)
    }

    # Add the chosen cell itself to the sample matrix
    cell_sample <- cbind(chosen, cell_sample)
  }

  return(list(
    rna = rna_agg,
    atac = atac_agg,
    cell_sample = cell_sample
  ))
}
