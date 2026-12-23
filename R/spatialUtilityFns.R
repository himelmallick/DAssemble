#######################################################
## Spatial utilities for DAssemble() (spatial path)  ##
## (spatially variable gene detection ensembles)     ##
#######################################################

## Convert any supported input into a genes x spots count matrix, a numeric
## n x 2 coordinate matrix and a spot-level metadata data.frame.
SVG_prepare_input <- function(features,
                              coords = NULL,
                              metadata = NULL,
                              assay_name = "counts") {
  if (methods::is(features, "SpatialExperiment")) {
    if (!requireNamespace("SpatialExperiment", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("The 'SpatialExperiment' package is required for SpatialExperiment input.")
    }
    if (!is.null(coords) || !is.null(metadata)) {
      stop("Do not provide `coords` or `metadata` when `features` is a ",
           "SpatialExperiment; they are taken from spatialCoords() and colData().")
    }
    if (!assay_name %in% SummarizedExperiment::assayNames(features)) {
      stop("assay_name '", assay_name, "' not found in the SpatialExperiment.")
    }
    counts <- SummarizedExperiment::assay(features, assay_name)
    coords <- as.matrix(SpatialExperiment::spatialCoords(features))
    metadata <- as.data.frame(SummarizedExperiment::colData(features))
    if (is.null(colnames(counts))) {
      colnames(counts) <- paste0("spot", seq_len(ncol(counts)))
    }
    rownames(metadata) <- colnames(counts)
  } else {
    if (is.null(coords)) {
      stop("`coords` is required when `features` is not a SpatialExperiment.")
    }
    if (!(is.data.frame(features) || is.matrix(features) ||
          methods::is(features, "Matrix"))) {
      stop("`features` must be a SpatialExperiment, or a data.frame / matrix ",
           "with spots in rows and features in columns.")
    }
    # DAssemble convention: spots (samples) in rows, features in columns.
    counts <- t(as.matrix(features))
    if (is.null(rownames(counts))) {
      stop("`features` must have column names (feature names).")
    }
    if (is.null(colnames(counts))) {
      colnames(counts) <- paste0("spot", seq_len(ncol(counts)))
    }
    metadata_given <- !is.null(metadata)
    if (!metadata_given) {
      metadata <- data.frame(row.names = colnames(counts))
    }
    if (!is.data.frame(metadata)) {
      stop("`metadata` must be a data.frame.")
    }
    if (nrow(metadata) != ncol(counts)) {
      stop("`metadata` must have one row per spot (row of `features`).")
    }
    if (metadata_given && !is.null(rownames(features)) &&
        !is.null(rownames(metadata)) &&
        !identical(as.character(rownames(features)), rownames(metadata)) &&
        !all(rownames(metadata) == as.character(seq_len(nrow(metadata))))) {
      stop("`features` and `metadata` must have identical rownames.")
    }
    rownames(metadata) <- colnames(counts)
  }

  coords <- as.matrix(coords)
  if (!is.numeric(coords) || ncol(coords) < 2L) {
    stop("`coords` must be a numeric matrix with at least two columns.")
  }
  if (nrow(coords) != ncol(counts)) {
    stop("`coords` must have one row per spot.")
  }
  if (ncol(coords) > 2L) {
    warning("Only the first two coordinate columns are used.")
  }
  coords <- coords[, seq_len(2L), drop = FALSE]
  colnames(coords) <- c("x", "y")
  rownames(coords) <- colnames(counts)
  if (anyNA(coords)) {
    stop("`coords` contains missing values.")
  }

  if (methods::is(counts, "Matrix")) {
    counts <- as.matrix(counts)
  }
  storage.mode(counts) <- "double"
  if (anyNA(counts) || any(counts < 0)) {
    stop("Counts must be non-negative and contain no missing values.")
  }
  if (anyDuplicated(rownames(counts))) {
    stop("Feature names must be unique.")
  }

  list(counts = counts, coords = coords, metadata = metadata)
}

## Shared gene filter, applied once per section before any method runs.
SVG_filter_genes <- function(counts,
                             min_spot_frac = 0.05,
                             min_spots = 10L,
                             drop_mito = TRUE,
                             mito_pattern = "^(MT|mt|Mt)-") {
  n_spots <- ncol(counts)
  detected <- rowSums(counts > 0)
  keep <- detected >= max(min_spots, ceiling(min_spot_frac * n_spots))
  if (isTRUE(drop_mito)) {
    keep <- keep & !grepl(mito_pattern, rownames(counts))
  }
  # genes with no variation carry no spatial signal and break some methods
  row_mean <- rowSums(counts) / n_spots
  row_var <- rowSums(counts^2) / n_spots - row_mean^2
  keep & row_var > 1e-12
}

## Library-size factors scaled to mean one.
SVG_size_factors <- function(counts) {
  ls <- colSums(counts)
  if (any(ls <= 0)) {
    stop("Some spots have zero total counts after gene filtering; ",
         "remove empty spots before calling DAssemble().")
  }
  ls / mean(ls)
}

## Size factors for one section, scaled to mean one and shared by every
## core and enhancer:
## * a numeric vector (one value per spot of this section),
## * NULL: a `sizeFactor` column of the spot metadata when present (for
##   example from scuttle::logNormCounts()), otherwise library size,
## * "libsize": total counts,
## * "scran": pooling-based deconvolution (scran::calculateSumFactors()),
##   which is less affected when a minority of genes dominates the counts.
SVG_resolve_size_factors <- function(counts, metadata, size_factors = NULL) {
  if (is.null(size_factors)) {
    if (!"sizeFactor" %in% colnames(metadata)) {
      return(SVG_size_factors(counts))
    }
    sf <- as.numeric(metadata[["sizeFactor"]])
    what <- "colData sizeFactor"
  } else if (is.numeric(size_factors)) {
    sf <- as.numeric(size_factors)
    what <- "size_factors"
  } else {
    method <- match.arg(size_factors, c("libsize", "scran"))
    if (method == "libsize") {
      return(SVG_size_factors(counts))
    }
    if (!requireNamespace("scran", quietly = TRUE)) {
      stop("The 'scran' package is required for size_factors = 'scran'.")
    }
    sf <- scran::calculateSumFactors(counts)
    what <- "scran size factors"
  }
  if (length(sf) != ncol(counts)) {
    stop(what, " must have one value per spot.")
  }
  if (anyNA(sf) || any(!is.finite(sf)) || any(sf <= 0)) {
    stop(what, " must be finite and positive for every spot.")
  }
  sf / mean(sf)
}

## log2 normalized counts (as scuttle::logNormCounts with size factors).
SVG_logcounts <- function(counts, size_factors) {
  log2(sweep(counts, 2L, size_factors, "/") + 1)
}

## Analytic Pearson residuals that remove sequencing depth
## (negative binomial with theta = 100, clipped at +/- sqrt(n)).
SVG_pearson_residuals <- function(counts, theta = 100) {
  ls <- colSums(counts)
  mu <- outer(rowSums(counts) / sum(counts), ls)
  r <- (counts - mu) / sqrt(mu + mu^2 / theta)
  clip <- sqrt(ncol(counts))
  r[r > clip] <- clip
  r[r < -clip] <- -clip
  r
}

## Randomized quantile residuals (Dunn and Smyth, 1996) from a per-gene
## negative binomial null model with no spatial term:
##   y_gi ~ NB(mu = rate_g * s_i, overdispersion phi_g),
## with rate_g estimated from the gene total and phi_g by the method of
## moments. Under the null these values are independent standard normal
## whatever the sequencing depth of each spot, so tests on them are not
## misled by spatially structured depth. The randomization over tied counts
## uses a fixed seed and leaves the caller's random-number stream unchanged.
SVG_quantile_residuals <- function(counts, size_factors, seed = 1L) {
  rate <- rowSums(counts) / sum(size_factors)
  mu <- outer(rate, size_factors)
  phi <- pmax(rowMeans(((counts - mu)^2 - mu) / mu^2), 1e-8)
  size <- matrix(1 / phi, nrow(counts), ncol(counts))
  lo <- stats::pnbinom(counts - 1, size = size, mu = mu)
  hi <- stats::pnbinom(counts, size = size, mu = mu)
  u <- SVG_with_seed(seed, matrix(stats::runif(length(counts)), nrow(counts)))
  p <- lo + u * (hi - lo)
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  r <- stats::qnorm(p)
  dimnames(r) <- dimnames(counts)
  r
}

## Values used by the KS and WLX enhancers. The default, randomized
## quantile residuals, kept both tests at their nominal false-positive rate
## in null simulations with spatially structured depth, where logcounts
## (KS up to 75% at alpha = 0.05) and Pearson residuals (about 12%) did not.
SVG_enhancer_values <- function(counts, size_factors, enhancer_norm = "quantile") {
  switch(enhancer_norm,
    quantile = SVG_quantile_residuals(counts, size_factors),
    logcounts = SVG_logcounts(counts, size_factors),
    pearson = SVG_pearson_residuals(counts),
    stop("enhancer_norm must be 'quantile', 'logcounts' or 'pearson'.")
  )
}

## Residualize each gene (rows of y) on a covariate design matrix.
SVG_residualize <- function(y, Z) {
  if (is.null(Z)) return(y)
  X <- cbind(1, Z)
  qx <- qr(X)
  t(qr.resid(qx, t(y)))
}

## Covariate design matrix (no intercept) from spot metadata.
SVG_covariate_matrix <- function(metadata, coVars = NULL) {
  build_covariate_matrix(metadata, coVars)
}

## k nearest neighbours (excluding self) as an n x k index matrix.
SVG_knn <- function(coords, k = 6L) {
  n <- nrow(coords)
  k <- min(as.integer(k), n - 1L)
  if (k < 1L) stop("At least two spots are required.")
  if (requireNamespace("BiocNeighbors", quietly = TRUE)) {
    return(BiocNeighbors::findKNN(coords, k = k)$index)
  }
  if (requireNamespace("RANN", quietly = TRUE)) {
    return(RANN::nn2(coords, k = k + 1L)$nn.idx[, -1L, drop = FALSE])
  }
  # Brute force in chunks, to bound memory.
  idx <- matrix(NA_integer_, n, k)
  chunk <- max(1L, floor(2e6 / n))
  for (start in seq(1L, n, by = chunk)) {
    rows <- start:min(n, start + chunk - 1L)
    d <- outer(coords[rows, 1L], coords[, 1L], "-")^2 +
      outer(coords[rows, 2L], coords[, 2L], "-")^2
    d[cbind(seq_along(rows), rows)] <- Inf
    idx[rows, ] <- t(apply(d, 1L, function(v) order(v)[seq_len(k)]))
  }
  idx
}

## Row-standardized sparse k-NN weight matrix.
SVG_knn_weights <- function(coords, k = 6L) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The 'Matrix' package is required for neighbour weights.")
  }
  nn <- SVG_knn(coords, k)
  n <- nrow(coords)
  Matrix::sparseMatrix(
    i = rep(seq_len(n), ncol(nn)),
    j = as.vector(nn),
    x = 1 / ncol(nn),
    dims = c(n, n)
  )
}

## Cap p-values at 0.999. A p of exactly 1 makes DAssemble's CCT() return 1
## for the whole row, and a p within ~1e-12 of 1 has a Cauchy transform so
## large and negative that it still erases strong evidence from the other
## components. In null simulations (2-3 components, correlation 0 or 0.5,
## 2e5 draws) a cap anywhere from 0.95 to 0.999 left the type I error at
## alpha = 0.05, 0.01 and 0.001 unchanged relative to no cap.
SVG_clamp_p <- function(p, cap = 0.999) {
  p <- as.numeric(p)
  p[!is.na(p) & p > cap] <- cap
  p[!is.na(p) & p < 0] <- 0
  p
}

## Row-wise CCT that drops missing values instead of treating them as 1.
SVG_CCT_rows <- function(mat) {
  mat <- as.matrix(mat)
  if (ncol(mat) == 0L) stop("No p-value columns to combine.")
  apply(mat, 1L, function(pv) {
    pv <- SVG_clamp_p(pv)
    pv <- pv[!is.na(pv)]
    if (length(pv) == 0L) return(NA_real_)
    if (length(pv) == 1L) return(pv)
    CCT(pv)
  })
}

## Sub-ensembles over every non-empty subset of the components.
SVG_build_subensembles <- function(res, labels, p_adj = "BY") {
  pcols <- stats::setNames(paste0("pval_", labels), labels)
  pcols <- pcols[pcols %in% names(res)]
  if (length(pcols) == 0L) return(list())
  tags <- names(pcols)
  subsets <- unlist(
    lapply(seq_along(tags), function(k) utils::combn(tags, k, simplify = FALSE)),
    recursive = FALSE
  )
  out <- lapply(subsets, function(s) {
    p <- SVG_CCT_rows(res[, unname(pcols[s]), drop = FALSE])
    data.frame(
      feature = res$feature,
      Pval = p,
      adjPval = stats::p.adjust(p, method = p_adj),
      stringsAsFactors = FALSE
    )
  })
  names(out) <- vapply(subsets, paste, character(1), collapse = "+")
  out
}

## Standardized one-row-per-feature result table.
SVG_format_result <- function(feature, ...) {
  data.frame(
    feature = feature,
    ...,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}
