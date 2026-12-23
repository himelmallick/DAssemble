#######################################################
## Spatial enhancers for DAssemble() (spatial path)  ##
##                                                   ##
## Spatial counterparts of the DAssemble enhancers:  ##
## LR  : spatial logistic regression on detection    ##
## KS  : kernel (HSIC) independence test between     ##
##       expression and location                     ##
## WLX : Moran's I on ranks (rank Moran's I)         ##
#######################################################

## Run `expr` with a fixed seed and restore the caller's RNG state afterwards.
SVG_with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

## Thin-plate regression spline basis of the coordinates with the constant
## absorbed (n x (k - 1)). Built once and shared by every gene.
SVG_spatial_basis <- function(coords, k = 10L, seed = 1L) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("The 'mgcv' package is required for the spatial LR enhancer.")
  }
  rng <- max(apply(coords, 2L, function(v) diff(range(v))))
  if (!is.finite(rng) || rng <= 0) stop("Spot coordinates have no spread.")
  df <- data.frame(
    x = (coords[, 1L] - min(coords[, 1L])) / rng,
    y = (coords[, 2L] - min(coords[, 2L])) / rng
  )
  k <- min(as.integer(k), nrow(unique(df)) - 1L)
  # For large data, mgcv subsamples knots at random; keep that reproducible.
  sm <- SVG_with_seed(seed, mgcv::smoothCon(
    mgcv::s(x, y, bs = "tp", k = k, fx = TRUE),
    data = df,
    absorb.cons = TRUE
  )[[1L]])
  sm$X
}

## One GLM fit; retries with explicit starting values when the link
## cannot find a valid start on its own.
SVG_glm_fit <- function(X, y, family, offset) {
  fit <- tryCatch(
    suppressWarnings(stats::glm.fit(X, y, family = family, offset = offset)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    p0 <- min(max(mean(y), 1e-4), 1 - 1e-4)
    start <- c(family$linkfun(p0) - mean(offset), rep(0, ncol(X) - 1L))
    fit <- tryCatch(
      suppressWarnings(stats::glm.fit(X, y, family = family, offset = offset,
                                      start = start)),
      error = function(e) NULL
    )
  }
  fit
}

#################################################
## LR: spatial logistic regression on detection #
#################################################

## For each gene, detection (count > 0) is modelled as
##   link P(detected) = b0 + f(x, y) + covariates + depth term,
## with f a thin-plate regression spline of fixed basis size k (the same
## basis as mgcv::s(x, y, bs = "tp", k = k, fx = TRUE)). The spatial term is
## tested by a likelihood-ratio test against the model without it, on
## k - 1 degrees of freedom.
##
## depth = "offset" (default) enters log size factors as an offset with a
## complementary log-log link, which is exact under a Poisson count model;
## depth = "covariate" estimates a coefficient for log size factors instead,
## as in mgcv::gam(y > 0 ~ log(depth) + s(x, y), family = binomial).
##
## The chi-square approximation needs enough spots in the rarer outcome:
## a gene is tested only when both its detected and its undetected spots
## number at least `min_events_per_df` per spatial degree of freedom.
## Genes detected almost everywhere (or almost nowhere) return NA. In null
## simulations (25 x 25 grid, spatially structured depth) k = 10 with 5
## events per degree of freedom held the type I error at 0.05; larger k or
## no events rule was anti-conservative.
SVG_fit_enhancer_LR <- function(counts,
                                coords,
                                metadata,
                                coVars = NULL,
                                size_factors,
                                k = 10L,
                                link = "cloglog",
                                depth = c("offset", "covariate"),
                                min_events_per_df = 5,
                                seed = 1L,
                                ...) {
  link <- match.arg(link, c("cloglog", "logit"))
  depth <- match.arg(depth)
  family <- stats::binomial(link = link)

  B <- SVG_spatial_basis(coords, k = k, seed = seed)
  Z <- SVG_covariate_matrix(metadata, coVars)
  X0 <- matrix(1, nrow = ncol(counts), ncol = 1L,
               dimnames = list(NULL, "(Intercept)"))
  if (!is.null(Z)) X0 <- cbind(X0, Z)
  if (depth == "offset") {
    offset <- log(size_factors)
  } else {
    X0 <- cbind(X0, log_depth = log(size_factors))
    offset <- rep(0, ncol(counts))
  }
  X1 <- cbind(X0, B)

  detected <- counts > 0
  n_detected <- rowSums(detected)
  minority <- pmin(n_detected, ncol(counts) - n_detected)
  testable <- minority >= min_events_per_df * ncol(B)

  stats_mat <- vapply(seq_len(nrow(counts)), function(i) {
    if (!testable[i]) {
      return(c(stat = NA_real_, pval = NA_real_))
    }
    d <- as.numeric(detected[i, ])
    f0 <- SVG_glm_fit(X0, d, family, offset)
    f1 <- SVG_glm_fit(X1, d, family, offset)
    if (is.null(f0) || is.null(f1)) {
      return(c(stat = NA_real_, pval = NA_real_))
    }
    lrt <- max(f0$deviance - f1$deviance, 0)
    df <- f1$rank - f0$rank
    if (df < 1L) {
      return(c(stat = NA_real_, pval = NA_real_))
    }
    c(stat = lrt, pval = stats::pchisq(lrt, df = df, lower.tail = FALSE))
  }, numeric(2))

  SVG_format_result(
    rownames(counts),
    pval_LR = SVG_clamp_p(stats_mat["pval", ]),
    stat_LR = stats_mat["stat", ]
  )
}

###############################################
## KS: kernel independence test (HSIC, gamma) #
###############################################

## Median-heuristic bandwidth as in dHSIC: sqrt(0.5 * median squared
## distance) over at most 1,000 evenly spaced points. When more than half of
## the pairwise distances are zero (sparse genes), the median of the
## non-zero distances is used instead of dHSIC's fallback of 0.001.
SVG_median_bandwidth <- function(x, max_points = 1000L) {
  x <- as.matrix(x)
  if (nrow(x) > max_points) {
    x <- x[round(seq(1, nrow(x), length.out = max_points)), , drop = FALSE]
  }
  d2 <- as.vector(stats::dist(x))^2
  med <- stats::median(d2)
  if (med <= 0) {
    nz <- d2[d2 > 0]
    if (length(nz) == 0L) return(NA_real_)
    med <- stats::median(nz)
  }
  sqrt(0.5 * med)
}

## Gaussian Gram matrix exp(-||xi - xj||^2 / (2 h^2)).
SVG_gaussian_gram <- function(x, h) {
  d2 <- as.matrix(stats::dist(as.matrix(x)))^2
  exp(-d2 / (2 * h^2))
}

## Coordinate-kernel summaries, computed once and reused for every gene.
SVG_hsic_prepare <- function(coords) {
  K <- SVG_gaussian_gram(coords, SVG_median_bandwidth(coords))
  n <- nrow(K)
  cs <- colSums(K)
  list(K = K, n = n, colsum = cs,
       a = sum(K) / n^2, b = sum(K^2) / n^2, c = sum(cs^2) / n^3)
}

## Two-variable HSIC test with the gamma approximation, following
## dHSIC::dhsic.test(method = "gamma") with d = 2.
SVG_hsic_gamma <- function(y, prep) {
  n <- prep$n
  h <- SVG_median_bandwidth(y)
  if (!is.finite(h) || h <= 0) {
    return(c(stat = NA_real_, pval = NA_real_))
  }
  # one value per spot: build the Gram matrix directly (faster than dist())
  L <- exp(outer(y, y, "-")^2 * (-1 / (2 * h^2)))
  csL <- colSums(L)
  a1 <- prep$a; b1 <- prep$b; c1 <- prep$c
  a2 <- sum(csL) / n^2
  b2 <- sum(L * L) / n^2
  c2 <- sum(csL^2) / n^3

  hsic <- sum(prep$K * L) / n^2 + a1 * a2 - 2 / n^3 * sum(prep$colsum * csL)

  exp_est <- (1 - a1 - a2 + a1 * a2) / n
  terms <- b1 * b2 +                       # term1
    (a1 * a2)^2 +                          # term2
    2 * c1 * c2 +                          # term3
    (b1 * a2^2 + b2 * a1^2) +              # term4
    (-2 * (b1 * c2 + b2 * c1)) +           # term5
    (-2 * (c1 * a2^2 + c2 * a1^2)) +       # term6
    2 * c1 * c2                            # term7
  var_est <- 2 * (n - 4) * (n - 5) / (n * (n - 1) * (n - 2) * (n - 3)) * terms
  if (!is.finite(var_est) || var_est <= 0 || exp_est <= 0) {
    return(c(stat = NA_real_, pval = NA_real_))
  }
  shape <- exp_est^2 / var_est
  scale <- n * var_est / exp_est
  c(stat = n * hsic,
    pval = stats::pgamma(n * hsic, shape = shape, scale = scale, lower.tail = FALSE))
}

## Tests each gene's normalized expression for dependence on location with
## a Gaussian-kernel HSIC test (any form of dependence: the spatial
## counterpart of the distributional KS enhancer). All spots are used by
## default. Memory and time grow with the square of the number of spots
## (about 0.3 s per gene at 3,000 spots and 0.05 s at 1,000; one n x n
## matrix takes 8 n^2 bytes), so `max_spots` can be set to use a fixed,
## seeded subsample of spots for every gene. Above 20,000 spots without
## `max_spots` the function stops instead of exhausting memory.
SVG_fit_enhancer_KS <- function(values,
                                coords,
                                metadata,
                                coVars = NULL,
                                max_spots = NULL,
                                seed = 1L,
                                ...) {
  n <- ncol(values)
  if (is.null(max_spots) && n > 20000L) {
    stop("The KS enhancer builds ", n, " x ", n, " kernel matrices (about ",
         round(8 * n^2 / 1024^3, 1), " GB each). Set ",
         "method_args = list(KS = list(max_spots = ...)) to test a seeded ",
         "subsample of spots, or leave KS out for this dataset.")
  }
  if (!is.null(max_spots) && n > max_spots) {
    keep <- sort(SVG_with_seed(seed, sample.int(n, max_spots)))
    values <- values[, keep, drop = FALSE]
    coords <- coords[keep, , drop = FALSE]
  }
  if (ncol(values) < 6L) stop("The KS enhancer needs at least 6 spots.")
  prep <- SVG_hsic_prepare(coords)

  stats_mat <- vapply(seq_len(nrow(values)), function(i) {
    v <- values[i, ]
    if (stats::var(v) <= 0) return(c(stat = NA_real_, pval = NA_real_))
    SVG_hsic_gamma(v, prep)
  }, numeric(2))

  SVG_format_result(
    rownames(values),
    pval_KS = SVG_clamp_p(stats_mat["pval", ]),
    stat_KS = stats_mat["stat", ]
  )
}

###############################
## WLX: Moran's I on ranks    #
###############################

## Moran's I of each gene's ranked expression on a row-standardized k-NN
## graph, with the analytic normal approximation under randomization and a
## one-sided test for positive autocorrelation: the statistic of
## spdep::moran.test(rank(y), nb2listw(knn2nb(knearneigh(coords, k)))).
SVG_fit_enhancer_WLX <- function(values,
                                 coords,
                                 metadata,
                                 coVars = NULL,
                                 k = 6L,
                                 W = NULL,
                                 ...) {
  if (is.null(W)) {
    W <- SVG_knn_weights(coords, k = k)
  }
  ranks <- t(apply(values, 1L, rank, ties.method = "average"))
  dimnames(ranks) <- dimnames(values)
  res <- SVG_moran_test(ranks, W)
  SVG_format_result(
    rownames(values),
    pval_WLX = SVG_clamp_p(res$pval),
    stat_WLX = res$I
  )
}

## Vectorized Moran's I test for every row of y (genes x spots), under the
## randomization assumption (Cliff and Ord, 1981), one-sided (greater).
SVG_moran_test <- function(y, W) {
  n <- ncol(y)
  zc <- y - rowMeans(y)
  m2 <- rowSums(zc^2)
  m4 <- rowSums(zc^4)

  S0 <- sum(W)
  Wt <- Matrix::t(W)
  S1 <- 0.5 * sum((W + Wt)^2)
  S2 <- sum((Matrix::rowSums(W) + Matrix::colSums(W))^2)

  # z' W z for every gene: rows of zc are genes
  lag <- as.matrix(zc %*% Wt)
  num <- rowSums(zc * lag)
  I <- (n / S0) * num / m2

  EI <- -1 / (n - 1)
  b2 <- n * m4 / m2^2
  varI <- (n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2) -
             b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)) /
    ((n - 1) * (n - 2) * (n - 3) * S0^2) - EI^2

  z <- (I - EI) / sqrt(varI)
  pval <- stats::pnorm(z, lower.tail = FALSE)
  bad <- !is.finite(z) | m2 <= 0
  I[bad] <- NA_real_
  pval[bad] <- NA_real_
  list(I = I, z = z, pval = pval)
}
