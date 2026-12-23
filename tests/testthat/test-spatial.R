## Tests for the spatial path of DAssemble() and its cores and enhancers.

make_spatial_data <- function(seed = 1, side = 18, n_null = 40) {
  set.seed(seed)
  grid <- expand.grid(x = seq_len(side), y = seq_len(side))
  n <- nrow(grid)
  lib <- stats::rgamma(n, 20, 20)
  base <- stats::rgamma(n_null, 2, 1)
  null_counts <- vapply(base, function(b) stats::rpois(n, b * lib), numeric(n))
  gradient <- vapply(1:3, function(j) {
    stats::rpois(n, lib * exp(1 + 0.12 * grid$x))
  }, numeric(n))
  hotspot <- vapply(1:3, function(j) {
    stats::rpois(n, lib * ifelse((grid$x - 5)^2 + (grid$y - 12)^2 < 20, 2, 0.05))
  }, numeric(n))
  counts <- cbind(gradient, hotspot, null_counts)
  colnames(counts) <- c(paste0("grad", 1:3), paste0("hot", 1:3),
                        paste0("null", seq_len(n_null)))
  rownames(counts) <- paste0("spot", seq_len(n))
  list(
    counts = counts,
    coords = as.matrix(grid),
    metadata = data.frame(
      batch = rep(c("a", "b"), length.out = n),
      section = ifelse(grid$x <= side / 2, "A", "B"),
      row.names = rownames(counts)
    )
  )
}

spatial_values <- function(d) {
  counts <- t(d$counts)
  SVG_quantile_residuals(counts, SVG_size_factors(counts))
}

test_that("SVG_CCT_rows drops NA and does not let p = 1 dominate", {
  m <- rbind(c(1e-8, NA), c(1e-8, 1), c(NA, NA), c(0.2, 0.4))
  p <- SVG_CCT_rows(m)
  expect_equal(p[1], 1e-8)
  expect_lt(p[2], 1e-6)
  expect_true(is.na(p[3]))
  expect_true(p[4] > 0.2 && p[4] < 0.4)
})

test_that("rank Moran's I (WLX) detects structure and is one-sided", {
  d <- make_spatial_data()
  vals <- spatial_values(d)
  res <- SVG_fit_enhancer_WLX(vals, d$coords, d$metadata)
  expect_named(res, c("feature", "pval_WLX", "stat_WLX"))
  expect_true(all(res$pval_WLX[1:6] < 1e-6))
  expect_true(all(res$pval_WLX >= 0 & res$pval_WLX < 1, na.rm = TRUE))

  # checkerboard (negative autocorrelation) must not be significant
  y <- matrix(rep(ifelse((d$coords[, 1] + d$coords[, 2]) %% 2 == 0, 5, 0), 2),
              nrow = 2, byrow = TRUE)
  mt <- SVG_moran_test(y, SVG_knn_weights(d$coords, k = 4))
  expect_true(all(mt$I < 0))
  expect_true(all(mt$pval > 0.99))
})

test_that("rank Moran's I matches spdep::moran.test on ranks", {
  skip_if_not_installed("spdep")
  d <- make_spatial_data(n_null = 2)
  counts <- t(d$counts)
  vals <- SVG_logcounts(counts, SVG_size_factors(counts))
  # jitter breaks exact distance ties so both k-NN graphs are identical
  set.seed(3)
  xy <- d$coords + matrix(stats::runif(length(d$coords), -0.01, 0.01),
                          ncol = 2)
  ours <- SVG_fit_enhancer_WLX(vals, xy, d$metadata, k = 6)
  lw <- spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(xy, k = 6)), style = "W")
  for (g in c("grad1", "hot1", "null1")) {
    ref <- spdep::moran.test(rank(vals[g, ]), lw, randomisation = TRUE,
                             alternative = "greater")
    expect_equal(ours$stat_WLX[ours$feature == g],
                 unname(ref$estimate["Moran I statistic"]), tolerance = 1e-8)
    expect_equal(ours$pval_WLX[ours$feature == g],
                 min(ref$p.value, 0.999), tolerance = 1e-6)
  }
})

test_that("kernel test (KS) detects structure and stays calibrated", {
  d <- make_spatial_data()
  vals <- spatial_values(d)
  res <- SVG_fit_enhancer_KS(vals, d$coords, d$metadata)
  expect_named(res, c("feature", "pval_KS", "stat_KS"))
  expect_true(all(res$pval_KS[1:6] < 1e-6))

  # with a realistic share of spatial genes, null genes stay near alpha
  # (when a few strong spatial genes dominate the counts, total-count size
  # factors become spatial and every depth-adjusted test inherits that)
  d_big <- make_spatial_data(n_null = 300)
  res_big <- SVG_fit_enhancer_KS(spatial_values(d_big), d_big$coords, d_big$metadata)
  null_p <- res_big$pval_KS[grepl("^null", res_big$feature)]
  expect_lt(mean(null_p < 0.05, na.rm = TRUE), 0.15)

  # subsampling above max_spots
  sub <- SVG_fit_enhancer_KS(vals, d$coords, d$metadata, max_spots = 150)
  expect_true(all(sub$pval_KS[1:3] < 1e-3))
})

test_that("kernel test (KS) matches dHSIC::dhsic.test with the gamma method", {
  skip_if_not_installed("dHSIC")
  d <- make_spatial_data(n_null = 2)
  vals <- spatial_values(d)
  prep <- SVG_hsic_prepare(d$coords)
  for (g in c("grad1", "null1")) {
    y <- vals[g, ]
    ours <- SVG_hsic_gamma(y, prep)
    Kx <- SVG_gaussian_gram(d$coords, SVG_median_bandwidth(d$coords))
    Ky <- SVG_gaussian_gram(y, SVG_median_bandwidth(y))
    ref <- dHSIC::dhsic.test(K = list(Ky, Kx), method = "gamma")
    expect_equal(unname(ours["stat"]), ref$statistic, tolerance = 1e-8)
    expect_equal(unname(ours["pval"]), ref$p.value, tolerance = 1e-8)
  }
})

test_that("spatial LR enhancer returns valid output and skips uninformative genes", {
  skip_if_not_installed("mgcv")
  d <- make_spatial_data()
  counts <- t(d$counts)
  sf <- SVG_size_factors(counts)
  res <- SVG_fit_enhancer_LR(counts, d$coords, d$metadata, size_factors = sf)
  expect_true(all(c("feature", "pval_LR", "stat_LR") %in% names(res)))
  expect_true(all(res$pval_LR[4:6] < 1e-4))
  ok <- !is.na(res$pval_LR)
  expect_true(all(res$pval_LR[ok] >= 0 & res$pval_LR[ok] < 1))

  res_cov <- SVG_fit_enhancer_LR(counts, d$coords, d$metadata, size_factors = sf,
                                 depth = "covariate", link = "logit")
  expect_true(all(res_cov$pval_LR[4:6] < 1e-4))

  # a gene detected in every spot cannot be tested
  counts["grad1", ] <- counts["grad1", ] + 1
  res2 <- SVG_fit_enhancer_LR(counts, d$coords, d$metadata, size_factors = sf)
  expect_true(is.na(res2$pval_LR[res2$feature == "grad1"]))
})

test_that("spatial DAssemble runs all three enhancers and builds sub-ensembles", {
  skip_if_not_installed("mgcv")
  d <- make_spatial_data()
  out <- DAssemble(
    as.data.frame(d$counts),
    coords = d$coords,
    metadata = d$metadata,
    enhancers = c("LR", "KS", "WLX"),
    return_subensembles = TRUE
  )
  expect_identical(out$Method, "CCT(LR+KS+WLX)")
  expect_true(all(c("feature", "pval_LR", "pval_KS", "pval_WLX",
                    "pval_joint", "qval") %in% names(out$res)))
  expect_identical(names(out$components), c("LR", "KS", "WLX"))
  expect_length(out$ensembles, 7L)
  expect_false(is.unsorted(out$res$qval, na.rm = TRUE))
  top <- head(out$res$feature, 6)
  expect_true(all(grepl("^(grad|hot)", top)))
})

test_that("spatial DAssemble supports multiple sections", {
  d <- make_spatial_data()
  out <- DAssemble(
    as.data.frame(d$counts),
    coords = d$coords,
    metadata = d$metadata,
    enhancers = "WLX",
    spatial_args = list(sample_id = "section")
  )
  expect_identical(out$Method, "CCT(WLX)")
  expect_named(out$by_sample, c("A", "B"))
  expect_true("n_sections" %in% names(out$res))

  stacked <- DAssemble(
    as.data.frame(d$counts),
    coords = d$coords,
    metadata = d$metadata,
    enhancers = "WLX",
    spatial_args = list(sample_id = "section", sample_combine = "none")
  )
  expect_setequal(unique(stacked$res$sample_id), c("A", "B"))
})

test_that("spatial DAssemble validates its arguments", {
  d <- make_spatial_data()
  df <- as.data.frame(d$counts)
  expect_error(DAssemble(df, coords = d$coords), "Specify core_method")
  expect_error(DAssemble(df, coords = d$coords, core_method = "MoranI"),
               "Unknown core_method")
  expect_error(DAssemble(df, coords = d$coords, enhancers = "GRY"),
               "Unknown enhancers")
  expect_error(
    DAssemble(df, coords = d$coords, metadata = d$metadata,
              enhancers = "WLX", coVars = "age"),
    "coVars not found"
  )
  expect_warning(
    DAssemble(df, coords = d$coords, metadata = d$metadata,
              enhancers = c("KS", "WLX"), coVars = "batch"),
    "ignore coVars"
  )
})

test_that("DAssemble routes spatial input and rejects misuse", {
  d <- make_spatial_data(n_null = 6)
  df <- as.data.frame(d$counts)
  expect_error(DAssemble(df, metadata = d$metadata, core_method = "nnSVG"),
               "spatial method")
  expect_error(DAssemble(df, coords = d$coords, enhancers = "WLX",
                         spatial_args = list(regions = "section")),
               "Unknown spatial_args")
  expect_error(DAssemble(df, coords = d$coords, enhancers = "WLX",
                         enhancer_norm = "CLR"),
               "quantile")
  expect_error(DAssemble(df, coords = d$coords, metadata = d$metadata,
                         enhancers = "WLX", random_effects = "batch"),
               "random_effects")
  expect_warning(
    DAssemble(df, coords = d$coords, enhancers = "WLX", expVar = "group"),
    "expVar is not used"
  )

  skip_if_not_installed("SpatialExperiment")
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = t(d$counts)),
    colData = S4Vectors::DataFrame(d$metadata),
    spatialCoords = d$coords
  )
  out <- DAssemble(spe, enhancers = c("KS", "WLX"))
  expect_identical(out$Method, "CCT(KS+WLX)")
  expect_true(all(c("pval_KS", "pval_WLX", "qval") %in% names(out$res)))
})

test_that("spatial DAssemble does not change the caller's random-number stream", {
  d <- make_spatial_data()
  set.seed(7)
  a <- stats::runif(1)
  set.seed(7)
  invisible(DAssemble(as.data.frame(d$counts), coords = d$coords,
                      enhancers = c("KS", "WLX"),
                      method_args = list(KS = list(max_spots = 100))))
  b <- stats::runif(1)
  expect_identical(a, b)
})

test_that("nnSVG and tpSVG cores return standardized results", {
  d <- make_spatial_data(n_null = 6)
  for (core in c("nnSVG", "tpSVG")) {
    skip_if_not_installed(core)
    skip_if_not_installed("BiocParallel")
    out <- DAssemble(as.data.frame(d$counts), coords = d$coords,
                     metadata = d$metadata, core_method = core,
                     enhancers = "WLX")
    expect_true(all(c("pval_core", "stat_core", "pval_WLX") %in% names(out$res)))
    ok <- !is.na(out$res$pval_core)
    expect_true(all(out$res$pval_core[ok] >= 0 & out$res$pval_core[ok] < 1))
  }
})

test_that("TweedSpot two-part model with LR triggers a warning", {
  d <- make_spatial_data(n_null = 4)
  expect_warning(
    tryCatch(
      DAssemble(as.data.frame(d$counts), coords = d$coords,
                core_method = "TweedSpot", enhancers = "LR",
                method_args = list(TweedSpot = list(two_part = TRUE))),
      error = function(e) NULL
    ),
    "two_part"
  )
})

test_that("quantile residuals keep KS and WLX calibrated when depth is spatial", {
  set.seed(11)
  grid <- expand.grid(x = seq_len(20), y = seq_len(20))
  n <- nrow(grid)
  lib <- stats::rgamma(n, 20, 20) * exp(0.8 * grid$x / 20)
  counts <- t(vapply(stats::rgamma(150, 2, 1),
                     function(b) stats::rpois(n, b * lib), numeric(n)))
  counts <- counts[rowSums(counts > 0) >= 10, ]
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  sf <- SVG_size_factors(counts)
  v <- SVG_quantile_residuals(counts, sf)
  md <- data.frame(row.names = seq_len(n))
  ks <- SVG_fit_enhancer_KS(v, as.matrix(grid), md)$pval_KS
  wlx <- SVG_fit_enhancer_WLX(v, as.matrix(grid), md)$pval_WLX
  expect_lt(mean(ks < 0.05, na.rm = TRUE), 0.12)
  expect_lt(mean(wlx < 0.05, na.rm = TRUE), 0.12)

  # the random-number stream is left alone
  set.seed(2); a <- stats::runif(1)
  set.seed(2); invisible(SVG_quantile_residuals(counts, sf)); b <- stats::runif(1)
  expect_identical(a, b)
})

test_that("size factors can come from colData, a vector, libsize or scran", {
  d <- make_spatial_data(n_null = 60)
  counts <- t(d$counts)
  md <- d$metadata

  ls_sf <- SVG_resolve_size_factors(counts, md, NULL)
  expect_equal(mean(ls_sf), 1)
  expect_equal(ls_sf, SVG_size_factors(counts))

  md$sizeFactor <- seq(0.5, 1.5, length.out = ncol(counts))
  from_coldata <- SVG_resolve_size_factors(counts, md, NULL)
  expect_equal(from_coldata, md$sizeFactor / mean(md$sizeFactor))
  expect_equal(SVG_resolve_size_factors(counts, md, "libsize"), ls_sf)

  own <- stats::runif(ncol(counts), 0.5, 2)
  expect_equal(SVG_resolve_size_factors(counts, md, own), own / mean(own))
  expect_error(SVG_resolve_size_factors(counts, md, own[-1]), "one value per spot")
  expect_error(SVG_resolve_size_factors(counts, md, replace(own, 1, 0)), "positive")

  # the same vector reaches DAssemble(), split correctly across sections
  out <- DAssemble(as.data.frame(d$counts), coords = d$coords, metadata = d$metadata,
                   enhancers = c("LR", "WLX"),
                   spatial_args = list(size_factors = own, sample_id = "section"))
  expect_named(out$by_sample, c("A", "B"))
  expect_error(DAssemble(as.data.frame(d$counts), coords = d$coords,
                         enhancers = "WLX",
                         spatial_args = list(size_factors = "TMM")),
               "size_factors must be")

  skip_if_not_installed("scran")
  sc <- SVG_resolve_size_factors(counts, md, "scran")
  expect_length(sc, ncol(counts))
  expect_true(all(sc > 0))
  expect_equal(mean(sc), 1)
})

test_that("KS uses every spot by default and refuses very large inputs", {
  d <- make_spatial_data(n_null = 2)
  vals <- spatial_values(d)
  full <- SVG_fit_enhancer_KS(vals, d$coords, d$metadata)
  prep <- SVG_hsic_prepare(d$coords)
  expect_equal(full$pval_KS[1], SVG_clamp_p(SVG_hsic_gamma(vals[1, ], prep)["pval"]),
               ignore_attr = TRUE)

  big <- matrix(0, nrow = 1, ncol = 20001, dimnames = list("g", NULL))
  expect_error(SVG_fit_enhancer_KS(big, cbind(seq_len(20001), 1), NULL),
               "max_spots")
})

test_that("spatial DAssemble accepts a table without spot names or metadata", {
  set.seed(11)
  n <- 120
  xy <- cbind(runif(n), runif(n))
  m <- matrix(rpois(10 * n, 5), n, dimnames = list(NULL, paste0("g", 1:10)))
  features <- as.data.frame(m)                 # automatic row names "1".."n"
  fit <- DAssemble(features, coords = xy, enhancers = "WLX")
  expect_equal(nrow(fit$res), 10L)
  # metadata given with mismatched spot names is still rejected
  md <- data.frame(row.names = paste0("cell", seq_len(n)), z = rnorm(n))
  rownames(features) <- paste0("spot", seq_len(n))
  expect_error(DAssemble(features, coords = xy, metadata = md, enhancers = "WLX"),
               "identical rownames")
})
