#######################################################
## Spatial core methods for DAssemble() (spatial)    ##
##                                                   ##
## Every wrapper takes a genes x spots count matrix  ##
## and returns one row per gene with `feature`,      ##
## `pval_core` (raw, one-sided) and `stat_core`.     ##
#######################################################

########################
## nnSVG (Bioconductor) #
########################

SVG_fit_core_nnSVG <- function(counts,
                               coords,
                               metadata,
                               coVars = NULL,
                               size_factors,
                               ...) {
  if (!requireNamespace("nnSVG", quietly = TRUE)) {
    stop("The 'nnSVG' package is required for core_method = 'nnSVG'.")
  }

  # nnSVG expects log-transformed normalized counts.
  lc <- SVG_logcounts(counts, size_factors)
  Z <- SVG_covariate_matrix(metadata, coVars)
  X <- if (is.null(Z)) NULL else cbind(`(Intercept)` = 1, Z)

  args <- merge_method_args(
    list(
      input = lc,
      spatial_coords = coords,
      X = X,
      # BRISC recommends "Sum_coords" ordering for very small datasets.
      order = if (ncol(lc) > 65L) "AMMD" else "Sum_coords"
    ),
    list(...)
  )
  out <- do.call(nnSVG::nnSVG, args)

  idx <- match(rownames(counts), rownames(out))
  SVG_format_result(
    rownames(counts),
    pval_core = SVG_clamp_p(out[idx, "pval"]),
    stat_core = out[idx, "prop_sv"]
  )
}

############################################
## SpatialDE (Bioconductor wrapper, Python) #
############################################

SVG_fit_core_SpatialDE <- function(counts,
                                   coords,
                                   metadata,
                                   coVars = NULL,
                                   size_factors = NULL,
                                   ...) {
  if (!requireNamespace("spatialDE", quietly = TRUE)) {
    stop("The 'spatialDE' package is required for core_method = 'SpatialDE'.")
  }

  # The standard SpatialDE pipeline: Anscombe variance stabilization, then
  # regress out log total counts. The shared size factors take the place of
  # total counts (a constant scale does not change the regression), so
  # SpatialDE is normalized like the other components. Covariates are
  # regressed out in R afterwards, because spatialDE::regress_out() only
  # accepts total counts.
  stabilized <- spatialDE::stabilize(counts)
  sample_info <- data.frame(
    total_counts = if (is.null(size_factors)) colSums(counts) else size_factors,
    row.names = colnames(counts)
  )
  regressed <- spatialDE::regress_out(counts = stabilized, sample_info = sample_info)
  Z <- SVG_covariate_matrix(metadata, coVars)
  if (!is.null(Z)) {
    regressed <- SVG_residualize(regressed, Z)
  }
  dimnames(regressed) <- dimnames(counts)

  coord_df <- data.frame(
    x = coords[, 1L],
    y = coords[, 2L],
    row.names = colnames(counts)
  )
  run_args <- merge_method_args(
    list(x = regressed, coordinates = coord_df, verbose = FALSE),
    list(...)
  )
  de <- do.call(spatialDE::run, run_args)

  idx <- match(rownames(counts), as.character(de$g))
  SVG_format_result(
    rownames(counts),
    pval_core = SVG_clamp_p(de$pval[idx]),
    stat_core = de$FSV[idx]
  )
}

#########################
## tpSVG (Bioconductor) #
#########################

SVG_fit_core_tpSVG <- function(counts,
                               coords,
                               metadata,
                               coVars = NULL,
                               size_factors,
                               ...) {
  if (!requireNamespace("tpSVG", quietly = TRUE)) {
    stop("The 'tpSVG' package is required for core_method = 'tpSVG'.")
  }

  # tpSVG accepts at most one covariate, given as a vector.
  Z <- SVG_covariate_matrix(metadata, coVars)
  X <- NULL
  if (!is.null(Z)) {
    if (ncol(Z) > 1L) {
      stop("tpSVG supports a single numeric or two-level covariate; ",
           "coVars expands to ", ncol(Z), " columns.")
    }
    X <- as.numeric(Z[, 1L])
  }

  default_bpparam <- if (requireNamespace("BiocParallel", quietly = TRUE)) {
    BiocParallel::SerialParam()
  } else {
    NULL
  }
  args <- merge_method_args(
    list(
      input = counts,
      spatial_coords = coords,
      X = X,
      family = stats::poisson(),
      offset = log(size_factors),
      BPPARAM = default_bpparam
    ),
    list(...)
  )
  out <- do.call(tpSVG::tpSVG, args)

  idx <- match(rownames(counts), rownames(out))
  SVG_format_result(
    rownames(counts),
    pval_core = SVG_clamp_p(out[idx, "raw_p"]),
    stat_core = out[idx, "test_stat"]
  )
}

#############################
## TweedSpot (Bioconductor) #
#############################

SVG_fit_core_TweedSpot <- function(counts,
                                   coords,
                                   metadata,
                                   coVars = NULL,
                                   size_factors = NULL,
                                   ...) {
  if (!requireNamespace("TweedSpot", quietly = TRUE)) {
    stop("The 'TweedSpot' package is required for core_method = 'TweedSpot'.")
  }
  if (!requireNamespace("SpatialExperiment", quietly = TRUE) ||
      !requireNamespace("S4Vectors", quietly = TRUE)) {
    stop("The 'SpatialExperiment' and 'S4Vectors' packages are required ",
         "for core_method = 'TweedSpot'.")
  }

  # TweedSpot uses colData(spe)$sizeFactor when present, so the shared size
  # factors reach it the same way they reach every other component.
  if (!is.null(size_factors)) {
    metadata[["sizeFactor"]] <- size_factors
  }
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(metadata, check.names = FALSE),
    spatialCoords = coords
  )

  # TweedSpot imports BiocParallel, so it is available here.
  args <- merge_method_args(
    list(
      input = spe,
      assay_name = "counts",
      covariates = coVars,
      BPPARAM = BiocParallel::SerialParam(),
      verbose = FALSE
    ),
    list(...)
  )
  if (!is.null(args$group)) {
    stop("The TweedSpot `group` option returns per-group results and is not ",
         "supported inside DAssemble().")
  }
  fit <- do.call(TweedSpot::tweedspot, args)
  rd <- SummarizedExperiment::rowData(fit)

  idx <- match(rownames(counts), rownames(fit))
  SVG_format_result(
    rownames(counts),
    pval_core = SVG_clamp_p(rd$tweedspot_pval[idx]),
    stat_core = rd$tweedspot_stat[idx]
  )
}
