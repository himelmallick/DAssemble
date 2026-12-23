#' Differential analysis using DAssemble
#'
#' The `DAssemble` function implements an ensemble strategy for differential
#' analysis. Users can select a single *core* model and optionally augment it
#' with up to three *enhancer* models. Enhancers are simple, often nonparametric
#' tests that provide complementary evidence. P-values from the core and
#' enhancer models are combined using the Cauchy Combination Test (CCT).
#'
#' @param features A `MultiAssayExperiment` object, or a data.frame with samples
#'   in rows and features in columns. For spatial data, a `SpatialExperiment`,
#'   or a data.frame / matrix of counts with spots in rows plus `coords`.
#' @param metadata A data.frame with sample metadata. Leave as `NULL` when
#'   `features` is a `MultiAssayExperiment`; sample metadata is then taken from
#'   `colData(features)`.
#' @param assay_name Name of the assay/experiment to use when `features` is a
#'   `MultiAssayExperiment`. Required when the object contains multiple
#'   experiments.
#' @param core_method Character scalar naming the core method to run, or `NULL`
#'   / `"none"` for enhancer-only analysis.
#' @param enhancers Character vector containing any of `"WLX"`, `"LR"`, and
#'   `"KS"`.
#' @param expVar Character scalar naming the binary exposure variable in
#'   `metadata` or `colData(features)`.
#' @param coVars Optional character vector naming covariates to include in
#'   covariate-aware core methods and logistic-regression enhancers.
#' @param random_effects Optional character vector naming grouping variables for
#'   random intercepts in longitudinal-compatible methods.
#' @param method_args Optional named list of method-specific control arguments.
#'   Use `method_args$core` for arguments shared by the selected core method,
#'   `method_args$enhancer` for arguments shared by enhancers, and/or method
#'   names such as `method_args$Maaslin3` or `method_args$LR` for
#'   method-specific overrides. Matching arguments override DAssemble wrapper
#'   defaults before the underlying function is called. For the `LR` enhancer,
#'   the wrapper-specific
#'   option `method_args$LR$separation_method = "firth"` switches the
#'   cross-sectional presence/absence logistic fit from the default
#'   MaAsLin3-style augmented logistic fit to bias-reduced fitting via
#'   `brglm2`. For the `Maaslin2` core, `method_args$Maaslin2$median_comparison
#'   = TRUE` applies the internal median-comparison adjustment to raw
#'   `fit$results` before the exposure-specific result table is standardized.
#' @param p_adj Multiple-testing correction method passed to [stats::p.adjust].
#' @param enhancer_norm Normalization method for enhancer tests. One of
#'   `"TSS"`, `"CLR"`, `"TMM"`, or `"SCRAN"`.
#' @param return_components Logical; if `TRUE`, return per-method component
#'   result tables.
#' @param return_subensembles Logical; if `TRUE`, return CCT sub-ensemble
#'   results for all available method subsets.
#' @param coords Numeric matrix of spot coordinates, one row per spot. Giving
#'   `coords`, or passing a `SpatialExperiment` as `features`, runs the spatial
#'   analysis described below.
#' @param spatial_args Optional named list of settings for spatial analyses:
#'   `sample_id` (metadata column identifying tissue sections), `graph`
#'   (`list(k = 6)`, nearest neighbours for the rank Moran's I enhancer),
#'   `gene_filter` (`list(min_spot_frac = 0.05, min_spots = 10, drop_mito =
#'   TRUE)`), `sample_combine` (`"CCT"` across sections, or `"none"`) and
#'   `size_factors` (`NULL`, `"libsize"`, `"scran"`, or a numeric vector with
#'   one value per spot; see the Spatial omics section).
#'
#' @section Spatial omics:
#' When `features` is a `SpatialExperiment` or `coords` is supplied,
#' `DAssemble()` tests each feature for spatially variable expression (SVG
#' detection) instead of a two-group difference. The null hypothesis is that
#' expression is unrelated to location; every component returns a one-sided
#' p-value. `expVar` and `random_effects` are not used.
#'
#' Spatial core methods (`core_method`):
#' * `"nnSVG"`: nearest-neighbour Gaussian process (nnSVG) on logcounts.
#' * `"SpatialDE"`: Gaussian-process regression (spatialDE) on stabilized
#'   counts with log total counts regressed out.
#' * `"tpSVG"`: thin-plate spline count GAM (tpSVG), Poisson by default, with
#'   a log size-factor offset; at most one covariate.
#' * `"TweedSpot"`: self-adaptive spatial Tweedie GAM (TweedSpot) on counts.
#'
#' Spatial enhancers (`enhancers`), the spatial counterparts of `LR`, `KS`
#' and `WLX`:
#' * `"LR"` (spatial logistic regression; detection): detection (count > 0)
#'   modelled with a thin-plate regression spline of the coordinates (basis
#'   size 10) and a log size-factor term, by default an offset with a
#'   complementary log-log link (`method_args$LR$depth = "covariate"` fits a
#'   coefficient instead, and `link = "logit"` is available); likelihood-ratio
#'   test of the spatial term. A feature is tested only when its detected and
#'   undetected spots each number at least 5 per spatial degree of freedom;
#'   otherwise `NA`.
#' * `"KS"` (kernel test; distribution): Hilbert-Schmidt independence test
#'   between normalized expression and the coordinates, Gaussian kernels with
#'   median-heuristic bandwidths and the gamma approximation, as in
#'   `dHSIC::dhsic.test(method = "gamma")`. All spots are used by default;
#'   time and memory grow with the square of the number of spots, so
#'   `method_args$KS$max_spots` can be set to test a fixed, seeded subsample
#'   (required above 20,000 spots).
#' * `"WLX"` (rank Moran's I; ranks): Moran's I of ranked normalized
#'   expression on a row-standardized k-nearest-neighbour graph, one-sided
#'   test under randomization, as in `spdep::moran.test(rank(y), listw)`.
#'
#' One set of size factors, scaled to mean one, is shared by every core and
#' enhancer (the LR offset, the KS and WLX residuals, nnSVG logcounts, the
#' tpSVG offset, SpatialDE's regression and TweedSpot's `sizeFactor`). By
#' default it is the `sizeFactor` column of the spot metadata when present
#' (for example from `scuttle::logNormCounts()`), otherwise library size.
#' `spatial_args$size_factors = "scran"` uses pooling-based deconvolution,
#' which is less affected when a few strongly spatial genes dominate the
#' counts; a numeric vector supplies your own.
#'
#' For spatial data, `enhancer_norm` sets the values that `KS` and `WLX`
#' test: `"quantile"` (default; randomized quantile residuals from a per-gene
#' negative binomial model with a size-factor offset, which removes
#' spatially structured sequencing depth), `"logcounts"` or `"pearson"`
#' (analytic Pearson residuals). `assay_name` names the count assay of a
#' `SpatialExperiment` (default `"counts"`). TweedSpot with
#' `method_args$TweedSpot$two_part = TRUE` already models presence/absence and
#' should not be combined with `LR`. `KS` and `WLX` ignore `coVars`. Missing
#' component p-values are dropped from a feature's combination, and component
#' p-values are capped at 0.999 so that one uninformative component cannot
#' force the joint p-value to 1.
#'
#' @return A list containing the CCT-ranked joint results in `res`, the
#'   analyzed feature table in `features`, elapsed time in `Time.min`, and a
#'   named `components` list when `return_components = TRUE`. Each component is
#'   the standardized result table from one selected core method or enhancer.
#'   Optional CCT sub-ensemble results are returned in `ensembles`. Spatial
#'   analyses return `res`, `Time.min`, `components`, optional `ensembles`,
#'   and `by_sample` when several tissue sections are analyzed.
#'
#' @examples
#' features <- data.frame(
#'   taxon1 = c(12, 9, 11, 8, 25, 21, 23, 26),
#'   taxon2 = c(30, 28, 31, 29, 10, 12, 11, 9),
#'   taxon3 = c(5, 6, 4, 7, 5, 4, 6, 5),
#'   taxon4 = c(8, 7, 9, 6, 12, 13, 11, 14),
#'   row.names = paste0("sample", seq_len(8))
#' )
#' metadata <- data.frame(
#'   group = factor(rep(c("control", "case"), each = 4)),
#'   row.names = rownames(features)
#' )
#' result <- DAssemble(
#'   features = features,
#'   metadata = metadata,
#'   core_method = NULL,
#'   enhancers = "LR",
#'   expVar = "group",
#'   method_args = list(
#'     LR = list(control = glm.control(maxit = 50))
#'   )
#' )
#' head(result$res)
#'
#' # Spatial omics: spatially variable genes on a 15 x 15 grid
#' set.seed(1)
#' grid <- expand.grid(x = seq_len(15), y = seq_len(15))
#' n <- nrow(grid)
#' counts <- matrix(rpois(n * 40, 5), nrow = n,
#'                  dimnames = list(paste0("spot", seq_len(n)),
#'                                  paste0("gene", seq_len(40))))
#' counts[, 1] <- rpois(n, exp(0.5 + 0.1 * grid$x))
#' spatial_result <- DAssemble(
#'   features = as.data.frame(counts),
#'   coords = as.matrix(grid),
#'   core_method = NULL,
#'   enhancers = c("KS", "WLX")
#' )
#' head(spatial_result$res)
#'
#' @export
DAssemble <- function(features,
                      metadata = NULL,
                      core_method = NULL,
                      enhancers = NULL,
                      expVar = "group",
                      coVars = NULL,
                      random_effects = NULL,
                      method_args = NULL,
                      assay_name = NULL,
                      p_adj = "BY",
                      enhancer_norm = "TSS",
                      return_components   = TRUE,
                      return_subensembles = FALSE,
                      coords = NULL,
                      spatial_args = NULL) {

  ##########################################
  # Spatial omics: spatially variable genes #
  ##########################################

  spatial_cores <- c("nnSVG", "SpatialDE", "tpSVG", "TweedSpot")
  if (!is.null(coords) || methods::is(features, "SpatialExperiment")) {
    if (!missing(expVar)) {
      warning("expVar is not used for spatial data: each feature is tested ",
              "for spatial variation.")
    }
    if (!is.null(random_effects)) {
      stop("random_effects are not supported for spatial data.")
    }
    if (!is.null(spatial_args) && !is.list(spatial_args)) {
      stop("spatial_args must be a named list.")
    }
    allowed <- c("sample_id", "graph", "gene_filter", "sample_combine",
                 "size_factors")
    bad <- setdiff(names(spatial_args), allowed)
    if (length(bad)) {
      stop("Unknown spatial_args: ", toString(bad),
           ". Allowed: ", toString(allowed))
    }
    spatial_norm <- if (missing(enhancer_norm)) "quantile" else tolower(enhancer_norm)
    if (!spatial_norm %in% c("quantile", "logcounts", "pearson")) {
      stop("For spatial data, enhancer_norm must be 'quantile', 'logcounts' ",
           "or 'pearson'.")
    }
    return(do.call(DA_spatial_assemble, c(
      list(
        features = features,
        coords = coords,
        metadata = metadata,
        core_method = core_method,
        enhancers = enhancers,
        coVars = coVars,
        assay_name = assay_name %||% "counts",
        enhancer_norm = spatial_norm,
        method_args = method_args,
        p_adj = p_adj,
        return_components = return_components,
        return_subensembles = return_subensembles
      ),
      spatial_args
    )))
  }
  if (!is.null(core_method) && core_method %in% spatial_cores) {
    stop("core_method '", core_method, "' is a spatial method: pass a ",
         "SpatialExperiment as `features`, or supply `coords`.")
  }
  
  ##################################
  # 0) Track time and match domain #
  ##################################
  
  start_time  <- proc.time()
  norm_method <- match.arg(
    toupper(enhancer_norm),
    choices = c("SCRAN", "TMM", "CLR", "TSS")
  )
  norm_method <- tolower(norm_method)  
  
  ################################
  # 1) Validate core + enhancers #
  ################################
  
  valid_core <- c(
    "DESeq2", "edgeR", "limmaVOOM", "dearseq",
    "metagenomeSeq", "MAST", "Tweedieverse",
    "Maaslin2", "Maaslin3", "LOCOM",
    "LinDA", "ANCOMBC2", "Robseq", "ALDEx2"
  )
  
  if (is.null(core_method) || identical(core_method, "none")) {
    core_method <- NULL
  }
  if (!is.null(core_method) && !(core_method %in% valid_core)) {
    stop("Unknown core_method: ", core_method)
  }
  
  enh_list  <- if (is.null(enhancers)) character() else unique(enhancers)
  valid_enh <- c("WLX", "LR", "KS")
  
  if (length(enh_list) > length(valid_enh)) {
    stop("Too many enhancers specified. Available enhancers are: ",
         paste(valid_enh, collapse = ", "))
  }
  if (length(setdiff(enh_list, valid_enh)) > 0L) {
    stop("Unknown enhancers: ",
         paste(setdiff(enh_list, valid_enh), collapse = ", "))
  }
  if (is.null(core_method) && length(enh_list) == 0L) {
    stop("Specify core_method or at least one enhancer.")
  }
  
  #############################################
  # Warning for hurdle / zero-inflated models #
  #############################################
  
  zi_methods <- c("metagenomeSeq", "MAST", "Maaslin3")
  
  if (!is.null(core_method) &&
      core_method %in% zi_methods &&
      length(enh_list) > 0L) {
    warning(core_method,
            " is a hurdle / zero-inflated model; ensemble enhancers are not recommended ",
            "because these models already perform multi-part modeling. ",
            "Results may be harder to interpret.")
  }
  
  ##############################################
  # 2) Sanity check of input data and metadata #
  ##############################################

  if (inherits(features, "MultiAssayExperiment")) {
    if (!requireNamespace("MultiAssayExperiment", quietly = TRUE)) {
      stop("The 'MultiAssayExperiment' package is required for MAE input.")
    }
    if (!is.null(metadata)) {
      stop("Do not provide `metadata` when `features` is a MultiAssayExperiment.")
    }
    mae <- features
    assay_names <- names(MultiAssayExperiment::experiments(mae))
    if (length(assay_names) == 0L) {
      stop("The MultiAssayExperiment contains no experiments.")
    }
    if (is.null(assay_name)) {
      if (length(assay_names) != 1L) {
        stop("Specify `assay_name`; the MultiAssayExperiment contains multiple experiments: ",
             paste(assay_names, collapse = ", "))
      }
      assay_name <- assay_names[[1L]]
    }
    if (!assay_name %in% assay_names) {
      stop("assay_name '", assay_name, "' not found in MultiAssayExperiment experiments.")
    }
    
    exp <- MultiAssayExperiment::experiments(mae)[[assay_name]]
    features <- as.data.frame(t(as.matrix(SummarizedExperiment::assay(exp))))
    metadata <- as.data.frame(SummarizedExperiment::colData(mae))
    
    shared_samples <- intersect(rownames(features), rownames(metadata))
    if (length(shared_samples) == 0L) {
      stop("No overlapping sample names between selected assay and MultiAssayExperiment colData.")
    }
    features <- features[shared_samples, , drop = FALSE]
    metadata <- metadata[shared_samples, , drop = FALSE]
  }
  
  if (!is.data.frame(features) || !is.data.frame(metadata)) {
    stop("`features` and `metadata` must both be data.frames, unless `features` is a MultiAssayExperiment.")
  }
  
  if (is.null(rownames(features)) || is.null(rownames(metadata)) ||
      !identical(rownames(features), rownames(metadata))) {
    stop("`features` and `metadata` must have identical rownames.")
  }
  
  feature_key_map <- make_feature_join_map(features)
  
  ########################
  # 3) Check expVar type #
  ########################
  
  if (!expVar %in% colnames(metadata)) {
    stop("expVar '", expVar, "' not found in metadata.")
  }
  
  grp <- metadata[[expVar]]
  if (!is.factor(grp)) grp <- factor(grp)
  if (nlevels(grp) != 2L) {
    stop("expVar must be binary.")
  }
  metadata[[expVar]] <- droplevels(grp)
  
  
  if (!is.null(coVars)) {
    coVars <- unique(coVars)
    bad <- setdiff(coVars, colnames(metadata))
    if (length(bad))
      stop("coVars not found in metadata: ", toString(bad))
    if (expVar %in% coVars)
      stop("expVar cannot also appear in coVars.")
  }
  
  if (!is.null(coVars) && length(intersect(enh_list, c("WLX", "KS"))) > 0L) {
    warning(
      "WLX and KS ignore coVars, so any ensemble including them is only partially covariate-adjusted."
    )
  }

  if (!is.null(random_effects)) {
    random_effects <- unique(random_effects)
    bad <- setdiff(random_effects, colnames(metadata))
    if (length(bad)) {
      stop("random_effects not found in metadata: ", toString(bad))
    }
    if (expVar %in% random_effects) {
      stop("expVar cannot also appear in random_effects.")
    }
  }

  if (length(random_effects) > 0L) {
    longitudinal_core <- c("Maaslin2", "Maaslin3", "Tweedieverse")
    unsupported_core <- setdiff(core_method, longitudinal_core)
    unsupported_enh <- setdiff(enh_list, "LR")
    if (length(unsupported_core) > 0L) {
      stop(
        "random_effects are only supported for longitudinal-compatible core methods. ",
        "Unsupported core_method: ", paste(unsupported_core, collapse = ", ")
      )
    }
    if (length(unsupported_enh) > 0L) {
      stop(
        "random_effects are only supported with enhancer = 'LR'. ",
        "Unsupported enhancers: ", paste(unsupported_enh, collapse = ", ")
      )
    }
  }
  
  ###############################################
  # 4) Tweedieverse: optional special norm      #
  ###############################################
  
  if (!is.null(core_method) && core_method == "Tweedieverse") {
    norm_out <- DAssemble_normalize_features(
      features          = features,
      metadata          = metadata,
      method            = 'scran',
      return_normalized = FALSE
    )
    features <- norm_out$features
    metadata <- norm_out$metadata
  }
  
  ##################
  ## 5) Core model #
  ##################
  
  components <- list()
  res        <- NULL
  
  if (!is.null(core_method)) {
    core_fun <- paste0("DA_fit_core_", core_method)
    
    core_args <- list(
      features = features,
      metadata = metadata,
      expVar   = expVar,
      coVars   = coVars
    )
    if (core_method %in% c("Maaslin2", "Maaslin3", "Tweedieverse")) {
      core_args$random_effects <- random_effects
    }
    core_args <- c(
      core_args,
      resolve_method_args(method_args, core_method, class = "core")
    )
    res_core <- DA_do_call(core_fun, core_args)
    
    res_core <- normalize_result_features(
      res_core,
      feature_key_map,
      label = paste0("core method '", core_method, "'")
    )
    
    if (!"feature" %in% names(res_core)) {
      stop("Core result must contain a 'feature' column.")
    }
    if (!"pval_core" %in% names(res_core)) {
      stop("Core result must contain a 'pval_core' column.")
    }
    
    res <- res_core
    components[[core_method]] <- res_core
  }
  
  #################
  ## 6) Enhancers #
  #################
  
  if (length(enh_list) > 0L) {
    
    # Default normalization for enhancers (user choice)
    feat_norm_default <- DAssemble_normalize_features(
      features          = features,
      metadata          = metadata,
      method            = norm_method,
      return_normalized = TRUE
    )
    
    # Hard code for CLR/TSS + LR: nothing happens except appending the libsize to metadata
    feat_norm_for_LR <- NULL
    if (norm_method %in% c("clr", "tss") && "LR" %in% enh_list) {
      feat_norm_for_LR <- DAssemble_normalize_features(
        features          = features,
        metadata          = metadata,
        method            = toupper(norm_method),  # CLR or TSS
        return_normalized = FALSE
      )
    }
    
    enhancer_results <- lapply(enh_list, function(e) {
      fun <- paste0("DA_fit_enhancer_", e)
      
      # Force: LR uses NO CLR, while other enhancers use CLR (or whatever norm_method is)
      feat_use <- feat_norm_default
      if (e == "LR" && identical(norm_method, "clr") && !is.null(feat_norm_for_LR)) {
        feat_use <- feat_norm_for_LR
      }
      
      enhancer_args <- list(
        features = feat_use$features,
        metadata = feat_use$metadata,
        expVar = expVar,
        coVars = coVars
      )
      if (e == "LR") {
        enhancer_args$random_effects <- random_effects
      }
      enhancer_args <- c(
        enhancer_args,
        resolve_method_args(method_args, e, class = "enhancer")
      )
      tmp <- do.call(fun, enhancer_args)
      
      tmp <- normalize_result_features(
        tmp,
        feature_key_map,
        label = paste0("enhancer '", e, "'")
      )
      
      if (!"feature" %in% names(tmp)) {
        stop("Enhancer ", e, " result must contain a 'feature' column.")
      }
      
      pcol_expected <- paste0("pval_", e)
      if (!pcol_expected %in% names(tmp)) {
        stop("Enhancer ", e, " result must contain a '", pcol_expected, "' column.")
      }

      tmp
    })
    names(enhancer_results) <- enh_list

    join_enhancer <- function(left, right) {
      dplyr::left_join(left, right, by = c("feature", "metadata"))
    }
    res <- if (is.null(res)) {
      Reduce(join_enhancer, enhancer_results)
    } else {
      Reduce(join_enhancer, enhancer_results, init = res)
    }

    components <- c(components, enhancer_results)
  }
  
  ###################################
  # 7) Combine p-values via CCT     #
  ###################################
  
  pv_cols <- grep("^pval_", names(res), value = TRUE)
  # If no core, this does nothing; kept for backwards compatibility
  if (is.null(core_method)) {
    pv_cols <- setdiff(pv_cols, "pval_core")
  }
  if (length(pv_cols) == 0L) {
    stop("No pval_ columns found for combination.")
  }
  
  res$pval_joint <- DA_CCT_rows(as.matrix(res[, pv_cols, drop = FALSE]))
  res$qval       <- stats::p.adjust(res$pval_joint, method = p_adj)
  
  label_parts <- character(0)
  if (!is.null(core_method)) label_parts <- c(label_parts, core_method)
  if (length(enh_list) > 0L) label_parts <- c(label_parts, enh_list)
  method_label <- paste0("CCT(", paste(label_parts, collapse = "+"), ")")
  res <- res[order(res$qval), , drop = FALSE]
  
  ####################
  # 8) Output object #
  ####################
  
  out <- list(
    Method   = method_label,
    res      = res,
    features = features,
    Time.min = (proc.time() - start_time)[["elapsed"]] / 60
  )
  
  if (return_components) {
    out$components <- components
  }
  
  if (return_subensembles && exists("DA_build_subensembles")) {
    res_sub <- res
    # DA_build_subensembles expects Pval_* columns
    names(res_sub) <- sub("^pval_", "Pval_", names(res_sub))
    out$ensembles <- DA_build_subensembles(res_sub, core_method, enh_list, p_adj)
  }
  
  out
}
