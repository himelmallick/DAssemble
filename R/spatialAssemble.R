#######################################################
## Spatial path of DAssemble()                       ##
##                                                   ##
## DAssemble() calls DA_spatial_assemble() when      ##
## `features` is a SpatialExperiment or `coords` is  ##
## given. It tests each feature for spatial          ##
## variation with one core SVG method and up to two  ##
## spatial enhancers (LR, KS, WLX) and combines     ##
## their p-values with the Cauchy Combination Test. ##
#######################################################

DA_spatial_assemble <- function(features,
                                coords = NULL,
                                metadata = NULL,
                                core_method = NULL,
                                enhancers = NULL,
                                coVars = NULL,
                                sample_id = NULL,
                                graph = list(k = 6L),
                                gene_filter = list(min_spot_frac = 0.05,
                                                   min_spots = 10L,
                                                   drop_mito = TRUE),
                                assay_name = "counts",
                                enhancer_norm = c("quantile", "logcounts", "pearson"),
                                sample_combine = c("CCT", "none"),
                                size_factors = NULL,
                                method_args = NULL,
                                p_adj = "BY",
                                return_components = TRUE,
                                return_subensembles = FALSE) {

  start_time <- proc.time()
  enhancer_norm <- match.arg(enhancer_norm)
  sample_combine <- match.arg(sample_combine)

  ################################
  # 1) Validate core + enhancers #
  ################################

  valid_core <- c("nnSVG", "SpatialDE", "tpSVG", "TweedSpot")
  if (is.null(core_method) || identical(core_method, "none")) {
    core_method <- NULL
  }
  if (!is.null(core_method) &&
      (length(core_method) != 1L || !core_method %in% valid_core)) {
    stop("Unknown core_method: ", paste(core_method, collapse = ", "),
         ". Available: ", paste(valid_core, collapse = ", "))
  }

  enh_list <- if (is.null(enhancers)) character() else unique(enhancers)
  valid_enh <- c("LR", "KS", "WLX")
  if (length(setdiff(enh_list, valid_enh)) > 0L) {
    stop("Unknown enhancers: ", paste(setdiff(enh_list, valid_enh), collapse = ", "),
         ". Available spatial enhancers: ", paste(valid_enh, collapse = ", "))
  }
  if (is.null(core_method) && length(enh_list) == 0L) {
    stop("Specify core_method or at least one enhancer.")
  }

  if (identical(core_method, "TweedSpot") && "LR" %in% enh_list) {
    tw_args <- resolve_method_args(method_args, "TweedSpot", class = "core")
    if (isTRUE(tw_args$two_part)) {
      warning("TweedSpot with two_part = TRUE already models presence/absence; ",
              "adding the LR enhancer counts detection evidence twice. ",
              "Use enhancers = c('KS', 'WLX') with the two-part model.")
    }
  }

  ###########################
  # 2) Data and spot checks #
  ###########################

  inp <- SVG_prepare_input(features, coords, metadata, assay_name)
  metadata <- inp$metadata

  check_cols <- function(cols, what) {
    bad <- setdiff(cols, colnames(metadata))
    if (length(bad)) stop(what, " not found in the spot metadata: ", toString(bad))
  }
  if (!is.null(coVars)) {
    coVars <- unique(coVars)
    check_cols(coVars, "coVars")
  }
  if (!is.null(sample_id)) {
    if (length(sample_id) != 1L) stop("sample_id must name a single column.")
    check_cols(sample_id, "sample_id")
    if (sample_id %in% coVars) stop("sample_id cannot also appear in coVars.")
  }
  ignoring <- intersect(c("KS", "WLX"), enh_list)
  if (!is.null(coVars) && length(ignoring)) {
    warning(paste(ignoring, collapse = " and "), " ignore coVars, so any ",
            "ensemble including them is only partially covariate-adjusted.")
  }

  gene_filter <- merge_method_args(
    list(min_spot_frac = 0.05, min_spots = 10L, drop_mito = TRUE),
    gene_filter
  )
  graph <- merge_method_args(list(k = 6L), graph)

  #############################
  # 3) Run each tissue section #
  #############################

  section <- if (is.null(sample_id)) {
    factor(rep("all", ncol(inp$counts)))
  } else {
    droplevels(factor(metadata[[sample_id]]))
  }
  if (anyNA(section)) stop("sample_id contains missing values.")

  labels <- c(if (!is.null(core_method)) "core", enh_list)

  if (is.numeric(size_factors) && length(size_factors) != ncol(inp$counts)) {
    stop("size_factors must have one value per spot.")
  }
  if (!is.null(size_factors) && !is.numeric(size_factors) &&
      !(is.character(size_factors) && length(size_factors) == 1L &&
        size_factors %in% c("libsize", "scran"))) {
    stop("size_factors must be NULL, 'libsize', 'scran', or a numeric ",
         "vector with one value per spot.")
  }

  by_section <- lapply(levels(section), function(s) {
    idx <- which(section == s)
    SVG_run_section(
      counts = inp$counts[, idx, drop = FALSE],
      coords = inp$coords[idx, , drop = FALSE],
      metadata = metadata[idx, , drop = FALSE],
      core_method = core_method,
      enh_list = enh_list,
      coVars = coVars,
      graph = graph,
      gene_filter = gene_filter,
      enhancer_norm = enhancer_norm,
      size_factors = if (is.numeric(size_factors)) size_factors[idx] else size_factors,
      method_args = method_args,
      labels = labels,
      p_adj = p_adj
    )
  })
  names(by_section) <- levels(section)

  ##################################
  # 4) Combine across the sections #
  ##################################

  if (length(by_section) == 1L) {
    res <- by_section[[1L]]$res
    components <- by_section[[1L]]$components
  } else if (sample_combine == "none") {
    res <- do.call(rbind, lapply(names(by_section), function(s) {
      cbind(sample_id = s, by_section[[s]]$res, stringsAsFactors = FALSE)
    }))
    rownames(res) <- NULL
    components <- NULL
  } else {
    all_features <- unique(unlist(lapply(by_section, function(b) b$res$feature)))
    pick <- function(col) {
      vapply(by_section, function(b) {
        b$res[[col]][match(all_features, b$res$feature)]
      }, numeric(length(all_features)))
    }
    res <- data.frame(feature = all_features, stringsAsFactors = FALSE)
    for (lab in labels) {
      pcol <- paste0("pval_", lab)
      res[[pcol]] <- SVG_CCT_rows(matrix(pick(pcol), nrow = length(all_features)))
    }
    res$n_sections <- rowSums(!is.na(
      matrix(pick("pval_joint"), nrow = length(all_features))
    ))
    res$pval_joint <- SVG_CCT_rows(matrix(pick("pval_joint"), nrow = length(all_features)))
    res$qval <- stats::p.adjust(res$pval_joint, method = p_adj)
    res <- res[order(res$qval, res$pval_joint), , drop = FALSE]
    rownames(res) <- NULL
    components <- lapply(stats::setNames(labels, labels), function(lab) {
      res[, c("feature", paste0("pval_", lab)), drop = FALSE]
    })
    names(components)[names(components) == "core"] <- core_method
  }

  ####################
  # 5) Output object #
  ####################

  label_parts <- c(core_method, enh_list)
  out <- list(
    Method = paste0("CCT(", paste(label_parts, collapse = "+"), ")"),
    res = res,
    Time.min = (proc.time() - start_time)[["elapsed"]] / 60
  )
  if (return_components) {
    out$components <- components
  }
  if (length(by_section) > 1L) {
    out$by_sample <- lapply(by_section, function(b) {
      if (return_components) b[c("res", "components")] else b["res"]
    })
  }
  if (return_subensembles) {
    if (length(by_section) > 1L && sample_combine == "none") {
      out$ensembles <- lapply(by_section, function(b) {
        SVG_build_subensembles(b$res, labels, p_adj)
      })
    } else {
      ens <- SVG_build_subensembles(res, labels, p_adj)
      if (!is.null(core_method)) {
        names(ens) <- sub("core", core_method, names(ens), fixed = TRUE)
      }
      out$ensembles <- ens
    }
  }
  out
}

## One tissue section: filter, normalize, run the core and the enhancers,
## then combine with CCT.
SVG_run_section <- function(counts,
                            coords,
                            metadata,
                            core_method,
                            enh_list,
                            coVars,
                            graph,
                            gene_filter,
                            enhancer_norm,
                            size_factors = NULL,
                            method_args,
                            labels,
                            p_adj) {
  keep <- SVG_filter_genes(
    counts,
    min_spot_frac = gene_filter$min_spot_frac,
    min_spots = gene_filter$min_spots,
    drop_mito = gene_filter$drop_mito
  )
  if (!any(keep)) {
    stop("No genes pass the gene filter in this section.")
  }
  counts <- counts[keep, , drop = FALSE]

  empty <- colSums(counts) <= 0
  if (any(empty)) {
    warning(sum(empty), " spot(s) with zero counts after gene filtering were removed.")
    counts <- counts[, !empty, drop = FALSE]
    coords <- coords[!empty, , drop = FALSE]
    metadata <- metadata[!empty, , drop = FALSE]
    if (is.numeric(size_factors)) size_factors <- size_factors[!empty]
  }
  size_factors <- SVG_resolve_size_factors(counts, metadata, size_factors)

  res <- data.frame(feature = rownames(counts), stringsAsFactors = FALSE)
  components <- list()
  add_component <- function(res, tab, label) {
    if (!"feature" %in% names(tab)) {
      stop(label, " result must contain a 'feature' column.")
    }
    idx <- match(res$feature, tab$feature)
    for (col in setdiff(names(tab), "feature")) {
      res[[col]] <- tab[[col]][idx]
    }
    res
  }

  if (!is.null(core_method)) {
    core_args <- merge_method_args(
      c(
        list(
          counts = counts,
          coords = coords,
          metadata = metadata,
          coVars = coVars,
          size_factors = size_factors
        )
      ),
      resolve_method_args(method_args, core_method, class = "core")
    )
    tab <- do.call(paste0("SVG_fit_core_", core_method), core_args)
    if (!"pval_core" %in% names(tab)) {
      stop("Core result must contain a 'pval_core' column.")
    }
    res <- add_component(res, tab, paste0("core method '", core_method, "'"))
    components[[core_method]] <- tab
  }

  enhancer_values <- if (any(c("KS", "WLX") %in% enh_list)) {
    SVG_enhancer_values(counts, size_factors, enhancer_norm)
  }
  for (e in enh_list) {
    e_args <- resolve_method_args(method_args, e, class = "enhancer")
    tab <- if (e == "LR") {
      do.call(SVG_fit_enhancer_LR, merge_method_args(
        list(counts = counts, coords = coords, metadata = metadata,
             coVars = coVars, size_factors = size_factors),
        e_args
      ))
    } else {
      # KS and WLX ignore coVars (DA_spatial_assemble() already warned once).
      base_args <- list(values = enhancer_values, coords = coords,
                        metadata = metadata)
      if (e == "WLX") base_args$k <- graph$k
      do.call(paste0("SVG_fit_enhancer_", e),
              merge_method_args(base_args, e_args))
    }
    if (!paste0("pval_", e) %in% names(tab)) {
      stop("Enhancer ", e, " result must contain a 'pval_", e, "' column.")
    }
    res <- add_component(res, tab, paste0("enhancer '", e, "'"))
    components[[e]] <- tab
  }

  pv_cols <- paste0("pval_", labels)
  res$pval_joint <- SVG_CCT_rows(res[, pv_cols, drop = FALSE])
  res$qval <- stats::p.adjust(res$pval_joint, method = p_adj)
  res <- res[order(res$qval, res$pval_joint), , drop = FALSE]
  rownames(res) <- NULL

  list(res = res, components = components)
}
