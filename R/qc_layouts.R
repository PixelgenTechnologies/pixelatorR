#' @include generics.R
NULL

#' Compute excess kurtosis of node radii from layout centroid
#'
#' Centers layout coordinates around their column means, computes Euclidean
#' radii from the centroid, and returns the excess kurtosis of those radii.
#'
#' @param layout A data frame or matrix with numeric coordinate columns
#' (\code{x}, \code{y}, and optionally \code{z}).
#'
#' @return A numeric scalar with the excess kurtosis of node radii, or
#' \code{NA_real_} if fewer than 4 nodes are present or radii have zero
#' variance.
#'
#' @keywords internal
#' @noRd
#'
.compute_radii_kurtosis <- function(layout) {
  coord_cols <- intersect(c("x", "y", "z"), colnames(layout))
  if (length(coord_cols) < 2) {
    return(NA_real_)
  }
  coords <- as.matrix(layout[, coord_cols, drop = FALSE])
  n <- nrow(coords)
  if (n < 4) {
    return(NA_real_)
  }

  centered <- sweep(coords, 2, colMeans(coords), FUN = "-")
  radii <- sqrt(rowSums(centered^2))
  dev <- radii - mean(radii)
  m2 <- mean(dev^2)
  if (is.na(m2) || m2 == 0) {
    return(NA_real_)
  }
  m4 <- mean(dev^4)
  kurt <- (m4 / (m2^2)) - 3
  return(as.numeric(kurt))
}

#' Width of a principal axis between the 0.05 and 0.95 quantiles
#'
#' @param x Numeric projections on one principal axis.
#'
#' @return A single non-negative number.
#'
#' @keywords internal
#' @noRd
#'
.quantile_width <- function(x) {
  quantiles <- stats::quantile(x, c(0.05, 0.95), names = FALSE)
  return(quantiles[2] - quantiles[1])
}

#' Identify principal axes whose direction is not unique
#'
#' Neighbouring variances count as equal when their difference is at most
#' one part in 1e8 of the larger one and that shared variance is positive.
#'
#' @param lambda Principal variances, sorted from largest to smallest.
#'
#' @return A logical vector, \code{TRUE} where the axis is ambiguous.
#'
#' @keywords internal
#' @noRd
#'
.ambiguous_axes <- function(lambda) {
  ambiguous <- rep(FALSE, length(lambda))
  tolerance <- 1e-8
  for (i in seq_len(length(lambda) - 1L)) {
    scale <- max(lambda[i], lambda[i + 1L])
    if (scale <= .Machine$double.eps) {
      next
    }
    if (abs(lambda[i] - lambda[i + 1L]) <= tolerance * scale) {
      ambiguous[i] <- TRUE
      ambiguous[i + 1L] <- TRUE
    }
  }
  return(ambiguous)
}

#' One minus the ratio of two principal-axis lengths
#'
#' Returns \code{1 - a / b}, or \code{NA_real_} when the denominator is
#' numerically zero.
#'
#' @param a Length of the shorter axis.
#' @param b Length of the longer axis.
#'
#' @return A single numeric value or \code{NA_real_}.
#'
#' @keywords internal
#' @noRd
#'
.safe_ratio <- function(a, b) {
  if (b <= .Machine$double.eps) {
    return(NA_real_)
  }
  return(1 - a / b)
}

#' Compute geometric shape metrics for a layout
#'
#' Computes scale- and rotation-invariant shape metrics (\code{elongation},
#' \code{flatness}, and \code{radial_cv}) from layout coordinates.
#'
#' @param layout A data frame or matrix with numeric coordinate columns
#' (\code{x}, \code{y}, and optionally \code{z}).
#'
#' @return A named list with elements \code{elongation}, \code{flatness}, and
#' \code{radial_cv}.
#'
#' @keywords internal
#' @noRd
#'
.compute_layout_geometry <- function(layout) {
  na_res <- list(
    elongation = NA_real_,
    flatness = NA_real_,
    radial_cv = NA_real_
  )
  coord_cols <- intersect(c("x", "y", "z"), colnames(layout))
  if (length(coord_cols) < 2L) {
    return(na_res)
  }
  coords <- as.matrix(layout[, coord_cols, drop = FALSE])
  if (!is.numeric(coords) || nrow(coords) < 2L || any(!is.finite(coords))) {
    return(na_res)
  }

  centered <- scale(coords, center = TRUE, scale = FALSE)
  if (any(!is.finite(centered))) {
    return(na_res)
  }
  extent <- max(abs(centered))
  if (extent > 0) {
    centered <- centered / extent
  }

  pca <- eigen(stats::cov(centered), symmetric = TRUE)
  lambda <- pmax(pca$values, 0)
  projected <- centered %*% pca$vectors
  ambiguous <- .ambiguous_axes(lambda)

  if (any(ambiguous)) {
    elongation <- NA_real_
    flatness <- NA_real_
  } else {
    axis_width <- sort(apply(projected, 2, .quantile_width), decreasing = TRUE)
    elongation <- .safe_ratio(axis_width[2], axis_width[1])
    flatness <- if (length(axis_width) >= 3L) {
      .safe_ratio(axis_width[3], axis_width[2])
    } else {
      NA_real_
    }
  }

  r <- sqrt(rowSums(centered^2))
  if (mean(r) <= .Machine$double.eps) {
    radial_cv <- NA_real_
  } else {
    radial_cv <- stats::sd(r) / mean(r)
  }

  return(list(
    elongation = as.numeric(elongation),
    flatness = as.numeric(flatness),
    radial_cv = as.numeric(radial_cv)
  ))
}

#' Compute average node degree of a graph
#'
#' Calculates the mean node degree of a graph object.
#'
#' @param graph An \code{igraph} or \code{tbl_graph} object.
#'
#' @return A numeric scalar with the mean node degree, or \code{NA_real_} for
#' an empty graph.
#'
#' @keywords internal
#' @noRd
#'
.compute_average_degree <- function(graph) {
  deg <- igraph::degree(graph)
  if (length(deg) == 0) {
    return(NA_real_)
  }
  return(mean(deg))
}

#' Compute layout QC metrics for a graph and layout table
#'
#' Computes graph average degree, node-radius excess kurtosis, elongation,
#' flatness, and radial CV for a single cell graph and its layout coordinates.
#'
#' @param graph An \code{igraph} or \code{tbl_graph} object.
#' @param layout A data frame or matrix with layout coordinates.
#'
#' @return A named list with elements \code{average_degree}, \code{kurtosis},
#' \code{elongation}, \code{flatness}, and \code{radial_cv}.
#'
#' @keywords internal
#' @noRd
#'
.compute_layout_qc <- function(graph, layout) {
  geom <- .compute_layout_geometry(layout)
  qc <- list(
    average_degree = .compute_average_degree(graph),
    kurtosis = .compute_radii_kurtosis(layout),
    elongation = geom$elongation,
    flatness = geom$flatness,
    radial_cv = geom$radial_cv
  )
  return(qc)
}

#' Evaluate whether layout QC metrics pass thresholds
#'
#' Checks whether \code{average_degree}, \code{kurtosis}, and any optional
#' geometry thresholds (\code{max_elongation}, \code{max_flatness},
#' \code{max_radial_cv}) are satisfied.
#'
#' @param average_degree Numeric vector of average node degrees.
#' @param kurtosis Numeric vector of node-radius excess kurtosis values.
#' @param elongation Numeric vector of layout elongation values.
#' @param flatness Numeric vector of layout flatness values.
#' @param radial_cv Numeric vector of layout radial CV values.
#' @param min_average_degree Minimum allowed average node degree.
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis.
#' @param max_elongation Optional maximum allowed elongation (\code{NULL} to
#' skip filtering on elongation).
#' @param max_flatness Optional maximum allowed flatness (\code{NULL} to skip
#' filtering on flatness).
#' @param max_radial_cv Optional maximum allowed radial CV (\code{NULL} to skip
#' filtering on radial CV).
#'
#' @return A logical vector indicating whether each layout passes QC.
#'
#' @keywords internal
#' @noRd
#'
.evaluate_layout_qc <- function(
  average_degree,
  kurtosis,
  elongation = NULL,
  flatness = NULL,
  radial_cv = NULL,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL
) {
  passed <- !is.na(average_degree) &
    !is.na(kurtosis) &
    average_degree >= min_average_degree &
    kurtosis <= max_kurtosis

  if (!is.null(max_elongation)) {
    passed <- passed & !is.na(elongation) & elongation <= max_elongation
  }
  if (!is.null(max_flatness)) {
    passed <- passed & !is.na(flatness) & flatness <= max_flatness
  }
  if (!is.null(max_radial_cv)) {
    passed <- passed & !is.na(radial_cv) & radial_cv <= max_radial_cv
  }

  return(passed)
}

#' Compute layout QC table across a named list of CellGraph objects
#'
#' Iterates over loaded \code{CellGraph} objects and collects QC metrics for
#' the requested layout into a single tibble.
#'
#' @param cellgraphs A named list of \code{CellGraph} objects (may contain
#' \code{NULL} entries for unloaded graphs).
#' @param layout_name Name of the layout to evaluate.
#' @param min_average_degree Minimum allowed average node degree.
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis.
#' @param max_elongation Optional maximum allowed elongation.
#' @param max_flatness Optional maximum allowed flatness.
#' @param max_radial_cv Optional maximum allowed radial CV.
#' @param call Caller environment for error reporting.
#'
#' @return A \code{tbl_df} with columns \code{component}, \code{layout_name},
#' \code{average_degree}, \code{kurtosis}, \code{elongation}, \code{flatness},
#' \code{radial_cv}, and \code{passed}.
#'
#' @keywords internal
#' @noRd
#'
.qc_cellgraph_list <- function(
  cellgraphs,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  call = caller_env()
) {
  assert_single_value(layout_name, type = "string", call = call)
  assert_single_value(min_average_degree, type = "numeric", call = call)
  assert_single_value(max_kurtosis, type = "numeric", call = call)
  assert_single_value(max_elongation, type = "numeric", allow_null = TRUE, call = call)
  assert_single_value(max_flatness, type = "numeric", allow_null = TRUE, call = call)
  assert_single_value(max_radial_cv, type = "numeric", allow_null = TRUE, call = call)

  loaded <- !vapply(cellgraphs, is.null, logical(1))
  loaded_graphs <- cellgraphs[loaded]

  if (length(loaded_graphs) == 0) {
    empty_tbl <- tibble::tibble(
      component = character(),
      layout_name = character(),
      average_degree = numeric(),
      kurtosis = numeric(),
      elongation = numeric(),
      flatness = numeric(),
      radial_cv = numeric(),
      passed = logical()
    )
    return(empty_tbl)
  }

  component_ids <- names(loaded_graphs)
  if (is.null(component_ids)) {
    component_ids <- as.character(seq_along(loaded_graphs))
  }

  res <- lapply(seq_along(loaded_graphs), function(i) {
    qc_row <- QCLayouts(
      loaded_graphs[[i]],
      layout_name = layout_name,
      min_average_degree = min_average_degree,
      max_kurtosis = max_kurtosis,
      max_elongation = max_elongation,
      max_flatness = max_flatness,
      max_radial_cv = max_radial_cv
    )
    qc_row <- qc_row %>%
      dplyr::mutate(component = component_ids[[i]], .before = 1)
    return(qc_row)
  }) %>%
    dplyr::bind_rows()

  return(res)
}

#' @param layout_name A character string naming the layout to evaluate.
#' @param min_average_degree Minimum allowed average node degree (default: 2).
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis (default: 10).
#' @param max_elongation Optional maximum allowed elongation (default: \code{NULL},
#' not filtered on).
#' @param max_flatness Optional maximum allowed flatness (default: \code{NULL},
#' not filtered on).
#' @param max_radial_cv Optional maximum allowed radial CV (default: \code{NULL},
#' not filtered on).
#'
#' @rdname QCLayouts
#' @method QCLayouts CellGraph
#'
#' @export
#'
QCLayouts.CellGraph <- function(
  object,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(layout_name, type = "string")
  assert_single_value(min_average_degree, type = "numeric")
  assert_single_value(max_kurtosis, type = "numeric")
  assert_single_value(max_elongation, type = "numeric", allow_null = TRUE)
  assert_single_value(max_flatness, type = "numeric", allow_null = TRUE)
  assert_single_value(max_radial_cv, type = "numeric", allow_null = TRUE)

  layouts <- slot(object, name = "layout")
  if (is.null(layouts) || !(layout_name %in% names(layouts))) {
    available <- if (is.null(layouts)) character() else names(layouts)
    cli::cli_abort(
      c(
        "x" = "Layout {.val {layout_name}} not found in {.cls CellGraph}.",
        "i" = if (length(available) > 0) {
          "Available layouts: {.val {available}}"
        } else {
          "No layouts are stored on this {.cls CellGraph}."
        }
      )
    )
  }

  ly <- layouts[[layout_name]]
  cached_qc <- attr(ly, "layout_qc")
  required_fields <- c("average_degree", "kurtosis", "elongation", "flatness", "radial_cv")
  if (
    is.list(cached_qc) &&
      all(required_fields %in% names(cached_qc))
  ) {
    qc <- cached_qc
  } else {
    qc <- .compute_layout_qc(slot(object, name = "cellgraph"), ly)
  }

  passed <- .evaluate_layout_qc(
    average_degree = qc$average_degree,
    kurtosis = qc$kurtosis,
    elongation = qc$elongation,
    flatness = qc$flatness,
    radial_cv = qc$radial_cv,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv
  )

  res <- tibble::tibble(
    layout_name = layout_name,
    average_degree = qc$average_degree,
    kurtosis = qc$kurtosis,
    elongation = qc$elongation,
    flatness = qc$flatness,
    radial_cv = qc$radial_cv,
    passed = passed
  )
  return(res)
}

#' @rdname QCLayouts
#' @method QCLayouts CellGraphList
#'
#' @export
#'
QCLayouts.CellGraphList <- function(
  object,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  res <- .qc_cellgraph_list(
    cellgraphs = unclass(object),
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv
  )
  return(res)
}

#' @rdname QCLayouts
#' @method QCLayouts MPXAssay
#'
#' @export
#'
QCLayouts.MPXAssay <- function(
  object,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  res <- .qc_cellgraph_list(
    cellgraphs = slot(object, name = "cellgraphs"),
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv
  )
  return(res)
}

#' @rdname QCLayouts
#' @method QCLayouts CellGraphAssay
#' @docType methods
#' @export
#'
QCLayouts.CellGraphAssay <- QCLayouts.MPXAssay

#' @rdname QCLayouts
#' @method QCLayouts CellGraphAssay5
#' @docType methods
#' @export
#'
QCLayouts.CellGraphAssay5 <- QCLayouts.MPXAssay

#' @rdname QCLayouts
#' @method QCLayouts PNAAssay
#'
#' @export
#'
QCLayouts.PNAAssay <- QCLayouts.MPXAssay

#' @rdname QCLayouts
#' @method QCLayouts PNAAssay5
#' @docType methods
#' @export
#'
QCLayouts.PNAAssay5 <- QCLayouts.PNAAssay

#' @param assay Name of assay to evaluate layouts for. Defaults to the
#' \code{DefaultAssay(object)}.
#'
#' @rdname QCLayouts
#' @method QCLayouts Seurat
#'
#' @export
#'
QCLayouts.Seurat <- function(
  object,
  layout_name,
  assay = NULL,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assay <- assay %||% DefaultAssay(object)
  pixel_assay <- object[[assay]]
  assert_class(
    pixel_assay,
    classes = c("CellGraphAssay", "CellGraphAssay5", "PNAAssay", "PNAAssay5")
  )

  res <- QCLayouts(
    pixel_assay,
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv,
    ...
  )
  return(res)
}

#' @param layout_name A character string naming the layout to evaluate.
#' @param min_average_degree Minimum allowed average node degree (default: 2).
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis (default: 10).
#' @param max_elongation Optional maximum allowed elongation (default: \code{NULL},
#' not filtered on).
#' @param max_flatness Optional maximum allowed flatness (default: \code{NULL},
#' not filtered on).
#' @param max_radial_cv Optional maximum allowed radial CV (default: \code{NULL},
#' not filtered on).
#' @param verbose Print informative messages (default: \code{TRUE}).
#'
#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout CellGraphList
#'
#' @export
#'
FilterCellsByLayout.CellGraphList <- function(
  object,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  verbose = TRUE,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(verbose, type = "bool")

  qc <- QCLayouts(
    object,
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv,
    ...
  )

  keep_cells <- qc %>%
    dplyr::filter(.data$passed) %>%
    dplyr::pull(.data$component)

  n_removed <- nrow(qc) - length(keep_cells)
  if (verbose && check_global_verbosity()) {
    cli::cli_alert_info(
      "Filtered out {n_removed} of {nrow(qc)} cell{?s} failing layout QC for {.val {layout_name}}"
    )
  }

  return(object[keep_cells])
}

#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout MPXAssay
#'
#' @export
#'
FilterCellsByLayout.MPXAssay <- function(
  object,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  verbose = TRUE,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(verbose, type = "bool")

  qc <- QCLayouts(
    object,
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv,
    ...
  )

  keep_cells <- qc %>%
    dplyr::filter(.data$passed) %>%
    dplyr::pull(.data$component)

  if (length(keep_cells) == 0) {
    cli::cli_abort(
      c("x" = "No cells passed layout QC for {.val {layout_name}}.")
    )
  }

  n_removed <- nrow(qc) - length(keep_cells)
  if (verbose && check_global_verbosity()) {
    cli::cli_alert_info(
      "Filtered out {n_removed} of {nrow(qc)} cell{?s} failing layout QC for {.val {layout_name}}"
    )
  }

  return(subset(object, cells = keep_cells))
}

#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout CellGraphAssay
#' @docType methods
#' @export
#'
FilterCellsByLayout.CellGraphAssay <- FilterCellsByLayout.MPXAssay

#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout CellGraphAssay5
#' @docType methods
#' @export
#'
FilterCellsByLayout.CellGraphAssay5 <- FilterCellsByLayout.MPXAssay

#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout PNAAssay
#'
#' @export
#'
FilterCellsByLayout.PNAAssay <- FilterCellsByLayout.MPXAssay

#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout PNAAssay5
#' @docType methods
#' @export
#'
FilterCellsByLayout.PNAAssay5 <- FilterCellsByLayout.PNAAssay

#' @param assay Name of assay to evaluate layouts for. Defaults to the
#' \code{DefaultAssay(object)}.
#'
#' @rdname FilterCellsByLayout
#' @method FilterCellsByLayout Seurat
#'
#' @export
#'
FilterCellsByLayout.Seurat <- function(
  object,
  layout_name,
  assay = NULL,
  min_average_degree = 2,
  max_kurtosis = 10,
  max_elongation = NULL,
  max_flatness = NULL,
  max_radial_cv = NULL,
  verbose = TRUE,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(verbose, type = "bool")

  qc <- QCLayouts(
    object,
    layout_name = layout_name,
    assay = assay,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    max_radial_cv = max_radial_cv,
    ...
  )

  keep_cells <- qc %>%
    dplyr::filter(.data$passed) %>%
    dplyr::pull(.data$component)

  if (length(keep_cells) == 0) {
    cli::cli_abort(
      c("x" = "No cells passed layout QC for {.val {layout_name}}.")
    )
  }

  n_removed <- nrow(qc) - length(keep_cells)
  if (verbose && check_global_verbosity()) {
    cli::cli_alert_info(
      "Filtered out {n_removed} of {nrow(qc)} cell{?s} failing layout QC for {.val {layout_name}}"
    )
  }

  return(subset(object, cells = keep_cells))
}
