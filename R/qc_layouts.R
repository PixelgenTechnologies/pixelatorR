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
#' Computes graph average degree and node-radius excess kurtosis for a single
#' cell graph and its layout coordinates.
#'
#' @param graph An \code{igraph} or \code{tbl_graph} object.
#' @param layout A data frame or matrix with layout coordinates.
#'
#' @return A named list with elements \code{average_degree} and
#' \code{kurtosis}.
#'
#' @keywords internal
#' @noRd
#'
.compute_layout_qc <- function(graph, layout) {
  qc <- list(
    average_degree = .compute_average_degree(graph),
    kurtosis = .compute_radii_kurtosis(layout)
  )
  return(qc)
}

#' Evaluate whether layout QC metrics pass thresholds
#'
#' Checks whether \code{average_degree} and \code{kurtosis} satisfy the
#' configured QC thresholds.
#'
#' @param average_degree Numeric vector of average node degrees.
#' @param kurtosis Numeric vector of node-radius excess kurtosis values.
#' @param min_average_degree Minimum allowed average node degree.
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis.
#'
#' @return A logical vector indicating whether each layout passes QC.
#'
#' @keywords internal
#' @noRd
#'
.evaluate_layout_qc <- function(
  average_degree,
  kurtosis,
  min_average_degree = 2,
  max_kurtosis = 10
) {
  passed <- !is.na(average_degree) &
    !is.na(kurtosis) &
    average_degree >= min_average_degree &
    kurtosis <= max_kurtosis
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
#' @param call Caller environment for error reporting.
#'
#' @return A \code{tbl_df} with columns \code{component}, \code{layout_name},
#' \code{average_degree}, \code{kurtosis}, and \code{passed}.
#'
#' @keywords internal
#' @noRd
#'
.qc_cellgraph_list <- function(
  cellgraphs,
  layout_name,
  min_average_degree = 2,
  max_kurtosis = 10,
  call = caller_env()
) {
  assert_single_value(layout_name, type = "string", call = call)
  assert_single_value(min_average_degree, type = "numeric", call = call)
  assert_single_value(max_kurtosis, type = "numeric", call = call)

  loaded <- !vapply(cellgraphs, is.null, logical(1))
  loaded_graphs <- cellgraphs[loaded]

  if (length(loaded_graphs) == 0) {
    empty_tbl <- tibble::tibble(
      component = character(),
      layout_name = character(),
      average_degree = numeric(),
      kurtosis = numeric(),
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
      max_kurtosis = max_kurtosis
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
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(layout_name, type = "string")
  assert_single_value(min_average_degree, type = "numeric")
  assert_single_value(max_kurtosis, type = "numeric")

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
  if (
    is.list(cached_qc) &&
      all(c("average_degree", "kurtosis") %in% names(cached_qc))
  ) {
    qc <- cached_qc
  } else {
    qc <- .compute_layout_qc(slot(object, name = "cellgraph"), ly)
  }

  passed <- .evaluate_layout_qc(
    average_degree = qc$average_degree,
    kurtosis = qc$kurtosis,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis
  )

  res <- tibble::tibble(
    layout_name = layout_name,
    average_degree = qc$average_degree,
    kurtosis = qc$kurtosis,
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
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  res <- .qc_cellgraph_list(
    cellgraphs = unclass(object),
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis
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
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  res <- .qc_cellgraph_list(
    cellgraphs = slot(object, name = "cellgraphs"),
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis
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
    ...
  )
  return(res)
}

#' @param layout_name A character string naming the layout to evaluate.
#' @param min_average_degree Minimum allowed average node degree (default: 2).
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis (default: 10).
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
