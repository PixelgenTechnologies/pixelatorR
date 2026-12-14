#' @include generics.R
NULL

#' Compute layout QC metrics for a graph and layout table
#'
#' Computes graph average degree, node-radius excess kurtosis, elongation,
#' and flatness for a single cell graph and its layout coordinates.
#'
#' @param graph An \code{igraph} or \code{tbl_graph} object.
#' @param layout A data frame or matrix with numeric coordinate columns
#' (\code{x}, \code{y}, and optionally \code{z}).
#'
#' @return A named list with elements \code{average_degree}, \code{kurtosis},
#' \code{elongation}, and \code{flatness}.
#'
#' @keywords internal
#' @noRd
#'
.compute_layout_qc <- function(graph, layout) {
  deg <- igraph::degree(graph)
  average_degree <- if (length(deg) == 0) NA_real_ else mean(deg)

  kurtosis <- NA_real_
  elongation <- NA_real_
  flatness <- NA_real_

  coord_cols <- intersect(c("x", "y", "z"), colnames(layout))
  if (length(coord_cols) >= 2L) {
    coords <- as.matrix(layout[, coord_cols, drop = FALSE])
    n <- nrow(coords)
    if (is.numeric(coords) && n >= 2L && all(is.finite(coords))) {
      centered <- scale(coords, center = TRUE, scale = FALSE)
      if (all(is.finite(centered))) {
        # Node-radius excess kurtosis
        if (n >= 4L) {
          radii <- sqrt(rowSums(centered^2))
          dev <- radii - mean(radii)
          m2 <- mean(dev^2)
          if (!is.na(m2) && m2 > 0) {
            kurtosis <- as.numeric((mean(dev^4) / (m2^2)) - 3)
          }
        }

        # Principal-axis elongation and flatness (scale- and rotation-invariant)
        extent <- max(abs(centered))
        if (extent > 0) {
          centered <- centered / extent
        }
        pca <- eigen(stats::cov(centered), symmetric = TRUE)
        lambda <- pmax(pca$values, 0)
        projected <- centered %*% pca$vectors

        ambiguous <- FALSE
        for (i in seq_len(length(lambda) - 1L)) {
          sc <- max(lambda[i], lambda[i + 1L])
          if (sc > .Machine$double.eps && abs(lambda[i] - lambda[i + 1L]) <= 1e-8 * sc) {
            ambiguous <- TRUE
            break
          }
        }

        if (!ambiguous) {
          axis_width <- sort(
            apply(projected, 2, function(x) {
              q <- stats::quantile(x, c(0.05, 0.95), names = FALSE)
              return(q[2] - q[1])
            }),
            decreasing = TRUE
          )
          if (axis_width[1] > .Machine$double.eps) {
            elongation <- as.numeric(1 - axis_width[2] / axis_width[1])
          }
          if (length(axis_width) >= 3L && axis_width[2] > .Machine$double.eps) {
            flatness <- as.numeric(1 - axis_width[3] / axis_width[2])
          }
        }
      }
    }
  }

  return(list(
    average_degree = average_degree,
    kurtosis = kurtosis,
    elongation = elongation,
    flatness = flatness
  ))
}

#' Warn when computed layouts fail quality control
#'
#' Counts the graphs whose \code{layout_name} layout fails the default QC
#' thresholds and emits one warning if any fail.
#'
#' @param cellgraphs A list of loaded \code{CellGraph} objects.
#' @param layout_name Name of the layout to check.
#'
#' @return \code{NULL}, invisibly.
#'
#' @keywords internal
#' @noRd
#'
.warn_failed_layout_qc <- function(cellgraphs, layout_name) {
  failed <- vapply(cellgraphs, function(cg) {
    !QCLayouts(cg, layout_name = layout_name)$passed
  }, logical(1))
  n_failed <- sum(failed)
  if (n_failed > 0) {
    cli::cli_warn(
      c(
        "{n_failed} of {length(failed)} cell{?s} failed layout QC for {.val {layout_name}}.",
        "i" = paste(
          "Use {.fn QCLayouts} to inspect the metrics and",
          "{.fn FilterCellsByLayout} to remove cells with failing layouts."
        )
      ),
      class = "pixelatorR_layout_qc_warning"
    )
  }
  return(invisible(NULL))
}

#' @param layout_name A character string naming the layout to evaluate.
#' @param min_average_degree Minimum allowed average node degree (default: 2).
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis (default: 10).
#' @param max_elongation Optional maximum allowed elongation (default: \code{NULL},
#' not filtered on).
#' @param max_flatness Optional maximum allowed flatness (default: \code{NULL},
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
  required_fields <- c("average_degree", "kurtosis", "elongation", "flatness")
  if (is.list(cached_qc) && all(required_fields %in% names(cached_qc))) {
    qc <- cached_qc
  } else {
    qc <- .compute_layout_qc(slot(object, name = "cellgraph"), ly)
  }

  coord_cols <- intersect(c("x", "y", "z"), colnames(ly))
  coords_valid <- length(coord_cols) >= 2L &&
    all(vapply(ly[, coord_cols, drop = FALSE], function(col) {
      is.numeric(col) && all(is.finite(col))
    }, logical(1)))

  passed <- coords_valid &&
    !is.na(qc$average_degree) &&
    qc$average_degree >= min_average_degree &&
    (is.na(qc$kurtosis) || qc$kurtosis <= max_kurtosis)
  if (!is.null(max_elongation)) {
    passed <- passed && (is.na(qc$elongation) || qc$elongation <= max_elongation)
  }
  if (!is.null(max_flatness)) {
    passed <- passed && (is.na(qc$flatness) || qc$flatness <= max_flatness)
  }

  res <- tibble::tibble(
    layout_name = layout_name,
    average_degree = qc$average_degree,
    kurtosis = qc$kurtosis,
    elongation = qc$elongation,
    flatness = qc$flatness,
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

  cellgraphs <- unclass(object)
  loaded_graphs <- cellgraphs[!vapply(cellgraphs, is.null, logical(1))]

  if (length(loaded_graphs) == 0) {
    empty_tbl <- tibble::tibble(
      component = character(),
      layout_name = character(),
      average_degree = numeric(),
      kurtosis = numeric(),
      elongation = numeric(),
      flatness = numeric(),
      passed = logical()
    )
    return(empty_tbl)
  }

  component_ids <- names(loaded_graphs)
  if (is.null(component_ids)) {
    component_ids <- as.character(seq_along(loaded_graphs))
  }

  res <- lapply(seq_along(loaded_graphs), function(i) {
    QCLayouts(
      loaded_graphs[[i]],
      layout_name = layout_name,
      min_average_degree = min_average_degree,
      max_kurtosis = max_kurtosis,
      max_elongation = max_elongation,
      max_flatness = max_flatness
    ) |>
      dplyr::mutate(component = component_ids[[i]], .before = 1)
  }) |>
    dplyr::bind_rows()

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
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  res <- QCLayouts(
    CreateCellGraphList(slot(object, name = "cellgraphs")),
    layout_name = layout_name,
    min_average_degree = min_average_degree,
    max_kurtosis = max_kurtosis,
    max_elongation = max_elongation,
    max_flatness = max_flatness,
    ...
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
    ...
  )

  failed_cells <- qc |>
    dplyr::filter(!.data$passed) |>
    dplyr::pull(.data$component)
  keep_cells <- setdiff(names(object), failed_cells)

  n_removed <- length(failed_cells)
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
    ...
  )

  failed_cells <- qc |>
    dplyr::filter(!.data$passed) |>
    dplyr::pull(.data$component)
  keep_cells <- setdiff(colnames(object), failed_cells)

  if (length(keep_cells) == 0) {
    cli::cli_abort(
      c("x" = "No cells passed layout QC for {.val {layout_name}}.")
    )
  }

  n_removed <- length(failed_cells)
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
    ...
  )

  failed_cells <- qc |>
    dplyr::filter(!.data$passed) |>
    dplyr::pull(.data$component)
  keep_cells <- setdiff(colnames(object), failed_cells)

  if (length(keep_cells) == 0) {
    cli::cli_abort(
      c("x" = "No cells passed layout QC for {.val {layout_name}}.")
    )
  }

  n_removed <- length(failed_cells)
  if (verbose && check_global_verbosity()) {
    cli::cli_alert_info(
      "Filtered out {n_removed} of {nrow(qc)} cell{?s} failing layout QC for {.val {layout_name}}"
    )
  }

  return(subset(object, cells = keep_cells))
}
