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

#' @param layout_name A character string naming the layout to evaluate.
#' @param min_average_degree Minimum allowed average node degree (default: 2.5).
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis (default: 5).
#' @param max_elongation Optional maximum allowed elongation (default: \code{NULL},
#' not filtered on).
#' @param max_flatness Optional maximum allowed flatness (default: \code{NULL},
#' not filtered on).
#'
#' @rdname SummarizeLayoutQC
#' @method SummarizeLayoutQC CellGraph
#'
#' @export
#'
SummarizeLayoutQC.CellGraph <- function(
  object,
  layout_name,
  min_average_degree = 2.5,
  max_kurtosis = 5,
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
  qc <- .compute_layout_qc(slot(object, name = "cellgraph"), ly)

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

#' @rdname SummarizeLayoutQC
#' @method SummarizeLayoutQC CellGraphList
#'
#' @export
#'
SummarizeLayoutQC.CellGraphList <- function(
  object,
  layout_name,
  min_average_degree = 2.5,
  max_kurtosis = 5,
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
    SummarizeLayoutQC(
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

#' @rdname SummarizeLayoutQC
#' @method SummarizeLayoutQC PNAAssay
#'
#' @export
#'
SummarizeLayoutQC.PNAAssay <- function(
  object,
  layout_name,
  min_average_degree = 2.5,
  max_kurtosis = 5,
  max_elongation = NULL,
  max_flatness = NULL,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  res <- SummarizeLayoutQC(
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

#' @rdname SummarizeLayoutQC
#' @method SummarizeLayoutQC PNAAssay5
#' @docType methods
#' @export
#'
SummarizeLayoutQC.PNAAssay5 <- SummarizeLayoutQC.PNAAssay

#' @param assay Name of assay to evaluate layouts for. Defaults to the
#' \code{DefaultAssay(object)}.
#'
#' @rdname SummarizeLayoutQC
#' @method SummarizeLayoutQC Seurat
#'
#' @export
#'
SummarizeLayoutQC.Seurat <- function(
  object,
  layout_name,
  assay = NULL,
  min_average_degree = 2.5,
  max_kurtosis = 5,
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
    classes = c("PNAAssay", "PNAAssay5")
  )

  res <- SummarizeLayoutQC(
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
#' @param min_average_degree Minimum allowed average node degree (default: 2.5).
#' @param max_kurtosis Maximum allowed node-radius excess kurtosis (default: 5).
#' @param max_elongation Optional maximum allowed elongation (default: \code{NULL},
#' not filtered on).
#' @param max_flatness Optional maximum allowed flatness (default: \code{NULL},
#' not filtered on).
#' @param verbose Print informative messages (default: \code{TRUE}).
#'
#' @rdname FilterCellsByLayoutQC
#' @method FilterCellsByLayoutQC CellGraphList
#'
#' @export
#'
FilterCellsByLayoutQC.CellGraphList <- function(
  object,
  layout_name,
  min_average_degree = 2.5,
  max_kurtosis = 5,
  max_elongation = NULL,
  max_flatness = NULL,
  verbose = TRUE,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(verbose, type = "bool")

  qc <- SummarizeLayoutQC(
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

#' @rdname FilterCellsByLayoutQC
#' @method FilterCellsByLayoutQC PNAAssay
#'
#' @export
#'
FilterCellsByLayoutQC.PNAAssay <- function(
  object,
  layout_name,
  min_average_degree = 2.5,
  max_kurtosis = 5,
  max_elongation = NULL,
  max_flatness = NULL,
  verbose = TRUE,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(verbose, type = "bool")

  qc <- SummarizeLayoutQC(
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

#' @rdname FilterCellsByLayoutQC
#' @method FilterCellsByLayoutQC PNAAssay5
#' @docType methods
#' @export
#'
FilterCellsByLayoutQC.PNAAssay5 <- FilterCellsByLayoutQC.PNAAssay

#' @param assay Name of assay to evaluate layouts for. Defaults to the
#' \code{DefaultAssay(object)}.
#'
#' @rdname FilterCellsByLayoutQC
#' @method FilterCellsByLayoutQC Seurat
#'
#' @export
#'
FilterCellsByLayoutQC.Seurat <- function(
  object,
  layout_name,
  assay = NULL,
  min_average_degree = 2.5,
  max_kurtosis = 5,
  max_elongation = NULL,
  max_flatness = NULL,
  verbose = TRUE,
  ...
) {
  if (missing(layout_name)) {
    cli::cli_abort(c("x" = "{.arg layout_name} must be specified."))
  }
  assert_single_value(verbose, type = "bool")

  qc <- SummarizeLayoutQC(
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
