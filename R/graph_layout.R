#' @include generics.R
NULL

#' Compute graph layouts
#'
#' Computes graph layouts for component graphs.
#'
#' Note that the "spectral" layout method is not supported for MPX graphs.
#' Use another \code{layout_method} for MPX data.
#'
#' @param layout_method The method for calculating the graph layout:
#' spectral layout ("spectral"; see \code{\link{layout_with_spectral}}),
#' coarsened Pivot MDS ("cpmds"), Pivot MDS ("pmds"), or weighted Pivot MDS
#' ("wpmds"). The default is "spectral".
#' @param dim An integer specifying the dimensions of the layout (2 or 3). Note that
#' for "cpmds", "pmds" and "wpmds", the x and y coordinates will be identical regardless if
#' dim is set to 2 or 3.
#' @param normalize_layout Logical specifying whether the coordinate system
#' should be centered at origo and the coordinates scaled such that their median
#' length (euclidean norm) is 1.
#' @param pivots Used for Pivot MDS layout algorithms.
#' See \code{?layout_with_pmds} for details
#' @param project_on_unit_sphere Should the resulting layout be projected onto
#'  a unit sphere?
#' @param seed Set seed for reproducibility
#' @param custom_layout_function A custom function for layout computation. The
#' function should take a \code{tbl_graph} object and a \code{dim} value as
#' input and return a matrix of dimensions NxD, where N is the number of nodes
#' and D is equal to \code{dim}. If the matrix has row names, they are used to
#' match the coordinates to the graph nodes; otherwise the rows are assumed to
#' follow the graph node order. Note that this will override the
#' \code{layout_method}.
#' @param custom_layout_function_args A list of arguments passed to \code{custom_layout_function}.
#' The \code{dim} is automatically passed to \code{custom_layout_function} and should not be
#' included in \code{custom_layout_function_args}.
#'
#' @rdname ComputeLayout
#' @method ComputeLayout tbl_graph
#'
#' @seealso [center_layout_coordinates()] for centering layout coordinates,
#' [normalize_layout_coordinates()] for normalizing layout coordinates and
#' [project_layout_coordinates_on_unit_sphere()] for projecting layout coordinates onto a unit sphere.
#'
#' @examples
#' library(pixelatorR)
#' library(dplyr)
#'
#' pxl_file <- minimal_pna_pxl_file()
#'
#' # Load example data
#' seur <- ReadPNA_Seurat(pxl_file)
#'
#' # Load 1 cellgraph
#' seur <- LoadCellGraphs(seur,
#'   cells = colnames(seur)[4],
#'   force = TRUE
#' )
#'
#' # Get CellGraph
#' cg <- CellGraphs(seur)[[colnames(seur)[4]]]
#'
#' # Get tbl_graph object
#' tbl_graph <- slot(cg, name = "cellgraph")
#'
#' # Compute layout for a tbl_graph
#' layout <- ComputeLayout(tbl_graph, layout_method = "cpmds")
#'
#' # Visualize
#' plotly::plot_ly(
#'   data = layout, x = ~x, y = ~y, z = ~z,
#'   type = "scatter3d", mode = "markers", marker = list(size = 2)
#' )
#'
#' @export
#'
ComputeLayout.tbl_graph <- function(
  object,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  ...
) {
  # Validate input parameters
  assert_single_value(dim, type = "numeric")
  assert_single_value(normalize_layout, type = "bool")
  assert_single_value(seed, type = "integer")

  if (project_on_unit_sphere && dim == 2) {
    cli::cli_abort(
      c(
        "i" = "Projecting onto a unit sphere is only possible for 3D layouts",
        "x" = "Change {.var dim} or set {.var project_on_unit_sphere=FALSE}"
      )
    )
  }
  if (project_on_unit_sphere && normalize_layout) {
    cli::cli_abort(
      c("x" = "Only one of {.var project_on_unit_sphere} or {.var normalize_layout} can be set to TRUE")
    )
  }

  # Set seed
  set.seed(seed)

  # validate and use custom layout function if available
  if (!is.null(custom_layout_function)) {
    .validate_custom_layout_function(custom_layout_function, custom_layout_function_args, dim)
    layout_function <- custom_layout_function
    layout_method <- "custom"

    # Try custom layout function on tbl_graph
    layout <- try({
      do.call(custom_layout_function, c(list(g = object), custom_layout_function_args))
    })
    if (inherits(layout, what = "try-error")) {
      cli::cli_abort(
        c("x" = "{.var custom_layout_function} failed to compute layout")
      )
    }

    .validate_custom_layout_function_results(layout, dim, n_nodes = length(object))

    # Custom layout functions return a matrix. Order its rows by node name when
    # the matrix provides them, then convert it to the same coordinate table
    # that the built-in layout methods return.
    if (!is.null(rownames(layout))) {
      layout <- .align_matrix_rows(
        layout,
        node_names = .cg_node_names(object),
        arg = "custom_layout_function"
      )
    }
    layout <- layout |>
      as_tibble(.name_repair = function(x) c("x", "y", "z")[seq_len(dim)])
  } else {
    # Check and select a layout method
    layout_method <- match.arg(layout_method, choices = c("spectral", "cpmds", "pmds", "wpmds"))

    if (layout_method == "spectral") {
      if (.is_mpx_graph(object)) {
        cli::cli_abort(
          c(
            "x" = "The {.str spectral} layout method is not supported for MPX graphs.",
            "i" = paste(
              "Pick another layout method with {.var layout_method},",
              "such as {.str cpmds}, {.str wpmds} or {.str pmds}."
            )
          )
        )
      }
      layout <- layout_with_spectral(object, dim = dim, ...)
    } else {
      layout_function <-
        switch(layout_method,
          "cpmds" = layout_with_coarsened_pmds,
          "wpmds" = layout_with_weighted_pmds,
          "pmds" = {
            # Abort if pmds is selected and graphlayouts isn't installed
            expect_graphlayouts()
            graphlayouts::layout_with_pmds
          }
        )

      layout <- object |>
        layout_function(dim = dim, pivots = pivots, ...)
    }

    # Built-in layout methods return an N x dim matrix; convert directly to the
    # coordinate tibble. Avoid materializing all vertex attributes only to drop
    # them again (previously bind_cols(object %N>% as_tibble()) + select()).
    layout <- layout |>
      as_tibble(.name_repair = function(x) c("x", "y", "z")[seq_len(dim)])
  }

  # Project to unit sphere
  if (project_on_unit_sphere) {
    layout <- project_layout_coordinates_on_unit_sphere(layout)
  }

  # Normalize layout
  if (normalize_layout) {
    layout <- normalize_layout_coordinates(layout)
  }

  return(layout)
}

#' Check if a graph was created from MPX data
#'
#' Uses the \code{assay_type} attribute when available. Graphs without it are
#' treated as MPX if they are not bipartite (MPX projections) or if their
#' \code{node_type} node attribute contains MPX node types ("A" or "B").
#'
#' @param g A \code{tbl_graph} or \code{igraph} object
#'
#' @return A logical value
#'
#' @noRd
.is_mpx_graph <- function(g) {
  assay_type <- attr(g, "assay_type")
  if (!is.null(assay_type)) {
    return(identical(assay_type, "MPX"))
  }
  graph_type <- attr(g, "type")
  if (!is.null(graph_type) && graph_type %in% c("Anode", "linegraph")) {
    return(TRUE)
  }
  node_types <- igraph::vertex_attr(g, "node_type")
  !is.null(node_types) && any(node_types %in% c("A", "B"))
}

#' @param layout_name The name of the computed layout. If this name is not given,
#' the \code{layout_method} will be used as the name. If \code{dim = 3}, a suffix
#' of "_3d" will be added to the layout name. This behavior is ignored if \code{layout_name}
#' is provided.
#'
#' @rdname ComputeLayout
#' @method ComputeLayout CellGraph
#'
#' @examples
#'
#' # Compute layout for a CellGraph
#' cg <- ComputeLayout(cg, layout_method = "cpmds")
#'
#' @export
#'
ComputeLayout.CellGraph <- function(
  object,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  layout_name = NULL,
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  ...
) {
  layout_name <- .resolve_layout_name(
    layout_method = layout_method,
    layout_name = layout_name,
    dim = dim,
    custom_layout_function = custom_layout_function
  )

  layout <-
    ComputeLayout(
      slot(object, name = "cellgraph"),
      layout_method = layout_method,
      dim = dim,
      normalize_layout = normalize_layout,
      project_on_unit_sphere = project_on_unit_sphere,
      pivots = pivots,
      seed = seed,
      custom_layout_function = custom_layout_function,
      custom_layout_function_args = custom_layout_function_args,
      ...
    )
  if (is.null(slot(object, name = "layout"))) {
    slot(object, name = "layout") <- list()
  }

  # Add layout to CellGraph layout slot, aligned to graph node names
  layout_qc <- attr(layout, "layout_qc")
  aligned <- .align_layout(
    layout,
    node_names = .cg_node_names(slot(object, name = "cellgraph")),
    layout_name = layout_name
  )
  if (!is.null(layout_qc)) {
    attr(aligned, "layout_qc") <- layout_qc
  }
  slot(object, name = "layout")[[layout_name]] <- aligned

  return(object)
}

#' @param cl An integer to indicate number of child-processes (integer values are ignored
#' on Windows) for parallel evaluations, or a PSOCK cluster from
#' \code{parallel::makeCluster()}. See Details on performance in the documentation
#' for \code{pbapply}. The default is NULL, which means that no parallelization
#' is used. For PSOCK clusters, only \code{tbl_graph} objects are sent to workers
#' (not full \code{CellGraph} objects), and work is chunked into a small number of
#' batches to reduce serialization overhead.
#' @param verbose Print messages
#'
#' @rdname ComputeLayout
#' @method ComputeLayout CellGraphList
#'
#' @examples
#'
#' # Compute layouts for all loaded graphs in a CellGraphList
#' cgl <- ComputeLayout(CellGraphs(seur), layout_method = "cpmds")
#'
#' @export
#'
ComputeLayout.CellGraphList <- function(
  object,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  layout_name = NULL,
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  verbose = TRUE,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  cl = NULL,
  ...
) {
  cellgraphs <- unclass(object)
  loaded_graphs <- !vapply(cellgraphs, is.null, logical(1))

  if (sum(loaded_graphs) == 0) {
    if (verbose && check_global_verbosity()) {
      cli_alert_info("No CellGraph objects in {.cls CellGraphList}. Returning unmodified object.")
    }
    return(object)
  }

  if (verbose && check_global_verbosity()) {
    cli_alert_info("Computing layouts for {sum(loaded_graphs)} graph{?s}")
  }

  # Unloaded graphs are kept as NULL placeholders so the names are preserved
  cellgraphs[loaded_graphs] <- .compute_layout_on_cellgraphs(
    cellgraphs = cellgraphs[loaded_graphs],
    layout_method = layout_method,
    layout_name = layout_name,
    dim = dim,
    normalize_layout = normalize_layout,
    project_on_unit_sphere = project_on_unit_sphere,
    pivots = pivots,
    seed = seed,
    custom_layout_function = custom_layout_function,
    custom_layout_function_args = custom_layout_function_args,
    cl = cl,
    ...
  )

  return(CreateCellGraphList(cellgraphs))
}

#' @rdname ComputeLayout
#' @method ComputeLayout MPXAssay
#'
#' @export
#'
ComputeLayout.MPXAssay <- function(
  object,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  layout_name = NULL,
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  verbose = TRUE,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  cl = NULL,
  ...
) {
  # Check cellgraphs
  cellgraphs <- slot(object, name = "cellgraphs")
  loaded_graphs <- !sapply(cellgraphs, is.null)

  if (sum(loaded_graphs) == 0) {
    if (verbose && check_global_verbosity()) {
      cli_alert_info("No 'cellgraphs' loaded. Returning unmodified object.")
    }
    return(object)
  }

  # Only keep loaded graphs
  cellgraphs_loaded <- cellgraphs[loaded_graphs]

  if (verbose && check_global_verbosity()) {
    cli_alert_info("Computing layouts for {length(cellgraphs_loaded)} graphs")
  }

  cellgraphs_loaded <- .compute_layout_on_cellgraphs(
    cellgraphs = cellgraphs_loaded,
    layout_method = layout_method,
    layout_name = layout_name,
    dim = dim,
    normalize_layout = normalize_layout,
    project_on_unit_sphere = project_on_unit_sphere,
    pivots = pivots,
    seed = seed,
    custom_layout_function = custom_layout_function,
    custom_layout_function_args = custom_layout_function_args,
    cl = cl,
    ...
  )

  slot(object, name = "cellgraphs")[names(cellgraphs_loaded)] <- cellgraphs_loaded

  return(object)
}

#' @rdname ComputeLayout
#' @method ComputeLayout CellGraphAssay
#' @docType methods
#' @export
#'
ComputeLayout.CellGraphAssay <- ComputeLayout.MPXAssay

#' @rdname ComputeLayout
#' @method ComputeLayout CellGraphAssay5
#' @docType methods
#' @export
#'
ComputeLayout.CellGraphAssay5 <- ComputeLayout.MPXAssay

#' @rdname ComputeLayout
#' @method ComputeLayout PNAAssay
#'
#' @examples
#'
#' # Compute layout for a PNAAssay
#' cg_assay <- ComputeLayout(seur[["PNA"]], layout_method = "cpmds")
#'
#' @export
#'
ComputeLayout.PNAAssay <- function(
  object,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  layout_name = NULL,
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  verbose = TRUE,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  cl = NULL,
  ...
) {
  # Check cellgraphs
  cellgraphs <- slot(object, name = "cellgraphs")
  loaded_graphs <- !sapply(cellgraphs, is.null)

  if (sum(loaded_graphs) == 0) {
    if (verbose && check_global_verbosity()) {
      cli_alert_info("No 'cellgraphs' loaded. Returning unmodified object.")
    }
    return(object)
  }

  # Only keep loaded graphs
  cellgraphs_loaded <- cellgraphs[loaded_graphs]

  if (verbose && check_global_verbosity()) {
    cli_alert_info("Computing layouts for {length(cellgraphs_loaded)} graphs")
  }

  cellgraphs_loaded <- .compute_layout_on_cellgraphs(
    cellgraphs = cellgraphs_loaded,
    layout_method = layout_method,
    layout_name = layout_name,
    dim = dim,
    normalize_layout = normalize_layout,
    project_on_unit_sphere = project_on_unit_sphere,
    pivots = pivots,
    seed = seed,
    custom_layout_function = custom_layout_function,
    custom_layout_function_args = custom_layout_function_args,
    cl = cl,
    ...
  )

  slot(object, name = "cellgraphs")[names(cellgraphs_loaded)] <- cellgraphs_loaded

  return(object)
}

#' @rdname ComputeLayout
#' @method ComputeLayout PNAAssay5
#' @docType methods
#' @export
#'
ComputeLayout.PNAAssay5 <- ComputeLayout.PNAAssay


#' @param assay Name of assay to compute layouts for
#' @rdname ComputeLayout
#' @method ComputeLayout Seurat
#'
#' @examples
#' # Seurat method
#' seur <- ComputeLayout(seur)
#'
#' # Use cell_plot() to visualize the layout
#' \dontrun{
#' Plot3DGraph(seur, cell_id = colnames(seur)[4], layout_method = "spectral_3d")
#' }
#'
#' @export
#'
ComputeLayout.Seurat <- function(
  object,
  assay = NULL,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  layout_name = NULL,
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  verbose = TRUE,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  cl = NULL,
  ...
) {
  # Use default assay if assay = NULL
  assay <- assay %||% DefaultAssay(object)

  pixel_assay <- object[[assay]]
  assert_class(
    pixel_assay,
    classes = c("CellGraphAssay", "CellGraphAssay5", "PNAAssay", "PNAAssay5")
  )

  # Check cellgraphs
  cellgraphs <- slot(pixel_assay, name = "cellgraphs")
  loaded_graphs <- !sapply(cellgraphs, is.null)

  if (sum(loaded_graphs) == 0) {
    if (verbose && check_global_verbosity()) {
      cli_alert_info("No 'cellgraphs' loaded in 'Seurat' object. Returning unmodified 'Seurat' object.")
    }
    return(object)
  }

  pixel_assay <-
    ComputeLayout(
      pixel_assay,
      layout_method = layout_method,
      layout_name = layout_name,
      dim = dim,
      normalize_layout = normalize_layout,
      project_on_unit_sphere = project_on_unit_sphere,
      pivots = pivots,
      seed = seed,
      verbose = verbose,
      custom_layout_function = custom_layout_function,
      custom_layout_function_args = custom_layout_function_args,
      cl = cl,
      ...
    )

  object[[assay]] <- pixel_assay
  return(object)
}

#' Resolve the layout slot name used when storing computed coordinates
#'
#' @param layout_method Layout method name or vector of choices
#' @param layout_name Optional explicit layout name
#' @param dim Layout dimensions
#' @param custom_layout_function Optional custom layout function
#'
#' @return A single layout name string
#'
#' @noRd
.resolve_layout_name <- function(
  layout_method,
  layout_name,
  dim,
  custom_layout_function
) {
  if (is.null(custom_layout_function) && is.null(layout_name)) {
    layout_name <- match.arg(layout_method, choices = c("spectral", "cpmds", "pmds", "wpmds"))
    if (dim == 3) {
      layout_name <- paste0(layout_name, "_3d")
    }
  }
  if (!is.null(custom_layout_function) && is.null(layout_name)) {
    layout_name <- "custom"
  }
  assert_single_value(layout_name, type = "string", allow_null = TRUE)
  return(layout_name)
}

#' Top-level worker: compute layout coordinates for one tbl_graph
#'
#' Defined at package top level so PSOCK workers do not serialize the caller's
#' enclosing frame (which may contain a full assay / CellGraphList).
#'
#' @param g A \code{tbl_graph} object
#' @param worker_args A list of ComputeLayout.tbl_graph arguments (excluding
#'   \code{object}), with additional arguments under \code{$dots}
#'
#' @return A coordinate \code{tbl_df}
#'
#' @noRd
.compute_layout_tbl_graph_worker <- function(g, worker_args) {
  do.call(
    ComputeLayout.tbl_graph,
    c(
      list(object = g),
      worker_args[c(
        "layout_method",
        "dim",
        "normalize_layout",
        "project_on_unit_sphere",
        "pivots",
        "seed",
        "custom_layout_function",
        "custom_layout_function_args"
      )],
      worker_args$dots
    )
  )
}

#' Top-level worker: compute layouts for a chunk of tbl_graphs
#'
#' @param gs A list of \code{tbl_graph} objects
#' @param worker_args Passed to \code{.compute_layout_tbl_graph_worker}
#'
#' @return A list of coordinate \code{tbl_df}s
#'
#' @noRd
.compute_layout_tbl_graph_chunk_worker <- function(gs, worker_args) {
  lapply(gs, .compute_layout_tbl_graph_worker, worker_args = worker_args)
}

#' Compute layouts for loaded CellGraph objects with optional parallelization
#'
#' Sends only \code{tbl_graph} objects to workers and re-attaches layouts (and
#' any \code{layout_qc} attribute) on the main process. PSOCK clusters use a
#' small number of balanced chunks to limit serialization overhead.
#'
#' @param cellgraphs A named list of loaded \code{CellGraph} objects
#' @inheritParams ComputeLayout
#'
#' @return The updated list of \code{CellGraph} objects
#'
#' @noRd
.compute_layout_on_cellgraphs <- function(
  cellgraphs,
  layout_method = c("spectral", "cpmds", "pmds", "wpmds"),
  layout_name = NULL,
  dim = 3,
  normalize_layout = FALSE,
  project_on_unit_sphere = FALSE,
  pivots = 100,
  seed = 123,
  custom_layout_function = NULL,
  custom_layout_function_args = NULL,
  cl = NULL,
  ...
) {
  layout_name <- .resolve_layout_name(
    layout_method = layout_method,
    layout_name = layout_name,
    dim = dim,
    custom_layout_function = custom_layout_function
  )

  tbl_graphs <- lapply(cellgraphs, function(cg) slot(cg, "cellgraph"))
  worker_args <- list(
    layout_method = layout_method,
    dim = dim,
    normalize_layout = normalize_layout,
    project_on_unit_sphere = project_on_unit_sphere,
    pivots = pivots,
    seed = seed,
    custom_layout_function = custom_layout_function,
    custom_layout_function_args = custom_layout_function_args,
    dots = list(...)
  )

  layouts <- .compute_layout_tbl_graphs(
    tbl_graphs = tbl_graphs,
    worker_args = worker_args,
    cl = cl
  )

  for (i in seq_along(cellgraphs)) {
    cg <- cellgraphs[[i]]
    layout <- layouts[[i]]
    layout_qc <- attr(layout, "layout_qc")
    if (is.null(slot(cg, name = "layout"))) {
      slot(cg, name = "layout") <- list()
    }
    aligned <- .align_layout(
      layout,
      node_names = .cg_node_names(slot(cg, name = "cellgraph")),
      layout_name = layout_name
    )
    if (!is.null(layout_qc)) {
      attr(aligned, "layout_qc") <- layout_qc
    }
    slot(cg, name = "layout")[[layout_name]] <- aligned
    cellgraphs[[i]] <- cg
  }

  return(cellgraphs)
}

#' Dispatch layout computation over tbl_graphs, chunking for PSOCK clusters
#'
#' @param tbl_graphs A list of \code{tbl_graph} objects
#' @param worker_args Argument list for layout workers
#' @param cl Parallel backend passed to \code{pbapply} / \code{parallel}
#'
#' @return A list of layout tibbles
#'
#' @noRd
.compute_layout_tbl_graphs <- function(tbl_graphs, worker_args, cl = NULL) {
  n <- length(tbl_graphs)
  if (n == 0L) {
    return(list())
  }

  if (inherits(cl, "cluster")) {
    n_chunks <- min(n, max(length(cl), 2L * length(cl)))
    chunk_ids <- split(
      seq_len(n),
      sort(rep_len(seq_len(n_chunks), n))
    )
    chunks <- lapply(chunk_ids, function(idx) tbl_graphs[idx])
    chunk_layouts <- pblapply(
      chunks,
      FUN = .compute_layout_tbl_graph_chunk_worker,
      worker_args = worker_args,
      cl = cl
    )
    return(unlist(chunk_layouts, recursive = FALSE, use.names = FALSE))
  }

  return(
    pblapply(
      tbl_graphs,
      FUN = .compute_layout_tbl_graph_worker,
      worker_args = worker_args,
      cl = cl
    )
  )
}

#' Validate a custom layout function
#'
#' @import rlang
#'
#' @noRd
#'
.validate_custom_layout_function <- function(
  custom_layout_function,
  custom_layout_function_args,
  dim,
  call = caller_env()
) {
  # Make sure that a function is provided
  assert_function(custom_layout_function, call = call)

  # Make sure that the custom_layout_function_args is a list
  if (!is.null(custom_layout_function_args)) {
    if (!inherits(custom_layout_function_args, what = "list")) {
      cli::cli_abort(
        c("x" = "{.var custom_layout_function_args} should be a list with function arguments"),
        call = call
      )
    }
  }
}

#' Validate the results from a custom_layout_function
#'
#' @noRd
#'
.validate_custom_layout_function_results <- function(
  layout,
  dim,
  n_nodes,
  call = caller_env()
) {
  # Validate results
  if (!inherits(layout, what = "matrix")) {
    cli::cli_abort(
      c("x" = "Expected a {.cls matrix} from 'custom_layout_function', but got a {.cls {class(layout)[1]}}"),
      call = call
    )
  }
  if (ncol(layout) != dim) {
    cli::cli_abort(
      c("x" = "Expected {dim} columns in the output from 'custom_layout_function', but got {ncol(layout)}"),
      call = call
    )
  }
  if (nrow(layout) != n_nodes) {
    cli::cli_abort(
      c(
        "x" = "Invalid number of rows returned by 'custom_layout_function'. ",
        " " = "The number of rows in the layout should match the number of ",
        " " = "nodes in the graph ({.val {n_nodes}})"
      ),
      call = call
    )
  }
}


#' Layout Coordinates Utility Functions
#'
#' Utility function used to manipulate layout coordinates.
#' These functions always returns a \code{tbl_df} object.
#'
#' @section Center Layout Coordinates:
#' Centers each axis of the layout coordinates around their means.
#'
#' @param layout A matrix-like object with layout coordinates
#' @param as_df Logical indicating whether the output should be a \code{tbl_df} object
#'
#' @name layout coordinates utils
#' @rdname layout_coordinates_utils
#'
#' @return A \code{tbl_df} object with adjusted layout coordinates
#'
#' @examples
#' library(dplyr)
#' library(tibble)
#'
#' # Generate random points that are offset to (100, 100, 100)
#' xyz <- matrix(rnorm(600, mean = 100, sd = 20),
#'   ncol = 3,
#'   dimnames = list(NULL, c("x", "y", "z"))
#' ) |>
#'   as_tibble()
#'
#' # Visualize random points
#' plotly::plot_ly(
#'   data = xyz, x = ~x, y = ~y, z = ~z,
#'   type = "scatter3d", mode = "markers"
#' )
#'
#' # Center points at (0, 0, 0)
#' xyz_centered <- center_layout_coordinates(xyz)
#' apply(xyz_centered, 2, mean)
#' plotly::plot_ly(
#'   data = xyz_centered, x = ~x, y = ~y,
#'   z = ~z, type = "scatter3d", mode = "markers"
#' )
#'
#' # Normalize points to have a median radius of 1
#' xyz_normalized <- normalize_layout_coordinates(xyz_centered)
#' radii <- sqrt(rowSums(xyz_normalized^2))
#' median(radii)
#' plotly::plot_ly(
#'   data = xyz_normalized, x = ~x, y = ~y,
#'   z = ~z, type = "scatter3d", mode = "markers"
#' )
#'
#' # Project points on unit sphere
#' xyz_projected <- project_layout_coordinates_on_unit_sphere(xyz_normalized)
#' radii <- sqrt(rowSums(xyz_projected^2))
#' all(near(radii, y = rep(1, length(radii)), tol = 1e-12))
#' plotly::plot_ly(
#'   data = xyz_projected, x = ~x, y = ~y,
#'   z = ~z, type = "scatter3d", mode = "markers"
#' )
#'
#' @export
#'
center_layout_coordinates <- function(
  layout,
  as_df = TRUE
) {
  assert_non_empty_object(layout, classes = c("matrix", "data.frame"))
  assert_single_value(as_df, type = "bool")
  if (!(ncol(layout) %in% c(2, 3))) {
    cli::cli_abort(
      c(
        "i" = "The layout must have 2 or 3 columns",
        "x" = "You've provided a layout with {.val {ncol(layout)}} columns"
      )
    )
  }

  # Force rename columns to x, y, z
  colnames(layout) <- c("x", "y", "z")[seq_len(ncol(layout))]

  # Center layout coordinates
  layout <- scale(layout, center = TRUE, scale = FALSE)

  if (inherits(layout, what = "matrix") && as_df) {
    layout <- as_tibble(layout)
  }

  return(layout)
}


#' @section Normalize Layout Coordinates:
#' Centers each axis of the layout coordinates around the mean and
#' adjusts each point coordinate such that their median length
#' (euclidean norm) is 1.
#'
#' @param layout A matrix-like object with layout coordinates
#'
#' @rdname layout_coordinates_utils
#'
#' @export
#'
normalize_layout_coordinates <- function(
  layout,
  as_df = TRUE
) {
  assert_non_empty_object(layout, classes = c("matrix", "data.frame"))
  assert_single_value(as_df, type = "bool")
  if (!(ncol(layout) %in% c(2, 3))) {
    cli::cli_abort(
      c(
        "i" = "The layout must have 2 or 3 columns",
        "x" = "You've provided a layout with {.val {ncol(layout)}} columns"
      )
    )
  }

  layout <- center_layout_coordinates(layout, as_df = as_df)

  radii <- sqrt(rowSums(layout^2))

  # nolint start
  median_radius <- median(radii)
  # Divide each coordinate by the median radius to normalize the layout
  layout <- sweep(layout, 1, median_radius, FUN = "/")
  # nolint end

  if (as_df) {
    layout <- as_tibble(layout)
  }

  return(layout)
}


#' @section Project Layout Coordinates on a Unit Sphere:
#' Centers each axis of the layout coordinates around the mean and
#' adjusts each coordinate such that their lengths (euclidean norm)
#' are 1. This function only accepts layouts with 3 dimensions.
#'
#' @param layout A matrix-like object with layout coordinates
#'
#' @rdname layout_coordinates_utils
#'
#' @export
#'
project_layout_coordinates_on_unit_sphere <- function(
  layout
) {
  assert_non_empty_object(layout, classes = c("matrix", "data.frame"))
  if (ncol(layout) != 3) {
    cli::cli_abort(
      c(
        "i" = "The layout must have 3 columns",
        "x" = "You've provided a layout with {.val {ncol(layout)}} columns"
      )
    )
  }

  layout <- center_layout_coordinates(layout)

  radii <- layout |>
    mutate(across(contains(c("x", "y", "z")), ~ .x^2)) |>
    rowSums()
  radii <- sqrt(radii)
  layout <- layout |>
    mutate(across(contains(c("x", "y", "z")), ~ .x / radii))

  return(layout)
}
