# Component ids and marker names are read from the PXL file. Plot2DGraph
# pastes both into glue() and then hands that string to cli, which
# evaluates brace expressions. These tests fail while that happens:
# the braced expression must not create a file, and the alert or error
# must still show the identifier as text.

craft_mpx_pxl <- function(component_id = NULL, marker_name = NULL) {
  from_component <- "RCVCMP0000217"
  from_marker <- "CD62P"
  work <- tempfile("pxl-craft-")
  dir.create(work)
  utils::unzip(pixelatorR::minimal_mpx_pxl_file(), exdir = work)

  h5 <- hdf5r::H5File$new(file.path(work, "adata.h5ad"), mode = "r+")
  dtype <- hdf5r::H5T_STRING$new(size = Inf)
  invisible(dtype$set_cset("UTF-8"))

  if (!is.null(component_id)) {
    component <- h5[["obs"]][["component"]]$read()
    component[component == from_component] <- component_id
    h5[["obs"]]$link_delete("component")
    h5[["obs"]]$create_dataset("component", robj = component, dtype = dtype)
  }

  if (!is.null(marker_name)) {
    marker <- h5[["var"]][["marker"]]$read()
    stopifnot(from_marker %in% marker)
    marker[marker == from_marker] <- marker_name
    h5[["var"]]$link_delete("marker")
    h5[["var"]]$create_dataset("marker", robj = marker, dtype = dtype)
  }

  h5$close_all()

  if (!is.null(component_id)) {
    edgelist_path <- file.path(work, "edgelist.parquet")
    edgelist <- arrow::read_parquet(edgelist_path)
    edgelist$component <- ifelse(
      as.character(edgelist$component) == from_component,
      component_id,
      as.character(edgelist$component)
    )
    arrow::write_parquet(edgelist, edgelist_path)
  }

  pxl <- tempfile(fileext = ".pxl")
  owd <- getwd()
  setwd(work)
  on.exit(setwd(owd), add = TRUE)
  utils::zip(pxl, files = list.files("."), flags = "-q")
  pxl
}

# Braced R expression. The plot must treat this string as data.
injection_id <- function(sentinel) {
  stopifnot(!grepl("'", sentinel, fixed = TRUE))
  sprintf("{writeLines('x', '%s')}", sentinel)
}

plot_messages <- function(expr) {
  texts <- character()
  expr <- substitute(expr)
  tryCatch(
    withCallingHandlers(
      lifecycle::expect_deprecated(eval(expr, envir = parent.frame())),
      cliMessage = function(cnd) {
        texts <<- c(texts, conditionMessage(cnd))
      }
    ),
    error = function(cnd) {
      texts <<- c(texts, conditionMessage(cnd))
      invisible(NULL)
    }
  )
  texts
}

expect_identifier_is_data <- function(sentinel, texts) {
  expect_false(file.exists(sentinel))
  expect_true(any(grepl(sentinel, texts, fixed = TRUE)))
}

options(Seurat.object.assay.version = "v3")
options(cli.width = 400)

test_that("Plot2DGraph does not evaluate a component id from a PXL file", {
  sentinel <- file.path(tempdir(), "pxlInjCell")
  unlink(sentinel)
  on.exit(unlink(sentinel), add = TRUE)
  component_id <- injection_id(sentinel)
  pxl <- craft_mpx_pxl(component_id = component_id)

  seur <- ReadMPX_Seurat(
    pxl,
    load_polarity_scores = FALSE,
    load_colocalization_scores = FALSE,
    verbose = FALSE
  )
  expect_true(component_id %in% colnames(seur))
  seur <- LoadCellGraphs(seur, cells = component_id, verbose = FALSE)
  expect_false(is.null(CellGraphs(seur)[[component_id]]))
  expect_false("CD62P" %in% colnames(CellGraphs(seur)[[component_id]]@counts))

  texts <- plot_messages(
    Plot2DGraph(
      seur,
      cells = component_id,
      layout_method = "pmds",
      marker = "CD62P"
    )
  )
  expect_identifier_is_data(sentinel, texts)
})

test_that("Plot2DGraph does not evaluate a marker name from a PXL file", {
  sentinel <- file.path(tempdir(), "pxlInjMarker")
  unlink(sentinel)
  on.exit(unlink(sentinel), add = TRUE)
  marker_name <- injection_id(sentinel)
  cell <- "RCVCMP0000217"
  pxl <- craft_mpx_pxl(marker_name = marker_name)

  seur <- ReadMPX_Seurat(
    pxl,
    load_polarity_scores = FALSE,
    load_colocalization_scores = FALSE,
    verbose = FALSE
  )
  expect_true(marker_name %in% rownames(seur))
  seur <- LoadCellGraphs(seur, cells = cell, verbose = FALSE)
  expect_false(marker_name %in% colnames(CellGraphs(seur)[[cell]]@counts))
  marker <- rownames(seur)[rownames(seur) == marker_name]
  expect_length(marker, 1)

  texts <- plot_messages(
    Plot2DGraph(
      seur,
      cells = cell,
      layout_method = "pmds",
      marker = marker
    )
  )
  expect_identifier_is_data(sentinel, texts)
})

test_that("Plot2DGraphM does not evaluate a component id from a PXL file", {
  sentinel <- file.path(tempdir(), "pxlInjMulti")
  unlink(sentinel)
  on.exit(unlink(sentinel), add = TRUE)
  component_id <- injection_id(sentinel)
  pxl <- craft_mpx_pxl(component_id = component_id)

  seur <- ReadMPX_Seurat(
    pxl,
    load_polarity_scores = FALSE,
    load_colocalization_scores = FALSE,
    verbose = FALSE
  )
  seur <- LoadCellGraphs(seur, cells = component_id, verbose = FALSE)
  expect_false(is.null(CellGraphs(seur)[[component_id]]))

  texts <- plot_messages(
    Plot2DGraphM(
      seur,
      cells = component_id,
      markers = "CD62P",
      layout_method = "pmds"
    )
  )
  expect_identifier_is_data(sentinel, texts)
})
