test_that("QCLayouts works as expected", {
  seur <- ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE) |>
    LoadCellGraphs(cells = colnames(ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE))[1:2], force = TRUE, verbose = FALSE) |>
    ComputeLayout(layout_method = "cpmds", verbose = FALSE)

  qc_seur <- QCLayouts(seur, layout_name = "cpmds_3d")
  expect_s3_class(qc_seur, "tbl_df")
  expect_equal(
    colnames(qc_seur),
    c("component", "layout_name", "average_degree", "kurtosis", "elongation", "flatness", "passed")
  )
  expect_equal(qc_seur$component, colnames(seur)[1:2])
  expect_equal(qc_seur$passed, c(TRUE, TRUE))

  # CellGraphList and CellGraph methods match Seurat output
  cgl <- CellGraphs(seur)
  expect_equal(QCLayouts(cgl, layout_name = "cpmds_3d"), qc_seur)
  expect_equal(
    QCLayouts(cgl[[1]], layout_name = "cpmds_3d"),
    dplyr::select(qc_seur[1, ], -component)
  )

  # Recomputes metrics when layout_qc attribute is absent
  cg_no_attr <- cgl[[1]]
  attr(slot(cg_no_attr, "layout")[["cpmds_3d"]], "layout_qc") <- NULL
  expect_equal(
    QCLayouts(cg_no_attr, layout_name = "cpmds_3d"),
    QCLayouts(cgl[[1]], layout_name = "cpmds_3d")
  )

  # Optional elongation / flatness thresholds
  qc_strict <- QCLayouts(seur, layout_name = "cpmds_3d", max_elongation = 0.2, max_flatness = 0.3)
  expect_equal(
    qc_strict$passed,
    qc_seur$elongation <= 0.2 & qc_seur$flatness <= 0.3
  )

  # Layouts with zero radius variance have NA kurtosis and should still pass
  zero_layout <- function(g, dim = 3) matrix(0, nrow = length(g), ncol = dim)
  cg_zero <- ComputeLayout(
    cgl[[1]],
    custom_layout_function = zero_layout,
    custom_layout_function_args = list(dim = 3),
    layout_name = "zero_3d"
  )
  qc_zero <- QCLayouts(cg_zero, layout_name = "zero_3d")
  expect_true(is.na(qc_zero$kurtosis))
  expect_true(qc_zero$passed)

  # Missing or invalid layout_name errors
  expect_error(QCLayouts(seur))
  expect_error(QCLayouts(cgl[[1]], layout_name = "nonexistent"))
})

test_that("FilterCellsByLayout works as expected", {
  seur <- ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE)
  all_cells <- colnames(seur)

  # Load only 2 of 5 cells so 3 remain unloaded (NULL)
  seur <- LoadCellGraphs(seur, cells = all_cells[1:2], force = TRUE, verbose = FALSE) |>
    ComputeLayout(layout_method = "cpmds", verbose = FALSE)

  # Cell 1 has kurtosis ~0.35, cell 2 has kurtosis ~5.04; cutoff 3 drops only cell 2
  seur_filtered <- FilterCellsByLayout(
    seur,
    layout_name = "cpmds_3d",
    max_kurtosis = 3,
    verbose = FALSE
  )
  expect_equal(colnames(seur_filtered), setdiff(all_cells, all_cells[2]))

  # CellGraphList preserves unloaded placeholders and removes only failing loaded cells
  cgl_filtered <- FilterCellsByLayout(
    CellGraphs(seur),
    layout_name = "cpmds_3d",
    max_kurtosis = 3,
    verbose = FALSE
  )
  expect_equal(names(cgl_filtered), setdiff(all_cells, all_cells[2]))

  # Assay method works and aborts if all cells fail
  expect_equal(
    colnames(FilterCellsByLayout(seur[["PNA"]], layout_name = "cpmds_3d", max_kurtosis = 3, verbose = FALSE)),
    setdiff(all_cells, all_cells[2])
  )
  seur_loaded_only <- subset(seur, cells = all_cells[1:2])
  expect_error(
    FilterCellsByLayout(seur_loaded_only, layout_name = "cpmds_3d", max_kurtosis = -10, verbose = FALSE)
  )
})

test_that("ComputeLayout attaches layout_qc and warns on failing layouts", {
  seur <- ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE)
  seur <- LoadCellGraphs(seur, cells = colnames(seur)[1:2], force = TRUE, verbose = FALSE)
  cgl <- CellGraphs(seur)[1:2]

  spiky_layout <- function(g, dim = 3) {
    n <- length(g)
    mat <- matrix(stats::rnorm(n * dim), ncol = dim)
    mat[1, ] <- c(1000, 0, 0)
    return(mat)
  }

  expect_warning(
    cg_spiky <- ComputeLayout(
      cgl[[1]],
      custom_layout_function = spiky_layout,
      custom_layout_function_args = list(dim = 3)
    ),
    class = "pixelatorR_layout_qc_warning"
  )
  qc_attr <- attr(slot(cg_spiky, "layout")[["custom"]], "layout_qc")
  expect_equal(names(qc_attr), c("average_degree", "kurtosis", "elongation", "flatness"))
  expect_gt(qc_attr$kurtosis, 10)

  # List method emits one summary warning, not one per cell
  warnings_seen <- character()
  withCallingHandlers(
    ComputeLayout(
      cgl,
      custom_layout_function = spiky_layout,
      custom_layout_function_args = list(dim = 3),
      verbose = FALSE
    ),
    pixelatorR_layout_qc_warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      rlang::cnd_muffle(w)
    }
  )
  expect_equal(length(warnings_seen), 1L)
  expect_match(warnings_seen, "2 of 2 cells failed layout QC")
})
