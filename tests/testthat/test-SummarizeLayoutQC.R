test_that("SummarizeLayoutQC works as expected", {
  seur <- ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE) |>
    LoadCellGraphs(cells = colnames(ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE))[1:2], force = TRUE, verbose = FALSE) |>
    ComputeLayout(layout_method = "cpmds", verbose = FALSE)

  qc_seur <- SummarizeLayoutQC(seur, layout_name = "cpmds_3d")
  expect_s3_class(qc_seur, "tbl_df")
  expect_equal(
    colnames(qc_seur),
    c("component", "layout_name", "average_degree", "kurtosis", "elongation", "flatness", "passed")
  )
  expect_equal(qc_seur$component, colnames(seur)[1:2])
  # Cell 1 has kurtosis ~0.35 (passes), cell 2 has kurtosis ~5.04 (fails the default of 5)
  expect_equal(qc_seur$passed, c(TRUE, FALSE))

  # CellGraphList and CellGraph methods match Seurat output
  cgl <- CellGraphs(seur)
  expect_equal(SummarizeLayoutQC(cgl, layout_name = "cpmds_3d"), qc_seur)
  expect_equal(
    SummarizeLayoutQC(cgl[[1]], layout_name = "cpmds_3d"),
    dplyr::select(qc_seur[1, ], -component)
  )

  # Optional elongation / flatness thresholds
  qc_strict <- SummarizeLayoutQC(seur, layout_name = "cpmds_3d", max_elongation = 0.2, max_flatness = 0.3)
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
  qc_zero <- SummarizeLayoutQC(cg_zero, layout_name = "zero_3d")
  expect_true(is.na(qc_zero$kurtosis))
  expect_true(qc_zero$passed)

  # Missing or invalid layout_name errors
  expect_error(SummarizeLayoutQC(seur))
  expect_error(SummarizeLayoutQC(cgl[[1]], layout_name = "nonexistent"))
})

test_that("FilterCellsByLayoutQC works as expected", {
  seur <- ReadPNA_Seurat(minimal_pna_pxl_file(), verbose = FALSE)
  all_cells <- colnames(seur)

  # Load only 2 of 5 cells so 3 remain unloaded (NULL)
  seur <- LoadCellGraphs(seur, cells = all_cells[1:2], force = TRUE, verbose = FALSE) |>
    ComputeLayout(layout_method = "cpmds", verbose = FALSE)

  # Cell 1 has kurtosis ~0.35, cell 2 has kurtosis ~5.04; cutoff 3 drops only cell 2
  seur_filtered <- FilterCellsByLayoutQC(
    seur,
    layout_name = "cpmds_3d",
    max_kurtosis = 3,
    verbose = FALSE
  )
  expect_equal(colnames(seur_filtered), setdiff(all_cells, all_cells[2]))

  # CellGraphList preserves unloaded placeholders and removes only failing loaded cells
  cgl_filtered <- FilterCellsByLayoutQC(
    CellGraphs(seur),
    layout_name = "cpmds_3d",
    max_kurtosis = 3,
    verbose = FALSE
  )
  expect_equal(names(cgl_filtered), setdiff(all_cells, all_cells[2]))

  # Assay method works and aborts if all cells fail
  expect_equal(
    colnames(FilterCellsByLayoutQC(seur[["PNA"]], layout_name = "cpmds_3d", max_kurtosis = 3, verbose = FALSE)),
    setdiff(all_cells, all_cells[2])
  )
  seur_loaded_only <- subset(seur, cells = all_cells[1:2])
  expect_error(
    FilterCellsByLayoutQC(seur_loaded_only, layout_name = "cpmds_3d", max_kurtosis = -10, verbose = FALSE)
  )
})
