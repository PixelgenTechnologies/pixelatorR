pxl_file <- system.file("extdata/five_cells",
  "five_cells.pxl",
  package = "pixelatorR"
)
seur_obj <- ReadMPX_Seurat(pxl_file)
pxl_file_new <- fs::path_temp("test.pxl")

# Load cell graphs and compute layouts
seur_obj <- seur_obj |>
  (\(.) LoadCellGraphs(., cells = colnames(.)[1:2]))() |>
  ComputeLayout(dim = 3, layout_method = "pmds")

# Export layouts to a pxl file
seur_obj_subset <- subset(seur_obj, cells = colnames(seur_obj)[1:2])
WriteMPX_pxl_file(seur_obj_subset, pxl_file_new, export_layouts = TRUE, overwrite = TRUE)


test_that("ReadMPX_layouts works as expected", {
  # Note that the returned list is not ordered according with seur_obj_subset
  expect_no_error({
    layouts <- ReadMPX_layouts(filename = pxl_file_new)
  })
  expect_type(layouts, "list")
  expect_equal(names(layouts), "pmds_3d")
  expect_equal(dim(layouts[[1]][[1]]), c(3507, 4))
  expect_equal(
    head(layouts$pmds_3d[[1]]$name),
    c(
      "CTAACGGCGAGAATCGTGAAGTGTA",
      "TGTGGTATGTCGTTTAAGAATTAGT",
      "TTTTGGTTAAGGCATAAATAGTGAG",
      "CGGGCGTAGGATAGGTCTGGGTAGT",
      "GGTAGGTCCACTCTTATAGGTTTGT",
      "TATAAAGCAATAGTTGAAGGTATTT"
    )
  )
  comp_id <- names(layouts$pmds_3d)[1]
  expected_cg <- CellGraphs(seur_obj_subset)[[comp_id]]
  expected_layout <- tibble::as_tibble(expected_cg@layout$pmds_3d) |>
    dplyr::mutate(
      name = pixelatorR:::.strip_bipartite_node_suffix(expected_cg@nodes),
      .before = 1
    )
  attr(expected_layout, "layout_qc") <- NULL
  expect_equal(layouts$pmds_3d[[1]], expected_layout)
})


test_that("ReadMPX_layouts fails with invalid input", {
  # Invalid file name
  expect_error({
    layouts <- ReadMPX_layouts(filename = "Invalid")
  })

  # Read from pxl file without pre-computed layouts
  expect_error({
    layouts <- ReadMPX_layouts(filename = pxl_file)
  })
})
