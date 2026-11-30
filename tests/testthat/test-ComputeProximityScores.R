library(dplyr)

pxl_file <- minimal_pna_pxl_file()
se <- ReadPNA_Seurat(pxl_file) |>
  (\(.) LoadCellGraphs(., cells = colnames(.)[1:2], verbose = FALSE))()

cg_list <- CellGraphs(se)[1:2]
cg <- cg_list[[1]]

test_that("ComputeProximityScores analytical mode matches PixelDB edge-frequency null", {
  db <- PixelDB$new(pxl_file)
  on.exit(db$close(), add = TRUE)

  # Default min_marker_count = 10, calc_z_score = TRUE
  prox_cg <- ComputeProximityScores(cg, mode = "analytical")
  prox_db <- db$compute_proximity_scores(
    components = colnames(se)[1],
    calc_z_score = TRUE,
    min_marker_count = 10L
  ) |>
    collect() |>
    arrange(marker_1, marker_2) |>
    select(-component) |>
    mutate(join_count = as.numeric(join_count))

  expect_identical(
    colnames(prox_cg),
    c(
      "marker_1", "marker_2", "join_count", "join_count_expected_mean",
      "join_count_expected_sd", "join_count_z", "join_count_p", "log2_ratio"
    )
  )
  expect_equal(prox_cg, prox_db, tolerance = 1e-10)

  old_locale <- Sys.getlocale("LC_COLLATE")
  Sys.setlocale("LC_COLLATE", "C")
  on.exit(Sys.setlocale("LC_COLLATE", old_locale), add = TRUE)
  expect_true(all(prox_cg$marker_1 <= prox_cg$marker_2))

  # Unfiltered min_marker_count = 0, custom min_std = 2.5, and markers subset
  prox_cg_sub <- ComputeProximityScores(
    cg,
    mode = "analytical",
    markers = c("HLA-ABC", "B2M", "CD3E"),
    min_marker_count = 0L,
    min_std = 2.5
  )
  prox_db_sub <- db$compute_proximity_scores(
    components = colnames(se)[1],
    markers = c("HLA-ABC", "B2M", "CD3E"),
    calc_z_score = TRUE,
    min_marker_count = 0L,
    min_std = 2.5
  ) |>
    collect() |>
    arrange(marker_1, marker_2) |>
    select(-component) |>
    mutate(join_count = as.numeric(join_count))

  expect_equal(prox_cg_sub, prox_db_sub, tolerance = 1e-10)

  # Optional output flags
  prox_no_z <- ComputeProximityScores(cg, calc_z_score = FALSE)
  expect_false(any(c("join_count_z", "join_count_p") %in% colnames(prox_no_z)))
  expect_true("join_count_expected_sd" %in% colnames(prox_no_z))

  prox_no_log2 <- ComputeProximityScores(cg, calc_log2_ratio = FALSE)
  expect_false("log2_ratio" %in% colnames(prox_no_log2))
})

test_that("ComputeProximityScores permutation mode converges to edge-frequency analytical moments", {
  prox_an <- ComputeProximityScores(
    cg,
    mode = "analytical",
    markers = c("B2M", "CD3E", "HLA-ABC", "CD45")
  )
  prox_perm <- ComputeProximityScores(
    cg,
    mode = "permutation",
    markers = c("B2M", "CD3E", "HLA-ABC", "CD45"),
    iterations = 1500L,
    seed = 4817L
  )

  expect_identical(prox_perm[, c("marker_1", "marker_2", "join_count")], prox_an[, c("marker_1", "marker_2", "join_count")])
  expect_equal(
    prox_perm$join_count_expected_mean,
    prox_an$join_count_expected_mean,
    tolerance = 0.05
  )
  expect_equal(
    prox_perm$join_count_expected_sd,
    prox_an$join_count_expected_sd,
    tolerance = 0.08
  )

  # Single-pair subset works cleanly in permutation mode
  prox_one <- ComputeProximityScores(
    cg,
    mode = "permutation",
    markers = "B2M",
    iterations = 10L,
    seed = 731L
  )
  expect_equal(nrow(prox_one), 1L)
  expect_identical(prox_one$marker_1, "B2M")
  expect_identical(prox_one$marker_2, "B2M")
})

test_that("ComputeProximityScores container methods handle CellGraphList and unloaded cells", {
  # CellGraphList with unloaded NULL entries skips NULLs automatically
  full_cgl <- CellGraphs(se)
  expect_equal(sum(!vapply(full_cgl, is.null, logical(1))), 2L)

  prox_cgl <- ComputeProximityScores(full_cgl, mode = "analytical")
  expect_identical(unique(prox_cgl$component), colnames(se)[1:2])

  # Plain named list
  prox_plain_list <- ComputeProximityScores(as.list(cg_list), mode = "analytical")
  expect_equal(prox_plain_list, prox_cgl)

  # PNAAssay and Seurat with cells = NULL compute over loaded cells
  prox_assay <- ComputeProximityScores(se[["PNA"]])
  prox_seurat <- ComputeProximityScores(se)
  expect_equal(prox_assay, prox_cgl)
  expect_equal(prox_seurat, prox_cgl)

  # Explicit subset of loaded cells works
  prox_cell1 <- ComputeProximityScores(se, cells = colnames(se)[1])
  expect_identical(unique(prox_cell1$component), colnames(se)[1])

  # Requesting an unloaded cell explicitly errors informatively
  expect_error(
    ComputeProximityScores(se, cells = colnames(se)[3]),
    regexp = "LoadCellGraphs"
  )

  # Empty / all-unloaded CellGraphList errors informatively
  se_unloaded <- ReadPNA_Seurat(pxl_file)
  expect_error(
    ComputeProximityScores(se_unloaded),
    regexp = "LoadCellGraphs"
  )
})

test_that("ComputeProximityScores k > 1 uses expanded edge frequencies", {
  expect_warning(
    prox_k2 <- ComputeProximityScores(cg, k = 2L),
    regexp = "With k > 1"
  )
  expect_identical(
    colnames(prox_k2),
    c("marker_1", "marker_2", "join_count", "join_count_expected_mean", "log2_ratio")
  )
  expect_equal(
    head(prox_k2, 2),
    tibble::tibble(
      marker_1 = c("B2M", "B2M"),
      marker_2 = c("B2M", "CD10"),
      join_count = c(1306, 59),
      join_count_expected_mean = c(541.140249166005, 27.1759509616349),
      log2_ratio = c(1.27108044105813, 1.11838443445169)
    ),
    tolerance = 1e-6
  )
})

test_that("ComputeProximityScores fails with invalid input", {
  expect_error(ComputeProximityScores("Invalid"))
  expect_error(ComputeProximityScores(cg, iterations = "Invalid"))
  expect_error(ComputeProximityScores(cg, calc_z_score = "Invalid"))
  expect_error(ComputeProximityScores(cg, calc_log2_ratio = "Invalid"))
  expect_error(ComputeProximityScores(cg, min_marker_count = -1L))
  expect_error(ComputeProximityScores(cg, min_std = 0))
  expect_error(ComputeProximityScores(cg, min_std = -1))
  expect_error(ComputeProximityScores(cg, markers = "NONEXISTENT_MARKER"))
  expect_error(ComputeProximityScores(cg, seed = "Invalid"))
  expect_error(ComputeProximityScores(cg, k = "Invalid"))
  expect_error(suppressWarnings(ComputeProximityScores(cg, k = 2L, mode = "permutation")))
  expect_error(ComputeProximityScores(unname(as.list(cg_list))))
})
