library(dplyr)

pxl_file <- minimal_pna_pxl_file()

for (assay_version in c("v3", "v5")) {
  options(Seurat.object.assay.version = assay_version)

  expect_no_error(seur_obj <- suppressWarnings(ReadPNA_Seurat(pxl_file, verbose = FALSE)))
  seur_obj$cell_type <- c("CD16+ Mono", "pDC", "CD4T", "CD4T", "CD4T")

  # Create a bigger Seurat object
  seur_obj_big <- merge(seur_obj, rep(list(seur_obj), 9), add.cell.ids = LETTERS[1:10])

  if (assay_version == "v5") {
    seur_obj_big <- seur_obj_big |> JoinLayers()
  }

  test_that("DifferentialProximityAnalysis works as expected", {
    # Test DifferentialProximityAnalysis
    expect_no_error({
      de_results1 <- DifferentialProximityAnalysis(
        seur_obj_big,
        contrast_column = "cell_type",
        targets = "CD4T",
        reference = "pDC",
        diff_threshold = 1,
        verbose = FALSE
      )
    })

    # Test single comparison with verbose = TRUE
    expect_no_error(
      utils::capture.output(
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          diff_threshold = 1,
          verbose = TRUE
        ),
        type = "message"
      )
    )

    # Test multiple targets
    expect_no_error({
      de_results_multiple_targets <- DifferentialProximityAnalysis(
        seur_obj_big,
        contrast_column = "cell_type",
        targets = c("CD4T", "CD16+ Mono"),
        reference = "pDC",
        diff_threshold = 1,
        verbose = FALSE
      )
    })
    expect_equal(
      structure(
        c(CD4T = 931L, `CD16+ Mono` = 1206L),
        dim = 2L,
        dimnames = structure(list(
          c("CD4T", "CD16+ Mono")
        ), names = ""),
        class = "table"
      ),
      de_results_multiple_targets$target |> table() |> sort()
    )

    # Test that contrast column can be factor
    prox_scores <-
      ProximityScores(seur_obj_big,
        meta_data_columns = "cell_type"
      ) |>
      mutate(cell_type = factor(cell_type)) |>
      filter(marker_1 == marker_2)

    expect_no_error({
      de_results <- lifecycle::expect_deprecated(
        DifferentialProximityAnalysis(
          prox_scores,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          verbose = FALSE
        )
      )
    })

    expected_data <-
      structure(
        list(
          target = c("CD4T", "CD4T"),
          reference = c("pDC", "pDC"),
          pct_tgt = c(0.333, 0.333),
          pct_ref = c(1, 1),
          med_tgt = c(0, 0),
          med_ref = c(-1.13093086982645, -2.06004738366994),
          diff_median = c(1.13093086982645, 2.06004738366994),
          p = c(0.0924377451134652, 3.73436610215361e-07),
          p_adj = c(1, 0.000347669484110502),
          marker_1 = c("CD56", "CD56"),
          marker_2 = c("HLA-ABC", "HLA-DR-DP-DQ")
        ),
        row.names = c(NA, -2L),
        class = c("tbl_df", "tbl", "data.frame")
      )

    expect_equal(
      de_results1 |>
        filter(
          marker_1 == "CD56",
          marker_2 %in% c("HLA-ABC", "HLA-DR-DP-DQ")
        ),
      expected_data
    )
    expect_true(all(c("med_tgt", "med_ref") %in% colnames(de_results)))
    expect_false(any(c("data_type", "alternative") %in% colnames(de_results)))
    expect_equal(de_results$diff_median, de_results$med_tgt - de_results$med_ref)

    # legacy method
    expect_no_error({
      de_results1 <- lifecycle::expect_deprecated(
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          method = "legacy",
          min_exp_join_count = 50,
          verbose = FALSE
        )
      )
    })

    # data.table backend
    expect_no_error({
      de_results2 <- lifecycle::expect_deprecated(
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          method = "legacy",
          min_exp_join_count = 50,
          backend = "data.table",
          verbose = FALSE
        )
      )
    })
    expect_equal(de_results1, de_results2)

    # min_cells_per_group option
    expect_no_error({
      de_results_filt <- DifferentialProximityAnalysis(
        seur_obj_big,
        contrast_column = "cell_type",
        targets = "CD4T",
        reference = "pDC",
        diff_threshold = 1,
        min_cells_per_group = 10,
        verbose = FALSE
      )
    })
    expect_equal(dim(de_results_filt), c(931, 11))

    de_with_transition <- add_proximity_transition(de_results_filt, tau = 0.15)
    expect_true("transition" %in% colnames(de_with_transition))
    expect_equal(
      de_with_transition |>
        filter(
          marker_1 == "CD56",
          marker_2 %in% c("HLA-ABC", "HLA-DR-DP-DQ")
        ) |>
        pull(transition),
      c("anti -> random", "anti -> random")
    )

    # Verify that lazy = TRUE (single-pass DuckDB method) produces identical results to lazy = FALSE (Matrix method)
    tmp_dir <- tempfile("dpa_lazy_")
    dir.create(tmp_dir, recursive = TRUE)
    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
    se_lazy_list <- lapply(1:10, function(i) {
      f <- file.path(tmp_dir, sprintf("S%d.pxl", i))
      fs::file_copy(pxl_file, f, overwrite = TRUE)
      s <- suppressWarnings(ReadPNA_Seurat(f, verbose = FALSE))
      s$cell_type <- c("CD16+ Mono", "pDC", "CD4T", "CD4T", "CD4T")
      s$batch <- ifelse(i <= 5, "B1", "B2")
      s
    })
    seur_lazy_big <- merge(se_lazy_list[[1]], se_lazy_list[-1], add.cell.ids = LETTERS[1:10])
    if (assay_version == "v5") {
      seur_lazy_big <- seur_lazy_big |> JoinLayers()
    }

    res_eager_multi <- DifferentialProximityAnalysis(
      seur_lazy_big,
      contrast_column = "cell_type",
      targets = c("CD4T", "CD16+ Mono"),
      reference = "pDC",
      diff_threshold = 0.05,
      min_pct = 0.1,
      min_diff_pct = 0.05,
      min_exp_join_count = 1,
      lazy = FALSE,
      verbose = FALSE
    )
    res_lazy_multi <- DifferentialProximityAnalysis(
      seur_lazy_big,
      contrast_column = "cell_type",
      targets = c("CD4T", "CD16+ Mono"),
      reference = "pDC",
      diff_threshold = 0.05,
      min_pct = 0.1,
      min_diff_pct = 0.05,
      min_exp_join_count = 1,
      lazy = TRUE,
      verbose = FALSE
    )
    expect_equal(res_lazy_multi, res_eager_multi)

    # Also test with group_vars and only_pos = TRUE
    res_eager_grp <- DifferentialProximityAnalysis(
      seur_lazy_big,
      contrast_column = "cell_type",
      targets = c("CD4T", "CD16+ Mono"),
      reference = "pDC",
      group_vars = "batch",
      min_cells_per_group = 5,
      diff_threshold = 0.1,
      only_pos = TRUE,
      metric_type = "co",
      lazy = FALSE,
      verbose = FALSE
    )
    res_lazy_grp <- DifferentialProximityAnalysis(
      seur_lazy_big,
      contrast_column = "cell_type",
      targets = c("CD4T", "CD16+ Mono"),
      reference = "pDC",
      group_vars = "batch",
      min_cells_per_group = 5,
      diff_threshold = 0.1,
      only_pos = TRUE,
      metric_type = "co",
      lazy = TRUE,
      verbose = FALSE
    )
    expect_equal(res_lazy_grp, res_eager_grp)
  })

  test_that("DifferentialProximityAnalysis fails with invalid input", {
    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          targets = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          group_vars = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          assay = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          proximity_metric = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          metric_type = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          min_cells_per_group = 0
        )
      },
      "positive number"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          min_cells_per_group = -1
        )
      },
      "positive number"
    )

    expect_error(
      {
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          reference = "B",
          p_adjust_method = "Invalid"
        )
      },
      class = "error"
    )

    expect_error(
      suppressWarnings(
        DifferentialProximityAnalysis(
          seur_obj,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          min_cells_per_group = 1000,
          lazy = TRUE,
          verbose = FALSE
        )
      ),
      "`min_cells_per_group` = 1000 cells"
    )

    expect_error(
      suppressWarnings(
        DifferentialProximityAnalysis(
          seur_obj_big,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          diff_threshold = 100,
          only_pos = TRUE,
          lazy = FALSE,
          verbose = FALSE
        )
      ),
      "only_pos = FALSE"
    )

    expect_warning(
      expect_error(
        DifferentialProximityAnalysis(
          seur_obj,
          contrast_column = "cell_type",
          targets = "CD4T",
          reference = "pDC",
          min_cells_per_group = 1,
          min_pct = 1,
          min_diff_pct = 2,
          lazy = TRUE,
          verbose = FALSE
        ),
        "No marker pairs passed the pre-test filtering thresholds"
      ),
      "No features pass min_diff_pct threshold"
    )
  })
}

test_that("add_proximity_transition replaces an existing transition column", {
  df <- data.frame(
    med_tgt = c(0.8, -0.4, NA),
    med_rest = c(0, 0.5, 0.2),
    transition = c("stale", "stale", "stale")
  )

  named <- add_proximity_transition(
    df,
    tau = 0.15,
    transition_col = "state_change"
  )
  expect_equal(
    named$state_change,
    c("random -> coloc", "coloc -> anti", NA_character_)
  )
  expect_equal(named$transition, c("stale", "stale", "stale"))

  updated <- add_proximity_transition(df, tau = 0.15)
  expect_equal(
    updated$transition,
    c("random -> coloc", "coloc -> anti", NA_character_)
  )

  retuned <- add_proximity_transition(updated, tau = 1)
  expect_equal(
    retuned$transition,
    c("random -> random", "random -> random", NA_character_)
  )
})

test_that("DuckDB Wilcoxon and lazy pivot guard against IEEE NaN values", {
  con <- DBI::dbConnect(duckdb::duckdb(), ":memory:")
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  df <- tibble::tibble(
    component = c("c1", "c2", "c3", "c4", "c1"),
    marker_1 = c("CD3E", "CD3E", "CD3E", "CD3E", "CD4"),
    marker_2 = c("CD4", "CD4", "CD4", "CD4", "CD8A"),
    score = c(2.0, 2.5, -1.0, NaN, NaN)
  )
  DBI::dbWriteTable(con, "prox_nan", df)
  lazy_nan <- dplyr::tbl(con, "prox_nan")

  # Lazy pivot treats NaN identically to 0/NULL (drops CD4:CD8A which only had NaN, warns about c4)
  expect_warning(
    mat <- ProximityScoresToAssay(lazy_nan, values_from = "score"),
    "only zero proximity scores"
  )
  expect_equal(rownames(mat), "CD3E:CD4")
  expect_false(any(is.nan(as.numeric(mat))))

  # DuckDB Wilcoxon treats NaN as missing/zero rather than > 0
  cells_tbl <- data.frame(
    grp_key = c("T", "T", "T", "T"),
    side = c("tgt", "tgt", "ref", "ref"),
    component = c("c1", "c2", "c3", "c4")
  )
  groups_tbl <- data.frame(grp_key = "T", n_tgt = 2L, n_ref = 2L)
  res <- pixelatorR:::.run_duckdb_wilcox_comparisons(
    lazy_prox = lazy_nan,
    cells_tbl = cells_tbl,
    group_sizes_tbl = groups_tbl,
    proximity_metric = "score",
    min_pct = 0,
    min_diff_pct = -Inf,
    diff_threshold = 0,
    only_pos = FALSE
  )
  expect_equal(nrow(res), 1L)
  expect_equal(res$pct_ref, 0.5)
  expect_equal(res$med_ref, -0.5)
  expect_false(any(is.nan(res$p)))
})

