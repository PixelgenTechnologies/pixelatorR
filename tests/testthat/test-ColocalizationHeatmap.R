library(dplyr)
prox <- ReadPNA_proximity(minimal_pna_pxl_file())
prox_summarized <- prox |>
  slice_sample(n = 1e4) |>
  group_by(marker_1, marker_2) |>
  summarize(mean_log2_ratio = mean(log2_ratio), .groups = "drop") |>
  mutate(test1 = marker_1, test2 = marker_2, estimate = mean_log2_ratio) |>
  ungroup()

test_that("ColocalizationHeatmap works as expected", {
  # Default method
  expect_no_error(ht <- ColocalizationHeatmap(prox_summarized))
  ht_drawn <- suppressMessages(ComplexHeatmap::draw(ht, test = FALSE))
  expect_identical(
    rownames(ht@matrix)[ComplexHeatmap::row_order(ht_drawn)],
    colnames(ht@matrix)[ComplexHeatmap::column_order(ht_drawn)]
  )

  # Dots method
  expect_no_error(p <- ColocalizationHeatmap(prox_summarized, type = "dots", size_col = "mean_log2_ratio"))
  expect_true(is.factor(p$data$marker_1))
  expect_true(is.factor(p$data$marker_2))
  expect_equal(p$data$marker_1 |> levels(), p$data$marker_2 |> levels())

  # Custom marker_1 and marker_2 columns
  expect_no_error(ColocalizationHeatmap(prox_summarized, marker1_col = "test1", marker2_col = "test2"))

  # Custom value column
  expect_no_error(ColocalizationHeatmap(prox_summarized, value_col = "mean_log2_ratio"))

  # Symmetrise FALSE
  expect_no_error(p <- ColocalizationHeatmap(prox_summarized, symmetrise = FALSE, type = "dots", size_col = "mean_log2_ratio"))
  expect_true(is.factor(p$data$marker_1))
  expect_true(is.factor(p$data$marker_2))
  expect_true(!identical(p$data$marker_1 |> levels(), p$data$marker_2 |> levels()))

  # highlight_pairs = NULL is a no-op (including default)
  expect_no_error(ColocalizationHeatmap(prox_summarized))
  expect_no_error(ColocalizationHeatmap(prox_summarized, highlight_pairs = NULL))

  # Outline selected pairs (dots + tiles)
  markers <- unique(c(prox_summarized$marker_1, prox_summarized$marker_2))
  highlight_pairs <- tibble(
    marker_1 = markers[1],
    marker_2 = markers[min(2, length(markers))]
  )
  expect_no_error(
    p <- ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_pairs,
      highlight_colors = "black"
    )
  )
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomTile"), logical(1))))
  tile_layer <- which(vapply(
    p$layers,
    function(l) inherits(l$geom, "GeomTile"),
    logical(1)
  ))[1]
  tile_data <- ggplot_build(p)$data[[tile_layer]]
  expect_equal(unique(round(tile_data$xmax - tile_data$xmin, 10)), 0.9)
  expect_equal(unique(round(tile_data$ymax - tile_data$ymin, 10)), 0.9)

  expect_no_error(
    p_shrunk <- ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_pairs,
      highlight_shrink = 0.25
    )
  )
  tile_layer <- which(vapply(
    p_shrunk$layers,
    function(l) inherits(l$geom, "GeomTile"),
    logical(1)
  ))[1]
  tile_data <- ggplot_build(p_shrunk)$data[[tile_layer]]
  expect_equal(unique(round(tile_data$xmax - tile_data$xmin, 10)), 0.75)
  expect_equal(unique(round(tile_data$ymax - tile_data$ymin, 10)), 0.75)

  # With symmetrise = FALSE, dots outline only the given orientation
  expect_no_error(
    p_asym <- ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      symmetrise = FALSE,
      highlight_pairs = highlight_pairs
    )
  )
  tile_layer <- which(vapply(p_asym$layers, function(l) inherits(l$geom, "GeomTile"), logical(1)))[1]
  expect_equal(nrow(p_asym$layers[[tile_layer]]$data), 1)
  expect_no_error(
    ColocalizationHeatmap(
      prox_summarized,
      type = "tiles",
      highlight_pairs = highlight_pairs,
      highlight_colors = "#C0392B"
    )
  )
  expect_no_error(
    ColocalizationHeatmap(
      prox_summarized,
      type = "tiles",
      symmetrise = FALSE,
      highlight_pairs = highlight_pairs
    )
  )

  # Discrete border colours from highlight_color_col (dots)
  highlight_disc <- highlight_pairs |>
    mutate(database = "string")
  expect_no_error(
    p_disc <- ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_disc,
      highlight_color_col = "database",
      highlight_colors = c(string = "#C0392B", alphafold = "#6C3483")
    )
  )
  expect_true(any(vapply(p_disc$scales$scales, function(s) {
    inherits(s, "ScaleDiscrete") && "colour" %in% s$aesthetics
  }, logical(1))))

  # Continuous border colours from highlight_color_col (dots)
  highlight_cont <- highlight_pairs |>
    mutate(score = 0.8)
  expect_no_error(
    p_cont <- ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_cont,
      highlight_color_col = "score",
      highlight_colors = c("#FEE5D9", "#A50F15")
    )
  )
  expect_true(any(vapply(p_cont$scales$scales, function(s) {
    inherits(s, "ScaleContinuous") && "colour" %in% s$aesthetics
  }, logical(1))))

  # Factor marker columns must still match character highlight_pairs
  prox_factor <- prox_summarized |>
    mutate(
      marker_1 = factor(marker_1),
      marker_2 = factor(marker_2)
    )
  expect_no_error(
    ColocalizationHeatmap(
      prox_factor,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_pairs
    )
  )
})

test_that("Marker annotation tracks work as expected", {
  markers <- c("M1", "M2", "M3")
  ann <- tibble(
    marker = markers,
    protein_class = c("receptor", NA, "kinase")
  )
  spec <- pixelatorR:::.normalize_marker_annotations(
    marker_annotations = ann,
    annotation_marker_col = "marker",
    annotation_side = NULL,
    annotation_colors = NULL,
    missing_annotation_color = "grey80",
    annotations_requested = FALSE
  )
  frames <- pixelatorR:::.marker_annotation_frames(
    spec,
    vertical_markers = c("M2", "M1", "M3"),
    horizontal_markers = c("M1", "M2", "M3")
  )
  expect_equal(
    frames$vertical,
    structure(
      list(protein_class = structure(
        c(3L, 1L, 2L),
        levels = c("receptor", "kinase", "missing"),
        class = "factor"
      )),
      class = "data.frame",
      row.names = c("M2", "M1", "M3")
    )
  )
  expect_equal(
    frames$horizontal,
    structure(
      list(protein_class = structure(
        c(1L, 3L, 2L),
        levels = c("receptor", "kinase", "missing"),
        class = "factor"
      )),
      class = "data.frame",
      row.names = c("M1", "M2", "M3")
    )
  )
  expect_equal(
    frames$colors,
    list(protein_class = c(receptor = "#496389", kinase = "#E05573", missing = "grey80"))
  )
  expect_equal(
    pixelatorR:::.resolve_annotation_colors(
      levels = list(protein_class = c("receptor", "kinase")),
      annotation_colors = list(protein_class = c("#111111", "#222222")),
      track_names = "protein_class"
    ),
    list(protein_class = c(receptor = "#111111", kinase = "#222222"))
  )

  logical_ann <- tibble(marker = markers, expressed = c(TRUE, FALSE, NA))
  logical_spec <- pixelatorR:::.normalize_marker_annotations(
    marker_annotations = logical_ann,
    annotation_marker_col = "marker",
    annotation_side = NULL,
    annotation_colors = NULL,
    missing_annotation_color = "grey80",
    annotations_requested = FALSE
  )
  logical_frames <- pixelatorR:::.marker_annotation_frames(
    logical_spec,
    vertical_markers = c("M2", "M1", "M3"),
    horizontal_markers = c("M1", "M2", "M3")
  )
  expect_equal(
    logical_frames$vertical,
    structure(
      list(expressed = structure(
        c(2L, 1L, 3L),
        levels = c("TRUE", "FALSE", "missing"),
        class = "factor"
      )),
      class = "data.frame",
      row.names = c("M2", "M1", "M3")
    )
  )
  expect_equal(
    logical_frames$colors,
    list(expressed = c(
      "TRUE" = "#496389",
      "FALSE" = "#E05573",
      missing = "grey80"
    ))
  )
  expect_no_error(
    pixelatorR:::.normalize_marker_annotations(
      marker_annotations = ann |>
        mutate(
          track_2 = "a",
          track_3 = "b",
          track_4 = "c",
          track_5 = "d",
          track_6 = "e"
        ),
      annotation_marker_col = "marker",
      annotation_side = NULL,
      annotation_colors = NULL,
      missing_annotation_color = "grey80",
      annotations_requested = FALSE
    )
  )

  dca <- tidyr::expand_grid(marker_1 = markers, marker_2 = markers) |>
    filter(marker_1 > marker_2) |>
    mutate(estimate = c(-1, 0.5, 1.5), p_adj = c(0.2, 0.01, 0.4))
  ht <- ColocalizationHeatmap(
    dca,
    marker_annotations = ann,
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  expect_equal(length(ht@left_annotation), 1)
  expect_equal(length(ht@top_annotation), 1)
  expect_false(ht@top_annotation@anno_list[[1]]@show_legend)

  ht_plain <- ColocalizationHeatmap(dca, cluster_rows = TRUE, cluster_cols = TRUE)
  ht_annotated <- ColocalizationHeatmap(
    dca,
    marker_annotations = ann,
    cluster_rows = TRUE,
    cluster_cols = TRUE
  )
  plain_drawn <- suppressMessages(ComplexHeatmap::draw(ht_plain))
  annotated_drawn <- suppressMessages(ComplexHeatmap::draw(ht_annotated))
  expect_identical(
    ComplexHeatmap::row_order(plain_drawn),
    ComplexHeatmap::row_order(annotated_drawn)
  )
  expect_identical(
    ComplexHeatmap::column_order(plain_drawn),
    ComplexHeatmap::column_order(annotated_drawn)
  )

  ht_column <- ColocalizationHeatmap(
    dca,
    marker_annotations = ann,
    annotation_side = "column",
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  expect_null(ht_column@left_annotation)
  expect_equal(length(ht_column@top_annotation), 1)

  p <- ColocalizationHeatmap(
    dca,
    type = "dots",
    marker_annotations = ann,
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  expect_s3_class(p, "patchwork")

  expect_no_error(
    ColocalizationHeatmap(
      dca,
      type = "dots",
      marker_annotations = ann,
      highlight_pairs = tibble(marker_1 = "M2", marker_2 = "M1"),
      cluster_rows = FALSE,
      cluster_cols = FALSE
    )
  )
  expect_no_error(
    ColocalizationHeatmap(
      dca,
      marker_annotations = ann,
      highlight_pairs = tibble(marker_1 = "M2", marker_2 = "M1"),
      cluster_rows = FALSE,
      cluster_cols = FALSE
    )
  )

  expect_warning(
    ColocalizationHeatmap(
      dca,
      marker_annotations = tibble(
        marker = c(markers, "M9"),
        protein_class = c("receptor", "kinase", "kinase", "other")
      ),
      cluster_rows = FALSE,
      cluster_cols = FALSE
    ),
    "not in the heatmap"
  )

  expect_equal(
    pixelatorR:::.marker_axis_limits(
      factor(c("M2", "M1", "M2"), levels = c("M0", "M1", "M2"))
    ),
    c("M1", "M2")
  )

  id_frames <- pixelatorR:::.marker_annotation_frames(
    pixelatorR:::.normalize_marker_annotations(
      marker_annotations = tibble(
        id = markers,
        marker = c("receptor", "kinase", "adhesion")
      ),
      annotation_marker_col = "id",
      annotation_side = NULL,
      annotation_colors = NULL,
      missing_annotation_color = "grey80",
      annotations_requested = FALSE
    ),
    vertical_markers = c("M2", "M1", "M3"),
    horizontal_markers = markers
  )
  expect_equal(
    id_frames$horizontal,
    structure(
      list(marker = structure(
        1:3,
        levels = c("receptor", "kinase", "adhesion"),
        class = "factor"
      )),
      class = "data.frame",
      row.names = c("M1", "M2", "M3")
    )
  )
  expect_equal(rownames(id_frames$vertical), c("M2", "M1", "M3"))

  marked <- factor(markers, levels = c("M0", "M1", "M2", "M3"))
  dca_extra_level <- tidyr::expand_grid(marker_1 = marked, marker_2 = marked) |>
    filter(as.character(marker_1) > as.character(marker_2)) |>
    mutate(estimate = c(-1, 0.5, 1.5), p_adj = c(0.2, 0.01, 0.4))
  p_extra <- ColocalizationHeatmap(
    dca_extra_level,
    type = "dots",
    marker_annotations = ann,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    symmetrise = FALSE,
    highlight_pairs = tibble(marker_1 = "M1", marker_2 = "M3")
  )
  expect_equal(p_extra[[1]]$scales$get_scales("x")$limits, c("M2", "M3"))
  expect_equal(p_extra[[2]]$scales$get_scales("x")$limits, c("M2", "M3"))
  expect_equal(p_extra[[2]]$scales$get_scales("y")$limits, c("M2", "M1"))
  expect_equal(p_extra[[3]]$scales$get_scales("y")$limits, c("M2", "M1"))

  # An unlabelled marker that sits only on the hidden axis must not invent a
  # missing level, or reject a real category of that name.
  column_spec <- pixelatorR:::.normalize_marker_annotations(
    marker_annotations = tibble(
      marker = markers,
      protein_class = c(NA, "missing", "kinase")
    ),
    annotation_marker_col = "marker",
    annotation_side = "column",
    annotation_colors = NULL,
    missing_annotation_color = "grey80",
    annotations_requested = TRUE
  )
  column_frames <- pixelatorR:::.marker_annotation_frames(
    column_spec,
    vertical_markers = c("M1", "M2"),
    horizontal_markers = c("M2", "M3")
  )
  expect_equal(
    column_frames$colors,
    list(protein_class = c(missing = "#496389", kinase = "#E05573"))
  )
  expect_null(column_frames$vertical)
})

test_that("Marker annotation tracks reject invalid input", {
  markers <- c("M1", "M2", "M3")
  dca <- tidyr::expand_grid(marker_1 = markers, marker_2 = markers) |>
    filter(marker_1 > marker_2) |>
    mutate(estimate = c(-1, 0.5, 1.5), p_adj = c(0.2, 0.01, 0.4))
  ann <- tibble(marker = markers, protein_class = c("receptor", "adhesion", "kinase"))

  expect_error(
    ColocalizationHeatmap(dca, annotation_side = "row"),
    "marker_annotations"
  )
  expect_error(
    ColocalizationHeatmap(
      dca,
      marker_annotations = ann |>
        mutate(
          track_2 = "a",
          track_3 = "b",
          track_4 = "c",
          track_5 = "d",
          track_6 = "e",
          track_7 = "f"
        )
    ),
    "maximum is 6"
  )
  expect_error(
    ColocalizationHeatmap(dca, marker_annotations = bind_rows(ann, ann[1, ])),
    "only once"
  )
  expect_error(
    ColocalizationHeatmap(dca, marker_annotations = ann |> mutate(protein_class = 1)),
    "character, factor, or logical"
  )
  expect_error(
    ColocalizationHeatmap(
      dca,
      marker_annotations = ann,
      annotation_colors = list(protein_class = c(receptor = "#496389"))
    ),
    "missing colours"
  )
  expect_error(
    ColocalizationHeatmap(
      dca,
      marker_annotations = ann,
      annotation_row = data.frame(protein_class = "receptor", row.names = "M1")
    ),
    "annotation_row"
  )
  expect_error(
    ColocalizationHeatmap(
      dca,
      marker_annotations = tibble(
        marker = markers,
        protein_class = c("receptor", "missing", NA)
      )
    ),
    "category"
  )
})

test_that("ColocalizationHeatmap fails with invalid input", {
  expect_error(ColocalizationHeatmap("Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, marker1_col = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, marker2_col = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, value_col = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, type = "dots", size_col = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, size_col_transform = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, size_range = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, colors = FALSE))
  expect_error(ColocalizationHeatmap(prox_summarized, cluster_rows = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, cluster_cols = "Invalid"))
  expect_error(ColocalizationHeatmap(prox_summarized, type = "Invalid"))
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      highlight_pairs = tibble(a = 1, b = 2)
    )
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      highlight_shrink = -0.1
    ),
    "at least 0 and less than 1"
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      highlight_shrink = 1
    ),
    "at least 0 and less than 1"
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      highlight_shrink = NA_real_
    ),
    "at least 0 and less than 1"
  )

  markers <- unique(c(prox_summarized$marker_1, prox_summarized$marker_2))
  highlight_pairs <- tibble(
    marker_1 = markers[1],
    marker_2 = markers[min(2, length(markers))],
    database = "string",
    score = 0.5
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      highlight_colors = c("black", "red")
    ),
    "highlight_color_col"
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      type = "tiles",
      highlight_pairs = highlight_pairs,
      highlight_color_col = "database",
      highlight_colors = c(string = "black")
    ),
    "dots"
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_pairs,
      highlight_color_col = "database",
      highlight_colors = c(alphafold = "#6C3483")
    ),
    "missing named colours"
  )
  expect_error(
    ColocalizationHeatmap(
      prox_summarized,
      type = "dots",
      size_col = "mean_log2_ratio",
      highlight_pairs = highlight_pairs,
      highlight_color_col = "score",
      highlight_colors = "red"
    ),
    "scale_color_gradientn"
  )
})
