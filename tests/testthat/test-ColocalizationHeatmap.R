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

  p <- ColocalizationHeatmap(
    dca,
    type = "dots",
    marker_annotations = ann,
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  expect_s3_class(p, "patchwork")
  expect_equal(
    p[[2]]$scales$get_scales("x")$limits,
    p[[1]]$scales$get_scales("x")$limits
  )
  expect_equal(
    p[[2]]$scales$get_scales("y")$limits,
    p[[3]]$scales$get_scales("y")$limits
  )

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

  # A label that exists only on the hidden axis is not a legend level, and it
  # does not block the grey placeholder on the axis that is drawn.
  p_column <- ColocalizationHeatmap(
    dca,
    type = "dots",
    symmetrise = FALSE,
    annotation_side = "column",
    marker_annotations = tibble(
      marker = markers,
      protein_class = c("missing", NA, "kinase")
    ),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  column_swatch <- p_column[[3]]$data
  expect_equal(
    sort(unique(column_swatch$label[!column_swatch$header])),
    c("kinase", "missing")
  )

  # A category the user named "missing" is a real label, not the grey placeholder.
  p_named_missing <- ColocalizationHeatmap(
    dca,
    type = "dots",
    marker_annotations = tibble(
      marker = markers,
      protein_class = c("receptor", "missing", "kinase")
    ),
    annotation_colors = list(
      protein_class = c(receptor = "#496389", missing = "#E05573", kinase = "#4D988D")
    ),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  named_swatch <- p_named_missing[[4]]$data
  expect_equal(named_swatch$fill[named_swatch$label == "missing"], "#E05573")

  # A category that appears only on the columns still needs its own legend.
  ht_split <- ColocalizationHeatmap(
    dca,
    symmetrise = FALSE,
    marker_annotations = tibble(
      marker = markers,
      protein_class = c("receptor", "kinase", "adhesion")
    ),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  expect_true(ht_split@top_annotation@anno_list[[1]]@show_legend)

  p_shared <- ColocalizationHeatmap(
    dca,
    type = "dots",
    marker_annotations = tibble(
      marker = markers,
      protein_class = c("receptor", "kinase", "adhesion"),
      compartment = c("membrane", "receptor", "cytosol")
    ),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  shared_swatch <- p_shared[[4]]$data
  compartment <- shared_swatch[shared_swatch$track == "compartment" & !shared_swatch$header, ]
  expect_equal(
    compartment$label[order(compartment$y, decreasing = TRUE)],
    c("membrane", "receptor", "cytosol")
  )

  p_long <- ColocalizationHeatmap(
    dca,
    type = "dots",
    marker_annotations = tibble(
      marker = markers,
      protein_class = c("receptor tyrosine kinase", "kinase", "adhesion")
    ),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  expect_gt(
    p_long[[4]]$scales$get_scales("x")$limits[2],
    p[[4]]$scales$get_scales("x")$limits[2]
  )

  many_markers <- paste0("M", 1:8)
  many <- tidyr::expand_grid(marker_1 = many_markers, marker_2 = many_markers) |>
    filter(marker_1 > marker_2) |>
    mutate(estimate = 0, p_adj = 0.5)
  many_ann <- tibble(marker = many_markers)
  for (track in paste0("track_", 1:4)) {
    many_ann[[track]] <- paste0(track, "_", letters[1:8])
  }
  p_many <- ColocalizationHeatmap(
    many,
    type = "dots",
    marker_annotations = many_ann,
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  many_swatch <- p_many[[4]]$data
  expect_gt(length(unique(many_swatch$tile_x)), 1)
  expect_true(all(table(many_swatch$tile_x) <= 12))

  # Category bars keep the same marker order as an unclustered dot plot.
  plain_hl <- ColocalizationHeatmap(
    dca,
    type = "dots",
    highlight_pairs = tibble(marker_1 = "M3", marker_2 = "M1"),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  annotated_hl <- ColocalizationHeatmap(
    dca,
    type = "dots",
    marker_annotations = ann,
    highlight_pairs = tibble(marker_1 = "M3", marker_2 = "M1"),
    cluster_rows = FALSE,
    cluster_cols = FALSE
  )
  plain_built <- ggplot2::ggplot_build(plain_hl)
  annotated_built <- ggplot2::ggplot_build(annotated_hl[[2]])
  expect_equal(
    annotated_built$layout$panel_params[[1]]$x$limits,
    plain_built$layout$panel_params[[1]]$x$limits
  )
  expect_equal(
    annotated_built$layout$panel_params[[1]]$y$limits,
    plain_built$layout$panel_params[[1]]$y$limits
  )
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
  expect_no_error(
    ColocalizationHeatmap(
      dca,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      annotation_col = data.frame(group = "a", row.names = "M1"),
      annotation_colors = list(group = c(a = "#496389"))
    )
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
