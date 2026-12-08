library(Seurat)

for (assay_version in c("v3", "v5")) {
  options(Seurat.object.assay.version = assay_version)

  # Create a dummy Seurat object
  set.seed(37)
  object <-
    CreateSeuratObject(
      counts = matrix(
        c(
          rpois(100000, 40),
          rpois(100000, 5)
        )[sample(1:200000, 200000)],
        nrow = 100,
        ncol = 2000,
        dimnames = list(
          paste0("Feature", 1:100),
          paste0("Cell", 1:2000)
        )
      ) |>
        as("dgCMatrix")
    ) |>
    AddMetaData(
      metadata = data.frame(
        sample = rep(c("A", "B"), each = 1000),
        sample_type = rep(
          c("Unstimulated", "Stimulated"),
          each = 500,
          times = 2
        ),
        row.names = paste0("Cell", 1:2000)
      )
    )

  test_that("DensityScatterPlot works as expected", {
    # No facetting, no gating
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts"
      )
    )

    # Other colors
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        colors = c("blue", "red")
      )
    )

    # Marginal density
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        margin_density = T,
        coord_fixed = F
      )
    )

    # Facetting by two variables
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        facet_vars = c("sample", "sample_type"),
        scale_density = F
      )
    )

    # Single common gate
    plot_gate <-
      tibble(
        xmin = 20,
        xmax = 70,
        ymin = 20,
        ymax = 50
      )

    # No facetting
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle"
      )
    )

    # Unequal axes
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle",
        equal_axes = FALSE,
        coord_fixed = TRUE,
      )
    )

    # Facetting by one variable
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        facet_vars = "sample",
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle"
      )
    )

    # Gating by one variable
    plot_gate <-
      tibble(
        xmin = c(20, 25),
        xmax = c(70, 70),
        ymin = c(20, 25),
        ymax = c(70, 50),
        sample = c("A", "B")
      )

    # Facetting by one variable
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        facet_vars = "sample",
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle"
      )
    )

    # Facetting by two variables
    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        facet_vars = c("sample", "sample_type"),
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle"
      )
    )

    # Multiple gates
    plot_gate <-
      tibble(
        xmin = c(-1, 21, -1),
        xmax = c(20, 71, 18),
        ymin = c(-1, 21, -1),
        ymax = c(70, 60, 18)
      )

    expect_no_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        facet_vars = c("sample", "sample_type"),
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle"
      )
    )

    # Test plot_gate list format and quadrant gates
    test_that("DensityScatterPlot handles new gate formats correctly", {
      rect_gate <- tibble(
        xmin = 20,
        xmax = 70,
        ymin = 20,
        ymax = 50
      )


      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = rect_gate,
          gate_type = "rectangle"
        )
      )

      # Quadrant gate
      quad_gate <- tibble(
        x = 30,
        y = 40
      )

      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = quad_gate,
          gate_type = "quadrant"
        )
      )

      # Quadrant gate with faceting
      quad_gate_faceted <- tibble(
        x = c(30, 35),
        y = c(40, 45),
        sample = c("A", "B")
      )

      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          facet_vars = "sample",
          layer = "counts",
          plot_gate = quad_gate_faceted,
          gate_type = "quadrant"
        )
      )

      # Test annotation_params
      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = quad_gate,
          gate_type = "quadrant",
          annotation_params = list(
            color = "red",
            size = 4,
            fontface = "bold"
          )
        )
      )

      # Absolute cell counts in gate annotations
      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = rect_gate,
          gate_type = "rectangle",
          gate_stat = "count"
        )
      )

      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = quad_gate,
          gate_type = "quadrant",
          gate_stat = "count"
        )
      )

      # Frequency remains the default / explicit option
      expect_no_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = rect_gate,
          gate_type = "rectangle",
          gate_stat = "frequency"
        )
      )

      # Verify label format and geom_label usage
      p_freq <- DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = rect_gate,
        gate_type = "rectangle",
        gate_stat = "frequency"
      )
      p_count <- DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = rect_gate,
        gate_type = "rectangle",
        gate_stat = "count"
      )

      label_layers_freq <- which(vapply(
        p_freq$layers,
        function(l) inherits(l$geom, "GeomLabel"),
        logical(1)
      ))
      label_layers_count <- which(vapply(
        p_count$layers,
        function(l) inherits(l$geom, "GeomLabel"),
        logical(1)
      ))
      expect_true(length(label_layers_freq) >= 1)
      expect_true(length(label_layers_count) >= 1)

      freq_labels <- p_freq$layers[[label_layers_freq[1]]]$data$label
      count_labels <- p_count$layers[[label_layers_count[1]]]$data$label
      expect_true(all(grepl("%$", freq_labels)))
      expect_true(all(grepl("^[0-9]+$", count_labels)))
    })

    test_that("DensityScatterPlot errors correctly for invalid inputs", {
      # Invalid gate type
      expect_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = tibble(x = 30, y = 40),
          gate_type = "invalid_type"
        )
      )

      # Invalid gate_stat
      expect_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = tibble(x = 30, y = 40),
          gate_type = "quadrant",
          gate_stat = "invalid_stat"
        )
      )

      # Missing gate_type argument
      expect_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = tibble(x = 30, y = 40)
        )
      )

      # Missing required columns for quadrant gate
      expect_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = tibble(x = 30),
          gate_type = "quadrant"
        )
      )

      # Missing required columns for rectangle gate
      expect_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = tibble(xmin = 20, xmax = 70),
          gate_type = "rectangle"
        )
      )

      # Invalid annotation_params (not a list)
      expect_error(
        DensityScatterPlot(
          object,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          plot_gate = quad_gate,
          gate_type = "quadrant",
          annotation_params = "invalid"
        )
      )
    })

    # Expected errors

    plot_gate <-
      tibble(
        xmin = c(20, 25),
        xmax = c(70, 70),
        ymin = c(20, 25),
        ymax = c(70, 50),
        sample = c("A", "B")
      )

    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "FeatureNotHere",
        marker2 = "Feature2",
        layer = "counts"
      )
    )
    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        colors = c("#Not a hex code", "#Not a color name")
      )
    )
    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        colors = c("brown")
      )
    )
    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        facet_vars = c("sample", "sample_type", "sample_type")
      )
    )
    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        facet_vars = c("sample", "columnNotHere")
      )
    )
    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = 20),
        gate_type = "rectangle"
      )
    )
    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        facet_vars = NULL,
        layer = "counts",
        plot_gate = plot_gate
      )
    )

    bad_gate <-
      tibble(
        xmin = 20,
        xmax = -70,
        ymin = 20,
        ymax = 50
      )

    expect_error(
      DensityScatterPlot(
        object,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = bad_gate,
        gate_type = "rectangle"
      )
    )
  })

  test_that("Rectangle gates accept open edges", {
    object_open <- object
    counts <- GetAssayData(object_open, layer = "counts")
    counts["Feature1", "Cell1"] <- 1e7
    counts["Feature2", "Cell1"] <- -1e7
    object_open <- SetAssayData(object_open, layer = "counts", new.data = counts)

    plot_gate <- tibble(
      xmin = 0,
      xmax = Inf,
      ymin = -Inf,
      ymax = 30
    )

    p <- expect_no_warning(
      DensityScatterPlot(
        object_open,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle",
        gate_stat = "count"
      )
    )
    expect_s3_class(p, "ggplot")

    rect_idx <- which(vapply(
      p$layers,
      function(layer) inherits(layer$geom, "GeomRect"),
      logical(1)
    ))
    rect_coords <- unlist(
      p$layers[[rect_idx]]$data[, c("xmin", "xmax", "ymin", "ymax")],
      use.names = FALSE
    )
    expect_true(all(is.finite(rect_coords)))

    label_idx <- which(vapply(
      p$layers,
      function(layer) inherits(layer$geom, "GeomLabel"),
      logical(1)
    ))
    label_data <- p$layers[[label_idx[1]]]$data
    expect_true(all(is.finite(c(label_data$x, label_data$y))))

    marker_data <- FetchData(
      object_open,
      vars = c("Feature1", "Feature2"),
      layer = "counts"
    )
    inside_open <- marker_data$Feature1 >= plot_gate$xmin &
      marker_data$Feature2 <= plot_gate$ymax
    inside_stand_in <- marker_data$Feature1 >= plot_gate$xmin &
      marker_data$Feature1 <= 1e6 &
      marker_data$Feature2 >= -1e6 &
      marker_data$Feature2 <= plot_gate$ymax
    expect_true(any(
      marker_data$Feature1 > 1e6 &
        marker_data$Feature2 < -1e6 &
        inside_open
    ))
    expect_gt(sum(inside_open), sum(inside_stand_in))
    expect_equal(as.numeric(label_data$label), as.numeric(sum(inside_open)))
  })

  test_that("Open rectangle edges meet the panel", {
    set.seed(1)
    n_cells <- 40
    counts <- matrix(
      c(runif(n_cells, 0, 10), runif(n_cells, 0, 100)),
      nrow = 2,
      byrow = TRUE,
      dimnames = list(
        c("Feature1", "Feature2"),
        paste0("Cell", seq_len(n_cells))
      )
    ) |>
      as("dgCMatrix")
    object_asym <- CreateSeuratObject(counts = counts)

    rect_data <- function(p) {
      idx <- which(vapply(
        p$layers,
        function(layer) inherits(layer$geom, "GeomRect"),
        logical(1)
      ))
      p$layers[[idx[1]]]$data
    }
    panel_ranges <- function(p) {
      params <- ggplot_build(p)$layout$panel_params[[1]]
      list(x = params$x.range, y = params$y.range)
    }

    # Shared axes: x data stops at 10, but the panel follows y out to 100.
    p_equal <- expect_no_warning(
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = 20, xmax = Inf, ymin = 0, ymax = 40),
        gate_type = "rectangle",
        grid_n = 25
      )
    )
    rect_equal <- rect_data(p_equal)
    panel_equal <- panel_ranges(p_equal)
    expect_equal(as.numeric(rect_equal$xmin), 20)
    expect_equal(as.numeric(rect_equal$xmax), panel_equal$x[2])
    expect_gt(as.numeric(rect_equal$xmax), 10)
    expect_gt(as.numeric(rect_equal$xmax), as.numeric(rect_equal$xmin))

    # Free axes: a finite edge outside the data still expands the panel.
    p_free <- expect_no_warning(
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = 30, xmax = Inf, ymin = -Inf, ymax = 40),
        gate_type = "rectangle",
        equal_axes = FALSE,
        coord_fixed = FALSE,
        grid_n = 25
      )
    )
    rect_free <- rect_data(p_free)
    panel_free <- panel_ranges(p_free)
    expect_equal(as.numeric(rect_free$xmin), 30)
    expect_equal(as.numeric(rect_free$xmax), panel_free$x[2])
    expect_equal(as.numeric(rect_free$ymin), panel_free$y[1])
    expect_equal(as.numeric(rect_free$ymax), 40)
    expect_gt(as.numeric(rect_free$xmax), as.numeric(rect_free$xmin))

    # One axis fully open: the finite edge on the other axis still trains.
    p_open_y <- expect_no_warning(
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = 30, xmax = Inf, ymin = -Inf, ymax = Inf),
        gate_type = "rectangle",
        equal_axes = FALSE,
        coord_fixed = FALSE,
        grid_n = 25
      )
    )
    rect_open_y <- rect_data(p_open_y)
    panel_open_y <- panel_ranges(p_open_y)
    expect_equal(as.numeric(rect_open_y$xmin), 30)
    expect_equal(as.numeric(rect_open_y$xmax), panel_open_y$x[2])
    expect_equal(as.numeric(rect_open_y$ymin), panel_open_y$y[1])
    expect_equal(as.numeric(rect_open_y$ymax), panel_open_y$y[2])
    expect_gt(as.numeric(rect_open_y$xmax), as.numeric(rect_open_y$xmin))

    p_open_x <- expect_no_warning(
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = -Inf, xmax = Inf, ymin = 150, ymax = Inf),
        gate_type = "rectangle",
        equal_axes = FALSE,
        coord_fixed = FALSE,
        grid_n = 25
      )
    )
    rect_open_x <- rect_data(p_open_x)
    panel_open_x <- panel_ranges(p_open_x)
    expect_equal(as.numeric(rect_open_x$ymin), 150)
    expect_equal(as.numeric(rect_open_x$ymax), panel_open_x$y[2])
    expect_equal(as.numeric(rect_open_x$xmin), panel_open_x$x[1])
    expect_equal(as.numeric(rect_open_x$xmax), panel_open_x$x[2])
    expect_gt(as.numeric(rect_open_x$ymax), as.numeric(rect_open_x$ymin))

    gate_count <- function(p) {
      idx <- which(vapply(
        p$layers,
        function(layer) inherits(layer$geom, "GeomLabel"),
        logical(1)
      ))
      as.numeric(p$layers[[idx[1]]]$data$label)
    }
    plot_open <- function(plot_gate) {
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = plot_gate,
        gate_type = "rectangle",
        gate_stat = "count",
        equal_axes = FALSE,
        coord_fixed = FALSE,
        grid_n = 25
      )
    }
    bound_vals <- function(p) {
      as.numeric(rect_data(p)[1, c("xmin", "xmax", "ymin", "ymax")])
    }

    # NA matches the infinite edge, including a logical NA column.
    p_na <- expect_no_warning(plot_open(tibble(
      xmin = 0, xmax = NA, ymin = NA, ymax = 40
    )))
    p_inf <- expect_no_warning(plot_open(tibble(
      xmin = 0, xmax = Inf, ymin = -Inf, ymax = 40
    )))
    expect_equal(gate_count(p_na), gate_count(p_inf))
    expect_equal(bound_vals(p_na), bound_vals(p_inf))
    expect_true(all(is.finite(bound_vals(p_na))))

    p_na_all <- expect_no_warning(plot_open(tibble(
      xmin = NA, xmax = NA, ymin = NA, ymax = NA
    )))
    p_inf_all <- expect_no_warning(plot_open(tibble(
      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
    )))
    expect_equal(gate_count(p_na_all), n_cells)
    expect_equal(gate_count(p_na_all), gate_count(p_inf_all))
    expect_equal(bound_vals(p_na_all), bound_vals(p_inf_all))
    panel_all <- panel_ranges(p_na_all)
    expect_equal(
      bound_vals(p_na_all),
      c(panel_all$x[1], panel_all$x[2], panel_all$y[1], panel_all$y[2])
    )

    expect_error(
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = Inf, xmax = Inf, ymin = 0, ymax = 1),
        gate_type = "rectangle"
      )
    )
    expect_error(
      DensityScatterPlot(
        object_asym,
        marker1 = "Feature1",
        marker2 = "Feature2",
        layer = "counts",
        plot_gate = tibble(xmin = 0, xmax = -Inf, ymin = 0, ymax = -Inf),
        gate_type = "rectangle"
      )
    )
  })

  test_that("Marginal density panels align with scatter plot axes", {
    set.seed(1)
    n_asym <- 500
    counts_asym <- rbind(
      Feature1 = rpois(n_asym, 5),
      Feature2 = rpois(n_asym, 40)
    )
    colnames(counts_asym) <- paste0("Cell", seq_len(n_asym))
    obj_asym <- CreateSeuratObject(counts = counts_asym)

    for (eq in c(TRUE, FALSE)) {
      p <- suppressWarnings(
        DensityScatterPlot(
          obj_asym,
          marker1 = "Feature1",
          marker2 = "Feature2",
          layer = "counts",
          margin_density = TRUE,
          equal_axes = eq,
          coord_fixed = FALSE,
          grid_n = 25
        )
      )
      x_build <- ggplot2::ggplot_build(p[[1]])
      x_panel <- x_build$layout$panel_params[[1]]
      main_panel <- ggplot2::ggplot_build(p[[3]])$layout$panel_params[[1]]
      y_panel <- ggplot2::ggplot_build(p[[4]])$layout$panel_params[[1]]

      expect_equal(x_panel$x.range, main_panel$x.range)
      expect_equal(y_panel$y.range, main_panel$y.range)
      expect_equal(
        range(x_build$data[[1]]$x),
        range(counts_asym["Feature1", ])
      )
    }
  })
}
