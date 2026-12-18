scene_layout <- function() {
  tibble::tibble(
    x = c(0, 1, 2, 3, 5, 1, 4, 2),
    y = c(1, 0, 2, 1, 3, 4, 0, 5),
    z = c(0, 1, 0, 2, 1, 3, 2, 1),
    marker = c(1, 2, 3, 4, 5, NA, 2, 3),
    kind = c("p", "q", "p", "q", "p", "q", "p", "q"),
    grp = c("a", "a", "b", "b", "a", "b", "a", "b"),
    keep = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE)
  )
}

scene_spec <- function(table) {
  return(jsonlite::fromJSON(
    table$metadata[["pixelator.spec"]],
    simplifyVector = FALSE
  ))
}

# The points of a ggplot, in a fixed order, so two plots can be compared.
drawn_points <- function(plot) {
  layer <- ggplot2::ggplot_build(plot)$data[[1]]
  layer <- layer[order(layer$PANEL, layer$x, layer$y), ]
  return(layer[, c("PANEL", "x", "y", "colour", "size", "alpha")])
}

fixture <- function(name) {
  return(testthat::test_path("fixtures", "scene-v1", name))
}

# Arrow tables are changed in place, so work on a copy.
copy_table <- function(table) {
  copy <- table$SelectColumns(seq_len(table$num_columns) - 1L)
  copy$metadata <- table$metadata
  return(copy)
}

# The table with metadata changed, as another builder might have written it.
with_metadata <- function(table, ...) {
  copy <- copy_table(table)
  changes <- list(...)
  for (name in names(changes)) {
    copy$metadata[[name]] <- changes[[name]]
  }
  return(copy)
}

test_that("A built plot becomes a table with the protocol columns and types", {
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_grid(cols = grp) |>
    build_cell_plot()
  table <- cell_plot_to_arrow(built)

  expect_s3_class(table, "ArrowTabular")
  expect_equal(
    table$schema$names,
    c("x", "y", "z", "r", "g", "b", "size", "a", "panel_row", "panel_col", "cell")
  )
  types <- vapply(table$schema$fields, function(f) f$type$ToString(), "")
  expect_equal(
    unname(types),
    c(rep("float", 3), rep("uint8", 3), "float", "uint8", "uint16", "uint16", "uint32")
  )
  expect_equal(table$num_rows, 8L)
  expect_equal(table$metadata[["pixelator.spec_version"]], "1")
})

test_that("The spec carries the camera, cells, facets, theme, and color scale", {
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_grid(rows = kind, cols = grp) |>
    cell_annotation(title = "A title", subtitle = "Sub", legend_title = "Marker") |>
    build_cell_plot()
  spec <- scene_spec(cell_plot_to_arrow(built))

  expect_equal(spec$version, 1)
  expect_equal(spec$n_points, 8)
  expect_equal(spec$coords$space, "cell_normalised")
  expect_equal(spec$camera$initial, list(tilt = 90, orbit = 0, roll = 0))
  expect_true(spec$camera$depth_sizing)
  expect_equal(spec$cells[[1]]$n_points, 8)
  expect_equal(spec$facet$rows$levels, list("p", "q"))
  expect_equal(spec$facet$cols$levels, list("a", "b"))
  expect_equal(spec$theme$background, "#FFFFFF")
  expect_equal(spec$label$title, "A title")
  expect_equal(spec$label$legend_title, "Marker")
  expect_equal(spec$color$type, "continuous")
  expect_equal(spec$color$limits, list(1, 5))
  expect_equal(spec$color$n_missing, 1)
  expect_null(spec$light)
  expect_equal(spec$producer$name, "pixelatorR")
})

test_that("Coordinates are centered with a median distance of one", {
  built <- cell_plot(scene_layout()) |> build_cell_plot()
  table <- cell_plot_to_arrow(built)
  xyz <- cbind(
    as.vector(table$x),
    as.vector(table$y),
    as.vector(table$z)
  )
  expect_equal(unname(colMeans(xyz)), c(0, 0, 0), tolerance = 1e-6)
  expect_equal(stats::median(sqrt(rowSums(xyz^2))), 1, tolerance = 1e-6)
  cell <- scene_spec(table)$cells[[1]]
  original <- as.matrix(built$data[, c("x", "y", "z")])
  restored <- sweep(xyz / cell$scale, 2, unlist(cell$center), "+")
  expect_equal(unname(restored), unname(original), tolerance = 1e-5)
})

test_that("A scene survives the round trip and draws the same points", {
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_grid(rows = kind, cols = grp) |>
    cell_node_scale_color(colors = c("black", "white"), limits = c(0, 6)) |>
    cell_annotation(title = "Round trip") |>
    cell_theme(background_color = "#102030", text_color = "white") |>
    build_cell_plot()

  back <- cell_plot_from_arrow(cell_plot_to_arrow(built))

  expect_s3_class(back, "cell_plot_built")
  expect_equal(names(back), names(built))
  expect_equal(nrow(back$data), nrow(built$data))
  expect_equal(back$grid, built$grid)
  expect_equal(back$theme$background_color, "#102030")
  expect_equal(back$theme$text_color, "#FFFFFF")
  expect_equal(back$annotation$title, "Round trip")
  expect_equal(back$color$type, "continuous")
  expect_equal(back$color$limits, c(0, 6))
  expect_equal(back$color$colors, c("#000000", "#FFFFFF"))
  expect_equal(levels(back$data$kind), c("p", "q"))
  expect_equal(levels(back$data$grp), c("a", "b"))

  original <- drawn_points(.render_cell_plot_ggplot(built))
  rebuilt <- drawn_points(.render_cell_plot_ggplot(back))
  expect_equal(rebuilt$PANEL, original$PANEL)
  expect_equal(rebuilt$x, original$x, tolerance = 1e-5)
  expect_equal(rebuilt$y, original$y, tolerance = 1e-5)
  expect_equal(rebuilt$colour, original$colour)
  expect_equal(rebuilt$size, original$size, tolerance = 1e-5)
  expect_equal(rebuilt$alpha, original$alpha, tolerance = 1 / 255)
})

test_that("Positions come back in the original coordinates", {
  built <- cell_plot(scene_layout()) |> build_cell_plot()
  back <- cell_plot_from_arrow(cell_plot_to_arrow(built))
  key <- function(data) data[order(data$x, data$y, data$z), c("x", "y", "z")]
  expect_equal(
    as.data.frame(key(back$data)),
    as.data.frame(key(built$data)),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
})

test_that("Depth sizing follows the size mapping", {
  layout <- scene_layout()
  layout$abundance <- seq_len(nrow(layout))
  default <- cell_plot_to_arrow(cell_plot(layout))
  expect_true(scene_spec(default)$camera$depth_sizing)

  mapped <- cell_plot_to_arrow(cell_plot(layout, size = abundance))
  expect_false(scene_spec(mapped)$camera$depth_sizing)
  back <- cell_plot_from_arrow(mapped)
  expect_null(back$mapping$depth)
  expect_equal(
    sort(as.numeric(back$size$resolved)),
    sort(as.numeric(
      build_cell_plot(cell_plot(layout, size = abundance))$size$resolved
    )),
    tolerance = 1e-5
  )
})

test_that("The focal distance is carried in the scaled units", {
  built <- cell_plot(scene_layout()) |>
    cell_node_depth(focal_distance = 5) |>
    build_cell_plot()
  table <- cell_plot_to_arrow(built)
  spec <- scene_spec(table)
  expect_equal(
    spec$camera$focal_distance,
    5 * spec$cells[[1]]$scale
  )
  back <- cell_plot_from_arrow(table)
  expect_equal(back$depth$focal_distance, 5, tolerance = 1e-9)
})

test_that("A depth mapped to another column turns depth sizing off with a warning", {
  layout <- scene_layout()
  layout$deep <- rev(layout$z)
  built <- cell_plot(layout, depth = deep) |> build_cell_plot()
  expect_warning(
    table <- cell_plot_to_arrow(built),
    "Depth sizing is turned off"
  )
  expect_false(scene_spec(table)$camera$depth_sizing)
})

test_that("A constant color has no legend and keeps its color", {
  built <- cell_plot(scene_layout(), color = "#3A7BC8") |> build_cell_plot()
  table <- cell_plot_to_arrow(built)
  spec <- scene_spec(table)
  expect_null(spec$color$type)
  expect_null(spec$color$limits)
  expect_equal(spec$color$n_missing, 0)
  expect_equal(unique(as.vector(table$r)), 0x3A)

  back <- cell_plot_from_arrow(table)
  expect_null(back$color$type)
  expect_null(back$mapping$color)
  expect_equal(unique(back$color$resolved), "#3A7BC8")
})

test_that("A categorical scale carries levels, one color each, and missing counts", {
  layout <- scene_layout()
  layout$state <- c("u", "v", NA, "u", "v", "w", NA, "u")
  built <- cell_plot(layout, color = state) |> build_cell_plot()
  table <- cell_plot_to_arrow(built)
  spec <- scene_spec(table)
  expect_equal(spec$color$type, "categorical")
  expect_equal(spec$color$limits, list("u", "v", "w"))
  expect_length(spec$color$colors, 3)
  expect_equal(spec$color$n_missing, 2)

  back <- cell_plot_from_arrow(table)
  expect_equal(back$color$limits, c("u", "v", "w"))
  expect_named(back$color$colors, c("u", "v", "w"))
  original <- drawn_points(.render_cell_plot_ggplot(built))
  rebuilt <- drawn_points(.render_cell_plot_ggplot(back))
  expect_equal(rebuilt$colour, original$colour)
})

test_that("Baked illumination is carried as the colors drawn", {
  skip_if_not_installed("FNN")
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_illuminate(ambient_occlusion_k = 3L) |>
    build_cell_plot()
  table <- cell_plot_to_arrow(built)
  spec <- scene_spec(table)
  expect_false(spec$light$lock)
  expect_false("lit" %in% table$schema$names)
  expect_false(identical(built$color$illuminated, built$color$resolved))

  back <- cell_plot_from_arrow(table)
  original <- drawn_points(.render_cell_plot_ggplot(built))
  rebuilt <- drawn_points(.render_cell_plot_ggplot(back))
  expect_equal(rebuilt$colour, original$colour)
})

test_that("A locked light carries the unlit colors and the terms", {
  skip_if_not_installed("FNN")
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_grid(cols = grp) |>
    cell_illuminate(lock_light = TRUE, ambient_occlusion_k = 2L) |>
    build_cell_plot()
  table <- cell_plot_to_arrow(built)
  spec <- scene_spec(table)

  expect_true(spec$light$lock)
  expect_true(all(
    c("ur", "ug", "ub", "volume", "occlusion", "lit") %in% table$schema$names
  ))
  lock_types <- vapply(
    table$schema$fields[12:17],
    function(f) f$type$ToString(),
    ""
  )
  expect_equal(
    unname(lock_types),
    c("uint8", "uint8", "uint8", "float", "float", "uint8")
  )
  unlit <- toupper(grDevices::rgb(
    as.vector(table$ur), as.vector(table$ug), as.vector(table$ub),
    maxColorValue = 255
  ))
  expect_equal(unlit, toupper(built$color$resolved))
  volume <- as.vector(table$volume)
  expect_true(all(volume >= 0 & volume <= 1))

  # At the starting camera the reader keeps the colours in the message. The
  # shaded colours it returns are the r, g, b columns, not a fresh shading.
  at_start <- cell_plot_from_arrow(table)
  stored <- toupper(grDevices::rgb(
    as.vector(table$r), as.vector(table$g), as.vector(table$b),
    maxColorValue = 255
  ))
  expect_equal(at_start$color$illuminated, stored)
  expect_false(identical(at_start$color$illuminated, at_start$color$resolved))
})

test_that("Moving the camera of a locked light moves the lamp over the points", {
  skip_if_not_installed("FNN")
  layout <- tibble::tibble(
    x = stats::rnorm(60),
    y = stats::rnorm(60),
    z = stats::rnorm(60),
    marker = stats::runif(60)
  )
  set.seed(1)
  layout[] <- lapply(layout, function(column) stats::rnorm(60) + 0 * column)
  layout$marker <- stats::runif(60)
  table <- cell_plot(layout, color = marker) |>
    cell_illuminate(lock_light = TRUE, ambient_occlusion_k = 5L) |>
    cell_plot_to_arrow()

  start <- cell_plot_from_arrow(table)
  same <- cell_plot_from_arrow(table, camera = c(tilt = 90))
  turned <- cell_plot_from_arrow(table, camera = c(orbit = 70))
  expect_equal(same$color$illuminated, start$color$illuminated)
  expect_false(identical(turned$color$illuminated, start$color$illuminated))
  # The unlit colors stay the same set.
  expect_equal(sort(turned$color$resolved), sort(start$color$resolved))
})

test_that("shadow_colors cannot be locked and say so", {
  skip_if_not_installed("FNN")
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_illuminate(
      lock_light = TRUE,
      shadow_colors = c("black", "white"),
      ambient_occlusion_k = 3L
    ) |>
    build_cell_plot()
  expect_warning(
    table <- cell_plot_to_arrow(built),
    "shadow_colors"
  )
  expect_false(scene_spec(table)$light$lock)
})

test_that("A recipe is built on the way to the table", {
  recipe <- cell_plot(scene_layout(), color = marker)
  expect_equal(
    cell_plot_to_arrow(recipe)$num_rows,
    cell_plot_to_arrow(build_cell_plot(recipe))$num_rows
  )
  expect_error(cell_plot_to_arrow(list()), "cell_plot_built")
})

test_that("A scene file round trips in the stream and the file format", {
  built <- cell_plot(scene_layout(), color = marker) |>
    cell_grid(cols = grp) |>
    build_cell_plot()
  path <- tempfile(fileext = ".arrow")
  on.exit(unlink(path, force = TRUE), add = TRUE)
  expect_invisible(cell_plot_write_arrow(built, path))
  back <- cell_plot_read_arrow(path)
  expect_equal(
    drawn_points(.render_cell_plot_ggplot(back))$colour,
    drawn_points(.render_cell_plot_ggplot(built))$colour
  )

  table <- cell_plot_read_arrow(path, as_table = TRUE)
  expect_s3_class(table, "ArrowTabular")
  file_path <- tempfile(fileext = ".feather")
  on.exit(unlink(file_path, force = TRUE), add = TRUE)
  arrow::write_ipc_file(table, file_path)
  expect_equal(
    nrow(cell_plot_read_arrow(file_path)$data),
    nrow(built$data)
  )
  expect_error(cell_plot_read_arrow(file.path(tempdir(), "none.arrow")), "does not exist")
})

test_that("A file that is not Arrow is a clear error", {
  path <- tempfile(fileext = ".arrow")
  on.exit(unlink(path, force = TRUE), add = TRUE)
  writeLines("this is not arrow", path)
  expect_error(cell_plot_read_arrow(path), "not\\s+an Arrow IPC file")
})

test_that("Reading a scene checks it and names the first rule it breaks", {
  table <- cell_plot_to_arrow(
    cell_plot(scene_layout(), color = marker) |> cell_grid(cols = grp)
  )
  spec <- scene_spec(table)
  changed <- function(change) {
    modified <- spec
    change <- rlang::as_function(change)
    modified <- change(modified)
    return(with_metadata(
      table,
      pixelator.spec = jsonlite::toJSON(
        modified,
        auto_unbox = TRUE,
        null = "null",
        digits = NA
      )
    ))
  }

  expect_error(cell_plot_from_arrow(list()), "Arrow table")
  expect_error(
    cell_plot_from_arrow(with_metadata(table, pixelator.spec_version = "2")),
    "version 2 is not supported"
  )
  expect_error(
    cell_plot_from_arrow(with_metadata(table, pixelator.spec = "{nope")),
    "not valid JSON"
  )
  expect_error(
    cell_plot_from_arrow(changed(\(s) {
      s$n_points <- 99
      s
    })),
    "n_points"
  )
  expect_error(
    cell_plot_from_arrow(changed(\(s) {
      s$theme$background <- "white"
      s
    })),
    "theme.background"
  )
  expect_error(
    cell_plot_from_arrow(changed(\(s) {
      s$camera$focal_distance <- 0
      s
    })),
    "focal_distance"
  )
  expect_error(
    cell_plot_from_arrow(changed(\(s) {
      s$coords$space <- "pixels"
      s
    })),
    "coords.space"
  )
  expect_error(
    cell_plot_from_arrow(changed(\(s) {
      s$color$colors <- list()
      s
    })),
    "color.colors"
  )
  expect_error(
    cell_plot_from_arrow(changed(\(s) {
      s$facet$cols$levels <- list("a")
      s
    })),
    "panel_col points past"
  )
})

test_that("A missing metadata key, column, or type is named", {
  table <- cell_plot_to_arrow(cell_plot(scene_layout()))

  no_version <- copy_table(table)
  no_version$metadata[["pixelator.spec_version"]] <- NULL
  expect_error(cell_plot_from_arrow(no_version), "pixelator.spec_version metadata is missing")

  no_spec <- copy_table(table)
  no_spec$metadata[["pixelator.spec"]] <- NULL
  expect_error(cell_plot_from_arrow(no_spec), "pixelator.spec metadata is missing")

  keep <- match(setdiff(table$schema$names, "size"), table$schema$names) - 1L
  without_size <- table$SelectColumns(keep)
  without_size$metadata <- table$metadata
  expect_error(cell_plot_from_arrow(without_size), "column size is missing")

  wrong_type <- arrow::arrow_table(
    x = arrow::Array$create(as.vector(table$x), type = arrow::float64()),
    y = table$y, z = table$z, r = table$r, g = table$g, b = table$b,
    size = table$size, a = table$a, panel_row = table$panel_row,
    panel_col = table$panel_col, cell = table$cell
  )
  wrong_type$metadata <- table$metadata
  expect_error(cell_plot_from_arrow(wrong_type), "column x must be float")
})

test_that("A camera must be named with known angles", {
  table <- cell_plot_to_arrow(cell_plot(scene_layout()))
  expect_error(cell_plot_from_arrow(table, camera = c(1, 2)), "camera")
  expect_error(cell_plot_from_arrow(table, camera = c(spin = 1)), "camera")
})

# --- messages from Python -------------------------------------------------------------

test_that("Messages written by pixelator_plot are read and drawn", {
  for (name in c("python-basic.arrow", "python-faceted.arrow", "python-locked.arrow")) {
    built <- cell_plot_read_arrow(fixture(name))
    expect_s3_class(built, "cell_plot_built")
    plot <- ggplot2::autoplot(built)
    expect_s3_class(plot, "ggplot")
    expect_no_error(ggplot2::ggplot_build(plot))
  }
})

test_that("A Python message keeps its facets, labels, and legend", {
  faceted <- cell_plot_read_arrow(fixture("python-faceted.arrow"))
  expect_equal(faceted$grid, list(rows = "kind", cols = "group"))
  expect_equal(levels(faceted$data$group), c("a", "b", "c"))
  expect_equal(levels(faceted$data$kind), c("x", "y"))
  expect_equal(faceted$annotation$title, "Faceted")
  expect_equal(faceted$annotation$subtitle, "three groups, two kinds")
  expect_equal(faceted$color$type, "categorical")
  expect_equal(faceted$color$limits, c("a", "b", "c"))

  basic <- cell_plot_read_arrow(fixture("python-basic.arrow"))
  expect_equal(basic$color$type, "continuous")
  expect_equal(basic$annotation$legend_title, "Count")
  expect_null(basic$grid)
})

test_that("A tilted Python camera projects the points and sorts them by depth", {
  table <- cell_plot_read_arrow(fixture("python-basic.arrow"), as_table = TRUE)
  start <- unlist(scene_spec(table)$camera$initial)
  expect_equal(unname(start["tilt"]), 35)
  expect_equal(unname(start["orbit"]), 25)

  tilted <- cell_plot_from_arrow(table)
  expect_false(is.unsorted(tilted$data$z))

  xyz <- cbind(as.vector(table$x), as.vector(table$y), as.vector(table$z))
  axes <- .cell_scene_camera_axes(35, 25)
  expected_x <- sort(as.numeric(xyz %*% axes$right))
  expect_equal(sort(tilted$data$x), expected_x, tolerance = 1e-9)

  top_down <- cell_plot_from_arrow(table, camera = c(tilt = 90, orbit = 0))
  cell <- scene_spec(table)$cells[[1]]
  expect_equal(
    sort(top_down$data$x),
    sort(as.vector(table$x) / cell$scale + cell$center[[1]]),
    tolerance = 1e-9
  )
})

test_that("Rolling the camera turns the picture counter-clockwise", {
  xyz <- matrix(c(1, 0, 0), nrow = 1)
  turned <- .cell_scene_project(xyz, c(tilt = 90, orbit = 0, roll = 90))
  expect_equal(unname(turned[1, c("x", "y")]), c(0, 1), tolerance = 1e-12)
})

test_that("The locked Python fixture can be shaded for another camera", {
  skip_if_not_installed("FNN")
  start <- cell_plot_read_arrow(fixture("python-locked.arrow"))
  turned <- cell_plot_read_arrow(
    fixture("python-locked.arrow"),
    camera = c(orbit = 80)
  )
  expect_equal(start$illuminate$lock_light, TRUE)
  expect_false(identical(
    sort(start$color$illuminated),
    sort(turned$color$illuminated)
  ))
})

test_that("Locked light honors a nonzero camera.initial.roll", {
  skip_if_not_installed("FNN")
  set.seed(7)
  layout <- tibble::tibble(
    x = stats::rnorm(40),
    y = stats::rnorm(40),
    z = stats::rnorm(40),
    marker = stats::runif(40)
  )
  table <- cell_plot(layout, color = marker) |>
    cell_illuminate(lock_light = TRUE, ambient_occlusion_k = 5L) |>
    cell_plot_to_arrow()

  spec <- scene_spec(table)
  spec$camera$initial <- list(tilt = 35, orbit = 25, roll = 30)
  rolled_table <- with_metadata(
    table,
    pixelator.spec = jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null")
  )

  # Direct locked re-shading at camera == camera.initial must match baked r, g, b.
  df <- as.data.frame(rolled_table)
  xyz <- cbind(x = df$x, y = df$y, z = df$z)
  baked <- toupper(grDevices::rgb(df$r, df$g, df$b, maxColorValue = 255))
  unlit <- toupper(grDevices::rgb(df$ur, df$ug, df$ub, maxColorValue = 255))
  start_cam <- c(tilt = 35, orbit = 25, roll = 30)
  reshaded_start <- .cell_scene_shade(
    unlit = unlit,
    xyz = xyz,
    groups = list(seq_len(nrow(df))),
    terms = list(volume = df$volume, occlusion = df$occlusion),
    lit = df$lit == 1L,
    light = spec$light,
    camera = start_cam,
    start = start_cam
  )
  expect_equal(reshaded_start, baked)

  # At camera = NULL, cell_plot_from_arrow keeps baked colors and projects with initial roll.
  at_start <- cell_plot_from_arrow(rolled_table)
  expected_pos <- .cell_scene_project(xyz, start_cam)
  order_start <- order(expected_pos[, "z"])
  expect_equal(at_start$color$illuminated, baked[order_start])
  expect_equal(at_start$data$x, unname(expected_pos[order_start, "x"]), tolerance = 1e-12)
  expect_equal(at_start$data$y, unname(expected_pos[order_start, "y"]), tolerance = 1e-12)

  # At an overridden camera, points project with the overridden pose and re-shade consistently.
  override <- c(tilt = 60, orbit = -40, roll = 45)
  moved <- cell_plot_from_arrow(rolled_table, camera = override)
  expected_moved_pos <- .cell_scene_project(xyz, override)
  order_moved <- order(expected_moved_pos[, "z"])
  expected_moved_colors <- .cell_scene_shade(
    unlit = unlit,
    xyz = xyz,
    groups = list(seq_len(nrow(df))),
    terms = list(volume = df$volume, occlusion = df$occlusion),
    lit = df$lit == 1L,
    light = spec$light,
    camera = override,
    start = start_cam
  )
  expect_equal(moved$data$x, unname(expected_moved_pos[order_moved, "x"]), tolerance = 1e-12)
  expect_equal(moved$data$y, unname(expected_moved_pos[order_moved, "y"]), tolerance = 1e-12)
  expect_equal(moved$color$illuminated, expected_moved_colors[order_moved])
  expect_false(identical(moved$color$illuminated, at_start$color$illuminated))
})
