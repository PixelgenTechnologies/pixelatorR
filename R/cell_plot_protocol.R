# The scene protocol: a built cell plot as one Arrow table plus a JSON spec.
#
# The format is the same one pixelator_plot (Python) writes, so a scene built
# in either language can be drawn by either renderer, or by the JavaScript
# viewer or any future renderer. It is defined in docs/scene-protocol.md of the
# pixelator_plot repository. In short: per-point columns in Arrow, and
# everything else (camera, facets, theme, labels, colour scale, light) as JSON
# in the schema metadata key `pixelator.spec`.

.cell_scene_version <- 1L
.cell_scene_version_key <- "pixelator.spec_version"
.cell_scene_spec_key <- "pixelator.spec"

# One relative size unit is a millimetre, drawn at 96 pixels per inch.
.cell_scene_pixels_per_unit <- 96 / 25.4

# The starting camera of a plot built here: looking down the z axis, which is
# the view ggplot2 draws. Python's default is a tilted view instead.
.cell_scene_top_down <- c(tilt = 90, orbit = 0, roll = 0)

.cell_scene_column_types <- function() {
  list(
    x = arrow::float32(),
    y = arrow::float32(),
    z = arrow::float32(),
    r = arrow::uint8(),
    g = arrow::uint8(),
    b = arrow::uint8(),
    size = arrow::float32(),
    a = arrow::uint8(),
    panel_row = arrow::uint16(),
    panel_col = arrow::uint16(),
    cell = arrow::uint32()
  )
}

.cell_scene_lock_types <- function() {
  list(
    ur = arrow::uint8(),
    ug = arrow::uint8(),
    ub = arrow::uint8(),
    volume = arrow::float32(),
    occlusion = arrow::float32(),
    lit = arrow::uint8()
  )
}

#' Convert a built cell plot to an Arrow table
#'
#' Turns a cell plot into a scene message: one Arrow table holding a row per
#' point, with a JSON spec in the schema metadata. Everything a renderer needs
#' is in the message, so it can be drawn by the ggplot2 renderer
#' ([cell_plot_from_arrow()]), by the `pixelator_plot` Python package, or by
#' its JavaScript viewer.
#'
#' Coordinates are centered on the cell and scaled so the median distance from
#' the center is 1. The shift and factor are kept in the spec. Sizes are pixel
#' diameters before depth sizing, and the focal distance is in the scaled
#' units. The starting camera looks down the z axis.
#'
#' Illumination that is baked into the colors is carried as the colors drawn.
#' With `cell_illuminate(lock_light = TRUE)` the message also carries the
#' unlit colors and the volume and occlusion terms, so a renderer can move the
#' lamp with the camera. Not carried: `shadow_colors` (the plot is then baked
#' and not locked), a depth mapping that is not `z`, and the recipe itself
#' (columns, scales).
#'
#' @param object A `cell_plot` recipe or a `cell_plot_built` object.
#'
#' @return An [arrow::Table][arrow::arrow_table()] with the scene in its
#' schema metadata.
#'
#' @examples
#' layout <- tibble::tibble(
#'   x = c(0, 1, 2, 3),
#'   y = c(1, 0, 2, 1),
#'   z = c(0, 1, 0, 2),
#'   marker = c(1, 2, 3, 4)
#' )
#' scene <- cell_plot(layout, color = marker) |>
#'   build_cell_plot() |>
#'   cell_plot_to_arrow()
#' scene$num_rows
#'
#' @seealso [cell_plot_from_arrow()], [cell_plot_write_arrow()]
#' @export
cell_plot_to_arrow <- function(object) {
  if (inherits(object, "cell_plot")) {
    object <- build_cell_plot(object)
  }
  assert_class(object, "cell_plot_built", arg = "object")

  scene <- .cell_scene_from_built(object)
  table <- do.call(arrow::arrow_table, scene$columns)
  table$metadata[[.cell_scene_version_key]] <- as.character(
    .cell_scene_version
  )
  table$metadata[[.cell_scene_spec_key]] <- .cell_scene_json(scene$spec)
  return(table)
}

#' Convert an Arrow scene back to a built cell plot
#'
#' Reads a scene message, whether it was written by [cell_plot_to_arrow()] or
#' by another builder such as the `pixelator_plot` Python package, and returns a
#' `cell_plot_built` object that the ggplot2 renderer can draw with
#' [ggplot2::autoplot()].
#'
#' The message is checked first. The returned object holds what the message
#' carries: positions, the colors to draw, sizes, opacity, facets, theme,
#' labels, and the color scale for the legend. It does not hold the recipe it
#' came from, so `mapping` names the columns of the returned data and the
#' scales cannot be retrained.
#'
#' The plot is drawn from the camera. A message from this package looks down the z
#' axis, which is the view ggplot2 draws, so positions are restored to the
#' original coordinates. Any other camera, such as a tilted view from Python,
#' projects the points onto the screen plane, and the positions are then in
#' the scaled units of the message. A locked light is recomputed for the
#' camera.
#'
#' @param object An [arrow::Table][arrow::arrow_table()] with the scene in its
#' schema metadata.
#' @param camera Optional named numeric vector with any of `tilt`, `orbit`, and
#' `roll`, in degrees. Missing angles keep the camera of the message.
#'
#' @return A `cell_plot_built` object.
#'
#' @examples
#' layout <- tibble::tibble(
#'   x = c(0, 1, 2, 3),
#'   y = c(1, 0, 2, 1),
#'   z = c(0, 1, 0, 2),
#'   marker = c(1, 2, 3, 4)
#' )
#' scene <- cell_plot(layout, color = marker) |>
#'   cell_plot_to_arrow()
#' built <- cell_plot_from_arrow(scene)
#' ggplot2::autoplot(built)
#'
#' @seealso [cell_plot_to_arrow()], [cell_plot_read_arrow()]
#' @export
cell_plot_from_arrow <- function(object, camera = NULL) {
  scene <- .cell_scene_read(object)
  return(.cell_scene_to_built(scene, camera = camera))
}

#' Write a cell plot as an Arrow scene file
#'
#' Writes the scene message of [cell_plot_to_arrow()] to an Arrow IPC stream
#' file. The file can be read by [cell_plot_read_arrow()], by the
#' `pixelator_plot` Python package, and by its JavaScript viewer.
#'
#' @param object A `cell_plot` recipe, a `cell_plot_built` object, or the
#' Arrow table from [cell_plot_to_arrow()].
#' @param path The file to write.
#'
#' @return `path`, invisibly.
#'
#' @seealso [cell_plot_read_arrow()]
#' @export
cell_plot_write_arrow <- function(object, path) {
  assert_single_value(path, type = "string", arg = "path")
  table <- if (inherits(object, "ArrowTabular")) {
    .cell_scene_read(object)
    object
  } else {
    cell_plot_to_arrow(object)
  }
  arrow::write_ipc_stream(table, path)
  return(invisible(path))
}

#' Read a scene file as a built cell plot
#'
#' Reads an Arrow IPC file (stream or file format) written by
#' [cell_plot_write_arrow()], by `pixelator_plot`, or by any other builder of
#' the scene protocol, and returns a `cell_plot_built` object.
#'
#' @param path The file to read.
#' @param camera Optional camera angles. See [cell_plot_from_arrow()].
#' @param as_table When `TRUE`, return the checked Arrow table instead.
#'
#' @return A `cell_plot_built` object, or an Arrow table.
#'
#' @seealso [cell_plot_from_arrow()], [cell_plot_write_arrow()]
#' @export
cell_plot_read_arrow <- function(path, camera = NULL, as_table = FALSE) {
  assert_single_value(path, type = "string", arg = "path")
  if (!file.exists(path)) {
    cli::cli_abort(c("x" = "The scene file {.file {path}} does not exist."))
  }
  magic <- readBin(path, what = "raw", n = 6L)
  table <- tryCatch(
    if (identical(magic, charToRaw("ARROW1"))) {
      arrow::read_ipc_file(path, as_data_frame = FALSE)
    } else {
      arrow::read_ipc_stream(path, as_data_frame = FALSE)
    },
    error = function(error) {
      cli::cli_abort(
        c("x" = "{.file {path}} is not an Arrow IPC file: {conditionMessage(error)}"),
        call = NULL
      )
    }
  )
  if (as_table) {
    .cell_scene_read(table)
    return(table)
  }
  return(cell_plot_from_arrow(table, camera = camera))
}

#' Draw a built cell plot with ggplot2
#'
#' @param object A `cell_plot_built` object, such as the one returned by
#' [cell_plot_from_arrow()].
#' @param ... Unused.
#'
#' @return A `ggplot` object.
#'
#' @export
autoplot.cell_plot_built <- function(object, ...) {
  return(.render_cell_plot_ggplot(object))
}

# --- building the message ------------------------------------------------------------

.cell_scene_from_built <- function(object) {
  mapping <- object$mapping
  data <- object$data
  n <- nrow(data)
  if (n < 1L) {
    cli::cli_abort(c("x" = "The scene has no points to draw."))
  }

  xyz <- cbind(
    x = as.numeric(data[[mapping$x]]),
    y = as.numeric(data[[mapping$y]]),
    z = as.numeric(data[[mapping$z]])
  )
  if (any(!is.finite(xyz))) {
    cli::cli_abort(
      c("x" = "Columns {.field x}, {.field y}, and {.field z} must hold only finite values.")
    )
  }
  normalised <- .cell_scene_normalise(xyz)

  depth_sizing <- .cell_scene_depth_sizing(object)
  focal <- (object$depth$focal_distance %||% .cell_plot_default_focal_distance) *
    normalised$scale

  rendered <- .cell_scene_hex_vector(.cell_plot_rendered_colors(object), n)
  unlit <- .cell_scene_hex_vector(object$color$resolved, n)

  light <- .cell_scene_light(object)
  panels <- .cell_scene_panels(object, n)
  lock_terms <- NULL
  if (!is.null(light) && light$lock) {
    lock_terms <- .cell_scene_terms(
      normalised$xyz,
      panel_rows = panels$groups,
      k = object$illuminate$ambient_occlusion_k,
      need_occlusion = light$weights[[3]] > 0
    )
    lit <- .cell_scene_lit(object, n, panels$groups)
    rendered <- .cell_scene_shade(
      unlit = unlit,
      xyz = normalised$xyz,
      groups = panels$groups,
      terms = lock_terms,
      lit = lit,
      light = light,
      camera = .cell_scene_top_down
    )
  }

  sizes <- rep_len(object$size$resolved, n) * .cell_scene_pixels_per_unit
  alpha <- rep_len(object$alpha$resolved, n)
  shaded <- .cell_scene_channels(rendered)
  columns <- list(
    x = arrow::Array$create(normalised$xyz[, "x"], type = arrow::float32()),
    y = arrow::Array$create(normalised$xyz[, "y"], type = arrow::float32()),
    z = arrow::Array$create(normalised$xyz[, "z"], type = arrow::float32()),
    r = arrow::Array$create(shaded[, 1], type = arrow::uint8()),
    g = arrow::Array$create(shaded[, 2], type = arrow::uint8()),
    b = arrow::Array$create(shaded[, 3], type = arrow::uint8()),
    size = arrow::Array$create(sizes, type = arrow::float32()),
    a = arrow::Array$create(
      as.integer(round(alpha * 255)),
      type = arrow::uint8()
    ),
    panel_row = arrow::Array$create(panels$row, type = arrow::uint16()),
    panel_col = arrow::Array$create(panels$col, type = arrow::uint16()),
    cell = arrow::Array$create(rep(0L, n), type = arrow::uint32())
  )
  if (!is.null(lock_terms)) {
    unlit_channels <- .cell_scene_channels(unlit)
    columns$ur <- arrow::Array$create(unlit_channels[, 1], type = arrow::uint8())
    columns$ug <- arrow::Array$create(unlit_channels[, 2], type = arrow::uint8())
    columns$ub <- arrow::Array$create(unlit_channels[, 3], type = arrow::uint8())
    columns$volume <- arrow::Array$create(lock_terms$volume, type = arrow::float32())
    columns$occlusion <- arrow::Array$create(
      lock_terms$occlusion,
      type = arrow::float32()
    )
    columns$lit <- arrow::Array$create(as.integer(lit), type = arrow::uint8())
  }

  spec <- list(
    version = .cell_scene_version,
    n_points = n,
    coords = list(space = "cell_normalised"),
    camera = list(
      initial = as.list(.cell_scene_top_down),
      depth_sizing = depth_sizing,
      focal_distance = focal
    ),
    cells = list(list(
      index = 0L,
      key = NULL,
      n_points = n,
      center = I(normalised$center),
      scale = normalised$scale
    )),
    facet = panels$facet,
    theme = .cell_scene_theme(object$theme),
    label = .cell_scene_label(object),
    color = .cell_scene_color(object),
    light = light,
    producer = list(name = "pixelatorR", version = .cell_scene_version_of_package())
  )
  return(list(columns = columns, spec = spec))
}

# Shift each cell to its centroid and scale so the median distance is 1.
.cell_scene_normalise <- function(xyz) {
  center <- colMeans(xyz)
  centered <- sweep(xyz, 2, center)
  median_distance <- stats::median(sqrt(rowSums(centered^2)))
  scale <- if (median_distance > 0) 1 / median_distance else 1
  return(list(
    xyz = centered * scale,
    center = unname(center),
    scale = scale
  ))
}

.cell_scene_depth_sizing <- function(object) {
  depth <- object$mapping$depth
  if (is.null(depth) || !is.null(object$mapping$size)) {
    return(FALSE)
  }
  if (!identical(depth, object$mapping$z)) {
    cli::cli_warn(
      c(
        "!" = paste(
          "The scene protocol sizes points by the depth along the camera,",
          "and {.field depth} is mapped to {.field {depth}},",
          "not {.field {object$mapping$z}}."
        ),
        "i" = "Depth sizing is turned off in the scene."
      )
    )
    return(FALSE)
  }
  return(TRUE)
}

.cell_scene_hex_vector <- function(colors, n) {
  return(toupper(.cell_colors_to_hex(rep_len(colors, n))))
}

# Hex colors to an n x 3 integer matrix of 0-255 channels.
.cell_scene_channels <- function(hex) {
  return(t(grDevices::col2rgb(hex)))
}

.cell_scene_theme <- function(theme) {
  hex <- function(color) toupper(.cell_colors_to_hex(color))
  return(list(
    background = hex(theme$background_color),
    text_color = hex(theme$text_color),
    text_size = as.numeric(theme$text_size),
    strip_background = hex(theme$strip_background_color)
  ))
}

.cell_scene_label <- function(object) {
  annotation <- object$annotation
  title <- annotation$title
  subtitle <- annotation$subtitle
  legend <- .cell_plot_legend_title(object)
  if (is.null(title) && is.null(subtitle) && is.null(legend)) {
    return(NULL)
  }
  return(list(
    title = title,
    subtitle = subtitle,
    legend_title = legend
  ))
}

.cell_scene_color <- function(object) {
  color <- object$color
  if (is.null(color$type)) {
    return(list(
      type = NULL,
      colors = I(.cell_scene_hex_vector(color$resolved[[1]], 1L)),
      limits = NULL,
      na_color = NULL,
      n_missing = 0L
    ))
  }
  values <- color$values
  missing <- if (identical(color$type, "continuous")) {
    is.na(values)
  } else {
    is.na(values) | !(as.character(values) %in% color$limits)
  }
  limits <- if (identical(color$type, "continuous")) {
    I(as.numeric(color$limits))
  } else {
    I(as.character(color$limits))
  }
  return(list(
    type = color$type,
    colors = I(toupper(.cell_colors_to_hex(unname(color$colors)))),
    limits = limits,
    na_color = toupper(.cell_colors_to_hex(color$na_color)),
    n_missing = as.integer(sum(missing))
  ))
}

# Panel positions, from the grid columns. The levels keep unused factor levels
# and give missing values a last level called NA, as the facets are drawn.
.cell_scene_panels <- function(object, n) {
  grid <- object$grid
  data <- object$data
  rows <- .cell_scene_axis(data, grid$rows, n, axis_name = "rows", limit = 10L)
  cols <- .cell_scene_axis(data, grid$cols, n, axis_name = "cols", limit = 20L)
  facet <- if (is.null(rows$axis) && is.null(cols$axis)) {
    NULL
  } else {
    list(rows = rows$axis, cols = cols$axis)
  }
  # Rows of one panel, for lighting. One group per non-empty panel.
  groups <- unname(split(seq_len(n), paste(rows$index, cols$index)))
  return(list(
    row = rows$index,
    col = cols$index,
    facet = facet,
    groups = groups
  ))
}

.cell_scene_axis <- function(data, column, n, axis_name, limit) {
  if (is.null(column)) {
    return(list(axis = NULL, index = rep(0L, n)))
  }
  values <- data[[column]]
  levels <- .cell_plot_facet_levels(values)
  labels <- vapply(levels, .cell_plot_facet_label, character(1))
  if (length(labels) > limit) {
    cli::cli_abort(
      c(
        "x" = "The scene protocol allows at most {limit} facet {axis_name} levels.",
        "i" = "Column {.field {column}} has {length(labels)} levels."
      )
    )
  }
  value_labels <- ifelse(is.na(values), "NA", as.character(values))
  index <- match(value_labels, labels) - 1L
  return(list(
    axis = list(name = column, levels = I(unname(labels))),
    index = as.integer(index)
  ))
}

.cell_scene_light <- function(object) {
  specification <- object$illuminate
  if (is.null(specification)) {
    return(NULL)
  }
  lock <- isTRUE(specification$lock_light)
  if (lock && !is.null(specification$shadow_colors)) {
    cli::cli_warn(
      c(
        "!" = "{.arg shadow_colors} has no equivalent in the scene protocol.",
        "i" = "The scene carries the baked colors and the light is not locked."
      )
    )
    lock <- FALSE
  }
  direction <- .normalize_cell_direction(
    specification$light_direction,
    argument = "light_direction"
  )
  return(list(
    lock = lock,
    direction = I(as.numeric(direction)),
    weights = I(c(
      specification$directional_light_weight,
      specification$volume_shading_weight,
      specification$ambient_occlusion_weight
    )),
    ambient = specification$ambient_intensity,
    saturation_boost = specification$saturation_boost,
    clamp_quantiles = I(as.numeric(specification$clamp_quantiles))
  ))
}

# Which rows are shaded: a mapped color that is not missing, the mask, and a
# panel of at least two points.
.cell_scene_lit <- function(object, n, groups) {
  lit <- rep(TRUE, n)
  if (!is.null(object$color$values)) {
    lit <- lit & !is.na(object$color$values)
  }
  mask <- object$mapping$illumination_mask
  if (!is.null(mask)) {
    lit <- lit & as.logical(object$data[[mask]])
  }
  for (rows in groups) {
    if (length(rows) < 2L) {
      lit[rows] <- FALSE
    }
  }
  return(lit)
}

# The volume and occlusion terms of each panel, from the scaled coordinates.
# Both are rescaled to 0-1 over the panel. A panel of one point carries 0.5.
.cell_scene_terms <- function(xyz, panel_rows, k, need_occlusion = TRUE) {
  n <- nrow(xyz)
  volume <- rep(0.5, n)
  occlusion <- rep(0.5, n)
  for (rows in panel_rows) {
    if (length(rows) < 2L) {
      next
    }
    coordinates <- xyz[rows, , drop = FALSE]
    volume[rows] <- .cell_volume_illumination(coordinates)
    if (need_occlusion) {
      occlusion[rows] <- .cell_ambient_occlusion_illumination(
        coordinates,
        k = min(k %||% 20L, length(rows) - 1L)
      )
    }
  }
  return(list(volume = volume, occlusion = occlusion))
}

.cell_scene_json <- function(spec) {
  return(as.character(jsonlite::toJSON(
    spec,
    auto_unbox = TRUE,
    null = "null",
    na = "null",
    digits = NA
  )))
}

.cell_scene_version_of_package <- function() {
  return(tryCatch(
    as.character(utils::packageVersion("pixelatorR")),
    error = function(error) "unknown"
  ))
}

# --- camera and shading --------------------------------------------------------------

# Right, up, and toward axes of the camera in cell coordinates. At zero tilt and
# orbit the camera is on the -y axis looking along +y, with +x to the right and
# +z up. Tilt 90 looks down the z axis. Larger toward is nearer.
.cell_scene_camera_axes <- function(tilt, orbit) {
  phi <- tilt * pi / 180
  theta <- orbit * pi / 180
  return(list(
    right = c(cos(theta), -sin(theta), 0),
    up = c(sin(phi) * sin(theta), sin(phi) * cos(theta), cos(phi)),
    toward = c(
      -sin(theta) * cos(phi),
      -cos(theta) * cos(phi),
      sin(phi)
    )
  ))
}

# Points in screen coordinates for a camera: columns right, up, toward, with
# the points rolled counter-clockwise about the view axis by `roll` degrees.
.cell_scene_project <- function(xyz, camera) {
  axes <- .cell_scene_camera_axes(camera[["tilt"]], camera[["orbit"]])
  u <- as.numeric(xyz %*% axes$right)
  v <- as.numeric(xyz %*% axes$up)
  w <- as.numeric(xyz %*% axes$toward)
  angle <- camera[["roll"]] * pi / 180
  rolled_u <- u * cos(angle) - v * sin(angle)
  rolled_v <- u * sin(angle) + v * cos(angle)
  return(cbind(x = rolled_u, y = rolled_v, z = w))
}

# Shaded colors of the rows for a camera. The lamp is fixed to the view of the
# message's own starting camera. Rows that are not lit keep their unlit color.
.cell_scene_shade <- function(
  unlit,
  xyz,
  groups,
  terms,
  lit,
  light,
  camera,
  start = .cell_scene_top_down
) {
  base_axes <- .cell_scene_camera_axes(start[["tilt"]], start[["orbit"]])
  direction <- as.numeric(light$direction)
  lamp <- c(
    sum(direction * base_axes$right),
    sum(direction * base_axes$up),
    sum(direction * base_axes$toward)
  )
  screen <- .cell_scene_project(xyz, camera)
  along <- as.numeric(screen %*% lamp)
  weights <- as.numeric(light$weights)
  shaded <- unlit
  for (rows in groups) {
    if (length(rows) < 2L) {
      next
    }
    combined <- .cell_combine_illumination(
      directional = .cell_safe_rescale(along[rows]),
      volume = terms$volume[rows],
      ambient = terms$occlusion[rows],
      weights = weights,
      clamp_quantiles = as.numeric(light$clamp_quantiles),
      normalize_weights = TRUE
    )
    mask <- .cell_normalize_illumination(combined)
    chosen <- lit[rows]
    if (!any(chosen)) {
      next
    }
    target <- rows[chosen]
    shaded[target] <- .cell_apply_hsv_illumination(
      unlit[target],
      illumination = mask[chosen],
      ambient_intensity = light$ambient,
      saturation_boost = light$saturation_boost
    )
  }
  return(toupper(shaded))
}

# --- reading the message -------------------------------------------------------------

# Abort with a plain-words message. `template` is a cli string that reads local
# variables of the caller.
.cell_scene_fail <- function(template, .envir = parent.frame()) {
  detail <- cli::format_inline(template, .envir = .envir)
  cli::cli_abort(c("x" = "Invalid scene: {detail}"), call = NULL)
}

# Check an Arrow table against the protocol and return its pieces: the parsed
# spec, the columns as R vectors, and the table.
.cell_scene_read <- function(table) {
  if (!inherits(table, "ArrowTabular")) {
    cli::cli_abort(
      c("x" = "A scene must be an Arrow table, not {.cls {class(table)[[1]]}}.")
    )
  }
  if (inherits(table, "RecordBatch")) {
    table <- arrow::as_arrow_table(table)
  }
  metadata <- table$metadata
  version_key <- .cell_scene_version_key
  spec_key <- .cell_scene_spec_key
  supported <- .cell_scene_version
  version <- metadata[[version_key]]
  if (is.null(version)) {
    .cell_scene_fail("{version_key} metadata is missing")
  }
  if (!identical(version, as.character(supported))) {
    .cell_scene_fail(
      "spec version {version} is not supported, this reader supports version {supported}"
    )
  }
  raw <- metadata[[spec_key]]
  if (is.null(raw)) {
    .cell_scene_fail("{spec_key} metadata is missing")
  }
  spec <- tryCatch(
    jsonlite::fromJSON(raw, simplifyVector = FALSE),
    error = function(error) {
      .cell_scene_fail("the spec is not valid JSON: {conditionMessage(error)}")
    }
  )
  if (!is.list(spec) || is.null(names(spec))) {
    .cell_scene_fail("the spec must be a JSON object")
  }
  .cell_scene_check_spec(spec)
  columns <- .cell_scene_check_table(table, spec)
  return(list(spec = spec, columns = columns, table = table))
}

.cell_scene_is_number <- function(value) {
  return(is.numeric(value) && length(value) == 1L && is.finite(value))
}

.cell_scene_is_hex <- function(value) {
  return(is.character(value) && length(value) == 1L && grepl("^#[0-9A-Fa-f]{6}$", value))
}

.cell_scene_numbers <- function(value, name, size) {
  if (
    !is.list(value) ||
      length(value) != size ||
      !all(vapply(value, .cell_scene_is_number, logical(1)))
  ) {
    .cell_scene_fail("{name} must be {size} numbers")
  }
}

.cell_scene_section <- function(spec, name) {
  if (!(name %in% names(spec))) {
    .cell_scene_fail("{name} is missing")
  }
  return(spec[[name]])
}

.cell_scene_check_spec <- function(spec) {
  if (!isTRUE(spec$version == .cell_scene_version)) {
    .cell_scene_fail("version must be 1")
  }
  n_points <- spec$n_points
  if (!.cell_scene_is_number(n_points) || n_points < 1 || n_points != round(n_points)) {
    .cell_scene_fail("n_points must be an integer of at least 1")
  }
  coords <- .cell_scene_section(spec, "coords")
  if (!identical(coords$space, "cell_normalised")) {
    .cell_scene_fail("coords.space must be 'cell_normalised'")
  }
  .cell_scene_check_camera(.cell_scene_section(spec, "camera"))
  .cell_scene_check_cells(.cell_scene_section(spec, "cells"), n_points)
  .cell_scene_check_facet(.cell_scene_section(spec, "facet"))
  .cell_scene_check_theme(.cell_scene_section(spec, "theme"))
  .cell_scene_check_label(.cell_scene_section(spec, "label"))
  .cell_scene_check_color(.cell_scene_section(spec, "color"))
  .cell_scene_check_light(.cell_scene_section(spec, "light"))
  return(invisible(spec))
}

.cell_scene_check_camera <- function(camera) {
  initial <- camera$initial
  ok <- is.list(initial) &&
    all(vapply(
      c("tilt", "orbit", "roll"),
      function(name) .cell_scene_is_number(initial[[name]]),
      logical(1)
    ))
  if (!ok) {
    .cell_scene_fail("camera.initial needs numbers for tilt, orbit, and roll")
  }
  if (!is.logical(camera$depth_sizing) || length(camera$depth_sizing) != 1L) {
    .cell_scene_fail("camera.depth_sizing must be true or false")
  }
  if (
    camera$depth_sizing &&
      !(.cell_scene_is_number(camera$focal_distance) && camera$focal_distance > 0)
  ) {
    .cell_scene_fail("camera.focal_distance must be above 0 when depth_sizing is on")
  }
}

.cell_scene_check_cells <- function(cells, n_points) {
  if (!is.list(cells) || length(cells) == 0L) {
    .cell_scene_fail("cells needs at least one entry")
  }
  total <- 0
  for (position in seq_along(cells)) {
    cell <- cells[[position]]
    if (!identical(as.numeric(cell$index), as.numeric(position - 1L))) {
      .cell_scene_fail("cells[{position - 1L}].index must be {position - 1L}")
    }
    count <- cell$n_points
    if (!.cell_scene_is_number(count) || count < 1 || count != round(count)) {
      .cell_scene_fail("cells[{position - 1L}].n_points must be an integer of at least 1")
    }
    total <- total + count
  }
  if (total != n_points) {
    .cell_scene_fail("the cells' n_points must add up to n_points")
  }
}

.cell_scene_check_facet <- function(facet) {
  if (is.null(facet)) {
    return(invisible())
  }
  if (!is.list(facet) || !all(c("rows", "cols") %in% names(facet))) {
    .cell_scene_fail("facet must be null or have rows and cols")
  }
  if (is.null(facet$rows) && is.null(facet$cols)) {
    .cell_scene_fail("facet needs rows or cols")
  }
  limits <- c(rows = 10L, cols = 20L)
  for (axis_name in names(limits)) {
    axis <- facet[[axis_name]]
    if (is.null(axis)) {
      next
    }
    if (!is.list(axis)) {
      .cell_scene_fail("facet.{axis_name} needs a name and text levels")
    }
    levels <- axis$levels
    if (
      !is.character(axis$name) ||
        !is.list(levels) ||
        !all(vapply(levels, is.character, logical(1)))
    ) {
      .cell_scene_fail("facet.{axis_name} needs a name and text levels")
    }
    limit <- limits[[axis_name]]
    if (length(levels) < 1L || length(levels) > limit) {
      .cell_scene_fail("facet.{axis_name} needs 1 to {limit} levels")
    }
  }
}

.cell_scene_check_theme <- function(theme) {
  if (!is.list(theme)) {
    .cell_scene_fail("theme must be an object")
  }
  for (name in c("background", "text_color", "strip_background")) {
    if (!.cell_scene_is_hex(theme[[name]])) {
      .cell_scene_fail("theme.{name} must be a #RRGGBB colour")
    }
  }
  if (!(.cell_scene_is_number(theme$text_size) && theme$text_size > 0)) {
    .cell_scene_fail("theme.text_size must be above 0")
  }
}

.cell_scene_check_label <- function(label) {
  if (is.null(label)) {
    return(invisible())
  }
  if (!is.list(label)) {
    .cell_scene_fail("label must be null or an object")
  }
  for (name in c("title", "subtitle", "legend_title")) {
    value <- label[[name]]
    if (!is.null(value) && !(is.character(value) && length(value) == 1L)) {
      .cell_scene_fail("label.{name} must be text or null")
    }
  }
}

.cell_scene_check_color <- function(color) {
  if (!is.list(color)) {
    .cell_scene_fail("color must be an object")
  }
  type <- color$type
  if (!is.null(type) && !(type %in% c("continuous", "categorical"))) {
    .cell_scene_fail("color.type must be continuous, categorical, or null")
  }
  colors <- color$colors
  if (!is.list(colors) || length(colors) == 0L) {
    .cell_scene_fail("color.colors needs at least one colour")
  }
  for (position in seq_along(colors)) {
    if (!.cell_scene_is_hex(colors[[position]])) {
      .cell_scene_fail("color.colors[{position - 1L}] must be a #RRGGBB colour")
    }
  }
  if (!is.null(color$na_color) && !.cell_scene_is_hex(color$na_color)) {
    .cell_scene_fail("color.na_color must be a #RRGGBB colour or null")
  }
  n_missing <- color$n_missing
  if (!.cell_scene_is_number(n_missing) || n_missing < 0) {
    .cell_scene_fail("color.n_missing must be a whole number")
  }
  limits <- color$limits
  if (is.null(type)) {
    if (!is.null(limits)) {
      .cell_scene_fail("color.limits must be null for a constant colour")
    }
  } else if (type == "continuous") {
    .cell_scene_numbers(limits, "color.limits", 2L)
  } else {
    if (!is.list(limits) || !all(vapply(limits, is.character, logical(1)))) {
      .cell_scene_fail("color.limits must be the levels for a categorical scale")
    }
    if (length(limits) != length(colors)) {
      .cell_scene_fail("a categorical scale needs one colour per level")
    }
  }
}

.cell_scene_check_light <- function(light) {
  if (is.null(light)) {
    return(invisible())
  }
  if (!is.list(light) || !is.logical(light$lock) || length(light$lock) != 1L) {
    .cell_scene_fail("light.lock must be true or false")
  }
  .cell_scene_numbers(light$direction, "light.direction", 3L)
  .cell_scene_numbers(light$weights, "light.weights", 3L)
  weights <- unlist(light$weights)
  if (min(weights) < 0 || sum(weights) <= 0) {
    .cell_scene_fail("light.weights must not be negative and must add up to above 0")
  }
  ambient <- light$ambient
  if (!(.cell_scene_is_number(ambient) && ambient >= 0 && ambient <= 1)) {
    .cell_scene_fail("light.ambient must be from 0 to 1")
  }
  boost <- light$saturation_boost
  if (!(.cell_scene_is_number(boost) && boost >= 0)) {
    .cell_scene_fail("light.saturation_boost must be at least 0")
  }
  .cell_scene_numbers(light$clamp_quantiles, "light.clamp_quantiles", 2L)
  quantiles <- unlist(light$clamp_quantiles)
  if (!(quantiles[[1]] >= 0 && quantiles[[1]] < quantiles[[2]] && quantiles[[2]] <= 1)) {
    .cell_scene_fail("light.clamp_quantiles must increase, from 0 to 1")
  }
}

# Check the columns and pull them out as R vectors.
.cell_scene_check_table <- function(table, spec) {
  wanted <- .cell_scene_column_types()
  if (isTRUE(spec$light$lock)) {
    wanted <- c(wanted, .cell_scene_lock_types())
  }
  schema <- table$schema
  columns <- list()
  for (name in names(wanted)) {
    field <- schema$GetFieldByName(name)
    if (is.null(field)) {
      .cell_scene_fail("column {name} is missing")
    }
    if (!field$type$Equals(wanted[[name]])) {
      .cell_scene_fail(
        "column {name} must be {wanted[[name]]$ToString()}, not {field$type$ToString()}"
      )
    }
    columns[[name]] <- as.vector(table$GetColumnByName(name))
  }
  if (table$num_rows != spec$n_points) {
    .cell_scene_fail(
      "n_points is {spec$n_points} but the table has {table$num_rows} rows"
    )
  }
  cell <- columns$cell
  if (max(cell) >= length(spec$cells)) {
    .cell_scene_fail("column cell points past the end of cells")
  }
  counts <- tabulate(cell + 1L, nbins = length(spec$cells))
  for (entry in spec$cells) {
    if (counts[[entry$index + 1L]] != entry$n_points) {
      .cell_scene_fail("cells[{entry$index}].n_points does not match the table")
    }
  }
  facet <- spec$facet
  for (axis in c("rows", "cols")) {
    levels <- if (is.null(facet[[axis]])) 1L else length(facet[[axis]]$levels)
    column <- if (axis == "rows") columns$panel_row else columns$panel_col
    if (max(column) >= max(1L, levels)) {
      column_name <- if (axis == "rows") "panel_row" else "panel_col"
      .cell_scene_fail(
        "column {column_name} points past the end of the facet levels"
      )
    }
  }
  return(columns)
}

# --- building the object back ----------------------------------------------------------

.cell_scene_to_built <- function(scene, camera = NULL) {
  spec <- scene$spec
  columns <- scene$columns
  n <- spec$n_points

  start <- unlist(spec$camera$initial)[c("tilt", "orbit", "roll")]
  view <- start
  if (!is.null(camera)) {
    if (
      !is.numeric(camera) ||
        is.null(names(camera)) ||
        !all(names(camera) %in% names(start))
    ) {
      cli::cli_abort(
        c("x" = "{.arg camera} must be named with {.val tilt}, {.val orbit}, or {.val roll}.")
      )
    }
    view[names(camera)] <- camera
  }
  moved <- !isTRUE(all.equal(unname(view), unname(start)))

  xyz <- cbind(x = columns$x, y = columns$y, z = columns$z)
  one_cell <- length(spec$cells) == 1L
  cell <- spec$cells[[1]]
  restorable <- one_cell &&
    !is.null(cell$center) &&
    !is.null(cell$scale) &&
    isTRUE(all.equal(unname(view), unname(.cell_scene_top_down)))

  unlit_hex <- NULL
  shaded <- toupper(grDevices::rgb(
    columns$r, columns$g, columns$b,
    maxColorValue = 255
  ))
  light <- spec$light
  locked <- isTRUE(light$lock)
  groups <- unname(split(seq_len(n), paste(columns$panel_row, columns$panel_col)))
  if (locked) {
    unlit_hex <- toupper(grDevices::rgb(
      columns$ur, columns$ug, columns$ub,
      maxColorValue = 255
    ))
    if (moved) {
      shaded <- .cell_scene_shade(
        unlit = unlit_hex,
        xyz = xyz,
        groups = groups,
        terms = list(volume = columns$volume, occlusion = columns$occlusion),
        lit = columns$lit == 1L,
        light = light,
        camera = view,
        start = start
      )
    }
  }

  scale <- if (restorable) cell$scale else 1
  focal <- spec$camera$focal_distance
  if (restorable) {
    center <- unlist(cell$center)
    positions <- sweep(xyz / scale, 2, center, "+")
    focal <- focal / scale
  } else {
    positions <- .cell_scene_project(xyz, view)
  }
  colnames(positions) <- c("x", "y", "z")

  # Far points first, so near points are drawn on top of them.
  order_rows <- order(positions[, "z"])

  facet <- spec$facet
  coordinate_names <- c("x", "y", "z")
  facet_names <- c(facet$rows$name, facet$cols$name)
  if (any(coordinate_names %in% facet_names)) {
    coordinate_names <- paste0(".", coordinate_names)
  }
  data <- tibble::as_tibble(stats::setNames(
    list(positions[, "x"], positions[, "y"], positions[, "z"]),
    coordinate_names
  ))
  grid <- NULL
  if (!is.null(facet)) {
    grid <- list(rows = NULL, cols = NULL)
    for (axis in c("rows", "cols")) {
      if (is.null(facet[[axis]])) {
        next
      }
      levels <- unlist(facet[[axis]]$levels)
      index <- if (axis == "rows") columns$panel_row else columns$panel_col
      data[[facet[[axis]]$name]] <- factor(
        levels[index + 1L],
        levels = unique(levels)
      )
      grid[axis] <- list(facet[[axis]]$name)
    }
  }
  data <- data[order_rows, , drop = FALSE]
  shaded <- shaded[order_rows]
  unlit_hex <- unlit_hex[order_rows]

  label <- spec$label
  annotation <- list(
    title = label$title,
    subtitle = label$subtitle,
    legend_title = label$legend_title
  )
  type <- spec$color$type
  color <- .cell_scene_built_color(
    spec$color,
    resolved = if (locked) unlit_hex else shaded,
    illuminated = if (locked) shaded else NULL
  )
  depth_sizing <- isTRUE(spec$camera$depth_sizing)
  size_units <- columns$size[order_rows] / .cell_scene_pixels_per_unit
  alpha_units <- columns$a[order_rows] / 255

  mapping <- list(
    x = coordinate_names[[1]],
    y = coordinate_names[[2]],
    z = coordinate_names[[3]],
    depth = if (depth_sizing) coordinate_names[[3]] else NULL,
    color = if (is.null(type)) NULL else (annotation$legend_title %||% "color"),
    size = NULL,
    alpha = NULL,
    illumination_mask = NULL,
    arrange = coordinate_names[[3]]
  )
  illuminate <- NULL
  if (!is.null(light)) {
    illuminate <- list(
      clamp_quantiles = as.numeric(unlist(light$clamp_quantiles)),
      directional_light_weight = light$weights[[1]],
      volume_shading_weight = light$weights[[2]],
      ambient_occlusion_weight = light$weights[[3]],
      ambient_occlusion_k = 20L,
      ambient_intensity = light$ambient,
      saturation_boost = light$saturation_boost,
      shadow_colors = NULL,
      light_direction = as.numeric(unlist(light$direction)),
      lock_light = locked
    )
  }
  theme <- spec$theme
  built <- structure(
    list(
      data = data,
      mapping = mapping,
      constant = list(color = NULL, size = NULL, alpha = NULL),
      grid = grid,
      color = color,
      size = list(
        sizes = NULL,
        limits = NULL,
        values = NULL,
        resolved = size_units
      ),
      depth = list(focal_distance = focal),
      alpha = list(
        alphas = NULL,
        limits = NULL,
        values = NULL,
        resolved = alpha_units
      ),
      theme = list(
        background_color = theme$background,
        strip_background_color = theme$strip_background,
        text_color = theme$text_color,
        text_size = theme$text_size
      ),
      annotation = annotation,
      illuminate = illuminate,
      coord = NULL
    ),
    class = "cell_plot_built"
  )
  return(built)
}

.cell_scene_built_color <- function(color, resolved, illuminated) {
  type <- color$type
  colors <- toupper(unlist(color$colors))
  limits <- NULL
  if (identical(type, "continuous")) {
    limits <- as.numeric(unlist(color$limits))
  } else if (identical(type, "categorical")) {
    limits <- as.character(unlist(color$limits))
    names(colors) <- limits
  }
  scale <- list(
    colors = colors,
    limits = limits,
    na_color = color$na_color,
    type = type,
    values = NULL,
    resolved = resolved
  )
  scale["illuminated"] <- list(illuminated)
  return(scale)
}
