#' Normalise user-supplied marker categories
#'
#' Checks the annotation table. The package does not know where the
#' categories came from. Colours are resolved later, from the markers that
#' are actually drawn.
#'
#' @param marker_annotations Data frame with a marker column and one column per
#' category track.
#' @param annotation_marker_col Column that identifies markers.
#' @param annotation_side Axes to annotate. \code{NULL} means the caller left
#' the argument unset.
#' @param call Environment used for error messages.
#'
#' @return A list with marker ids, track values, level order, and sides.
#' Marker ids are kept separate from the track values so a track may be
#' named \code{marker}.
#'
#' @noRd
.normalize_marker_annotations <- function(
  marker_annotations,
  annotation_marker_col,
  annotation_side,
  call = rlang::caller_env()
) {
  assert_class(marker_annotations, "data.frame", call = call)
  assert_single_value(annotation_marker_col, type = "string", call = call)
  if (is.null(annotation_side)) {
    annotation_side <- c("row", "column")
  }
  annotation_side <- rlang::arg_match(
    annotation_side,
    values = c("row", "column"),
    multiple = TRUE,
    error_call = call
  )
  annotation_side <- c("row", "column")[c("row", "column") %in% annotation_side]

  if (is.grouped_df(marker_annotations)) {
    marker_annotations <- marker_annotations |> ungroup()
  }
  assert_col_in_data(annotation_marker_col, marker_annotations, call = call)
  if (nrow(marker_annotations) == 0) {
    cli::cli_abort(
      "{.arg marker_annotations} must contain at least one marker.",
      call = call
    )
  }

  track_names <- setdiff(colnames(marker_annotations), annotation_marker_col)
  if (length(track_names) == 0) {
    cli::cli_abort(
      c(
        "x" = "{.arg marker_annotations} has no category tracks.",
        "i" = paste(
          "Add at least one column besides",
          "{.val {annotation_marker_col}}."
        )
      ),
      call = call
    )
  }
  max_tracks <- 6L
  if (length(track_names) > max_tracks) {
    cli::cli_abort(
      c(
        "x" = paste(
          "{.arg marker_annotations} has {length(track_names)} tracks,",
          "and the maximum is {max_tracks}."
        ),
        "i" = "Keep the category columns that should be read next to the heatmap."
      ),
      call = call
    )
  }

  marker_values <- marker_annotations[[annotation_marker_col]]
  if (!(is.character(marker_values) || is.factor(marker_values))) {
    cli::cli_abort(
      c(
        "x" = "{.arg {annotation_marker_col}} must be a character vector or a factor.",
        "i" = "Column {.val {annotation_marker_col}} is {.cls {class(marker_values)}}."
      ),
      call = call
    )
  }
  marker_values <- as.character(marker_values)
  if (any(is.na(marker_values) | !nzchar(marker_values))) {
    cli::cli_abort(
      "{.arg {annotation_marker_col}} cannot contain missing or empty marker names.",
      call = call
    )
  }
  duplicated_markers <- unique(marker_values[duplicated(marker_values)])
  if (length(duplicated_markers) > 0) {
    cli::cli_abort(
      c(
        "x" = "Each marker can appear only once in {.arg marker_annotations}.",
        "i" = "Duplicated markers: {.val {head(duplicated_markers, 5)}}."
      ),
      call = call
    )
  }

  values <- list()
  level_order <- list()
  for (track in track_names) {
    parsed <- .annotation_track_values(
      marker_annotations[[track]],
      track,
      call = call
    )
    values[[track]] <- parsed$values
    level_order[[track]] <- parsed$levels
  }

  return(list(
    markers = marker_values,
    values = values,
    level_order = level_order,
    track_names = track_names,
    sides = annotation_side
  ))
}

#' Coerce one category track to character labels
#'
#' @param column Track values.
#' @param track Track name, used in errors.
#' @param call Environment used for error messages.
#'
#' @return A list with character \code{values} and the category \code{levels}
#' in legend order.
#'
#' @noRd
.annotation_track_values <- function(column, track, call = rlang::caller_env()) {
  if (is.factor(column)) {
    track_levels <- levels(column)
    present <- unique(as.character(column[!is.na(column)]))
    track_levels <- track_levels[track_levels %in% present]
    column <- as.character(column)
  } else if (is.character(column) || is.logical(column)) {
    column <- as.character(column)
    track_levels <- unique(column[!is.na(column)])
  } else {
    cli::cli_abort(
      c(
        "x" = "Track {.val {track}} must be a character, factor, or logical vector.",
        "i" = paste(
          "A track holds one category label per marker.",
          "Column {.val {track}} is {.cls {class(column)}}."
        )
      ),
      call = call
    )
  }
  if (length(track_levels) == 0) {
    cli::cli_abort(
      "Track {.val {track}} has no category labels.",
      call = call
    )
  }
  return(list(values = column, levels = track_levels))
}

#' Build axis annotation tables
#'
#' Category levels come from markers on the axes that are drawn. A label that
#' exists only on a hidden axis is left out of the legend. Markers absent from
#' the heatmap are ignored. Markers with no label are drawn in grey.
#'
#' @param spec Output of \code{.normalize_marker_annotations()}.
#' @param vertical_markers Marker order on the vertical axis.
#' @param horizontal_markers Marker order on the horizontal axis.
#' @param annotation_colors Optional named list of named colour vectors.
#' @param call Environment used for error messages.
#'
#' @return A list with \code{vertical} and \code{horizontal} data frames (or
#' \code{NULL} when that side was not requested), shared \code{colors},
#' \code{track_names}, and \code{sides}.
#'
#' @noRd
.marker_annotation_frames <- function(
  spec,
  vertical_markers,
  horizontal_markers,
  annotation_colors = NULL,
  call = rlang::caller_env()
) {
  on_heatmap <- unique(c(vertical_markers, horizontal_markers))
  drawn <- character()
  if ("row" %in% spec$sides) {
    drawn <- c(drawn, vertical_markers)
  }
  if ("column" %in% spec$sides) {
    drawn <- c(drawn, horizontal_markers)
  }
  drawn <- unique(drawn)

  unused <- setdiff(spec$markers, on_heatmap)
  if (length(unused) > 0) {
    cli::cli_warn(
      c(
        "!" = paste(
          "{length(unused)} annotation marker{?s} {?is/are} not in the heatmap",
          "and {?is/are} ignored."
        ),
        "i" = "Examples: {.val {head(unused, 5)}}."
      )
    )
  }
  if (length(intersect(spec$markers, drawn)) == 0) {
    cli::cli_warn(
      paste(
        "No markers in {.arg marker_annotations} match the annotated axes.",
        "Category bars will be shown as missing."
      )
    )
  }

  shown <- .annotation_levels_shown(spec, drawn, call = call)
  colors <- .resolve_annotation_colors(shown, annotation_colors, call = call)
  vertical <- NULL
  horizontal <- NULL
  if ("row" %in% spec$sides) {
    vertical <- .axis_annotation_frame(vertical_markers, spec, shown)
  }
  if ("column" %in% spec$sides) {
    horizontal <- .axis_annotation_frame(horizontal_markers, spec, shown)
  }
  return(list(
    vertical = vertical,
    horizontal = horizontal,
    colors = colors,
    track_names = spec$track_names,
    sides = spec$sides
  ))
}

#' Category levels visible on the annotated axes
#'
#' @param spec Output of \code{.normalize_marker_annotations()}.
#' @param markers Markers on the axes that are annotated.
#' @param call Environment used for error messages.
#'
#' @return A named list of category levels, with \code{missing} appended when
#' a drawn marker has no label.
#'
#' @noRd
.annotation_levels_shown <- function(spec, markers, call = rlang::caller_env()) {
  idx <- match(markers, spec$markers)
  shown <- list()
  for (track in spec$track_names) {
    values <- spec$values[[track]][idx]
    present <- unique(values[!is.na(values)])
    levels <- spec$level_order[[track]]
    levels <- levels[levels %in% present]
    if (any(is.na(values))) {
      if ("missing" %in% levels) {
        cli::cli_abort(
          c(
            "x" = "Track {.val {track}} already uses the category {.val missing}.",
            "i" = "Rename that category so markers without a label can be shown as missing."
          ),
          call = call
        )
      }
      levels <- c(levels, "missing")
      attr(levels, "synthetic_missing") <- TRUE
    }
    shown[[track]] <- levels
  }
  return(shown)
}

#' Resolve category colours for the levels that are drawn
#'
#' A level named \code{missing} is painted \code{grey80} only when it was added
#' for markers with no label. A category the user actually named \code{missing}
#' keeps a normal colour.
#'
#' @param levels Named list of category levels. A vector may carry
#'   \code{synthetic_missing} when the grey placeholder was appended.
#' @param annotation_colors Optional named list of named colour vectors.
#' @param call Environment used for error messages.
#'
#' @return A named list of named colour vectors.
#'
#' @noRd
.resolve_annotation_colors <- function(
  levels,
  annotation_colors,
  call = rlang::caller_env()
) {
  if (!is.null(annotation_colors)) {
    assert_class(annotation_colors, "list", call = call)
    color_names <- names(annotation_colors)
    if (is.null(color_names) || any(!nzchar(color_names))) {
      cli::cli_abort(
        "{.arg annotation_colors} must be a named list, with one entry per track.",
        call = call
      )
    }
    unknown <- setdiff(color_names, names(levels))
    if (length(unknown) > 0) {
      cli::cli_abort(
        c(
          "x" = "{.arg annotation_colors} has no matching track for {.val {unknown}}.",
          "i" = "Track columns are {.val {names(levels)}}."
        ),
        call = call
      )
    }
  }

  palette <- c(
    "#496389", "#E05573", "#4D988D", "#BF9871",
    "#1B9E8A", "#E24B7E", "#1F395F", "#FFC950"
  )
  colors <- list()
  start <- 0L
  for (track in names(levels)) {
    synthetic_missing <- isTRUE(attr(levels[[track]], "synthetic_missing"))
    named_levels <- levels[[track]]
    if (synthetic_missing) {
      named_levels <- setdiff(named_levels, "missing")
    }
    user_colors <- if (is.null(annotation_colors)) NULL else annotation_colors[[track]]
    if (is.null(user_colors)) {
      idx <- (seq_along(named_levels) + start - 1L) %% length(palette) + 1L
      track_colors <- stats::setNames(palette[idx], named_levels)
      start <- start + length(named_levels)
    } else {
      if (is.null(names(user_colors)) || any(!nzchar(names(user_colors)))) {
        cli::cli_abort(
          "Colours in {.arg annotation_colors} must be named by category.",
          call = call
        )
      }
      assert_valid_color(user_colors, n = 1, arg = "annotation_colors", call = call)
      missing_levels <- setdiff(named_levels, names(user_colors))
      if (length(missing_levels) > 0) {
        cli::cli_abort(
          c(
            "x" = paste(
              "{.arg annotation_colors} is missing colours for",
              "{.val {track}} categor{?y/ies}: {.val {missing_levels}}."
            )
          ),
          call = call
        )
      }
      track_colors <- user_colors[named_levels]
    }
    if (synthetic_missing) {
      track_colors <- c(track_colors, stats::setNames("grey80", "missing"))
    }
    colors[[track]] <- track_colors
  }
  return(colors)
}

#' One annotation data frame for a heatmap axis
#'
#' @param markers Marker order on the axis.
#' @param spec Output of \code{.normalize_marker_annotations()}.
#' @param shown Category levels for each track, including \code{missing}.
#'
#' @return A data frame with one column per track and marker row names.
#'
#' @noRd
.axis_annotation_frame <- function(markers, spec, shown) {
  idx <- match(markers, spec$markers)
  columns <- lapply(spec$track_names, function(track) {
    values <- spec$values[[track]][idx]
    values[is.na(values)] <- "missing"
    return(factor(values, levels = shown[[track]]))
  })
  frame <- as.data.frame(columns, stringsAsFactors = FALSE, check.names = FALSE)
  colnames(frame) <- spec$track_names
  rownames(frame) <- markers
  return(frame)
}

#' Arguments that add category bars to a tile heatmap
#'
#' \code{ComplexHeatmap::pheatmap()} reverses annotation columns before drawing
#' them, which places the first track next to the heatmap. The frames are
#' passed through in track order.
#'
#' @param frames Output of \code{.marker_annotation_frames()}, or \code{NULL}.
#'
#' @return A list of \code{pheatmap} annotation arguments.
#'
#' @noRd
.heatmap_annotation_args <- function(frames) {
  if (is.null(frames)) {
    return(list())
  }
  args <- list(annotation_colors = frames$colors)
  if (!is.null(frames$vertical)) {
    args$annotation_row <- frames$vertical
  }
  if (!is.null(frames$horizontal)) {
    args$annotation_col <- frames$horizontal
  }
  return(args)
}

#' Hide a duplicate legend when both axes show the same categories
#'
#' The column legend stays when it includes a category the row legend does
#' not. \code{pheatmap()} drops unused factor levels, so hiding that legend
#' would leave a column-only colour with no legend entry.
#'
#' @param heatmap A ComplexHeatmap \code{Heatmap} object.
#' @param frames Output of \code{.marker_annotation_frames()}.
#'
#' @return The heatmap, with a duplicate column-annotation legend hidden when
#' the two axes show the same categories.
#'
#' @noRd
.dedupe_heatmap_annotation_legends <- function(heatmap, frames) {
  top <- heatmap@top_annotation
  left <- heatmap@left_annotation
  if (is.null(top) || is.null(left)) {
    return(heatmap)
  }
  if (length(top@anno_list) == 0 || length(left@anno_list) == 0) {
    return(heatmap)
  }
  shared <- intersect(names(top@anno_list), names(left@anno_list))
  for (track in shared) {
    row_labels <- unique(as.character(frames$vertical[[track]]))
    column_labels <- unique(as.character(frames$horizontal[[track]]))
    if (setequal(row_labels, column_labels)) {
      top@anno_list[[track]]@show_legend <- FALSE
    }
  }
  heatmap@top_annotation <- top
  return(heatmap)
}

#' Marker order used by a discrete heatmap axis
#'
#' Character markers are sorted, matching a discrete ggplot scale, so the
#' category bars do not move the dots. Factor levels keep their order, and
#' levels that never appear are dropped. Keeping those unused levels would
#' shift the bars off the dots.
#'
#' @param markers Marker values from the plot data.
#'
#' @return Character vector of axis limits before any explicit reversal.
#'
#' @noRd
.marker_axis_limits <- function(markers) {
  if (is.factor(markers)) {
    present <- as.character(markers)
    return(levels(markers)[levels(markers) %in% present])
  }
  return(sort(unique(as.character(markers))))
}

#' Draw category bars beside a dot colocalization plot
#'
#' One plot holds every column track and one holds every row track. Category
#' colours are a swatch plot. The dot plot keeps its own size and colour
#' legends, placed along the bottom so they do not sit between the dots and
#' the bars.
#'
#' @param p Dot plot.
#' @param frames Output of \code{.marker_annotation_frames()}.
#' @param horizontal_levels Marker order on the horizontal axis.
#' @param vertical_levels Marker order on the vertical axis.
#'
#' @return A \code{patchwork} object.
#'
#' @noRd
.compose_dot_annotations <- function(
  p,
  frames,
  horizontal_levels,
  vertical_levels
) {
  p <- p +
    theme(
      legend.position = "bottom",
      plot.margin = ggplot2::margin(0, 0, 0, 0)
    )
  plots <- list()
  if (!is.null(frames$horizontal)) {
    plots <- c(plots, list(.annotation_bars(
      frame = frames$horizontal,
      markers = horizontal_levels,
      colors = frames$colors,
      direction = "column"
    )))
  }
  plots <- c(plots, list(p))
  if (!is.null(frames$vertical)) {
    plots <- c(plots, list(.annotation_bars(
      frame = frames$vertical,
      markers = vertical_levels,
      colors = frames$colors,
      direction = "row"
    )))
  }
  swatch <- .annotation_swatches(frames$track_names, frames$colors)
  plots <- c(plots, list(swatch$plot))

  n_tracks <- length(frames$track_names)
  swatch_width <- swatch$width
  if (!is.null(frames$horizontal) && !is.null(frames$vertical)) {
    design <- "A##\nBCD"
    widths <- c(10, max(1.6, 1.1 * n_tracks), swatch_width)
    heights <- c(max(1.2, 0.7 * n_tracks), 10)
  } else if (!is.null(frames$horizontal)) {
    design <- "A#\nBC"
    widths <- c(10, swatch_width)
    heights <- c(max(1.2, 0.7 * n_tracks), 10)
  } else {
    design <- "ABC"
    widths <- c(10, max(1.6, 1.1 * n_tracks), swatch_width)
    heights <- 10
  }
  return(wrap_plots(plots, design = design, widths = widths, heights = heights))
}

#' Rows for the category swatch
#'
#' Each column holds at most 12 rows, including a header per track. The swatch
#' sits beside the dots, so a single tall list overlaps once there are many
#' categories. Extra columns keep every label on its own row.
#'
#' @param track_names Track columns, in table order.
#' @param colors Named colour vectors.
#'
#' @return A list with the swatch data, its relative width, and axis limits.
#'
#' @noRd
.swatch_table <- function(track_names, colors) {
  max_rows <- 12L
  chunk_size <- max_rows - 1L
  blocks <- list()
  for (track in track_names) {
    labels <- names(colors[[track]])
    starts <- seq(1L, length(labels), by = chunk_size)
    for (start in starts) {
      end <- min(start + chunk_size - 1L, length(labels))
      blocks[[length(blocks) + 1L]] <- list(track = track, labels = labels[start:end])
    }
  }

  columns <- list()
  current <- list()
  used <- 0L
  for (block in blocks) {
    need <- length(block$labels) + 1L
    if (used > 0L && used + need > max_rows) {
      columns[[length(columns) + 1L]] <- current
      current <- list()
      used <- 0L
    }
    current[[length(current) + 1L]] <- block
    used <- used + need
  }
  columns[[length(columns) + 1L]] <- current

  label_set <- c(track_names, unlist(lapply(colors, names), use.names = FALSE))
  longest <- max(nchar(label_set), 1L)
  text_span <- 0.5 * longest
  pitch <- 1.7 + text_span
  pieces <- list()
  for (i in seq_along(columns)) {
    offset <- (i - 1L) * pitch
    y <- max_rows
    for (block in columns[[i]]) {
      n_labels <- length(block$labels)
      pieces[[length(pieces) + 1L]] <- data.frame(
        track = block$track,
        label = c(block$track, block$labels),
        y = y - seq_len(n_labels + 1L) + 1L,
        fill = c(NA_character_, unname(colors[[block$track]][block$labels])),
        header = c(TRUE, rep(FALSE, n_labels)),
        tile_x = offset + 1,
        text_x = offset + 2,
        stringsAsFactors = FALSE
      )
      y <- y - n_labels - 1L
    }
  }
  data <- do.call(rbind, pieces)
  data$face <- ifelse(data$header, "bold", "plain")
  column_width <- max(3.2, 0.14 * longest + 0.8)
  return(list(
    data = data,
    width = column_width * length(columns),
    x_max = length(columns) * pitch + 0.3,
    y_max = max_rows
  ))
}

#' Category bars for one axis
#'
#' The first track is the first discrete level, which ggplot draws closest to
#' the dot panel: at the bottom of a column bar and at the left of a row bar.
#'
#' @param frame Annotation data frame for this axis.
#' @param markers Marker order on the axis.
#' @param colors Named colour vectors, including \code{missing} where used.
#' @param direction \code{"column"} for the horizontal axis, \code{"row"} for
#' the vertical axis.
#'
#' @return A \code{ggplot} object.
#'
#' @noRd
.annotation_bars <- function(frame, markers, colors, direction) {
  rows <- lapply(colnames(frame), function(track) {
    labels <- as.character(frame[[track]])
    data.frame(
      marker = factor(markers, levels = markers),
      track = track,
      fill = unname(colors[[track]][labels]),
      stringsAsFactors = FALSE
    )
  })
  plot_data <- do.call(rbind, rows)
  plot_data$track <- factor(plot_data$track, levels = colnames(frame))
  base <- ggplot(plot_data, aes(fill = fill)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_identity() +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      legend.position = "none"
    )
  if (direction == "column") {
    return(
      base +
        aes(marker, track) +
        scale_x_discrete(limits = markers, drop = FALSE) +
        scale_y_discrete(limits = colnames(frame), drop = FALSE) +
        theme(
          axis.text.x = element_blank(),
          axis.text.y = element_text(size = 8),
          plot.margin = ggplot2::margin(1, 0, 1, 0)
        )
    )
  }
  return(
    base +
      aes(track, marker) +
      scale_y_discrete(limits = markers, drop = FALSE) +
      scale_x_discrete(limits = colnames(frame), drop = FALSE) +
      theme(
        axis.text.y = element_blank(),
        axis.text.x = element_text(size = 7, angle = 90, hjust = 1, vjust = 0.5),
        plot.margin = ggplot2::margin(0, 1, 2, 1)
      )
  )
}

#' Swatch list for category colours
#'
#' @param track_names Track columns, in table order.
#' @param colors Named colour vectors, including \code{missing} where used.
#'
#' @return A list with the \code{ggplot} object and its relative width.
#'
#' @noRd
.annotation_swatches <- function(track_names, colors) {
  spec <- .swatch_table(track_names, colors)
  swatches <- spec$data
  plot <- ggplot(swatches, aes(y = y)) +
    geom_tile(
      data = function(rows) rows[!rows$header, ],
      aes(x = tile_x, fill = fill),
      width = 0.75,
      height = 0.55,
      color = "white"
    ) +
    geom_text(aes(x = text_x, label = label, fontface = face), hjust = 0, size = 3) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.3, spec$x_max), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0.4, spec$y_max + 0.6), expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = ggplot2::margin(4, 4, 4, 4))
  return(list(plot = plot, width = spec$width))
}
