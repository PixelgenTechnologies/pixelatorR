#' Normalise user-supplied marker categories
#'
#' Checks the annotation table and resolves one colour per category. The
#' package does not know where the categories came from.
#'
#' @param marker_annotations Data frame with a marker column and one column per
#' category track, or \code{NULL}.
#' @param annotation_marker_col Column that identifies markers.
#' @param annotation_side Axes to annotate. \code{NULL} means the caller left
#' the argument unset.
#' @param annotation_colors Optional named list of category colours.
#' @param missing_annotation_color Colour for markers without a label.
#' @param annotations_requested Whether the caller set an annotation argument
#' besides the table.
#' @param call Environment used for error messages.
#'
#' @return \code{NULL} when no annotations were requested. Otherwise a list
#' with the marker ids, the track table, track names, category levels,
#' colours, sides, and the missing-label colour. Marker ids are kept separate
#' from the track table so a track may be named \code{marker}.
#'
#' @noRd
.normalize_marker_annotations <- function(
  marker_annotations,
  annotation_marker_col,
  annotation_side,
  annotation_colors,
  missing_annotation_color,
  annotations_requested,
  call = rlang::caller_env()
) {
  if (is.null(marker_annotations)) {
    if (isTRUE(annotations_requested)) {
      cli::cli_abort(
        c(
          "x" = "{.arg marker_annotations} is required when annotation settings are provided.",
          "i" = "Pass a data frame with a marker column and one column per category track."
        ),
        call = call
      )
    }
    return(NULL)
  }

  assert_class(marker_annotations, "data.frame", call = call)
  assert_single_value(annotation_marker_col, type = "string", call = call)
  assert_valid_color(missing_annotation_color, n = 1, call = call)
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

  track_levels <- list()
  cleaned <- list()
  for (track in track_names) {
    column <- marker_annotations[[track]]
    parsed <- .annotation_track_values(column, track, call = call)
    track_levels[[track]] <- parsed$levels
    cleaned[[track]] <- parsed$values
  }

  colors <- .resolve_annotation_colors(
    levels = track_levels,
    annotation_colors = annotation_colors,
    track_names = track_names,
    call = call
  )

  return(list(
    markers = marker_values,
    data = tibble::as_tibble(cleaned),
    track_names = track_names,
    levels = track_levels,
    colors = colors,
    sides = annotation_side,
    missing_annotation_color = missing_annotation_color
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
  if (is.logical(column)) {
    column <- ifelse(is.na(column), NA_character_, ifelse(column, "TRUE", "FALSE"))
  }
  if (is.factor(column)) {
    track_levels <- levels(column)
    present <- unique(as.character(column[!is.na(column)]))
    track_levels <- track_levels[track_levels %in% present]
    column <- as.character(column)
  } else if (is.character(column)) {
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

#' Colours for category tracks
#'
#' @param n Number of colours.
#' @param offset How many palette entries to skip so neighbouring tracks differ.
#'
#' @return A character vector of colour values.
#'
#' @noRd
.annotation_track_colors <- function(n, offset = 0L) {
  palette <- c(
    "#496389", "#E05573", "#4D988D", "#BF9871", "#1F395F",
    "#1B9E8A", "#25C6F2", "#E24B7E", "#AA498D", "#FFC950",
    "#8197BD", "#D887A0", "#D8BA98", "#637EA5", "#C86584",
    "#E2A489", "#526C92", "#E19DB0", "#7E9EA3", "#C89433"
  )
  if (n > length(palette)) {
    palette <- c(palette, grDevices::hcl.colors(n, "Dark 3"))
  }
  if (n == 0) {
    return(character())
  }
  offset <- as.integer(offset) %% length(palette)
  if (offset > 0) {
    palette <- c(
      palette[(offset + 1L):length(palette)],
      palette[seq_len(offset)]
    )
  }
  return(palette[seq_len(n)])
}

#' Resolve category colours for each track
#'
#' @param levels Named list of category levels.
#' @param annotation_colors Optional named list of user colours.
#' @param track_names Track columns, in table order.
#' @param call Environment used for error messages.
#'
#' @return A named list of named colour vectors.
#'
#' @noRd
.resolve_annotation_colors <- function(
  levels,
  annotation_colors,
  track_names,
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
    unknown <- setdiff(color_names, track_names)
    if (length(unknown) > 0) {
      cli::cli_abort(
        c(
          "x" = "{.arg annotation_colors} has no matching track for {.val {unknown}}.",
          "i" = "Track columns are {.val {track_names}}."
        ),
        call = call
      )
    }
  }

  colors <- list()
  offset <- 0L
  for (track in track_names) {
    track_levels <- levels[[track]]
    user_colors <- if (is.null(annotation_colors)) NULL else annotation_colors[[track]]
    if (is.null(user_colors)) {
      palette <- .annotation_track_colors(length(track_levels), offset)
      names(palette) <- track_levels
      colors[[track]] <- palette
    } else {
      assert_valid_color(user_colors, n = 1, arg = "annotation_colors", call = call)
      unnamed <- is.null(names(user_colors)) || all(!nzchar(names(user_colors)))
      if (unnamed) {
        if (length(user_colors) != length(track_levels)) {
          cli::cli_abort(
            c(
              "x" = paste(
                "Track {.val {track}} needs {length(track_levels)} colours",
                "in {.arg annotation_colors}, one per category."
              ),
              "i" = "Categories: {.val {track_levels}}."
            ),
            call = call
          )
        }
        names(user_colors) <- track_levels
      } else {
        missing_levels <- setdiff(track_levels, names(user_colors))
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
        user_colors <- user_colors[track_levels]
      }
      colors[[track]] <- user_colors
    }
    offset <- offset + length(track_levels)
  }
  return(colors)
}

#' Build axis annotation tables
#'
#' Markers that are missing from the table, or have \code{NA} in a track, are
#' labelled \code{"missing"}. Only the axes selected for annotation decide
#' whether that placeholder is needed. Annotation markers that are not on
#' either axis are ignored.
#'
#' @param spec Output of \code{.normalize_marker_annotations()}.
#' @param vertical_markers Marker order on the vertical axis.
#' @param horizontal_markers Marker order on the horizontal axis.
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
        "No markers in {.arg marker_annotations} match the heatmap.",
        "Category bars will be shown as missing."
      )
    )
  }

  colors <- .colors_with_missing(spec, drawn, call = call)
  vertical <- NULL
  horizontal <- NULL
  if ("row" %in% spec$sides) {
    vertical <- .axis_annotation_frame(vertical_markers, spec, colors)
  }
  if ("column" %in% spec$sides) {
    horizontal <- .axis_annotation_frame(horizontal_markers, spec, colors)
  }
  return(list(
    vertical = vertical,
    horizontal = horizontal,
    colors = colors,
    track_names = spec$track_names,
    sides = spec$sides
  ))
}

#' Add a missing-label colour where an axis has unlabelled markers
#'
#' @param spec Output of \code{.normalize_marker_annotations()}.
#' @param markers Markers on the axes that are actually annotated.
#' @param call Environment used for error messages.
#'
#' @return The colour list, with a \code{missing} entry on tracks that need it.
#'
#' @noRd
.colors_with_missing <- function(spec, markers, call = rlang::caller_env()) {
  colors <- spec$colors
  idx <- match(markers, spec$markers)
  for (track in spec$track_names) {
    values <- spec$data[[track]][idx]
    if (!any(is.na(values))) {
      next
    }
    if ("missing" %in% spec$levels[[track]]) {
      cli::cli_abort(
        c(
          "x" = "Track {.val {track}} already uses the category {.val missing}.",
          "i" = "Rename that category so markers without a label can be shown as missing."
        ),
        call = call
      )
    }
    colors[[track]] <- c(
      colors[[track]],
      stats::setNames(spec$missing_annotation_color, "missing")
    )
  }
  return(colors)
}

#' One annotation data frame for a heatmap axis
#'
#' @param markers Marker order on the axis.
#' @param spec Output of \code{.normalize_marker_annotations()}.
#' @param colors Colour list, including \code{missing} where needed.
#'
#' @return A data frame with one column per track and marker row names.
#'
#' @noRd
.axis_annotation_frame <- function(markers, spec, colors) {
  idx <- match(markers, spec$markers)
  columns <- lapply(spec$track_names, function(track) {
    values <- spec$data[[track]][idx]
    if ("missing" %in% names(colors[[track]])) {
      values[is.na(values)] <- "missing"
    }
    return(factor(values, levels = names(colors[[track]])))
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
  # pheatmap reverses these columns, so the first track sits next to the heatmap.
  args <- list(annotation_colors = frames$colors)
  if (!is.null(frames$vertical)) {
    args$annotation_row <- frames$vertical
  }
  if (!is.null(frames$horizontal)) {
    args$annotation_col <- frames$horizontal
  }
  return(args)
}

#' Keep one legend when the same track is drawn on both axes
#'
#' @param heatmap A ComplexHeatmap \code{Heatmap} object.
#'
#' @return The heatmap, with duplicate column-annotation legends hidden.
#'
#' @noRd
.dedupe_heatmap_annotation_legends <- function(heatmap) {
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
    top@anno_list[[track]]@show_legend <- FALSE
  }
  heatmap@top_annotation <- top
  return(heatmap)
}

#' Marker order used by a discrete heatmap axis
#'
#' Factor levels that never appear are dropped. A discrete ggplot scale does
#' the same, and keeping them would shift the category bars off the dots.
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
  return(unique(as.character(markers)))
}

#' Draw category bars beside a dot colocalization plot
#'
#' The dot layer is unchanged. Bars use the same discrete marker order, and
#' the first track sits closest to the dots.
#'
#' @param p Dot plot.
#' @param frames Output of \code{.marker_annotation_frames()}.
#' @param horizontal_levels Marker order on the horizontal axis.
#' @param vertical_levels Marker order on the vertical axis.
#'
#' @return A \code{patchwork} object.
#'
#' @noRd
.compose_colocalization_dot_annotations <- function(
  p,
  frames,
  horizontal_levels,
  vertical_levels
) {
  column_plots <- list()
  if ("column" %in% frames$sides) {
    column_plots <- lapply(rev(frames$track_names), function(track) {
      .column_annotation_plot(
        track = track,
        markers = horizontal_levels,
        labels = as.character(frames$horizontal[[track]]),
        colors = frames$colors[[track]]
      )
    })
  }

  row_plots <- list()
  if ("row" %in% frames$sides) {
    row_plots <- lapply(frames$track_names, function(track) {
      .row_annotation_plot(
        track = track,
        markers = vertical_levels,
        labels = as.character(frames$vertical[[track]]),
        colors = frames$colors[[track]]
      )
    })
  }

  legend_plot <- .annotation_legend_stack(p, frames$track_names, frames$colors)
  p <- p +
    theme(
      legend.position = "none",
      plot.margin = ggplot2::margin(0, 0, 0, 0)
    )

  plots <- c(column_plots, list(p), row_plots, list(legend_plot))
  design <- .annotation_layout_design(
    n_column = length(column_plots),
    n_row = length(row_plots)
  )
  widths <- c(10, rep(1.25, length(row_plots)), 4.2)
  heights <- c(rep(0.7, length(column_plots)), 10)
  return(wrap_plots(plots, design = design, widths = widths, heights = heights))
}

#' Patchwork design for dot-plot category bars
#'
#' Areas are lettered in plot order: column bars, the dot plot, row bars, then
#' the legends. \code{#} leaves a cell empty so column bars stay above the dots.
#' The legend area repeats down the right-hand column so it keeps the full
#' plot height.
#'
#' @param n_column Number of horizontal annotation bars.
#' @param n_row Number of vertical annotation bars.
#'
#' @return A design string for \code{wrap_plots()}.
#'
#' @noRd
.annotation_layout_design <- function(n_column, n_row) {
  n_plots <- n_column + 1L + n_row + 1L
  area <- LETTERS[seq_len(n_plots)]
  n_layout_rows <- n_column + 1L
  n_layout_cols <- 1L + n_row + 1L
  design <- matrix("#", nrow = n_layout_rows, ncol = n_layout_cols)
  plot_i <- 1L
  if (n_column > 0) {
    for (i in seq_len(n_column)) {
      design[i, 1] <- area[plot_i]
      plot_i <- plot_i + 1L
    }
  }
  design[n_layout_rows, 1] <- area[plot_i]
  plot_i <- plot_i + 1L
  if (n_row > 0) {
    for (j in seq_len(n_row)) {
      design[n_layout_rows, 1L + j] <- area[plot_i]
      plot_i <- plot_i + 1L
    }
  }
  # The legend uses the full height. Limiting it to the dot row lets category
  # keys draw over the size legend when column bars shorten that row.
  design[, n_layout_cols] <- area[plot_i]
  rows <- apply(design, 1, paste, collapse = "")
  return(paste(rows, collapse = "\n"))
}

#' Horizontal category bar
#'
#' @param track Track name.
#' @param markers Horizontal marker order.
#' @param labels Category label for each marker.
#' @param colors Named colours for the track.
#'
#' @return A \code{ggplot} object.
#'
#' @noRd
.column_annotation_plot <- function(track, markers, labels, colors) {
  plot_data <- data.frame(
    marker = factor(markers, levels = markers),
    track = track,
    fill = unname(colors[labels]),
    stringsAsFactors = FALSE
  )
  return(
    ggplot(plot_data, aes(marker, track, fill = fill)) +
      geom_tile(width = 1, height = 1, color = "white", linewidth = 0.2) +
      scale_fill_identity() +
      scale_x_discrete(limits = markers, drop = FALSE) +
      scale_y_discrete(limits = track, labels = track, drop = FALSE) +
      theme_bw() +
      theme(
        panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_blank(),
        axis.title = element_blank(),
        axis.text.y = element_text(size = 8),
        legend.position = "none",
        plot.margin = ggplot2::margin(1, 0, 1, 0)
      )
  )
}

#' Vertical category bar
#'
#' @param track Track name.
#' @param markers Vertical marker order.
#' @param labels Category label for each marker.
#' @param colors Named colours for the track.
#'
#' @return A \code{ggplot} object.
#'
#' @noRd
.row_annotation_plot <- function(track, markers, labels, colors) {
  plot_data <- data.frame(
    marker = factor(markers, levels = markers),
    track = track,
    fill = unname(colors[labels]),
    stringsAsFactors = FALSE
  )
  return(
    ggplot(plot_data, aes(track, marker, fill = fill)) +
      geom_tile(width = 1, height = 1, color = "white", linewidth = 0.2) +
      scale_fill_identity() +
      scale_y_discrete(limits = markers, drop = FALSE) +
      scale_x_discrete(limits = track, labels = track, drop = FALSE) +
      theme_bw() +
      theme(
        panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_text(size = 7, angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "none",
        plot.margin = ggplot2::margin(0, 1, 2, 1)
      )
  )
}

#' Compact theme for category and dot-plot legends
#'
#' @return A \code{theme} object.
#'
#' @noRd
.annotation_legend_theme <- function() {
  return(theme(
    legend.position = "right",
    legend.key.size = grid::unit(0.32, "cm"),
    legend.key.height = grid::unit(0.32, "cm"),
    legend.key.width = grid::unit(0.32, "cm"),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.spacing.y = grid::unit(0, "pt")
  ))
}

#' Stack category legends with the dot-plot legends
#'
#' Legends keep their own height and sit at the top of the legend column.
#' Giving each legend an equal slice of that column makes the keys draw on
#' top of one another once several tracks are shown.
#'
#' @param dot_plot Dot plot that still has its legends.
#' @param track_names Track columns.
#' @param colors Named colour vectors, including \code{missing} where used.
#'
#' @return A \code{patchwork} wrapping of the stacked legends.
#'
#' @noRd
.annotation_legend_stack <- function(dot_plot, track_names, colors) {
  legend_theme <- .annotation_legend_theme()
  track_grobs <- lapply(track_names, function(track) {
    values <- factor(names(colors[[track]]), levels = names(colors[[track]]))
    legend_plot <- ggplot(data.frame(value = values), aes(value, fill = value)) +
      geom_bar() +
      scale_fill_manual(values = colors[[track]], name = track, drop = FALSE) +
      theme_void() +
      legend_theme
    return(.guide_box_grob(legend_plot))
  })
  grobs <- c(track_grobs, list(.guide_box_grob(dot_plot + legend_theme)))
  grobs <- grobs[!vapply(grobs, is.null, logical(1))]
  if (length(grobs) == 0) {
    return(plot_spacer())
  }
  return(wrap_elements(full = .stack_guide_grobs(grobs)))
}

#' Place legend grobs in one column at their natural height
#'
#' A grid layout scales every row when the legends are taller than the
#' column, which makes the keys draw over the next title. These viewports
#' keep each legend at its own height and clip only what falls below the column.
#'
#' @param grobs Legend grobs, from top to bottom.
#'
#' @return A \code{grob} that is top-aligned and clipped to its viewport.
#'
#' @noRd
.stack_guide_grobs <- function(grobs) {
  # Resolve heights in centimetres here. Leaving them as grobHeight units
  # makes the viewport shorter than the legend it holds, so the next title
  # is drawn on top of the previous key.
  heights_cm <- vapply(grobs, function(grob) {
    grid::convertHeight(grid::grobHeight(grob), "cm", valueOnly = TRUE)
  }, numeric(1))
  offset_cm <- 0
  children <- vector("list", length(grobs))
  for (i in seq_along(grobs)) {
    children[[i]] <- grid::grobTree(
      grobs[[i]],
      vp = grid::viewport(
        x = 0,
        y = grid::unit(1, "npc") - grid::unit(offset_cm, "cm"),
        just = c("left", "top"),
        height = grid::unit(heights_cm[[i]], "cm"),
        width = grid::unit(1, "npc"),
        clip = "on"
      )
    )
    offset_cm <- offset_cm + heights_cm[[i]]
  }
  return(grid::grobTree(
    children = do.call(grid::gList, children),
    vp = grid::viewport(clip = "on")
  ))
}

#' Extract the legend grob from a ggplot
#'
#' @param p A \code{ggplot} object.
#'
#' @return The legend grob, or \code{NULL} when the plot has no legend.
#'
#' @noRd
.guide_box_grob <- function(p) {
  built <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(p))
  grob_names <- vapply(built$grobs, function(grob) grob$name, character(1))
  idx <- which(grob_names == "guide-box")
  if (length(idx) == 0) {
    idx <- which(startsWith(grob_names, "guide-box"))
  }
  idx <- idx[vapply(idx, function(i) {
    !inherits(built$grobs[[i]], "zeroGrob")
  }, logical(1))]
  if (length(idx) == 0) {
    return(NULL)
  }
  return(built$grobs[[idx[1]]])
}
