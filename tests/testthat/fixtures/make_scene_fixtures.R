# Write the scene messages that pixelatorR contributes to the shared fixtures.
#
# The same folder (fixtures/scene-v1) holds python-*.arrow, written by the
# pixelator_plot package, and the r-*.arrow files written here. Every reader
# and renderer is tested against all of them. Copy the r-*.arrow files to
# tests/pixelator_plot/fixtures/scene-v1 in the pixelator_plot repository.
#
# Run from the package root:
#   Rscript tests/testthat/fixtures/make_scene_fixtures.R

pkgload::load_all(".", quiet = TRUE)

out <- file.path("tests", "testthat", "fixtures", "scene-v1")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

set.seed(21)
n <- 60
layout <- tibble::tibble(
  x = stats::rnorm(n, sd = 3),
  y = stats::rnorm(n, sd = 2),
  z = stats::rnorm(n, sd = 1),
  count = sample(0:49, n, replace = TRUE),
  group = sample(c("a", "b", "c"), n, replace = TRUE),
  kind = sample(c("x", "y"), n, replace = TRUE),
  keep = stats::runif(n) < 0.7
)

scenes <- list(
  "r-basic" = cell_plot(layout, color = count) |>
    cell_node_scale_color(colors = c("#F0F0F0", "#B2182B")) |>
    cell_annotation(title = "Basic", legend_title = "Count"),
  "r-faceted" = cell_plot(layout, color = group) |>
    cell_grid(rows = kind, cols = group) |>
    cell_annotation(title = "Faceted", subtitle = "three groups, two kinds"),
  "r-locked" = cell_plot(
    layout,
    color = "#3A7BC8",
    illumination_mask = keep
  ) |>
    cell_illuminate(lock_light = TRUE)
)

for (name in names(scenes)) {
  path <- file.path(out, paste0(name, ".arrow"))
  cell_plot_write_arrow(scenes[[name]], path)
  message("wrote ", path)
}
