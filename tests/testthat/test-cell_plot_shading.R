# The locked-light shading in R checked against Python's shading. The reference
# colours come from lock_fixture.json, the same file the JavaScript viewer is
# tested with, so R, the viewer and Python agree on one set of numbers.

lock_reference <- function() {
  fixture <- jsonlite::fromJSON(
    testthat::test_path("fixtures", "lock_fixture.json"),
    simplifyVector = TRUE
  )
  fixture$n <- length(fixture$x)
  return(fixture)
}

# Hex colours as one vector of channels, row by row: R, G, B, R, G, B, ...
rgb_row_major <- function(hex) {
  return(as.vector(grDevices::col2rgb(hex)))
}

# Shade the fixture rows with R's shader, for one camera.
shade_reference <- function(fixture, camera, start_roll = 0) {
  channels <- matrix(fixture$unlit, ncol = 3, byrow = TRUE)
  unlit <- grDevices::rgb(
    channels[, 1], channels[, 2], channels[, 3],
    maxColorValue = 255
  )
  xyz <- cbind(x = fixture$x, y = fixture$y, z = fixture$z)
  groups <- unname(split(seq_len(fixture$n), fixture$panel))
  light <- list(
    direction = fixture$direction,
    weights = fixture$weights,
    ambient = fixture$ambient,
    saturation_boost = fixture$saturation_boost,
    clamp_quantiles = fixture$clamp_quantiles
  )
  shaded <- .cell_scene_shade(
    unlit = unlit,
    xyz = xyz,
    groups = groups,
    terms = list(volume = fixture$volume, occlusion = fixture$occlusion),
    lit = as.logical(fixture$lit),
    light = light,
    camera = camera,
    start = c(
      tilt = fixture$base_camera$rotationX,
      orbit = fixture$base_camera$rotationOrbit,
      roll = start_roll
    )
  )
  return(rgb_row_major(shaded))
}

# Two counts per channel, as the JavaScript test allows: rounding of float32
# inputs can move a value by one count.
expect_channels_close <- function(actual, expected) {
  expect_length(actual, length(expected))
  worst <- max(abs(actual - expected))
  expect_lte(worst, 2)
}

test_that("R shades the fixture like Python at the starting camera", {
  fixture <- lock_reference()
  base <- c(tilt = fixture$base_camera$rotationX, orbit = fixture$base_camera$rotationOrbit, roll = 0)
  expect_channels_close(
    shade_reference(fixture, base),
    as.numeric(fixture$base_expected)
  )
})

test_that("R shades the fixture like Python after the camera turns", {
  fixture <- lock_reference()
  turned <- c(tilt = fixture$camera$rotationX, orbit = fixture$camera$rotationOrbit, roll = 0)
  expect_channels_close(
    shade_reference(fixture, turned),
    as.numeric(fixture$camera_expected)
  )
})

test_that("R shades the rolled fixture like Python at the starting camera", {
  fixture <- lock_reference()
  base <- c(
    tilt = fixture$base_camera$rotationX,
    orbit = fixture$base_camera$rotationOrbit,
    roll = fixture$roll
  )
  expect_channels_close(
    shade_reference(fixture, base, start_roll = fixture$roll),
    as.numeric(fixture$base_expected)
  )
})

test_that("R shades the rolled fixture like Python after the camera turns", {
  fixture <- lock_reference()
  turned <- c(
    tilt = fixture$camera$rotationX,
    orbit = fixture$camera$rotationOrbit,
    roll = fixture$roll
  )
  expect_channels_close(
    shade_reference(fixture, turned, start_roll = fixture$roll),
    as.numeric(fixture$rolled_camera_expected)
  )
})

test_that("R's shading of a Python message reproduces the colours Python baked", {
  table <- cell_plot_read_arrow(
    testthat::test_path("fixtures", "scene-v1", "python-locked.arrow"),
    as_table = TRUE
  )
  spec <- jsonlite::fromJSON(table$metadata[["pixelator.spec"]], simplifyVector = FALSE)
  start <- unlist(spec$camera$initial)
  n <- table$num_rows
  columns <- function(name) as.vector(table$GetColumnByName(name))

  unlit <- grDevices::rgb(columns("ur"), columns("ug"), columns("ub"), maxColorValue = 255)
  xyz <- cbind(columns("x"), columns("y"), columns("z"))
  panel <- paste(columns("panel_row"), columns("panel_col"))
  light <- list(
    direction = unlist(spec$light$direction),
    weights = unlist(spec$light$weights),
    ambient = spec$light$ambient,
    saturation_boost = spec$light$saturation_boost,
    clamp_quantiles = unlist(spec$light$clamp_quantiles)
  )
  shaded <- .cell_scene_shade(
    unlit = unlit,
    xyz = xyz,
    groups = unname(split(seq_len(n), panel)),
    terms = list(volume = columns("volume"), occlusion = columns("occlusion")),
    lit = columns("lit") == 1L,
    light = light,
    camera = start,
    start = start
  )
  baked <- rgb_row_major(
    grDevices::rgb(columns("r"), columns("g"), columns("b"), maxColorValue = 255)
  )
  expect_channels_close(rgb_row_major(shaded), baked)
})
