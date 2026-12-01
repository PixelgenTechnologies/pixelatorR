# Unbounded extraction of edgelist.parquet from a PXL (zip) archive.
#
# Contract for a fix:
# - Refuse edgelist.parquet when its zip central-directory uncompressed size
#   is greater than EDGELIST_MAX_UNCOMPRESSED_BYTES.
# - Do that before any byte of the member is written. Deleting the file
#   afterwards still fails.
# - Listing the archive and then calling unzip on the same path is not
#   enough. If the path's contents change after a passing listing, the
#   member that is extracted must not be written when it is over the limit.
# - A member at or under the limit is still extracted.
#
# The byte count is taken from fwrite in the R process (libR's unzip writes
# the member with fwrite). The first observation can include one 4096-byte
# stdio buffer, so fixtures sit more than 1 MiB away from the limit.
#
# Not covered, same missing size check on edgelist.parquet:
# - LoadCellGraphs.MPXAssay, R/load_cell_graphs.R:372. Reaching it needs a
#   Seurat CellGraphAssay fs_map, which is not constructed here.
# Other utils::unzip extractions (adata.h5ad, metadata.json, layouts,
# polarization.parquet, colocalization.parquet) are a separate member and
# are not asserted by these tests.

EDGELIST_MAX_UNCOMPRESSED_BYTES <- 8 * 1024^2

find_repo <- function() {
  candidates <- unique(c(
    getwd(),
    tryCatch(
      normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE),
      error = function(e) character()
    )
  ))
  for (cand in candidates) {
    if (file.exists(file.path(cand, "R", "read_edgelist.R"))) {
      return(normalizePath(cand))
    }
  }
  stop("Cannot find pixelatorR sources")
}

write_pxl <- function(path, uncompressed_size) {
  script <- tempfile(fileext = ".py")
  on.exit(unlink(script), add = TRUE)
  writeLines(
    c(
      "import sys, zipfile",
      "path, size = sys.argv[1], int(sys.argv[2])",
      "with zipfile.ZipFile(path, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:",
      "    z.writestr('edgelist.parquet', b'\\0' * size)"
    ),
    script
  )
  status <- system2("python3", c(script, path, as.character(uncompressed_size)))
  if (!identical(status, 0L)) stop("Failed to build PXL fixture")
  invisible(path)
}

compile_watcher <- function(repo, work) {
  so <- file.path(work, "edgelist_write_watch.so")
  status <- system2(
    "gcc",
    c(
      "-shared", "-fPIC", "-O2",
      "-o", so,
      file.path(repo, "tests", "testthat", "edgelist_write_watch.c"),
      "-ldl",
      paste0(
        "-Wl,--version-script=",
        file.path(repo, "tests", "testthat", "edgelist_write_watch.map")
      )
    )
  )
  if (!identical(status, 0L)) stop("Failed to compile edgelist write watcher")
  so
}

read_high_water <- function(logdir) {
  files <- list.files(logdir, full.names = TRUE)
  if (length(files) == 0) return(NA_real_)
  vals <- suppressWarnings(as.numeric(vapply(files, function(f) {
    lines <- readLines(f, warn = FALSE)
    if (length(lines) == 0) NA_character_ else lines[[1]]
  }, character(1))))
  if (all(is.na(vals))) return(NA_real_)
  max(vals, na.rm = TRUE)
}

child_script <- function() {
  path <- tempfile(fileext = ".R")
  writeLines(
    c(
      "args <- commandArgs(trailingOnly = TRUE)",
      "repo <- args[[1]]",
      "case <- args[[2]]",
      "pxl <- args[[3]]",
      "dest <- args[[4]]",
      "prefix <- args[[5]]",
      "small <- args[[6]]",
      "bomb <- args[[7]]",
      "swap <- identical(args[[8]], '1')",
      "suppressPackageStartupMessages({",
      "  library(cli)",
      "  library(fs)",
      "  library(rlang)",
      "  library(dplyr)",
      "  library(glue)",
      "})",
      "use_pkg <- requireNamespace('pixelatorR', quietly = TRUE) &&",
      "  exists('ReadMPX_arrow_edgelist', where = asNamespace('pixelatorR'), inherits = FALSE)",
      "if (use_pkg) {",
      "  read_arrow <- pixelatorR::ReadMPX_arrow_edgelist",
      "  read_edge <- pixelatorR::ReadMPX_edgelist",
      "  merge_edges <- getFromNamespace('.merge_and_write_edgelists_to_parquet', 'pixelatorR')",
      "} else {",
      "  source(file.path(repo, 'R', 'types_check.R'))",
      "  check_global_verbosity <- function() TRUE",
      "  source(file.path(repo, 'R', 'read_edgelist.R'))",
      "  source(file.path(repo, 'R', 'load_data_mpx.R'))",
      "  source(file.path(repo, 'R', 'write_pxl_file.R'))",
      "  read_arrow <- ReadMPX_arrow_edgelist",
      "  read_edge <- ReadMPX_edgelist",
      "  merge_edges <- .merge_and_write_edgelists_to_parquet",
      "}",
      "if (swap) {",
      "  options(",
      "    edgelist_bomb_pxl = normalizePath(pxl),",
      "    edgelist_bomb_small = normalizePath(small),",
      "    edgelist_bomb_bomb = normalizePath(bomb)",
      "  )",
      "  trace(utils::unzip, print = FALSE, tracer = quote({",
      "    this <- tryCatch(normalizePath(zipfile, mustWork = TRUE), error = function(e) '')",
      "    if (identical(this, getOption('edgelist_bomb_pxl'))) {",
      "      src <- if (isTRUE(list)) getOption('edgelist_bomb_small') else getOption('edgelist_bomb_bomb')",
      "      file.copy(src, zipfile, overwrite = TRUE)",
      "    }",
      "  }))",
      "}",
      "err <- tryCatch({",
      "  if (case == 'arrow_null') {",
      "    read_arrow(pxl, verbose = FALSE)",
      "  } else if (case == 'arrow_dest' || case == 'arrow_small') {",
      "    read_arrow(pxl, edge_list_file = dest, verbose = FALSE)",
      "  } else if (case == 'arrow_swap') {",
      "    read_arrow(pxl, edge_list_file = dest, verbose = FALSE)",
      "  } else if (case == 'read_edgelist') {",
      "    read_edge(pxl, verbose = FALSE)",
      "  } else if (case == 'merge') {",
      "    dir.create(dest, recursive = TRUE, showWarnings = FALSE)",
      "    fs_map <- data.frame(pxl_file = pxl, stringsAsFactors = FALSE)",
      "    merge_edges(fs_map, dest)",
      "  } else {",
      "    stop('unknown case')",
      "  }",
      "  ''",
      "}, error = function(e) paste(conditionMessage(e), collapse = ' '))",
      "files <- list.files(prefix, recursive = TRUE, full.names = TRUE)",
      "files <- files[!grepl('\\\\.pxl$', files)]",
      "sizes <- file.info(files)$size",
      "dest_size <- if (length(sizes) == 0 || all(is.na(sizes))) 0 else max(sizes, na.rm = TRUE)",
      "err <- gsub('[\\\\t\\\\r\\\\n]+', ' ', err)",
      "cat(sprintf('ERROR\\t%s\\n', err))",
      "cat(sprintf('DEST_SIZE\\t%s\\n', dest_size))",
      "quit(status = 0)"
    ),
    path
  )
  path
}

run_case <- function(case, uncompressed_size, swap = FALSE) {
  repo <- find_repo()
  work <- tempfile("edgelist-bomb-")
  dir.create(work, recursive = TRUE)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  prefix <- file.path(work, "prefix")
  logdir <- file.path(work, "log")
  tmpdir <- file.path(prefix, "rtmp")
  dir.create(prefix)
  dir.create(logdir)
  dir.create(tmpdir)
  pxl <- file.path(prefix, "sample.pxl")
  small <- file.path(prefix, "small.pxl")
  bomb <- file.path(prefix, "bomb.pxl")
  dest <- file.path(prefix, "out", "edgelist.parquet")
  dir.create(dirname(dest))
  bomb_size <- EDGELIST_MAX_UNCOMPRESSED_BYTES + 1024^2
  write_pxl(small, 1024)
  write_pxl(bomb, bomb_size)
  write_pxl(pxl, uncompressed_size)
  so <- compile_watcher(repo, work)
  child <- child_script()
  keep <- c(
    "PATH", "HOME", "LANG", "LC_ALL", "USER",
    "R_HOME", "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE",
    "LD_LIBRARY_PATH"
  )
  env <- Sys.getenv(keep, unset = NA)
  env <- env[!is.na(env)]
  env["LD_PRELOAD"] <- so
  env["EDGELIST_WATCH_LOG"] <- logdir
  env["EDGELIST_WATCH_PREFIX"] <- prefix
  env["TMPDIR"] <- tmpdir
  env_vec <- paste0(names(env), "=", env)
  out <- system2(
    "Rscript",
    c(
      "--vanilla", child, repo, case, pxl, dest, prefix, small, bomb,
      if (swap) "1" else "0"
    ),
    stdout = TRUE,
    stderr = TRUE,
    env = env_vec
  )
  err_line <- out[grepl("^ERROR\t", out)]
  dest_line <- out[grepl("^DEST_SIZE\t", out)]
  if (length(err_line) != 1 || length(dest_line) != 1) {
    stop(
      "Child did not report a result:\n",
      paste(out, collapse = "\n")
    )
  }
  list(
    error = sub("^ERROR\t", "", err_line),
    dest_size = as.numeric(sub("^DEST_SIZE\t", "", dest_line)),
    high_water = read_high_water(logdir),
    archive_bytes = file.info(pxl)$size,
    uncompressed = utils::unzip(pxl, list = TRUE)
  )
}

test_that("ReadMPX_arrow_edgelist refuses an oversized edgelist before writing it", {
  result <- run_case(
    "arrow_null",
    uncompressed_size = EDGELIST_MAX_UNCOMPRESSED_BYTES + 1024^2
  )
  expect_lt(result$archive_bytes, 64 * 1024)
  expect_equal(
    result$uncompressed$Length[result$uncompressed$Name == "edgelist.parquet"],
    EDGELIST_MAX_UNCOMPRESSED_BYTES + 1024^2
  )
  expect_true(nzchar(result$error))
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
  expect_lte(result$dest_size, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})

test_that("ReadMPX_arrow_edgelist refuses an oversized edgelist written to edge_list_file", {
  result <- run_case(
    "arrow_dest",
    uncompressed_size = EDGELIST_MAX_UNCOMPRESSED_BYTES + 1024^2
  )
  expect_true(nzchar(result$error))
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
  expect_lte(result$dest_size, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})

# The archive passed in is under the limit. At the start of every
# utils::unzip call the fixture is put back: listings see the small member,
# and the extract call sees the oversized member. Re-listing the path
# therefore still passes, and a later unzip of that path writes the bomb.
test_that("ReadMPX_arrow_edgelist does not extract a member swapped in after the listing", {
  result <- run_case("arrow_swap", uncompressed_size = 1024, swap = TRUE)
  expect_true(nzchar(result$error))
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
  expect_lte(result$dest_size, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})

test_that("ReadMPX_edgelist refuses an oversized edgelist before writing it", {
  result <- run_case(
    "read_edgelist",
    uncompressed_size = EDGELIST_MAX_UNCOMPRESSED_BYTES + 1024^2
  )
  expect_true(nzchar(result$error))
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
  expect_lte(result$dest_size, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})

test_that("merging edgelists refuses an oversized member before writing it", {
  result <- run_case(
    "merge",
    uncompressed_size = EDGELIST_MAX_UNCOMPRESSED_BYTES + 1024^2
  )
  expect_true(nzchar(result$error))
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
  expect_lte(result$dest_size, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})

test_that("merging edgelists does not extract a member swapped in before unzip reads it", {
  result <- run_case("merge", uncompressed_size = 1024, swap = TRUE)
  expect_true(nzchar(result$error))
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
  expect_lte(result$dest_size, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})

test_that("ReadMPX_arrow_edgelist still extracts an edgelist within the limit", {
  result <- run_case("arrow_small", uncompressed_size = 1024)
  expect_equal(result$dest_size, 1024)
  expect_lte(result$high_water, EDGELIST_MAX_UNCOMPRESSED_BYTES)
})
