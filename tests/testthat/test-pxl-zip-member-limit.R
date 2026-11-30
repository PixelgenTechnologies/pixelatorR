# Spec for the MPX decompression-bomb fix.
#
# A caller-supplied .pxl is a zip. Every product function that extracts a
# member from one must refuse that member when its uncompressed size is
# greater than getOption("pixelatorR.max_zip_member_bytes", 2^30) (1 GiB
# when the option is unset). Refusal is an error of class
# "pixelator_zip_member_too_large" whose message names the member.
#
# The size that counts is the size of the archive that is actually
# extracted. Listing the same path earlier is not enough: these tests
# present a small listing for that path and then put the oversized member
# back before extraction. Refusing must not create the extracted member,
# and no file larger than the limit may be written into the session
# temporary directory (a file that is created and then deleted still
# fails).
#
# These tests fail while that check is missing.
#
# Run from the repository root, with the package dependencies installed:
#   Rscript -e 'pkgload::load_all("."); testthat::test_file("tests/testthat/test-pxl-zip-member-limit.R")'

ZIP_MEMBER_LIMIT_OPTION <- "pixelatorR.max_zip_member_bytes"
ZIP_MEMBER_LIMIT_DEFAULT <- 2^30
TEST_MEMBER_LIMIT <- 1024^2
OVERSIZED_MEMBER_BYTES <- 4 * TEST_MEMBER_LIMIT
DECOY_MEMBER_BYTES <- 32L

# inotify watcher. Records the largest regular file observed under `root`
# while it runs, including a file that is removed before the load returns.
WATCH_PY <- c(
  "import os, sys, ctypes, select, struct, stat",
  "root = os.path.abspath(sys.argv[1])",
  "out = sys.argv[2]",
  "MASK = 0x100 | 0x2 | 0x8 | 0x80 | 0x40 | 0x200",
  "libc = ctypes.CDLL(None, use_errno=True)",
  "fd = libc.inotify_init1(0)",
  "if fd < 0:",
  "    raise OSError(ctypes.get_errno(), 'inotify_init1')",
  "watches = {}",
  "def add(path):",
  "    wd = libc.inotify_add_watch(fd, path.encode(), MASK)",
  "    if wd >= 0:",
  "        watches[wd] = path",
  "add(root)",
  "max_size = 0",
  "def consider(path):",
  "    global max_size",
  "    try:",
  "        st = os.lstat(path)",
  "    except OSError:",
  "        return",
  "    if stat.S_ISDIR(st.st_mode):",
  "        add(path)",
  "        return",
  "    if stat.S_ISREG(st.st_mode) and st.st_size > max_size:",
  "        max_size = st.st_size",
  "def scan(path):",
  "    for dirpath, dirnames, filenames in os.walk(path):",
  "        for fn in filenames:",
  "            consider(os.path.join(dirpath, fn))",
  "def flush():",
  "    tmp = out + '.tmp'",
  "    with open(tmp, 'w') as fh:",
  "        fh.write('PID %s\\nMAX %s\\n' % (os.getpid(), max_size))",
  "    os.replace(tmp, out)",
  "flush()",
  "while True:",
  "    ready, _, _ = select.select([fd], [], [], 0.01)",
  "    scan(root)",
  "    if not ready:",
  "        flush()",
  "        continue",
  "    data = os.read(fd, 65536)",
  "    off = 0",
  "    while off + 16 <= len(data):",
  "        wd, mask, cookie, name_len = struct.unpack_from('iIII', data, off)",
  "        off += 16",
  "        raw = data[off:off + name_len]",
  "        off += name_len",
  "        name = raw.split(b'\\x00', 1)[0].decode('utf-8', 'replace')",
  "        base = watches.get(wd, root)",
  "        path = os.path.join(base, name) if name else base",
  "        if mask & 0x100 and os.path.isdir(path):",
  "            add(path)",
  "        consider(path)",
  "    flush()"
)

write_member_bytes <- function(path, nbytes) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, "wb")
  on.exit(close(con), add = TRUE)
  left <- nbytes
  chunk <- raw(1024^2)
  while (left > 0) {
    n <- min(length(chunk), left)
    writeBin(chunk[seq_len(n)], con)
    left <- left - n
  }
}

# Build a .pxl whose named members have the given uncompressed sizes.
# Highly repetitive payloads compress to a few kilobytes.
make_pxl <- function(path, sizes) {
  stage <- tempfile("pxl-stage-")
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  for (nm in names(sizes)) {
    write_member_bytes(file.path(stage, nm), sizes[[nm]])
  }
  owd <- setwd(stage)
  on.exit(setwd(owd), add = TRUE)
  status <- utils::zip(path, names(sizes))
  if (!identical(status, 0L)) {
    stop("utils::zip failed while building the fixture")
  }
  invisible(path)
}

# `input` starts as the oversized archive. While a listing of this exact
# path is in progress the archive is swapped for `decoy` (same member
# names, tiny bodies). The oversized archive is restored before that
# listing call returns, so the following extract of the same path sees the
# bomb. A private copy made before the listing is not swapped.
install_listing_lie <- function(input, decoy, bomb) {
  input <- normalizePath(input)
  decoy <- normalizePath(decoy)
  bomb <- normalizePath(bomb)
  utils_ns <- asNamespace("utils")
  suppressMessages(try(untrace(unzip, where = utils_ns), silent = TRUE))
  tracer <- bquote({
    target <- tryCatch(
      normalizePath(zipfile, mustWork = TRUE),
      error = function(e) NA_character_
    )
    if (!is.na(target) && target == .(input) && isTRUE(list)) {
      file.copy(.(decoy), zipfile, overwrite = TRUE)
    }
  })
  exit <- bquote({
    target <- tryCatch(
      normalizePath(zipfile, mustWork = TRUE),
      error = function(e) NA_character_
    )
    if (!is.na(target) && target == .(input) && isTRUE(list)) {
      file.copy(.(bomb), zipfile, overwrite = TRUE)
    }
  })
  suppressMessages(trace(
    unzip,
    tracer = tracer,
    exit = exit,
    print = FALSE,
    where = utils_ns
  ))
  withr::defer(
    suppressMessages(try(untrace(unzip, where = utils_ns), silent = TRUE)),
    envir = parent.frame()
  )
  invisible(input)
}

start_watch <- function(root) {
  # The log must sit outside `root`: the watcher writes it, and watching
  # that write would feed events back into itself.
  log <- tempfile("zip-watch-", tmpdir = dirname(tempdir()))
  script <- tempfile(fileext = ".py")
  writeLines(WATCH_PY, script)
  system2("python3", c(script, root, log), wait = FALSE, stdout = FALSE, stderr = FALSE)
  deadline <- Sys.time() + 5
  pid <- NA_integer_
  repeat {
    if (file.exists(log)) {
      txt <- readLines(log, warn = FALSE)
      pid_line <- txt[startsWith(txt, "PID ")]
      if (length(pid_line)) {
        pid <- as.integer(sub("^PID ", "", pid_line[[1]]))
        break
      }
    }
    if (Sys.time() > deadline) {
      stop("extraction watcher did not start")
    }
    Sys.sleep(0.05)
  }
  withr::defer(tools::pskill(pid), envir = parent.frame())
  list(log = log, pid = pid)
}

watch_max <- function(watch) {
  # Let the watcher observe a final close/delete, and retry across the
  # moment it replaces the log.
  Sys.sleep(0.2)
  deadline <- Sys.time() + 2
  repeat {
    txt <- tryCatch(readLines(watch$log, warn = FALSE), error = function(e) character())
    max_line <- txt[startsWith(txt, "MAX ")]
    if (length(max_line)) {
      return(as.numeric(sub("^MAX ", "", max_line[[length(max_line)]])))
    }
    if (Sys.time() > deadline) {
      stop("extraction watcher wrote no size")
    }
    Sys.sleep(0.05)
  }
}

oversized_paths <- function(root, limit) {
  files <- list.files(root, recursive = TRUE, all.files = TRUE, full.names = TRUE)
  if (!length(files)) {
    return(character())
  }
  sz <- file.info(files)$size
  files[!is.na(sz) & sz > limit]
}

# Refuse `input` (an oversized archive whose listing is lied about) without
# writing a file larger than the active limit.
expect_oversized_member_refused <- function(input, decoy, bomb, call, member_rx, limit) {
  withr::local_options(.new = setNames(list(limit), ZIP_MEMBER_LIMIT_OPTION))
  install_listing_lie(input, decoy, bomb)
  before <- oversized_paths(tempdir(), limit)
  watch <- start_watch(tempdir())
  err <- tryCatch(call(input), error = function(e) e)
  seen <- watch_max(watch)
  tools::pskill(watch$pid)
  after <- oversized_paths(tempdir(), limit)
  expect_true(inherits(err, "pixelator_zip_member_too_large"))
  if (inherits(err, "condition")) {
    expect_match(conditionMessage(err), member_rx, fixed = TRUE)
  }
  expect_lte(seen, limit)
  created <- setdiff(after, before)
  expect_length(created, 0L)
  unlink(created)
}

make_pair <- function(sizes) {
  root <- tempfile("pxl-fixture-")
  dir.create(root)
  withr::defer(unlink(root, recursive = TRUE), envir = parent.frame())
  bomb <- file.path(root, "bomb.pxl")
  decoy <- file.path(root, "decoy.pxl")
  input <- file.path(root, "input.pxl")
  make_pxl(bomb, sizes)
  make_pxl(decoy, setNames(rep(DECOY_MEMBER_BYTES, length(sizes)), names(sizes)))
  file.copy(bomb, input)
  list(input = input, decoy = decoy, bomb = bomb)
}

# Patch the central-directory uncompressed size so utils::unzip(list = TRUE)
# reports `declared` while the stored body stays `payload`.
forge_declared_size <- function(path, declared) {
  raw <- readBin(path, "raw", file.info(path)$size)
  sig <- as.raw(c(0x50, 0x4b, 0x01, 0x02))
  hits <- which(raw == sig[[1]])
  patched <- FALSE
  for (i in hits) {
    if (i + 27 > length(raw)) next
    if (!all(raw[i:(i + 3)] == sig)) next
    bytes <- writeBin(as.integer(declared), raw(), size = 4L, endian = "little")
    raw[i + 24:27] <- bytes
    patched <- TRUE
  }
  if (!patched) stop("central directory not found")
  writeBin(raw, path)
  invisible(path)
}

test_that("ReadMPX_counts refuses an oversized adata.h5ad before writing it", {
  pair <- make_pair(c("adata.h5ad" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_counts(path, verbose = FALSE),
    "adata.h5ad",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_counts does not size-refuse a member under the limit", {
  withr::local_options(.new = setNames(list(TEST_MEMBER_LIMIT), ZIP_MEMBER_LIMIT_OPTION))
  pair <- make_pair(c("adata.h5ad" = DECOY_MEMBER_BYTES))
  err <- tryCatch(
    ReadMPX_counts(pair$input, verbose = FALSE),
    error = function(e) e
  )
  expect_s3_class(err, "error")
  expect_false(inherits(err, "pixelator_zip_member_too_large"))
})

test_that("ReadMPX_Seurat refuses an oversized adata.h5ad before writing it", {
  pair <- make_pair(c("adata.h5ad" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) {
      ReadMPX_Seurat(
        path,
        verbose = FALSE,
        load_cell_graphs = FALSE,
        load_polarity_scores = FALSE,
        load_colocalization_scores = FALSE
      )
    },
    "adata.h5ad",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_item refuses an oversized polarization.parquet before writing it", {
  pair <- make_pair(c("polarization.parquet" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_item(path, items = "polarization", verbose = FALSE),
    "polarization.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_item refuses an oversized colocalization.parquet before writing it", {
  pair <- make_pair(c("colocalization.parquet" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_item(path, items = "colocalization", verbose = FALSE),
    "colocalization.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_polarization refuses an oversized polarization.parquet before writing it", {
  pair <- make_pair(c("polarization.parquet" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_polarization(path, verbose = FALSE),
    "polarization.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_colocalization refuses an oversized colocalization.parquet before writing it", {
  pair <- make_pair(c("colocalization.parquet" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_colocalization(path, verbose = FALSE),
    "colocalization.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_edgelist refuses an oversized edgelist.parquet before writing it", {
  pair <- make_pair(c("edgelist.parquet" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_edgelist(path, verbose = FALSE),
    "edgelist.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_arrow_edgelist refuses an oversized edgelist.parquet before writing it", {
  pair <- make_pair(c("edgelist.parquet" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_arrow_edgelist(path, verbose = FALSE),
    "edgelist.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_metadata refuses an oversized metadata.json before writing it", {
  pair <- make_pair(c("metadata.json" = OVERSIZED_MEMBER_BYTES))
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_metadata(path),
    "metadata.json",
    TEST_MEMBER_LIMIT
  )
})

test_that("ReadMPX_layouts refuses an oversized layout member before writing it", {
  member <- "layouts.parquet/layout=bipartite/component=cell1/part-0.parquet"
  sizes <- setNames(OVERSIZED_MEMBER_BYTES, member)
  pair <- make_pair(sizes)
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) ReadMPX_layouts(path, cells = "cell1", verbose = FALSE),
    "part-0.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("LoadCellGraphs refuses an oversized edgelist.parquet before writing it", {
  pair <- make_pair(c(
    "adata.h5ad" = DECOY_MEMBER_BYTES,
    "edgelist.parquet" = OVERSIZED_MEMBER_BYTES,
    "metadata.json" = DECOY_MEMBER_BYTES,
    "polarization.parquet" = DECOY_MEMBER_BYTES,
    "colocalization.parquet" = DECOY_MEMBER_BYTES
  ))
  counts <- matrix(1L, nrow = 1, ncol = 1, dimnames = list("m", "c1"))
  fs_map <- tibble::tibble(
    id_map = list(tibble::tibble(current_id = "c1", original_id = "c1")),
    sample = 1L,
    pxl_file = pair$input
  )
  assay <- CreateCellGraphAssay(
    counts,
    cellgraphs = list(c1 = NULL),
    fs_map = fs_map
  )
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) {
      fs_map$pxl_file <- path
      slot(assay, "fs_map") <- fs_map
      LoadCellGraphs(assay, cells = "c1", verbose = FALSE, add_marker_counts = FALSE)
    },
    "edgelist.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("writing a pxl refuses an oversized metadata.json before writing it", {
  pair <- make_pair(c("metadata.json" = OVERSIZED_MEMBER_BYTES))
  out <- tempfile("pxl-out-")
  dir.create(out)
  fs_map <- tibble::tibble(
    id_map = list(tibble::tibble(current_id = "c1", original_id = "c1")),
    sample = 1L,
    pxl_file = pair$input
  )
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) {
      fs_map$pxl_file <- path
      pixelatorR:::.write_json_meta_data(fs_map, pxl_folder = out)
    },
    "metadata.json",
    TEST_MEMBER_LIMIT
  )
})

test_that("merging pxl metadata refuses an oversized metadata.json before writing it", {
  pair <- make_pair(c("metadata.json" = OVERSIZED_MEMBER_BYTES))
  other <- make_pair(c("metadata.json" = DECOY_MEMBER_BYTES))
  out <- tempfile("pxl-out-")
  dir.create(out)
  fs_map <- tibble::tibble(
    id_map = list(
      tibble::tibble(current_id = "c1", original_id = "c1"),
      tibble::tibble(current_id = "c2", original_id = "c2")
    ),
    sample = c(1L, 2L),
    pxl_file = c(pair$input, other$input)
  )
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) {
      fs_map$pxl_file[[1]] <- path
      pixelatorR:::.write_json_meta_data(fs_map, pxl_folder = out)
    },
    "metadata.json",
    TEST_MEMBER_LIMIT
  )
})

test_that("writing a pxl refuses an oversized edgelist.parquet before writing it", {
  pair <- make_pair(c("edgelist.parquet" = OVERSIZED_MEMBER_BYTES))
  out <- tempfile("pxl-out-")
  dir.create(out)
  fs_map <- tibble::tibble(
    id_map = list(tibble::tibble(current_id = "c1", original_id = "c1")),
    sample = 1L,
    pxl_file = pair$input
  )
  expect_oversized_member_refused(
    pair$input, pair$decoy, pair$bomb,
    function(path) {
      fs_map$pxl_file <- path
      pixelatorR:::.merge_and_write_edgelists_to_parquet(fs_map, pxl_folder = out)
    },
    "edgelist.parquet",
    TEST_MEMBER_LIMIT
  )
})

test_that("the default limit refuses a member declared larger than 1 GiB", {
  old <- options(setNames(list(NULL), ZIP_MEMBER_LIMIT_OPTION))
  on.exit(options(old), add = TRUE)
  root <- tempfile("pxl-forged-")
  dir.create(root)
  input <- file.path(root, "forged.pxl")
  payload <- charToRaw("not-a-count-matrix")
  stage <- file.path(root, "stage")
  dir.create(stage)
  writeBin(payload, file.path(stage, "adata.h5ad"))
  owd <- setwd(stage)
  on.exit(setwd(owd), add = TRUE)
  status <- utils::zip(input, "adata.h5ad")
  setwd(owd)
  expect_identical(status, 0L)
  forge_declared_size(input, ZIP_MEMBER_LIMIT_DEFAULT + 1)
  listed <- utils::unzip(input, list = TRUE)
  expect_equal(listed$Length[[1]], ZIP_MEMBER_LIMIT_DEFAULT + 1)
  before <- oversized_paths(tempdir(), ZIP_MEMBER_LIMIT_DEFAULT)
  watch <- start_watch(tempdir())
  err <- tryCatch(ReadMPX_counts(input, verbose = FALSE), error = function(e) e)
  seen <- watch_max(watch)
  tools::pskill(watch$pid)
  after <- oversized_paths(tempdir(), ZIP_MEMBER_LIMIT_DEFAULT)
  expect_true(inherits(err, "pixelator_zip_member_too_large"))
  if (inherits(err, "condition")) {
    expect_match(conditionMessage(err), "adata.h5ad", fixed = TRUE)
  }
  expect_lte(seen, ZIP_MEMBER_LIMIT_DEFAULT)
  created <- setdiff(after, before)
  expect_length(created, 0L)
  unlink(created)
})
