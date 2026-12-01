# Spec for the edgelist decompression-bomb fix.
#
# These tests fail while the product extracts edgelist.parquet without
# bounding its uncompressed size. They are expected to pass once that is fixed.
#
# Contract:
# - pixelatorR:::.pxl_uncompressed_byte_limit() is the limit extraction
#   enforces. options("pixelatorR.max_uncompressed_bytes") overrides it.
#   With the option unset, the helper returns a finite default.
# - A member whose zip central-directory uncompressed size is greater than that
#   limit is refused with an error of class "pixelatorR_uncompressed_limit"
#   whose message contains "uncompressed size".
# - Refusal happens before any byte of that member is written, and before
#   edgelist.parquet is created in the shared session temporary directory
#   (tempdir() / fs::path_temp()).
# - The size that is enforced is the size of the bytes that are extracted.
#   Listing the archive and then opening the same path again is not enough:
#   the second open below sees a different archive. A member that is accepted
#   must be extracted into a directory created for that call, not as
#   tempdir()/edgelist.parquet.
#
# Untested operations that also unzip without a size check, but do not extract
# edgelist.parquet: ReadMPX_counts (adata.h5ad), ReadMPX_metadata
# (metadata.json), ReadMPX_layouts, and the non-edgelist branch of
# ReadMPX_item. ReadMPX_Seurat(load_cell_graphs = TRUE) reaches the edgelist
# extraction only by calling LoadCellGraphs, which is tested here. PNA
# LoadCellGraphs reads the PXL file through DuckDB and does not unzip an
# edgelist member.

PXL_MEMBER_LIMIT <- 256L * 1024L
PXL_BIG_MEMBER <- 2L * 1024L * 1024L
PXL_SMALL_MEMBER <- 128L

pxl_tool_cache <- new.env(parent = emptyenv())

pxl_reopen_swap_c <- r"(
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <fcntl.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static int (*real_open)(const char *, int, ...);
static FILE *(*real_fopen)(const char *, const char *);
static FILE *(*real_fopen64)(const char *, const char *);
static int swapping = 0;

static void init_syms(void) __attribute__((constructor));
static void init_syms(void) {
  if (!real_open)
    real_open = (int (*)(const char *, int, ...))dlsym(RTLD_NEXT, "open");
  if (!real_fopen)
    real_fopen = (FILE *(*)(const char *, const char *))dlsym(RTLD_NEXT, "fopen");
  if (!real_fopen64)
    real_fopen64 = (FILE *(*)(const char *, const char *))dlsym(RTLD_NEXT, "fopen64");
}

static int copy_file(const char *src, const char *dst) {
  int in = real_open(src, O_RDONLY, 0);
  if (in < 0) return -1;
  int out = real_open(dst, O_WRONLY | O_TRUNC, 0);
  if (out < 0) { close(in); return -1; }
  char buf[65536];
  for (;;) {
    ssize_t n = read(in, buf, sizeof buf);
    if (n == 0) break;
    if (n < 0) { close(in); close(out); return -1; }
    ssize_t off = 0;
    while (off < n) {
      ssize_t w = write(out, buf + off, (size_t)(n - off));
      if (w < 0) { close(in); close(out); return -1; }
      off += w;
    }
  }
  close(in);
  close(out);
  return 0;
}

static void maybe_swap(const char *pathname) {
  if (swapping || !pathname) return;
  const char *armed = getenv("PXL_SWAP_ARMED");
  const char *watch = getenv("PXL_WATCH_PATH");
  const char *bomb = getenv("PXL_BOMB_PATH");
  const char *count_path = getenv("PXL_OPEN_COUNT");
  if (!armed || strcmp(armed, "1") != 0 || !watch || !bomb || !count_path) return;
  if (strcmp(pathname, watch) != 0) return;

  swapping = 1;
  int cfd = real_open(count_path, O_RDWR | O_CREAT, 0644);
  int count = 0;
  if (cfd >= 0) {
    char buf[32];
    ssize_t n = read(cfd, buf, sizeof buf - 1);
    if (n > 0) { buf[n] = 0; count = atoi(buf); }
    count += 1;
    if (lseek(cfd, 0, SEEK_SET) == 0) {
      int len = snprintf(buf, sizeof buf, "%d\n", count);
      if (ftruncate(cfd, 0) == 0) {
        ssize_t off = 0;
        while (off < len) {
          ssize_t w = write(cfd, buf + off, (size_t)(len - off));
          if (w < 0) break;
          off += w;
        }
      }
    }
    close(cfd);
  }
  if (count >= 2) copy_file(bomb, watch);
  swapping = 0;
}

FILE *fopen(const char *pathname, const char *mode) {
  maybe_swap(pathname);
  return real_fopen(pathname, mode);
}

FILE *fopen64(const char *pathname, const char *mode) {
  maybe_swap(pathname);
  return real_fopen64(pathname, mode);
}
)"

pxl_watch_c <- r"(
#define _GNU_SOURCE
#include <errno.h>
#include <limits.h>
#include <poll.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/inotify.h>
#include <sys/stat.h>
#include <unistd.h>

#define MAXW 2048
static int ifd;
static FILE *logf;
static int wds[MAXW];
static char *wpaths[MAXW];
static int nw;
static volatile sig_atomic_t stopflag;

static void on_term(int sig) { (void)sig; stopflag = 1; }

static void add_watch(const char *path) {
  if (nw >= MAXW) return;
  int wd = inotify_add_watch(ifd, path, IN_CREATE | IN_CLOSE_WRITE | IN_MOVED_TO);
  if (wd < 0) return;
  for (int i = 0; i < nw; i++) if (wds[i] == wd) return;
  wds[nw] = wd;
  wpaths[nw] = strdup(path);
  nw++;
}

static const char *path_for(int wd) {
  for (int i = 0; i < nw; i++) if (wds[i] == wd) return wpaths[i];
  return NULL;
}

static void log_event(const char *full, int create) {
  struct stat st;
  int is_dir = 0;
  long long sz = -1;
  if (stat(full, &st) == 0) {
    if (S_ISDIR(st.st_mode)) is_dir = 1;
    else if (S_ISREG(st.st_mode)) sz = (long long)st.st_size;
  }
  if (create) fprintf(logf, "CREATE\t%s\n", full);
  else fprintf(logf, "%lld\t%s\n", sz, full);
  fflush(logf);
  if (is_dir) add_watch(full);
}

int main(int argc, char **argv) {
  if (argc < 3) return 2;
  logf = fopen(argv[1], "w");
  if (!logf) return 2;
  ifd = inotify_init1(IN_NONBLOCK);
  if (ifd < 0) return 2;
  for (int i = 2; i < argc; i++) add_watch(argv[i]);
  signal(SIGTERM, on_term);
  signal(SIGINT, on_term);
  printf("READY\n");
  fflush(stdout);
  char buf[16 * (sizeof(struct inotify_event) + NAME_MAX + 1)];
  while (!stopflag) {
    struct pollfd pfd;
    pfd.fd = ifd;
    pfd.events = POLLIN;
    int pr = poll(&pfd, 1, 200);
    if (pr < 0) { if (errno == EINTR) continue; break; }
    if (pr == 0) continue;
    ssize_t n = read(ifd, buf, sizeof buf);
    if (n < 0) { if (errno == EAGAIN || errno == EINTR) continue; break; }
    for (ssize_t off = 0; off < n; ) {
      struct inotify_event *ev = (struct inotify_event *)(buf + off);
      const char *base = path_for(ev->wd);
      if (base && ev->len > 0 && ev->name[0]) {
        char full[PATH_MAX];
        snprintf(full, sizeof full, "%s/%s", base, ev->name);
        if (ev->mask & IN_CREATE) log_event(full, 1);
        if (ev->mask & (IN_CLOSE_WRITE | IN_MOVED_TO)) log_event(full, 0);
      }
      off += (ssize_t)(sizeof(struct inotify_event) + ev->len);
    }
  }
  fclose(logf);
  return 0;
}
)"

compile_c_tool <- function(source, output, shared = FALSE) {
  src <- tempfile(fileext = ".c")
  writeLines(source, src)
  args <- c("-O2", "-o", output, src)
  if (shared) args <- c("-shared", "-fPIC", "-O2", "-o", output, src, "-ldl")
  status <- system2("gcc", args, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(status, "status")) && !identical(attr(status, "status"), 0)) {
    stop(paste(c("failed to compile test tool:", status), collapse = "\n"), call. = FALSE)
  }
  if (!file.exists(output)) {
    stop("compiler did not write the test tool", call. = FALSE)
  }
  output
}

ensure_watch_bin <- function() {
  bin <- Sys.getenv("PXL_WATCH_BIN", unset = "")
  if (!nzchar(bin)) bin <- pxl_tool_cache$watch
  if (is.null(bin)) bin <- ""
  if (nzchar(bin) && file.exists(bin)) return(bin)
  out <- file.path(tempdir(), "pxl_watch")
  compile_c_tool(pxl_watch_c, out, shared = FALSE)
  pxl_tool_cache$watch <- out
  out
}

ensure_swap_so <- function() {
  so <- Sys.getenv("PXL_SWAP_SO", unset = "")
  if (!nzchar(so)) so <- pxl_tool_cache$swap
  if (is.null(so)) so <- ""
  if (nzchar(so) && file.exists(so)) return(so)
  out <- file.path(tempdir(), "pxl_reopen_swap.so")
  compile_c_tool(pxl_reopen_swap_c, out, shared = TRUE)
  pxl_tool_cache$swap <- out
  out
}

write_zeros <- function(path, nbytes) {
  con <- file(path, "wb")
  on.exit(close(con), add = TRUE)
  chunk <- raw(65536L)
  left <- as.numeric(nbytes)
  while (left > 0) {
    k <- min(length(chunk), left)
    writeBin(chunk[seq_len(k)], con)
    left <- left - k
  }
  invisible(path)
}

# PXL container with a highly compressible edgelist member of exactly nbytes.
make_pxl <- function(edgelist_nbytes, path = tempfile(fileext = ".pxl")) {
  stage <- tempfile("pxl-stage-")
  dir.create(stage)
  write_zeros(file.path(stage, "edgelist.parquet"), edgelist_nbytes)
  writeBin(charToRaw("not-an-h5ad"), file.path(stage, "adata.h5ad"))
  writeBin(charToRaw("{}"), file.path(stage, "metadata.json"))
  owd <- getwd()
  setwd(stage)
  on.exit(setwd(owd), add = TRUE)
  zip_status <- utils::zip(
    zipfile = path,
    files = c("edgelist.parquet", "adata.h5ad", "metadata.json"),
    flags = "-q -9"
  )
  if (!identical(zip_status, 0L)) {
    stop("utils::zip failed while building the test archive", call. = FALSE)
  }
  normalizePath(path, mustWork = TRUE)
}

make_fs_map <- function(pxl) {
  tibble::tibble(
    id_map = list(tibble::tibble(
      current_id = "cellA",
      original_id = "cellA"
    )),
    sample = 1L,
    pxl_file = pxl
  )
}

make_cg_assay <- function(pxl, version = c("v3", "v5")) {
  version <- match.arg(version)
  counts <- matrix(1L, nrow = 1L, ncol = 1L, dimnames = list("CD3", "cellA"))
  fs_map <- make_fs_map(pxl)
  graphs <- list(cellA = NULL)
  if (version == "v3") {
    CreateCellGraphAssay(
      counts,
      cellgraphs = graphs,
      fs_map = fs_map,
      verbose = FALSE
    )
  } else {
    CreateCellGraphAssay5(
      counts,
      cellgraphs = graphs,
      fs_map = fs_map,
      verbose = FALSE
    )
  }
}

parse_watch <- function(events) {
  creates <- character()
  sizes <- numeric()
  paths <- character()
  for (line in events) {
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 2L) next
    if (identical(parts[[1]], "CREATE")) {
      creates <- c(creates, parts[[2]])
    } else {
      sizes <- c(sizes, suppressWarnings(as.numeric(parts[[1]])))
      paths <- c(paths, parts[[2]])
    }
  }
  list(creates = creates, size = sizes, path = paths)
}

shared_edgelist_paths <- function() {
  unique(c(
    file.path(tempdir(), "edgelist.parquet"),
    as.character(fs::path(fs::path_temp(), "edgelist.parquet"))
  ))
}

norm_path <- function(path) {
  normalizePath(path, mustWork = FALSE, winslash = "/")
}

is_shared_edgelist <- function(path) {
  norm_path(path) %in% norm_path(shared_edgelist_paths())
}

with_write_log <- function(dirs, expr) {
  bin <- ensure_watch_bin()
  log_dir <- "/tmp/pxl-edgelist-watch-logs"
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  log <- tempfile("log-", tmpdir = log_dir)
  proc <- processx::process$new(
    bin,
    c(log, dirs),
    stdout = "|",
    stderr = "|"
  )
  ready <- FALSE
  deadline <- Sys.time() + 5
  while (Sys.time() < deadline) {
    proc$poll_io(200)
    lines <- proc$read_output_lines()
    if (length(lines) && any(grepl("READY", lines, fixed = TRUE))) {
      ready <- TRUE
      break
    }
    if (!proc$is_alive()) break
  }
  if (!ready) {
    stop(
      paste(c(
        "write watcher did not start",
        proc$read_all_error(),
        proc$read_all_output()
      ), collapse = "\n"),
      call. = FALSE
    )
  }
  on.exit({
    if (proc$is_alive()) proc$kill()
  }, add = TRUE)
  result <- tryCatch(force(expr), error = function(e) e)
  Sys.sleep(0.3)
  if (proc$is_alive()) proc$kill()
  proc$wait(2000)
  events <- if (file.exists(log)) readLines(log, warn = FALSE) else character()
  list(result = result, events = events)
}

oversized_writes <- function(parsed, limit) {
  keep <- !is.na(parsed$size) & parsed$size > limit
  if (!any(keep)) character() else parsed$path[keep]
}

edgelist_writes <- function(parsed, nbytes = NULL) {
  base_ok <- basename(parsed$path) == "edgelist.parquet"
  if (!is.null(nbytes)) {
    base_ok <- base_ok & !is.na(parsed$size) & parsed$size == nbytes
  }
  parsed$path[base_ok]
}

drop_new_tempfiles <- function(before, root = tempdir()) {
  after <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE)
  unlink(setdiff(after, before), recursive = TRUE)
}

expect_refused_without_write <- function(result, events, limit) {
  expect_s3_class(result, "error")
  expect_true(
    inherits(result, "pixelatorR_uncompressed_limit"),
    info = paste(c(class(result), conditionMessage(result)), collapse = " | ")
  )
  expect_match(conditionMessage(result), "uncompressed size", ignore.case = TRUE)
  parsed <- parse_watch(events)
  huge <- oversized_writes(parsed, limit)
  expect_true(
    length(huge) == 0L,
    info = paste("wrote past the limit:", paste(huge, collapse = ", "))
  )
  shared <- c(parsed$path, parsed$creates)
  shared <- shared[vapply(shared, is_shared_edgelist, logical(1))]
  expect_true(
    length(shared) == 0L,
    info = paste("created the shared edgelist path:", paste(shared, collapse = ", "))
  )
}

expect_small_member_extracted_aside <- function(events, nbytes) {
  parsed <- parse_watch(events)
  written <- edgelist_writes(parsed, nbytes = nbytes)
  expect_true(
    length(written) >= 1L,
    info = paste(c("expected the under-limit member to be extracted", events), collapse = "\n")
  )
  shared <- written[vapply(written, is_shared_edgelist, logical(1))]
  expect_true(
    length(shared) == 0L,
    info = paste("extracted into the shared temp directory:", paste(shared, collapse = ", "))
  )
  parents <- unique(dirname(written))
  created_parents <- parents[norm_path(parents) %in% norm_path(parsed$creates)]
  expect_true(
    length(created_parents) == length(parents),
    info = paste(
      "extraction directory was not created for this call:",
      paste(setdiff(parents, created_parents), collapse = ", ")
    )
  )
  huge <- oversized_writes(parsed, PXL_MEMBER_LIMIT)
  expect_true(
    length(huge) == 0L,
    info = paste("wrote past the limit:", paste(huge, collapse = ", "))
  )
}

local_limit <- function() {
  withr::local_options(
    pixelatorR.max_uncompressed_bytes = PXL_MEMBER_LIMIT,
    pixelatorR.verbose = FALSE
  )
}

run_toctou_child <- function() {
  libs <- Sys.getenv("PXL_LIBS", unset = "")
  if (nzchar(libs)) .libPaths(strsplit(libs, ":", fixed = TRUE)[[1]])
  pkg <- Sys.getenv("PXL_PKG_DIR", unset = "")
  if (nzchar(pkg) && file.exists(file.path(pkg, "DESCRIPTION")) &&
      requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(pkg, quiet = TRUE)
  } else {
    library(pixelatorR)
  }
  scenario <- Sys.getenv("PXL_TOCTOU_CHILD")
  limit <- as.integer(Sys.getenv("PXL_LIMIT"))
  small_n <- as.integer(Sys.getenv("PXL_SMALL"))
  big_n <- as.integer(Sys.getenv("PXL_BIG"))
  options(
    pixelatorR.max_uncompressed_bytes = limit,
    pixelatorR.verbose = FALSE
  )

  small <- make_pxl(small_n)
  bomb <- make_pxl(big_n)
  watch <- tempfile(fileext = ".pxl")
  file.copy(small, watch, overwrite = TRUE)
  watch <- normalizePath(watch, mustWork = TRUE)
  count_path <- tempfile("pxl-open-count-")
  writeLines("0", count_path)
  Sys.setenv(
    PXL_SWAP_ARMED = "0",
    PXL_WATCH_PATH = watch,
    PXL_BOMB_PATH = bomb,
    PXL_OPEN_COUNT = count_path
  )

  extra_dirs <- character()
  call <- switch(
    scenario,
    load = {
      assay <- suppressWarnings(make_cg_assay(watch, "v3"))
      function() LoadCellGraphs(assay, cells = "cellA", verbose = FALSE)
    },
    seurat = {
      assay <- suppressWarnings(make_cg_assay(watch, "v3"))
      object <- SeuratObject::CreateSeuratObject(counts = assay, assay = "mpxCells")
      function() LoadCellGraphs(object, cells = "cellA", verbose = FALSE)
    },
    arrow = {
      function() ReadMPX_arrow_edgelist(watch, verbose = FALSE)
    },
    edgelist = {
      function() ReadMPX_edgelist(watch, verbose = FALSE)
    },
    merge = {
      folder <- tempfile("pxl-merge-")
      dir.create(folder)
      extra_dirs <<- folder
      fs_map <- make_fs_map(watch)
      function() pixelatorR:::.merge_and_write_edgelists_to_parquet(fs_map, folder)
    },
    stop("unknown TOCTOU scenario", call. = FALSE)
  )

  writeLines("0", count_path)
  Sys.setenv(PXL_SWAP_ARMED = "1")
  watched <- with_write_log(unique(c(tempdir(), extra_dirs)), call())
  Sys.setenv(PXL_SWAP_ARMED = "0")
  parsed <- parse_watch(watched$events)
  huge <- oversized_writes(parsed, limit)
  shared <- c(parsed$path, parsed$creates)
  shared <- shared[vapply(shared, is_shared_edgelist, logical(1))]
  ok <- length(huge) == 0L && length(shared) == 0L
  if (!ok) {
    message("TOCTOU scenario ", scenario, " wrote an unbounded member")
    message("oversized: ", paste(huge, collapse = ", "))
    message("shared: ", paste(shared, collapse = ", "))
    message("events:\n", paste(watched$events, collapse = "\n"))
    if (inherits(watched$result, "error")) {
      message("result: ", conditionMessage(watched$result))
    }
  }
  quit(status = if (ok) 0L else 1L, save = "no")
}

if (nzchar(Sys.getenv("PXL_TOCTOU_CHILD", unset = ""))) {
  run_toctou_child()
}

find_pkg_dir <- function() {
  candidates <- unique(c(
    Sys.getenv("PXL_PKG_DIR", unset = ""),
    getwd(),
    normalizePath(file.path(getwd(), ".."), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE)
  ))
  candidates <- candidates[nzchar(candidates)]
  for (cand in candidates) {
    if (file.exists(file.path(cand, "DESCRIPTION"))) {
      return(normalizePath(cand, mustWork = TRUE))
    }
  }
  stop("Could not find the pixelatorR package root from ", getwd(), call. = FALSE)
}

run_toctou <- function(scenario) {
  so <- ensure_swap_so()
  bin <- ensure_watch_bin()
  test_file <- normalizePath(
    testthat::test_path("test-pxl-edgelist-uncompressed-limit.R"),
    mustWork = TRUE
  )
  pkg <- find_pkg_dir()
  keep <- c(
    "PATH", "HOME", "USER", "LOGNAME", "LANG", "LC_ALL", "LC_CTYPE",
    "TMPDIR", "TMP", "TEMP", "LD_LIBRARY_PATH", "R_HOME"
  )
  env <- Sys.getenv()
  env <- env[names(env) %in% keep]
  env["LD_PRELOAD"] <- so
  env["PXL_TOCTOU_CHILD"] <- scenario
  env["PXL_PKG_DIR"] <- pkg
  env["PXL_LIBS"] <- paste(.libPaths(), collapse = ":")
  env["PXL_LIMIT"] <- as.character(PXL_MEMBER_LIMIT)
  env["PXL_SMALL"] <- as.character(PXL_SMALL_MEMBER)
  env["PXL_BIG"] <- as.character(PXL_BIG_MEMBER)
  env["PXL_WATCH_BIN"] <- bin
  env["PXL_SWAP_SO"] <- so
  env["PXL_SWAP_ARMED"] <- "0"
  log <- tempfile("toctou-")
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    normalizePath(test_file, mustWork = TRUE),
    stdout = log,
    stderr = log,
    env = paste0(names(env), "=", env)
  )
  output <- paste(readLines(log, warn = FALSE), collapse = "\n")
  expect_identical(
    status,
    0L,
    info = paste0("scenario ", scenario, " status ", status, "\n", output)
  )
}

test_that("the effective uncompressed limit follows the option and stays finite", {
  # .pxl_uncompressed_byte_limit() is the value extraction must enforce.
  # When the option is set, that value is the limit. When the option is
  # unset, the result is still a finite default, so a missing option cannot
  # mean "extract any size".
  has_limit <- exists(
    ".pxl_uncompressed_byte_limit",
    envir = asNamespace("pixelatorR"),
    inherits = FALSE
  )
  expect_true(
    has_limit,
    info = "pixelatorR:::.pxl_uncompressed_byte_limit() must report the enforced limit"
  )
  if (!has_limit) {
    return()
  }
  withr::local_options(pixelatorR.max_uncompressed_bytes = 12345)
  expect_identical(pixelatorR:::.pxl_uncompressed_byte_limit(), 12345)
  options(pixelatorR.max_uncompressed_bytes = NULL)
  limit <- pixelatorR:::.pxl_uncompressed_byte_limit()
  expect_true(
    is.numeric(limit) && length(limit) == 1L && is.finite(limit) && limit >= 1
  )
})

test_that("LoadCellGraphs refuses an oversized edgelist before writing it", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_BIG_MEMBER)
  listed <- utils::unzip(pxl, list = TRUE)
  edgelist_row <- listed[listed$Name == "edgelist.parquet", , drop = FALSE]
  expect_gt(edgelist_row$Length, PXL_MEMBER_LIMIT)
  expect_lt(file.size(pxl), PXL_MEMBER_LIMIT)
  for (version in c("v3", "v5")) {
    assay <- suppressWarnings(make_cg_assay(pxl, version))
    watched <- with_write_log(tempdir(), {
      LoadCellGraphs(assay, cells = "cellA", verbose = FALSE)
    })
    expect_refused_without_write(watched$result, watched$events, PXL_MEMBER_LIMIT)
  }
})

test_that("LoadCellGraphs on a Seurat object refuses an oversized edgelist before writing it", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_BIG_MEMBER)
  assay <- suppressWarnings(make_cg_assay(pxl, "v3"))
  object <- SeuratObject::CreateSeuratObject(counts = assay, assay = "mpxCells")
  watched <- with_write_log(tempdir(), {
    LoadCellGraphs(object, cells = "cellA", verbose = FALSE)
  })
  expect_refused_without_write(watched$result, watched$events, PXL_MEMBER_LIMIT)
})

test_that("an under-limit edgelist is extracted into a fresh directory", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_SMALL_MEMBER)
  assay <- suppressWarnings(make_cg_assay(pxl, "v3"))
  watched <- with_write_log(tempdir(), {
    LoadCellGraphs(assay, cells = "cellA", verbose = FALSE)
  })
  expect_small_member_extracted_aside(watched$events, PXL_SMALL_MEMBER)
})

test_that("ReadMPX_arrow_edgelist refuses an oversized edgelist before writing it", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_BIG_MEMBER)
  dest_dir <- tempfile("edgelist-out-")
  dir.create(dest_dir)
  dest <- file.path(dest_dir, "out.parquet")
  watched <- with_write_log(c(tempdir(), dest_dir), {
    ReadMPX_arrow_edgelist(pxl, edge_list_file = dest, verbose = FALSE)
  })
  expect_refused_without_write(watched$result, watched$events, PXL_MEMBER_LIMIT)
  expect_false(file.exists(dest) && isTRUE(file.size(dest) > PXL_MEMBER_LIMIT))
})

test_that("ReadMPX_edgelist refuses an oversized edgelist before writing it", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_BIG_MEMBER)
  watched <- with_write_log(tempdir(), {
    ReadMPX_edgelist(pxl, verbose = FALSE)
  })
  expect_refused_without_write(watched$result, watched$events, PXL_MEMBER_LIMIT)
})

test_that("merging edgelists refuses an oversized member before writing it", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_BIG_MEMBER)
  folder <- tempfile("pxl-merge-")
  dir.create(folder)
  fs_map <- make_fs_map(pxl)
  watched <- with_write_log(c(tempdir(), folder), {
    pixelatorR:::.merge_and_write_edgelists_to_parquet(fs_map, folder)
  })
  expect_refused_without_write(watched$result, watched$events, PXL_MEMBER_LIMIT)
  leftover <- list.files(folder, recursive = TRUE, full.names = TRUE)
  leftover_sizes <- file.info(leftover)$size
  expect_false(any(!is.na(leftover_sizes) & leftover_sizes > PXL_MEMBER_LIMIT))
})

test_that("an under-limit edgelist read does not use the shared temp file name", {
  local_limit()
  before <- list.files(tempdir(), recursive = TRUE, full.names = TRUE, all.files = TRUE)
  on.exit(drop_new_tempfiles(before), add = TRUE)
  pxl <- make_pxl(PXL_SMALL_MEMBER)
  watched <- with_write_log(tempdir(), {
    ReadMPX_arrow_edgelist(pxl, verbose = FALSE)
  })
  expect_small_member_extracted_aside(watched$events, PXL_SMALL_MEMBER)
})

test_that("replacing the archive between opens cannot expand a larger edgelist", {
  for (scenario in c("load", "seurat", "arrow", "edgelist", "merge")) {
    run_toctou(scenario)
  }
})
