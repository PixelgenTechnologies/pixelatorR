.pxl_default_uncompressed_byte_limit <- 4 * 1024^3
.pxl_default_compression_ratio_limit <- 100
# Members up to this size are never refused for their compression ratio
.pxl_compression_ratio_grace_bytes <- 1024^2

#' Maximum number of uncompressed bytes extracted from a PXL file
#'
#' Controlled by \code{options(pixelatorR.max_uncompressed_bytes)}. Defaults to
#' 4 GiB.
#'
#' @return A single number
#'
#' @noRd
.pxl_uncompressed_byte_limit <- function() {
  limit <- getOption("pixelatorR.max_uncompressed_bytes", .pxl_default_uncompressed_byte_limit)
  if (!is.numeric(limit) || length(limit) != 1 || is.na(limit) || !is.finite(limit) || limit < 1) {
    cli::cli_abort(
      c("x" = "{.code options(pixelatorR.max_uncompressed_bytes)} must be a single finite number >= 1")
    )
  }
  limit
}

#' Maximum ratio between the uncompressed and compressed size of a PXL member
#'
#' Controlled by \code{options(pixelatorR.max_compression_ratio)}. Defaults to
#' 100. \code{Inf} disables the check.
#'
#' @return A single number
#'
#' @noRd
.pxl_compression_ratio_limit <- function() {
  ratio <- getOption("pixelatorR.max_compression_ratio", .pxl_default_compression_ratio_limit)
  if (!is.numeric(ratio) || length(ratio) != 1 || is.na(ratio) || ratio < 1) {
    cli::cli_abort(
      c("x" = "{.code options(pixelatorR.max_compression_ratio)} must be a single number >= 1")
    )
  }
  ratio
}

#' Extract members from a PXL file with a bound on their uncompressed size
#'
#' The PXL file is opened once, and the zip central directory, the size check
#' and the extracted bytes all come from that connection. Members are written
#' to a new directory created for this call, keeping their paths within the
#' archive. No member is written if the members together declare more than
#' \code{limit} uncompressed bytes or if a member declares an uncompressed size
#' larger than \code{.pxl_compression_ratio_limit()} times its compressed size,
#' and no member is written past its declared size.
#'
#' @param pxl_file Path to a PXL file
#' @param members Names of the members to extract
#' @param limit Maximum total number of uncompressed bytes
#'
#' @return The path to the directory holding the extracted members
#'
#' @noRd
.pxl_extract_members <- function(
  pxl_file,
  members,
  limit = .pxl_uncompressed_byte_limit()
) {
  members <- unique(members)
  for (member in members) {
    .pxl_check_member_name(member, pxl_file)
  }

  con <- file(pxl_file, open = "rb")
  on.exit(close(con), add = TRUE)
  seek(con, where = 0, origin = "end", rw = "read")
  file_size <- seek(con, where = 0, origin = "start", rw = "read")

  entries <- .pxl_zip_entries(con, file_size, pxl_file)
  idx <- match(members, entries$name)
  if (anyNA(idx)) {
    missing_members <- members[is.na(idx)]
    cli::cli_abort(
      c("x" = "{.str {missing_members}} {?is/are} missing from {.file {pxl_file}}"),
      class = "pixelatorR_pxl_missing_member"
    )
  }
  selected <- entries[idx, , drop = FALSE]

  total_size <- sum(selected$uncompressed_size)
  if (total_size > limit) {
    cli::cli_abort(
      c(
        "x" = paste0(
          "The uncompressed size of {.file {members}} in {.file {pxl_file}} is ",
          "{format(total_size, scientific = FALSE, big.mark = ',')} bytes, which exceeds ",
          "the limit of {format(limit, scientific = FALSE, big.mark = ',')} bytes."
        ),
        "i" = "Set {.code options(pixelatorR.max_uncompressed_bytes)} to change the limit."
      ),
      class = "pixelatorR_uncompressed_limit"
    )
  }
  ratio_limit <- .pxl_compression_ratio_limit()
  too_compressed <- selected$uncompressed_size > .pxl_compression_ratio_grace_bytes &
    selected$uncompressed_size > ratio_limit * selected$compressed_size
  if (any(too_compressed)) {
    cli::cli_abort(
      c(
        "x" = paste0(
          "The uncompressed size of {.file {selected$name[too_compressed]}} in {.file {pxl_file}} ",
          "is more than {ratio_limit} times the compressed size."
        ),
        "i" = "Set {.code options(pixelatorR.max_compression_ratio)} to change the limit."
      ),
      class = "pixelatorR_uncompressed_limit"
    )
  }
  for (i in seq_len(nrow(selected))) {
    if (bitwAnd(selected$flags[i], 1L) != 0L) {
      .pxl_abort_malformed(pxl_file, "{.str {selected$name[i]}} is encrypted")
    }
    if (!selected$method[i] %in% c(0, 8)) {
      .pxl_abort_malformed(
        pxl_file,
        "{.str {selected$name[i]}} uses unsupported compression method {selected$method[i]}"
      )
    }
  }

  exdir <- tempfile("pxl_extract_")
  if (!dir.create(exdir, mode = "0700")) {
    cli::cli_abort(c("x" = "Failed to create temporary directory {.file {exdir}}"))
  }
  extracted <- FALSE
  on.exit(if (!extracted) unlink(exdir, recursive = TRUE), add = TRUE)

  for (i in seq_len(nrow(selected))) {
    .pxl_extract_entry(con, file_size, selected[i, , drop = FALSE], exdir, pxl_file)
  }
  extracted <- TRUE
  exdir
}

#' Refuse member names that would resolve outside the extraction directory
#' @noRd
.pxl_check_member_name <- function(member, pxl_file) {
  valid <- is.character(member) && length(member) == 1 && !is.na(member)
  if (valid) {
    path <- sub("[/\\\\]$", "", member)
    parts <- strsplit(path, "[/\\\\]")[[1]]
    valid <- nzchar(path) && !grepl("^[A-Za-z]:", path) && !any(parts %in% c("", ".", ".."))
  }
  if (!valid) {
    .pxl_abort_malformed(pxl_file, "{.str {member}} is not a valid member path")
  }
  invisible(member)
}

#' @noRd
.pxl_abort_malformed <- function(pxl_file, reason, .envir = parent.frame()) {
  cli::cli_abort(
    c(
      "x" = "Failed to read {.file {pxl_file}} as a PXL (zip) file.",
      "i" = reason
    ),
    class = "pixelatorR_pxl_malformed",
    .envir = .envir
  )
}

#' Decode a little-endian unsigned integer from a raw vector
#'
#' @param x A raw vector
#' @param pos 1-based position of the first byte
#' @param size Number of bytes
#'
#' @return A double
#'
#' @noRd
.pxl_le_uint <- function(x, pos, size) {
  sum(as.numeric(x[pos + seq_len(size) - 1L]) * 256^(seq_len(size) - 1L))
}

#' @noRd
.pxl_has_signature <- function(x, pos, signature) {
  pos >= 1 && pos + 3 <= length(x) && identical(x[pos + 0:3], as.raw(signature))
}

#' Read exactly \code{n} bytes at offset \code{where} of an open connection
#' @noRd
.pxl_read_at <- function(con, where, n, file_size, pxl_file) {
  if (where < 0 || n < 0 || where + n > file_size || n > .Machine$integer.max) {
    .pxl_abort_malformed(pxl_file, "A zip record points outside the file")
  }
  seek(con, where = where, origin = "start", rw = "read")
  x <- readBin(con, what = "raw", n = n)
  if (length(x) != n) {
    .pxl_abort_malformed(pxl_file, "The file ended unexpectedly")
  }
  x
}

#' List the entries in the zip central directory of an open connection
#'
#' @return A \code{data.frame} with one row per entry
#'
#' @noRd
.pxl_zip_entries <- function(con, file_size, pxl_file) {
  eocd_sig <- c(0x50, 0x4b, 0x05, 0x06)
  tail_size <- min(file_size, 22 + 65535)
  tail_start <- file_size - tail_size
  tail_bytes <- .pxl_read_at(con, tail_start, tail_size, file_size, pxl_file)
  candidates <- which(tail_bytes == as.raw(eocd_sig[1]))
  candidates <- candidates[candidates <= tail_size - 21]
  candidates <- Filter(function(p) .pxl_has_signature(tail_bytes, p, eocd_sig), candidates)
  if (length(candidates) == 0) {
    .pxl_abort_malformed(pxl_file, "No zip end of central directory record was found")
  }
  p <- max(candidates)
  eocd_pos <- tail_start + p - 1
  if (.pxl_le_uint(tail_bytes, p + 4, 2) != 0 || .pxl_le_uint(tail_bytes, p + 6, 2) != 0) {
    .pxl_abort_malformed(pxl_file, "Multi-volume zip files are not supported")
  }
  n_entries <- .pxl_le_uint(tail_bytes, p + 10, 2)
  cd_size <- .pxl_le_uint(tail_bytes, p + 12, 4)
  cd_offset <- .pxl_le_uint(tail_bytes, p + 16, 4)

  if (n_entries == 0xFFFF || cd_size == 0xFFFFFFFF || cd_offset == 0xFFFFFFFF) {
    locator <- .pxl_read_at(con, eocd_pos - 20, 20, file_size, pxl_file)
    if (!.pxl_has_signature(locator, 1, c(0x50, 0x4b, 0x06, 0x07))) {
      .pxl_abort_malformed(pxl_file, "The zip64 end of central directory locator is missing")
    }
    zip64_eocd <- .pxl_read_at(con, .pxl_le_uint(locator, 9, 8), 56, file_size, pxl_file)
    if (!.pxl_has_signature(zip64_eocd, 1, c(0x50, 0x4b, 0x06, 0x06))) {
      .pxl_abort_malformed(pxl_file, "The zip64 end of central directory record is missing")
    }
    n_entries <- .pxl_le_uint(zip64_eocd, 33, 8)
    cd_size <- .pxl_le_uint(zip64_eocd, 41, 8)
    cd_offset <- .pxl_le_uint(zip64_eocd, 49, 8)
  }

  cd <- .pxl_read_at(con, cd_offset, cd_size, file_size, pxl_file)
  max_entries <- min(n_entries, floor(length(cd) / 46))
  if (n_entries > max_entries) {
    .pxl_abort_malformed(pxl_file, "The zip central directory is truncated")
  }
  name <- character(n_entries)
  flags <- integer(n_entries)
  method <- numeric(n_entries)
  crc <- vector("list", n_entries)
  compressed_size <- numeric(n_entries)
  uncompressed_size <- numeric(n_entries)
  offset <- numeric(n_entries)

  pos <- 1
  for (i in seq_len(n_entries)) {
    if (!.pxl_has_signature(cd, pos, c(0x50, 0x4b, 0x01, 0x02)) || pos + 45 > length(cd)) {
      .pxl_abort_malformed(pxl_file, "The zip central directory is malformed")
    }
    name_len <- .pxl_le_uint(cd, pos + 28, 2)
    extra_len <- .pxl_le_uint(cd, pos + 30, 2)
    comment_len <- .pxl_le_uint(cd, pos + 32, 2)
    next_pos <- pos + 46 + name_len + extra_len + comment_len
    if (next_pos - 1 > length(cd)) {
      .pxl_abort_malformed(pxl_file, "The zip central directory is malformed")
    }
    flags[i] <- as.integer(.pxl_le_uint(cd, pos + 8, 2))
    method[i] <- .pxl_le_uint(cd, pos + 10, 2)
    crc[[i]] <- cd[pos + 16:19]
    sizes <- c(
      uncompressed = .pxl_le_uint(cd, pos + 24, 4),
      compressed = .pxl_le_uint(cd, pos + 20, 4),
      offset = .pxl_le_uint(cd, pos + 42, 4)
    )
    name_raw <- cd[pos + 46 + seq_len(name_len) - 1L]
    if (any(name_raw == as.raw(0))) {
      .pxl_abort_malformed(pxl_file, "A zip entry name contains a NUL byte")
    }
    name[i] <- rawToChar(name_raw)
    if (any(sizes == 0xFFFFFFFF)) {
      extra <- cd[pos + 46 + name_len + seq_len(extra_len) - 1L]
      sizes <- .pxl_zip64_sizes(extra, sizes)
    }
    uncompressed_size[i] <- sizes[["uncompressed"]]
    compressed_size[i] <- sizes[["compressed"]]
    offset[i] <- sizes[["offset"]]
    pos <- next_pos
  }

  entries <- data.frame(
    name = name,
    flags = flags,
    method = method,
    compressed_size = compressed_size,
    uncompressed_size = uncompressed_size,
    offset = offset,
    stringsAsFactors = FALSE
  )
  entries$crc <- crc
  entries
}

#' Replace 32-bit size fields with the values in a zip64 extra field
#' @noRd
.pxl_zip64_sizes <- function(extra, sizes) {
  q <- 1
  while (q + 3 <= length(extra)) {
    id <- .pxl_le_uint(extra, q, 2)
    body_size <- .pxl_le_uint(extra, q + 2, 2)
    body_start <- q + 4
    body_end <- body_start + body_size - 1
    if (body_end > length(extra)) break
    if (id == 1) {
      r <- body_start
      for (field in c("uncompressed", "compressed", "offset")) {
        if (sizes[[field]] == 0xFFFFFFFF && r + 7 <= body_end) {
          sizes[[field]] <- .pxl_le_uint(extra, r, 8)
          r <- r + 8
        }
      }
      break
    }
    q <- body_end + 1
  }
  sizes
}

#' Copy \code{n} bytes starting at offset \code{from} of \code{con} to \code{out_con}
#' @noRd
.pxl_copy_bytes <- function(con, from, n, out_con, pxl_file, chunk_size = 1048576) {
  seek(con, where = from, origin = "start", rw = "read")
  remaining <- n
  while (remaining > 0) {
    x <- readBin(con, what = "raw", n = min(chunk_size, remaining))
    if (length(x) == 0) {
      .pxl_abort_malformed(pxl_file, "The file ended unexpectedly")
    }
    writeBin(x, out_con)
    remaining <- remaining - length(x)
  }
  invisible(NULL)
}

#' Encode a number as a 4-byte little-endian raw vector (modulo 2^32)
#' @noRd
.pxl_le_raw4 <- function(x) {
  x <- x %% 2^32
  as.raw(floor(x / 256^(0:3)) %% 256)
}

#' Extract a single zip entry into \code{exdir}
#'
#' Stored entries are copied as is. Deflated entries are wrapped in a gzip
#' container and inflated through \code{gzfile}, reading at most the declared
#' uncompressed size.
#'
#' @noRd
.pxl_extract_entry <- function(con, file_size, entry, exdir, pxl_file, chunk_size = 1048576) {
  out_path <- file.path(exdir, entry$name)
  if (grepl("/$", entry$name)) {
    dir.create(out_path, recursive = TRUE, showWarnings = FALSE)
    return(invisible(out_path))
  }
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  local_header <- .pxl_read_at(con, entry$offset, 30, file_size, pxl_file)
  if (!.pxl_has_signature(local_header, 1, c(0x50, 0x4b, 0x03, 0x04))) {
    .pxl_abort_malformed(pxl_file, "The local header of {.str {entry$name}} is missing")
  }
  data_start <- entry$offset + 30 +
    .pxl_le_uint(local_header, 27, 2) + .pxl_le_uint(local_header, 29, 2)
  if (data_start + entry$compressed_size > file_size) {
    .pxl_abort_malformed(pxl_file, "The data of {.str {entry$name}} extends past the end of the file")
  }

  if (entry$method == 0) {
    if (entry$compressed_size != entry$uncompressed_size) {
      .pxl_abort_malformed(pxl_file, "The sizes recorded for {.str {entry$name}} do not match")
    }
    out_con <- file(out_path, open = "wb")
    on.exit(close(out_con), add = TRUE)
    .pxl_copy_bytes(con, data_start, entry$compressed_size, out_con, pxl_file, chunk_size)
    return(invisible(out_path))
  }

  gz_path <- tempfile("member_", tmpdir = exdir, fileext = ".gz")
  on.exit(unlink(gz_path), add = TRUE)
  gz_out <- file(gz_path, open = "wb")
  tryCatch(
    {
      writeBin(as.raw(c(0x1f, 0x8b, 0x08, 0, 0, 0, 0, 0, 0, 0xff)), gz_out)
      .pxl_copy_bytes(con, data_start, entry$compressed_size, gz_out, pxl_file, chunk_size)
      writeBin(entry$crc[[1]], gz_out)
      writeBin(.pxl_le_raw4(entry$uncompressed_size), gz_out)
    },
    finally = close(gz_out)
  )

  gz_in <- gzfile(gz_path, open = "rb")
  on.exit(close(gz_in), add = TRUE, after = FALSE)
  out_con <- file(out_path, open = "wb")
  on.exit(close(out_con), add = TRUE, after = FALSE)
  withCallingHandlers(
    {
      remaining <- entry$uncompressed_size
      while (remaining > 0) {
        x <- readBin(gz_in, what = "raw", n = min(chunk_size, remaining))
        if (length(x) == 0) {
          .pxl_abort_malformed(pxl_file, "{.str {entry$name}} is shorter than its recorded size")
        }
        writeBin(x, out_con)
        remaining <- remaining - length(x)
      }
      if (length(readBin(gz_in, what = "raw", n = 1)) > 0) {
        cli::cli_abort(
          c(
            "x" = "{.str {entry$name}} in {.file {pxl_file}} expands past its recorded uncompressed size."
          ),
          class = "pixelatorR_uncompressed_limit"
        )
      }
    },
    warning = function(w) {
      .pxl_abort_malformed(pxl_file, "{.str {entry$name}} is corrupt: {conditionMessage(w)}")
    }
  )
  invisible(out_path)
}
