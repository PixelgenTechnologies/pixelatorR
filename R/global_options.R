#' Global Options in pixelatorR
#'
#' Information about global options provided in pixelatorR.
#'
#' Available options:
#' \itemize{
#'    \item{\code{pixelatorR.verbose} Whether to print messages to the console.}
#'    \item{\code{pixelatorR.max_uncompressed_bytes} The maximum number of uncompressed
#'    bytes extracted from a PXL file with MPX data in a single read. Defaults to 4 GiB.}
#'    \item{\code{pixelatorR.max_compression_ratio} The maximum ratio between the
#'    uncompressed and compressed size of a member (larger than 1 MiB) extracted from
#'    a PXL file with MPX data. Defaults to 100. \code{Inf} disables the check.}
#' }
#'
#' @section Extraction limits:
#' Reading MPX data (e.g. edgelists, count matrices, layouts and metadata) extracts
#' members of the PXL (zip) file to a new temporary directory. The sizes recorded
#' in the PXL file are checked before anything is written, and a read is refused
#' if the members it needs are larger than \code{pixelatorR.max_uncompressed_bytes}
#' in total, or if a member is compressed more than \code{pixelatorR.max_compression_ratio}
#' times. Set \code{options(pixelatorR.max_uncompressed_bytes = 16 * 1024^3)} to allow
#' up to 16 GiB.
#'
#' @section Verbosity:
#' Verbosity can be turned off globally for all pixelatorR function by setting
#' \code{options(pixelatorR.verbose = FALSE)}.
#'
#' @examples
#' # Turn off verbosity
#' options(pixelatorR.verbose = FALSE)
#'
#' @name pixelatorR_options
#' @rdname pixelatorR_options
NULL
