#' Global Options in pixelatorR
#'
#' Information about global options provided in pixelatorR.
#'
#' Available options:
#' \itemize{
#'    \item{\code{pixelatorR.verbose} Whether to print messages to the console.}
#'    \item{\code{pixelatorR.max_zip_member_bytes} The maximum number of uncompressed
#'    bytes that may be extracted from an MPX PXL file in a single read (default
#'    \code{2^30}, 1 GiB).}
#' }
#'
#' @section Extraction limit:
#' MPX PXL files are zip archives. Functions that read data from them, such as
#' \code{\link{ReadMPX_counts}}, \code{\link{ReadMPX_Seurat}}, \code{\link{ReadMPX_item}},
#' \code{\link{ReadMPX_metadata}}, \code{\link{ReadMPX_layouts}} and \code{\link{LoadCellGraphs}},
#' extract the members they need into the session temporary directory. Extraction stops
#' with an error of class \code{pixelator_zip_member_too_large} once the uncompressed data
#' would exceed \code{pixelatorR.max_zip_member_bytes} bytes, so that a malformed or malicious
#' file cannot fill the disk. Increase the limit for trusted files with very large members,
#' e.g. \code{options(pixelatorR.max_zip_member_bytes = 2^34)}.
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
