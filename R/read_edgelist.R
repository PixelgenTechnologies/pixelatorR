#' Read edgelists from a PXL file containing MPX data
#'
#' This function uses arrow to read edgelists from one or several
#' PXL files. The edgelists are stored in parquet files in
#' the \code{outdir} directory which can be modified on disk.
#'
#' @param pxl_file Path to a PXL file
#' @param edge_list_file Path to the output edgelist.parquet file
#' @param verbose Print messages
#' @param ... Parameters passed to other methods
#'
#' @import rlang
#'
#' @return Nothing. The edgelist is saved to a parquet file
#' set with \code{edge_list_file}
#'
#' @examples
#' library(pixelatorR)
#'
#' # Load example data
#' pxl_file <- minimal_mpx_pxl_file()
#' edgelist_arrow <- ReadMPX_arrow_edgelist(pxl_file)
#' edgelist_arrow
#'
#' @export
#'
ReadMPX_arrow_edgelist <- function(
  pxl_file,
  edge_list_file = NULL,
  verbose = TRUE,
  ...
) {
  # Check input parameters
  assert_single_value(pxl_file, type = "string")
  assert_file_ext(pxl_file, ext = "pxl")
  assert_file_exists(pxl_file)

  if (!is.null(edge_list_file)) {
    # Validate path string
    assert_single_value(edge_list_file, type = "string")
    assert_file_ext(edge_list_file, ext = "parquet")
  }

  if (verbose && check_global_verbosity()) {
    cli_alert_info("Extracting edgelist.parquet file from {.file {pxl_file}}")
  }

  # Extract the edgelist.parquet file to a new temporary directory
  extracted_file <- fs::path(.pxl_extract_members(pxl_file, "edgelist.parquet"), "edgelist.parquet")
  if (!is.null(edge_list_file)) {
    # Move the file to the desired location if edge_list_file is provided
    fs::file_move(extracted_file, edge_list_file)
  } else {
    edge_list_file <- extracted_file
  }

  if (verbose && check_global_verbosity()) {
    cli_alert_info("Extracted edgelist.parquet file to {.file {edge_list_file}}")
  }

  # Read the parquet file
  ds <- arrow::open_dataset(edge_list_file)

  # Convert selected columns uint64 to string
  sel_fields <- grep(pattern = "^umi", names(ds), value = TRUE)
  sel_fields_type <- sapply(sel_fields, function(f) {
    arrow::schema(ds)$GetFieldByName(f)$ToString() |>
      stringr::str_extract("(?<= ).*")
  })
  sel_fields <- sel_fields[sel_fields_type == "uint64"]
  if (length(sel_fields) > 0) {
    ds <- ds |>
      mutate(across(all_of(sel_fields), as.character))
  }

  if (verbose && check_global_verbosity()) cli_alert_success("Returning {class(ds)[1]}")

  # Return list with additional info if return_list = TRUE
  return(ds)
}
