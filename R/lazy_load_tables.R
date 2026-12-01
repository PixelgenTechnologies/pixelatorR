#' @include generics.R
NULL

#' @rdname lazy_load_table
#' @method lazy_load_table default
#' @export
lazy_load_table.default <- function(
  fs_map,
  table_name = "proximity",
  calc_log2ratio = TRUE,
  proteins_keep = NULL,
  union = TRUE,
  call = caller_env(),
  ...
) {
  .lazy_load_table(
    fs_map = fs_map,
    table_name = table_name,
    calc_log2ratio = calc_log2ratio,
    proteins_keep = proteins_keep,
    union = union,
    call = call
  )
}

#' Lazy load merged tables from multiple databases (PXL files)
#'
#' @param fs_map A \code{tbl_df} with information about the PXL file paths,
#' and component IDs.
#' @param table_name The name of the table to load, e.g. "proximity".
#' @param calc_log2ratio A logical indicating whether to calculate the
#' log2 ratio proximity score. This is only used for the "proximity" table.
#' @param proteins_keep A character vector of protein names (marker_1/marker_2)
#' to keep in the proximity score table.
#' @param union A logical indicating whether to union the results from
#' multiple databases (PXL files) into a single table. If \code{FALSE}, a list of
#' lazy tables (one per PXL file) is returned.
#' @param call The calling environment.
#'
#' @return A \code{tbl_lazy} table.
#'
#' @examples
#' # SETUP
#' tmp_dir <- file.path(fs::path_temp(), "test")
#' fs::dir_create(tmp_dir)
#' for (i in 1:3) {
#'   fs::file_copy(
#'     minimal_pna_pxl_file(),
#'     file.path(tmp_dir, glue::glue("S{i}.pxl")),
#'     overwrite = TRUE
#'   )
#' }
#' pxl_files <- list.files(tmp_dir, full.names = TRUE)
#'
#' # Create a merged Seurat object
#' se_list <- lapply(seq_along(pxl_files), function(i) {
#'   se <- ReadPNA_Seurat(pxl_files[i])
#'   se$sample_id <- glue::glue("Sample{i}")
#'   return(se)
#' })
#' se <- merge(se_list[[1]], se_list[-1], add.cell.ids = LETTERS[1:3])
#' # SETUP END
#'
#' # Lazy load merged proximity tables
#' proximity_lazy <- pixelatorR:::.lazy_load_table(FSMap(se), "proximity")
#' proximity_lazy
#'
#' # Lazy load merged edgelists
#' edgelist_lazy <- pixelatorR:::.lazy_load_table(FSMap(se), "edgelist")
#' edgelist_lazy
#'
#' \dontrun{
#' # Lazy load merged layotus
#' edgelist_lazy <- pixelatorR:::.lazy_load_table(FSMap(se), "layouts")
#' edgelist_lazy
#' }
#'
#' @noRd
#'
.lazy_load_table <- function(
  fs_map,
  table_name = "proximity",
  calc_log2ratio = TRUE,
  proteins_keep = NULL,
  union = TRUE,
  call = caller_env()
) {
  # Check that PXL files are unique
  dup_pxl_files <- fs_map$pxl_file[duplicated(fs_map$pxl_file)]
  if (length(dup_pxl_files) > 0) {
    cli::cli_abort(
      c(
        "i" = "All PXL files must be unique.",
        "x" = "The following PXL file(s) are duplicated: ",
        "x" = "{.file {dup_pxl_files}}"
      ),
      call = call
    )
  }

  # The stored paths may come from a shared object, so only existing local
  # files are attached, using their absolute path so that DuckDB cannot
  # interpret them as a remote location
  pxl_files <- .resolve_local_pxl_files(fs_map$pxl_file, call = call)

  # Create an in-memory federated database to create a view of the combined tables
  con_federated <- DBI::dbConnect(duckdb::duckdb(bigint = "integer64"), ":memory:")

  # Attach the source databases
  for (i in seq_len(nrow(fs_map))) {
    # Attach each PXL file database
    DBI::dbExecute(
      con_federated,
      glue::glue_sql(
        "ATTACH {pxl_files[i]} AS {`paste0('db', i)`} (TYPE duckdb, READ_ONLY)",
        .con = con_federated
      )
    )
    # Copy the ID map to the federated database
    copy_to(con_federated, fs_map$id_map[[i]] |> rename(component = original_id), glue::glue("id_map{i}"))
    # If proteins_keep is provided, filter the data to include only those proteins
    if (!is.null(proteins_keep) && table_name == "proximity") {
      copy_to(con_federated, tibble(marker = proteins_keep), glue::glue("proteins_keep{i}"))
    }
  }

  # Select column names to keep
  column_names <- DBI::dbGetQuery(con_federated, glue::glue("SELECT * FROM db1.{table_name} LIMIT 1")) |> names()
  column_names <- column_names[!stringr::str_detect(column_names, "__index_level_0__")]
  column_names <- paste(setdiff(column_names, "component"), collapse = ", ")

  # Build SQL query to create a view of the combined tables
  dbs <- seq_len(nrow(fs_map))
  if (calc_log2ratio && table_name == "proximity") {
    select_sql <- glue::glue(
      "SELECT {column_names}, ",
      "log2(GREATEST(join_count, 1.0)/GREATEST(join_count_expected_mean, 1.0)) ",
      "AS log2_ratio, "
    )
  } else {
    select_sql <- "SELECT {column_names}, "
  }

  if (!is.null(proteins_keep) && table_name == "proximity") {
    proteins_keep_formatted <- glue_sql("{proteins_keep*}", .con = con_federated)
    select_proteins_sql <- glue::glue(
      "WHERE marker_1 IN ({proteins_keep_formatted})\n",
      "AND marker_2 IN ({proteins_keep_formatted})"
    )
  } else {
    select_proteins_sql <- ""
  }

  queries <-
    glue::glue(
      select_sql,
      "current_id AS component\n",
      "FROM db{dbs}.{table_name}\n",
      # Update component IDs using the ID map
      "JOIN id_map{dbs}\n",
      "ON db{dbs}.{table_name}.component = id_map{dbs}.component\n",
      select_proteins_sql
    )

  if (union) {
    union_sql <- paste(queries, collapse = "\nUNION ALL\n")
    view_name <- glue::glue("combined_{table_name}")
    create_view_sql <- glue::glue("CREATE OR REPLACE VIEW {view_name} AS {union_sql}")
    DBI::dbExecute(con_federated, create_view_sql)
    lazy_table <- tbl(con_federated, view_name)
    attr(lazy_table, "pxl_unique_keys") <- TRUE
  } else {
    # don’t union, return a list of lazy tables (one per DB)
    lazy_table <-
      queries |>
      lapply(function(query, db) {
        out <- tbl(con_federated, dbplyr::sql(query))
        attr(out, "pxl_unique_keys") <- TRUE
        out
      }) |>
      set_names(fs_map$sample)
  }

  return(lazy_table)
}

#' Resolve PXL file paths to existing local files
#'
#' @param pxl_files A character vector of PXL file paths.
#' @param call The calling environment.
#'
#' @return A character vector with the absolute paths of \code{pxl_files}.
#'
#' @noRd
#'
.resolve_local_pxl_files <- function(
  pxl_files,
  call = caller_env()
) {
  pxl_files <- as.character(pxl_files)
  is_local_file <- !is.na(pxl_files) & nzchar(pxl_files)
  is_local_file[is_local_file] <- utils::file_test("-f", pxl_files[is_local_file])
  if (!all(is_local_file)) {
    invalid_files <- pxl_files[!is_local_file]
    cli::cli_abort(
      c(
        "i" = "All PXL files must be existing local files.",
        "x" = "The following PXL file(s) could not be found: ",
        "x" = "{.file {invalid_files}}",
        "i" = "Use {.fn RestorePaths} to update the PXL file paths."
      ),
      call = call
    )
  }
  normalizePath(pxl_files, mustWork = TRUE)
}
