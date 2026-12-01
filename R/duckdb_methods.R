#' Assert that a file is a PXL file
#'
#' @param pxl_file A path to a PXL file
#'
#' @return Nothing
#'
#' @noRd
#'
assert_pxl_file <- function(pxl_file) {
  if (!fs::file_exists(pxl_file)) {
    cli::cli_abort(
      c(
        "x" = "File {.file {pxl_file}} does not exist"
      )
    )
  }
  if (!fs::path_ext(pxl_file) == "pxl") {
    cli::cli_abort(
      c(
        "i" = "{.var pxl_file} must be a path to a PXL file with extenstion {.val pxl}",
        "x" = "File {.file {pxl_file}} has extension {.val {fs::path_ext(pxl_file)}}"
      )
    )
  }
}


#' Fetches the config values to be used with DuckDB
#'
#' Configuration options can be found here:
#' https://duckdb.org/docs/stable/configuration/overview#global-configuration-options
#'
#' @return a named list with the config options to be used
#'
get_duckdb_config <- function() {
  config <- list()
  temp_dir <- Sys.getenv("PIXELATOR_DUCKDB_TEMP_DIR")
  if (temp_dir != "") {
    config$temp_directory <- temp_dir
  }
  config
}


#' PXL database class
#'
#' This class provides an interface for working with a PXL file.
#' A PXL file is a duckdb database that contains various tables created
#' by the Pixelator data processing pipeline.
#'
#' The class provides methods to query the database and extract information
#' from it. The class is intended to be used internally by the package but
#' is exposed to the user for advanced use cases.
#'
#' Example usage:
#' ```r
#' # Create a PixelDB object with a connection to a PXL file
#' pxl_db <- PixelDB$new("path/to/pxl/file")
#' pxl_db$info()
#'
#' # Fetch count matrix
#' counts <- pxl_db$counts()
#'
#' # Fetch proximity scores
#' proximity <- pxl_db$proximity()
#' ```
#'
#' @export
#'
PixelDB <- R6Class(
  "PixelDB",
  public = list(
    #' @description
    #' Set up a connection to a PXL file
    #'
    #' @param file A path to a PXL file
    #' @param threads Optional integer specifying the number of DuckDB execution threads
    #'   for this connection (e.g. \code{1L} inside parallel worker processes).
    #' @param memory_limit Optional string specifying the DuckDB buffer pool memory limit
    #'   for this connection (e.g. \code{"512MB"}).
    #'
    #' @examples
    #' library(dplyr)
    #'
    #' pxl_file <- minimal_pna_pxl_file()
    #' db <- PixelDB$new(pxl_file)
    #'
    #' @return An \code{R6} object representing the PXL database
    #'
    initialize = function(file,
                          threads = NULL,
                          memory_limit = NULL) {
      read_only <- getOption("pixelatorR.read_only", TRUE)
      assert_single_value(read_only, "bool")
      if (!is.null(threads)) {
        threads <- as.integer(threads)
        assert_single_value(threads, "integer")
      }
      if (!is.null(memory_limit)) {
        assert_single_value(memory_limit, "string")
      }
      assert_pxl_file(file)
      private$file <- normalizePath(file)
      private$read_only <- read_only
      private$threads <- threads
      private$memory_limit <- memory_limit
      private$component_index_cache <- list()
      private$table_sorted_cache <- list()
      private$open_connection()

      # Check if the PXL file is marked as empty/null
      tables <- DBI::dbListTables(private$con)
      if ("metadata" %in% tables) {
        meta_query <- try(DBI::dbGetQuery(private$con, "SELECT value FROM metadata"), silent = TRUE)
        if (!inherits(meta_query, "try-error") && nrow(meta_query) > 0 && nzchar(meta_query$value[1])) {
          meta_parsed <- try(jsonlite::fromJSON(meta_query$value[1]), silent = TRUE)
          if (!inherits(meta_parsed, "try-error") && isTRUE(meta_parsed[["null"]])) {
            reason <- meta_parsed[["null_reason"]]
            self$close()
            # Leave `{reason}` for cli to substitute. Glue-formatting it first
            # would make cli parse braces inside the reason and throw a
            # different error than pixeldb_null_error.
            msg <- c("x" = "The PXL file is empty (marked as null).")
            if (is.character(reason) && length(reason) == 1L && !is.na(reason) && nzchar(reason)) {
              msg <- c(msg, "i" = "Reason: {reason}")
            }
            cli::cli_abort(msg, class = "pixeldb_null_error")
          }
        }
      }
    },
    #' @description
    #' Show information about tables in the PXL file
    #'
    #' @examples
    #' db <- PixelDB$new(pxl_file)
    #' db$info()
    #'
    #' @return A \code{tbl_df} with information about tables in the PXL file
    #'
    info = function() {
      DBI::dbGetQuery(private$con, "SHOW ALL TABLES") |>
        as_tibble()
    },
    #' @description
    #' Send a database query
    #'
    #' @param sql An SQL query
    #'
    #' @examples
    #' # Select the proximity score table
    #' db$query("SELECT * FROM proximity") |> head()
    #'
    #' @return A \code{data.frame} with the results of the query
    #'
    query = function(sql) {
      result <- try(
        {
          DBI::dbGetQuery(private$con, sql)
        },
        silent = TRUE
      )
      if (inherits(result, "try-error")) {
        cli::cli_abort(
          c(
            "x" = "Invalid query"
          )
        )
      }
      return(result)
    },
    #' @description
    #' Method to reconnect to the PXL file. This is useful if the connection is lost,
    #' for instance if the R session restarted.
    #'
    #' If the method fails, an error is thrown.
    #'
    #' @examples
    #' db$close()
    #' db$reconnect()
    #'
    #' @return Nothing
    #'
    reconnect = function() {
      if (!is.null(private$con) && DBI::dbIsValid(private$con)) {
        DBI::dbDisconnect(private$con) # Close old connection if needed
      }
      assert_pxl_file(private$file)
      private$open_connection()
      cli::cli_inform(
        c("v" = "Connected")
      )
    },
    #' @description
    #' Check the connection to the PXL database
    #'
    #' If the connection is invalid, the \code{$reconnect()} method is called.
    #'
    #' @examples
    #' # If the connection is closed, the method will attempt to reconnect
    #' db$check_connection()
    #'
    #' @return Nothing
    #'
    check_connection = function() {
      if (is.null(private$con) || !DBI::dbIsValid(private$con)) {
        cli::cli_inform(
          c("i" = "Reconnecting")
        )
        self$reconnect()
      }
    },
    #' @description
    #' Get the names of the tables in the database
    #'
    #' @examples
    #' # Get the table names
    #' db$names()
    #'
    #' @return A character vector with table names that can be used
    #' in \code{$fetch_table()}
    #'
    names = function() {
      self$check_connection()
      self$info() |>
        pull(name) |>
        as.character()
    },
    #' @description
    #' Fetches an entire table from the database
    #'
    #' This general method can be used to fetch any table from the database.
    #' Large tables such as the edgelist are not recommended to be fetched in this way
    #' as you will get the entire table in memory.
    #'
    #' @param name The name of the table
    #'
    #' @examples
    #' # Fetch any table from the database
    #' db$fetch_table("proximity") |> head()
    #'
    #' @return A \code{data.frame} with the table contents
    #'
    fetch_table = function(name) {
      self$check_connection()
      assert_single_value(name, "string")
      if (!name %in% self$names()) {
        cli::cli_abort(
          c(
            "i" = "{.arg name} should be one of {.val {self$names()}}",
            "x" = "You have attempted to fetch {.val {name}} which is not available"
          )
        )
      }
      DBI::dbGetQuery(
        private$con,
        paste("SELECT * FROM", DBI::dbQuoteIdentifier(private$con, name))
      )
    },
    #' @description
    #' Fetches a subset of columns from a table in the database
    #'
    #' This method can be used to fetch a subset of columns from a table in the database.
    #'
    #' @param name The name of the table
    #' @param columns_filter A named list
    #'
    #' @examples
    #' # Fetch any table from the database and filter on the fly
    #' db$fetch_table_subset(
    #'   "proximity",
    #'   columns_filter = list("component" = c("0a45497c6bfbfb22", "2708240b908e2eba"))
    #' ) |> head()
    #'
    #' @return A \code{data.frame} with the table contents
    #'
    fetch_table_subset = function(name, columns_filter) {
      self$check_connection()
      assert_single_value(name, "string")
      if (!name %in% self$names()) {
        cli::cli_abort(
          c(
            "i" = "{.arg name} should be one of {.val {self$names()}}",
            "x" = "You have attempted to fetch {.val {name}} which is not available"
          )
        )
      }
      assert_class(columns_filter, "list")
      filter_names <- names(columns_filter)
      if (length(columns_filter) == 0L || is.null(filter_names) || any(!nzchar(filter_names))) {
        cli::cli_abort(
          c("x" = "{.arg columns_filter} must be a non-empty named {.cls list}")
        )
      }
      table_id <- DBI::dbQuoteIdentifier(private$con, name)
      valid_cols <- names(DBI::dbGetQuery(private$con, paste("SELECT * FROM", table_id, "LIMIT 0")))
      bad_cols <- setdiff(filter_names, valid_cols)
      if (length(bad_cols) > 0L) {
        cli::cli_abort(
          c(
            "i" = "Filter columns must exist in {.val {name}} ({.val {valid_cols}})",
            "x" = "{cli::qty(bad_cols)}Column{?s} not found in {.val {name}}: {.val {bad_cols}}"
          )
        )
      }
      for (nm in filter_names) {
        x <- columns_filter[[nm]]
        if (!is.character(x) || length(x) == 0L) {
          cli::cli_abort(
            c(
              "i" = "Elements in {.arg columns_filter} must be non-empty {.cls character} vectors",
              "x" = "Element {.val {nm}} in {.arg columns_filter} is {.cls {class(x)}} of length {length(x)}"
            )
          )
        }
      }

      column_filter_collapsed <- vapply(filter_names, function(nm) {
        x <- columns_filter[[nm]]
        col_id <- DBI::dbQuoteIdentifier(private$con, nm)
        vals_sql <- glue_sql("{x*}", .con = private$con)
        paste0(col_id, " IN (", vals_sql, ")")
      }, character(1)) |>
        paste(collapse = " AND ")
      sql_query <- paste0("SELECT * FROM ", table_id, " WHERE ", column_filter_collapsed)
      DBI::dbGetQuery(private$con, sql_query)
    },
    #' @description
    #' Fetches the __adata__X count table from the database and converts it to a sparse \code{dgCMatrix}
    #'
    #' @examples
    #' # Fetch the antibody counts
    #' X <- db$counts()
    #' X[1:4, 1:4]
    #'
    #' @return A sparse matrix of class \code{dgCMatrix} with antibody counts
    #'
    counts = function() {
      self$check_connection()
      if (!is.null(private$counts_cache)) {
        return(private$counts_cache)
      }
      df <- DBI::dbGetQuery(private$con, "SELECT * FROM __adata__X")
      rn <- df[["index"]]
      df[["index"]] <- NULL
      mat <- matrix(
        vapply(df, as.integer, integer(nrow(df))),
        nrow = nrow(df),
        ncol = length(df),
        dimnames = list(rn, names(df))
      )
      private$counts_cache <- Matrix::t(methods::as(mat, "dgCMatrix"))
      private$counts_cache
    },
    #' @description
    #' Fetches the proximity scores from the database
    #'
    #' @param calc_log2_ratio A logical specifying whether to calculate and add
    #' a log2ratio column to the output table. Default is \code{TRUE}
    #' @param lazy A logical specifying whether to load the data lazily. If \code{TRUE},
    #' a \code{tbl_lazy} object is returned.
    #'
    #' @examples
    #' # Fetch the proximity scores
    #' prox <- db$proximity()
    #' prox |> head()
    #'
    #' @return A \code{tbl_df} with the proximity scores
    #'
    proximity = function(calc_log2_ratio = TRUE, lazy = FALSE) {
      assert_single_value(calc_log2_ratio, "bool")
      assert_single_value(lazy, "bool")

      self$check_connection()
      if (lazy) {
        proximity_scores <- tbl(private$con, "proximity")
      } else {
        proximity_scores <- self$fetch_table("proximity")
      }
      proximity_scores <- proximity_scores |>
        select(-matches("__index"))

      # Calculate log2ratio
      if (calc_log2_ratio) {
        if (!"join_count" %in% colnames(proximity_scores)) {
          cli::cli_abort(
            c(
              "x" = "The Proximity score table does not contain the required {.str join_count} column"
            )
          )
        }
        if (!"join_count_expected_mean" %in% colnames(proximity_scores)) {
          cli::cli_abort(
            c(
              "x" = "The Proximity score table does not contain the required {.str join_count_expected_mean} column"
            )
          )
        }
        proximity_scores <- proximity_scores |>
          mutate(
            log2_ratio = log2(
              pmax(join_count, 1) / pmax(join_count_expected_mean, 1)
            )
          )
      }

      proximity_scores <- proximity_scores |> compute()

      if (lazy) {
        # Keep this PixelDB instance reachable for the lifetime of the lazy table
        # so finalize() does not disconnect private$con while queries are running.
        proximity_scores$src$pixel_db <- self
      } else {
        proximity_scores <- proximity_scores |> as_tibble()
      }

      return(proximity_scores)
    },
    #' @description
    #' Compute analytical proximity scores directly from the edgelist
    #'
    #' The expected join counts and their standard deviations are calculated
    #' analytically under an edge-level permutation null model where \code{marker_1}
    #' and \code{marker_2} labels are independently shuffled across the edges of
    #' each component. The calculation is performed entirely in DuckDB and does not
    #' require loading \code{CellGraph} objects into memory. Since PXL files are
    #' opened read-only, the result is materialized as a temporary table that exists
    #' for the lifetime of this connection. By default, the temporary table is
    #' named \code{proximity} and shadows a persisted table with the same name.
    #'
    #' By default, the method returns observed and expected join counts together
    #' with the \code{log2_ratio}. Expected standard deviations, z-scores, and
    #' two-sided normal p-values can be included by setting
    #' \code{calc_z_score = TRUE}.
    #'
    #' @param components A character vector of component names to include, or
    #' \code{NULL} to include all components.
    #' @param markers A character vector of marker names to include, or
    #' \code{NULL} to include all markers.
    #' @param calc_z_score Logical indicating whether to calculate z-scores and
    #' p-values. Default is \code{FALSE}.
    #' @param min_marker_count An integer specifying the minimum total marker count
    #'   (sum of UMI counts across umi1 and umi2) for a marker to be considered in proximity pair
    #'   expansion. Defaults to \code{10L}. Set to \code{NULL} or \code{0L} to include all markers.
    #'   Note that all edges are retained for computing expected frequencies and observed join counts
    #'   to prevent bias.
    #' @param min_std A non-negative numeric value specifying the minimum standard
    #'   deviation used in the denominator when calculating \code{join_count_z}.
    #'   Defaults to \code{1.0}.
    #' @param name Name of the temporary table in which to store the results.
    #'
    #' @examples
    #' db <- PixelDB$new(pxl_file)
    #' proximity <- db$compute_proximity_scores(
    #'   components = "0a45497c6bfbfb22",
    #'   markers = c("B2M", "HLA-ABC")
    #' )
    #' proximity %>% head()
    #'
    #' @return A \code{tbl_lazy} referring to the temporary proximity table
    #'
    compute_proximity_scores = function(
      components = NULL,
      markers = NULL,
      calc_z_score = FALSE,
      min_marker_count = 10L,
      min_std = 1.0,
      name = "proximity"
    ) {
      self$check_connection()
      assert_vector(components, "character", n = 1, allow_null = TRUE)
      assert_vector(markers, "character", n = 1, allow_null = TRUE)
      assert_single_value(calc_z_score, "bool")
      assert_single_value(min_marker_count, "int", allow_null = TRUE)
      if (!is.null(min_marker_count) && min_marker_count < 0L) {
        cli::cli_abort(c("x" = "{.arg min_marker_count} must be a non-negative integer or NULL."))
      }
      assert_single_value(min_std, "numeric")
      if (!is.finite(min_std) || min_std <= 0) {
        cli::cli_abort(c("x" = "{.arg min_std} must be a positive finite number."))
      }
      assert_single_value(name, "string")

      all_tables <- DBI::dbListTables(private$con)
      edgelist_columns <- DBI::dbListFields(private$con, "edgelist")
      use_min_marker <- !is.null(min_marker_count) && min_marker_count > 0L
      adata_x_columns <- NULL
      has_adata_x <- FALSE
      if (use_min_marker && "__adata__X" %in% all_tables && !("sample" %in% edgelist_columns)) {
        adata_x_columns <- DBI::dbListFields(private$con, "__adata__X")
        has_adata_x <- "index" %in% adata_x_columns && length(adata_x_columns) > 1L
      }
      need_umi_columns <- use_min_marker && !has_adata_x
      required_columns <- c(
        "component",
        if (need_umi_columns) c("umi1", "umi2"),
        "marker_1",
        "marker_2"
      )
      missing_columns <- setdiff(required_columns, edgelist_columns)
      if (length(missing_columns) > 0) {
        cli::cli_abort(
          c(
            "x" = "The edgelist is missing required column{?s}: {.field {missing_columns}}."
          )
        )
      }

      analysis_query <- private$build_proximity_query(
        components = components,
        markers = markers,
        calc_z_score = calc_z_score,
        min_marker_count = min_marker_count,
        min_std = min_std,
        edgelist_columns = edgelist_columns,
        adata_x_columns = if (has_adata_x) adata_x_columns else NULL
      )

      table_name <- as.character(DBI::dbQuoteIdentifier(private$con, name))
      DBI::dbExecute(
        private$con,
        glue::glue(
          "CREATE OR REPLACE TEMPORARY TABLE {table_name} AS ",
          "{analysis_query}"
        )
      )

      res <- tbl(private$con, name)
      # Keep this PixelDB instance reachable for the lifetime of the lazy table
      # so finalize() does not disconnect private$con while queries are running.
      res$src$pixel_db <- self
      return(res)
    },
    #' @description
    #' Fetches the __adata__obs meta data
    #'
    #' @examples
    #' # Fetch the cell meta data
    #' db$cell_meta() |> head()
    #'
    #' @return A \code{data.frame} with the cell meta data
    #'
    cell_meta = function() {
      self$check_connection()
      self$fetch_table("__adata__obs") |>
        data.frame(row.names = 1, check.names = FALSE) |>
        mutate(across(where(bit64::is.integer64), ~ as.integer(.x)))
    },
    #' @description
    #' Fetches the protein meta data from \code{__adata__var}, adding any missing
    #' columns from the \code{panels} table (matched by \code{marker_id}) when
    #' present in the database.
    #'
    #' @examples
    #' # Fetch the protein meta data
    #' db$protein_meta() |> head()
    #'
    #' @return A \code{data.frame} with the protein meta data
    #'
    protein_meta = function() {
      self$check_connection()
      var_meta <- self$fetch_table("__adata__var") |>
        data.frame(row.names = 1, check.names = FALSE)

      if ("panels" %in% self$names()) {
        panels <- self$fetch_table("panels")
        if (!"marker_id" %in% colnames(panels)) {
          cli::cli_abort(
            c("x" = "The {.str panels} table does not contain the required {.str marker_id} column")
          )
        }
        missing_cols <- setdiff(colnames(panels), c("marker_id", colnames(var_meta)))
        if (length(missing_cols) > 0L) {
          panels_sub <- panels |>
            mutate(marker_id = as.character(.data$marker_id)) |>
            distinct(.data$marker_id, .keep_all = TRUE) |>
            select(all_of(c("marker_id", missing_cols)))

          var_meta <- var_meta |>
            rownames_to_column(var = ".marker_id") |>
            left_join(panels_sub, by = c(".marker_id" = "marker_id")) |>
            column_to_rownames(var = ".marker_id")
        }
      }

      var_meta <- var_meta |>
        mutate(across(where(bit64::is.integer64), ~ as.integer(.x)))

      return(var_meta)
    },
    #' @description
    #' Fetch the run meta data
    #'
    #' @examples
    #' # Fetch the run meta data
    #' db$run_meta()
    #'
    #' @return A \code{tbl_df} with the run meta data
    #'
    run_meta = function() {
      self$check_connection()
      string <- self$fetch_table("metadata")$value
      jsonlite::fromJSON(string) |>
        as_tibble()
    },
    #' @description
    #' Fetches a component edgelist or the entire edgelist from the database
    #'
    #' The UMIs are encoded as int64 but since R doesn't support int64, the UMIs can be converted to
    #' character vectors be specifying the \code{umi_data_type}.
    #'
    #' @param components A character vector with component names or NULL to get all components
    #' @param umi_data_type One of "int64" or "string". Default is "int64".
    #'  - "int64": The UMIs are encoded as int64
    #'  - "string": The UMIs are encoded as character
    #' @param lazy A logical specifying whether to load the data lazily. If \code{TRUE},
    #' a \code{tbl_lazy} object is returned.
    #' @param include_all_columns Logical specifying whether to include all columns in the output.
    #'
    #' @examples
    #' # Fetch edgelists
    #' db$components_edgelist("0a45497c6bfbfb22") |> head()
    #'
    #' @return A \code{data.frame} with the component edgelist:
    #'  - umi1: A unique ID of the first RCA product
    #'  - umi2: A unique ID of the second RCA product
    #'  - marker_1: The first protein
    #'  - marker_2: The second protein
    #'  - component: The component name
    #'
    #' If \code{include_all_columns = TRUE}, the following columns are also returned:
    #'  - read_count: The number of reads supporting the edge
    #'  - uei_count: The number of unique event identifiers (UEIs) supporting the edge.
    #'    This column is optional and is only returned if it is present in the edgelist table.
    #'
    components_edgelist = function(components,
                                   umi_data_type = c("int64", "string"),
                                   lazy = FALSE,
                                   include_all_columns = FALSE) {
      self$check_connection()
      assert_vector(components, "character", n = 1, allow_null = TRUE)
      assert_x_in_y(components, self$counts() |> colnames(), allow_null = TRUE)
      assert_single_value(lazy, type = "bool")
      assert_single_value(include_all_columns, type = "bool")

      umi_data_type <- match.arg(
        umi_data_type,
        choices = c("int64", "string")
      )

      if (!lazy && !is.null(components)) {
        el <- tbl(
          private$con,
          dbplyr::sql(private$build_component_source("edgelist", components))
        )
      } else {
        el <- tbl(private$con, "edgelist")
        if (!is.null(components)) {
          el <- el |>
            filter(component %in% components)
        }
      }

      if (include_all_columns) {
        el <- el |>
          mutate(across(any_of(c("read_count", "uei_count")), as.integer))
      } else {
        el <- el |>
          select(-any_of(c("read_count", "uei_count")))
      }

      if (umi_data_type == "string") {
        el <- el |>
          mutate(
            umi1 = as.character(umi1),
            umi2 = as.character(umi2)
          )
      }

      if (lazy) {
        # Register as a temporary VIEW instead of materializing a table
        sql_query <- dbplyr::sql_render(el)
        DBI::dbExecute(
          private$con,
          paste0(
            "CREATE OR REPLACE TEMPORARY VIEW edgelist_modified AS ",
            sql_query
          )
        )

        el <- tbl(private$con, "edgelist_modified")
        # Keep this PixelDB instance reachable for the lifetime of the lazy table
        # so finalize() does not disconnect private$con while queries are running.
        el$src$pixel_db <- self
      } else {
        el <- el |> collect()
      }
      return(el)
    },
    #' @description
    #' Fetches layout for selected components
    #'
    #' This method fetches the x, y, z layout coordinates for selected PNA \code{components}.
    #'
    #' @param components A vector of component names or NULL for all components
    #' @param add_marker_counts Add marker counts in wide format to the layout tables
    #' @param verbose Print messages
    #'
    #' @examples
    #' # Fetch layouts (NOTE: This will only work if the layouts exist in the database)
    #' \dontrun{
    #' db$components_layout("0a45497c6bfbfb22")[[1]] |> head()
    #' }
    #'
    #' @return A list with \code{tbl_df}'s with the layout coordinates and optionally marker counts
    #'
    components_layout = function(components,
                                 add_marker_counts = FALSE,
                                 verbose = TRUE) {
      self$check_connection()
      assert_vector(components, "character", allow_null = TRUE, n = 1)
      assert_x_in_y(components, self$counts() |> colnames(), allow_null = TRUE)
      assert_single_value(add_marker_counts, "bool")

      # Construct the SQL query
      base_select <- "SELECT CAST(index AS STRING) AS name, x, y, z FROM layouts"

      components <- components %||% (self$counts() |> colnames())

      if (verbose) {
        cli::cli_alert_info(
          "Fetching {.val {length(components)}} component layouts..."
        )
      }

      lay_sorted <- private$is_table_sorted("layouts")
      use_index <- !lay_sorted && (
        length(components) > 1L || !is.null(private$component_index_cache[["layouts"]])
      )
      idx <- if (use_index) private$get_component_index("layouts") else NULL
      contiguous <- !is.null(idx) && isTRUE(attr(idx, "contiguous"))
      sub_idx <- if (!is.null(idx)) idx[match(components, idx$component), , drop = FALSE] else NULL

      lapply_func <- ifelse(verbose, pbapply::pblapply, lapply)

      layout_list <- lapply_func(seq_along(components), function(i) {
        where <- private$component_filter(components[[i]], sub_idx, i, contiguous)
        DBI::dbGetQuery(
          private$con,
          paste(base_select, where$sql),
          params = where$params
        ) |>
          as_tibble()
      }) |>
        set_names(nm = components)

      if (add_marker_counts) {
        if (verbose) {
          cli::cli_alert_info("Fetching marker counts...")
        }
        marker_counts <- self$components_marker_counts(components)
        if (verbose) {
          cli::cli_alert_info("Adding marker counts to layout tables...")
        }
        layout_list <- lapply_func(names(layout_list), function(nm) {
          layout_list[[nm]] |>
            left_join(marker_counts[[nm]], by = c("name" = "name"))
        }) |>
          set_names(nm = names(layout_list))
      }

      return(layout_list)
    },
    #' @description
    #' Fetches marker counts for components
    #'
    #' This method fetches the node marker counts for selected \code{components}. The node IDs
    #' are stored in the \code{name} column. If \code{components} is \code{NULL}, all
    #' component marker counts are returned with an additional \code{components} column in
    #' the resulting table.
    #'
    #' @param components A vector of component IDs or NULL for all components
    #' @param as_sparse Return the marker counts as a sparse matrix
    #' @param verbose Print messages
    #'
    #' @examples
    #' # Fetch marker counts
    #' db$components_marker_counts("0a45497c6bfbfb22")[[1]][1:3, 1:4]
    #'
    #' @return A list with \code{dgCMatrix} matrices or \code{tbl_df}'s with the marker counts
    #'
    components_marker_counts = function(components,
                                        as_sparse = FALSE,
                                        verbose = FALSE) {
      self$check_connection()
      assert_vector(components, "character", allow_null = TRUE, n = 1)
      assert_x_in_y(components, self$counts() |> colnames(), allow_null = TRUE)

      components <- components %||% (self$counts() |> colnames())

      el_sorted <- private$is_table_sorted("edgelist")
      use_index <- !el_sorted && (
        length(components) > 1L || !is.null(private$component_index_cache[["edgelist"]])
      )
      idx <- if (use_index) private$get_component_index("edgelist") else NULL
      contiguous <- !is.null(idx) && isTRUE(attr(idx, "contiguous"))
      sub_idx <- if (!is.null(idx)) idx[match(components, idx$component), , drop = FALSE] else NULL

      lapply_func <- ifelse(verbose, pbapply::pblapply, lapply)

      component_list <- lapply_func(seq_along(components), function(i) {
        where <- private$component_filter(components[[i]], sub_idx, i, contiguous)
        sql_query <- paste0(
          "WITH src AS (SELECT umi1, umi2, marker_1, marker_2 FROM edgelist ", where$sql, ") ",
          "SELECT CAST(umi1 AS STRING) AS name, marker_1 AS marker FROM src ",
          "UNION ",
          "SELECT CAST(umi2 AS STRING) AS name, marker_2 AS marker FROM src"
        )
        data <- DBI::dbGetQuery(private$con, sql_query, params = where$params)
        name_f <- factor(data$name, levels = unique(data$name))
        marker_f <- factor(data$marker, levels = unique(data$marker))
        m <- Matrix::sparseMatrix(
          i = as.integer(name_f),
          j = as.integer(marker_f),
          x = 1,
        )
        rownames(m) <- levels(name_f)
        colnames(m) <- levels(marker_f)
        return(m)
      }) |>
        set_names(nm = components)

      if (!as_sparse) {
        component_list <- lapply(component_list, function(x) {
          x |>
            as.matrix() |>
            as_tibble(rownames = "name")
        })
      }

      return(component_list)
    },

    #' @description
    #' Load cell graphs for components as a CellGraphList
    #'
    #' This method queries the \code{edgelist} table to construct bipartite
    #' \code{CellGraph} objects for the specified \code{components}. Each graph
    #' is converted to a \code{tbl_graph} and assigned attributes \code{type = "bipartite"},
    #' \code{component_id}, and \code{assay_type = "PNA"}. Node markers are
    #' returned as a sparse count matrix.
    #'
    #' @param components A character vector of component IDs.
    #' @param markers An optional character vector of all possible marker names to set fixed
    #'   columns on the counts matrix. If \code{NULL}, marker names are derived from the data.
    #' @param add_layouts A logical specifying whether to load pre-computed 3D layouts
    #'   from the \code{layouts} table into each \code{CellGraph}. Default is \code{FALSE}.
    #' @param verbose Print progress messages.
    #'
    #' @examples
    #' # Connect to a PNA database and load cell graphs
    #' pxl_file <- minimal_pna_pxl_file()
    #' db <- PixelDB$new(pxl_file)
    #' cgl <- db$components_cell_graph(c("0a45497c6bfbfb22"))
    #' cgl
    #'
    #' @return A \code{CellGraphList} object containing \code{CellGraph} objects for the components.
    #'
    components_cell_graph = function(components,
                                     markers = NULL,
                                     add_layouts = FALSE,
                                     verbose = FALSE) {
      self$check_connection()
      assert_vector(components, "character", n = 1)
      assert_unique(components)
      assert_x_in_y(components, colnames(self$counts()))
      assert_vector(markers, "character", allow_null = TRUE, n = 1)
      assert_single_value(add_layouts, "bool")
      assert_single_value(verbose, "bool")

      if (add_layouts && !"layouts" %in% self$names()) {
        cli::cli_abort(c("x" = "Layouts are missing from the PXL file."))
      }

      # Temporarily disable DuckDB's internal query progress bar to prevent CLI display conflict
      orig_progress_bar <- DBI::dbGetQuery(
        private$con,
        "SELECT current_setting('enable_progress_bar') AS val"
      )$val[[1]]
      DBI::dbExecute(private$con, "SET enable_progress_bar = false;")
      on.exit(
        {
          if (DBI::dbIsValid(private$con)) {
            DBI::dbExecute(
              private$con,
              glue::glue("SET enable_progress_bar = {orig_progress_bar};")
            )
          }
        },
        add = TRUE
      )

      el_sorted <- private$is_table_sorted("edgelist")
      use_el_index <- !el_sorted && (
        length(components) > 1L || !is.null(private$component_index_cache[["edgelist"]])
      )
      idx_el <- if (use_el_index) private$get_component_index("edgelist") else NULL
      el_contig <- !is.null(idx_el) && isTRUE(attr(idx_el, "contiguous"))
      sub_el <- if (!is.null(idx_el)) idx_el[match(components, idx_el$component), , drop = FALSE] else NULL

      idx_lay <- NULL
      lay_contig <- FALSE
      sub_lay <- NULL
      if (add_layouts) {
        lay_sorted <- private$is_table_sorted("layouts")
        use_lay_index <- !lay_sorted && (
          length(components) > 1L || !is.null(private$component_index_cache[["layouts"]])
        )
        idx_lay <- if (use_lay_index) private$get_component_index("layouts") else NULL
        lay_contig <- !is.null(idx_lay) && isTRUE(attr(idx_lay, "contiguous"))
        sub_lay <- if (!is.null(idx_lay)) idx_lay[match(components, idx_lay$component), , drop = FALSE] else NULL
      }

      if (verbose) {
        pb <- cli::cli_progress_bar(
          name = "Loading CellGraphs",
          total = length(components),
          clear = FALSE
        )
      }

      cg_list <- lapply(seq_along(components), function(i) {
        cell <- components[[i]]
        el_where <- private$component_filter(cell, sub_el, i, el_contig)

        e <- DBI::dbGetQuery(
          private$con,
          paste0("SELECT umi1, umi2, marker_1, marker_2 FROM edgelist ", el_where$sql),
          params = el_where$params
        )

        E <- nrow(e)
        if (E == 0L) {
          cli::cli_abort(
            c(
              "x" = "No edges found for component {.val {cell}}"
            )
          )
        }

        all_umi <- c(e$umi1, e$umi2)
        dup <- duplicated(all_umi)
        u <- all_umi[!dup]
        n <- length(u)

        # Fast 64-bit integer indexing using bit64 hashmap
        hu <- bit64::hashmap(u)
        idx <- bit64::hashpos(hu, all_umi)

        edge_mat <- matrix(idx, ncol = 2, byrow = FALSE)
        g <- igraph::graph_from_edgelist(edge_mat, directed = FALSE)

        # Convert int64 to character for vertex names and determine node_type in one pass
        u_names <- as.character(u)
        node_type <- rep.int("umi2", n)
        node_type[which(!dup) <= E] <- "umi1"
        igraph::vertex_attr(g) <- list(name = u_names, node_type = node_type)

        # Convert to tbl_graph and set bipartite attributes matching .load_pna_as_bipartite
        tbl_g <- tidygraph::as_tbl_graph(g, directed = FALSE)
        attr(tbl_g, "type") <- "bipartite"
        attr(tbl_g, "component_id") <- cell
        attr(tbl_g, "assay_type") <- "PNA"

        # Subset markers using logical vector (!dup) to avoid matching
        marker_char <- c(e$marker_1, e$marker_2)[!dup]
        if (is.null(markers)) {
          marker_factor <- as.factor(marker_char)
          marker_levels <- levels(marker_factor)
          i_idx <- seq_len(n)
          j <- as.integer(marker_factor)
          n_markers <- length(marker_levels)
        } else {
          marker_levels <- unique(markers)
          j <- match(marker_char, marker_levels)
          keep <- !is.na(j)
          i_idx <- which(keep)
          j <- j[keep]
          n_markers <- length(marker_levels)
        }

        X <- Matrix::sparseMatrix(
          i = i_idx,
          j = j,
          x = 1,
          dims = c(n, n_markers),
          dimnames = list(NULL, marker_levels)
        )

        layout_slot <- NULL
        if (add_layouts) {
          lay_where <- private$component_filter(cell, sub_lay, i, lay_contig)
          lay_df <- DBI::dbGetQuery(
            private$con,
            paste0("SELECT index, x, y, z FROM layouts ", lay_where$sql),
            params = lay_where$params
          )
          h_lay <- bit64::hashmap(lay_df$index)
          lay_pos <- bit64::hashpos(h_lay, u)
          layout_slot <- list(
            wpmds_3d = data.frame(
              x = lay_df$x[lay_pos],
              y = lay_df$y[lay_pos],
              z = lay_df$z[lay_pos]
            )
          )
        }

        cg <- methods::new(
          Class = "CellGraph",
          cellgraph = tbl_g,
          nodes = u_names,
          counts = X,
          layout = layout_slot,
          layers = list(),
          meta.data = .empty_node_meta(n),
          reductions = list()
        )

        if (verbose) {
          cli::cli_progress_update(id = pb)
        }

        cg
      })

      if (verbose) {
        cli::cli_progress_done(id = pb)
      }

      names(cg_list) <- components
      CreateCellGraphList(cg_list)
    },

    #' @description
    #' Export a table to a parquet file
    #'
    #' @param parquet_file Path to the parquet file
    #' @param table_name The name of the table to export
    #' @param compression The compression algorithm to use. Options are 'snappy' and 'zstd'.
    #' @param compression_level The compression level to use. Default is 1. Only used when
    #'  compression is 'zstd'.
    #'
    #' @examples
    #' # Export a table to a parquet file
    #' tmp_parquet_file <- fs::file_temp(ext = "parquet")
    #' db$export_parquet(tmp_parquet_file, "proximity")
    #' fs::file_exists(tmp_parquet_file)
    #'
    #' @return Nothing
    #'
    export_parquet = function(parquet_file,
                              table_name = c("proximity", "edgelist", "layouts"),
                              compression = c("snappy", "zstd"),
                              compression_level = 1L) {
      self$check_connection()
      assert_single_value(parquet_file, "string")
      assert_file_ext(parquet_file, "parquet")
      table_name <- match.arg(
        table_name,
        choices = c("proximity", "edgelist", "layouts")
      )
      compression <- match.arg(compression, c("snappy", "zstd"))
      assert_single_value(compression_level, "integer")
      assert_x_in_y(table_name, self$names())

      parquet_file <- normalizePath(parquet_file, mustWork = FALSE)

      if (compression != "snappy") {
        compression_sql <-
          glue::glue(
            "(FORMAT parquet, ",
            "COMPRESSION {compression}, ",
            "COMPRESSION_LEVEL {compression_level})"
          )
      } else {
        compression_sql <- "(FORMAT parquet)"
      }

      DBI::dbExecute(
        private$con,
        glue::glue(
          "COPY {table_name} ",
          "TO '{parquet_file}' ",
          compression_sql
        )
      )

      return(invisible(NULL))
    },
    #'
    #' @description
    #' Close connection
    #'
    #' @examples
    #' # Close the connection when finished
    #' db$close()
    #'
    #' @return Nothing
    #'
    close = function() {
      if (!is.null(private$con) && DBI::dbIsValid(private$con)) {
        DBI::dbDisconnect(private$con, shutdown = TRUE)
      }
    }
  ),
  private = list(
    # Path to the underlying .pxl DuckDB database file on disk.
    file = NULL,
    # Open DBI connection to `file`.
    con = NULL,
    # Whether to open `file` in read-only mode (`getOption("pixelatorR.read_only", TRUE)`).
    read_only = TRUE,
    # Optional integer DuckDB execution thread count for this connection.
    threads = NULL,
    # Optional string DuckDB buffer pool memory limit (e.g. `"512MB"`).
    memory_limit = NULL,
    # Cached cell-by-marker UMI count matrix (`dgCMatrix`) populated lazily by `counts()`.
    counts_cache = NULL,
    # Named list caching per-table component rowid indices built by `get_component_index()`.
    component_index_cache = NULL,
    # Named list caching per-table booleans indicating whether rows are sorted by `component`.
    table_sorted_cache = NULL,

    # Open (or re-open) the DBI connection to `private$file`, applying any per-instance
    # `threads`, `memory_limit`, and `read_only` settings on top of `get_duckdb_config()`.
    open_connection = function() {
      cfg <- get_duckdb_config()
      if (!is.null(private$threads)) {
        cfg$threads <- as.character(private$threads)
      }
      if (!is.null(private$memory_limit)) {
        cfg$memory_limit <- private$memory_limit
      }
      code <- try(
        {
          private$con <-
            DBI::dbConnect(
              duckdb::duckdb(),
              bigint = "integer64",
              dbdir = private$file,
              config = cfg,
              read_only = private$read_only
            )
        },
        silent = TRUE
      )
      if (inherits(code, "try-error")) {
        cli::cli_abort(
          c(
            "i" = "The PXL file must contain PNA data.",
            "i" = "The PXL file might be blocked by another connection",
            "x" = "Failed to connect to the database."
          )
        )
      }
    },

    # Detect (and cache) whether `table_name` is stored in contiguous lexicographical
    # `component` order on disk.
    #
    # Probes up to 16 evenly spaced components from `colnames(self$counts())` and checks
    # that each probe occupies a contiguous `rowid` span (`max_id - min_id + 1 == n_rows`)
    # with `min_id` increasing monotonically. When sorted, DuckDB's built-in row-group
    # min/max zonemaps let `WHERE component IN (...)` prune row groups directly without
    # paying the full-table scan cost of `get_component_index()`.
    #
    # @param table_name Name of a table in the `.pxl` file containing a `component` column.
    # @return `TRUE` if `table_name` is contiguous and sorted by `component`, `FALSE` otherwise.
    is_table_sorted = function(table_name) {
      cached <- private$table_sorted_cache[[table_name]]
      if (!is.null(cached)) {
        return(cached)
      }
      if (!is.null(private$component_index_cache[[table_name]])) {
        idx <- private$component_index_cache[[table_name]]
        is_sorted <- isTRUE(attr(idx, "contiguous")) &&
          !is.unsorted(idx$component[order(idx$min_id)])
        private$table_sorted_cache[[table_name]] <- is_sorted
        return(is_sorted)
      }
      all_comps <- sort(colnames(self$counts()))
      if (length(all_comps) <= 1L) {
        private$table_sorted_cache[[table_name]] <- TRUE
        return(TRUE)
      }
      k <- min(16L, length(all_comps))
      probe_comps <- unique(all_comps[round(seq(1L, length(all_comps), length.out = k))])
      in_sql <- glue::glue_sql("{probe_comps*}", .con = private$con)
      q <- DBI::dbGetQuery(
        private$con,
        paste0(
          "SELECT component, MIN(rowid) AS min_id, MAX(rowid) AS max_id, COUNT(*) AS n_rows ",
          "FROM ", table_name, " WHERE component IN (", in_sql, ") GROUP BY component"
        )
      )
      if (nrow(q) == 0L) {
        private$table_sorted_cache[[table_name]] <- TRUE
        return(TRUE)
      }
      q$component <- as.character(q$component)
      q$min_id <- as.numeric(q$min_id)
      q$max_id <- as.numeric(q$max_id)
      q$n_rows <- as.numeric(q$n_rows)
      present_probes <- probe_comps[probe_comps %in% q$component]
      q <- q[match(present_probes, q$component), , drop = FALSE]
      is_sorted <- all((q$max_id - q$min_id + 1) == q$n_rows) &&
        !is.unsorted(q$min_id)
      private$table_sorted_cache[[table_name]] <- is_sorted
      is_sorted
    },

    # Component ids come from the PXL file, so they must only ever be bound as
    # query parameters, never spliced into the SQL text.
    component_filter = function(component, sub_idx, i, contiguous) {
      if (!is.null(sub_idx) && !is.na(sub_idx$min_id[[i]])) {
        rowid_sql <- sprintf(
          "rowid BETWEEN %.0f AND %.0f",
          sub_idx$min_id[[i]], sub_idx$max_id[[i]]
        )
        if (contiguous) {
          return(list(sql = paste0("WHERE ", rowid_sql), params = NULL))
        }
        return(list(
          sql = paste0("WHERE (", rowid_sql, ") AND component = ?"),
          params = list(component)
        ))
      }
      list(sql = "WHERE component = ?", params = list(component))
    },

    # Build (and cache) a per-component rowid index for `table_name` (e.g. "edgelist"
    # or "layouts").
    #
    # Queries `MIN(rowid)`, `MAX(rowid)`, and `COUNT(*)` per component in a single pass.
    # Sets `attr(idx, "contiguous") <- TRUE` when every component occupies a dense,
    # non-interleaved block of rows (`max_id - min_id + 1 == n_rows`). Used as a fallback
    # when `is_table_sorted()` is `FALSE` so callers that repeatedly extract small
    # component subsets in R loops (`layouts()`, `components_marker_counts()`, and
    # `cell_graphs()`) can still narrow scans via `rowid BETWEEN min_id AND max_id`.
    #
    # @param table_name Name of a table in the `.pxl` file containing a `component` column.
    # @return A `data.frame` with columns `component`, `min_id`, `max_id`, and `n_rows`,
    #   plus logical attribute `"contiguous"`.
    get_component_index = function(table_name) {
      if (is.null(private$component_index_cache[[table_name]])) {
        idx <- DBI::dbGetQuery(
          private$con,
          paste0(
            "SELECT component, MIN(rowid) AS min_id, MAX(rowid) AS max_id, COUNT(*) AS n_rows ",
            "FROM ", table_name, " GROUP BY component"
          )
        )
        idx$component <- as.character(idx$component)
        idx$min_id <- as.numeric(idx$min_id)
        idx$max_id <- as.numeric(idx$max_id)
        idx$n_rows <- as.numeric(idx$n_rows)
        attr(idx, "contiguous") <- all((idx$max_id - idx$min_id + 1) == idx$n_rows)
        private$component_index_cache[[table_name]] <- idx
      }
      private$component_index_cache[[table_name]]
    },

    # Build a SQL subquery selecting `select_expr` from `table_name` for `components`.
    #
    # - When `components` is `NULL`, returns an unfiltered `SELECT ... FROM table_name`.
    # - When `is_table_sorted(table_name)` is `TRUE` (sorted `.pxl` files), emits
    #   `WHERE component IN (...)` directly so DuckDB's row-group zonemaps prune scans
    #   without building a full `rowid` index.
    # - When the table is unsorted and non-contiguous by component (interleaved rows),
    #   also falls back to `WHERE component IN (...)` because `rowid` spans overlap.
    # - When components are contiguous on disk but not lexicographically sorted, looks up
    #   each component's `[min_id, max_id]` range via `get_component_index()`, merges
    #   adjacent ranges (`min_i <= max_{i-1} + 1`), and emits a `UNION ALL` of
    #   `WHERE rowid BETWEEN ...` scans.
    #
    # @param table_name Table name in the `.pxl` database.
    # @param components Character vector of component IDs to include, or `NULL` for all.
    # @param select_expr SQL projection expression (default `"*"`).
    # @return A single SQL query string suitable for wrapping in `dbplyr::sql()`.
    build_component_source = function(table_name, components = NULL, select_expr = "*") {
      if (is.null(components)) {
        return(paste0("SELECT ", select_expr, " FROM ", table_name))
      }
      if (private$is_table_sorted(table_name)) {
        in_sql <- glue::glue_sql("{components*}", .con = private$con)
        return(paste0(
          "SELECT ", select_expr, " FROM ", table_name,
          " WHERE component IN (", in_sql, ")"
        ))
      }
      idx <- private$get_component_index(table_name)
      if (!isTRUE(attr(idx, "contiguous"))) {
        in_sql <- glue::glue_sql("{components*}", .con = private$con)
        return(paste0(
          "SELECT ", select_expr, " FROM ", table_name,
          " WHERE component IN (", in_sql, ")"
        ))
      }
      sub_idx <- idx[idx$component %in% components, , drop = FALSE]
      if (nrow(sub_idx) == 0L) {
        return(paste0("SELECT ", select_expr, " FROM ", table_name, " WHERE 1 = 0"))
      }
      sub_idx <- sub_idx[order(sub_idx$min_id), , drop = FALSE]
      mins <- sub_idx$min_id
      maxs <- sub_idx$max_id
      n <- nrow(sub_idx)

      branches <- character()
      merged_min <- mins[[1]]
      merged_max <- maxs[[1]]
      if (n > 1L) {
        for (i in 2:n) {
          if (mins[[i]] <= merged_max + 1) {
            merged_max <- max(merged_max, maxs[[i]])
          } else {
            branches <- c(
              branches,
              sprintf(
                "SELECT %s FROM %s WHERE rowid BETWEEN %.0f AND %.0f",
                select_expr, table_name, merged_min, merged_max
              )
            )
            merged_min <- mins[[i]]
            merged_max <- maxs[[i]]
          }
        }
      }
      branches <- c(
        branches,
        sprintf(
          "SELECT %s FROM %s WHERE rowid BETWEEN %.0f AND %.0f",
          select_expr, table_name, merged_min, merged_max
        )
      )
      paste(branches, collapse = " UNION ALL ")
    },

    # Construct the single-pass DuckDB SQL query backing `compute_proximity_scores()`.
    #
    # Statistical model (matching upstream `pixelator` analytical join counts):
    # Within each component (or `(sample, component)` group in multi-sample `.pxl` files)
    # with `E` total edges, the null model independently permutes `marker_1` and `marker_2`
    # labels across the `E` edges while preserving each marker's side-specific edge
    # incidences (`e1` on `marker_1`, `e2` on `marker_2`). For ordered marker labels `(X, Y)`:
    #   * Expected count: `E * (e1_X / E) * (e2_Y / E)`
    #   * Variance: `E * p * q + E * (E - 1) * a * b - mean^2`, where
    #     `a = e1_X * (e1_X - 1) / (E * (E - 1))` and `b = e2_Y * (e2_Y - 1) / (E * (E - 1))`.
    # Undirected marker pairs `(A, B)` with `A <= B` combine ordered orientations:
    #   * Homotypic (`A = B`): `mean = E[N_AA]`, `var = Var[N_AA]`.
    #   * Heterotypic (`A < B`): `mean = E[N_AB] + E[N_BA]` and
    #     `var = Var[N_AB] + Var[N_BA] + 2 * Cov[N_AB, N_BA]`.
    # Z-scores clamp the denominator at `min_std` (`(obs - mean) / GREATEST(sd, min_std)`)
    # while leaving `join_count_expected_sd` unclamped.
    #
    # Query pipeline & performance design:
    # 1. `directed_counts` scans `edgelist` once, pre-aggregating edge counts by
    #    `(group, marker_1, marker_2)` (shrinking e.g. ~184M edges to ~5M rows). All
    #    markers in the selected components are kept here so `n_edges`, `e1`, `e2`, and
    #    null moments remain unbiased when `markers` or `min_marker_count` filters output.
    #    `current_edgelist` (with `umi1`/`umi2`) is only materialized when `__adata__X`
    #    cannot be used to look up per-marker UMI counts.
    # 2. `component_stats` and `marker_edge_counts` aggregate `n_edges`, `n_edge_pairs`,
    #    `e1`, and `e2` directly from `directed_counts`.
    # 3. `passing_markers` identifies `(group, marker)` pairs with total UMI count
    #    `>= min_marker_count`, using `UNPIVOT` on `__adata__X` when available (fast path
    #    for single-sample `.pxl` files) or `COUNT(DISTINCT umi1)` + `COUNT(DISTINCT umi2)`
    #    on `current_edgelist` otherwise (multi-sample or `edgelist`-only `.pxl` files).
    # 4. `marker_stats` restricts `marker_edge_counts` via `SEMI JOIN passing_markers` and
    #    any `markers` filter *before* the `ma JOIN mb` (`ma.marker <= mb.marker`) self-join
    #    in `expected_agg`, avoiding quadratic expansion of filtered-out markers.
    # 5. `observed_agg` folds `directed_counts` into canonical undirected pairs using
    #    `LEAST(marker_1, marker_2)` / `GREATEST(marker_1, marker_2)` and is left-joined
    #    onto `expected_agg` so zero-count pairs are preserved with `join_count = 0`.
    #
    # @param components Character vector of component IDs to include, or `NULL` for all.
    # @param markers Character vector of marker names to restrict output pairs to, or `NULL`.
    # @param calc_z_score Logical; if `TRUE`, include `join_count_expected_sd`,
    #   `join_count_z`, and two-sided normal p-value `join_count_p`.
    # @param min_marker_count Minimum total UMI count (`umi1 + umi2`) in a component for a
    #   marker to appear in output pairs (`0` or `NULL` disables filtering).
    # @param min_std Positive numeric floor applied to the SD denominator when computing
    #   `join_count_z`.
    # @param edgelist_columns Character vector of column names in `edgelist` (used to detect
    #   whether a `sample` grouping column is present).
    # @param adata_x_columns Character vector of column names in `__adata__X` when single-sample
    #   UMI counts can be read from `__adata__X`, or `NULL` to count distinct UMIs from `edgelist`.
    # @return A single DuckDB SQL query string.
    build_proximity_query = function(
      components,
      markers,
      calc_z_score,
      min_marker_count,
      min_std,
      edgelist_columns,
      adata_x_columns = NULL
    ) {
      group_columns <- c(
        if ("sample" %in% edgelist_columns) "sample",
        "component"
      )
      group_sql <- paste(group_columns, collapse = ", ")
      qualified_group_sql <- function(alias) {
        paste0(alias, ".", group_columns, collapse = ", ")
      }
      join_group_sql <- function(left, right) {
        paste0(left, ".", group_columns, " = ", right, ".", group_columns,
          collapse = " AND "
        )
      }
      coalesced_pair_group_sql <- function(left, right) {
        paste0(
          "COALESCE(", left, ".", group_columns, ", ", right, ".", group_columns, ") AS ",
          group_columns,
          collapse = ", "
        )
      }

      use_min_marker <- !is.null(min_marker_count) && min_marker_count > 0L
      use_adata_x <- use_min_marker && !is.null(adata_x_columns)
      need_umi_columns <- use_min_marker && !use_adata_x

      sql_values <- function(values) {
        paste(DBI::dbQuoteString(private$con, unique(values)), collapse = ", ")
      }
      component_filter <- if (is.null(components)) {
        "TRUE"
      } else {
        glue::glue("component IN ({sql_values(components)})")
      }
      marker_values <- if (is.null(markers)) NULL else sql_values(markers)
      marker_filter_stats <- if (is.null(markers)) {
        "TRUE"
      } else {
        glue::glue("m.marker IN ({marker_values})")
      }
      marker_filter_observed <- if (is.null(markers)) {
        "TRUE"
      } else {
        glue::glue(
          "marker_1 IN ({marker_values}) ",
          "AND marker_2 IN ({marker_values})"
        )
      }

      if (need_umi_columns) {
        edgelist_select_sql <- paste(
          c(group_columns, "umi1", "umi2", "marker_1", "marker_2"),
          collapse = ", "
        )
        source_ctes_sql <- glue::glue(
          "current_edgelist AS (
            SELECT {edgelist_select_sql}
            FROM edgelist
            WHERE {component_filter}
          ),
          directed_counts AS (
            SELECT {group_sql}, marker_1, marker_2, COUNT(*) AS cnt
            FROM current_edgelist
            GROUP BY {group_sql}, marker_1, marker_2
          )"
        )
      } else {
        source_ctes_sql <- glue::glue(
          "directed_counts AS (
            SELECT {group_sql}, marker_1, marker_2, COUNT(*) AS cnt
            FROM edgelist
            WHERE {component_filter}
            GROUP BY {group_sql}, marker_1, marker_2
          )"
        )
      }

      if (use_min_marker) {
        if (use_adata_x) {
          adata_x_filter <- if (is.null(components)) {
            "TRUE"
          } else {
            glue::glue("\"index\" IN ({sql_values(components)})")
          }
          adata_marker_cols <- setdiff(adata_x_columns, "index")
          if (!is.null(markers)) {
            adata_marker_cols <- intersect(adata_marker_cols, markers)
          }
          if (length(adata_marker_cols) == 0L) {
            umi_count_ctes_sql <- ",
            passing_markers AS (
              SELECT CAST(NULL AS VARCHAR) AS component, CAST(NULL AS VARCHAR) AS marker
              WHERE FALSE
            )"
          } else {
            quoted_marker_cols <- paste(
              DBI::dbQuoteIdentifier(private$con, adata_marker_cols),
              collapse = ", "
            )
            umi_count_ctes_sql <- glue::glue(
              ",
              passing_markers AS (
                SELECT \"index\" AS component, marker
                FROM (
                  UNPIVOT (
                    SELECT \"index\", {quoted_marker_cols}
                    FROM __adata__X
                    WHERE {adata_x_filter}
                  )
                  ON {quoted_marker_cols}
                  INTO NAME marker VALUE umi_count
                )
                WHERE umi_count >= {min_marker_count}
              )"
            )
          }
        } else {
          umi_count_ctes_sql <- glue::glue(
            ",
            umi_1_counts AS (
              SELECT {group_sql}, marker_1 AS marker, COUNT(DISTINCT umi1) AS n1
              FROM current_edgelist
              GROUP BY {group_sql}, marker_1
            ),
            umi_2_counts AS (
              SELECT {group_sql}, marker_2 AS marker, COUNT(DISTINCT umi2) AS n2
              FROM current_edgelist
              GROUP BY {group_sql}, marker_2
            ),
            passing_markers AS (
              SELECT
                {coalesced_pair_group_sql('u1', 'u2')},
                COALESCE(u1.marker, u2.marker) AS marker
              FROM umi_1_counts u1
              FULL OUTER JOIN umi_2_counts u2
                ON {join_group_sql('u1', 'u2')}
                AND u1.marker = u2.marker
              WHERE (COALESCE(u1.n1, 0) + COALESCE(u2.n2, 0)) >= {min_marker_count}
            )"
          )
        }
        passing_marker_semi_join_sql <- glue::glue(
          "SEMI JOIN passing_markers pm
            ON {join_group_sql('m', 'pm')}
            AND m.marker = pm.marker"
        )
      } else {
        umi_count_ctes_sql <- ""
        passing_marker_semi_join_sql <- ""
      }

      ordered_pair_moments <- function(side_1, side_2) {
        p <- glue::glue("({side_1}.e1 / cs.n_edges)")
        q <- glue::glue("({side_2}.e2 / cs.n_edges)")
        a <- glue::glue("({side_1}.e1 * ({side_1}.e1 - 1) / cs.n_edge_pairs)")
        b <- glue::glue("({side_2}.e2 * ({side_2}.e2 - 1) / cs.n_edge_pairs)")
        mean_expr <- glue::glue("(cs.n_edges * {p} * {q})")
        var_expr <- glue::glue(
          "(cs.n_edges * {p} * {q} + cs.n_edge_pairs * {a} * {b} - {mean_expr} * {mean_expr})"
        )
        list(mean = mean_expr, var = var_expr)
      }

      moments_ab <- ordered_pair_moments("ma", "mb")
      moments_ba <- ordered_pair_moments("mb", "ma")
      mean_ab <- moments_ab$mean
      var_ab <- moments_ab$var
      mean_ba <- moments_ba$mean
      var_ba <- moments_ba$var
      cov_ab_ba <- glue::glue(
        "(cs.n_edge_pairs * (ma.e1 * mb.e1 / cs.n_edge_pairs) * ",
        "(ma.e2 * mb.e2 / cs.n_edge_pairs) - {mean_ab} * {mean_ba})"
      )

      m_group_sql <- qualified_group_sql("m")
      ma_group_sql <- qualified_group_sql("ma")
      ma_mb_join_sql <- join_group_sql("ma", "mb")
      ma_cs_join_sql <- join_group_sql("ma", "cs")
      exp_group_sql <- paste0("exp.", group_columns, " AS ", group_columns, collapse = ", ")
      final_join_sql <- join_group_sql("exp", "obs")

      if (calc_z_score) {
        min_std_sql <- sprintf("%.17g", as.double(min_std))
        n_edge_pairs_sql <- ",
            GREATEST(CAST(SUM(cnt) AS DOUBLE) * (SUM(cnt) - 1), 1) AS n_edge_pairs"
        expected_sd_sql <- glue::glue(
          ",
          SQRT(GREATEST(
            CASE WHEN ma.marker = mb.marker
              THEN {var_ab}
              ELSE {var_ab} + {var_ba} + 2 * {cov_ab_ba}
            END,
            0.0
          )) AS join_count_expected_sd"
        )
        result_sd_sql <- glue::glue(
          ",
            exp.join_count_expected_sd,
            (COALESCE(obs.join_count, 0) - exp.join_count_expected_mean) /
              GREATEST(exp.join_count_expected_sd, {min_std_sql}) AS join_count_z"
        )
        # Pure-SQL two-sided normal survival function 2 * Phi(-|z|) using W. J. Cody's
        # (1969) rational Chebyshev approximation (matching R's src/nmath/pnorm.c).
        p_value_sql <- private$build_normal_two_sided_p_sql("join_count_z")
        z_score_sql <- paste0(p_value_sql, " AS join_count_p,")
      } else {
        n_edge_pairs_sql <- ""
        expected_sd_sql <- ""
        result_sd_sql <- ""
        z_score_sql <- ""
      }

      glue::glue(
        "
        WITH
        {source_ctes_sql},
        component_stats AS (
          SELECT
            {group_sql},
            CAST(SUM(cnt) AS DOUBLE) AS n_edges{n_edge_pairs_sql}
          FROM directed_counts
          GROUP BY {group_sql}
        ),
        marker_edge_counts AS (
          SELECT
            {group_sql},
            marker,
            CAST(SUM(e1) AS DOUBLE) AS e1,
            CAST(SUM(e2) AS DOUBLE) AS e2
          FROM (
            SELECT {group_sql}, marker_1 AS marker, cnt AS e1, 0 AS e2
            FROM directed_counts
            UNION ALL
            SELECT {group_sql}, marker_2 AS marker, 0 AS e1, cnt AS e2
            FROM directed_counts
          )
          GROUP BY {group_sql}, marker
        ){umi_count_ctes_sql},
        marker_stats AS (
          SELECT
            {m_group_sql},
            m.marker,
            m.e1,
            m.e2
          FROM marker_edge_counts m
          {passing_marker_semi_join_sql}
          WHERE {marker_filter_stats}
        ),
        expected_agg AS (
          SELECT
            {ma_group_sql},
            ma.marker AS marker_1,
            mb.marker AS marker_2,
            CASE WHEN ma.marker = mb.marker
              THEN {mean_ab}
              ELSE {mean_ab} + {mean_ba}
            END AS join_count_expected_mean
            {expected_sd_sql}
          FROM marker_stats ma
          JOIN marker_stats mb
            ON {ma_mb_join_sql}
            AND ma.marker <= mb.marker
          JOIN component_stats cs
            ON {ma_cs_join_sql}
        ),
        observed_agg AS (
          SELECT
            {group_sql},
            LEAST(marker_1, marker_2) AS marker_1,
            GREATEST(marker_1, marker_2) AS marker_2,
            CAST(SUM(cnt) AS BIGINT) AS join_count
          FROM directed_counts
          WHERE {marker_filter_observed}
          GROUP BY {group_sql}, LEAST(marker_1, marker_2), GREATEST(marker_1, marker_2)
        ),
        results AS (
          SELECT
            {exp_group_sql},
            exp.marker_1,
            exp.marker_2,
            COALESCE(obs.join_count, 0) AS join_count,
            exp.join_count_expected_mean
            {result_sd_sql}
          FROM expected_agg exp
          LEFT JOIN observed_agg obs
            ON {final_join_sql}
            AND obs.marker_1 = exp.marker_1
            AND obs.marker_2 = exp.marker_2
        )
        SELECT
          *,
          {z_score_sql}
          LOG2(
            GREATEST(join_count, 1) /
            GREATEST(join_count_expected_mean, 1)
          ) AS log2_ratio
        FROM results
        "
      )
    },

    # Build a pure-SQL expression computing the two-sided standard normal p-value
    # `2 * Phi(-|z|) = erfc(|z| / sqrt(2))` without external DuckDB extensions.
    #
    # Uses W. J. Cody's (1969) three-region rational Chebyshev approximation ("Rational
    # Chebyshev approximations for the error function", Math. Comp. 23(107):631-637) with
    # the exact IEEE-754 double-precision coefficients and split-exponent tail evaluation
    # from R's `src/nmath/pnorm.c`:
    # - Central region (`|z| <= 0.67448975`): evaluates `2 * (0.5 - |z| * P(z^2) / Q(z^2))`.
    # - Intermediate tail (`0.67448975 < |z| <= sqrt(32)`): evaluates the complementary tail
    #   directly as `2 * exp(-z^2 / 2) * R(|z|) / S(|z|)`, avoiding catastrophic `1 - Phi(|z|)`
    #   cancellation past `|z| ~ 8`.
    # - Far tail (`sqrt(32) < |z| < 38.4674`): asymptotic rational expansion in `1 / z^2`
    #   scaled by `exp(-z^2 / 2) / |z|`. `GREATEST(z^2, 1.0)` guards `1 / z^2` against
    #   division by zero if DuckDB eagerly evaluates subexpressions across `CASE` branches.
    # - Underflow region (`|z| >= 38.4674`): `2 * Phi(-|z|)` underflows IEEE-754 double
    #   precision (`< 2.2e-308`), returning `0.0`.
    #
    # For both tail regions, `exp(-y^2 / 2)` is factored using `y_hi = floor(16 * y) / 16`
    # (exact in binary floating point) into `exp(-y_hi^2 / 2) * exp(-(y - y_hi) * (y + y_hi) / 2)`
    # so squaring `y` does not lose low-order mantissa bits, preserving < 1 ULP accuracy
    # relative to `2 * stats::pnorm(abs(z), lower.tail = FALSE)`.
    #
    # @param z_col SQL column name or expression giving the z-score.
    # @return A SQL `CASE ... END` expression evaluating to a `DOUBLE` in `[0, 1]`.
    build_normal_two_sided_p_sql = function(z_col) {
      y <- glue::glue("ABS({z_col})")
      ysq <- glue::glue("({z_col} * {z_col})")
      y_hi <- glue::glue("(FLOOR({y} * 16.0) / 16.0)")
      inv_ysq <- glue::glue("(1.0 / GREATEST({ysq}, 1.0))")
      exp_tail <- glue::glue(
        "(EXP(-{y_hi} * {y_hi} * 0.5) * EXP(-({y} - {y_hi}) * ({y} + {y_hi}) * 0.5))"
      )
      glue::glue(
        "CASE
          WHEN {y} <= 0.67448975 THEN
            2.0 * (0.5 - {y} * (
              ((((0.065682337918207449113 * {ysq} + 2.2352520354606839287) * {ysq}
                 + 161.02823106855587881) * {ysq} + 1067.6894854603709582) * {ysq}
                + 18154.981253343561249)
              /
              ((((1.0 * {ysq} + 47.20258190468824187) * {ysq}
                 + 976.09855173777669322) * {ysq} + 10260.932208618978205) * {ysq}
                + 45507.789335026729956)
            ))
          WHEN {y} <= 5.6568542494923801952 THEN
            2.0 * {exp_tail} * (
              ((((((((1.0765576773720192317e-8 * {y} + 0.39894151208813466764) * {y}
                     + 8.8831497943883759412) * {y} + 93.506656132177855979) * {y}
                    + 597.27027639480026226) * {y} + 2494.5375852903726711) * {y}
                   + 6848.1904505362823326) * {y} + 11602.651437647350124) * {y}
                  + 9842.7148383839780218)
              /
              ((((((((1.0 * {y} + 22.266688044328115691) * {y}
                     + 235.38790178262499861) * {y} + 1519.377599407554805) * {y}
                    + 6485.558298266760755) * {y} + 18615.571640885098091) * {y}
                   + 34900.952721145977266) * {y} + 38912.003286093271411) * {y}
                  + 19685.429676859990727)
            )
          WHEN {y} < 38.4674 THEN
            2.0 * {exp_tail} * (
              (0.398942280401432677939946 - {inv_ysq} * (
                (((((0.02307344176494017303 * {inv_ysq} + 0.21589853405795699) * {inv_ysq}
                    + 0.1274011611602473639) * {inv_ysq} + 0.022235277870649807) * {inv_ysq}
                   + 0.001421619193227893466) * {inv_ysq} + 2.9112874951168792e-5)
                /
                ((((({inv_ysq} + 1.28426009614491121) * {inv_ysq}
                    + 0.468238212480865118) * {inv_ysq} + 0.0659881378689285515) * {inv_ysq}
                   + 0.00378239633202758244) * {inv_ysq} + 7.29751555083966205e-5)
              )) / {y}
            )
          ELSE 0.0
        END"
      )
    },

    # R6 finalizer invoked on garbage collection to ensure the underlying DuckDB
    # connection is closed if the `PixelDB` instance was not explicitly `$close()`d.
    finalize = function() {
      if (!is.null(private$con) && DBI::dbIsValid(private$con)) {
        DBI::dbDisconnect(private$con, shutdown = TRUE)
      }
    }
  ),
  cloneable = FALSE
)
