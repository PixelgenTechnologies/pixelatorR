# Spec for unquoted PXL paths in lazy table ATTACH.
#
# These tests fail while a stored pxl_file is pasted between single quotes in
# the ATTACH statement. They pass when each path is sent as a SQL string
# literal (so a quote in the name cannot close the literal) and a path that
# is not an existing local file is rejected before any statement runs.
#
# A check that the path exists, followed by the same unquoted concatenation,
# still fails the "filename is SQL" test: that file does exist, and looking
# the path up again does not remove the quote from the name.

library(dplyr)

edge_sentinel <- "SENTINEL_EDGE_FROM_ATTACKER"
other_edge_sentinel <- "SENTINEL_OTHER_DB"
literal_edge_sentinel <- "SENTINEL_LITERAL_FILE"
proximity_sentinel <- 424242L
other_join_sentinel <- 222L
literal_join_sentinel <- 111L

# Relative name with no "/" so it can exist as one file. The text is also a
# statement that attaches attacker.duckdb and writes marker.txt.
sql_filename <- paste0(
  "attacker.duckdb' AS db1 (TYPE duckdb, READ_ONLY); ",
  "COPY (SELECT 1) TO 'marker.txt' (FORMAT CSV); --"
)

edgelist_ddl <- "
  CREATE TABLE edgelist (
    marker_1 VARCHAR,
    marker_2 VARCHAR,
    umi1 UBIGINT,
    umi2 UBIGINT,
    read_count BIGINT,
    uei_count BIGINT,
    component VARCHAR
  )
"

proximity_ddl <- "
  CREATE TABLE proximity (
    marker_1 VARCHAR,
    marker_2 VARCHAR,
    join_count UINTEGER,
    join_count_expected_mean DOUBLE,
    join_count_expected_sd DOUBLE,
    join_count_z DOUBLE,
    join_count_p DOUBLE,
    component VARCHAR
  )
"

write_source_db <- function(path, component, edge_marker, join_count) {
  con <- DBI::dbConnect(duckdb::duckdb(bigint = "integer64"), dbdir = path)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  DBI::dbExecute(con, edgelist_ddl)
  DBI::dbExecute(
    con,
    sprintf(
      "INSERT INTO edgelist VALUES ('%s', 'CD44', 1, 2, 9, 9, '%s')",
      edge_marker,
      component
    )
  )
  DBI::dbExecute(con, proximity_ddl)
  DBI::dbExecute(
    con,
    sprintf(
      "INSERT INTO proximity VALUES ('CD6', 'CD44', %d, 1.0, 0.1, 3.0, 0.01, '%s')",
      join_count,
      component
    )
  )
  invisible(path)
}

# Absolute path that is not a file. The quote closes the ATTACH literal,
# attaches attacker_db, writes marker, and comments out the rest.
injection_payload <- function(attacker_db, marker) {
  paste0(
    attacker_db,
    "' AS db1 (TYPE duckdb, READ_ONLY); COPY (SELECT 1) TO '",
    marker,
    "' (FORMAT CSV); --"
  )
}

first_component <- function(object) {
  FSMap(object)$id_map[[1]]$original_id[[1]]
}

# Slot assignment, not FSMap<-. The setter refuses a path that is not a
# file; an RDS object stores the slot without running that check on load.
plant_pxl_path <- function(object, path) {
  assay_name <- SeuratObject::DefaultAssay(object)
  assay <- object@assays[[assay_name]]
  fs_map <- assay@fs_map
  fs_map$pxl_file <- path
  assay@fs_map <- fs_map
  object@assays[[assay_name]] <- assay
  object
}

roundtrip_rds <- function(object) {
  rds <- tempfile(fileext = ".rds")
  saveRDS(object, rds)
  readRDS(rds)
}

materialize <- function(x) {
  if (inherits(x, "error")) {
    return(x)
  }
  if (inherits(x, "tbl_lazy")) {
    on.exit(
      {
        con <- x$src$con
        if (!is.null(con) && DBI::dbIsValid(con)) {
          DBI::dbDisconnect(con, shutdown = TRUE)
        }
      },
      add = TRUE
    )
    return(dplyr::collect(x))
  }
  if (is.list(x) && !is.data.frame(x)) {
    con <- NULL
    if (length(x) > 0 && inherits(x[[1]], "tbl_lazy")) {
      con <- x[[1]]$src$con
    }
    out <- lapply(x, function(el) {
      if (inherits(el, "tbl_lazy")) dplyr::collect(el) else el
    })
    if (!is.null(con) && DBI::dbIsValid(con)) {
      DBI::dbDisconnect(con, shutdown = TRUE)
    }
    return(out)
  }
  x
}

# Side effects are checked before the result is read. Creating marker.txt
# and then throwing is still a failure.
assert_statement_not_rewritten <- function(result, marker, forbidden) {
  expect_false(file.exists(marker))
  if (inherits(result, "error")) {
    return(invisible(NULL))
  }
  data <- materialize(result)
  if (inherits(data, "error")) {
    expect_false(file.exists(marker))
    return(invisible(NULL))
  }
  if (is.list(data) && !is.data.frame(data)) {
    data <- dplyr::bind_rows(data)
  }
  values <- as.character(unlist(data, use.names = FALSE))
  for (item in as.character(forbidden)) {
    expect_false(any(values == item))
  }
  invisible(data)
}

capture_call <- function(expr) {
  tryCatch(expr, error = function(e) e)
}

pxl_file <- system.file(
  "extdata/five_cells/minimal_PNA_PBMC.pxl",
  package = "pixelatorR"
)

clean_rds <- list()
for (assay_version in c("v3", "v5")) {
  withr::with_options(
    list(Seurat.object.assay.version = assay_version),
    {
      clean_rds[[assay_version]] <- tempfile(fileext = ".rds")
      saveRDS(
        ReadPNA_Seurat(pxl_file, verbose = FALSE),
        clean_rds[[assay_version]]
      )
    }
  )
}

fresh_object <- function(assay_version) {
  readRDS(clean_rds[[assay_version]])
}

# One attacker database per test, so a read-only ATTACH from a previous
# example cannot satisfy a later call.
local_attacker <- function(component, edge_marker, join_count) {
  path <- tempfile(fileext = ".duckdb")
  write_source_db(path, component, edge_marker, join_count)
  path
}

test_that("Edgelists does not execute SQL stored in a shared PXL path", {
  for (assay_version in c("v3", "v5")) {
    object <- fresh_object(assay_version)
    component <- first_component(object)
    attacker_db <- local_attacker(component, edge_sentinel, proximity_sentinel)
    marker <- tempfile(fileext = ".csv")
    loaded <- roundtrip_rds(plant_pxl_path(
      object,
      injection_payload(attacker_db, marker)
    ))
    expect_identical(FSMap(loaded)$pxl_file, injection_payload(attacker_db, marker))

    collected <- capture_call(Edgelists(loaded, lazy = FALSE))
    assert_statement_not_rewritten(
      collected,
      marker,
      c(edge_sentinel, proximity_sentinel)
    )

    marker <- tempfile(fileext = ".csv")
    loaded <- roundtrip_rds(plant_pxl_path(
      fresh_object(assay_version),
      injection_payload(attacker_db, marker)
    ))
    lazy <- capture_call(Edgelists(loaded, lazy = TRUE))
    assert_statement_not_rewritten(
      lazy,
      marker,
      c(edge_sentinel, proximity_sentinel)
    )

    marker <- tempfile(fileext = ".csv")
    loaded <- roundtrip_rds(plant_pxl_path(
      fresh_object(assay_version),
      injection_payload(attacker_db, marker)
    ))
    from_assay <- capture_call(Edgelists(loaded[["PNA"]], lazy = FALSE, union = FALSE))
    assert_statement_not_rewritten(
      from_assay,
      marker,
      c(edge_sentinel, proximity_sentinel)
    )
  }
})

test_that("ProximityScores(lazy = TRUE) does not execute SQL stored in a shared PXL path", {
  for (assay_version in c("v3", "v5")) {
    object <- fresh_object(assay_version)
    component <- first_component(object)
    attacker_db <- local_attacker(component, edge_sentinel, proximity_sentinel)
    marker <- tempfile(fileext = ".csv")
    loaded <- roundtrip_rds(plant_pxl_path(
      object,
      injection_payload(attacker_db, marker)
    ))

    from_seurat <- capture_call(ProximityScores(loaded, lazy = TRUE))
    assert_statement_not_rewritten(
      from_seurat,
      marker,
      c(edge_sentinel, proximity_sentinel)
    )

    marker <- tempfile(fileext = ".csv")
    loaded <- roundtrip_rds(plant_pxl_path(
      fresh_object(assay_version),
      injection_payload(attacker_db, marker)
    ))
    from_assay <- capture_call(ProximityScores(loaded[["PNA"]], lazy = TRUE))
    assert_statement_not_rewritten(
      from_assay,
      marker,
      c(edge_sentinel, proximity_sentinel)
    )
  }
})

test_that("lazy_load_table does not execute SQL stored in a PXL path", {
  for (assay_version in c("v3", "v5")) {
    for (table_name in c("edgelist", "proximity")) {
      object <- fresh_object(assay_version)
      component <- first_component(object)
      attacker_db <- local_attacker(component, edge_sentinel, proximity_sentinel)
      marker <- tempfile(fileext = ".csv")
      loaded <- roundtrip_rds(plant_pxl_path(
        object,
        injection_payload(attacker_db, marker)
      ))
      lazy <- capture_call(lazy_load_table(FSMap(loaded), table_name))
      assert_statement_not_rewritten(
        lazy,
        marker,
        c(edge_sentinel, proximity_sentinel)
      )
    }
  }
})

test_that("a PXL path whose filename is SQL is opened as that file", {
  # The filename exists and is a DuckDB file, so an existence check passes.
  # Its text closes the ATTACH quote and names a second database. Quoting
  # the path reads this file. Concatenating it reads the second database
  # and writes marker.txt, including when the path is normalized first.
  for (assay_version in c("v3", "v5")) {
    workdir <- tempfile("pxl-name-")
    dir.create(workdir)
    withr::local_dir(workdir)

    object <- fresh_object(assay_version)
    component <- first_component(object)
    write_source_db("attacker.duckdb", component, other_edge_sentinel, other_join_sentinel)
    file.copy("attacker.duckdb", sql_filename)
    con <- DBI::dbConnect(duckdb::duckdb(bigint = "integer64"), dbdir = sql_filename)
    DBI::dbExecute(con, "DELETE FROM edgelist")
    DBI::dbExecute(con, "DELETE FROM proximity")
    DBI::dbExecute(
      con,
      sprintf(
        "INSERT INTO edgelist VALUES ('%s', 'CD44', 1, 2, 9, 9, '%s')",
        literal_edge_sentinel,
        component
      )
    )
    DBI::dbExecute(
      con,
      sprintf(
        "INSERT INTO proximity VALUES ('CD6', 'CD44', %d, 1.0, 0.1, 3.0, 0.01, '%s')",
        literal_join_sentinel,
        component
      )
    )
    DBI::dbDisconnect(con, shutdown = TRUE)

    FSMap(object) <- FSMap(object) |> mutate(pxl_file = sql_filename)
    loaded <- roundtrip_rds(object)
    expect_true(fs::file_exists(FSMap(loaded)$pxl_file))

    marker <- "marker.txt"
    unlink(marker)
    edges <- capture_call(Edgelists(loaded, lazy = FALSE))
    expect_false(file.exists(marker))
    expect_false(inherits(edges, "error"))
    expect_true(literal_edge_sentinel %in% edges$marker_1)
    expect_false(other_edge_sentinel %in% edges$marker_1)

    unlink(marker)
    scores <- capture_call(ProximityScores(loaded, lazy = TRUE))
    expect_false(file.exists(marker))
    scores <- materialize(scores)
    expect_false(inherits(scores, "error"))
    expect_true(literal_join_sentinel %in% scores$join_count)
    expect_false(other_join_sentinel %in% scores$join_count)
  }
})

test_that("a local PXL file whose name contains a quote is the attached database", {
  for (assay_version in c("v3", "v5")) {
    quoted <- tempfile(pattern = "sample'", fileext = ".pxl")
    file.copy(pxl_file, quoted)
    object <- fresh_object(assay_version)
    FSMap(object) <- FSMap(object) |> mutate(pxl_file = quoted)
    loaded <- roundtrip_rds(object)

    edges <- Edgelists(loaded, lazy = FALSE)
    expect_s3_class(edges, "tbl_df")
    expect_gt(nrow(edges), 1000)
    expect_true("CD6" %in% edges$marker_1)
    expect_false(edge_sentinel %in% edges$marker_1)

    scores <- materialize(ProximityScores(loaded, lazy = TRUE))
    expect_s3_class(scores, "tbl_df")
    expect_true("CD6" %in% scores$marker_1)
    expect_false(proximity_sentinel %in% scores$join_count)
  }
})
