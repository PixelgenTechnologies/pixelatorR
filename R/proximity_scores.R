#' @rdname ComputeProximityScores
#' @method ComputeProximityScores CellGraph
#'
#' @examples
#' library(dplyr)
#' cg <- ReadPNA_Seurat(minimal_pna_pxl_file()) |>
#'   (\(.) LoadCellGraphs(., cells = colnames(.)[1], verbose = FALSE))() |>
#'   CellGraphs() |>
#'   (\(.) .[[1]])()
#'
#' ComputeProximityScores(cg) |>
#'   filter(join_count_z > 3)
#'
#' @export
#'
ComputeProximityScores.CellGraph <- function(
  object,
  mode = c("analytical", "permutation"),
  k = 1L,
  markers = NULL,
  iterations = 100L,
  calc_z_score = TRUE,
  calc_log2_ratio = TRUE,
  min_marker_count = 10L,
  min_std = 1.0,
  seed = 123L,
  ...
) {
  assert_class(object, "CellGraph")
  assert_single_value(k, "integer")
  if (!missing(k)) {
    lifecycle::signal_stage("experimental", "ComputeProximityScores(k = )")
  }
  assert_within_limits(k, c(1L, 6L))
  if (k > 1L && calc_z_score) {
    cli::cli_warn(
      c(
        "With k > 1, analytical standard deviation, z-scores, and p-values are not yet implemented. ",
        "Only `join_count`, `join_count_expected_mean` and `log2_ratio` will be returned."
      )
    )
  }
  mode <- match.arg(mode, c("analytical", "permutation"))
  if (mode == "permutation") {
    expect_matrixStats()
    if (k > 1L) {
      cli::cli_abort(
        c("x" = "{.str {mode}} mode is not yet implemented for k > 1.")
      )
    }
  }
  assert_vector(markers, type = "character", allow_null = TRUE, n = 1)
  assert_single_value(iterations, "integer")
  assert_within_limits(iterations, c(1L, 10000L))
  assert_single_value(calc_z_score, "bool")
  assert_single_value(calc_log2_ratio, "bool")
  assert_single_value(min_marker_count, "integer", allow_null = TRUE)
  if (!is.null(min_marker_count) && min_marker_count < 0L) {
    cli::cli_abort(
      c("x" = "{.arg min_marker_count} must be a non-negative integer or NULL.")
    )
  }
  assert_single_value(min_std, "numeric")
  if (!is.finite(min_std) || min_std <= 0) {
    cli::cli_abort(
      c("x" = "{.arg min_std} must be a positive finite number.")
    )
  }
  assert_single_value(seed, "integer")

  if (!"node_type" %in% (object@cellgraph %N>% as_tibble() |> names())) {
    cli::cli_abort(
      c("x" = "Node column {.val node_type} is missing from the graph")
    )
  }

  g <- object@cellgraph %N>% arrange(node_type)
  node_types_vector <- g |> pull(node_type)
  node_types <- table(node_types_vector)
  if (!identical(sort(names(node_types)), c("umi1", "umi2"))) {
    cli::cli_abort(
      c("x" = "Node types must be named {.val umi1} and {.val umi2}.")
    )
  }
  nA <- as.integer(node_types[["umi1"]])
  nB <- as.integer(node_types[["umi2"]])

  counts_all <- object@counts[match(g |> pull(name), .cg_node_map(object)), , drop = FALSE]

  # Build upper-triangular adjacency on the full graph before marker filtering
  # so total edge counts and per-marker edge frequencies remain unbiased.
  if (k > 1L) {
    A <- igraph::as_adjacency_matrix(g)
    A <- expand_adjacency_matrix(A, k = k)
    A <- Matrix::triu(A, k = 1) |> methods::as("dgCMatrix")
  } else {
    A <- igraph::as_adjacency_matrix(g, type = "upper")
  }

  # Filter output markers by total UMI count and optional `markers` subset,
  # sorting in C locale so upper.tri() directly produces marker_1 <= marker_2.
  keep_markers <- colnames(counts_all)
  if (!is.null(min_marker_count) && min_marker_count > 0L) {
    keep_markers <- keep_markers[Matrix::colSums(counts_all) >= min_marker_count]
  }
  if (!is.null(markers)) {
    keep_markers <- intersect(keep_markers, unique(markers))
  }
  if (length(keep_markers) == 0L) {
    if (!is.null(markers)) {
      cli::cli_abort(
        c("x" = "No requested {.arg markers} met {.arg min_marker_count} ({.val {min_marker_count %||% 0L}}).")
      )
    }
    cli::cli_abort(
      c("x" = "No proteins with at least {.val {min_marker_count}} counts found.")
    )
  }

  old_locale <- Sys.getlocale("LC_COLLATE")
  Sys.setlocale("LC_COLLATE", "C")
  on.exit(Sys.setlocale("LC_COLLATE", old_locale), add = TRUE)
  selected_markers <- sort(keep_markers)

  counts <- counts_all[, selected_markers, drop = FALSE]
  idx_a <- seq_len(nA)
  idx_b <- nA + seq_len(nB)
  counts_1 <- counts[idx_a, , drop = FALSE]
  counts_2 <- counts[idx_b, , drop = FALSE]
  n_markers <- length(selected_markers)

  if (k == 1L) {
    A_ab <- A[idx_a, idx_b, drop = FALSE]
    n_edges <- as.numeric(sum(A_ab))
    e1 <- as.numeric(Matrix::crossprod(counts_1, Matrix::rowSums(A_ab)))
    e2 <- as.numeric(Matrix::crossprod(counts_2, Matrix::colSums(A_ab)))

    jc_dir <- as.matrix(Matrix::crossprod(counts_1, A_ab %*% counts_2))
    jc_obs_mat <- jc_dir + t(jc_dir)
    diag(jc_obs_mat) <- diag(jc_dir)

    if (mode == "analytical") {
      if (n_edges > 0) {
        n_edge_pairs <- max(n_edges * (n_edges - 1), 1)
        p1 <- e1 / n_edges
        q2 <- e2 / n_edges
        a1 <- e1 * (e1 - 1) / n_edge_pairs
        b2 <- e2 * (e2 - 1) / n_edge_pairs

        mean_dir <- n_edges * outer(p1, q2)
        var_dir <- mean_dir + n_edge_pairs * outer(a1, b2) - mean_dir * mean_dir

        mean_mat <- mean_dir + t(mean_dir)
        diag(mean_mat) <- diag(mean_dir)

        cov_mat <- (outer(e1, e1) * outer(e2, e2)) / n_edge_pairs - mean_dir * t(mean_dir)
        var_mat <- var_dir + t(var_dir) + 2 * cov_mat
        diag(var_mat) <- diag(var_dir)
        sd_mat <- sqrt(pmax(var_mat, 0))
      } else {
        mean_mat <- matrix(0, nrow = n_markers, ncol = n_markers)
        sd_mat <- matrix(0, nrow = n_markers, ncol = n_markers)
      }
      ut <- upper.tri(jc_obs_mat, diag = TRUE)
      join_count_expected_mean <- mean_mat[ut]
      join_count_expected_sd <- sd_mat[ut]
    } else {
      ut <- upper.tri(jc_obs_mat, diag = TRUE)
      n_pairs <- sum(ut)
      if (n_edges > 0) {
        set.seed(seed)
        n_edges_int <- as.integer(round(n_edges))
        e1_int <- as.integer(round(e1))
        e2_int <- as.integer(round(e2))
        e1_other <- n_edges_int - sum(e1_int)
        e2_other <- n_edges_int - sum(e2_int)
        if (e1_other > 0L || e2_other > 0L) {
          r_marg <- c(e1_int, e1_other)
          c_marg <- c(e2_int, e2_other)
        } else {
          r_marg <- e1_int
          c_marg <- e2_int
        }
        tabs <- stats::r2dtable(iterations, r = r_marg, c = c_marg)
        m_seq <- seq_len(n_markers)
        perm_mat <- vapply(tabs, function(tab) {
          sub_tab <- tab[m_seq, m_seq, drop = FALSE]
          undir <- sub_tab + t(sub_tab)
          diag(undir) <- diag(sub_tab)
          as.numeric(undir[ut])
        }, numeric(n_pairs))
        if (n_pairs == 1L) {
          perm_mat <- matrix(perm_mat, nrow = 1L, ncol = iterations)
        }
        join_count_expected_mean <- rowMeans(perm_mat)
        join_count_expected_sd <- if (iterations > 1L) {
          matrixStats::rowSds(perm_mat)
        } else {
          rep(NA_real_, n_pairs)
        }
      } else {
        join_count_expected_mean <- rep(0, n_pairs)
        join_count_expected_sd <- rep(0, n_pairs)
      }
    }
    arr_inds <- which(ut, arr.ind = TRUE)
    jc_obs <- as.numeric(jc_obs_mat[ut])
  } else {
    # k > 1 experimental expanded neighborhood: use degree-weighted edge frequencies
    # within each expanded block (umi1-umi2, umi1-umi1, and umi2-umi2).
    A_AA <- A[idx_a, idx_a, drop = FALSE]
    A_BB <- A[idx_b, idx_b, drop = FALSE]
    A_AB <- A[idx_a, idx_b, drop = FALSE]

    AA_edges <- as.numeric(sum(A_AA))
    BB_edges <- as.numeric(sum(A_BB))
    AB_edges <- as.numeric(sum(A_AB))

    mean_mat <- matrix(0, nrow = n_markers, ncol = n_markers)
    if (AB_edges > 0) {
      pA_ab <- as.numeric(Matrix::crossprod(counts_1, Matrix::rowSums(A_AB))) / AB_edges
      pB_ab <- as.numeric(Matrix::crossprod(counts_2, Matrix::colSums(A_AB))) / AB_edges
      mean_mat <- mean_mat + outer(pA_ab, pB_ab) * AB_edges
    }
    if (AA_edges > 0) {
      deg_aa <- Matrix::rowSums(A_AA) + Matrix::colSums(A_AA)
      pA_aa <- as.numeric(Matrix::crossprod(counts_1, deg_aa)) / (2 * AA_edges)
      mean_mat <- mean_mat + outer(pA_aa, pA_aa) * AA_edges
    }
    if (BB_edges > 0) {
      deg_bb <- Matrix::rowSums(A_BB) + Matrix::colSums(A_BB)
      pB_bb <- as.numeric(Matrix::crossprod(counts_2, deg_bb)) / (2 * BB_edges)
      mean_mat <- mean_mat + outer(pB_bb, pB_bb) * BB_edges
    }

    mean_mat <- mean_mat + t(mean_mat)
    diag(mean_mat) <- diag(mean_mat) / 2

    jc_raw <- as.matrix(Matrix::crossprod(counts, A %*% counts))
    jc_obs_mat <- jc_raw + t(jc_raw)
    diag(jc_obs_mat) <- diag(jc_obs_mat) / 2

    ut <- upper.tri(jc_obs_mat, diag = TRUE)
    arr_inds <- which(ut, arr.ind = TRUE)
    jc_obs <- as.numeric(jc_obs_mat[ut])
    join_count_expected_mean <- mean_mat[ut]
  }

  # Order output deterministically by (marker_1, marker_2) in C locale
  ord <- order(arr_inds[, 1L], arr_inds[, 2L])
  arr_inds <- arr_inds[ord, , drop = FALSE]
  jc_obs <- jc_obs[ord]
  join_count_expected_mean <- join_count_expected_mean[ord]

  proximity_scores <- tibble::tibble(
    marker_1 = selected_markers[arr_inds[, 1L]],
    marker_2 = selected_markers[arr_inds[, 2L]],
    join_count = jc_obs,
    join_count_expected_mean = join_count_expected_mean
  )

  if (k == 1L) {
    join_count_expected_sd <- join_count_expected_sd[ord]
    proximity_scores$join_count_expected_sd <- join_count_expected_sd
    if (calc_z_score) {
      z_vals <- (jc_obs - join_count_expected_mean) / pmax(join_count_expected_sd, min_std)
      proximity_scores$join_count_z <- z_vals
      proximity_scores$join_count_p <- 2 * stats::pnorm(abs(z_vals), lower.tail = FALSE)
    }
  }

  if (calc_log2_ratio) {
    proximity_scores$log2_ratio <- log2(pmax(jc_obs, 1) / pmax(join_count_expected_mean, 1))
  }

  return(proximity_scores)
}

#' @param cl Number of threads to use for parallel processing.
#' Only used on unix systems. If `NULL`, sequential processing is used.
#'
#' @rdname ComputeProximityScores
#' @method ComputeProximityScores list
#'
#' @export
#'
ComputeProximityScores.list <- function(
  object,
  mode = c("analytical", "permutation"),
  k = 1L,
  markers = NULL,
  iterations = 100L,
  calc_z_score = TRUE,
  calc_log2_ratio = TRUE,
  min_marker_count = 10L,
  min_std = 1.0,
  seed = 123L,
  cl = NULL,
  ...
) {
  assert_single_value(cl, type = "integer", allow_null = TRUE)
  if (length(object) == 0L || !all(vapply(object, inherits, logical(1), "CellGraph"))) {
    cli::cli_abort(
      c("x" = "All elements in {.var object} must be of class {.cls CellGraph}")
    )
  }
  nms <- names(object)
  if (is.null(nms) || any(!nzchar(nms))) {
    cli::cli_abort(
      c("x" = "The list {.var object} must be named")
    )
  }
  if (anyDuplicated(nms) > 0L) {
    cli::cli_abort(
      c("x" = "The list {.var object} must have unique names")
    )
  }

  forward_k <- !missing(k)
  proximity_scores <- pbapply::pblapply(nms, function(nm) {
    cg_args <- list(
      object = object[[nm]],
      mode = mode,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      ...
    )
    if (forward_k) {
      cg_args$k <- k
    }
    do.call(ComputeProximityScores, cg_args) |>
      mutate(component = nm)
  }, cl = cl) |>
    bind_rows()

  return(proximity_scores)
}


#' @rdname ComputeProximityScores
#' @method ComputeProximityScores CellGraphList
#'
#' @export
#'
ComputeProximityScores.CellGraphList <- function(
  object,
  mode = c("analytical", "permutation"),
  k = 1L,
  markers = NULL,
  iterations = 100L,
  calc_z_score = TRUE,
  calc_log2_ratio = TRUE,
  min_marker_count = 10L,
  min_std = 1.0,
  seed = 123L,
  cl = NULL,
  ...
) {
  loaded <- !vapply(object, is.null, logical(1))
  if (!any(loaded)) {
    cli::cli_abort(
      c(
        "i" = "Make sure to run {.fn LoadCellGraphs} first.",
        "x" = "No loaded {.cls CellGraph} objects found in {.var object}."
      )
    )
  }

  loaded_list <- as.list(object)[loaded]
  if (!missing(k)) {
    ComputeProximityScores.list(
      object = loaded_list,
      mode = mode,
      k = k,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      cl = cl,
      ...
    )
  } else {
    ComputeProximityScores.list(
      object = loaded_list,
      mode = mode,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      cl = cl,
      ...
    )
  }
}


#' @param cells A vector of cell names to compute proximity scores for. When
#'   \code{NULL} (default), proximity scores are computed for all cells with
#'   loaded \code{CellGraph} objects.
#'
#' @rdname ComputeProximityScores
#' @method ComputeProximityScores PNAAssay
#'
#' @export
#'
ComputeProximityScores.PNAAssay <- function(
  object,
  mode = c("analytical", "permutation"),
  k = 1L,
  cells = NULL,
  markers = NULL,
  iterations = 100L,
  calc_z_score = TRUE,
  calc_log2_ratio = TRUE,
  min_marker_count = 10L,
  min_std = 1.0,
  seed = 123L,
  cl = NULL,
  ...
) {
  assert_vector(cells, type = "character", allow_null = TRUE, n = 1)
  assert_x_in_y(cells, colnames(object), allow_null = TRUE)

  cg_list <- CellGraphs(object)
  if (!is.null(cells)) {
    cg_list <- cg_list[cells]
    unloaded <- cells[vapply(cg_list, is.null, logical(1))]
    if (length(unloaded) > 0L) {
      cli::cli_abort(
        c(
          "i" = "Make sure to run {.fn LoadCellGraphs} first.",
          "x" = "Requested {.var cells} do not have loaded {.cls CellGraph} objects: {.val {unloaded}}."
        )
      )
    }
  }

  if (!missing(k)) {
    ComputeProximityScores(
      object = cg_list,
      mode = mode,
      k = k,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      cl = cl,
      ...
    )
  } else {
    ComputeProximityScores(
      object = cg_list,
      mode = mode,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      cl = cl,
      ...
    )
  }
}


#' @rdname ComputeProximityScores
#' @method ComputeProximityScores PNAAssay5
#'
#' @export
#'
ComputeProximityScores.PNAAssay5 <- ComputeProximityScores.PNAAssay


#' @param assay Name of the \code{PNAAssay} or \code{PNAAssay5} to use for
#' computing proximity scores.
#'
#' @rdname ComputeProximityScores
#' @method ComputeProximityScores Seurat
#'
#' @examples
#' library(ggplot2)
#' se <- ReadPNA_Seurat(minimal_pna_pxl_file()) |>
#'   (\(.) LoadCellGraphs(., cells = colnames(.)[1:2], verbose = FALSE))()
#'
#' # Compute proximity scores for loaded cells
#' proximity_scores <- ComputeProximityScores(se)
#'
#' # Compare with available proximity scores
#' proximity_scores |>
#'   left_join(ProximityScores(se |> subset(cells = colnames(se)[1:2])),
#'     by = c("marker_1", "marker_2", "component"),
#'     suffix = c("_post", "_pre")
#'   ) |>
#'   na.omit() |>
#'   ggplot(aes(log2_ratio_pre, log2_ratio_post)) +
#'   geom_abline() +
#'   geom_point() +
#'   theme_bw() +
#'   labs(x = "log2_ratio pre-computed", y = "log2_ratio computed") +
#'   facet_grid(~component)
#'
#' @export
#'
ComputeProximityScores.Seurat <- function(
  object,
  mode = c("analytical", "permutation"),
  k = 1L,
  assay = NULL,
  cells = NULL,
  markers = NULL,
  iterations = 100L,
  calc_z_score = TRUE,
  calc_log2_ratio = TRUE,
  min_marker_count = 10L,
  min_std = 1.0,
  seed = 123L,
  cl = NULL,
  ...
) {
  if (!is.null(assay)) {
    assert_single_value(assay, type = "string")
  } else {
    assay <- DefaultAssay(object)
  }

  pixel_assay <- object[[assay]]
  assert_pixel_assay(pixel_assay)

  if (!missing(k)) {
    ComputeProximityScores(
      object = pixel_assay,
      mode = mode,
      k = k,
      cells = cells,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      cl = cl,
      ...
    )
  } else {
    ComputeProximityScores(
      object = pixel_assay,
      mode = mode,
      cells = cells,
      markers = markers,
      iterations = iterations,
      calc_z_score = calc_z_score,
      calc_log2_ratio = calc_log2_ratio,
      min_marker_count = min_marker_count,
      min_std = min_std,
      seed = seed,
      cl = cl,
      ...
    )
  }
}
