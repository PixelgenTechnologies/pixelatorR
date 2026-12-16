# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- Faster layout computation in `ComputeLayout()` / `layout_with_spectral()`:
  skip redundant vertex-table materialization, build the SVD biadjacency
  matrix directly from the integer edge list, and reduce PSOCK parallel
  overhead by sending only `tbl_graph`s in balanced chunks. `irlba` `tol`
  remains `1e-5` by default; `tol = 1e-4` can be passed via `...` for a modest
  speed tradeoff.

### Deprecated

- Soft-deprecated `DifferentialProximityAnalysis.data.frame()` and Seurat
  `method = "legacy"` (same long-table Wilcoxon path). Prefer a Seurat object
  with the default `method = "seurat"`.

### Fixed

- `AnnotateCells(..., method = "nnls")` Stage 2 pairwise fine-tuning now ranks
  candidate parent groups by their summed Stage 1 projection rather than each
  parent's single highest-scoring sub-centroid, matching Stage 1 parent
  proportions (`prop`).
- `DensityScatterPlot(..., margin_density = TRUE)` now uses
  `coord_cartesian(expand = FALSE)` with the main scatter plot's built axis
  ranges instead of scale `limits`, avoiding out-of-range data drops and KDE
  grid dilution on tight markers when `equal_axes = TRUE`.

## [0.28.0] - 2026-12-08

### Added

- `PixelDB$compute_proximity_scores()` computes analytical proximity scores
  (`join_count`, `join_count_expected_mean`, `log2_ratio`, and optionally
  `join_count_expected_sd`, `join_count_z`, and `join_count_p` when
  `calc_z_score = TRUE`) directly from the `edgelist` table in DuckDB under an
  edge-level permutation null model matching upstream `pixelator`, materializing
  a temporary table without loading `CellGraph` objects into memory or requiring
  external DuckDB extensions. Supports component/marker filtering, unbiased
  `min_marker_count` output filtering, `min_std` z-score clamping, and both
  single-sample and `sample`-grouped multi-sample `.pxl` files.
- `ComputeProximityScores()` gains a `CellGraphList` method, `markers` and
  `min_std` arguments, and includes the two-sided normal p-value `join_count_p`
  when `calc_z_score = TRUE`. When `cells = NULL`, `PNAAssay`, `PNAAssay5`, and
  `Seurat` methods now automatically skip unloaded (`NULL`) cell graphs instead
  of failing.

### Changed

- **Breaking:** `ComputeProximityScores()` now computes expected join counts and
  standard deviations under the edge-level permutation null model (using marker
  edge frequencies in `mode = "analytical"` and `stats::r2dtable()` edge-label
  contingency permutations in `mode = "permutation"`, retaining all edges before
  `min_marker_count` / `markers` output filtering), matching upstream
  `pixelator` and `PixelDB$compute_proximity_scores()`. Output rows are sorted
  by `(marker_1, marker_2)` in C locale with `marker_1` and `marker_2` placed
  first.

### Fixed

- `DensityScatterPlot(..., margin_density = TRUE)` now aligns the marginal
  density panels with the main scatter plot's built axis ranges (including shared
  `equal_axes = TRUE` limits and default ggplot2 expansion), instead of using the
  raw per-marker data range.
- Component IDs read from PXL files are now passed to DuckDB as bound query
  parameters in `fetch_node_neighborhoods()`, `PixelDB$components_layout()`,
  `PixelDB$components_marker_counts()` and `PixelDB$components_cell_graph()`
  (used by `ReadPNA_layouts()` and `LoadCellGraphs()`), instead of being pasted
  into the SQL text. A component ID containing quotes could previously run
  arbitrary SQL.
- Federated lazy table loading (`lazy_load_table()`) now quotes attached PXL
  file paths with `DBI::dbQuoteString()` and table/column/view identifiers with
  `DBI::dbQuoteIdentifier()`, avoids passing interpolated SQL fragments through
  `glue::glue()` where `{...}` in marker names could be evaluated as R code, and
  `PixelDB$fetch_table_subset()` validates and quotes table and filter column
  identifiers.

## [0.27.0] - 2026-11-26

### Added

- `cell_plot_to_arrow()`, `cell_plot_from_arrow()`, `cell_plot_write_arrow()`,
  and `cell_plot_read_arrow()` carry a built cell plot as one Arrow table with
  a JSON spec in its schema metadata. The format is the scene protocol that the
  `pixelator_plot` Python package also reads and writes, so a scene built in
  either language can be drawn by either renderer or by the JavaScript viewer.
  `autoplot()` now draws a `cell_plot_built` object, such as one read from a
  scene file.
- `PixelDB$new()` gains optional `threads` and `memory_limit` arguments to
  configure DuckDB execution threads and buffer pool memory per connection, and
  respects the internal `pixelatorR.read_only` R option (default `TRUE`).

### Changed

- `PixelDB` now detects when `edgelist` or `layouts` tables are already sorted
  and contiguous by `component`, skipping the upfront full-table `rowid` index
  scan on component queries while falling back to the `rowid` index for unsorted
  tables.
- `PixelDB$close()` and `PixelDB$finalize()` now pass `shutdown = TRUE` to
  `DBI::dbDisconnect()` for cleaner DuckDB resource release.
- The default `layout_method` in `ComputeLayout()` is now `"spectral"` instead of
  `"cpmds"`. Use `layout_method = "cpmds"` to get the previous behavior.
- `ComputeLayout()` now fails with an informative error when the `"spectral"`
  method is used on MPX graphs. Pick another `layout_method` for MPX data.
- `Plot2DGraph()`, `Plot2DGraphM()` and `Plot3DGraph()` now accept spectral layouts
  (`"spectral_3d"`, and `"spectral"` for the 2D plots) and use `"spectral_3d"` as
  the default `layout_method`.

### Fixed

- `ReadPNA_edgelist(..., lazy = TRUE)` and `ReadPNA_proximity(..., lazy = TRUE)`
  now keep their underlying `PixelDB` object reachable via `$src$pixel_db` for
  the lifetime of the returned `tbl_lazy`, preventing garbage collection from
  closing the DuckDB connection before queries complete, while still closing the
  connection immediately if input validation fails.
- `PixelDB$protein_meta()` now copies missing marker columns (such as `control`)
  from the `panels` table when present in the PXL file.
- `colnames<-` on a `PNAAssay` or `PNAAssay5` (including through a `Seurat` object)
  now keeps the cell graphs, proximity scores and `fs_map` in sync with the new
  cell IDs. Previously `fs_map` kept the old IDs, so lazily loaded proximity
  scores could not be matched to cells.
- `RenameCells()` on a `PNAAssay` or `PNAAssay5` no longer leaves names on the
  `current_id` column of `fs_map`.

## [0.26.1] - 2026-11-20

### Changed

- Container images published to GHCR and AWS ECR are now built as multi-arch
  manifests (`linux/amd64` and `linux/arm64`).

## [0.26.0]

### Added

- `SummarizeProximityScores.tbl_lazy()` gains a `check_duplicates` argument
  (default `!isTRUE(attr(object, "pxl_unique_keys"))`) to skip redundant
  full-table duplicate scans on validated lazy tables loaded from `.pxl` files.
- `merge.PNAAssay()` and `merge.PNAAssay5()` now emit a warning when protein
  panels (`rownames`) differ across merged objects, and union feature metadata
  (`control`, `marker`, `nuclear`) across merged assays instead of dropping it.

### Changed

- `DifferentialProximityAnalysis.Seurat()` and
  `FindAllProximityMarkers.Seurat()` now compute zero-padded medians, detection
  percentages, threshold filters, and exact tie-corrected Wilcoxon p-values in a
  streaming single-pass DuckDB query when `lazy = TRUE` and `method = "seurat"`,
  and return marker pairs in deterministic `(marker_1, marker_2)` order across
  both lazy and in-memory paths.
- `DifferentialProximityAnalysis()` and `FindAllProximityMarkers()` now display
  a comparison setup summary table, enforce `min_cells_per_group > 0`, and raise
  clearer errors when no comparisons or marker pairs pass filtering.
- `ProximityScoresToAssay()` pushes marker deduplication and non-zero/non-`NA`
  filtering into SQL on lazy tables before `collect()`, returning deterministically
  ordered rows and columns across lazy and in-memory inputs.
- `DESCRIPTION` now declares `Depends: R (>= 4.1.0)`.

### Fixed

- `partition_counts` now look for `partition_column` in both node attributes 
  and node meta.data.

## [0.25.0] - 2026-10-30

### Added

- Exported S3 generics `validate_fs_map_paths()`, `lazy_load_table()`,
  `join_proximity_metadata()`, and `fetch_cell_graphs()` and relaxed the
  `fs_map` slot on `PNAAssay` and `PNAAssay5` to `ANY` while preserving
  `fs_map` S3 classes across `subset()`, `merge()`, `RenameCells()`, and
  `JoinLayers()`.

### Changed

- Package code, tests, and examples use the base R pipe `|>` instead of
  magrittr's `%>%`. `lintr::pipe_consistency_linter()` now requires `|>`.
  `dplyr::%>%` stays imported because tidygraph's `%N>%` and `%E>%` evaluate
  it in the caller environment.

### Fixed

- `PixelDB$components_cell_graph()` now supports passing a subset of markers
  (or duplicate marker names) to `markers` without failing with `NA` indices in
  `Matrix::sparseMatrix()`.

## [0.24.0] - 2026-10-23

### Added

- `PixelDB$components_cell_graph()` gains an `add_layouts` argument (default
  `FALSE`) to load precomputed layouts and align coordinates to graph vertices
  via `integer64` hashing (`bit64`).
- `marginal_saturation()` and `marginal_saturation_curve()` to compute
  instantaneous node and edge discovery rates (`dN / dR` and `dE / dR`) and
  marginal (Good-Turing) saturation at full sequencing depth and across
  downsampling fractions.
- `min_degree` parameter in `approximate_edge_saturation()`,
  `approximate_node_saturation()`, and `approximate_saturation_curve()` to
  optionally filter out degree-1 leaves.
- `FindAllProximityMarkers()` runs one-versus-rest differential proximity
  tests for a single grouping column. Each level is compared to all other
  levels pooled together. Proximity scores are pivoted once with
  `ProximityScoresToAssay()` and each comparison uses the matrix method of
  `DifferentialProximityAnalysis()`. `diff_threshold`, `min_pct`,
  `min_diff_pct`, and `min_cells_per_group` apply to every input.
  `lazy = TRUE` fetches proximity scores with `ProximityScores()` when they
  were not loaded into the Seurat object.

### Changed

- The default color palette for a mapped `cell_plot()` color column is
  `PixelgenGradient(7, "Cherry")`.
- `ReadPNA_Seurat()` keeps `__adata__obs` columns matching `^k_core_`
  (for example `k_core_1`, `k_core_2`) together with the fixed QC columns
  when `detailed_meta_data = FALSE`.
- `PixelDB` now caches `counts()` per instance and lazily caches per-table
  (`edgelist`, `layouts`) component `rowid` ranges to push down row-group
  pruning on multi-component queries (`components_cell_graph()`,
  `components_layout()`, `components_marker_counts()`, and eager
  `components_edgelist()`).
- `PixelDB$components_marker_counts()` now scans each component's edgelist once
  using a CTE instead of scanning twice for `umi1` and `umi2`.
- `SummarizeProximityScores()` now computes `mean` and `median` summaries
  (including zero-padded missing observations) directly in DuckDB when
  `detailed = FALSE`, vectorizes post-collection calculations when
  `detailed = TRUE`, and accepts multiple `proximity_metric` values (e.g.
  `c("log2_ratio", "join_count_z")`).

### Fixes

- `DensityScatterPlot()` rectangle gates accept open bounds (`NA`, `-Inf` on a lower edge, or `Inf` on an upper edge).
- Fixed `LoadCellGraphs()` on `PNAAssay` and `MPXAssay` objects to filter
  `fs_map` by `cells_to_load` instead of `cells`, preventing already-loaded
  graphs from being re-fetched when `force = FALSE`.
- Optimized `approximate_saturation_curve()` by pre-aggregating edge and node
  read-count histograms in DuckDB and materializing component-filtered
  edgelists as temporary tables.
- `ProximityScoresToAssay()` warns about components whose proximity scores are
  all zero. It previously warned about components whose scores were all
  non-zero.

### Added

- `AnnotateCells()` now stores per-cell prediction confidence scores in the
  returned `Seurat` object metadata as `<group>_score` (e.g. `celltype.l1_score`,
  `celltype.l2_score`) for both `method = "nnls"` and `method = "Seurat"`.

### Changed

- Improved the non-negative least squares cell type annotation algorithm in
  `AnnotateCells()` (`method = "nnls"`, with `"nmf"` retained as a
  backward-compatible alias) using within-group k-means sub-clustering, 15%
  trimmed-mean reference centroids, signal-to-noise marker weighting, and
  two-stage local candidate refinement.
- Updated `AnnotateCells()` defaults to `method = "nnls"`,
  `reference_assay = "PNA"`, `query_assay = "PNA"`, and
  `normalization_method = "CLR"`.

## [0.23.0] - 2026-10-13

### Added

- `FindAbundantMarkers` to keep markers whose CPM exceeds an isotype-relative
  ratio and/or an absolute abundance threshold in at least
  `min_cell_fraction` of cells. CPM uses a per-marker pseudocount of 1
  (`(x + 1) / sum(x + 1) * 1e6`). With `return_stats = TRUE`, each marker,
  including isotype controls, includes `median_cpm` so the CPM range is
  visible when choosing `abundance_threshold`.
- Added `PixelDB$components_cell_graph()` method to directly extract bipartite
  cell graphs and associated marker counts from DuckDB edgelists using 64-bit
  integer hashing (`bit64`), achieving faster graph instantiation and lower peak
  memory usage.
- `ComputeLayout()` method for `CellGraphList` objects, so layouts can be
  computed directly on the list returned by `CellGraphs()`. Unloaded (`NULL`)
  graphs are kept in place and the result is a `CellGraphList`.

### Changed

- `cell_plot_animate()` copies a boomerang frame when its angle matches a
  frame already drawn. An odd `frames` count is raised to the next even
  number, with a warning, so the return trip is made of those copies.
- `boomerang` is an argument of `cell_plot_animate()`. `cell_coord_rotate()`
  records the axis, angle, and origin.
- Refactored `LoadCellGraphs()` for `PNAAssay` and `PNAAssay5` to use
  `PixelDB$components_cell_graph()`, consolidating edgelist extraction and
  marker count aggregation into single-pass DuckDB queries (~2.5–4.3x speedup).
- `ReadPNA_Seurat` now only loads a subset of the available meta data columns to 
  avoid bloating the `meta.data` slot. Detailed meta data can be loaded by setting 
  `detailed_meta_data = TRUE`.

### Deprecated

- `AbundanceColocalizationPlot()` is deprecated and will be removed in a
  future release. It still works, but calling it now signals a `lifecycle`
  deprecation warning once per R session.

### Fixes

- Fixed an issue in `ColocalizationHeatmap()` with `type = "tiles"` and
  `symmetrise = TRUE` where columns and rows in the wide matrix had mismatched
  initial ordering, causing row and column dendrograms to resolve ties
  differently and yield slightly different cluster orderings.
- `ColocalizationHeatmap()` now uses vectorized `layer_fun` instead of `cell_fun`
  for `ComplexHeatmap::pheatmap` tile highlighting, eliminating performance
  warnings when plotting heatmaps with >100 rows or columns.
- `merge()` on `PNAAssay` objects with different panels no longer fails. A
  message is emitted and the feature metadata columns are dropped from
  `@meta.features`, while one row per merged feature is kept so that the merged
  assay stays valid for downstream methods such as `subset()`.
- The `"base"` frame backend of `cell_plot_animate()` now draws color legends
  that match the ggplot2 renderer. Continuous legends show regularly spaced,
  formatted breaks instead of only the raw limits, the color bar has a fixed
  physical size, and the legend column is sized from the rendered text so the
  title and labels are never clipped. Long titles and labels wrap onto
  several lines, and the legend column is capped below the device width so a
  long label cannot make frame rendering fail.
  Text and point sizes in base frames no longer shrink with the number of
  panels. Rendering a small frame with a legend no longer fails while
  restoring the graphics parameters.

## [0.22.2]

### Changed

- `cell_plot_interactive()` gains a `renderer` argument that selects the
  interactive backend: `"rgl"` (default) returns the WebGL htmlwidget that
  `cell_plot_rgl()` used to return, and `"plotly"` returns the Plotly widget.
  Code that relied on `cell_plot_interactive()` drawing with Plotly must pass
  `renderer = "plotly"`.

### Removed

- `cell_plot_rgl()`. Use `cell_plot_interactive(renderer = "rgl")`.

## [0.22.1] - 2026-10-02

### Changed

- `cell_plot_rgl()` returns an rgl htmlwidget that fills its container,
  such as the IDE viewer or a Quarto page, and follows it when resized.
  Titles, facet strips, and legends are HTML drawn over the WebGL canvas,
  sized by the theme text size, with row strip labels reading upward.
  Points are round. Colorbar tick labels use scientific notation when the
  values need it.

### Removed

- `cell_plot_rgl()` does not use `later`.

### Deprecated

- The `add_layouts` argument of `LoadCellGraphs()` is deprecated and will be
  removed in a future release. It still works, but supplying it now signals a
  `lifecycle` deprecation warning once per R session.

## [0.22.0] - 2026-10-01

### Added

- `cell_plot()` recipes for cell-layout visualization. A recipe
  stores data, column mappings, constant aesthetics, and presentation
  instructions. `color`, `size`, and `alpha` accept a column or one constant
  value. `illumination_mask` limits illumination to selected rows. Modify a
  recipe with `cell_grid()`, `cell_node_scale_color()`,
  `cell_node_scale_size()`, `cell_node_scale_alpha()`, `cell_node_depth()`,
  `cell_illuminate()`, `cell_theme()`, `cell_annotation()`, and
  `cell_coord_rotate()`. Categorical size and alpha scales accept a named
  value per level. `build_cell_plot()` resolves mappings, scales, and
  illumination without drawing, and drops rows with missing mapped size or
  alpha. Printing a recipe or calling `autoplot()` draws a ggplot, and
  `summary()` inspects it without drawing. `cell_plot_interactive()` draws a
  Plotly widget (`plotly`), `cell_plot_rgl()` draws a native rgl scene (`rgl`
  and `later`), and `cell_plot_animate()` encodes a rotating GIF or video after
  `cell_coord_rotate()` (`gifski` or `av`).

### Deprecated

- `Plot2DGraph()`, `Plot2DGraphM()`, `Plot3DGraph()`, and
  `render_rotating_layout()` are deprecated. Use `cell_plot()` instead.
  Rotating animations use `cell_plot_animate()`.

## [0.21.0]

### Updated

- `render_rotating_layout()` defaults `light_direction` to `c(-0.6, 0.5, 0.62)`,
  a key light above and to the viewer's left instead of on the camera axis. This
  only affects renders with `use_illumination = TRUE`, which is not the default.
  Because the mask is computed in layout coordinates, the lit side now turns with
  the layout during a rotation; pass `light_direction = c(0, 0, 1)` for the
  previous constant shading.

### Removed

- `color_by_marker()` and `.add_coordinates_to_tbl_graph()`.

### Changed

- CellGraph node-level data is aligned by a central nodes ID map, not by copying 
  those IDs onto every table as row names. The class also stores extra numeric layers, 
  mixed-type node metadata, and dimensionality reductions. `CellGraph` objects 
  serialized before the extra slots existed are not upgraded. Using one aborts 
  with a message naming the missing slots, the version that wrote it, and a 
  `pixelatorR` version that still reads it.

### Fixes

- Layout alignment accepts bipartite tables whose `name` values repeat
  after `-A`/`-B` suffixes are stripped, as written by
  `WriteMPX_pxl_file()`. Rows already in graph order are kept; other
  duplicates reuse the first row per name. `LoadCellGraphs(..., add_layouts = TRUE)`
  uses the same helper, so reloading a written PXL keeps distinct A/B
  coordinates instead of collapsing both partitions onto the first UMI match.
- `CellGraphs<-` on MPX and PNA assays accepts `NULL` placeholders
  with `is.null()`, matching `CreateCellGraphList`. Checking
  `inherits(NULL, "NULL")` is not portable across R versions.
- `assert_col_class()` now checks the column named by its `x` argument. Since
  `pull()` evaluates its selection with the column names of the data in scope,
  the check was previously applied to a column literally named `x` whenever the
  data contained one.
- `subset.CellGraph` and `KeepLargestComponent.CellGraph` accept a single node.
- `LoadCellGraphs` on a PNA assay aligns marker counts with the same helper as
  the constructors. A single-marker count matrix previously dropped to a
  vector, losing the marker name and the matrix shape.
- Layout tables without row names get node IDs on subset so
  `WriteMPX_pxl_file()` can restore the `name` column.
- Layout alignment strips MPX bipartite `-A`/`-B` node suffixes so
  `CreateCellGraphObject` and layout setters accept the same unsuffixed
  layout tables as `LoadCellGraphs`.
- `subset.CellGraph` and `KeepLargestComponent.CellGraph` work when the
  graph has no `name` vertex attribute or when empty `meta.data` only has
  automatic `"1"`, `"2"`, ... row names. Sequential IDs are written onto
  the graph so remaining nodes keep those identities instead of being
  re-indexed.

### Added

- `FetchData.CellGraphList` to pull node-level variables from each loaded
  graph and bind them with a `component` column. Unlike `FetchLayoutData`,
  it does not require a stored layout and does not reserve `x`/`y`/`z`.
  Variables missing from a graph are filled with `NA` and warn. Variables
  missing from every graph abort.
- `heuristic_illumination()` now takes `light_direction`, a length-3 vector in
  layout `(x, y, z)` coordinates for the directional (key) light. The default
  `c(0, 0, 1)` keeps the previous positive-z lighting. `render_rotating_layout()`
  forwards the same argument when illumination is enabled.
- `FetchData.CellGraph` to pull node-level metadata, graph vertex attributes,
  reduction embeddings, and layer/marker values, following the same lookup order
  as `FetchData.Seurat`.
- `ComputeLPS` to compute local proximity scores with `local_proximity` and
  store them on each `CellGraph`. Matrix results (default
  `mode = "self-clustering"`) are stored as a layer; vector results are stored
  in node `meta.data`. Methods are provided for `CellGraph`, `CellGraphList`,
  `PNAAssay`, `PNAAssay5`, and `Seurat` (loaded cell graphs only).
- `FetchLayoutData` to extract a stored 3D layout (`x`, `y`, `z`) from
  `CellGraph` objects, optionally joined with node-level variables from
  `FetchData`. `add_marker = TRUE` adds a `marker` column from the one-hot
  node counts matrix. Methods are provided for `CellGraph`, `CellGraphList`,
  `PNAAssay`, `PNAAssay5`, and `Seurat`. A variable missing from every graph
  aborts; a variable missing from some cells is filled with `NA` and a
  warning names those cells.
- `CellGraphList`, a named list of `CellGraph` objects (subsetting,
  concatenation, and replacement type-check elements; unloaded graphs may be
  `NULL`; printing shows a short summary).

## [0.21.0] - 2026-09-04

### Fixes

- Removed option to use `presto::wilcoxauc` for Wilcoxon tests since it doesn't handle negative values. The current options are to use `limma::rankSumTestWithCorrelation` (used if limma is installed) or base R's `wilcox.test` from the `stats` package otherwise.

## [0.20.1] - 2026-08-27

### Added

- `distance_from_node_set` to compute shortest-path distances from seed nodes
  on a `CellGraph` via breadth-first search.
- `partition_counts` to aggregate node-level counts by a partition vector or
  node attribute column.

### Removed

- Interaction-database helpers have been removed.

## [0.20.0]

### Added

- `layout_with_spectral` for Laplacian eigenmap / spectral embeddings of cell
  graphs, with `"svd"` (bipartite biadjacency via `irlba`) and `"eigen"`
  (`RSpectra`) solvers. Also available as `ComputeLayout(..., layout_method = "spectral")`.
- `DensityScatterPlot()` gains a `gate_stat` argument to show either cell
  frequency (default) or absolute cell count in gate annotations. Gate labels
  now use `geom_label` with a semi-transparent background for readability.
- `segment_cell` for segmenting cell:cell conjugate graphs into two cell-type compartments and optional interface nodes using NMF weights and NNLS projection.

### Fixes

- `CreateCellGraphObject()` now correctly validates the `layout` argument as a
  named `list` of `tbl_df` objects (matching the `CellGraph` `layout` slot),
  instead of erroneously requiring a single `tbl_df`.

## [0.19.0]

### Updates

- `min_n_obs` is renamed to `min_cells_per_group` in `DifferentialProximityAnalysis / RunDPA / RunDCA`.
- The `DifferentialProximityAnalysis.Seurat` method defaults to using `method = "seurat"`, which zero-fills missing pairs/cells, and dispatches to the Matrix method; `method = "legacy"` keeps the long-table data.frame Wilcoxon implementation. With zero-filling, the default method (`"seurat"`) considers the full cell populations for testing. 
- The `DifferentialProximityAnalysis.data.frame` method is refactored to use shared helpers (setup/progress, group filtering, p-value adjustment), faster min_cells_per_group filtering (semi_join on counts), default metric log2_ratio, and default min_cells_per_group = 10. 

### Added

- Added `DifferentialProximityAnalysis.Matrix` method that runs Wilcoxon tests on a wide sparse matrix (marker pairs × components) with presto or limma fallbacks, plus FindMarkers-style filters (diff_threshold, min_pct, min_diff_pct). 
- Interaction-database helpers for STRING, BioGRID, and AlphaFold DB:
  - Cache/load/save (`interaction_database_cache_dir()`,
    `normalise_interaction_edges()`, `save_interaction_database()`,
    `load_interaction_database(build_if_missing = …)`) storing UniProt edges
    with native `score_columns` and optional `additional_columns` (STRING:
    `network`; BioGRID: experimental system from the full human physical
    dataset). Raw dumps stage ephemerally during `build_*_database()`; only the
    edge RDS is kept.
  - `extract_panel_interactions()` for panel marker pairs (homodimer-safe
    joins; named `score_min` / `score_max` with `score_combine`).
  - `create_marker_uniprot_map()` from Seurat / PNA assay metadata.
  - Builders: `build_string_database()`, `build_biogrid_database()`,
    `build_alphafold_database()`, `build_all_interaction_databases()`.
- `ColocalizationHeatmap` highlight options: `highlight_pairs`,
  `highlight_colors`, `highlight_color_col` (dots-only mapping),
  `highlight_stroke`, `highlight_shrink`.
- `local_proximity` to compute Local Neighborhood Enrichment (LNE)
  log2 ratios of observed vs expected UMI counts for selected marker(s).

### Fixes

- `PixelDB$components_edgelist()` and `ReadPNA_edgelist()` now treat `uei_count` as
  an optional column. Previously both failed on PXL files whose `edgelist` table
  lacks `uei_count`, regardless of `include_all_columns`.

## [0.18.3] - 2026-07-21

### Updates
- Updated default parameter settings for `layout_with_coarsened_pmds`. Also added options `leiden_weighted` and `leiden_iterations` to get more fine tuning control.
- Added option to `MoleculeRankPlot` to highlight results from size filters and to facet plot by groups (`group_by`).

### Fixes

- Fixed a bug in `ProximityScores.Seurat` that would (on some systems) throw an error when setting the connection to the lazy table of proximity scores.
- Fixed bug in `AnnotateCells` (method "nmf") where cells with 0 value prediction scores crashed the function. Such cells are now labeled as "Unknown".
- Fixed a bug in `.compute_illuminated_point_colors` which would scramble colors mappings for factors.
- Fixed broken tests for `Plot2DGraph` and `Plot2DGraphM`.

### Changes

- Added `cpmds` option to `Plot2DGraph` and `Plot2DGraphM`.
- Updated Credits section in the README to cite both the Proximity Network Assay and Molecular Pixelation papers.

## [0.18.2] - 2026-06-17

### Fixes
- Fixed an edge case bug in `ProximityScoresToAssay` where components would be dropped if they only have 0 for proximity scores.

### Updates
- Added `layout_method` "cpmds" (`layout_with_coarsened_pmds`) option to `ComputeLayout`.

## [0.18.1] - 2026-06-12

### Fixes
- Fixed a bug in the `tbl_lazy` method for `ProximityScoresToAssay` where the proximity scores were incorrectly mapped to protein pairs and components.

### Changes
- Removed option `return_sparse` from `ProximityScoresToAssay` (`tbl_lazy` and `data.frame` methods). These methods now always return a sparse matrix (`dgCMatrix`).
- Removed option `missing_obs` from `ProximityScoresToAssay`. Missing observations are now set to 0.
- Added option `lazy` to `ProximityScoresToAssay` (`PNAAssay` and `Seurat` methods) to enable lazy evaluation of proximity scores.

## [0.18.0] - 2026-06-08

### Added
- `layout_with_coarsened_pmds` layout method for faster and more accurate PNA cell graph layouts.
- `ComputeProximityScores` methods to compute global proximity scores for cell graphs. The method also enables computing proximity scores for k > 1 neighborhoods (lower spatial resolution), but this option is limited to log2 ratios (no Z scores).
- `heuristic_illumination` to approximate natural illumination of a 3D layout.
- Illumination masking option in `render_rotating_layout` to modulate `node_val` colors with a heuristic illumination mask.
- Shadow palette blending in `render_rotating_layout` via `illumination_shadow_colors` for palette-based shadow interpolation.
- `normalize_illumination` argument in `render_rotating_layout` to optionally disable rescaling of the illumination mask to `[0, 1]`.
- "NaturalBlue" option as a gradient palette in `PixelgenGradient` to use as a natural illuminated color gradient.

### Updated
- Changed the default proximity score in `ProximityScoresToAssay` from "join_count_z" to "log2_ratio"
- `ProximityScoresToAssay` now takes a `separator` argument to specify the character used to separate marker names. The default separator is changed from `/` to `:` to avoid misinterpretation of marker names containing `/`.
- `approximate_node_saturation`, `approximate_edge_saturation` and `approximate_saturation_curve` now uses the standard definition of saturation (s = 1 - molecules / reads).
- `ReadPNA_Seurat` will now throw an informative error when reading a file with only a single cell, which would otherwise throw a cryptic error when trying to create the Seurat object.

### Fixes
- Fixed a bug in `SummarizeProximityScores` where the `include_missing_obs` argument was not properly handled when `include_missing_obs = FALSE`.
- Added an explicit error message in `SummarizeProximityScores` for when there are duplicate rows in the input Proximity Score table.

## [0.17.1] - 2026-04-10

### Updated
- Added scaling to `isotype_pls` and changed default `layer` to "data" to avoid issues where some markers are missing from the "scale.data" `layer`.
- `render_rotating_layout` now accepts `max_degree` down to 0 degrees instead of 90 degrees as a minimum. 

### Fixes
- Fixed a bug where running `AnnotateCells(..., method = "nmf")` could unintentionally propagate normalization changes from an internal temporary `Seurat` object to the returned object.
- Fixed a bug in `render_rotating_layout` to explicitly use `graphics::layout` to avoid an error being triggered when having `plotly` loaded. 

## [0.17.0] - 2026-03-23

### Added

- Added `CalculateDispersion` method for calculating dispersion of counts across features and cells. Currently "tau" and "gini" dispersion metrics are supported. This method is useful for identifying outliers in the count data, for example to identify cells with an unusual count distribution across markers. 
- Added a new gradient color palette "BluesGrayCherry" to `PixelgenGradient`.

### Fixes
- Fixed bug in `FSMap<-` when handling Seurat objects multiple PNA/MPX assays. Previously, FSMap would only update the active assay. Now, the Seurat object is scanned for all PNA/MPX assays and updates them with `value`.
- Fixed a bug in `SequenceSaturationCurve` that would throw an error when there are `int64` columns in the edgelist.

## [0.16.0] - 2026-02-25

### Updated
- Added option to ignore low transition probability edges in `expand_adjacency_matrix` when `use_weights = TRUE`. 
- Switched to using svds from RSpectra to compute MDS in `layout_with_weighted_pmds` for a performance boost
- Switched to using pattern matrix representation of the adjacency matrix in `expand_adjacency_matrix` for a performance boost

### Added
- Added reference PBMC dataset and load function `read_pbmc_reference` that can be used for annotation.  
- Added `isotype_pls` to calculate isotype background score.
- Added `export_plot` utility function to export ggplot objects to file.
- Added `create_discrete_palette` to create palettes to color different samples or conditions.
- Added `Pixelgen_cell_palette`, a named vector of colors assigned to cell types.

### Fixes
- Fixed bug in `SequenceSaturationCurve` where the node saturation would be calculated as `1 - graph_proteins / (2 * graph_reads)` instead of `1 - graph_proteins / graph_reads`.
- DuckDB temporary directory can now be set with `PIXELATOR_DUCKDB_TEMP_DIR`
- Fixed bug in `render_rotating_layout` when `center_zero = TRUE` and the most extreme values were negative. Now the color scale should be centered properly.

## [0.15.0] - 2025-09-15

### Updated 

- `approximate_edge_saturation` and `approximate_node_saturation` now accepts a `components` argument for filtering.
- Added an argument `union` to control whether tables of lazy tables should be joined or output as a list in `.lazy_load_table` and `Edgelists`.
- `AnnotateCells` now returns columns named exactly as `reference_groups`

### Added
- new sequencing saturation and graph stability functions. 
  - `approximate_edge_saturation` computes edge saturation for components in a PXL file
  - `approximate_node_saturation` computes node saturation for components in a PXL file
  - `approximate_saturation_curve` computes node/edge saturation for downsampled components in a PXL file
  - `downsample_to_parquet` downsamples the edgelist in a PXL file and exports these edgelists to parquet files
  - `lcc_sizes` computes the largest connected components for cell components in downsampled edgeslists (parquet files)
  - `lcc_curve` computes LCC for downsampled components in a PXL file using the `duckpgq` DuckDB extension
- `sequencing_saturation` and `SequenceSaturationCurve` to compute sequencing saturation statistics from an edgelist. 

### Fixes
- Fixed a bug in `.lazy_load_table` that prevented lazy loading of tables. 

## [0.14.0] - 2025-07-15

### Added
- Supervised patch detection implemented in the `patch_detection` function. Added `identify_markers_for_patch_analysis` to identify markers for patch analysis.
- `render_rotating_layout` function to create videos of rotating cells from a tibble containing layout coordinates. The function supports multiple video formats but uses GIF as default.
- `subset` method for `CellGraph` class
- Option to add marker count proportions to the proximity score table in `ProximityScores`
- `pack_2bits` and `unpack_2bits` to pack and unpack DNA sequences into 64-bit integers using 2 bits per base.
- Experimental `PredictDoublets` function for detecting doublets in a Seurat object or count matrix.
- `SimulateDoublets` to simulate doublets.
- `FindAnnoyNeighbors` Computes nearest neighbors using the Annoy algorithm.
- `DensityScatterPlot` now has an argument `equal_axes` to control whether the x and y axes should have a common range. 
- `return_id` argument to `SimulateDoublets` to output the IDs of cells used to simulate each doublet.
- `PredictDoublets` can now be run iteratively using the `iter` argument to increase robustness.

### Updated
- `PredictDoublets` now have `simulation_rate = 1` and  `p_threshold = 0.05` as defaults.

### Fixes
- Fixed bug in `ColocalizationHeatmap` where `marker1_col` and `marker2_col` only worked for "marker_1" and "marker_2".
- Fixed bug in `DensityScatterPlot` where the % cells label would be calculated across all facets instead of per each facet.

## [0.13.0] - 2025-04-23

### Added
- `PixelDB` R6 class to access data from a PXL file (`<pxl_file>`) containing a duckdb database.
  - `PixelDB$new` create a new `PixelDB` object from a PXL file containing PNA data.
  - `PixelDB$info` get information about the tables stored in the PXL file.
  - `PixelDB$query` send an SQL query to the database.
  - `PixelDB$check_connection` check if the connection to the PXL file is still valid.
  - `PixelDB$reconnect` reconnect to the database if the connection is closed.
  - `PixelDB$names` get the names of the tables stored in the database.
  - `PixelDB$fetch_table` fetch an entire table as a `data.frame`.
  - `PixelDB$fetch_table_subset` fetch a subset of a table as a `data.frame`
  - `PixelDB$counts` fetch the antibody count matrix.
  - `PixelDB$proximity` fetch the proximity scores table.
  - `PixelDB$cell_meta` fetch the component/cell meta data.
  - `PixelDB$protein_meta` fetch the protein meta data.
  - `PixelDB$run_meta` fetch the Pixelator run meta data.
  - `PixelDB$components_edgelist` fetch the edgelist(s) for selected components/cells.
  - `PixelDB$components_layout` fetch the layout(s) for selected components/cells.
  - `PixelDB$components_marker_counts` fetch the node counts for selected component/cell graphs.
  - `PixelDB$export_parquet` export a table in the database to a parquet file.
  - `PixelDB$close` close the connection.
- `ReadPNA_counts` function to load the count matrix from a PXL file containing PNA data.
- `ReadPNA_proximity` function to load the proximity scores table from a PXL file containing PNA data. Also supports lazy loading.
- `ReadPNA_edgelist` function to load the edgelist from a PXL file containing PNA data. Also supports lazy loading.
- `ReadPNA_layouts` function to load component layouts from a PXL file containing PNA data with pre-computed layouts.
- `ReadPNA_Seurat` function to construct a `Seurat` object from a PXL file containing PNA data.
- `ReadPNA_metadata` function to load sample meta data from a PXL file containing PNA data.
- `PNAAssay` class to store PNA data in a `Seurat` object (v3).
- `CreatePNAAssay` to create a `PNAAssay` object.
- `PNAAssay5` class to store PNA data in a `Seurat` object (v5).
- `CreatePNAAssay5` to create a `PNAAssay5` object.
- `Edgelists` methods for `PNAAssay`, `PNAAssay5` and `Seurat` to load edgelists. Supports lazy loading for manipulation with `dbplyr`.
- `ProximityScores` methods for `PNAAssay`, `PNAAssay5` and `Seurat` to fetch proximity scores. Supports lazy loading for manipulation with `dbplyr`.
- `ProximityScores<-` methods for `PNAAssay`, `PNAAssay5` and `Seurat` to set proximity scores.
- `ProximityScoresToAssay` methods for `data.frame`, `tbl_lazy`, `PNAAssay`, `PNAAssay5` and `Seurat` to convert the long formatted proximity score table into a wide format.
- `LoadCellGraphs` methods for for `PNAAssay` and `PNAAssay5`.
- `ComputeLayout` methods for for `PNAAssay` and `PNAAssay5`.
- `RemoveCellGraphs` methods for for `PNAAssay` and `PNAAssay5`.
- `CellGraphs` methods for for `PNAAssay` and `PNAAssay5`.
- `RestorePaths` methods for for `PNAAssay` and `PNAAssay5`.
- `FSMap`/`FSMap<-` methods for `PNAAssay` and `PNAAssay5`.
- `show` method for `PNAAssay` and `PNAAssay5`.
- `subset` method for `PNAAssay` and `PNAAssay5`.
- `merge` method for `PNAAssay` and `PNAAssay5`.
- `RenameCells` methods for `PNAAssay` and `PNAAssay5`.
- `JoinLayers` method for `PNAAssay5`.
- `as.PNAAssay` method to convert an `Assay` object to a `PNAAssay` object.
- `as.PNAAssay5` method to convert an `Assay5` object to a `PNAAssay5` object.
- `DifferentialProximityAnalysis` function to perform differential testing on PNA proximity scores. The function has a similar API as `RunDAA`, `RunDPA` and `RunDCA` but uses a much faster implementation of the Wilcoxon rank sum test (Mann-Whitney U test) with the `data.table` R package.
- A minimal PXL file woth PNA data.
- `minimal_mpx_pxl_file` function to get the path to the minimal MPX PXL file.
- `minimal_mpx_pna_file` function to get the path to the minimal PNA PXL file.
- Utility function for asserting valid colors; `assert_valid_color`.
- Utility function for asserting valid `PNAAssay`/`PNAAssay5`; `assert_pna_assay`.
- Utility function for asserting valid `PNAAssay`/`PNAAssay5`/`CellGraphAssay`/`CellGraphAssay5`; `assert_pna_assay`.

### Updates
- `MoleculeRankPlot` now supports Seurat objects with PNA data with `n_umi` representing the total number of detected antibodies.
- `TauPlot` now supports Seurat objects with PNA data using `n_umi` on the y-axis.
- `Plot2DGraph` now supports Seurat objects with PNA data. 
- `Plot2DGraphM` now supports Seurat objects with PNA data. 
- `Plot3DGraph` now supports Seurat objects with PNA data. 
- `DensityScatterPlot` can now draw `rectangle` or `quadrant` gates by selecting the appropriate `gate_type` argument. Additionally, gate annotation aesthetics can now be customized using `annotation_params`.

### Changes
- `ComputeLayout` now only supports the "pmds" and "wpmds" graph drawing methods. The "kk", "fr" and "drl" methods have been removed but can be run if needed using the `custom_layout_function` parameter. The default layout method is now "wpmds" with `dim = 3`.
- `NormalizeMPX` is superseded by `Normalize`. The `NormalizeMPX` function will be removed in a future release.

### Removed
- `LoadCellGraphs.data.frame` method

### Fixes
- Fixed bug in `DensityScatterPlot` where the `gate_type` default would lead to an error.
- Fixed bug in `DensityScatterPlot` where the x- and y-axis titles were hardcoded as "Marker1" and "Marker2"
- Fixed bug in `subset.MPXAssay` and `subset.PNAAssay` where the `fs_map` table was not filtered correctly when all components from a sample are removed.

## [0.12.1] - 2025-01-21

### Fixes
- `MoleculeRankPlot` now also accepts columns "edges" and "molecules" as numeric class, in addition to integer class.
- `ColocalizationHeatmap` now has the same order of x and y axis when `symmetrise = TRUE` and `type = "dots"`.
- Updated ".lintr" rules to handle return rule added in lintr 3.2.0.
- Updated deprecated v3 of GitHub Action `upload-artifact` to v4.
- Swapped `zip::unzip` with `utils::unzip` in `ReadMPX_counts`

## [0.12.0] - 2025-01-16

### Added

- `RunDAA` : Differential abundance analysis function with a similar interface to `RunDPA` and `RunDCA`. `RunDAA` uses the `FindMarkers` function from Seurat to perform differential abundance analysis, but enables splitting of tests into multiple groups. By default, it reports the difference in means instead of `avg_log2FC`.

### Updates

- Updated type assertions and improved error messaging (inspired by the tidyverse style guide).
- The `ComputeLayout.Seurat` method now supports parallelized computation of layouts.
- Added option to fetch marker counts in `PolarizationScores` and `ColocalizationScores` methods. This is for example useful when filtering spatial metrics tables for markers with low counts.
- Silenced warnings in `RunDPA`/`RunDCA` when running tests in parallel to avoid halting the R session.
- Improved clean up of temporary files created by `ReadMPX_counts` and `ReadMPX_item`. 
- `RunDPA` and `RunDCA` now accepts any numeric vector from the spatial metric table as input for differential testing. The metric is specified by `polarity_metric` (`RunDPA`) or `coloc_metric` (`RunDCA`).
- Updated `subset` and `merge` methods for `MPXAssay` to have less stringent validation of the spatial metric tables (polarity and colocalization scores).  
- Updated `ReadMPX_Seurat` to have less stringent validation of the spatial metric tables (polarity and colocalization scores).
- `ColocalizationHeatmap` now allows legend titles and the legend range to be manually set

### Fixes

- pixelatorR read functions now uses `utils::unzip` instead of `zip::unzip` to support PXL files larger than 2GB
- `LoadCellGraphs` now throws an error if duplicated cell ids (`cells`) are provided
- PXL files missing spatial scores can now be loaded with `ReadMPX_Seurat` without throwing an error. This is useful when the pixelator pipeline was run without computing spatial scores.

## [0.11.0] - 2024-09-18

### Updates 

- The R arrow version is no longer pinned to v14. This allows the package to be installed with the latest version of arrow.
- Updated `LoadCellGraphs` methods to be compatible with R arrow v17
- `RunDPA` and `RunDCA` now handles multiple `targets` for differential tests. Previously, only 1 `target` could be compared against `reference`. Now, if multiple `targets` are provided, the function will perform multiple differential tests, one for each `target` against `reference`. This is typically useful when comparing multiple conditions against a single control group.
- `ColocalizationHeatmap` has been made more flexible, such that any column names in the input data can be used as long as the data has a data format suitable for a heat map. 

### Fixes

- In `ColocalizationScoresToAssay`: Changed marker pair separator from "-" to "/", to avoid string operation issues due to "-" occurring in marker names.
- In `DensityScatterPlot`: Fixed a bug where the reported percentage of cells in a gate was incorrect when using multiple gates. 
- `NormalizeMPX` now also handles Assay and Assay5 objects.

### Added

- `RestorePaths` : updates the PXL file paths in a `CellGraphAssay`, a `CellGraphAssay5` or a `Seurat` object created with pixelatorR. This function is useful when PXL files have been moved to a different location or when sharing Seurat objects with other users which would cause `LoadCellGraphs` to fail.
- `ReadMPX_metadata` : loads metadata from a PXL file. A `print` method for the output returned by `ReadMPX_metadata` is also included to provide a summary of the metadata.

### [0.10.2] - 2024-07-24

### Fixes

- fixed bug in `TauPlot` where `group_by` was not properly evaluated

### [0.10.1] - 2024-07-23

### Fixes

- updated `TauPlot` to handle new metric names introduced in pixelator v0.18. For data produced with pixelator v0.18, `TauPlot` now uses `mean_molecules_per_a_pixel` instead of `umi_per_upia`.
- Updated `DensityScatterPlot` to not use deprecated `dplyr` functionality. 
- Changed `ComputeLayout` to add a suffix ('_3d') to the layout name when `dim = 3`. This makes the naming of layouts consistent with the naming used in pixelator (Python).

## [0.10.0] - 2024-07-10

### Added

- `layout_with_weighted_pmds` : Compute a graph layout using weighted PMDS.
- option to use `layout_with_weighted_pmds` in `ComputeLayout` by setting `layout_method = "wpmds"`

### Fix

- Updated documentation for `local_G`. The equations for the Z-scores have been corrected according to the original publication by Ord and Getis.

### Added 

- `AbundanceColocalizationPlot` : Plot a scatter plot of the abundance of two sets of markers, colored by the 
colocalization score the marker pairs have in each component. 

## [0.9.0] - 2024-07-03

### Added 

- `NormalizeMPX` : Normalize MPX data using either dsb or CLR transformations.

### Updates 

- `PseudoDensityPlot` has been renamed to `DensityScatterPlot` to better reflect the function's purpose and 
documentation has been improved

## [0.8.1] - 2024-07-01

### Fixes

- Fixed bug where `load_polarity_scores` controls whether colocalization scores are loaded instead of `load_colocalization_scores` in `ReadMPX_Seurat`.

## [0.8.0] - 2024-06-28

### Added

- `pseudocolor_plot` plotting function to create scatterplots colored by density.

## [0.7.2] - 2024-06-27

### Fixes

- Updated `ReadMPX_layouts` to handle new layout parquet file format (including node names). This update is necessary to ensure that the order of pre-computed layout node coordinates match the order of nodes in loaded graphs.
- Updated `LoadCellGraphs` to add pre-computed layouts to `CellGraph` objects with correct node order.
- Updated `WriteMPX_pxl_file` to include node names in the exported layout parquet files. 

## [0.7.1] - 2024-06-24

### Added

- `FSMap` Seurat method

## [0.7.0] - 2024-06-13

### Added

- `MoleculeRankPlot` : replaces `EdgeRankPlot`. `EdgeRankPlot` is now deprecated and will be removed in a future release.

## [0.6.1] - 2024-06-11

### Fixes

- Fixed bug in `local_G` when `use_weights=FALSE` and `k>1`

## [0.6.0] - 2024-06-10

### Added

- `local_G` : compute Z-scores for marker counts in a component graph comparing local vs global abundance
- `JoinLayers.CellGraphAssay5` : `JoinLayers` method for `CellGraphAssay5` class objects to support joining layers in Seurat V5 type Assay objects supported by pixelatorR

## [0.5.2] - 2024-05-20

### Fixes

- Fixed bug in `.validate_polarization` that would throw an error if columns were in unexpected order in `polarization.parquet`. 

## [0.5.1] - 2024-05-20

### Updates

- Loading A-node projected graphs from PXL files with upia/upib stored as dictionaries is now supported when using `LoadCellGraphs`

## [0.5.0] - 2024-05-16

### Added

- `inspect_pxl_file` : utility function to inspect the contents of a PXL file
- `ReadMPX_layouts` : read function to import pre-computed layouts

### Updates

- Updated show method for `CellGraph` class objects

### Fixes

- Updated experimental function `WriteMPX_pxl_file` for compatibility with the anndata Python library. Note that since the `WriteMPX_pxl_file` function is experimental, the function may change at any point in the future.

## [0.4.2] - 2024-05-06

### Fixes

- Fixed bug in `PolarizationSsoresToAssay` and `PolarizationSsoresToAssay` which failed when column IDs included dashes

## [0.4.1] - 2024-04-29

### Updates

- Seurat methods `PolarizationSsoresToAssay` and `PolarizationSsoresToAssay` now adds a key to the returned assay object

## [0.4.0] - 2024-04-24

### Updated `pixelatorR` classes and their methods for improved I/O

- `pixelatorR` now provides two classes to store MPX data: `CellGraphAssay5` and `CellGraphAssay5`
  - `CellGraphAssay5` inherits the `Assay5` class introduced in Seurat v5 and will be used when `options(Seurat.object.assay.version = "v5")`
  - `CellGraphAssay` inherits the `Assay` class from Seurat v3 and will be used when `options(Seurat.object.assay.version = "v3")`
- All `CellGraphAssay` methods now handle `CellGraphAssay5` class objects
  
### hdf5

- Switched from R package `rhdf5` (Bioconductor) to `hdf5r` (CRAN) to handle reading and writing of HDF5 files

### Writing PXL files

- Introduced experimental function `WriteMPX_pxl_file` to write MPX data from a Seurat object to a PXL file

### Fixes

- Made `EdgeRankPlot` compatible with incoming changes in pixelator Python >0.16.2 where `edges` is renamed to `molecules` in `CellGraphAssay` objects

## [0.3.0] 2024-03-28

### Added utility functions to clean up edgelist directories

- `edgelist_directories_clean` runs a cleanup of the edgelist directory set by the "pixelatorR.arrow_outdir" global option
- `edgelist_directories_du` returns the total disk usage of the edgelist directory set by the "pixelatorR.arrow_outdir" global option
- Added global option "pixelatorR.arrowdir_maxsize". When running `ReadMPX_Seurat`, `merge.CellGraphAssay`, `subset.CellGraphAssay` or `RenameCells.CellGraphAssay`, a clean up will be triggered if the total disk usage of the edgelist directory exceeds this value. The default value is 5 GB.

## [0.2.0] - 2024-03-18

### Added new test data set - five_cells.pxl

Once `pixelatorR` is installed, the test data can be read from the following path:

````
pxl_file <- system.file("extdata/five_cells",
  "five_cells.pxl",
  package = "pixelatorR"
)
````

- The data set contains 5 cells from three different MPX data sets:
   - [CD3 capped cell: RCVCMP0000217](https://software.pixelgen.com/datasets/) from the CD3 capping data set (stimulated)
   - [B cell: RCVCMP0000118, CD4 T cell: RCVCMP0000487, CD8 T cell: RCVCMP0000655](https://software.pixelgen.com/datasets/) from a PBMC data set
   - [Uropod cell: RCVCMP0000263](https://software.pixelgen.com/datasets/) from the RANTES stimulated data set

- All cells now have fully connected components
- The total file size is 2.1 MB, where the following fields have been excluded from the edgelist.parquet file: "umi", "sequence", "umi_unique_count", "upi_unique_count"

## [0.1.3] - 2024-03-18

- The latest version of `arrow` on CRAN (v15.0.1) contains several bugs which are picked up by the R CMD checks. Fixed the version of `arrow` to v14.0.2.1 until a stable release is available. 

## [0.1.2] - 2024-03-14

* Fixed bug in `LoadCellGraphs` when working on Seurat objects with multiple data sets (merged). Previous version returned components in an invalid order.

## [0.1.1] - 2024-02-29

* Fixed bug in `ComputeLayout` when normalizing or projecting layout coordinates
* Added layout utility functions:
  * `center_layout_coordinates` - Center layout coordinates at the origin
  * `normalize_layout_coordinates` - Normalize layout coordinates such that they are centered at origin and the have a median length (euclidean norm) of 1
  * `project_layout_coordinates_on_unit_sphere` - Project layout 3D coordinates onto the unit sphere

## [0.1.0] - 2024-02-21

* First public release of pixelatorR.
