#' @include generics.R
NULL

#' Convert objects to a \code{\link{CellGraphAssay5}}
#'
#' @param x An object to convert to class \code{\link{CellGraphAssay5}}
#' @param ... Arguments passed to other methods
#' @rdname as.CellGraphAssay5
#' @export as.CellGraphAssay5
as.CellGraphAssay5 <- function(
  x,
  ...
) {
  UseMethod(generic = "as.CellGraphAssay5", object = x)
}

#' Convert objects to a \code{\link{CellGraphAssay}}
#'
#' @param x An object to convert to class \code{\link{CellGraphAssay}}
#' @param ... Arguments passed to other methods
#' @rdname as.CellGraphAssay
#' @export as.CellGraphAssay
as.CellGraphAssay <- function(
  x,
  ...
) {
  UseMethod(generic = "as.CellGraphAssay", object = x)
}

#' CellGraphs
#'
#' Get and set \code{\link{CellGraph}} lists for different objects.
#'
#' @param object A \code{Seurat}, \code{CellGraphAssay} or \code{CellGraphAssay} object
#' @param ... Arguments passed to other methods
#'
#' @return Returns a \code{\link{CellGraphList}}. Unloaded graphs are stored
#' as \code{NULL} elements.
#'
#' @rdname CellGraphs
#' @seealso [PolarizationScores()] and [ColocalizationScores()] for getting/setting spatial metrics
#'
#' @export CellGraphs
#'
CellGraphs <- function(
  object,
  ...
) {
  UseMethod(generic = "CellGraphs", object = object)
}

#' @param value A list of \code{\link{CellGraph}} objects
#'
#' @rdname CellGraphs
#' @export CellGraphs<-
#'
"CellGraphs<-" <- function(
  object,
  ...,
  value
) {
  UseMethod(generic = "CellGraphs<-", object = object)
}

#' Load CellGraphs
#'
#' Loads a list of \code{\link{CellGraph}} objects.
#'
#' \code{LoadCellGraphs} will only work if the PXL file path(s) stored in the object are valid.
#' You can check the PXL file paths stored in the object with the \code{\link{FSMap}} method.
#' If the PXL file(s) are invalid, an error will be thrown. Visit \code{\link{RestorePaths}}
#' for more information on how to update the PXL file paths.
#'
#' @section Graph representations:
#'
#' Note that PNA component graphs are always loaded as bipartite graphs.
#'
#' For MPX data, one of the following graph representations can be used by specifying the
#' \code{load_as} parameter:
#'
#' In the bipartite graph, edges can only go from a upia to a upib. The bipartite graph
#' is first collapsed from a multigraph to a simple graph by aggregating marker counts
#' for each upia/upib combination. For visualization of marker counts on the graph, it is
#' often convenient to project values on the nodes; however, the marker counts are not available
#' in the nodes in the bipartite graph. To circumvent this issue, node counts are calculated
#' by aggregating its edge counts. This means that the total marker count will be inflated.
#'
#' In the A node projected-graph, pairs of upias that share a upib are connected with an edge.
#' The (upia) node counts are calculated by aggregating counts across all edges associated
#' with the A nodes. The number of nodes in the A node projected-graph is substantially
#' lower than the bipartite graph.
#'
#' Starting with a bipartite graph, a node is placed on each edge. Then, an edge is drawn
#' between each pair of adjacent nodes. The number of nodes in the linegraph is equivalent
#' to the number of edges in the bipartite graph. However, the number of edges is substantially
#' larger. One major advantage with the linegraph is that the node counts represent the actual
#' raw data, which is not the case for the bipartite graph and the A node projected-graph. On the
#' down side, linegraphs are much larger and tends to slow down layout computations and
#' visualizations.
#'
#' @param object A \code{Seurat} object or an \code{\link{CellGraphAssay}} object
#' @param ... Parameters passed to other methods
#'
#' @rdname LoadCellGraphs
#'
#' @return An object with a list of \code{\link{CellGraph}} objects
#'
#' @export
#'
LoadCellGraphs <- function(
  object,
  ...
) {
  UseMethod(generic = "LoadCellGraphs", object = object)
}

#' Remove CellGraphs
#'
#' Clears the \code{\link{CellGraph}} objects from the "cellgraphs" slot.
#'
#' @param object A \code{Seurat} object or an \code{\link{CellGraphAssay}} object
#' @param ... Parameters passed to other methods
#'
#' @rdname RemoveCellGraphs
#'
#' @return An object where the elements of the cellgraphs list are set to \code{NULL}
#'
#' @export
#'
RemoveCellGraphs <- function(
  object,
  ...
) {
  UseMethod(generic = "RemoveCellGraphs", object = object)
}

#' Molecule Rank Plot
#'
#' Plots the number of molecules per component against the molecule rank (descending order).
#'
#' @param object A \code{data.frame}-like object or a \code{Seurat} object
#' @param group_by A character specifying a column to group by. By default, the groups are
#' assigned a unique color. If `split = TRUE`, the points are not colored.
#' @param n_umi_min_threshold,n_umi_max_threshold Minimum/maximum number of UMIs to define a component
#' as "Normal". If provided, the components will be grouped into categories "Low", "Normal" and "High"
#' based on the number of UMIs and the provided thresholds.
#' @param highlight_cell_counts Whether to highlight cell counts for categories "Low", "Normal" and "High".
#' @param rug Whether to add a rug plot on the left side of the plot to highlight the component density.
#' @param split Whether to split the plot by `group_by` into facets.
#' @param ... Parameters passed to other methods
#'
#' @rdname MoleculeRankPlot
#'
#' @return A \code{ggplot} object
#'
#' @export MoleculeRankPlot
#'
MoleculeRankPlot <- function(
  object,
  ...
) {
  UseMethod(generic = "MoleculeRankPlot", object = object)
}

#' Plot cell counts per group
#'
#' QC plot function used to get a quick overview of called cells in a
#' Molecular Pixelation (MPX) or Proximity Network Assay (PNA) data set.
#'
#' @concept plots
#' @family QC-plots
#'
#' @param object A \code{data.frame}-like object or a \code{Seurat} object
#' @param group_by A column in the object representing a 'character' or 'factor'
#' to group data by
#' @param color_by A column in the object representing a 'character' or 'factor'
#' to color data by
#' @param show_count Place the count on top of the bar or next to the bar if
#' \code{flip_axes = TRUE}
#' @param flip_axes Flip the plot layout
#' @param as_frequency Plot frequencies instead of counts
#' @param stack Create a stacked bar plot. Only has an effect if a \code{group_by}
#' variable is provided.
#' @param ... Not yet implemented
#'
#' @rdname CellCountPlot
#'
#' @return A \code{ggplot} object
#'
#' @export CellCountPlot
#'
CellCountPlot <- function(
  object,
  ...
) {
  UseMethod(generic = "CellCountPlot", object = object)
}

#' Plot UMIs per UPIa for quality control
#'
#' @concept plots
#' @family QC-plots
#'
#' @param object A \code{data.frame}-like object or a \code{Seurat} object where
#' columns \code{tau} and \code{tau_type} are present and one of the columns
#' \code{umi_per_upia}, \code{mean_molecules_per_a_pixel} or \code{n_umi}.
#' @param group_by A column in the object representing a 'character' or 'factor'
#' to group data by
#' @param ... Not yet implemented
#'
#' @rdname TauPlot
#'
#' @return A \code{ggplot} object
#'
#' @export TauPlot
#'
TauPlot <- function(
  object,
  ...
) {
  UseMethod(generic = "TauPlot", object = object)
}


#' Compute a graph layout
#'
#' @param object A \code{tbl_graph}, \code{\link{CellGraph}},
#' \code{\link{CellGraphList}}, \code{CellGraphAssay}, \code{PNAAssay}
#' or \code{Seurat} object
#' @param ... Additional parameters passed to other methods
#'
#' @rdname ComputeLayout
#'
#' @return For a \code{tbl_graph}, a \code{tbl_df} with the layout coordinates.
#' For all other classes, the input object with the layout stored in the
#' \code{layout} slot of each \code{\link{CellGraph}}. For a
#' \code{\link{CellGraphList}}, unloaded (\code{NULL}) graphs are kept in place.
#'
#' @export
#'
ComputeLayout <- function(
  object,
  ...
) {
  UseMethod(generic = "ComputeLayout", object = object)
}

#' Fetch graph layout coordinates
#'
#' Fetches a stored 3D layout from \code{\link{CellGraph}} objects and
#' optionally joins node-level variables retrieved with
#' \code{\link[SeuratObject]{FetchData}}.
#'
#' @param object An object
#' @param ... Additional parameters passed to other methods
#'
#' @rdname FetchLayoutData
#'
#' @return A \code{tbl_df} with columns \code{x}, \code{y}, \code{z} and any
#' requested \code{vars}. \code{add_marker = TRUE} also adds a \code{marker}
#' column with the marker label of each node. Methods that extract from
#' multiple components also include a \code{component} column.
#'
#' @export
#'
FetchLayoutData <- function(
  object,
  ...
) {
  UseMethod(generic = "FetchLayoutData", object = object)
}

#' Quality control graph layouts
#'
#' Evaluates quality control metrics (graph average degree, node-radius
#' excess kurtosis, elongation, and flatness) for a specified
#' layout stored on \code{\link{CellGraph}} objects.
#'
#' @param object An object
#' @param ... Additional parameters passed to other methods
#'
#' @rdname SummarizeLayoutQC
#'
#' @return A \code{tbl_df} with columns \code{layout_name},
#' \code{average_degree}, \code{kurtosis}, \code{elongation}, \code{flatness},
#' and \code{passed}. Methods for multi-cell objects also
#' include a leading \code{component} column.
#'
#' @export
#'
SummarizeLayoutQC <- function(
  object,
  ...
) {
  UseMethod(generic = "SummarizeLayoutQC", object = object)
}

#' Filter cells by layout quality control
#'
#' Removes cells whose specified layout fails quality control thresholds
#' computed by \code{\link{SummarizeLayoutQC}}.
#'
#' @param object An object
#' @param ... Additional parameters passed to other methods
#'
#' @rdname FilterCellsByLayoutQC
#'
#' @return The input object subsetted to cells whose specified layout passes
#' quality control.
#'
#' @export
#'
FilterCellsByLayoutQC <- function(
  object,
  ...
) {
  UseMethod(generic = "FilterCellsByLayoutQC", object = object)
}

#' Compute local proximity scores
#'
#' Computes local proximity scores (LPS) for nodes in PNA cell graphs
#' using \code{\link{local_proximity}} and stores the result on each
#' \code{\link{CellGraph}}.
#'
#' @param object An object
#' @param ... Additional parameters passed to other methods
#'
#' @rdname ComputeLPS
#'
#' @return An object with local proximity scores stored on each
#' \code{\link{CellGraph}}. Matrix results are stored as a layer;
#' vector results are stored in node \code{meta.data}.
#'
#' @export
#'
ComputeLPS <- function(
  object,
  ...
) {
  UseMethod(generic = "ComputeLPS", object = object)
}

#' Keep largest component
#'
#' Finds connected components of a graph and returns the largest component
#'
#' @param object An object
#' @param ... Parameters passed to other methods
#'
#' @rdname KeepLargestComponent
#'
#' @export
#'
KeepLargestComponent <- function(
  object,
  ...
) {
  UseMethod(generic = "KeepLargestComponent", object = object)
}

#' A-node projection
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' A function to create an A node projection graph from an edgelist
#' representing a bipartite graph.
#'
#' @param object An object containing an edgelist
#' @param components Components to compute A node projection for
#' @param verbose Print messages
#' @param ... Not yet implemented
#'
#' @rdname graph-conversion
#'
#' @return An A-node-projected graph
#'
#' @export
#'
edgelist_to_simple_Anode_graph <- function(
  object,
  ...
) {
  UseMethod(generic = "edgelist_to_simple_Anode_graph", object = object)
}


#' Differential analysis (abundance)
#'
#' Runs differential analysis on abundance values generated with the
#' \code{Pixelator} data processing pipeline. The function is a wrapper around
#' the \code{FindMarkers} function from \code{Seurat} but provides a similar
#' interface as \code{\link{RunDPA}} and \code{\link{RunDCA}} from \code{pixelatorR}.
#' Currently, \code{RunDAA} only has a method for \code{Seurat} objects.
#'
#' The input object should contain a \code{contrast_column} (character vector or factor)
#' that includes information about the groups to compare. A typical example is a column
#' with sample labels, for instance: "control", "stimulated1", "stimulated2". If the input
#' object is a \code{Seurat} object, the \code{contrast_column} should be available in
#' the \code{meta.data} slot. For those familiar with \code{FindMarkers} from Seurat,
#' \code{contrast_column} is equivalent to the \code{group.by} parameter.
#'
#' The \code{targets} parameter specifies a character vector with the names of the groups
#' to compare \code{reference}. \code{targets} can be a single group name or a vector of
#' group names while \code{reference} can only refer to a single group. Both \code{targets}
#' and \code{reference} should be present in the \code{contrast_column}. These parameters
#' are similar to the \code{ident.1} and \code{ident.2} parameters in \code{FindMarkers}.
#'
#' @section Additional groups:
#' The test is always computed between \code{targets} and \code{reference}, but it is possible
#' to add additional grouping variables with \code{group_vars}. If \code{group_vars} is used,
#' each comparison is split into groups defined by the \code{group_vars}. For instance, if we
#' have annotated cells into cell type populations and saved these annotations in a \code{meta.data}
#' column called "cell_type", we can pass "cell_type" to \code{group_vars="cell_type"} to split
#' tests across each cell type.
#'
#' @section Types of comparisons:
#' Consider a scenario where we have a Seurat object (\code{seurat_object}) with PNA data.
#' \code{seurat_object} contains a \code{meta.data} column called "sampleID" that holds
#' information about what samples the PNA components originated from. This column could have
#' three sample IDs: "control", "stimulated1" and "stimulated2". In addition, we have a column
#' called "cell_type" that holds information about the cell type identity of each PNA component.
#'
#' 1. If we want to compare the "stimulated1" group to the "control" group:
#' \preformatted{
#' daa_markers <- RunDAA(object = seurat_object,
#'                       contrast_column = "sampleID",
#'                       reference = "control",
#'                       targets = "stimulated1")
#' }
#'
#' 2. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group:
#' \preformatted{
#' daa_markers <- RunDAA(object = seurat_object,
#'                       contrast_column = "sampleID",
#'                       reference = "control",
#'                       targets = c("stimulated1", "stimulated2"))
#' }
#'
#' 3. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group, and split
#' the tests by cell type:
#' \preformatted{
#' daa_markers <- RunDAA(object = seurat_object,
#'                      contrast_column = "sampleID",
#'                      reference = "control",
#'                      targets = c("stimulated1", "stimulated2"),
#'                      group_vars = "cell_type")
#' }
#'
#' @concept DA
#' @family DA-methods
#'
#' @param object A Seurat object containing abundance data, such as counts or normalized counts
#' @param contrast_column The name of the meta data column where the group labels are stored.
#' This column must include \code{targets} and \code{reference}.
#' @param targets The names of the target groups. These groups will be compared to the reference group.
#' If the value is set to \code{NULL} (default), all groups available in \code{contrast_column} except
#' \code{reference} will be compared to the \code{reference} group.
#' @param reference The name of the reference group
#' @param group_vars An optional character vector with column names to group the tests by.
#' @param p_adjust_method One of "bonferroni", "holm", "hochberg", "hommel", "BH", "BY" or "fdr".
#' (see \code{?p.adjust} for details). The p values are adjusted across all tests and the replaces
#' the \code{p_val_adj} column generated by \code{FindMarkers}.
#' @param verbose Print messages
#' @param ... Parameters passed to \code{FindMarkers}
#'
#' @rdname RunDAA
#'
#' @return A \code{tbl_df} object with test results
#'
#' @export
#'
RunDAA <- function(
  object,
  ...
) {
  UseMethod(generic = "RunDAA", object = object)
}


#' Differential analysis (polarity)
#'
#' Runs differential analysis on polarity scores generated with the
#' \code{Pixelator} data processing pipeline.
#'
#' If you are working with a \code{Seurat} object created with pixelatorR that contains
#' a \code{\link{CellGraphAssay}}, the polarity scores are accessed directly from
#' the \code{\link{CellGraphAssay}} (see \code{\link{PolarizationScores}}).
#'
#' The input object should contain a \code{contrast_column} (character vector or factor)
#' that includes information about the groups to compare. A typical example is a column
#' with sample labels, for instance: "control", "stimulated1", "stimulated2". If the input
#' object is a \code{Seurat} object, the \code{contrast_column} should be available in
#' the \code{meta.data} slot. For those familiar with \code{FindMarkers} from Seurat,
#' \code{contrast_column} is equivalent to the \code{group.by} parameter.
#'
#' The \code{targets} parameter specifies a character vector with the names of the groups
#' to compare \code{reference}. \code{targets} can be a single group name or a vector of
#' group names while \code{reference} can only refer to a single group. Both \code{targets}
#' and \code{reference} should be present in the \code{contrast_column}. These parameters
#' are similar to the \code{ident.1} and \code{ident.2} parameters in \code{FindMarkers}.
#'
#' @section Additional groups:
#' The test is always computed between \code{targets} and \code{reference}, but it is possible
#' to add additional grouping variables with \code{group_vars}. If \code{group_vars} is used,
#' each comparison is split into groups defined by the \code{group_vars}. For instance, if we
#' have annotated cells into cell type populations and saved these annotations in a \code{meta.data}
#' column called "cell_type", we can pass "cell_type" to \code{group_vars="cell_type"} to split
#' tests across each cell type.
#'
#' @section Types of comparisons:
#' Consider a scenario where we have a Seurat object (\code{seurat_object}) with PNA data.
#' \code{seurat_object} contains a \code{meta.data} column called "sampleID" that holds
#' information about what samples the PNA components originated from. This column could have
#' three sample IDs: "control", "stimulated1" and "stimulated2". In addition, we have a column
#' called "cell_type" that holds information about the cell type identity of each PNA component.
#'
#' 1. If we want to compare the "stimulated1" group to the "control" group:
#' \preformatted{
#' dpa_markers <- RunDPA(object = seurat_object,
#'                       contrast_column = "sampleID",
#'                       reference = "control",
#'                       targets = "stimulated1")
#' }
#'
#' 2. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group:
#' \preformatted{
#' dpa_markers <- RunDPA(object = seurat_object,
#'                       contrast_column = "sampleID",
#'                       reference = "control",
#'                       targets = c("stimulated1", "stimulated2"))
#' }
#'
#' 3. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group, and split
#' the tests by cell type:
#' \preformatted{
#' dpa_markers <- RunDPA(object = seurat_object,
#'                      contrast_column = "sampleID",
#'                      reference = "control",
#'                      targets = c("stimulated1", "stimulated2"),
#'                      group_vars = "cell_type")
#' }
#'
#' @section Error handling:
#' If the test fails for a certain comparison, a warning is raised
#' and no results will be returned for that comparison. This can
#' happen if one of the two groups being compared has too few observations.
#' Note that when using parallel processing, these warnings are muted
#' to reduce the overhead of communication between processes.
#'
#' @concept DA
#' @family DA-methods
#'
#' @param object An object containing polarity scores
#' @param contrast_column The name of the column where the group labels are stored.
#' This column must include \code{target} and \code{reference}.
#' @param targets The names of the target groups. These groups will be compared to the reference group.
#' If the value is set to \code{NULL} (default), all groups available in \code{contrast_column} except
#' \code{reference} will be compared to the \code{reference} group.
#' @param reference The name of the reference group
#' @param group_vars An optional character vector with column names to group the tests by.
#' @param polarity_metric The polarity metric to use. Any numeric data column in the polarity score table
#' can be selected. The default is "morans_z".
#' @param min_cells_per_group Minimum number of observations allowed in a group. Target groups with less
#' observations than \code{min_cells_per_group} will be skipped.
#' @param alternative One of 'two.sided', 'less' or 'greater' (see \code{?wilcox.test} for details)
#' @param conf_int Should confidence intervals be computed? (see \code{?wilcox.test} for details)
#' @param p_adjust_method One of "bonferroni", "holm", "hochberg", "hommel", "BH", "BY" or "fdr".
#' (see \code{?p.adjust} for details)
#' @param verbose Print messages
#' @param ... Not yet implemented
#'
#' @rdname RunDPA
#'
#' @return A \code{tbl_df} object with test results
#'
#' @export
#'
RunDPA <- function(
  object,
  ...
) {
  UseMethod(generic = "RunDPA", object = object)
}


#' Differential analysis (colocalization)
#'
#' Runs differential analysis on colocalization scores generated with the
#' \code{Pixelator} data processing pipeline.
#'
#' If you are working with a \code{Seurat} object created with pixelatorR that contains
#' a \code{\link{CellGraphAssay}}, the colocalization scores are accessed directly from
#' the \code{\link{CellGraphAssay}} (see \code{\link{ColocalizationScores}}).
#'
#' The input object should contain a \code{contrast_column} (character vector or factor)
#' that includes information about the groups to compare. A typical example is a column
#' with sample labels, for instance: "control", "stimulated1", "stimulated2". If the input
#' object is a \code{Seurat} object, the \code{contrast_column} should be available in
#' the \code{meta.data} slot. For those familiar with \code{FindMarkers} from Seurat,
#' \code{contrast_column} is equivalent to the \code{group.by} parameter.
#'
#' The \code{targets} parameter specifies a character vector with the names of the groups
#' to compare \code{reference}. \code{targets} can be a single group name or a vector of
#' group names while \code{reference} can only refer to a single group. Both \code{targets}
#' and \code{reference} should be present in the \code{contrast_column}. These parameters
#' are similar to the \code{ident.1} and \code{ident.2} parameters in \code{FindMarkers}.
#'
#' @section Additional groups:
#' The test is always computed between \code{targets} and \code{reference}, but it is possible
#' to add additional grouping variables with \code{group_vars}. If \code{group_vars} is used,
#' each comparison is split into groups defined by the \code{group_vars}. For instance, if we
#' have annotated cells into cell type populations and saved these annotations in a \code{meta.data}
#' column called "cell_type", we can pass "cell_type" to \code{group_vars="cell_type"} to split
#' tests across each cell type.
#'
#' @section Types of comparisons:
#' Consider a scenario where we have a Seurat object (\code{seurat_object}) with PNA data.
#' \code{seurat_object} contains a \code{meta.data} column called "sampleID" that holds
#' information about what samples the PNA components originated from. This column could have
#' three sample IDs: "control", "stimulated1" and "stimulated2". In addition, we have a column
#' called "cell_type" that holds information about the cell type identity of each PNA component.
#'
#' 1. If we want to compare the "stimulated1" group to the "control" group:
#' \preformatted{
#' dca_markers <- RunDCA(object = seurat_object,
#'                       contrast_column = "sampleID",
#'                       reference = "control",
#'                       targets = "stimulated1")
#' }
#'
#' 2. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group:
#' \preformatted{
#' dca_markers <- RunDCA(object = seurat_object,
#'                       contrast_column = "sampleID",
#'                       reference = "control",
#'                       targets = c("stimulated1", "stimulated2"))
#' }
#'
#' 3. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group, and split
#' the tests by cell type:
#' \preformatted{
#' dca_markers <- RunDCA(object = seurat_object,
#'                      contrast_column = "sampleID",
#'                      reference = "control",
#'                      targets = c("stimulated1", "stimulated2"),
#'                      group_vars = "cell_type")
#' }
#'
#' @section Error handling:
#' If the test fails for a certain comparison, a warning is raised
#' and no results will be returned for that comparison. This can
#' happen if one of the two groups being compared has too few observations.
#' Note that when using parallel processing, these warnings are muted
#' to reduce the overhead of communication between processes.
#'
#' @concept DA
#' @family DA-methods
#'
#' @param object An object containing colocalization scores
#' @param contrast_column The name of the column where the group labels are stored.
#' This column must include \code{target} and \code{reference}.
#' @param targets The names of the target groups. These groups will be compared to the reference group.
#' If the value is set to \code{NULL} (default), all groups available in \code{contrast_column} except
#' \code{reference} will be compared to the \code{reference} group.
#' @param reference The name of the reference group
#' @param group_vars An optional character vector with column names to group the tests by.
#' @param coloc_metric The colocalization metric to use. Any numeric data column in the colocalization score table
#' can be selected. The default is "pearson_z".
#' @param min_cells_per_group Minimum number of observations allowed in a group. Target groups with less
#' observations than \code{min_cells_per_group} will be skipped.
#' @param alternative One of 'two.sided', 'less' or 'greater' (see \code{?wilcox.test} for details)
#' @param conf_int Should confidence intervals be computed? (see \code{?wilcox.test} for details)
#' @param p_adjust_method One of "bonferroni", "holm", "hochberg", "hommel", "BH", "BY" or "fdr".
#' (see \code{?p.adjust} for details)
#' @param verbose Print messages
#' @param ... Not yet implemented
#'
#' @rdname RunDCA
#'
#' @return A \code{tbl_df} object with test results
#'
#' @export
#'
RunDCA <- function(
  object,
  ...
) {
  UseMethod(generic = "RunDCA", object = object)
}


#' Convert polarization score table to an Assay or Assay5
#'
#' @section Behavior:
#'
#' Takes an object with polarization scores in long format and returns an
#' object with polarization scores in a wide format. The polarization score
#' table includes Moran's I and Z scores along with p-values for each marker
#' and component.
#'
#' The wide format is an array-like object with dimensions markers x components,
#' where each cell is filled with a polarization score. Scores that are missing
#' from the polarization score table are replaced with 0's.
#'
#' Different outputs are returned depending on the input object type:
#'
#' \itemize{
#'    \item{
#'      \code{tibble/data.frame}: returns a matrix with markers in rows and components
#'      in columns
#'    }
#'    \item{
#'      \code{CelGraphAssay}: returns an Assay with markers in rows and
#'      components in columns
#'    }
#'    \item{
#'      \code{Seurat} object: returns the Seurat object with a new Assay
#'      with markers in rows and components in columns
#'    }
#' }
#'
#' As many functions provided in Seurat works on \code{Assay} objects, it is
#' sometimes convenient to make this conversion. For instance, if we want to
#' compute a UMAP on the polarization scores with \code{RunUMAP}, we need the
#' values to be formatted in an \code{Assay}. This also makes it possible
#' to use various visualization functions such as \code{VlnPlot} or \code{FeaturePlor}
#' to show the distribution of polarization scores.
#'
#' @param object An object with polarization scores
#' @param values_from What column to pick polarization scores from. Either
#' "morans_i" or "morans_z"
#' @param ... Not yet implemented
#'
#' @rdname PolarizationScoresToAssay
#' @family Spatial metrics conversion methods
#'
#' @export
#'
PolarizationScoresToAssay <- function(
  object,
  ...
) {
  UseMethod(generic = "PolarizationScoresToAssay", object = object)
}


#' Convert colocalization score table to an Assay or Assay5
#'
#' @section Behavior:
#'
#' Takes an object with colocalization scores in long format and returns an
#' object with colocalization scores in a wide format. The colocalization score
#' table includes various colocalization scores along with p-values for each pair
#' markers and component.
#'
#' The wide format is an array-like object with dimensions (markers_1 * marker_2) x components,
#' where each cell is filled with a polarization score. Scores that are missing
#' from the colocalization score table are replaced with 0's.
#'
#' Different outputs are returned depending on the input object type:
#'
#' \itemize{
#'    \item{
#'      \code{tibble/data.frame}: returns a matrix with marker pairs in rows and components
#'      in columns
#'    }
#'    \item{
#'      \code{CelGraphAssay}: returns an Assay with marker pairs in rows and
#'      components in columns
#'    }
#'    \item{
#'      \code{Seurat} object: returns the Seurat object with a new Assay
#'      with marker pairs in rows and components in columns
#'    }
#' }
#'
#' As many functions provided in Seurat works on \code{Assay} objects, it is
#' sometimes convenient to make this conversion. For instance, if we want to
#' compute a UMAP on the colocalization scores with \code{RunUMAP}, we need the
#' values to be formatted in an \code{Assay}. This also makes it possible
#' to use various visualization functions such as \code{VlnPlot} or \code{FeaturePlor}
#' to show the distribution of colocalization scores.
#'
#' @param object An object with colocalization scores
#' @param values_from What column to pick colocalization scores from. One of
#' "pearson" or "pearson_z"
#' @param ... Not yet implemented
#'
#' @rdname ColocalizationScoresToAssay
#' @family Spatial metrics conversion methods
#'
#' @export
#'
ColocalizationScoresToAssay <- function(
  object,
  ...
) {
  UseMethod(generic = "ColocalizationScoresToAssay", object = object)
}

#' PolarizationScores
#'
#' Get and set polarization scores for a \code{\link{CellGraphAssay}},
#' \code{\link{CellGraphAssay5}} or a \code{Seurat} object
#'
#' @param object An object with polarization scores
#' @param ... Not implemented
#'
#' @rdname PolarizationScores
#' @family spatial metrics
#'
#' @return \code{PolarizationScores}: Polarization scores
#'
#' @export
#'
PolarizationScores <- function(
  object,
  ...
) {
  UseMethod(generic = "PolarizationScores", object = object)
}


#' @param value A \code{tbl_df} with polarization scores
#'
#' @rdname PolarizationScores
#'
#' @return \code{PolarizationScores<-}: An object with polarization scores
#' updated
#'
#' @export
#'
"PolarizationScores<-" <- function(
  object,
  ...,
  value
) {
  UseMethod(generic = "PolarizationScores<-", object = object)
}


#' ColocalizationScores
#'
#' Get and set colocalization scores for a \code{\link{CellGraphAssay}},
#' \code{\link{CellGraphAssay5}} or a \code{Seurat} object
#'
#' @param object An object with polarization scores
#' @param ... Not implemented
#'
#' @rdname ColocalizationScores
#' @family spatial metrics
#'
#' @return \code{ColocalizationScores}: Colocalization scores
#'
#' @export
#'
ColocalizationScores <- function(
  object,
  ...
) {
  UseMethod(generic = "ColocalizationScores", object = object)
}


#' @param value A \code{tbl_df} with colocalization scores
#'
#' @rdname ColocalizationScores
#'
#' @return \code{ColocalizationScores<-}: An object with colocalization scores
#' updated
#'
#' @export
#'
"ColocalizationScores<-" <- function(
  object,
  ...,
  value
) {
  UseMethod(generic = "ColocalizationScores<-", object = object)
}


#' FS map
#'
#' Get and set \code{fs_map} tibble for a \code{\link{CellGraphAssay}},
#' \code{\link{CellGraphAssay5}} or a \code{Seurat} object
#'
#' @param object An object containing arrow data
#' @param ... Not implemented
#'
#' @rdname FSMap
#'
#' @seealso [CellGraphs()] for getting/setting \code{\link{CellGraph}} lists
#' and [PolarizationScores()],[ColocalizationScores()] for getting/setting
#' spatial metrics
#'
#' @return \code{FSMap}: An \code{fs_map} tibble
#'
#' @export
#'
FSMap <- function(
  object,
  ...
) {
  UseMethod(generic = "FSMap", object = object)
}


#' @param value A \code{tbl_df}
#'
#' @rdname FSMap
#'
#' @return \code{FSMap<-}: An object with an updated \code{fs_map} tibble
#'
#' @export
#'
"FSMap<-" <- function(
  object,
  ...,
  value
) {
  UseMethod(generic = "FSMap<-", object = object)
}

#' Normalize MPX or PNA data
#'
#' Normalizes MPX or PNA data using the specified method. The normalization method can be one of "dsb" or "CLR".
#'
#' CLR can be used to normalize MPX or PNA data using the centered log-ratio transformation in which
#' the assumption is that the geometric mean of the marker abundance is constant across cells
#' (e.g cell lines). This assumption might not hold for data sets from samples from different
#' sources or having a variable cell type composition. In addition, CLR does not take the noise
#' from unspecific binding of antibodies into account.
#'
#' For these reasons, the dsb normalization method can be a useful alternative in mixed-population
#' data sets. dsb normalizes marker counts based on their abundance in a negative population across
#' all cells and regresses out a per-cell noise component based on isotype controls and non-specific
#' marker abundance.
#'
#' @references Mulè, M.P., Martins, A.J. & Tsang, J.S. Normalizing and denoising protein expression
#' data from droplet-based single cell profiling. Nat Commun 13, 2099 (2022).
#' \url{https://doi.org/10.1038/s41467-022-29356-8}
#'
#' @param object An object.
#' @param method The normalization method to use. Can be "dsb" or "clr".
#' @param isotype_controls A vector of isotype controls to use for normalization.
#' @param assay Name of assay to use; defaults to the default assay.
#' @param ... Additional arguments. Currently not used.
#'
#' @rdname Normalize
#'
#' @return An object with normalized MPX or PNA data.
#'
#' @export
#'
Normalize <- function(
  object,
  method = c("dsb", "clr"),
  isotype_controls = c("mIgG1", "mIgG2a", "mIgG2b"),
  assay = NULL,
  ...
) {
  UseMethod(generic = "Normalize", object = object)
}

#' Normalize MPX data
#'
#' @description
#' `r lifecycle::badge("superseded")`
#'
#' This function has been replaced by \code{\link{Normalize}}.
#'
#' @inheritParams Normalize
#'
#' @rdname NormalizeMPX
#'
#' @return An object with normalized MPX data.
#'
#' @export
#'
NormalizeMPX <- function(
  object,
  method = c("dsb", "clr"),
  isotype_controls = c("mIgG1", "mIgG2a", "mIgG2b"),
  assay = NULL,
  ...
) {
  UseMethod(generic = "NormalizeMPX", object = object)
}


#' Restore PXL file paths
#'
#' Updates the PXL file paths in an object with the paths in the specified directory.
#'
#' @details
#' Seurat objects created with \code{pixelatorR} store the MPX/PNA data
#' in a \code{\link{CellGraphAssay}}, \code{\link{CellGraphAssay5}}, \code{\link{PNAAssay}}
#' or \code{\link{PNAAssay5}} object. For some analytic tasks, such as component
#' visualization, you need to load the component graphs in memory with \code{\link{LoadCellGraphs}}.
#'
#' \code{\link{LoadCellGraphs}} reads data from the edgelist(s) stored in the PXL
#' files(s) that the Seurat object was created from (see \code{\link{ReadMPX_Seurat}}
#' and \code{\link{ReadPNA_Seurat}}). This means that the PXL files must be accessible
#' in the \code{\link{CellGraphAssay}}, \code{\link{CellGraphAssay5}}, \code{\link{PNAAssay}}
#' or \code{\link{PNAAssay5}} when you load the component graphs. You can check the PXL file paths
#' with \code{\link{FSMap}}.
#'
#' If the PXL files are moved or copied to a different directory, \code{\link{LoadCellGraphs}}
#' will fail because the PXL file paths are invalid. \code{RestorePaths} can
#' be useful in these situations to update the PXL file paths in the Seurat object.
#' All you need is to provide the path to the directory where the PXL files are located.
#'
#' @section Exported Seurat objects:
#' A typical situation when this function is useful is when you export a Seurat object
#' created with \code{pixelatorR} to an RDS file, and share it with someone else. To ensure
#' that all data is available for the recipient, you also need to share the raw PXL files
#' and make sure that the recipient updates the PXL file paths in the Seurat object with
#' \code{RestorePaths}.
#'
#' For instance, let's assume that we have a Seurat object \code{seurat_obj} created with
#' \code{pixelatorR} and that the PXL files are stored in the directory \code{DATA_DIR}
#' on your local system. You can export the Seurat object to an RDS file with:
#' \preformatted{
#' saveRDS(seurat_obj, file = file.path(DATA_DIR, "seurat_obj.rds"))
#' }
#' The content of DATA_DIR might look like this:
#' \preformatted{
#' DATA_DIR
#' ├── seurat_obj.rds
#' └── Sample01_pbmc.analysis.pxl
#' }
#' Now you can share the entire \code{DATA_DIR} folder with someone else. When the recipient
#' loads the RDS file in R, the PXL file paths in the Seurat object need to be updated,
#' because recipients \code{DATA_DIR} will be different from yours. Assuming that the recipient
#' has stored the PXL file and the RDS object in the directory \code{RECIPIENT_DATA_DIR},
#' the recipient can update the PXL file paths with:
#' \preformatted{
#' seurat_obj <- readRDS(file = file.path(RECIPIENT_DATA_DIR, "seurat_obj.rds"))
#' seurat_obj <- RestorePaths(seurat_obj, pxl_files_dir = RECIPIENT_DATA_DIR)
#' }
#'
#' @param object An object
#'
#' @rdname RestorePaths
#'
#' @return An object with updated PXL file paths
#'
#' @export
#'
RestorePaths <- function(
  object,
  ...
) {
  UseMethod(generic = "RestorePaths", object = object)
}

#' Differential analysis of proximity scores
#'
#' Runs differential analysis (Running Wilcoxon rank-sum test) on proximity scores calculated
#' from Proximity Network Assay (PNA) data generated with the \code{Pixelator} data processing
#' pipeline.
#'
#' If you are working with a \code{Seurat} object created with pixelatorR, the proximity scores
#' can be accessed with \code{\link{ProximityScores}}.
#'
#' The input object should contain a \code{contrast_column} (character vector or factor)
#' that includes information about the groups to compare. A typical example is a column
#' with sample labels, for instance: "control", "stimulated1", "stimulated2". If the input
#' object is a \code{Seurat} object, the \code{contrast_column} should be available in
#' the \code{meta.data} slot. For those familiar with \code{FindMarkers} from Seurat,
#' \code{contrast_column} is comparable to the \code{group.by} parameter.
#'
#' The \code{targets} parameter specifies a character vector with the names of the groups
#' to compare \code{reference}. \code{targets} can be a single group name or a vector of
#' group names while \code{reference} can only refer to a single group. Both \code{targets}
#' and \code{reference} should be present in the \code{contrast_column}. These parameters
#' are similar to the \code{ident.1} and \code{ident.2} parameters in \code{FindMarkers}.
#'
#' To compare every level of a single grouping column against all other levels,
#' use \code{\link{FindAllProximityMarkers}}.
#'
#' @section Additional groups:
#' The tests are always computed between \code{targets} and \code{reference}, but it is possible
#' to add additional grouping variables with \code{group_vars}. If \code{group_vars} is used,
#' each comparison is split into groups defined by the \code{group_vars}. For instance, if we
#' have annotated cells into cell type populations and saved these annotations in a \code{meta.data}
#' column called "cell_type", we can pass "cell_type" to \code{group_vars="cell_type"} to split
#' tests across each cell type.
#'
#' @section Types of comparisons:
#' Consider a scenario where we have a Seurat object (\code{seurat_object}) with Proximity Network Assay
#' (PNA) data. \code{seurat_object} contains a \code{meta.data} column called "sampleID"
#' that holds information about what samples the components originated from. This column could have
#' three sample IDs: "control", "stimulated1" and "stimulated2". In addition, we have a column
#' called "cell_type" that holds information about the cell type identity of each component.
#'
#' 1. If we want to compare the "stimulated1" group to the "control" group:
#' \preformatted{
#' dp_markers <- DifferentialProximityAnalysis(
#'    object = seurat_object,
#'    contrast_column = "sampleID",
#'    reference = "control",
#'    targets = "stimulated1"
#' )
#' }
#'
#' 2. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group:
#' \preformatted{
#' dp_markers <- DifferentialProximityAnalysis(
#'   object = seurat_object,
#'   contrast_column = "sampleID",
#'   reference = "control",
#'   targets = c("stimulated1", "stimulated2")
#' )
#' }
#'
#' 3. If we want to compare the "stimulated1" and "stimulated2" groups to the "control" group
#' within each cell type:
#' \preformatted{
#' dp_markers <- DifferentialProximityAnalysis(
#'    object = seurat_object,
#'    contrast_column = "sampleID",
#'    reference = "control",
#'    targets = c("stimulated1", "stimulated2"),
#'    group_vars = "cell_type"
#' )
#' }
#'
#' @section Method details:
#' By default, the function uses `FindMarkers` under the hood to compute the tests (`method = "Seurat"`).
#' The proximity scores are stored in long format in a table (either as a table in the Seurat object or
#' in the associated PXL file). The function reshapes the table to wide format and uses `FindMarkers` to
#' compute the tests.
#'
#' Note that missing observations in the proximity score table are replaced with 0's when reshaping to
#' wide format. This means that if a marker pair is not present in a component, it will be treated as
#' having a proximity score of 0 for that component. With this strategy, we cannot distinguish between
#' a marker pair that is truly absent in a component and a marker pair that is present but has a proximity
#' score of 0. Marker pairs rarely have a proximity score of 0, except for extremely low abundant pairs
#' which are usually filtered out in the pre-processing steps.
#'
#' With the deprecated "legacy" method (and the deprecated
#' \code{DifferentialProximityAnalysis.data.frame} path), the missing observations
#' are ignored and the tests are computed only on the marker pairs that are
#' present in both groups. This strategy has two important limitations: 1) it
#' tends to focus the results on subsets of cells which are not necessarily
#' representative of the entire population of interest, and 2) if one of the two
#' conditions (target or reference) has no observations for a pair, that
#' comparison will be skipped.
#'
#' @concept DA
#' @family DA-methods
#'
#' @param object An object containing PNA proximity scores
#' @param contrast_column The name of the column where the group labels are stored.
#' This column must include \code{target} and \code{reference}.
#' @param targets The names of the target groups. These groups will be compared to the reference group.
#' If the value is set to \code{NULL} (default), all groups available in \code{contrast_column} except
#' \code{reference} will be compared to the \code{reference} group.
#' @param reference The name of the reference group
#' @param group_vars An optional character vector with column names to group the tests by.
#' @param proximity_metric The proximity metric to use. Any numeric data column in the proximity score table
#' can be selected. The default is "pearson_z".
#' @param metric_type One of "all", "self" or "cross". If "all", all pairwise comparisons are considered.
#' If "self", only protein pairs of the same type are considered. If "cross", protein pairs of different
#' type are considered.
#' @param backend One of "dplyr" or "data.table". The latter requires the \code{dtplyr} package to be installed.
#' @param min_cells_per_group Minimum number of cells required per group. Target groups with less
#' observations than \code{min_cells_per_group} will be skipped.
#' @param p_adjust_method One of "bonferroni", "holm", "hochberg", "hommel", "BH", "BY" or "fdr".
#' (see \code{?p.adjust} for details)
#' @param verbose Print messages
#' @param ... Not yet implemented
#'
#' @rdname DifferentialProximityAnalysis
#'
#' @return A \code{tbl_df} object with test results
#'
#' @export
#'
DifferentialProximityAnalysis <- function(
  object,
  ...
) {
  UseMethod(generic = "DifferentialProximityAnalysis", object = object)
}

#' Find all proximity markers
#'
#' Identifies proximity marker pairs that differ between each group and the
#' cells in every other group. This is the proximity-score equivalent of
#' \code{FindAllMarkers} in Seurat.
#'
#' \code{group_by} must be a single column, for example \code{"seurat_clusters"}
#' or \code{"cell_type"}. For each level of that column, the level is compared
#' to the remaining levels pooled into one reference group. Each comparison is
#' delegated to \code{\link{DifferentialProximityAnalysis}}. With clusters
#' \code{0}, \code{1}, and \code{2}, the comparisons are \code{0} versus the
#' pool of \code{1} and \code{2}, \code{1} versus the pool of \code{0} and
#' \code{2}, and \code{2} versus the pool of \code{0} and \code{1}.
#'
#' The level being tested is stored in \code{target}. The pooled remainder is
#' stored in \code{reference} and is labeled \code{"rest"}, unless that label
#' is already a level of \code{group_by}. A positive \code{diff_median} means
#' the proximity metric is higher in \code{target} than in the pooled
#' remainder. Set \code{only_pos = TRUE} to test only those pairs. Factor
#' levels set the comparison order. Character labels are tested in order of
#' first appearance. P-values are adjusted separately within each comparison,
#' across the pairs that were tested.
#'
#' Proximity scores are pivoted once with \code{\link{ProximityScoresToAssay}}.
#' Each comparison then calls the matrix method of
#' \code{\link{DifferentialProximityAnalysis}} on that same matrix. Missing
#' scores are treated as 0.
#'
#' A \code{Seurat} object created with \code{load_proximity_scores = FALSE}
#' does not store proximity scores. Pass \code{lazy = TRUE} to fetch them
#' with \code{\link{ProximityScores}(object, lazy = TRUE)}.
#'
#' @concept DA
#' @family DA-methods
#'
#' @param object An object containing PNA proximity scores.
#' @param group_by Name of a single column of group labels. The column must be
#' a character vector or a factor with at least two levels.
#' @param idents Optional levels of \code{group_by} to test. Numeric and factor
#' values are coerced to character. When \code{NULL} (default), every level is
#' tested against the others.
#' @param min_cells_per_group Minimum number of cells required in both the
#' level being tested and the pooled remainder. Comparisons that do not meet
#' this threshold are skipped. The default is 10.
#' @param diff_threshold Minimum absolute difference in the proximity metric
#' required to test a marker pair. The default is 0.01. When \code{only_pos}
#' is \code{TRUE}, the difference must also be positive.
#' @param min_pct Minimum fraction of cells in either group with a non-zero
#' score. The default is 0.
#' @param min_diff_pct Minimum difference in the fraction of cells with a
#' non-zero score. The default is \code{-Inf}.
#' @param only_pos If \code{TRUE}, test only marker pairs whose median is
#' higher in the level being tested than in the pooled remainder. The default
#' is \code{FALSE}.
#' @param proximity_metric The proximity metric to use. Any numeric column in
#' the proximity score table can be selected. The default is
#' \code{"log2_ratio"}.
#' @param metric_type One of \code{"all"}, \code{"self"}, or \code{"co"}.
#' \code{"self"} keeps pairs where both markers are the same protein, and
#' \code{"co"} keeps pairs of different proteins.
#' @param p_adjust_method One of \code{"bonferroni"}, \code{"holm"},
#' \code{"hochberg"}, \code{"hommel"}, \code{"BH"}, \code{"BY"}, or \code{"fdr"}
#' (see \code{?p.adjust}). P-values are adjusted within each one-versus-rest
#' comparison.
#' @param verbose Print messages.
#' @param ... Not used. \code{contrast_column}, \code{reference},
#' \code{targets}, \code{group_vars}, and \code{group_data} are set by this
#' function and cannot be supplied. \code{method} and \code{backend} are not
#' used.
#'
#' @return A \code{tbl_df} of test results stacked across comparisons.
#'
#' @rdname FindAllProximityMarkers
#'
#' @export
#'
FindAllProximityMarkers <- function(
  object,
  ...
) {
  UseMethod(generic = "FindAllProximityMarkers", object = object)
}

#' Convert objects to a \code{\link{PNAAssay5}}
#'
#' @param x An object to convert to class \code{\link{PNAAssay5}}
#' @param ... Arguments passed to other methods
#' @rdname as.PNAAssay5
#' @export as.PNAAssay5
as.PNAAssay5 <- function(
  x,
  ...
) {
  UseMethod(generic = "as.PNAAssay5", object = x)
}

#' Convert objects to a \code{\link{PNAAssay}}
#'
#' @param x An object to convert to class \code{\link{PNAAssay}}
#' @param ... Arguments passed to other methods
#' @rdname as.PNAAssay
#' @export as.PNAAssay
as.PNAAssay <- function(
  x,
  ...
) {
  UseMethod(generic = "as.PNAAssay", object = x)
}

#' ProximityScores
#'
#' Get and set proximity scores for a \code{\link{PNAAssay}},
#' \code{\link{PNAAssay5}} or a \code{Seurat} object
#'
#' @param object An object with polarization scores
#' @param ... Not implemented
#'
#' @rdname ProximityScores
#' @family spatial metrics
#'
#' @return \code{ProximityScores}: Proximity scores
#'
#' @export
#'
ProximityScores <- function(
  object,
  ...
) {
  UseMethod(generic = "ProximityScores", object = object)
}

#' @param value A \code{tbl_df} or \code{tbl_lazy} with proximity scores
#'
#' @rdname ProximityScores
#'
#' @return \code{ProximityScores<-}: An object with updated proximity scores
#'
#' @export
#'
"ProximityScores<-" <- function(
  object,
  ...,
  value
) {
  UseMethod(generic = "ProximityScores<-", object = object)
}

#' Convert proximity score table to an Assay or Assay5
#'
#' @section Behavior:
#'
#' Takes an object with PNA proximity scores in long format and returns an
#' object with proximity scores in a wide format. The proximity score
#' table must contain the following columns:
#' - "marker_1": the name of the first marker in the pair
#' - "marker_2": the name of the second marker in the pair
#' - "component": the name of the component
#' - a column with the proximity scores to be used as values in the wide format
#' (defined by the \code{values_from} parameter)
#'
#' The wide format is an array-like object with dimensions pair x components,
#' where pair is defined as the combination of "marker_1" and "marker_2" separated by the `separator`,
#' and where each element in the array is filled with a value for a selected spatial metric.
#'
#' Note that observations that are missing from the proximity score table are replaced with 0's.
#' Proximity scores can also be 0 (no deviation from random expectations), and it will not be possible
#' to distinguish between these two cases in the output.
#'
#' Different outputs are returned depending on the input object type:
#'
#' \itemize{
#'    \item{
#'      \code{tibble/data.frame}: returns a \code{dgCMatrix} with marker pairs in rows
#'      and components in columns. The components are not ordered in any particular way
#'      and should therefore be ordered before placing them in e.g. a Seurat object.
#'    }
#'    \item{
#'      \code{PNAAssay/PNAAssay5}: returns an \code{Assay} or \code{Assay5} with marker
#'      pairs in rows and components in columns. Columns are ordered according to the order
#'      of the components in the \code{PNAAssay/PNAAssay5}.
#'    }
#'    \item{
#'      \code{Seurat} object: returns the \code{Seurat} object with a new \code{Assay}
#'      or \code{Assay5} with marker pairs in rows and components in columns. Columns are
#'      ordered according to the order of the components in the \code{Seurat} object.
#'    }
#' }
#'
#' As many methods provided in Seurat operates on \code{Assay}/\code{Assay5}
#' objects, it can sometimes be convenient to make this conversion if you
#' wish to use these methods on spatial metrics in the proximity score table.
#' For instance, if we want to compute a UMAP on the proximity scores with
#' \code{RunUMAP}, we need the values to be formatted in an \code{Assay}/\code{Assay5}.
#' This also makes it possible to use various visualization functions such as
#' \code{VlnPlot} or \code{FeaturePlot} to show the distribution of proximity scores.
#'
#' @param object An object with proximity scores
#' @param values_from A single string defining what column in the proximity score table
#' to pick values from. Default is "log2_ratio".
#' @param lazy Whether to look for proximity scores in the PXL file instead of the
#' \code{\link[SeuratObject]{Assay}} / \code{\link[SeuratObject]{Assay5}} object.
#' @param separator A character to separate marker names in the row names of the output. Default is ":".
#' Must be a single character and must not appear in any marker name.
#' @param ... Not yet implemented
#'
#' @rdname ProximityScoresToAssay
#' @family Spatial metrics conversion methods
#'
#' @export
#'
ProximityScoresToAssay <- function(
  object,
  ...
) {
  UseMethod(generic = "ProximityScoresToAssay", object = object)
}


#' Load edgelists
#'
#' Get the edgelist(s) from a \code{\link{PNAAssay}}, \code{\link{PNAAssay5}} or
#' a \code{Seurat} object. The edgelist(s) are stored on disk in the PXL files,
#' so the method only works if the paths are set correctly (see \code{?FSMap}).
#'
#' @param object An object with polarization scores
#' @param ... Not implemented
#'
#' @rdname Edgelists
#' @family spatial metrics
#'
#' @return \code{Edgelists}: Edgelist(s)
#'
#' @export
#'
Edgelists <- function(
  object,
  ...
) {
  UseMethod(generic = "Edgelists", object = object)
}


#' @title Predict doublets in a Seurat object
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Predict doublets in a Seurat object by simulating doublets. Doublet detection
#' can be used to identify cell-cell aggregates or technical doublet artefacts in
#' single-cell omics data.
#'
#' Both real and simulated cells are used to perform PCA and a nearest neighbor
#' search is performed to find the number of doublets in the neighborhood of
#' each cell.
#' The expected doublet rate is calculated based on the simulation rate and
#' the number of nearest neighbors. A binomial test is performed to test if
#' the number of doublets in the neighborhood of each cell is significantly
#' different from the expected doublet rate. The algorithm is inspired by the
#' DoubletFinder algorithm by McGinnis et al. (2019).
#'
#' This method of doublet detection assumes that a doublet attains a composite
#' identity of the two cells that form it, i.e. that a doublet constitutes the
#' sum of its parts. This may not always the case, as cell-cell aggregates could
#' have molecular profiles that are different from the two cells that form them.
#' Furthermore, if the two cells that form a doublet are of the same or similar
#' identity, the doublet may not be detected as a doublet. This is a limitation
#' of the method and should be taken into account when interpreting the results.
#'
#'
#' @param object A \code{Seurat} object or a count matrix.
#' @param ref_cells1,ref_cells2 A character vector with cell names or indices
#'                              to use as the first and second reference
#'                              populations. If NULL, all cells are used.
#' @param simulation_rate The rate of doublets to simulate. E.g. 3 means that
#'                        for each real cell, 3 doublets are simulated.
#' @param n_neighbor The number of nearest neighbors to use for the doublet
#'                   prediction. Default is 100.
#' @param npcs The number of principal components to use for PCA. Default is 10.
#' @param p_adjust_method The p-value adjustment method to use. Default is "BH".
#' @param p_threshold The p-value threshold to use. Default is 0.01.
#' @param seed The seed to use for reproducibility.
#' @param iter The number of iterations to use for the doublet simulation. Increasing
#' the number of iterations will increase the robustness of the doublet detection.
#' @param return_trials Whether to return the result from each iteration (TRUE) or
#' an aggregated summary of all iterations.
#' @param assay A character with the name of the assay to use.
#' @param layer A character with the name of the layer to use. Default is "counts".
#' @param verbose Print messages.
#' @param ... Additional arguments. Currently not used.
#'
#' @return A tibble with the following columns:
#'   - \code{trial} Integer or factor indicating the resampling trial. Only returned if
#'   \code{return_trials = TRUE}.
#'   - \code{id} Cell ID.
#'   - \code{doublet_nns} Number of nearest neighbors that are simulated doublets.
#'   - \code{doublet_nn_rate} Proportion of nearest neighbors that are simulated
#'   doublets. Only returned if \code{return_trials = FALSE}.
#'   - \code{doublet_vote} The fraction of iterations where the cell has been classified
#'   as a doublet. Only returned if \code{return_trials = FALSE}.
#'   - \code{doublet_p} Raw p-value for the doublet prediction.
#'   - \code{doublet_p_adj} Adjusted p-value (multiple testing correction) for the
#'   doublet prediction.
#'   - \code{logratio} Log2-ratio of observed simulated doublet neighbors compared to
#'   expectation.
#'   - \code{doublet_prediction} Predicted doublet status (doublet/singlet).
#'
#' @references McGinnis CS, Murrow LM, Gartner ZJ.
#'             DoubletFinder: Doublet Detection in Single-Cell RNA Sequencing Data
#'             Using Artificial Nearest Neighbors. Cell Syst.
#'             2019 Apr 24;8(4):329-337.e4. doi: 10.1016/j.cels.2019.03.003.
#'             Epub 2019 Apr 3. PMID: 30954475; PMCID: PMC6853612.
#'
#' @rdname PredictDoublets
#'
#' @export
#'
PredictDoublets <- function(
  object,
  ...
) {
  UseMethod(generic = "PredictDoublets", object = object)
}


#' @title Filter proximity scores
#'
#' @description
#' At least one of the thresholds must be set. The function will filter out protein
#' pairs that do not meet the specified thresholds.
#'
#' All filters can be used together or separately, but it's  recommended to only use
#' the \code{background_threshold_pct} filter. This filter is applied to the fraction
#' of UMI counts which does not depend on the cell size (total number of molecules).
#'
#' The filters are applied in the following order:
#'
#' 1. Remove protein pairs with a minimum UMI count fraction below \code{background_threshold_pct}
#' 2. Remove protein pairs with a minimum UMI count below \code{background_threshold_count}
#' 3. Remove protein pairs detected in fewer than \code{min_cells_count} cells
#'
#' @param object An \code{tbl_df} or \code{tbl_lazy} object with proximity scores.
#' @param background_threshold_pct The background abundance level given as a fraction
#' total UMI counts. For example, 0.05 means that the background is set at 5% of the
#' total UMI counts for each cell. A protein pair must have at least this fraction
#' for both proteins to be kept in the table.
#' @param background_threshold_count The background abundance level given as a UMI count.
#' For example, 30 means that the background is set at 30 UMI counts. A protein pair
#' must have at least this UMI count for both proteins to be kept in the table. Note that
#' this puts a hard cutoff on the UMI counts, which may not be desired if the cells have
#' very different total UMI counts.
#' @param min_cells_count The minimum number of cells in which a protein pair must be
#' detected to be kept in the table. This is useful to remove protein pairs that are
#' detected in very few cells, which may be due to noise or low expression levels.
#' @param ... Additional arguments. Currently not used.
#'
#' @return A \code{tbl_df} or \code{tbl_lazy} with filtered proximity scores.
#'
#' @rdname FilterProximityScores
#'
#' @export
#'
FilterProximityScores <- function(
  object,
  ...
) {
  UseMethod(generic = "FilterProximityScores", object = object)
}


#' @title Summarize proximity scores
#'
#' @description
#' Computes the median or mean proximity score for each protein pair across all group combinations
#' defined by \code{group_vars}. This is typically useful when profiling a population of interest,
#' where the goal is to compute representative proximity scores for each protein pair within that
#' population.
#'
#' The proximity table typically contains a small fraction of the possible protein pairs for each
#' cell. These missing pairs typically have UMI counts below the detection threshold and their
#' proximity scores can therefore be imputed as 0 (0 observed join counts and 0 expected join
#' counts => no deviation from the expected value). \code{SummarizeProximityScores} pads the
#' proximity score vectors with 0s for the missing pairs to ensure that the summary statistics
#' are computed for the entire population. This behavior can be turned off by setting
#' \code{include_missing_obs = FALSE}.
#'
#' @param object A \code{tbl_df} or \code{tbl_lazy} object with proximity scores.
#' @param proximity_metric The proximity metric(s) to use. One or both of
#' \code{"log2_ratio"} and \code{"join_count_z"}.
#' @param group_vars A character vector with the names of the variables to use for
#' grouping This is typically used is you want to summarize the proximity scores
#' for multiple cell types and/or conditions.
#' @param include_missing_obs Logical indicating whether to include missing observations
#' as 0 when computing the summary statistics.
#' @param summary_stat One of "mean" or "median"
#' @param detailed Logical indicating whether to return lists which can be used to compute
#' custom summary statistics. See examples for details
#' @param check_duplicates Logical indicating whether to scan the lazy table for
#' duplicate \code{(component, marker_1, marker_2)} rows before summarizing.
#' Defaults to \code{!isTRUE(attr(object, "pxl_unique_keys"))}, which skips the
#' scan on validated tables loaded directly from PXL files.
#' @param ... Additional arguments. Currently not used.
#'
#' @return A \code{tbl_df} with summary statistics
#'
#' @rdname SummarizeProximityScores
#'
#' @export
#'
SummarizeProximityScores <- function(
  object,
  ...
) {
  UseMethod(generic = "SummarizeProximityScores", object = object)
}


#' @title Calculate dispersion of components
#' @description
#' Calculate the dispersion of numeric data in a Seurat object or matrix.
#' The dispersion is calculated as a summary statistic of the distribution of
#' values (such as counts) across components. The dispersion can be calculated
#' using the Gini coefficient or the Tau statistic. The Gini and Tau
#' coefficients are measures of inequality in a distribution, ranging from 0
#' to 1, where 0 signifies a perfectly equal distribution and 1 signifies
#' perfectly unequal distribution. In terms of marker counts across different
#' markers for a component, a low dispersion indicates that the marker counts
#' are at similar levels across all markers, while a high dispersion indicates
#' that the marker counts are distributed mostly to one or a few markers. The
#' dispersion can for example be used as a quantitative metric to assess
#' whether a component's counts are dispersed between markers at an expected
#' level. Both a high and low dispersion can indicate that the component is
#' some kind of an artifact, rather than a real cell.
#'
#' @param object A \code{Seurat} object or a count matrix.
#' @param method The method to use for calculating the dispersion. Can be "gini"
#'              or "tau". Default is "gini".
#' @param margin The margin of the object to apply the dispersion calculation on.
#'              1 indicates rows (typically markers), 2 indicates columns (typically cells).
#'              Default is 2. If \code{object} is a \code{Seurat} object and the margin is 2,
#'              a \code{Seurat} object is returned with the dispersion added
#'              as a metadata column.
#' @param assay A character with the name of the assay to use.
#' @param layer A character with the name of the layer to use.
#' @param metadata_name A character with the name of the metadata column to add.
#'                      Default is \code{"dispersion_[method]"}.
#' @param ... Additional arguments. Currently not used.
#'
#' @return A \code{Seurat} object with the dispersion added as a metadata column if \code{margin = 2},
#' otherwise a numeric vector with the dispersion values for each row or column of the input object.
#'
#' @rdname CalculateDispersion
#'
#' @export
#'
CalculateDispersion <- function(
  object,
  ...
) {
  UseMethod(generic = "CalculateDispersion", object = object)
}


#' Compute proximity scores
#'
#' Computes pairwise protein proximity scores for PNA cell graphs. Observed join
#' counts are undirected, combining both edge orientations for heterotypic pairs
#' (\eqn{A \neq B}).
#'
#' Expected join counts and standard deviations are calculated under an
#' edge-level permutation null model, either analytically or by Monte Carlo
#' simulation, and used to derive z-scores, two-sided normal p-values, and
#' \code{log2_ratio} enrichment scores.
#'
#' @section Analytical proximity score:
#' Within a component containing \eqn{E} total edges, let \eqn{e_{1,X}} and
#' \eqn{e_{2,Y}} denote the number of edges incident to marker \eqn{X} on the
#' \code{umi1} side and marker \eqn{Y} on the \code{umi2} side, respectively.
#' Under independent random permutation of \code{umi1}-side and \code{umi2}-side
#' marker labels across the \eqn{E} edges, the ordered count \eqn{N_{XY}} has:
#' \deqn{
#' \mathbb{E}[N_{XY}] = E p_X q_Y, \qquad
#' \mathrm{Var}[N_{XY}] = E p_X q_Y + E(E - 1) a_X b_Y - (E p_X q_Y)^2
#' }
#' where \eqn{p_X = e_{1,X} / E}, \eqn{q_Y = e_{2,Y} / E},
#' \eqn{a_X = e_{1,X}(e_{1,X} - 1) / (E(E - 1))}, and
#' \eqn{b_Y = e_{2,Y}(e_{2,Y} - 1) / (E(E - 1))}.
#'
#' For undirected marker pairs \eqn{(A, B)} with \eqn{A \le B}:
#' - Homotypic (\eqn{A = B}): \eqn{\mu = \mathbb{E}[N_{AA}]} and
#'   \eqn{\sigma^2 = \mathrm{Var}[N_{AA}]}.
#' - Heterotypic (\eqn{A < B}): \eqn{\mu = \mathbb{E}[N_{AB}] + \mathbb{E}[N_{BA}]}
#'   and \eqn{\sigma^2 = \mathrm{Var}[N_{AB}] + \mathrm{Var}[N_{BA}] + 2\,\mathrm{Cov}[N_{AB}, N_{BA}]},
#'   with \eqn{\mathrm{Cov}[N_{AB}, N_{BA}] = \frac{e_{1,A} e_{1,B} e_{2,A} e_{2,B}}{E(E - 1)}
#'   - \mathbb{E}[N_{AB}]\mathbb{E}[N_{BA}]}.
#'
#' Note that all edges in the component are retained when computing total edge
#' counts and marker edge frequencies so that \code{min_marker_count} and
#' \code{markers} only filter the returned output pairs without biasing the null
#' distribution.
#'
#' @section Permuted proximity score:
#' In \code{mode = "permutation"}, random two-way contingency tables with fixed
#' \code{umi1}-side and \code{umi2}-side marker edge marginals across all \eqn{E}
#' edges are drawn via \code{\link[stats]{r2dtable}}, corresponding to
#' independently permuting edge marker labels across \eqn{E} edges in each
#' iteration. Expected means and standard deviations are estimated from the
#' sample mean and sample standard deviation across \code{iterations} draws.
#'
#' @param object A \code{\link{CellGraph}}, \code{\link{CellGraphList}}, named
#'   \code{list} of \code{CellGraph} objects, \code{PNAAssay}, \code{PNAAssay5},
#'   or \code{Seurat} object containing PNA graph data.
#' @param mode Either \code{"analytical"} or \code{"permutation"}.
#' @param k `r lifecycle::badge("experimental")` The maximum number of steps in the local
#'   neighborhood to consider. Default is \code{1L} (immediate neighbors only).
#' @param markers Optional character vector of marker names to restrict output
#'   pairs to, or \code{NULL} (default) to include all markers passing
#'   \code{min_marker_count}.
#' @param iterations Number of iterations for permutation mode. Default is \code{100L}.
#' @param calc_z_score Logical indicating whether to calculate \code{join_count_z}
#'   and two-sided normal p-value \code{join_count_p} (when \code{k = 1L}).
#'   Default is \code{TRUE}.
#' @param calc_log2_ratio Logical indicating whether to calculate \code{log2_ratio}.
#'   Default is \code{TRUE}.
#' @param min_marker_count Minimum total UMI count (\code{umi1 + umi2}) in a
#'   component required for a marker to be included in output pairs. Defaults to
#'   \code{10L}. Set to \code{0L} or \code{NULL} to include all markers.
#' @param min_std Positive finite numeric floor applied to the standard deviation
#'   denominator when calculating \code{join_count_z}. Defaults to \code{1.0}.
#' @param seed Random seed for reproducibility in permutation mode. Default is \code{123L}.
#' @param ... Additional arguments passed to methods.
#'
#' @return A tibble with the following columns:
#'  - `marker_1`: Name of the first marker (\code{marker_1 <= marker_2} in C locale).
#'  - `marker_2`: Name of the second marker.
#'  - `join_count`: Observed undirected join count.
#'  - `join_count_expected_mean`: Expected join count under the edge-permutation null.
#'  - `join_count_expected_sd`: Expected standard deviation of the join count (only when \code{k = 1L}).
#'  - `join_count_z`: Z-score for the observed join count
#'    (when \code{calc_z_score = TRUE} and \code{k = 1L}).
#'  - `join_count_p`: Two-sided normal p-value for \code{join_count_z}
#'    (when \code{calc_z_score = TRUE} and \code{k = 1L}).
#'  - `log2_ratio`: Log2 ratio \code{log2(max(join_count, 1) / max(join_count_expected_mean, 1))}
#'    (when \code{calc_log2_ratio = TRUE}).
#'  - `component`: Component name (included for multi-graph container methods).
#'
#' @rdname ComputeProximityScores
#'
#' @export
#'
ComputeProximityScores <- function(
  object,
  ...
) {
  UseMethod(generic = "ComputeProximityScores", object = object)
}


#' Validate PXL file paths in an \code{fs_map} table
#'
#' S3 generic used to validate the \code{pxl_file} column of an \code{fs_map}
#' table. The default method checks that each path exists on the local file
#' system.
#'
#' @param fs_map A \code{tbl_df} with columns \code{id_map}, \code{sample},
#'   and \code{pxl_file}.
#' @param call The calling environment for error reporting.
#' @param ... Additional arguments passed to methods.
#'
#' @return \code{NULL}, invisibly.
#'
#' @rdname validate_fs_map_paths
#' @keywords internal
#' @export
#'
validate_fs_map_paths <- function(
  fs_map,
  call = caller_env(),
  ...
) {
  UseMethod(generic = "validate_fs_map_paths", object = fs_map)
}


#' Lazy load a table from one or more PXL sources
#'
#' S3 generic used by \code{\link{ProximityScores}} and
#' \code{\link{Edgelists}} to lazily load tables from the sources referenced
#' in \code{fs_map}.
#'
#' @param fs_map A \code{tbl_df} with information about the PXL sources and
#'   component IDs.
#' @param table_name The name of the table to load, e.g. \code{"proximity"} or
#'   \code{"edgelist"}.
#' @param calc_log2ratio A logical indicating whether to calculate the
#'   log2 ratio proximity score. Only used for the \code{"proximity"} table.
#' @param proteins_keep A character vector of protein names
#'   (\code{marker_1}/\code{marker_2}) to keep in the proximity score table.
#' @param union A logical indicating whether to union the results from
#'   multiple sources into a single table. If \code{FALSE}, a named list of
#'   lazy tables (one per source) is returned.
#' @param call The calling environment for error reporting.
#' @param ... Additional arguments passed to methods.
#'
#' @return A \code{tbl_lazy} table (when \code{union = TRUE}) or a named list
#'   of \code{tbl_lazy} tables (when \code{union = FALSE}).
#'
#' @rdname lazy_load_table
#' @keywords internal
#' @export
#'
lazy_load_table <- function(
  fs_map,
  table_name = "proximity",
  calc_log2ratio = TRUE,
  proteins_keep = NULL,
  union = TRUE,
  call = caller_env(),
  ...
) {
  UseMethod(generic = "lazy_load_table", object = fs_map)
}


#' Join component-level metadata onto a proximity or edgelist table
#'
#' S3 generic used to join a local \code{data.frame} of component-level
#' metadata or marker counts onto an eager or lazy proximity/edgelist table.
#'
#' @param proximity_scores A \code{data.frame} or \code{tbl_lazy} table.
#' @param mdata A local \code{data.frame} containing \code{component} and
#'   metadata columns to join.
#' @param by Join specification passed to \code{\link[dplyr]{left_join}}.
#'   Defaults to \code{"component"}.
#' @param ... Additional arguments passed to methods.
#'
#' @return \code{proximity_scores} with columns from \code{mdata} joined.
#'
#' @rdname join_proximity_metadata
#' @keywords internal
#' @export
#'
join_proximity_metadata <- function(
  proximity_scores,
  mdata,
  by = "component",
  ...
) {
  UseMethod(generic = "join_proximity_metadata", object = proximity_scores)
}


#' Fetch cell graphs from PXL sources
#'
#' S3 generic used by \code{\link{LoadCellGraphs}} on \code{\link{PNAAssay}}
#' and \code{\link{PNAAssay5}} objects to extract \code{\link{CellGraph}}
#' objects for a set of cells from the sources referenced in \code{fs_map}.
#'
#' @param fs_map A \code{tbl_df} with columns \code{id_map}, \code{sample},
#'   and \code{pxl_file}.
#' @param cells_to_load A character vector of current cell IDs to load.
#' @param add_layouts Logical indicating whether to load precomputed layouts.
#' @param verbose Print messages.
#' @param ... Additional arguments passed to methods.
#'
#' @return A named list of \code{\link{CellGraph}} objects keyed by
#'   \code{cells_to_load}.
#'
#' @rdname fetch_cell_graphs
#' @keywords internal
#' @export
#'
fetch_cell_graphs <- function(
  fs_map,
  cells_to_load,
  add_layouts = FALSE,
  verbose = TRUE,
  ...
) {
  UseMethod(generic = "fetch_cell_graphs", object = fs_map)
}
