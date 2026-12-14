#' scPrism: single-cell graphics
#'
#' Explore [sc_demo()] with [cell_map()], [feature_map()], [cell_scatter()],
#' [cluster_key()] and [cell_composition()]. Summarise expression with
#' [expression_summary()], [dot_matrix()] or [expression_heatmap()], and
#' show ordered cells with [expression_tracks()]. For differential expression
#' tables, use [marker_effect_plot()] or [marker_contrast()].
#'
#' Wide cell data frames accept one row per cell. Grouping by `"ident"`
#' uses the first available column among ident, cluster, seurat_clusters,
#' celltype and cell_type. Embedding columns can be named UMAP_1 and UMAP_2
#' or supplied as a pair. Numeric metadata take precedence over gene names.
#'
#' For Seurat, the selected layer must contain all cells and requested genes.
#' Split layers must first be joined, or the object subset to the layer.
#' The default grouping uses active identities. No defaults on the input
#' object are changed.
#'
#' @examples
#' system.file("examples", "gallery.R", package = "scPrism")
"_PACKAGE"
