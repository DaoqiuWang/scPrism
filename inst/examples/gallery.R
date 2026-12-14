# The simulated examples run offline. No files are written by this script.
library(scPrism)
cells <- sc_demo()
markers <- sc_demo("markers")
genes <- c("CD3D", "CD8A", "NKG7", "MS4A1", "LYZ", "PPBP")
panels <- list(
  "CD4 T" = c("CD3D", "IL7R", "LTB"),
  "CD8 T" = c("CD8A", "GZMK", "CCL5"),
  NK = c("NKG7", "GNLY", "KLRD1"),
  B = c("MS4A1", "CD79A", "CD74"),
  Mono = c("LYZ", "S100A8", "FCN1"),
  Platelet = c("PPBP", "PF4", "GP9")
)
pal <- prism_palette(levels(cells$cluster))
figures <- list()

# @effect 9 5.45
figures$effect <- marker_effect_plot(
  markers, group_palette = pal, label_n = 2,
  point_size = 1.1, point_alpha = .68
) + ggplot2::labs(y = "Average log2 fold change")

# @groups 7.6 5.5
figures$groups <- cell_map(
  cells, group_by = "cluster", palette = pal, outline = "density"
)

# @matrix 8.6 5.1
figures$matrix <- dot_matrix(
  cells, panels, cluster_groups = TRUE,
  group_palette = pal, input_scale = "log1p"
)

# @ratio 8.5 4.7
figures$ratio <- cell_composition(
  cells, sample_by = "sample", group_by = "cluster",
  palette = pal, labels = TRUE
)

# @feature 8.6 5.95
figures$feature <- feature_map(
  cells, c("CD3D", "NKG7", "MS4A1", "LYZ"),
  scale_by = "feature", quantile = .99, ncol = 2
)

# @split 8.6 5.9
figures$split <- feature_map(
  cells, c("CD8A", "NKG7"), split_by = "condition",
  scale_by = "shared", quantile = .995
)

# @counts 8.3 4.7
figures$counts <- cell_scatter(
  cells, palette = pal, outline = TRUE,
  id_by = "seurat_clusters", bar_width = .53
)

# @key 8.5 4.75
figures$key <- cluster_key(
  cells, group_by = "cluster", cluster_by = "seurat_clusters",
  plot = cell_map(cells, palette = pal, label = FALSE),
  palette = pal
)

# @heat 8.5 6.3
figures$heat <- expression_heatmap(
  cells, panels, split_by = "condition", input_scale = "log1p",
  group_palette = pal, mark_features = genes
)

# @tracks 9 5.2
figures$tracks <- expression_tracks(
  cells, genes, palette = pal, bins = 60
)

# @cells 9 4.9
figures$cells <- expression_tracks(
  cells, genes, type = "heatmap", bins = 90,
  order_by = "NKG7", limits = c(-1, 2.5)
)

# @contrast 8.6 5.7
figures$contrast <- marker_contrast(
  markers, ncol = 3, label_n = 1, significance_by = "p_adjust"
) + ggplot2::labs(y = "Average log2 fold change")

# @horizontal 8.5 5.1
figures$horizontal <- marker_effect_plot(
  markers, layout = "horizontal", group_palette = pal,
  label = "custom", label_genes = list(NK = "GNLY", B = "MS4A1")
) + ggplot2::labs(y = "Average log2 fold change")

# @polar 6.5 6.4
figures$polar <- marker_effect_plot(
  markers, layout = "polar", show = "significant",
  group_palette = pal, label = "none", point_alpha = .72
)

# @end
# print(figures$matrix)
# ggplot2::ggsave("dot-matrix.pdf", figures$matrix, width = 8.6, height = 5.1)
invisible(figures)
