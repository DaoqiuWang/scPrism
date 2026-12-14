map_cells <- function() {
  data.frame(
    UMAP_1 = c(11, 12, 14, 15, 17, 18),
    UMAP_2 = c(25, 23, 23, 22, 28, 30),
    type = factor(c("B", "B", "T", "B", "B", "B"), levels = c("T", "B")),
    batch = factor(rep(c("a", "b"), each = 3), levels = c("b", "a")),
    id = c(1, 1, 0, 2, 2, 2),
    X = 0:5, Y = 5:0 * 20, Z = 0
  )
}

test_that("cell maps label only present groups, even with positive coordinates", {
  d <- map_cells()
  p <- cell_map(d, "type", "batch", label = TRUE, outline = TRUE, axes = "first")
  build <- ggplot2::ggplot_build(p)
  expect_equal(nrow(build$data[[2]]), nrow(d))
  expect_equal(nrow(build$data[[3]]), 3L)
  expect_equal(as.integer(build$data[[4]]$PANEL), c(1L, 1L))
  expect_true(all(build$data[[4]]$y < min(d$UMAP_2)))
  expect_true(all(build$data[[4]]$x < min(d$UMAP_1)))
  expect_equal(as.character(p$layers[[3]]$data$.group), c("B", "T", "B"))
  expect_equal(length(unique(build$data[[1]]$PANEL)), 2L)
  custom <- cell_map(d, "type", reduction = c("UMAP_2", "UMAP_1"), axes = "full")
  expect_equal(custom$labels$x, "UMAP_2")
})

test_that("highlighting retains all background cells and draws targets last", {
  d <- map_cells()
  p <- cell_map(d, "type", highlight = "T", axes = "none")
  expect_equal(nrow(p$data), nrow(d))
  expect_equal(as.character(p$data$.group[nrow(d)]), "T")
  expect_equal(nrow(p$layers[[2]]$data), 1L)
  expect_error(cell_map(d, "type", highlight = "absent"), "highlight")
})

test_that("clipping preserves raw values, features and shared axes", {
  p <- feature_map(map_cells(), c("Y", "X"), "batch", limits = c(0, 5))
  expect_equal(levels(p$data$.feature), c("Y", "X"))
  expect_equal(max(p$data$.expression), 100)
  expect_equal(max(p$data$.value), 5)
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[1]]), 12)
  expect_equal(nrow(built$layout$layout), 4L)
  expect_equal(nrow(built$data[[2]]), 2L)
  expect_equal(as.integer(built$data[[2]]$PANEL), c(1L, 1L))
})

test_that("per-feature scaling is stable across splits and constant features", {
  d <- map_cells()
  p <- feature_map(d, c("Y", "X", "Z"), "batch", scale_by = "feature", axes = "full")
  z <- p$data
  expect_equal(z$.value[z$.feature == "Y"], (0:5) / 5)
  expect_equal(z$.value[z$.feature == "X"], (0:5) / 5)
  expect_true(all(z$.value[z$.feature == "Z"] == 0))
  clipped <- feature_map(d, "X", quantile = 0.5)
  expect_equal(max(clipped$data$.value), 2.5)
  expect_error(feature_map(d, "X", limits = c(2, 1)), "increase")
  expect_error(feature_map(d, "X", quantile = 1.1), "quantile")
  expect_error(feature_map(d, c("X", "X")), "distinct")
})

test_that("keys preserve multiple IDs per cell type and compose with a map", {
  d <- map_cells()
  key <- cluster_key(d, "type", "id", ncol = 3)
  expect_equal(nrow(key$data), 3)
  expect_equal(key$data$.badge, c("0", "1", "2"))
  expect_equal(key$data$.column, 0:2)
  expect_no_warning(ggplot2::ggplotGrob(key))
  expect_s3_class(cluster_key(d, "type", "id", plot = cell_map(d, "type")), "patchwork")
})

test_that("split views support custom outlines and axis placement", {
  d <- map_cells()
  p <- cell_map(d, "type", split_by = "batch", outline = TRUE,
                outline_color = "black", axes = "first")
  build <- ggplot2::ggplot_build(p)
  expect_equal(nrow(build$layout$layout), 2L)
  expect_equal(unique(build$data[[1]]$colour), "black")
  q <- feature_map(d, c("X", "Y"), split_by = "batch", axes = "first",
                   axis_panel = "a", limits = c(0, 3), palette = c("white", "blue"))
  expect_equal(max(q$data$.value), 3)
  expect_equal(max(q$data$.expression), 100)
  expect_equal(as.integer(ggplot2::ggplot_build(q)$data[[2]]$PANEL), c(2L, 2L))
  expect_s3_class(cluster_key(d, "type", "id", plot = p), "patchwork")
})

test_that("an incomplete row retains every requested feature", {
  p <- feature_map(map_cells(), c("X", "Y", "Z"), nrow = 2, ncol = 2,
                   scale_by = "feature", axes = "first")
  build <- ggplot2::ggplot_build(p)
  expect_equal(nrow(build$layout$layout), 3L)
  expect_equal(nrow(build$data[[2]]), 2L)
  expect_equal(range(p$data$.value), c(0, 1))
})

test_that("density contours support split groups, disconnected modes and small groups", {
  d <- sc_demo(n = 500)
  p <- cell_map(d, split_by = "condition", outline = "density")
  expect_no_warning(ggplot2::ggplotGrob(p))
  expect_identical(nrow(p$data), nrow(d))
  expect_error(cell_map(d, outline = "density", density_mass = 1), "density_mass")
  expect_error(cell_map(d, outline = "other"), "outline")
  expect_no_warning(ggplot2::ggplotGrob(cell_map(map_cells(), "type", outline = "density")))
})
