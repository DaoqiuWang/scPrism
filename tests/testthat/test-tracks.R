track_cells <- function() {
  data.frame(
    .cell = paste0("c", 1:6),
    cluster = factor(c("B", "T", "B", "NK", "T", "T"), levels = c("T", "NK", "B")),
    id = c(2, 1, 2, 3, 1, 1),
    sample = c("ctrl", "ctrl", "ctrl", "stim", "stim", "stim"),
    A = c(2, 4, 3, 5, 0, 1), B = rep(0, 6),
    UMAP_1 = c(-1, 0, -2, 1, 3, 4), UMAP_2 = c(-4, 0, 1, 3, 0, -1)
  )
}

test_that("tracks retain cell IDs and order cells only within groups", {
  d <- track_cells()
  p <- expression_tracks(d, c("A", "B"), group_order = c("NK", "B", "T"),
                         feature_order = c("B", "A"), order_by = "A")
  expect_equal(levels(p$data$track), c("B", "A"))
  expect_equal(p$data$.cell[1:6], c("c4", "c1", "c3", "c5", "c6", "c2"))
  expect_equal(p$data$value[7:12], c(5, 2, 3, 0, 1, 4))
  expect_silent(ggplot2::ggplot_build(p))
  modules <- data.frame(gene = c("A", "A"), cluster = c("P1", "P2"))
  p <- expression_tracks(d, modules)
  expect_equal(nlevels(p$data$track), 2L)
  expect_equal(p$data$value[1:6], p$data$value[7:12])
})

test_that("heatmap z-scores precede binning and preserve constant features", {
  d <- track_cells()
  p <- expression_tracks(d, c("A", "B"), type = "heatmap", limits = c(-0.5, 1))
  a <- p$data[p$data$feature == "A", ]
  expect_equal(a$value[match(d$.cell, a$.cell)], as.vector(scale(d$A)))
  expect_true(all(p$data$value[p$data$feature == "B"] == 0))
  expect_silent(ggplot2::ggplot_build(p))
  b <- expression_tracks(d, "A", type = "heatmap", bins = 1, widths = "proportional")
  expect_equal(b$data$n_cells, c(3L, 1L, 2L))
  expect_equal(is.na(b$data$.cell), c(TRUE, FALSE, TRUE))
  expect_equal(b$data$width, b$data$n_cells)
  expect_equal(b$data$value, as.numeric(tapply(as.vector(scale(d$A)), d$cluster, mean)))
  expect_silent(ggplot2::ggplot_build(b))
  expect_error(expression_tracks(d, "A", bins = 0), "bins")
  expect_error(expression_tracks(d, "A", type = "heatmap", limits = c(0, 1)), "limits")
  expect_error(expression_tracks(d, "A", group_order = c("T", "NK")), "group_order")
})

test_that("composition preserves absent groups and uses each sample's own total", {
  d <- track_cells()[-1, ]
  p <- cell_composition(d, "sample", sample_order = c("stim", "ctrl"), labels = TRUE)
  expect_equal(as.character(p$data$.sample), rep(c("stim", "ctrl"), each = 3))
  expect_equal(p$data$n, c(2, 1, 0, 1, 0, 1))
  expect_equal(p$data$fraction, c(2/3, 1/3, 0, 1/2, 0, 1/2))
  expect_equal(p$data$upper - p$data$lower, p$data$fraction)
  expect_silent(ggplot2::ggplot_build(p))
  counts <- cell_composition(d, "sample", measure = "count", flow = FALSE)
  expect_equal(counts$data$upper - counts$data$lower, counts$data$n)
  expect_length(counts$layers, 1L)
  one <- cell_composition(d[1, ], "sample")
  expect_equal(one$data$fraction, 1)
  expect_length(one$layers, 1L)
  expect_error(cell_composition(d, "sample", flow_alpha = -0.2), "flow_alpha")
  expect_error(cell_composition(d, "sample", sample_order = "ctrl"), "sample_order")
})

test_that("scatter and bar panel have identical group counts", {
  d <- track_cells()
  p <- cell_scatter(d, id_by = "id")
  expect_s3_class(p, "patchwork")
  expect_equal(p[[2]]$data$n, as.integer(table(p[[1]]$data$.group)))
  expect_silent(ggplot2::ggplot_build(p[[2]]))
  q <- cell_scatter(d, bars = FALSE, id_by = "id", axes = "none")
  expect_false(inherits(q, "patchwork"))
  expect_silent(ggplot2::ggplot_build(q))
  expect_error(cell_scatter(d, id_by = "sample"), "id_by")
})

test_that("cell composition and tracks respect explicit ordering", {
  d <- track_cells()
  ratio <- cell_composition(d, "sample", "cluster", sample_order = c("stim", "ctrl"))
  expect_equal(levels(ratio$data$.sample), c("stim", "ctrl"))
  expect_silent(ggplot2::ggplot_build(ratio))
  heat <- expression_tracks(d, c("A", "B"), type = "heatmap", feature_order = c("B", "A"))
  expect_equal(levels(heat$data$track), c("B", "A"))
  expect_silent(ggplot2::ggplot_build(heat))
})
