test_that("summary averages on the requested scale and reports observed counts", {
  d <- data.frame(cluster = factor(c("B", "B", "A"), levels = c("A", "B", "C")),
                  g = log1p(c(0, 8, 2)), q = 0)
  x <- expression_summary(d, c("g", "q"), input_scale = "log1p")
  expect_equal(as.character(x$group), c("A", "B", "A", "B"))
  expect_equal(x$n, c(1L, 2L, 1L, 2L))
  expect_equal(x$mean, c(2, 4, 0, 0))
  expect_equal(x$pct, c(100, 50, 0, 0))
  expect_equal(x$value, c(-sqrt(.5), sqrt(.5), 0, 0))
  y <- expression_summary(d, "g", group_order = c("B", "A"),
                          threshold = log1p(2), transform = "minmax")
  expect_equal(y$pct, c(50, 0))
  expect_equal(y$value, c(0, 0))
  one <- expression_summary(d[3, ], "g")
  expect_equal(one$value, 0)
  expect_equal(one$mean, log1p(2))
  expect_equal(expression_summary(d, "q", transform = "log1p")$value, c(0, 0))
})

test_that("conditions, punctuation and repeated panel members remain distinct", {
  d <- data.frame(cluster = c("A.B", "A", "A"), condition = c("C", "B.C", "C"),
                  g = c(1, 4, 7), j = c(8, 5, 2))
  m <- data.frame(cluster = c("I", "I", "II"), gene = c("g", "j", "g"))
  x <- expression_summary(d, m, split_by = "condition", transform = "mean")
  expect_equal(nrow(x), 9L)
  expect_equal(x$value, c(1, 7, 4, 8, 2, 5, 1, 7, 4))
  expect_equal(x, expression_summary(d, list(I = c("g", "j"), II = "g"),
                                     split_by = "condition", transform = "mean"))
  expect_error(expression_summary(d, "g", group_order = "A"), "group_order")
  expect_error(expression_summary(d, list("g")), "named list")
  expect_error(expression_summary(d, "g", feature_order = "j"), "feature_order")
  expect_error(dot_matrix(d, "g", color_by = "split"), "split_by")
  expect_error(expression_heatmap(d, "g", limits = c(3, 2)), "limits")
  expect_error(expression_heatmap(d, "g", mark_features = "absent"), "mark_features")
})

test_that("plots retain summaries and draw with trees, split panels and constant genes", {
  d <- data.frame(cluster = rep(c("A", "B", "C"), 2), condition = rep(1:2, each = 3),
                  g = 1:6, j = c(2, 1, 0, 9, 4, 0), k = 0)
  f <- list(One = c("g", "j"), Two = "k")
  p <- dot_matrix(d, f, split_by = "condition", cluster_groups = TRUE,
                  cluster_features = TRUE, limits = c(-.5, 0, .5))
  expect_equal(p$data$value, expression_summary(d, f, split_by = "condition")$value)
  expect_equal(length(unique(p$data$y)), 6L)
  expect_equal(length(unique(p$data$x)), 3L)
  h <- expression_heatmap(d, f, cluster_groups = TRUE, show_features = FALSE,
                          mark_features = "j", cluster_features = TRUE)
  expect_equal(length(unique(h$data$x)), 3L)
  t <- dot_matrix(d, "j", split_by = "condition", color_by = "split", style = "tile")
  z <- dot_matrix(d, "k", annotate = FALSE)
  for (plot in list(p, h, t, z)) {
    expect_true(inherits(plot, "ggplot"))
    expect_silent(ggplot2::ggplotGrob(plot))
  }
})

test_that("matrix views share statistics across styles and preserve panel order", {
  d <- sc_demo(n = 240)
  f <- list(T = c("CD3D", "CD8A"), Mono = "LYZ")
  groups <- rev(levels(d$cluster))
  p <- dot_matrix(d, f, cluster_features = TRUE, transform = "minmax",
                  input_scale = "log1p", group_order = groups)
  h <- expression_heatmap(d, f, group_order = groups, transform = "minmax",
                          input_scale = "log1p", group_palette = prism_palette(groups),
                          show_features = FALSE, mark_features = "LYZ")
  expect_equal(levels(p$data$feature_set), c("T", "Mono"))
  expect_equal(range(p$data$value), c(0, 1))
  expect_equal(levels(h$data$group), groups)
  for (col in c("value", "pct", "mean", "n")) expect_equal(p$data[[col]], h$data[[col]])
  expect_silent(ggplot2::ggplotGrob(p))
  expect_silent(ggplot2::ggplotGrob(h))
})
