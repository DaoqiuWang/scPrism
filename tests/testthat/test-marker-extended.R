test_that("density displacements do not move effects", {
  m <- sc_demo("markers")
  p <- marker_effect_plot(m, label_n = 0)
  q <- marker_effect_plot(m[rev(seq_len(nrow(m))), ], label_n = 0)
  expect_identical(p$data$.smv_x, q$data$.smv_x)
  expect_identical(p$data$.smv_effect, p$data$avg_log2FC)
  expect_true(all(abs(p$data$.smv_x - p$data$.smv_group_position) <= .4 + 1e-12))
  expect_no_warning(ggplot2::ggplotGrob(marker_effect_plot(m, layout = "polar")))
  expect_no_warning(ggplot2::ggplotGrob(marker_effect_plot(m, group_band = FALSE)))
  m$p_val_adj[5] <- -Inf
  expect_error(marker_effect_plot(m), "between 0 and 1")
})

test_that("threshold boundaries are inclusive and missing P values remain visible", {
  m <- example_markers
  m$avg_log2FC[1] <- -.25
  m$p_val_adj[1] <- .05
  m$p_val_adj[5] <- NA_real_
  p <- marker_effect_plot(m, label_n = 1)
  expect_equal(nrow(p$data), nrow(m))
  expect_true(p$data$.smv_significant[p$data$gene == "gene1"])
  expect_false(p$data$.smv_significant[p$data$gene == "gene5"])
  q <- marker_effect_plot(m, significance_by = "p_value", layout = "horizontal",
                          label = "custom", label_genes = list(T = "gene2"))
  expect_true(q$data$.smv_significant[q$data$gene == "gene5"])
  expect_no_warning(ggplot2::ggplotGrob(q))
})

test_that("detection plots use differences of fractions and support custom labels", {
  m <- sc_demo("markers")
  p <- marker_contrast(m, label_genes = list(NK = "GNLY"))
  expect_equal(p$data$.delta, p$data$pct.1 - p$data$pct.2)
  expect_identical(p$layers[[length(p$layers)]]$data$.smv_gene, "GNLY")
  expect_no_warning(ggplot2::ggplotGrob(marker_contrast(m, label_n = 2)))
  m$pct.1[1] <- 20
  expect_error(marker_contrast(m), "fractions")
})

test_that("zoom preserves rows, and raw P values remain auditable", {
  p <- marker_effect_plot(example_markers, effect_limits = c(-.6, .6))
  expect_identical(nrow(p$data), nrow(example_markers))
  expect_equal(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range, c(-.6, .6))
  expect_identical(p$data$.smv_p_adjust, p$data$p_val_adj)
  expect_identical(p$data$.smv_p_value, p$data$p_val)
})
