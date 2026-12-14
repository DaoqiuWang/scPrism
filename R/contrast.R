#' Compare marker effects with detection-rate differences
#'
#' The horizontal coordinate is the difference between the fractions of cells
#' expressing the gene in two populations. It is displayed in percentage
#' points. Each facet has the same scale. By default colour represents a
#' fold-change threshold alone. Set `significance_by` to apply a P-value filter
#' when assigning colour and ranking labels.
#'
#' @inheritParams marker_effect_plot
#' @param detected,reference Column names for the two detection fractions
#'   (numbers between zero and one).
#' @param nrow,ncol Facet layout. Both may be left automatic.
#' @param line_width,line_color Width and colour of the effect thresholds.
#' @param label_palette Optional colour per cell group for labels.
#' @param ... Other options for [ggrepel::geom_text_repel()].
#' @return A ggplot with a `.delta` column expressed as a fraction.
#' @examples
#' marker_contrast(sc_demo("markers"), ncol = 3, label_n = 1)
#' @export
marker_contrast <- function(data, gene = NULL, group = NULL, effect = NULL,
                            detected = "pct.1", reference = "pct.2",
                            p_value = NULL, p_adjust = NULL,
                            effect_cutoff = 0.25, significance_cutoff = 0.05,
                            significance_by = c("none", "p_adjust", "p_value"),
                            label_n = 1, label_genes = NULL, group_order = NULL,
                            nrow = NULL, ncol = NULL, point_size = 1, point_alpha = .65,
                            line_width = .28, line_color = "#96ACBA", label_palette = NULL,
                            base_size = 11, seed = 123, ...) {
  significance_by <- match.arg(significance_by)
  validate_plot_options(effect_cutoff, significance_cutoff, label_n, 0, 0, seed,
                        point_size, point_alpha, NULL, 0, 3)
  d <- normalize_marker_data(data, gene, group, effect, p_value, p_adjust, significance_by)
  d <- classify_markers(d, effect_cutoff, significance_cutoff, significance_by)
  groups <- validate_group_order(d, group_order)
  d$.smv_group <- factor(d$.smv_group, levels = groups)
  if (identical(detected, reference)) stop("Specify two distinct detection columns.")
  for (col in list(detected, reference)) {
    if (!rlang::is_string(col) || !col %in% names(d) || !is.numeric(d[[col]]) ||
        any(!is.finite(d[[col]])) || any(d[[col]] < 0 | d[[col]] > 1))
      stop("Both detection columns must contain finite fractions in [0, 1].", call. = FALSE)
  }
  d$.delta <- d[[detected]] - d[[reference]]
  d <- d[order(d$.smv_significant, abs(d$.smv_effect)), , drop = FALSE]
  labels <- select_marker_labels(d, d, if (is.null(label_genes)) "top" else "custom",
    label_n, "effect", "significant", "both", label_genes, "warn", significance_by)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$.delta, .data$.smv_effect)) +
    ggplot2::geom_vline(xintercept = 0, colour = "#B4C4CE", linewidth = .31) +
    ggplot2::geom_hline(yintercept = unique(c(-1, 1) * effect_cutoff), colour = line_color,
                        linewidth = line_width, linetype = 3) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$.smv_status), shape = 16,
                        alpha = point_alpha %||% .65, size = point_size) +
    ggplot2::scale_colour_manual(name = NULL, values = c(
      down = "#286DA6", not_significant = "#B9C6CE", up = "#C54751"),
      labels = c(down = "Down", not_significant = "Below threshold", up = "Up"),
      guide = ggplot2::guide_legend(override.aes = list(alpha = 1, size = 2.4))) +
    ggplot2::facet_wrap(".smv_group", nrow = nrow, ncol = ncol) +
    ggplot2::scale_x_continuous(labels = scales::label_number(scale = 100),
                               breaks = function(limits) {
                                 z <- scales::breaks_pretty(4)(limits)
                                 z[abs(z) <= 1 & z > limits[1] + .05 * diff(limits) &
                                     z < limits[2] - .05 * diff(limits)]
                               },
                               expand = ggplot2::expansion(mult = .14)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = .16)) +
    ggplot2::labs(x = "Difference in detection (percentage points)", y = "Effect") +
    theme_prism(base_size) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "top")
  if (NROW(labels)) {
    colours <- if (is.null(label_palette)) "#20334B" else
      unname(.sc_palette(groups, label_palette)[as.character(labels$.smv_group)])
    opt <- utils::modifyList(list(data = labels, mapping = ggplot2::aes(label = .data$.smv_gene),
      colour = colours, bg.color = "white", bg.r = .12, size = 3, seed = seed,
      segment.colour = "#829AB0", segment.size = .28, min.segment.length = 0,
      box.padding = .38, point.padding = .2, max.overlaps = Inf), list(...), keep.null = TRUE)
    p <- p + ggplot2::geom_point(data = labels, shape = 21, stroke = .4, size = point_size + .75,
                                fill = "white", colour = colours) +
      do.call(ggrepel::geom_text_repel, opt)
  }
  p
}
