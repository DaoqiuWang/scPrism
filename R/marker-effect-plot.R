#' Plot marker effects across cell groups
#'
#' Creates a cluster-wise marker effect plot from a differential expression
#' table. Unlike a classical volcano plot, the x axis represents groups and
#' the y axis represents an effect such as average log2 fold-change.
#'
#' @param data A data frame containing marker results.
#' @param gene,group,effect,p_value,p_adjust Column names. Common Seurat column
#'   names are detected when these are `NULL`.
#' @param effect_cutoff Non-negative absolute effect threshold.
#' @param significance_cutoff P-value threshold in `[0, 1]`.
#' @param p_inclusive Count P values equal to the cutoff as passing.
#' @param significance_by Use adjusted P values, raw P values, or no P-value
#'   criterion.
#' @param show Show all valid markers or significant markers only.
#' @param color_by Color points by status, direction, significance, group, or
#'   continuous effect.
#' @param label Label top markers, custom markers, or no markers.
#' @param label_n Number of labels selected per group and direction.
#' @param label_by Rank automatic labels by absolute effect or significance.
#' @param label_from Candidate population for automatic labels.
#' @param label_direction Directions eligible for automatic labels.
#' @param label_genes Character vector, named list, or data frame with `group`
#'   and `gene` columns.
#' @param missing_labels How missing custom markers are handled.
#' @param group_order Optional complete ordering of observed groups.
#' @param layout Vertical, horizontal or circular layout.
#' @param point_layout Density-shaped deterministic spread, uniform spread or seeded jitter.
#' @param spread_by Spread all points together or separately by direction.
#' @param spread_width,jitter_width Width of point displacement within a group.
#' @param seed Seed for jitter placement and label repulsion.
#' @param point_size Point size.
#' @param point_alpha Point alpha, or `NULL` for an automatic value.
#' @param palette Named point palette. For continuous effect coloring, a vector
#'   of two colors may be supplied.
#' @param group_palette Named group colors, an unnamed color vector, or `NULL`.
#' @param group_background,group_band Draw group regions and a labelled band.
#' @param band_position Place the band outside the data or over the interval
#'   between the effect thresholds. A central band may cover small effects.
#' @param background Colour of the group regions.
#' @param effect_limits Optional length-two visible effect range. Applied with
#'   Cartesian zoom so rows are not removed. When zoomed, group names
#'   use the axis to keep the entire visible range available for points.
#' @param group_label_angle Rotation angle in degrees for cell-group labels.
#' @param group_label_size Text size for cell-group labels.
#' @param base_size Base font size.
#' @param ... Additional arguments passed to [ggrepel::geom_text_repel()].
#'
#' @return A `ggplot` object.
#' @examples
#' marker_effect_plot(sc_demo("markers"), label_n = 1)
#' @export
marker_effect_plot <- function(
    data,
    gene = NULL,
    group = NULL,
    effect = NULL,
    p_value = NULL,
    p_adjust = NULL,
    effect_cutoff = 0.25,
    significance_cutoff = 0.05,
    significance_by = c("p_adjust", "p_value", "none"),
    show = c("all", "significant"),
    color_by = c("status", "direction", "significance", "group", "effect"),
    label = c("top", "custom", "none"),
    label_n = 2,
    label_by = c("effect", "significance"),
    label_from = c("significant", "shown", "all"),
    label_direction = c("both", "up", "down"),
    label_genes = NULL,
    missing_labels = c("warn", "ignore", "error"),
    group_order = NULL,
    layout = c("vertical", "horizontal", "polar"),
    point_layout = c("density", "spread", "jitter"),
    spread_by = c("all", "direction"),
    spread_width = 0.8,
    jitter_width = 0.18,
    seed = 123,
    point_size = 1,
    point_alpha = NULL,
    palette = NULL,
    group_palette = NULL,
    group_background = TRUE,
    group_band = TRUE,
    effect_limits = NULL,
    group_label_angle = 0,
    group_label_size = 3,
    base_size = 11,
    band_position = c("edge", "center"),
    background = "#F2F6F8",
    p_inclusive = TRUE,
    ...) {
  band_position <- match.arg(band_position)
  significance_by <- rlang::arg_match(significance_by)
  show <- rlang::arg_match(show)
  color_by <- rlang::arg_match(color_by)
  label <- rlang::arg_match(label)
  label_by <- rlang::arg_match(label_by)
  label_from <- rlang::arg_match(label_from)
  label_direction <- rlang::arg_match(label_direction)
  missing_labels <- rlang::arg_match(missing_labels)
  layout <- rlang::arg_match(layout)
  point_layout <- rlang::arg_match(point_layout)
  spread_by <- rlang::arg_match(spread_by)
  validate_plot_options(effect_cutoff, significance_cutoff, label_n, spread_width,
    jitter_width, seed, point_size, point_alpha, effect_limits, group_label_angle,
    group_label_size)

  marker_data <- normalize_marker_data(data, gene, group, effect, p_value, p_adjust, significance_by)
  if (!is.logical(p_inclusive) || length(p_inclusive) != 1L || is.na(p_inclusive))
    stop("p_inclusive must be TRUE or FALSE.")
  marker_data <- classify_markers(marker_data, effect_cutoff, significance_cutoff, significance_by, p_inclusive)
  group_order <- validate_group_order(marker_data, group_order)
  marker_data <- compute_point_positions(marker_data, group_order, point_layout, spread_by, spread_width, jitter_width, seed)
  shown_data <- if (show == "significant") marker_data[marker_data$.smv_significant, , drop = FALSE] else marker_data
  if (nrow(shown_data) == 0L) .smv_abort("No markers satisfy the requested display criteria.", "scMarkerViz_empty_plot")

  label_data <- select_marker_labels(marker_data, shown_data, label, label_n, label_by,
    label_from, label_direction, label_genes, missing_labels, significance_by)
  group_colors <- resolve_group_palette(group_order, group_palette)
  group_data <- build_group_layout(shown_data, group_order, group_colors, effect_cutoff)
  point_alpha <- point_alpha %||% automatic_point_alpha(shown_data)
  visible <- effect_limits %||% range(c(-effect_cutoff, effect_cutoff, shown_data$.smv_effect))
  span <- max(diff(visible), 0.1)
  polar <- layout == "polar"
  edge <- band_position == "edge" && !polar
  if (!is.null(effect_limits)) group_band <- FALSE
  if (group_band && edge) {
    half <- if (layout == "horizontal") {
      span * min(.28, .018 + .007 * max(nchar(group_order, type = "width")) * group_label_size / 3)
    } else span * .036
    centre <- visible[1] - span * .097 - half
    group_data$.smv_band_min <- centre - half
    group_data$.smv_band_max <- centre + half
  } else {
    half <- max(effect_cutoff, span * .035)
    group_data$.smv_band_min <- -half
    group_data$.smv_band_max <- half
  }
  group_data$.smv_mid <- (group_data$.smv_band_min + group_data$.smv_band_max) / 2
  gg <- ggplot2::ggplot(shown_data, ggplot2::aes(x = .data$.smv_x, y = .data$.smv_effect))
  if (group_background) {
    zones <- group_data[is.finite(group_data$.smv_ymin), , drop = FALSE]
    gg <- gg + ggplot2::geom_rect(data = zones,
      ggplot2::aes(xmin = .data$.smv_xmin + .055, xmax = .data$.smv_xmax - .055,
                   ymin = pmin(.data$.smv_ymin, 0) - .035 * span,
                   ymax = pmax(.data$.smv_ymax, 0) + .035 * span),
      inherit.aes = FALSE, fill = background, colour = NA)
  }
  if (!group_band || edge) {
    gg <- gg + ggplot2::geom_hline(yintercept = 0, colour = "#91A4B6", linewidth = .32)
    if (effect_cutoff > 0) gg <- gg + ggplot2::geom_hline(
      yintercept = c(-1, 1) * effect_cutoff, colour = "#A5B6C3", linewidth = .27, linetype = 3)
  }
  gg <- add_point_layer(gg, color_by, palette, group_colors, point_size, point_alpha)
  if (group_band) {
    angles <- group_label_angle
    if (polar) {
      angles <- (90 - 360 * (seq_along(group_order) - .5) / length(group_order)) %% 180 - 90
      angles <- angles + group_label_angle
    }
    rgb <- grDevices::col2rgb(group_colors) / 255
    linear <- ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)
    ink <- ifelse(colSums(linear * c(.2126, .7152, .0722)) > .179, "#10151C", "white")
    gg <- gg + ggplot2::geom_rect(data = group_data,
      ggplot2::aes(xmin = .data$.smv_xmin + .024, xmax = .data$.smv_xmax - .024,
                   ymin = .data$.smv_band_min, ymax = .data$.smv_band_max, fill = .data$.smv_group),
      inherit.aes = FALSE, colour = NA) +
      ggplot2::scale_fill_manual(values = group_colors, guide = "none") +
      ggplot2::geom_text(data = group_data,
        ggplot2::aes(x = .data$.smv_group_position, y = .data$.smv_mid, label = .data$.smv_group),
        inherit.aes = FALSE, fontface = "bold", size = group_label_size,
        angle = angles, colour = unname(ink))
  }
  if (nrow(label_data)) {
    if (show == "significant" && label_from != "all")
      label_data <- label_data[label_data$.smv_significant, , drop = FALSE]
    args <- utils::modifyList(list(data = label_data,
      mapping = ggplot2::aes(x = .data$.smv_x, y = .data$.smv_effect, label = .data$.smv_gene),
      inherit.aes = FALSE, size = 3, max.overlaps = Inf, seed = seed,
      colour = "#20334B", segment.colour = "#7A90A2", segment.size = .25,
      min.segment.length = 0, point.padding = .2, box.padding = .31,
      bg.color = "white", bg.r = .1), list(...), keep.null = TRUE)
    if (nrow(label_data)) gg <- gg + do.call(ggrepel::geom_text_repel, args)
  }
  gg <- gg + ggplot2::scale_x_continuous(
      breaks = seq_along(group_order), labels = if (group_band) NULL else group_order,
      limits = c(0.5, length(group_order) + 0.5), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = function(x) {
      b <- scales::breaks_pretty(6)(visible)
      b[b >= visible[1] & b <= visible[2]]
    }, expand = ggplot2::expansion(mult = c(.045, .095))) +
    ggplot2::labs(x = NULL, y = "Effect", color = NULL) +
    theme_prism(base_size) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "top")
  if (layout == "horizontal") {
    gg <- gg + ggplot2::coord_flip(ylim = effect_limits, expand = is.null(effect_limits))
  } else if (polar) {
    if (!is.null(effect_limits)) stop("effect_limits is unavailable in polar layout.")
    gg <- gg + ggplot2::coord_polar(theta = "x") +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank())
  } else if (!is.null(effect_limits)) {
    gg <- gg + ggplot2::coord_cartesian(ylim = effect_limits, expand = FALSE)
  }
  if (!group_band && layout == "vertical") {
    rotation <- if (group_label_angle != 0) group_label_angle else if (max(nchar(group_order)) > 8) 40 else 0
    gg <- gg + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = rotation,
      hjust = if (rotation == 0) .5 else 1))
  }
  gg
}

validate_plot_options <- function(effect_cutoff, significance_cutoff, label_n,
                                  spread_width, jitter_width, seed, point_size,
                                  point_alpha, effect_limits, group_label_angle,
                                  group_label_size) {
  scalar_number <- function(x, nonnegative = TRUE) is.numeric(x) && length(x) == 1L && is.finite(x) && (!nonnegative || x >= 0)
  if (!scalar_number(effect_cutoff)) .smv_abort("`effect_cutoff` must be one finite non-negative number.", "scMarkerViz_invalid_option")
  if (!scalar_number(significance_cutoff) || significance_cutoff > 1) .smv_abort("`significance_cutoff` must be between 0 and 1.", "scMarkerViz_invalid_option")
  if (!scalar_number(label_n) || label_n > .Machine$integer.max || label_n != floor(label_n)) .smv_abort("`label_n` must be a non-negative integer.", "scMarkerViz_invalid_option")
  if (!scalar_number(spread_width) || spread_width > 1) .smv_abort("`spread_width` must be between 0 and 1.", "scMarkerViz_invalid_option")
  if (!scalar_number(jitter_width) || jitter_width > 0.5) .smv_abort("`jitter_width` must be between 0 and 0.5.", "scMarkerViz_invalid_option")
  if (!scalar_number(seed, FALSE)) .smv_abort("`seed` must be one finite number.", "scMarkerViz_invalid_option")
  if (!scalar_number(point_size)) .smv_abort("`point_size` must be one finite non-negative number.", "scMarkerViz_invalid_option")
  if (!is.null(point_alpha) && (!scalar_number(point_alpha) || point_alpha > 1)) .smv_abort("`point_alpha` must be `NULL` or between 0 and 1.", "scMarkerViz_invalid_option")
  if (!is.null(effect_limits) && (!is.numeric(effect_limits) || length(effect_limits) != 2L || any(!is.finite(effect_limits)) || effect_limits[1] >= effect_limits[2])) {
    .smv_abort("`effect_limits` must be two increasing finite numbers.", "scMarkerViz_invalid_option")
  }
  if (!scalar_number(group_label_angle, FALSE)) {
    .smv_abort("`group_label_angle` must be one finite number.", "scMarkerViz_invalid_option")
  }
  if (!scalar_number(group_label_size)) {
    .smv_abort("`group_label_size` must be one finite non-negative number.", "scMarkerViz_invalid_option")
  }
}

resolve_group_palette <- function(groups, palette) {
  n <- length(groups)
  if (is.null(palette)) palette <- prism_palette(groups)
  if (!is.character(palette) || length(palette) < n) .smv_abort(sprintf("`group_palette` must provide at least %d colors.", n), "scMarkerViz_invalid_palette")
  if (!is.null(names(palette))) {
    missing <- setdiff(groups, names(palette))
    if (length(missing)) .smv_abort(sprintf("`group_palette` is missing colors for: %s.", paste(missing, collapse = ", ")), "scMarkerViz_invalid_palette")
    return(palette[groups])
  }
  stats::setNames(palette[seq_len(n)], groups)
}

automatic_point_alpha <- function(data) {
  max_group <- max(table(data$.smv_group))
  if (max_group <= 100) 0.8 else if (max_group <= 500) 0.5 else 0.3
}

add_point_layer <- function(plot, color_by, palette, group_colors, point_size, point_alpha) {
  default_status <- c(down = "#286DA6", not_significant = "#B6C4CE", up = "#C54751")
  if (color_by == "effect") {
    colors <- palette %||% c("#286DA6", "#C54751")
    if (length(colors) < 2L) .smv_abort("Continuous `palette` must contain at least two colors.", "scMarkerViz_invalid_palette")
    return(plot +
      ggplot2::geom_point(ggplot2::aes(color = .data$.smv_effect), size = point_size, alpha = point_alpha) +
      ggplot2::scale_color_gradient2(low = colors[1], mid = "grey85", high = colors[length(colors)], midpoint = 0))
  }
  if (color_by == "group") {
    return(plot + ggplot2::geom_point(ggplot2::aes(color = .data$.smv_group), size = point_size, alpha = point_alpha) +
      ggplot2::scale_color_manual(values = group_colors))
  }
  if (color_by == "direction") {
    colors <- palette %||% c(down = "#286DA6", zero = "#B6C4CE", up = "#C54751")
    mapping <- ggplot2::aes(color = .data$.smv_direction)
  } else if (color_by == "significance") {
    colors <- palette %||% c(`FALSE` = "#B6C4CE", `TRUE` = "#C54751")
    mapping <- ggplot2::aes(color = .data$.smv_significant)
  } else {
    colors <- palette %||% default_status
    mapping <- ggplot2::aes(color = .data$.smv_status)
  }
  labels <- switch(color_by, status = c(down = "Down", not_significant = "Below threshold", up = "Up"),
                   direction = c(down = "Down", zero = "Zero", up = "Up"),
                   significance = c(`FALSE` = "Below threshold", `TRUE` = "Significant"))
  plot + ggplot2::geom_point(mapping, size = point_size, alpha = point_alpha) +
    ggplot2::scale_color_manual(values = colors, labels = labels, drop = FALSE,
      guide = ggplot2::guide_legend(override.aes = list(alpha = 1, size = 2.4)))
}

`%||%` <- function(x, y) if (is.null(x)) y else x
