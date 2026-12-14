# Work in data coordinates so all panels share the same origin and unit length.
.map_number <- function(x, name, upper = Inf, zero = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < 0 || (!zero && x == 0) || x > upper)
    stop("Invalid value for `", name, "`.", call. = FALSE)
}

.map_frame <- function(p, reduction, dims, axes, axis_length, axis_color, axis_size,
                       axis_labels, arrow_type, ncol, nrow, legend, frame, base_size,
                       axis_gap, axis_panel) {
  d <- p$data
  facets <- intersect(c(".feature", ".split"), names(d))
  if (!is.null(axis_panel) && (axes != "first" || length(axis_panel) != 1L ||
                               !axis_panel %in% levels(d$.split)))
    stop("Use an observed split with `axes = 'first'` for `axis_panel`.", call. = FALSE)
  if (length(facets) == 2L && is.null(ncol) && is.null(nrow)) {
    p <- p + ggplot2::facet_grid(.feature ~ .split)
  } else if (length(facets)) {
    p <- p + ggplot2::facet_wrap(facets, ncol = ncol, nrow = nrow)
  }
  p <- p + theme_prism(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.border = if (frame) ggplot2::element_rect(
        fill = NA, colour = "#DFE7EE", linewidth = 0.4
      ) else ggplot2::element_blank(),
      strip.text.y = ggplot2::element_text(angle = 0),
      legend.position = legend
    )

  if (is.null(axis_labels)) {
    if (length(reduction) == 2L) {
      axis_labels <- reduction
    } else {
      key <- switch(tolower(reduction), tsne = "t-SNE", pca = "PC", toupper(reduction))
      axis_labels <- paste(key, dims)
    }
  }
  if (length(axis_labels) != 2L)
    stop("Supply two axis labels.", call. = FALSE)
  if (axes == "full")
    return(p + ggplot2::coord_fixed() + ggplot2::labs(x = axis_labels[1], y = axis_labels[2]))

  p <- p + ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank()
    )
  if (axes == "none") return(p + ggplot2::coord_fixed())

  .map_number(axis_length, "axis_length", 1)
  .map_number(axis_size, "axis_size")
  .map_number(axis_gap, "axis_gap", zero = TRUE)
  span <- max(diff(range(d$.x)), diff(range(d$.y)))
  if (span == 0) span <- 1
  x <- min(d$.x) - span * 0.055
  y <- min(d$.y) - span * 0.055
  side <- span * axis_length
  # Start labels at the origin instead of centring on short arrows. On a
  # small facet the text may extend past the tip without crossing its peer.
  a <- data.frame(
    x = x, y = y,
    xend = x + c(side, 0), yend = y + c(0, side),
    angle = c(0, 90), v = c(1 + axis_gap, -axis_gap), label = axis_labels
  )
  if (axes == "first") {
    for (v in facets) a[[v]] <- factor(levels(d[[v]])[1], levels = levels(d[[v]]))
    if (!is.null(axis_panel)) a$.split <- factor(axis_panel, levels = levels(d$.split))
  }
  p + ggplot2::geom_segment(
    data = a, inherit.aes = FALSE,
    mapping = ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
    colour = axis_color, linewidth = 0.35, lineend = "round",
    arrow = grid::arrow(length = grid::unit(1.4, "mm"), type = arrow_type)
  ) + ggplot2::geom_text(
    data = a, inherit.aes = FALSE,
    mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                           angle = .data$angle, vjust = .data$v),
    hjust = 0, colour = axis_color, size = axis_size
  ) + ggplot2::coord_fixed() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = span * c(0.115, 0.03))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = span * c(0.115, 0.03)))
}

# Expand the convex envelope by a small disk. Rounding only the vertices
# keeps the cost independent of the number of interior cells.
.map_hull <- function(z, radius) {
  i <- grDevices::chull(z$.x, z$.y)
  theta <- seq(0, 2 * pi, length.out = 25L)[-1]
  h <- z[rep(i, each = length(theta)), , drop = FALSE]
  h$.x <- h$.x + radius * cos(theta)
  h$.y <- h$.y + radius * sin(theta)
  h$.path <- 1L
  h[grDevices::chull(h$.x, h$.y), , drop = FALSE]
}

# Approximate a highest-density region on a regular, locally scaled grid.
# Binning first keeps the two kernel matrices independent of cell count.
.map_density <- function(z, radius, mass) {
  x <- z$.x
  y <- z$.y
  span <- max(diff(range(x)), diff(range(y)))
  if (length(x) < 8L || span == 0) return(.map_hull(z, radius))
  n <- 96L
  width <- max(span / 40, (stats::sd(x) + stats::sd(y)) / 2 * length(x)^(-1/6))
  grid_axis <- function(v) seq(min(v) - 4 * width, max(v) + 4 * width, length.out = n)
  gx <- grid_axis(x)
  gy <- grid_axis(y)
  index <- function(v, a) round((v - a[1]) / (a[2] - a[1]))
  bin <- 1 + index(x, gx) + n * index(y, gy)
  count <- matrix(tabulate(bin, nbins = n * n), nrow = n)
  kernel <- function(a) stats::dnorm(outer(a, a, "-") / width)
  surface <- kernel(gx) %*% count %*% kernel(gy)
  ranked <- sort(as.vector(surface), decreasing = TRUE)
  cut <- ranked[which(cumsum(ranked) >= mass * sum(ranked))[1]]
  paths <- grDevices::contourLines(gx, gy, surface, levels = cut)
  if (!length(paths)) return(.map_hull(z, radius))
  do.call(rbind, lapply(seq_along(paths), function(i) {
    path <- paths[[i]]
    piece <- z[rep(1L, length(path$x)), , drop = FALSE]
    piece$.x <- path$x
    piece$.y <- path$y
    piece$.path <- i
    piece
  }))
}

.map_label <- function(z) {
  # Snap each anchor to an observed cell, including in crescent-shaped groups.
  r2 <- (z$.x - stats::median(z$.x))^2 + (z$.y - stats::median(z$.y))^2
  z[which.min(r2), , drop = FALSE]
}

#' Map cell identities in an embedding
#'
#' Draw a fixed-aspect embedding, optionally with a group outline and
#' one label per observed group in each split. Label anchors are observed cells
#' nearest the coordinate-wise median. All panels share coordinate limits.
#'
#' @param object Cell data frame or Seurat object.
#' @param group_by Column defining cell groups, or `"ident"` for identities.
#' @param split_by Optional metadata column defining facets.
#' @param reduction Embedding name, e.g. `"umap"`, `"tsne"`, or `"pca"`.
#'   For data frames, a pair of coordinate column names also works.
#' @param dims Two embedding dimensions in x, y order.
#' @param palette Group colours, optionally named by group.
#' @param label Show group labels. Defaults to on for a single panel.
#' @param label_size,label_color Label text size in mm and colour.
#' @param outline Use TRUE for a padded convex hull, or `"density"` to trace
#'   a Gaussian-smoothed density contour on a 96 by 96 grid. Groups under
#'   eight cells or with zero span use the hull. These are descriptive
#'   outlines, not confidence regions.
#' @param density_mass Approximate fraction of smoothed probability mass
#'   inside a density outline. Must be strictly between zero and one.
#' @param outline_alpha,outline_width Hull fill opacity and line width.
#' @param outline_pad Optional expansion radius in embedding units.
#' @param outline_color,outline_type Optional fixed hull line colour and line type.
#' @param highlight Optional group names. Other groups are drawn in grey behind them.
#' @param point_size,alpha Point size and opacity.
#' @param axes Corner arrows on every panel, first panel only, full axes, or none.
#' @param axis_length,axis_color,axis_size Arrow length as a fraction of the
#'   larger coordinate span, arrow and text colour, and text size in mm.
#' @param axis_labels Optional pair of axis labels.
#' @param axis_gap Gap between the arrows and text in text heights.
#' @param axis_panel With `axes = "first"`, select a particular split for the arrows.
#' @param arrow_type Arrowhead style.
#' @param ncol,nrow Optional facet layout.
#' @param legend Legend position, e.g. `"right"`, `"bottom"` or `"none"`.
#' @param frame Show a fine panel border.
#' @param base_size Base font size in points.
#' @return A ggplot containing one data row per cell.
#' @examples
#' cell_map(sc_demo(), group_by = "cluster", outline = TRUE, legend = "none")
#' @export
cell_map <- function(object, group_by = "ident", split_by = NULL,
                     reduction = "umap", dims = c(1, 2), palette = NULL,
                     label = is.null(split_by), label_size = 3.3, label_color = "#20334B",
                     outline = FALSE, outline_alpha = 0.07, outline_width = 0.35,
                     highlight = NULL, point_size = 0.7, alpha = 0.86,
                     axes = c("corner", "first", "full", "none"),
                     axis_length = 0.18, axis_color = "#566B80", axis_size = 2.8,
                     axis_labels = NULL, arrow_type = c("closed", "open"),
                     ncol = NULL, nrow = NULL, legend = if (label) "none" else "right",
                     frame = FALSE, base_size = 11, axis_gap = 0.42, axis_panel = NULL,
                     outline_pad = NULL, outline_color = NULL, outline_type = 1,
                     density_mass = .94) {
  density <- identical(outline, "density")
  if (density) {
    .map_number(density_mass, "density_mass", 1)
    if (density_mass == 1) stop("density_mass must be less than one.")
    if (!is.null(outline_pad)) stop("Use density_mass to control a density outline.")
    outline <- TRUE
  } else if (!is.logical(outline) || length(outline) != 1L || is.na(outline)) {
    stop("outline must be TRUE, FALSE or 'density'.")
  }
  .map_number(point_size, "point_size")
  .map_number(alpha, "alpha", 1, TRUE)
  .map_number(label_size, "label_size")
  .map_number(outline_alpha, "outline_alpha", 1, TRUE)
  .map_number(outline_width, "outline_width", zero = TRUE)
  d <- .sc_cells(object, group_by = group_by, split_by = split_by,
                 reduction = reduction, dims = dims)
  groups <- levels(d$.group)
  cols <- .sc_palette(groups, palette)
  visible <- groups
  if (!is.null(highlight)) {
    if (!length(highlight) || any(!highlight %in% groups))
      stop("Supply observed group names for `highlight`.", call. = FALSE)
    visible <- intersect(groups, highlight)
    cols[!groups %in% visible] <- "#DFE7EE"
    d <- d[order(d$.group %in% visible), , drop = FALSE]
  }
  if (label || outline) {
    active <- d[d$.group %in% visible, , drop = FALSE]
    by <- active[intersect(c(".group", ".split"), names(active))]
    parts <- split(active, lapply(by, as.integer), drop = TRUE)
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$.x, y = .data$.y))
  if (outline) {
    radius <- max(diff(range(d$.x)), diff(range(d$.y))) * 0.009
    if (radius == 0) radius <- 0.009
    if (!is.null(outline_pad)) {
      .map_number(outline_pad, "outline_pad", zero = TRUE)
      radius <- outline_pad
    }
    outlines <- if (density) lapply(parts, .map_density, radius = radius, mass = density_mass) else
      lapply(parts, .map_hull, radius = radius)
    hull <- do.call(rbind, outlines)
    hull_args <- list(data = hull, show.legend = FALSE, linewidth = outline_width,
                      linejoin = "round", linetype = outline_type, colour = outline_color)
    if (is.null(outline_color)) {
      hull_args$colour <- NULL
      hull_args$mapping <- ggplot2::aes(group = .data$.group, subgroup = .data$.path, fill = .data$.group,
                                         colour = .data$.group)
    } else {
      hull_args$mapping <- ggplot2::aes(group = .data$.group, subgroup = .data$.path, fill = .data$.group)
    }
    p <- p + do.call(ggplot2::geom_polygon, hull_args) +
      ggplot2::scale_fill_manual(values = stats::setNames(
      scales::alpha(cols, outline_alpha), groups
    ), guide = "none")
  }
  p <- p + ggplot2::geom_point(
    ggplot2::aes(colour = .data$.group), shape = 16, size = point_size, alpha = alpha
  ) + ggplot2::scale_colour_manual(
    name = NULL, values = cols, breaks = visible,
    guide = ggplot2::guide_legend(override.aes = list(size = 2.7, alpha = 1))
  )
  if (label) {
    anchors <- do.call(rbind, lapply(parts, .map_label))
    p <- p + ggrepel::geom_text_repel(
      data = anchors, mapping = ggplot2::aes(label = .data$.group),
      colour = label_color, size = label_size, fontface = "bold",
      bg.color = "white", bg.r = 0.13, segment.color = "#8193A5",
      segment.size = 0.25, seed = 73, max.overlaps = Inf, show.legend = FALSE
    )
  }
  .map_frame(p, reduction, dims, match.arg(axes), axis_length, axis_color, axis_size,
             axis_labels, match.arg(arrow_type), ncol, nrow, legend, frame, base_size,
             axis_gap, axis_panel)
}

.map_limits <- function(x, q, limits) {
  x <- x[is.finite(x)]
  if (!length(x)) stop("No finite expression values.", call. = FALSE)
  low <- min(x)
  high <- as.numeric(stats::quantile(x, q, names = FALSE))
  if (high == low && max(x) > low) {
    warning("Quantile coincides with the minimum. Using the maximum instead.", call. = FALSE)
    high <- max(x)
  }
  if (low == high) {
    low <- min(0, low)
    high <- if (high == 0) 1 else max(0, high)
  }
  if (!is.null(limits)) {
    if (!is.numeric(limits) || length(limits) != 2L || any(is.infinite(limits)))
      stop("Supply two finite numbers or NA for `limits`.", call. = FALSE)
    if (!is.na(limits[1])) low <- limits[1]
    if (!is.na(limits[2])) high <- limits[2]
    if (low >= high) stop("Colour limits must increase.", call. = FALSE)
  }
  c(low, high)
}

#' Map features onto a common embedding
#'
#' Cells with the highest expression are painted last. Colour clipping never
#' removes observations or changes the original values in `p$data$.expression`.
#' With a split, the default grid uses one row per feature and one column per
#' group. Supply `nrow` or `ncol` for a wrapped layout.
#'
#' @inheritParams cell_map
#' @param features Character vector of feature names in display order.
#' @param assay,layer Seurat assay (default active) and expression layer.
#' @param scale_by Use a shared expression scale or rescale each feature to
#'   the unit interval across all splits. Relative values are comparable
#'   within each feature only.
#' @param quantile Upper clipping quantile in (0, 1], pooled for a shared
#'   scale or computed per feature for relative scales. When this equals
#'   the minimum of a nonconstant feature the observed maximum is used.
#' @param limits Shared colour limits. Use `NA` for an automatic endpoint.
#'   An explicit upper endpoint takes precedence over `quantile`.
#' @param palette Vector of two or more colours from low to high.
#' @return A ggplot with original `.expression` and displayed `.value` columns.
#' @examples
#' feature_map(sc_demo(), c("CD3D", "MS4A1"), split_by = "condition")
#' @export
feature_map <- function(object, features, split_by = NULL, reduction = "umap",
                        dims = c(1, 2), assay = NULL, layer = "data",
                        scale_by = c("shared", "feature"), quantile = 1, limits = NULL,
                        palette = NULL, point_size = 0.8, alpha = 0.95,
                        axes = c("first", "corner", "full", "none"),
                        axis_length = 0.18, axis_color = "#566B80", axis_size = 2.8,
                        axis_labels = NULL, arrow_type = c("closed", "open"),
                        ncol = NULL, nrow = NULL, legend = "right", frame = FALSE,
                        base_size = 11, axis_gap = 0.42, axis_panel = NULL) {
  scale_by <- match.arg(scale_by)
  .map_number(point_size, "point_size")
  .map_number(alpha, "alpha", 1, TRUE)
  .map_number(quantile, "quantile", 1)
  if (!is.character(features) || !length(features) || anyNA(features) ||
      any(!nzchar(features)) || anyDuplicated(features))
    stop("Provide distinct feature names.", call. = FALSE)
  if (is.null(palette)) palette <- c("#E9EEF2", "#84C9C1", "#197995", "#383673")
  if (length(palette) < 2L) stop("Supply at least two colours.", call. = FALSE)
  if (scale_by == "feature" && !is.null(limits))
    stop("Set `limits` only with a shared expression scale.", call. = FALSE)
  wide <- .sc_cells(object, features = features, split_by = split_by, reduction = reduction,
                    assay = assay, layer = layer, dims = dims)
  idx <- rep(seq_len(NROW(wide)), length(features))
  d <- wide[idx, intersect(c(".cell", ".x", ".y", ".split"), names(wide)), drop = FALSE]
  d$.feature <- factor(rep(features, each = NROW(wide)), levels = features)
  d$.expression <- unlist(wide[features], use.names = FALSE)
  if (scale_by == "shared") {
    bounds <- .map_limits(d$.expression, quantile, limits)
    d$.value <- scales::squish(d$.expression, bounds)
    title <- "Expression"
  } else {
    d$.value <- unlist(lapply(wide[features], function(x) {
      bounds <- .map_limits(x, quantile, NULL)
      scales::rescale(scales::squish(x, bounds), from = bounds)
    }), use.names = FALSE)
    title <- "Relative\nexpression"
    bounds <- c(0, 1)
  }
  d <- d[order(d$.expression, na.last = FALSE), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$.x, y = .data$.y)) +
    ggplot2::geom_point(
      ggplot2::aes(colour = .data$.value), shape = 16, size = point_size, alpha = alpha
    ) + ggplot2::scale_colour_gradientn(
      name = title, colours = palette, limits = bounds, na.value = "#BDC4CD"
    )
  .map_frame(p, reduction, dims, match.arg(axes), axis_length, axis_color, axis_size,
             axis_labels, match.arg(arrow_type), ncol, nrow, legend, frame, base_size,
             axis_gap, axis_panel)
}

#' Create an annotated cluster key
#'
#' Each distinct cell type and cluster pair gets an entry, ordered by cell
#' type. Short IDs are printed inside the colour swatches. Longer IDs are
#' printed next to them to keep the text legible.
#'
#' @inheritParams cell_map
#' @param cluster_by Column containing cluster IDs.
#' @param ncol Number of columns in the key.
#' @param point_size,text_size Swatch and label sizes in mm.
#' @param plot Optional ggplot to display alongside the key. Its built-in
#'   legend is hidden in the combined result.
#' @return A ggplot, or a patchwork composition when `plot` is supplied.
#' @examples
#' d <- data.frame(type = c("B", "T", "T"), id = 0:2)
#' cluster_key(d, group_by = "type", cluster_by = "id")
#' @export
cluster_key <- function(object, group_by, cluster_by = "ident", palette = NULL,
                        ncol = 1, point_size = 7, text_size = 3.5, plot = NULL) {
  .map_number(ncol, "ncol")
  .map_number(point_size, "point_size")
  .map_number(text_size, "text_size")
  if (ncol != floor(ncol)) stop("`ncol` must be an integer.", call. = FALSE)
  d <- .sc_cells(object, group_by = group_by, split_by = cluster_by)
  key <- unique(d[c(".group", ".split")])
  key <- key[order(key$.group, key$.split), , drop = FALSE]
  cols <- .sc_palette(levels(key$.group), palette)
  ncol <- min(ncol, NROW(key))
  sizes <- NROW(key) %/% ncol + (seq_len(ncol) <= NROW(key) %% ncol)
  rows <- max(sizes)
  key$.column <- rep(seq_len(ncol) - 1L, sizes)
  key$.row <- 1L - sequence(sizes)
  id <- as.character(key$.split)
  group <- as.character(key$.group)
  short <- nchar(id, type = "width") <= 3
  key$.badge <- ifelse(short, id, "")
  key$.label <- ifelse(short | group == id, group, paste(id, group, sep = "  /  "))
  # Choose the higher-contrast foreground for each colour.
  rgb <- grDevices::col2rgb(cols[group]) / 255
  lin <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  luminance <- colSums(lin * c(0.2126, 0.7152, 0.0722))
  key$.ink <- ifelse(luminance > 0.179, "#10151C", "white")
  p <- ggplot2::ggplot(key, ggplot2::aes(x = .data$.column, y = .data$.row)) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$.group), shape = 21,
                        size = point_size, stroke = 0, colour = "transparent") +
    ggplot2::geom_text(ggplot2::aes(label = .data$.badge, colour = .data$.ink),
                       size = min(text_size * 0.83, point_size * 0.41), fontface = "bold") +
    ggplot2::geom_text(ggplot2::aes(label = .data$.label), colour = "#20334B",
                       size = text_size, hjust = 0, nudge_x = 0.15) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(-0.13, ncol - 0.13), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(1 - rows, 0), expand = ggplot2::expansion(
      add = 0.6 + max(0, 8 - rows) / 2
    )) +
    ggplot2::coord_cartesian(clip = "off") + ggplot2::theme_void()
  if (is.null(plot)) return(p)
  patchwork::wrap_plots(plot + ggplot2::theme(legend.position = "none"), p,
                        nrow = 1, widths = c(2.7, ncol))
}
