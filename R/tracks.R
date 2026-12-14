# Shared safeguards for cell-level panels
.track_order <- function(x, requested, arg) {
  x <- droplevels(as.factor(x))
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(levels(x))))) {
    stop("Supply non-missing values for all groups and samples.", call. = FALSE)
  }
  if (is.null(requested)) return(x)
  requested <- as.character(requested)
  .prism_check_order(requested, levels(x), arg)
  factor(x, levels = requested)
}

.track_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(arg, " must be TRUE or FALSE.", call. = FALSE)
  }
}

.track_positive <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
}

.track_headers <- function(groups, show_n) {
  n <- table(groups)
  if (!show_n) return(names(n))
  paste0(names(n), "\nn = ", scales::comma(as.numeric(n), accuracy = 1))
}

# Keep at most two outer ticks and a zero reference in each small panel.
.track_ticks <- function(limits) {
  ticks <- pretty(limits, n = 4)
  ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  if (!length(ticks)) return(0)
  unique(c(min(ticks), 0, max(ticks)))
}

# Repeated markers are meaningful when they belong to different modules.
.track_markers <- function(features, feature_order) {
  markers <- .prism_panels(features, feature_order)
  genes <- as.character(markers$feature)
  sets <- as.character(markers$feature_set)
  rows <- ifelse(nzchar(sets), paste(sets, genes, sep = "  /  "), genes)
  if (anyDuplicated(rows)) stop("Ambiguous combined panel and feature names.", call. = FALSE)
  data.frame(feature = genes, track = rows)
}

#' Draw ordered expression tracks or a single-cell heatmap
#'
#' Each panel column shows a cell group. Each feature uses its own vertical
#' scale, shared by all groups. By default one mark represents one cell.
#' Cells retain input order within groups unless an ordering column is supplied.
#' In heatmaps, z-scores are calculated per feature across all cells using the
#' sample standard deviation. Constant features receive zero. Binning, if
#' requested, averages the displayed quantities after standardization.
#'
#' @param object A Seurat object or a data frame with one row per cell.
#' @param features Character vector of features, a named list of gene sets,
#'   or a marker table with gene and cluster columns.
#' @param group_by Grouping column. The default uses cell identities.
#' @param type Single-cell bars ("track") or a z-score heatmap ("heatmap").
#' @param group_order,feature_order Optional complete order of observed groups
#'   and distinct feature names, respectively. The feature order applies
#'   within each gene set.
#' @param order_by Optional numeric feature or metadata column to sort cells in
#'   ascending order within each group. Ties retain input order.
#' @param widths Use equal panel widths or widths proportional to group size.
#' @param limits Heatmap color limits spanning zero. Values outside the limits
#'   are saturated in the display and retained in the plot data.
#' @param palette Optional vector of colors for cell groups in track mode.
#' @param ramp Three heatmap colors for negative, zero, and positive z-scores.
#' @param bins Optional maximum number of equal-count bins per group. Adjacent
#'   cells are averaged for compact plots of large datasets.
#' @param show_n Show the number of cells in each group header.
#' @param assay,layer Assay and expression layer for Seurat input.
#' @param base_size Base text size in points.
#' @return A ggplot. Its data include the raw expression or z-score in
#'   `value`, the number of cells in each bin in `n_cells`, and the cell
#'   identifier in `.cell` for single-cell bins.
#' @examples
#' d <- sc_demo()
#' expression_tracks(d, c("LYZ", "CD3D"), group_by = "cluster", bins = 60)
#' expression_tracks(d, c("LYZ", "CD3D"), "cluster", type = "heatmap")
#' @export
expression_tracks <- function(object, features, group_by = "ident",
                              type = c("track", "heatmap"), group_order = NULL,
                              feature_order = NULL, order_by = NULL,
                              widths = c("equal", "proportional"),
                              limits = c(-2, 2), palette = NULL,
                              ramp = c("#286DA6", "#F6F7F5", "#C54751"),
                              bins = NULL, show_n = TRUE, assay = NULL,
                              layer = "data", base_size = 11) {
  type <- match.arg(type)
  widths <- match.arg(widths)
  .track_flag(show_n, "show_n")
  if (!is.null(bins) && (!.track_positive(bins) || bins != floor(bins))) {
    stop("bins must be a positive integer.", call. = FALSE)
  }
  if (!is.null(order_by) && (!is.character(order_by) || length(order_by) != 1L ||
                            is.na(order_by) || !nzchar(order_by))) {
    stop("order_by must be one numeric column name.", call. = FALSE)
  }
  if (type == "heatmap" &&
      (!is.numeric(limits) || length(limits) != 2L || !all(is.finite(limits)) ||
       limits[1] >= 0 || limits[2] <= 0 || length(ramp) != 3L)) {
    stop("Use two finite limits spanning zero and a three-color ramp.", call. = FALSE)
  }
  tracks <- .track_markers(features, feature_order)
  d <- .sc_cells(object, features = unique(c(tracks$feature, order_by)),
                 group_by = group_by, assay = assay, layer = layer)
  d$.group <- .track_order(d$.group, group_order, "group_order")
  ix <- seq_len(nrow(d))
  sort_key <- if (is.null(order_by)) ix else d[[order_by]]
  if (!is.numeric(sort_key) || any(!is.finite(sort_key))) {
    stop("order_by must supply finite numeric values.", call. = FALSE)
  }
  d <- d[order(d$.group, sort_key, ix), , drop = FALSE]
  n <- as.integer(table(d$.group))
  pos <- sequence(n)
  if (!is.null(bins)) {
    pos <- 1 + floor((pos - 1) * rep(pmin(as.double(n), bins), n) / rep(n, n))
  }
  first <- c(TRUE, diff(pos) != 0 | diff(as.integer(d$.group)) != 0)
  bucket <- cumsum(first)
  count <- tabulate(bucket)
  cell <- as.character(d$.cell[first])
  cell[count > 1L] <- NA_character_
  frame <- data.frame(.cell = cell, .group = d$.group[first],
                      position = pos[first], n_cells = count)
  # Use the physical width of a bin, keeping group sizes faithful even
  # when two groups with different numbers of cells both hit the bin cap.
  frame$width <- if (widths == "proportional") count else 1
  frame$center <- if (widths == "proportional") {
    sequence(n)[first] + (count - 1) / 2
  } else {
    frame$position
  }
  long <- do.call(rbind, lapply(seq_len(nrow(tracks)), function(i) {
    x <- d[[tracks$feature[i]]]
    if (!is.numeric(x) || any(!is.finite(x))) {
      stop("Expression values must be finite numbers.", call. = FALSE)
    }
    if (type == "heatmap") {
      s <- stats::sd(x)
      x <- if (is.finite(s) && s > 0) (x - mean(x)) / s else rep(0, length(x))
    }
    if (nrow(frame) < length(x)) x <- as.vector(rowsum(x, bucket, reorder = FALSE)) / count
    data.frame(frame, track = tracks$track[i], feature = tracks$feature[i], value = x)
  }))
  long$track <- factor(long$track, levels = tracks$track)
  headers <- stats::setNames(.track_headers(d$.group, show_n), levels(d$.group))
  p <- ggplot2::ggplot(long) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(.data$track), cols = ggplot2::vars(.data$.group),
      scales = "free", space = if (widths == "equal") "fixed" else "free_x",
      switch = "y", labeller = ggplot2::labeller(.group = headers)
    ) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    theme_prism(base_size) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(), panel.spacing.x = grid::unit(5, "pt"),
      panel.spacing.y = grid::unit(if (type == "track") 5 else 1, "pt"),
      axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(), strip.placement = "outside",
      strip.background.y = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, face = "italic")
    )
  if (type == "track") {
    p +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.32, colour = "#DFE7EE") +
      ggplot2::geom_rect(ggplot2::aes(
        xmin = .data$center - .data$width / 2, xmax = .data$center + .data$width / 2,
        ymin = pmin(.data$value, 0), ymax = pmax(.data$value, 0), fill = .data$.group
      )) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.04)),
                                  breaks = .track_ticks) +
      ggplot2::scale_fill_manual(values = .sc_palette(levels(d$.group), palette),
                                 guide = "none") +
      ggplot2::theme(axis.text.y = ggplot2::element_text(
        colour = "#566B80", size = ggplot2::rel(0.7)))
  } else {
    # Rasters keep unbinned heatmaps compact even on vector devices.
    tiles <- if (widths == "proportional" && any(count > 1L)) {
      ggplot2::geom_rect(ggplot2::aes(
        xmin = .data$center - .data$width / 2, xmax = .data$center + .data$width / 2,
        fill = .data$value), ymin = 0.5, ymax = 1.5)
    } else {
      ggplot2::geom_raster(ggplot2::aes(x = .data$position, y = 1, fill = .data$value))
    }
    p + tiles +
      ggplot2::scale_y_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
      ggplot2::scale_fill_gradientn(
        "Gene z-score", colours = ramp, limits = limits,
        values = scales::rescale(c(limits[1], 0, limits[2])), oob = scales::squish
      ) +
      ggplot2::theme(axis.text.y = ggplot2::element_blank())
  }
}

# Connect the same annotated group between neighbouring samples. Keep
# zero-height endpoints to make absent populations explicit in the ribbons.
.track_ribbons <- function(tab, n_groups, width, curve) {
  left <- seq_len(nrow(tab) - n_groups)
  left <- left[tab$n[left] > 0 | tab$n[left + n_groups] > 0]
  u <- seq(0, 1, length.out = 31)
  i <- rep(left, each = length(u))
  t <- rep(u, times = length(left))
  w <- (1 - curve) * t + curve * t^2 * (3 - 2 * t)
  data.frame(
    .group = tab$.group[i], id = i,
    x = tab$x[i] + width / 2 + t * (1 - width),
    lower = (1 - w) * tab$lower[i] + w * tab$lower[i + n_groups],
    upper = (1 - w) * tab$upper[i] + w * tab$upper[i + n_groups]
  )
}

.track_contrast <- function(colours) {
  rgb <- grDevices::col2rgb(colours) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  lum <- as.vector(c(0.2126, 0.7152, 0.0722) %*% linear)
  ifelse(lum > 0.21, "#122132", "white")
}

#' Compare cell composition across samples
#'
#' Counts each row or cell once, including explicit zero counts for groups
#' absent in a sample. Fractions use the total number of cells in each
#' sample as denominator. Ribbons connect the same group across adjacent
#' samples. They do not measure transitions or track individual cells.
#'
#' @param object A Seurat object or a data frame with one row per cell.
#' @param sample_by Column identifying samples.
#' @param group_by Column identifying cell groups, or "ident" for identities.
#' @param sample_order,group_order Complete sample order from left to right
#'   and group order from top to bottom, respectively.
#' @param measure Show within-sample fractions or cell counts.
#' @param flow Draw connections between matching groups.
#' @param width Column width as a fraction of the sample spacing.
#' @param flow_alpha Opacity of the connections, between 0 and 1.
#' @param flow_curve Interpolation from straight (0) to smooth (1).
#' @param palette Optional vector of colors for cell groups.
#' @param labels Add labels to segments at least 6 percent of the axis height.
#' @param show_n Add sample sizes to the horizontal axis.
#' @param base_size Base text size in points.
#' @return A ggplot with `.sample`, `.group`, `n`, `total`, and
#'   `fraction` columns in its data, including absent combinations.
#' @examples
#' cell_composition(sc_demo(), "sample", "cluster", labels = TRUE)
#' @export
cell_composition <- function(object, sample_by, group_by = "ident",
                             sample_order = NULL, group_order = NULL,
                             measure = c("fraction", "count"), flow = TRUE,
                             width = 0.52, flow_alpha = 0.25, flow_curve = 1,
                             palette = NULL, labels = FALSE, show_n = TRUE,
                             base_size = 11) {
  measure <- match.arg(measure)
  .track_flag(flow, "flow")
  .track_flag(labels, "labels")
  .track_flag(show_n, "show_n")
  if (missing(sample_by) || !is.character(sample_by) || length(sample_by) != 1L ||
      is.na(sample_by) || !nzchar(sample_by)) {
    stop("sample_by must name one sample column.", call. = FALSE)
  }
  if (!.track_positive(width) || width > 1) stop("width must be in (0, 1].", call. = FALSE)
  for (x in list(flow_alpha, flow_curve)) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 || x > 1) {
      stop("flow_alpha and flow_curve must be in [0, 1].", call. = FALSE)
    }
  }
  d <- .sc_cells(object, group_by = group_by, split_by = sample_by)
  groups <- .track_order(d$.group, group_order, "group_order")
  samples <- .track_order(d$.split, sample_order, "sample_order")
  pal <- .sc_palette(levels(groups), palette)
  counts <- table(.group = groups, .sample = samples)
  tab <- as.data.frame(counts, responseName = "n")
  tab$x <- as.integer(tab$.sample)
  tab$total <- as.numeric(colSums(counts))[tab$x]
  tab$fraction <- tab$n / tab$total
  fraction <- measure == "fraction"
  height <- if (fraction) tab$fraction else tab$n
  top <- if (fraction) 1 else tab$total
  tab$lower <- pmax(0, top - stats::ave(height, tab$x, FUN = cumsum))
  tab$upper <- tab$lower + height
  p <- ggplot2::ggplot(tab, ggplot2::aes(fill = .data$.group))
  if (flow && nlevels(samples) > 1L && width < 1 && flow_alpha > 0) {
    ribbons <- .track_ribbons(tab, nlevels(groups), width, flow_curve)
    p <- p + ggplot2::geom_ribbon(
      data = ribbons, ggplot2::aes(x = .data$x, ymin = .data$lower,
        ymax = .data$upper, group = .data$id), stat = "identity",
      alpha = flow_alpha, linewidth = 0, show.legend = FALSE
    )
  }
  fmt <- if (fraction) scales::label_percent(accuracy = 1) else scales::label_comma(accuracy = 1)
  p <- p +
    ggplot2::geom_rect(ggplot2::aes(
      xmin = .data$x - width / 2, xmax = .data$x + width / 2,
      ymin = .data$lower, ymax = .data$upper
    )) +
    ggplot2::scale_fill_manual("Cell group", values = pal) +
    ggplot2::scale_x_continuous(
      breaks = seq_len(nlevels(samples)), labels = .track_headers(samples, show_n),
      expand = ggplot2::expansion(add = 0.08)
    ) +
    ggplot2::scale_y_continuous(
      name = if (fraction) "Share of cells" else "Cells", labels = fmt,
      breaks = if (fraction) seq(0, 1, by = 0.25) else function(limits) {
        x <- pretty(limits, n = 5)
        x[x == floor(x)]
      },
      expand = ggplot2::expansion(mult = c(0, 0.01))
    ) +
    ggplot2::labs(x = NULL) +
    theme_prism(base_size) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        lineheight = 1.05, margin = ggplot2::margin(t = 6)))
  if (labels) {
    mark <- tab[height >= 0.06 * max(top), , drop = FALSE]
    mark$label <- fmt(mark$upper - mark$lower)
    p <- p + ggplot2::geom_text(
      data = mark, ggplot2::aes(x = .data$x, y = (.data$lower + .data$upper) / 2,
                               label = .data$label),
      colour = .track_contrast(pal[as.character(mark$.group)]),
      size = base_size * 0.29, show.legend = FALSE
    )
  }
  p
}

#' Pair an embedding with a ranked cell-count panel
#'
#' Group colors are shared across the map and count panel. Counts reflect
#' all cells in the embedding. An optional identifier is displayed beside
#' each group name. Supply one distinct value per group.
#'
#' @param object A Seurat object or data frame with embedding coordinates.
#' @param group_by Column for cell groups, or "ident" for identities.
#' @param reduction,dims Reduction name and two embedding dimensions.
#' @param id_by Optional metadata column containing the display identifier.
#' @param bars Include the cell-count panel. If false, return the map with a legend.
#' @param bar_width Relative width of the count panel compared to the map.
#' @param palette Optional vector of colors for cell groups.
#' @param point_size Map point size.
#' @param label Add group names directly on the embedding.
#' @param axes Draw corner arrows, full axes or no axes.
#' @param legend_size Legend point size when bars are hidden.
#' @param base_size Base text size in points.
#' @param ... Other arguments to [cell_map()], such as `outline`, `axis_length`,
#'   and `alpha`. Legend position is managed by this function.
#' @return A patchwork with two plots, or a ggplot when `bars = FALSE`.
#' @examples
#' cell_scatter(sc_demo(), group_by = "cluster")
#' @export
cell_scatter <- function(object, group_by = "ident", reduction = "umap",
                         dims = c(1, 2), id_by = NULL, bars = TRUE, bar_width = 0.55,
                         palette = NULL, point_size = 0.7, label = FALSE,
                         axes = c("corner", "full", "none"), legend_size = 2.5,
                         base_size = 11, ...) {
  .track_flag(bars, "bars")
  if (!.track_positive(bar_width) || !.track_positive(legend_size)) {
    stop("bar_width and legend_size must be positive numbers.", call. = FALSE)
  }
  map <- cell_map(object, group_by = group_by, reduction = reduction,
                  dims = dims, palette = palette, point_size = point_size,
                  label = label, axes = match.arg(axes), base_size = base_size,
                  legend = if (bars) "none" else "right", ...)
  groups <- map$data$.group
  keys <- levels(groups)
  labels <- stats::setNames(keys, keys)
  if (!is.null(id_by)) {
    extra <- .sc_cells(object, group_by = group_by, split_by = id_by,
                       reduction = reduction, dims = dims)
    ids <- unique(extra[c(".group", ".split")])
    if (anyDuplicated(ids$.group) || anyNA(ids$.split)) {
      stop("id_by must have one value per cell group.", call. = FALSE)
    }
    labels[] <- paste(ids$.split[match(keys, ids$.group)], keys, sep = "  /  ")
  }
  if (!bars) {
    if (!is.null(id_by)) {
      colour_scale <- map$scales$get_scales("colour")
      colour_scale$labels <- labels
    }
    return(map + ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = legend_size, alpha = 1))))
  }
  pal <- .sc_palette(keys, palette)
  highlighted <- list(...)$highlight
  if (!is.null(highlighted)) pal[!keys %in% highlighted] <- "#DFE7EE"
  tab <- data.frame(.group = keys, n = as.integer(table(groups)))
  tab$.group <- factor(keys, levels = keys[order(tab$n, -seq_along(keys))])
  tab$label <- scales::comma(tab$n, accuracy = 1)
  tab$anchor <- max(tab$n) * 1.52
  counts <- ggplot2::ggplot(tab, ggplot2::aes(y = .data$.group)) +
    ggplot2::geom_segment(ggplot2::aes(
      x = 0, xend = .data$n, yend = .data$.group, colour = .data$.group
    ), linewidth = 3.5) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label, x = .data$anchor),
      hjust = 1, colour = "#20334B", size = base_size * 0.3) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::labs(x = "Cells", y = NULL) +
    theme_prism(base_size) +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_text(hjust = 1))
  patchwork::wrap_plots(map, counts, nrow = 1, widths = c(1, bar_width))
}
