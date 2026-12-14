# Normalize marker panels before fetching expression. Repeated genes in
# different panels are measured once and can still be displayed in each.
.prism_panels <- function(features, feature_order) {
  if (is.data.frame(features)) {
    if (!all(c("gene", "cluster") %in% names(features))) {
      stop("A marker table must contain gene and cluster columns.")
    }
    sets <- as.character(features$cluster)
    genes <- as.character(features$gene)
  } else if (is.list(features)) {
    if (is.null(names(features)) || anyDuplicated(names(features)) ||
        !all(lengths(features) > 0) || !all(vapply(features, is.character, logical(1)))) {
      stop("Use a named list of non-empty character vectors for features.")
    }
    sets <- rep(names(features), lengths(features))
    genes <- unlist(features, use.names = FALSE)
  } else {
    if (!is.character(features) && !is.factor(features)) {
      stop("Supply feature names, a named list or a marker table.")
    }
    genes <- as.character(features)
    sets <- rep("", length(genes))
  }
  if (!length(genes) || anyNA(genes) || any(!nzchar(genes)) || anyNA(sets) ||
      (is.list(features) && any(!nzchar(sets)))) stop("Empty feature or panel name.")
  keys <- unique(data.frame(feature = genes, feature_set = sets, stringsAsFactors = FALSE))
  if (is.null(feature_order)) feature_order <- unique(genes)
  .prism_check_order(feature_order, genes, "feature_order")
  keys$feature <- factor(keys$feature, levels = feature_order)
  keys$feature_set <- factor(keys$feature_set, levels = unique(sets))
  keys[order(keys$feature_set, keys$feature), , drop = FALSE]
}

.prism_check_order <- function(x, items, name) {
  if (anyDuplicated(x) || !setequal(as.character(x), as.character(items))) {
    stop(name, " must include every observed label exactly once.")
  }
}

#' Summarise expression and detection by cell group
#'
#' @param object A wide data frame with one row per cell, or a Seurat object.
#' @param features Feature names, a named list of gene panels, or a marker table
#'   with `gene` and `cluster` columns. A gene in two panels appears in both.
#' @param group_by Group column. `"ident"` uses active identities in Seurat.
#' @param split_by Optional metadata column for conditions within the plot.
#' @param assay,layer Seurat assay and layer to read.
#' @param input_scale `"linear"` averages input values as supplied. `"log1p"`
#'   applies `expm1` before averaging. `"auto"` assumes log1p only for the
#'   Seurat data layer, treating numeric metadata as linear. Specify this
#'   explicitly for custom transformations.
#' @param transform Colour statistic. `"z"` uses the sample standard deviation
#'   of group means per feature. `"minmax"` rescales them to 0-1.
#'   Both use all observed groups across splits and return 0 for constant
#'   features. `"mean"` and `"log1p"` give the mean and its log1p, respectively.
#' @param threshold A cell is counted as detected if its original input value
#'   strictly exceeds this threshold, before any transformation.
#' @param group_order,feature_order Optional complete order of group or feature
#'   names. Orders apply within splits and feature panels.
#' @return A data frame with one row per feature panel member and observed
#'   group within a split. `n` is cell count, `mean` is the average on the
#'   linear scale, `pct` is the percentage detected (0-100), and `value`
#'   is the requested colour statistic. Missing group combinations are omitted.
#' @examples
#' expression_summary(sc_demo(), c("MS4A1", "LYZ"), input_scale = "log1p")
#' @export
expression_summary <- function(object, features, group_by = "ident", split_by = NULL,
                               assay = NULL, layer = "data",
                               input_scale = c("auto", "linear", "log1p"),
                               transform = c("z", "mean", "minmax", "log1p"),
                               threshold = 0, group_order = NULL, feature_order = NULL) {
  input_scale <- match.arg(input_scale)
  transform <- match.arg(transform)
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold)) {
    stop("threshold must be a finite number.")
  }
  if (is.null(group_by)) stop("Supply a group_by column.")
  panels <- .prism_panels(features, feature_order)
  genes <- levels(panels$feature)
  cells <- .sc_cells(object, features = genes, group_by = group_by,
                     split_by = split_by, assay = assay, layer = layer)
  groups <- droplevels(cells$.group)
  if (!is.null(group_order)) {
    .prism_check_order(group_order, groups, "group_order")
    groups <- factor(groups, levels = group_order)
  }
  splits <- if (is.null(split_by)) factor(rep("", nrow(cells))) else droplevels(cells$.split)
  if (!length(groups) || anyNA(groups) || anyNA(splits)) stop("Empty or missing groups.")
  # Numeric indices keep punctuation in either column from conflating two groups.
  idx <- as.integer(groups) + nlevels(groups) * (as.integer(splits) - 1)
  keys <- sort(unique(idx))
  first <- match(keys, idx)
  id <- match(idx, keys)
  n <- tabulate(id)
  inverse <- switch(input_scale,
    log1p = genes, linear = character(),
    auto = if (inherits(object, "Seurat") && identical(layer, "data")) {
      setdiff(genes, names(object[[]]))
    } else character()
  )
  # Process columns one at a time to avoid further dense cell-by-gene copies.
  results <- lapply(genes, function(gene) {
    x <- cells[[gene]]
    if (!is.numeric(x) || any(!is.finite(x))) stop("Expected finite numeric values for ", gene)
    avg <- drop(rowsum(if (gene %in% inverse) expm1(x) else as.double(x), id)) / n
    if (any(!is.finite(avg))) stop("Non-finite means. Check input_scale.")
    pct <- 100 * drop(rowsum(as.integer(x > threshold), id)) / n
    # Unequal group sizes can leave tiny rounding differences for constants.
    constant <- diff(range(avg)) <= sqrt(.Machine$double.eps) * max(abs(avg))
    value <- switch(transform,
      mean = avg,
      log1p = {
        if (any(avg <= -1)) stop("log1p requires means greater than -1.")
        log1p(avg)
      },
      z = if (constant) avg * 0 else (avg - mean(avg)) / stats::sd(avg),
      minmax = if (constant) avg * 0 else (avg - min(avg)) / diff(range(avg))
    )
    data.frame(group = groups[first], split = splits[first], n = n, mean = avg,
               pct = pct, value = value, row.names = NULL)
  })
  out <- cbind(panels[rep(seq_len(nrow(panels)), each = length(n)), , drop = FALSE],
               do.call(rbind, results[as.integer(panels$feature)]))
  rownames(out) <- NULL
  out
}

#' Expression dot matrices and heatmaps
#'
#' Dot area shows the fraction detected when the minimum dot size is zero.
#' Colour shows an expression statistic. A thin strip links groups to the
#' same colours used in cell maps. Group and feature trees use Euclidean
#' distance and complete linkage on the displayed statistic before clipping.
#' Each tree is scaled to its own maximum height. Use a named group palette
#' to maintain the same colours across subsets.
#'
#' @inheritParams expression_summary
#' @param cluster_groups,cluster_features Cluster cell groups within each split
#'   or features within each gene panel. Clustering overrides manual order.
#' @param show_tree Show dendrograms for clustered axes.
#' @param palette A colour gradient, or split colours for `color_by = "split"`.
#' @param limits Numeric endpoints for colour clipping or one increasing
#'   anchor per gradient colour. Does not modify the returned data.
#' @param group_palette Optional colours for the group strip.
#' @param annotate Draw the group colour strip.
#' @param mark_features Genes to highlight in bold italic.
#' @param show_features Display all feature names. If false only marked
#'   names are shown.
#' @param angle Rotation of the x-axis labels in degrees. When omitted,
#'   labels switch to vertical for matrices wider than 17 columns.
#' @param base_size Base font size in points.
#' @param dot_size Minimum and maximum dot size. Zero detection is always hidden.
#'   If omitted, the maximum is reduced for dense matrices.
#' @param shape Filled point symbol (21-25).
#' @param style Use dots or tiles in the groups-by-features matrix.
#' @param color_by Map fill to expression or to split membership.
#' @return An editable ggplot. Its data include the columns from
#'   [expression_summary()] and plotting coordinates.
#' @examples
#' d <- sc_demo()
#' markers <- list(Lymphoid = c("CD3D", "NKG7", "MS4A1"), Myeloid = "LYZ")
#' dot_matrix(d, markers, input_scale = "log1p", cluster_groups = TRUE)
#' expression_heatmap(d, c("CD3D", "MS4A1", "LYZ"), group_by = "cluster",
#'                    split_by = "condition", input_scale = "log1p")
#' @export
dot_matrix <- function(object, features, group_by = "ident", split_by = NULL,
                       assay = NULL, layer = "data",
                       input_scale = c("auto", "linear", "log1p"),
                       transform = c("z", "mean", "minmax", "log1p"),
                       threshold = 0, group_order = NULL, feature_order = NULL,
                       cluster_groups = FALSE, cluster_features = FALSE, show_tree = TRUE,
                       palette = NULL, limits = NULL, group_palette = NULL,
                       annotate = TRUE, mark_features = NULL, show_features = TRUE,
                       angle = 45, base_size = 11, dot_size = c(0, 7), shape = 21,
                       style = c("dot", "tile"), color_by = c("expression", "split")) {
  transform <- match.arg(transform)
  color_by <- match.arg(color_by)
  if (color_by == "split" && is.null(split_by)) stop("Supply split_by for split colours.")
  if (!is.numeric(dot_size) || length(dot_size) != 2L || any(!is.finite(dot_size)) ||
      dot_size[1] < 0 || diff(dot_size) < 0 || dot_size[2] == 0) stop("Invalid dot_size.")
  if (length(shape) != 1L || !shape %in% 21:25) stop("shape must be 21-25.")
  d <- expression_summary(object, features, group_by, split_by, assay, layer,
                          match.arg(input_scale), transform, threshold, group_order, feature_order)
  nr <- nrow(unique(d[c("group", "split")]))
  nc <- nrow(d) / nr
  if (missing(dot_size)) dot_size <- c(0, min(7, 125 / nc, 90 / nr))
  if (missing(angle) && nc > 17) angle <- 90
  .prism_matrix(d, transform, cluster_groups, cluster_features, show_tree, palette,
                limits, group_palette, annotate, mark_features, show_features, angle,
                base_size, match.arg(style), color_by, dot_size, shape)
}

#' @rdname dot_matrix
#' @export
expression_heatmap <- function(object, features, group_by = "ident", split_by = NULL,
                               assay = NULL, layer = "data",
                               input_scale = c("auto", "linear", "log1p"),
                               transform = c("z", "mean", "minmax", "log1p"),
                               threshold = 0, group_order = NULL, feature_order = NULL,
                               cluster_groups = FALSE, cluster_features = FALSE,
                               show_tree = TRUE, palette = NULL, limits = NULL,
                               group_palette = NULL, annotate = TRUE, mark_features = NULL,
                               show_features = TRUE, angle = 45, base_size = 11) {
  transform <- match.arg(transform)
  d <- expression_summary(object, features, group_by, split_by, assay, layer,
                          match.arg(input_scale), transform, threshold, group_order, feature_order)
  if (missing(angle) && nrow(unique(d[c("group", "split")])) > 17) angle <- 90
  .prism_matrix(d, transform, cluster_groups, cluster_features, show_tree, palette,
                limits, group_palette, annotate, mark_features, show_features, angle,
                base_size, "heatmap", "expression")
}

# Axis positions are distances from the top or left. Each panel owns a tree;
# gaps separate panels without changing dot area or tile dimensions.
.prism_axis <- function(values, labels, blocks, cluster, show_tree) {
  blocks <- as.character(blocks)
  block_ids <- unique(blocks)
  pos <- seq_len(nrow(values)) + .32 * (match(blocks, block_ids) - 1L)
  spans <- vector("list", length(block_ids))
  trees <- vector("list", length(block_ids))
  for (i in seq_along(block_ids)) {
    idx <- which(blocks == block_ids[i])
    spans[[i]] <- data.frame(start = min(pos[idx]) - .45, end = max(pos[idx]) + .45,
                             label = block_ids[i])
    if (cluster && length(idx) > 1L) {
      hc <- stats::hclust(stats::dist(values[idx, , drop = FALSE]))
      pos[idx[hc$order]] <- pos[idx]
      if (show_tree) trees[[i]] <- .prism_branches(hc, pos[idx])
    }
  }
  list(pos = pos, labels = as.character(labels), spans = do.call(rbind, spans),
       tree = do.call(rbind, trees))
}

.prism_branches <- function(hc, leaves) {
  # hclust uses negative indices for leaves and positive ones for merges.
  height <- hc$height
  if (max(height) > 0) height <- height / max(height)
  n <- length(leaves)
  mid <- c(leaves, numeric(n - 1L))
  ht <- c(numeric(n), height)
  idx <- ifelse(hc$merge < 0, -hc$merge, n + hc$merge)
  for (i in seq_len(n - 1L)) mid[n + i] <- mean(mid[idx[i, ]])
  a <- idx[, 1L]
  b <- idx[, 2L]
  data.frame(u = c(mid[a], mid[b], mid[a]), v = c(ht[a], ht[b], height),
             uend = c(mid[a], mid[b], mid[b]), vend = rep(height, 3))
}

.prism_branch_layer <- function(axis, top, extent) {
  base <- if (top) -.42 else extent + .58
  depth <- max(.85, .14 * extent)
  tree <- axis$tree
  sp <- axis$spans
  layers <- list()
  if (!is.null(tree)) {
    a <- tree$u
    b <- base + tree$v * depth
    ae <- tree$uend
    be <- base + tree$vend * depth
    layers[[1L]] <- ggplot2::annotate("segment",
      x = if (top) a else b, xend = if (top) ae else be,
      y = if (top) b else -a, yend = if (top) be else -ae,
      linewidth = .32, colour = "#566B80")
    base <- base + depth + .12
  }
  if (any(nzchar(sp$label))) {
    layers[[length(layers) + 1L]] <- ggplot2::annotate("segment",
      x = if (top) sp$start else base, xend = if (top) sp$end else base,
      y = if (top) base else -sp$start, yend = if (top) base else -sp$end,
      linewidth = .78, colour = "#8296A7")
  }
  layers
}

.prism_second_axis <- function(axis, direction) {
  sp <- axis$spans
  if (!any(nzchar(sp$label))) return(ggplot2::waiver())
  ggplot2::dup_axis(name = NULL, breaks = direction * (sp$start + sp$end) / 2,
                    labels = sp$label)
}

.prism_gradient <- function(values, transform, palette, limits, dots) {
  if (is.null(palette)) {
    palette <- if (transform == "z") {
      c("#286DA6", if (dots) "#D5E0E9" else "#F6F7F5", "#C54751")
    } else {
      c("#E9EEF2", "#84C9C1", "#197995", "#383673")
    }
  }
  if (length(palette) < 2L) stop("Supply at least two gradient colours.")
  if (is.null(limits)) {
    limits <- switch(transform,
      z = c(-1, 1) * max(1, min(2.5, max(abs(values)))),
      minmax = c(0, 1),
      range(0, values)
    )
    if (diff(limits) == 0) limits <- c(0, 1)
  }
  if (!is.numeric(limits) || any(!is.finite(limits)) || any(diff(limits) <= 0) ||
      !length(limits) %in% c(2L, length(palette))) {
    stop("Supply increasing limits with two endpoints or one value per colour.")
  }
  anchors <- if (length(limits) > 2L) scales::rescale(limits) else NULL
  title <- switch(transform, z = "Z-score", mean = "Mean",
                  minmax = "Relative mean", log1p = "log1p(mean)")
  ggplot2::scale_fill_gradientn(title, colours = palette, limits = range(limits),
                               values = anchors, oob = scales::squish,
                               guide = ggplot2::guide_colourbar(order = 1))
}

.prism_matrix <- function(d, transform, cluster_groups, cluster_features, show_tree,
                          palette, limits, group_palette, annotate, mark_features,
                          show_features, angle, base_size, style, color_by,
                          dot_size = NULL, shape = NULL) {
  groups <- unique(d[c("group", "split")])
  n <- nrow(groups)
  features <- d[seq.int(1L, nrow(d), by = n), c("feature", "feature_set")]
  values <- matrix(d$value, nrow = n)
  g <- .prism_axis(values, groups$group, groups$split, cluster_groups, show_tree)
  f <- .prism_axis(t(values), features$feature, features$feature_set,
                   cluster_features, show_tree)
  if (length(setdiff(mark_features, f$labels))) {
    stop("Unknown mark_features: ", paste(setdiff(mark_features, f$labels), collapse = ", "))
  }
  f$labels <- as.expression(lapply(f$labels, function(gene) {
    if (gene %in% mark_features) bquote(bolditalic(.(gene))) else
      if (show_features) bquote(italic(.(gene))) else ""
  }))
  heat <- style == "heatmap"
  dots <- style == "dot"
  x <- if (heat) g else f
  y <- if (heat) f else g
  gx <- rep(g$pos, times = nrow(features))
  fx <- rep(f$pos, each = n)
  d$x <- if (heat) gx else fx
  d$y <- if (heat) -fx else -gx
  xmax <- max(x$pos)
  ymax <- max(y$pos)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y))
  fill_col <- if (color_by == "split") "split" else "value"
  fill <- if (color_by == "split") {
    ggplot2::scale_fill_manual("Condition", values = .sc_palette(levels(d$split), palette))
  } else .prism_gradient(d$value, transform, palette, limits, dots)
  if (dots) {
    rows <- -y$pos
    p <- p +
      ggplot2::annotate("segment", x = x$pos, xend = x$pos, y = -.55, yend = -ymax - .45,
                        linewidth = .23, colour = "#EAF0F4") +
      ggplot2::annotate("segment", x = .55, xend = xmax + .45, y = rows, yend = rows,
                        linewidth = .3, colour = "#DFE7EE") +
      ggplot2::geom_point(ggplot2::aes(fill = .data[[fill_col]], size = .data$pct),
                          data = d[d$pct > 0, , drop = FALSE], shape = shape,
                          colour = "#20334B44", stroke = .22) +
      ggplot2::scale_size("Detected", range = dot_size, limits = c(0, 100),
                          breaks = c(10, 25, 50, 75, 100), labels = function(x) paste0(x, "%"),
                          guide = ggplot2::guide_legend(order = 2, override.aes = list(
                            fill = "#566B80", colour = NA)))
  } else {
    p <- p + ggplot2::geom_tile(
      ggplot2::aes(fill = .data[[fill_col]]),
      width = .985, height = .985, colour = "white", linewidth = .16)
  }
  if (annotate) {
    cols <- .sc_palette(levels(groups$group), group_palette)
    strip <- .008 * if (heat) ymax else xmax
    p <- p + ggplot2::annotate("rect",
      xmin = if (heat) g$pos - .46 else .43 - strip, xmax = if (heat) g$pos + .46 else .43,
      ymin = if (heat) -ymax - .57 - strip else -g$pos - .46,
      ymax = if (heat) -ymax - .57 else -g$pos + .46,
      fill = unname(cols[g$labels]))
  }
  p + fill +
    .prism_branch_layer(x, TRUE, ymax) + .prism_branch_layer(y, FALSE, xmax) +
    ggplot2::scale_x_continuous(NULL, breaks = x$pos, labels = x$labels,
      expand = ggplot2::expansion(add = .05), sec.axis = .prism_second_axis(x, 1)) +
    ggplot2::scale_y_continuous(NULL, breaks = -y$pos, labels = y$labels,
      expand = ggplot2::expansion(add = .05), sec.axis = .prism_second_axis(y, -1)) +
    theme_prism(base_size) +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
      axis.text.x.bottom = ggplot2::element_text(angle = angle,
        size = base_size * if (xmax > 32) .7 else .87, hjust = if (angle == 0) .5 else 1,
        vjust = if (abs(angle) == 90) .5 else 1),
      axis.text.x.top = ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 4)),
      axis.text.y.right = ggplot2::element_text(face = "bold", angle = -90, hjust = .5,
        margin = ggplot2::margin(l = 4)))
}
