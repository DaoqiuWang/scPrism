#' A common theme for single-cell plots
#'
#' @param base_size Base text size in points.
#' @param base_family Font family available on the drawing device.
#' @return A ggplot2 theme. No global options are changed.
#' @examples
#' ggplot2::ggplot(iris, ggplot2::aes(Sepal.Length, Sepal.Width)) +
#'   ggplot2::geom_point() + theme_prism()
#' @export
theme_prism <- function(base_size = 11, base_family = "") {
  ink <- "#20334B"
  muted <- "#566B80"
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = ink),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title.position = "plot", plot.caption.position = "plot",
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.24),
        margin = ggplot2::margin(b = 5)),
      plot.subtitle = ggplot2::element_text(colour = muted, margin = ggplot2::margin(b = 12)),
      plot.caption = ggplot2::element_text(colour = muted, hjust = 0, margin = ggplot2::margin(t = 9)),
      plot.margin = ggplot2::margin(12, 14, 10, 12),
      axis.text = ggplot2::element_text(colour = ink, size = ggplot2::rel(.87)),
      axis.title = ggplot2::element_text(colour = muted, size = ggplot2::rel(.96)),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 7)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 7)),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid = ggplot2::element_line(colour = "#DFE7EE", linewidth = .27),
      panel.spacing = grid::unit(1, "lines"),
      strip.text = ggplot2::element_text(face = "bold", colour = ink, size = ggplot2::rel(.96),
        margin = ggplot2::margin(5, 4, 5, 4)),
      strip.background = ggplot2::element_rect(fill = "#F1F5F7", colour = NA),
      legend.title = ggplot2::element_text(size = ggplot2::rel(.9), face = "bold"),
      legend.text = ggplot2::element_text(size = ggplot2::rel(.84), colour = ink),
      legend.key = ggplot2::element_blank(), legend.key.height = grid::unit(4.8, "mm")
    )
}

#' Assign a consistent colour to each group
#'
#' @param groups Unique group names in display order.
#' @param palette Optional colours, named by group or given in display order.
#' @return A named vector. Pass the same vector to multiple plots or subsets.
#' @examples
#' prism_palette(c("T", "B", "NK"))
#' @export
prism_palette <- function(groups, palette = NULL) {
  groups <- as.character(groups)
  if (!length(groups) || anyNA(groups) || any(!nzchar(groups)) || anyDuplicated(groups))
    stop("Supply distinct, non-empty group names.", call. = FALSE)
  n <- length(groups)
  if (is.null(palette)) {
    palette <- c("#2876AD", "#D76943", "#16887D", "#8664AC", "#C59829",
                 "#B44D7B", "#4A9CBB", "#78984C", "#7C4F45", "#435584",
                 "#DC8D89", "#517880")
    if (n > length(palette))
      palette <- grDevices::hcl.colors(n, palette = "Dark 3")
  }
  if (!is.character(palette) || length(palette) < n)
    stop("Provide at least ", n, " colours in 'palette'.", call. = FALSE)
  if (!is.null(names(palette))) {
    if (anyDuplicated(names(palette))) stop("Duplicate palette names.", call. = FALSE)
    absent <- setdiff(groups, names(palette))
    if (length(absent)) stop("Missing palette colours for: ", paste(absent, collapse = ", "), call. = FALSE)
    palette <- palette[groups]
  }
  out <- stats::setNames(palette[seq_len(n)], groups)
  if (anyNA(out)) stop("Palette contains missing colours.", call. = FALSE)
  grDevices::col2rgb(out)
  out
}

.sc_palette <- prism_palette
