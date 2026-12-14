#' Simulated cells or marker tables for reproducible examples
#'
#' @param type Return individual cells or an independent mock DE table.
#' @param n Approximate number of cells (minimum 120). Ignored for markers.
#' @param seed An integer seed, local to this call.
#' @details The coordinates, expression, effect sizes and P values are
#' simulated for graphics demonstrations. No inference should be drawn.
#' Cell expression values are on a log1p scale. The marker table includes
#' positive and negative effects and detection fractions between 0 and 1.
#' @return A data frame.
#' @examples
#' head(sc_demo())
#' head(sc_demo("markers"))
#' @export
sc_demo <- function(type = c("cells", "markers"), n = 1800L, seed = 72L) {
  type <- match.arg(type)
  withr::with_seed(seed, .sc_simulate(type, n))
}

.sc_simulate <- function(type, n) {
  groups <- c("CD4 T", "CD8 T", "NK", "B", "Mono", "Platelet")
  genes <- list(c("CD3D", "IL7R", "LTB"), c("CD8A", "GZMK", "CCL5"),
                c("NKG7", "GNLY", "KLRD1"), c("MS4A1", "CD79A", "CD74"),
                c("LYZ", "S100A8", "FCN1"), c("PPBP", "PF4", "GP9"))
  if (type == "markers") {
    return(do.call(rbind, lapply(seq_along(groups), function(i) {
      gene <- c(unlist(genes, use.names = FALSE), sprintf("G%03d", 1:175))
      k <- length(gene)
      fc <- stats::rt(k, df = 4) * .51
      fc <- sign(fc) * pmin(abs(fc), stats::runif(k, 1.1, 2.1))
      fc[gene %in% genes[[i]]] <- stats::runif(3, 2.15, 3.7)
      fc[gene %in% genes[[i %% length(groups) + 1L]]] <- -stats::runif(3, 1.94, 2.93)
      baseline <- stats::rnorm(k, -.72, 1.05)
      p <- 2 * stats::pnorm(-abs(fc) / stats::runif(k, .10, .43))
      data.frame(gene, cluster = factor(groups[i], groups), avg_log2FC = fc,
        pct.1 = stats::plogis(baseline + .68 * fc + stats::rnorm(k, 0, .4)),
        pct.2 = stats::plogis(baseline - .68 * fc + stats::rnorm(k, 0, .4)),
        p_val = p, p_val_adj = stats::p.adjust(p, "BH"))
    })))
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 120 || n != floor(n))
    stop("'n' must be an integer of at least 120.", call. = FALSE)
  count <- as.vector(stats::rmultinom(1L, n - 48L, c(.29, .18, .12, .15, .20, .06))) + 8L
  i <- rep(seq_along(groups), count)
  a <- stats::rnorm(n)
  b <- stats::rnorm(n)
  theta <- c(.5, -.82, .94, -.28, -.67, .36)[i]
  u <- tanh(a / 2.25) * c(3.95, 2.9, 2.55, 2.25, 3.4, 1.45)[i]
  v <- b * c(.73, .5, .46, .69, .84, .29)[i] * exp(-.12 * a^2) +
    c(.15, -.21, .12, .19, -.20, .24)[i] * u^2
  x <- c(-4.3, -.9, 2.5, 4.8, -2.65, 5.85)[i] + u * cos(theta) - v * sin(theta)
  y <- c(2.6, 1.8, 2.6, -1.5, -3.3, -4.65)[i] + u * sin(theta) + v * cos(theta)
  s <- unlist(lapply(seq_along(groups), function(j)
    sample.int(4, count[j], replace = TRUE,
      prob = exp(seq(-1, 1, length.out = 4) * c(-.8, .37, .7, -.32, .62, -.25)[j]))))
  d <- data.frame(.cell = sprintf("Cell%05d", seq_len(n)), cluster = factor(groups[i], groups),
    seurat_clusters = factor(i - 1L), sample = factor(paste0("S", s)), orig.ident = factor(paste0("S", s)),
    condition = factor(ifelse(s <= 2, "Baseline", "Stimulated"), c("Baseline", "Stimulated")),
    UMAP_1 = x, UMAP_2 = y)
  for (j in seq_along(genes)) for (f in genes[[j]]) {
    signal <- (i == j) * stats::runif(1, 1.2, 5.9)
    if (f == "CD3D") signal <- signal + 2.6 * (i == 2)
    if (f %in% c("NKG7", "CCL5")) signal <- signal + 1.5 * (i %in% 2:3)
    if (f == "CD74") signal <- signal + 1.3 * (i == 5)
    rate <- stats::runif(1, .025, .34) + signal * exp(.42 * a + .17 * b + .12 * (s > 2))
    d[[f]] <- log1p(stats::rpois(n, rate))
  }
  rownames(d) <- d$.cell
  d[sample.int(n), , drop = FALSE]
}
