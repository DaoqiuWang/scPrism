# Construct only the columns a plot needs. Treat cell names as keys throughout.
.sc_column <- function(meta, column) {
  if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column))
    stop("Specify one metadata column by name.", call. = FALSE)
  if (column == "ident" && !column %in% names(meta)) {
    key <- intersect(c("cluster", "seurat_clusters", "celltype", "cell_type"), names(meta))
    if (length(key)) column <- key[1L]
  }
  if (!column %in% names(meta)) stop("Missing metadata column: ", column, call. = FALSE)
  x <- meta[[column]]
  if (!is.atomic(x) || !is.null(dim(x)) || anyNA(x) || any(!nzchar(as.character(x))))
    stop("Missing or invalid levels in '", column, "'.", call. = FALSE)
  if (is.factor(x)) droplevels(x) else factor(x, levels = unique(x))
}

.sc_reduce <- function(meta, reduction, dims) {
  if (length(reduction) == 2L) {
    cols <- reduction
  } else {
    # Match UMAP_1, UMAP1, umap.1 and analogous conventions.
    clean <- function(x) tolower(gsub("[._ -]", "", x))
    wanted <- paste0(clean(reduction), dims)
    found <- clean(names(meta))
    idx <- match(wanted, found)
    if (anyNA(idx) && clean(reduction) == "pca") idx <- match(paste0("pc", dims), found)
    if (anyNA(idx))
      stop("Missing coordinates for '", reduction, "'. Supply two column names as reduction.", call. = FALSE)
    if (any(duplicated(found) & found %in% found[idx]))
      stop("Ambiguous coordinates. Specify both column names.", call. = FALSE)
    cols <- names(meta)[idx]
  }
  if (anyDuplicated(cols) || !all(cols %in% names(meta)))
    stop("Specify two distinct coordinate columns.", call. = FALSE)
  meta[, cols, drop = FALSE]
}

.sc_values <- function(object, features, assay, layer, cells) {
  assay <- if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay
  if (!assay %in% SeuratObject::Assays(object)) stop("Unknown assay: ", assay, call. = FALSE)
  a <- object[[assay]]
  missing <- setdiff(features, rownames(a))
  if (length(missing)) stop("Missing features: ", paste(missing, collapse = ", "), call. = FALSE)
  if ("LayerData" %in% getNamespaceExports("SeuratObject")) {
    layers <- SeuratObject::Layers(a, search = NA)
    if (!layer %in% layers)
      stop("Layer '", layer, "' unavailable. Found: ", paste(layers, collapse = ", "),
           ". For split layers, use JoinLayers() before plotting.", call. = FALSE)
    mat <- SeuratObject::LayerData(a, layer = layer, features = features)
  } else {
    mat <- SeuratObject::GetAssayData(a, slot = layer)
  }
  if (!all(features %in% rownames(mat))) stop("Features missing in layer '", layer, "': ",
    paste(setdiff(features, rownames(mat)), collapse = ", "), call. = FALSE)
  if (!all(cells %in% colnames(mat))) stop("Selected assay layer lacks some cells. Subset or join layers first.", call. = FALSE)
  t(as.matrix(mat[features, cells, drop = FALSE]))
}

.sc_cells <- function(object, features = NULL, group_by = NULL, split_by = NULL,
                      reduction = NULL, assay = NULL, layer = "data", dims = c(1, 2)) {
  seurat <- inherits(object, "Seurat")
  if (seurat) {
    if (!requireNamespace("SeuratObject", quietly = TRUE))
      stop("Please install SeuratObject to use a Seurat object.", call. = FALSE)
    meta <- object[[]]
    meta[["ident"]] <- SeuratObject::Idents(object)[rownames(meta)]
  } else if (is.data.frame(object)) {
    meta <- as.data.frame(object)
  } else stop("Expected a Seurat object or a data frame with one row per cell.", call. = FALSE)
  if (!nrow(meta) || anyDuplicated(names(meta))) stop("Cell table must be nonempty with unique column names.", call. = FALSE)
  cells <- rownames(meta)
  ids <- if (!seurat && ".cell" %in% names(meta)) as.character(meta[[".cell"]]) else cells
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Cell IDs must be unique and nonempty.", call. = FALSE)
  out <- data.frame(.cell = ids, row.names = cells, stringsAsFactors = FALSE)
  if (!is.null(group_by)) out$.group <- .sc_column(meta, group_by)
  if (!is.null(split_by)) out$.split <- .sc_column(meta, split_by)
  if (!is.null(reduction)) {
    if (!is.character(reduction) || !length(reduction) %in% 1:2 || anyNA(reduction) || any(!nzchar(reduction)) ||
        !is.numeric(dims) || length(dims) != 2L || any(!is.finite(dims)) ||
        any(dims < 1 | dims != floor(dims)) || anyDuplicated(dims))
      stop("Specify a reduction and two distinct positive dimension indices.", call. = FALSE)
    if (seurat) {
      if (length(reduction) != 1L || !reduction %in% SeuratObject::Reductions(object))
        stop("Unknown reduction. Available: ", paste(SeuratObject::Reductions(object), collapse = ", "), call. = FALSE)
      m <- SeuratObject::Embeddings(object[[reduction]])
      if (!all(cells %in% rownames(m)) || max(dims) > ncol(m))
        stop("Missing cells or dimensions in the requested embedding.", call. = FALSE)
      xy <- m[cells, dims, drop = FALSE]
    } else xy <- .sc_reduce(meta, reduction, dims)
    out$.x <- xy[, 1]
    out$.y <- xy[, 2]
    if (!is.numeric(out$.x) || !is.numeric(out$.y) || any(!is.finite(out$.x)) || any(!is.finite(out$.y)))
      stop("Embedding coordinates must be finite numbers.", call. = FALSE)
  }
  if (!is.null(features)) {
    if (!is.character(features) || anyNA(features) || any(!nzchar(features)) ||
        any(features %in% c(".cell", ".group", ".split", ".x", ".y")))
      stop("Specify nonempty feature names without reserved fields.", call. = FALSE)
    features <- unique(unname(features))
    from_meta <- intersect(features, names(meta))
    other <- setdiff(features, from_meta)
    if (length(other)) {
      if (!seurat) stop("Missing features: ", paste(other, collapse = ", "), call. = FALSE)
      expr <- .sc_values(object, other, assay, layer, cells)
    }
    for (f in features) {
      x <- if (f %in% from_meta) meta[[f]] else expr[, f]
      if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)))
        stop("Feature '", f, "' must contain finite numeric values.", call. = FALSE)
      out[[f]] <- x
    }
  }
  out
}
