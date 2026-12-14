test_that("table keys, coordinate choices and ordering are preserved", {
  d <- sc_demo(n = 145)
  x <- .sc_cells(d, c("IL7R", "LYZ"), "ident", "sample", "umap", dims = c(2, 1))
  expect_identical(x$.cell, d$.cell)
  expect_identical(x$.x, d$UMAP_2)
  expect_identical(x$.y, d$UMAP_1)
  expect_identical(x$.group, d$cluster)
  expect_identical(x$.split, d$sample)
  expect_identical(x$LYZ, d$LYZ)
  expect_identical(.sc_cells(d, reduction = c("LYZ", "NKG7"))$.x, d$LYZ)
  expect_error(.sc_cells(d, "absent"), "absent")
  expect_error(.sc_cells(d, reduction = "absent"), "coordinates")
  expect_error(.sc_cells(d, group_by = "absent"), "metadata")
  expect_error(.sc_cells(d, "sample"), "numeric")
  expect_error(.sc_cells(d, reduction = "umap", dims = c(1, 1)), "indices")
  d$.cell[2] <- d$.cell[1]
  expect_error(.sc_cells(d), "unique")
})

test_that("simulation and point jitter have local seeds", {
  set.seed(223)
  state <- .Random.seed
  d <- sc_demo(n = 124)
  expect_equal(nrow(d), 124)
  expect_identical(d, sc_demo(n = 124))
  expect_identical(.Random.seed, state)
  p <- marker_effect_plot(sc_demo("markers"), point_layout = "jitter")
  expect_identical(.Random.seed, state)
  expect_true(all(abs(p$data$.smv_x - p$data$.smv_group_position) <= .18))
})

test_that("Seurat input uses the requested features and aligns metadata by cell", {
  skip_if_not_installed("SeuratObject")
  e <- new.env()
  utils::data("pbmc_small", package = "SeuratObject", envir = e)
  obj <- e$pbmc_small
  d <- .sc_cells(obj, c("MS4A1", "nCount_RNA", "CD79A"), "ident",
                 "groups", "tsne", "RNA", "data")
  expect_identical(d$.cell, colnames(obj))
  expect_equal(d$.x, unname(SeuratObject::Embeddings(obj[["tsne"]])[, 1]))
  expect_equal(d$nCount_RNA, obj[[]]$nCount_RNA)
  expect_equal(as.character(d$.group), as.character(SeuratObject::Idents(obj)))
  expect_error(.sc_cells(obj, "MS4A1", assay = "unknown"), "assay")
  s <- expression_summary(obj, "MS4A1", transform = "mean")
  by_group <- tapply(expm1(d$MS4A1), d$.group, mean)
  expect_equal(s$value, as.numeric(by_group))
  expect_identical(SeuratObject::DefaultAssay(obj), "RNA")
})

test_that("a modern count-only Seurat assay is read by exact layer", {
  skip_if_not_installed("SeuratObject", minimum_version = "5.0.0")
  m <- matrix(1:20, 4, dimnames = list(LETTERS[1:4], paste0("cell", 1:5)))
  assay <- SeuratObject::CreateAssay5Object(counts = Matrix::Matrix(m, sparse = TRUE))
  obj <- SeuratObject::CreateSeuratObject(assay, assay = "RNA")
  d <- .sc_cells(obj, features = c("C", "A"), layer = "counts")
  expect_equal(d$C, unname(m["C", ]))
  expect_equal(d$A, unname(m["A", ]))
  expect_error(.sc_cells(obj, "C", layer = "data"), "unavailable")
})
