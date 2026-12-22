.ic2_test_reduction_ids <- function(x, name) {
  path <- x@modalities$rna$reductions[[name]]$cell_embeddings
  emb <- iCellR:::.ic2_h5_read_dense(path)
  rownames(emb)
}

.ic2_test_assay_ids <- function(x, assay) {
  handles <- iCellR:::.ic2_get_assay_handles(x, "rna", assay)
  unique(unlist(lapply(handles, function(h) {
    iCellR:::.ic2_enrich_handle(h, load_dimnames = TRUE)$cell_ids
  }), use.names = FALSE))
}

test_that("clust.rm drops cells from metadata, reductions, and assays", {
  set.seed(1)
  n_cells <- 80L
  n_genes <- 30L
  mat <- Matrix::Matrix(
    matrix(rpois(n_genes * n_cells, 4), nrow = n_genes, ncol = n_cells),
    sparse = TRUE
  )
  mat[1:10, 1:40] <- mat[1:10, 1:40] + 6L
  mat[11:20, 41:80] <- mat[11:20, 41:80] + 6L
  rownames(mat) <- paste0("g", seq_len(n_genes))
  colnames(mat) <- paste0("c", seq_len(n_cells))

  out <- tempfile("icellr-clust-rm-")
  obj <- make.obj(mat, out.dir = out, project_name = "rm", verbose = FALSE, overwrite = TRUE)
  obj <- qc.stats(obj, verbose = FALSE)
  obj <- norm.data(obj, verbose = FALSE)
  obj <- run.pca(obj, method = "features", features = rownames(mat), npcs = 8, verbose = FALSE)
  obj <- run.umap(obj, dims = 1:4, n_neighbors = 10, verbose = FALSE)
  obj <- run.clustering(obj, method = "kmeans", n.clust = 4, use = "pca", verbose = FALSE)

  drop <- as.character(sort(unique(obj@cell_data$cluster_id))[[1L]])
  drop_ids <- rownames(obj@cell_data)[as.character(obj@cell_data$cluster_id) == drop]
  keep_ids <- setdiff(rownames(obj@cell_data), drop_ids)
  expect_true(length(drop_ids) > 0L)
  expect_true(length(keep_ids) >= 2L)

  obj <- clust.rm(obj, clust.to.rm = drop, verbose = FALSE)

  expect_equal(sort(rownames(obj@cell_data)), sort(keep_ids))
  expect_false(any(drop_ids %in% rownames(obj@cell_data)))
  expect_equal(sort(.ic2_test_reduction_ids(obj, "umap")), sort(keep_ids))
  expect_equal(sort(.ic2_test_reduction_ids(obj, "pca")), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(obj, "counts")), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(obj, "data")), sort(keep_ids))
  expect_false(any(drop_ids %in% .ic2_test_reduction_ids(obj, "umap")))
  expect_false(any(drop_ids %in% .ic2_test_assay_ids(obj, "counts")))
  expect_false(any(drop_ids %in% .ic2_test_assay_ids(obj, "data")))
})
