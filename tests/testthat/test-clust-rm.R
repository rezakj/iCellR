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

  reopened <- open.soda(obj@storage$root_dir, verbose = FALSE)
  expect_equal(sort(rownames(reopened@cell_data)), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(reopened, "counts")), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(reopened, "data")), sort(keep_ids))
})

test_that("clust.rm subsets an external on-disk counts assay into the SODA", {
  skip_if_not_installed("hdf5r")
  set.seed(2)
  n_cells <- 60L
  n_genes <- 24L
  mat <- Matrix::Matrix(
    matrix(rpois(n_genes * n_cells, 4), nrow = n_genes, ncol = n_cells),
    sparse = TRUE
  )
  rownames(mat) <- paste0("g", seq_len(n_genes))
  colnames(mat) <- paste0("c", seq_len(n_cells))

  seed_dir <- tempfile("icellr-clust-rm-seed-")
  seed <- make.obj(mat, out.dir = seed_dir, project_name = "seed", verbose = FALSE, overwrite = TRUE)
  seed_h5 <- iCellR:::.ic2_get_assay_handles(seed, "rna", "counts")[[1]]$path
  expect_true(file.exists(seed_h5))

  base <- tempfile("icellr-clust-rm-ptr-")
  dir.create(file.path(base, "raw"), recursive = TRUE)
  raw_h5 <- file.path(base, "raw", "counts.h5")
  expect_true(file.copy(seed_h5, raw_h5))
  raw_md5 <- unname(tools::md5sum(raw_h5))

  samp <- load10x(
    raw_h5,
    output = "virtual",
    sample.id = "counts",
    h5.file = file.path(base, "import", "counts_tenx_meta.json"),
    overwrite = TRUE,
    verbose = FALSE
  )
  obj <- make.obj(
    samp,
    out.dir = file.path(base, "proj"),
    project_name = "ptr",
    copy.raw = FALSE,
    verbose = FALSE,
    overwrite = TRUE
  )
  obj <- qc.stats(obj, verbose = FALSE)
  obj <- norm.data(obj, verbose = FALSE)
  feats <- head(
    iCellR:::.ic2_enrich_handle(
      iCellR:::.ic2_get_assay_handles(obj, "rna", "counts")[[1]],
      load_dimnames = TRUE
    )$feature_ids,
    40
  )
  obj <- run.pca(obj, method = "features", features = feats, npcs = 6, verbose = FALSE)
  obj <- run.umap(obj, dims = 1:4, n_neighbors = 10, verbose = FALSE)
  obj <- run.clustering(obj, method = "kmeans", n.clust = 3, use = "pca", verbose = FALSE)

  h <- iCellR:::.ic2_get_assay_handles(obj, "rna", "counts")[[1]]
  expect_false(startsWith(
    normalizePath(h$path, winslash = "/", mustWork = TRUE),
    paste0(normalizePath(obj@storage$root_dir, winslash = "/"), "/")
  ))

  drop <- "2"
  drop_ids <- rownames(obj@cell_data)[as.character(obj@cell_data$cluster_id) == drop]
  keep_ids <- setdiff(rownames(obj@cell_data), drop_ids)
  expect_true(length(drop_ids) > 0L)
  expect_true(length(keep_ids) >= 2L)

  raw_dir <- dirname(raw_h5)
  Sys.chmod(raw_dir, mode = "0555")
  on.exit(Sys.chmod(raw_dir, mode = "0755"), add = TRUE)
  expect_false(file.access(raw_dir, 2L) == 0L)

  obj <- clust.rm(obj, clust.to.rm = 2, verbose = FALSE)

  expect_equal(sort(rownames(obj@cell_data)), sort(keep_ids))
  expect_equal(sort(.ic2_test_reduction_ids(obj, "umap")), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(obj, "counts")), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(obj, "data")), sort(keep_ids))
  expect_identical(unname(tools::md5sum(raw_h5)), raw_md5)
  expect_false(file.exists(paste0(raw_h5, ".clust-rm-tmp")))

  counts_path <- iCellR:::.ic2_get_assay_handles(obj, "rna", "counts")[[1]]$path
  expect_true(startsWith(
    normalizePath(counts_path, winslash = "/", mustWork = TRUE),
    paste0(normalizePath(obj@storage$root_dir, winslash = "/"), "/")
  ))

  Sys.chmod(raw_dir, mode = "0755")
  reopened <- open.soda(obj@storage$root_dir, verbose = FALSE)
  expect_equal(sort(rownames(reopened@cell_data)), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(reopened, "counts")), sort(keep_ids))
  expect_equal(sort(.ic2_test_assay_ids(reopened, "data")), sort(keep_ids))
})
