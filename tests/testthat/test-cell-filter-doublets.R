library(iCellR)

.ic2_test_filter_obj <- function(cd, root = tempfile("soda_filt_")) {
  dir.create(file.path(root, "metadata", "qc"), recursive = TRUE, showWarnings = FALSE)
  obj <- methods::new("iCellR")
  obj@cell_data <- cd
  obj@misc <- list(n_cells = nrow(cd), initialized_modality = "rna", n_features = 0L)
  obj@storage <- list(
    root_dir = root,
    metadata_paths = list(
      cell_data = file.path(root, "metadata", "cell_data.tsv")
    )
  )
  obj@modalities <- list(
    rna = list(assays = list(counts = list()), active_assay = "counts")
  )
  obj@params <- list(qc = list())
  obj
}

.ic2_test_cd <- function(with_doublets = TRUE) {
  cd <- data.frame(
    mito.percent = c(0.01, 0.02, 0.05, 0.20, 0.03),
    nGenes = c(500L, 800L, 1200L, 300L, 900L),
    UMIs = c(2000L, 4000L, 6000L, 400L, 3500L),
    row.names = paste0("c", 1:5),
    stringsAsFactors = FALSE
  )
  if (isTRUE(with_doublets)) {
    cd$doublet.score <- c(0.1, 0.9, 0.4, 0.2, 0.8)
    cd$doublet <- c("singlet", "Doublet", "singlet", "singlet", "doublet")
  }
  cd
}

.ic2_write_test_doublets_tsv <- function(root, scores, calls) {
  path <- file.path(root, "metadata", "qc", "doublets.tsv")
  utils::write.table(
    data.frame(
      cell_id = paste0("c", seq_along(scores)),
      doublet.score = scores,
      doublet = calls,
      stringsAsFactors = FALSE
    ),
    file = path, sep = "\t", quote = FALSE, row.names = FALSE
  )
  path
}

test_that("cell.filter defaults leave all cells when QC limits are open", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(FALSE))
  out <- cell.filter(obj, verbose = FALSE)
  expect_identical(nrow(out@cell_data), 5L)
  expect_true(is.na(out@misc$my.filters$max.doublet.score))
  expect_false(isTRUE(out@misc$my.filters$remove.called.doublets))
})

test_that("max.doublet.score requires doublets when neither cell_data nor tsv", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(FALSE))
  expect_error(
    cell.filter(obj, max.doublet.score = 0.5, verbose = FALSE),
    "doublets.tsv|run.doublets"
  )
})

test_that("remove.called.doublets requires doublets when neither cell_data nor tsv", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(FALSE))
  expect_error(
    cell.filter(obj, remove.called.doublets = TRUE, verbose = FALSE),
    "doublets.tsv|run.doublets"
  )
})

test_that("max.doublet.score keeps cells with score <= threshold", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(TRUE))
  out <- cell.filter(obj, max.doublet.score = 0.5, verbose = FALSE)
  expect_identical(sort(rownames(out@cell_data)), c("c1", "c3", "c4"))
  expect_equal(out@misc$my.filters$max.doublet.score, 0.5)
})

test_that("remove.called.doublets is case-insensitive", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(TRUE))
  out <- cell.filter(obj, remove.called.doublets = TRUE, verbose = FALSE)
  expect_identical(sort(rownames(out@cell_data)), c("c1", "c3", "c4"))
  expect_true(isTRUE(out@misc$my.filters$remove.called.doublets))
})

test_that("both doublet gates AND with each other and QC", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(TRUE))
  ## c2 score 0.9 + called doublet; c5 score 0.8 + called; c4 high mito
  out <- cell.filter(
    obj,
    max.mito = 0.1,
    max.doublet.score = 0.5,
    remove.called.doublets = TRUE,
    verbose = FALSE
  )
  expect_identical(sort(rownames(out@cell_data)), c("c1", "c3"))
})

test_that("cell.filter loads metadata/qc/doublets.tsv when cell_data lacks cols", {
  obj <- .ic2_test_filter_obj(.ic2_test_cd(FALSE))
  .ic2_write_test_doublets_tsv(
    obj@storage$root_dir,
    scores = c(0.1, 0.9, 0.4, 0.2, 0.8),
    calls = c("singlet", "Doublet", "singlet", "singlet", "doublet")
  )
  expect_false("doublet" %in% colnames(obj@cell_data))
  out <- cell.filter(obj, remove.called.doublets = TRUE, verbose = FALSE)
  expect_identical(sort(rownames(out@cell_data)), c("c1", "c3", "c4"))
  expect_true("doublet" %in% colnames(out@cell_data))
  ## Persisted into canonical cell_data.tsv
  expect_true(file.exists(file.path(obj@storage$root_dir, "metadata", "cell_data.tsv")))
})

test_that(".ic2_soda_path_abs strips accidental soda-folder prefix", {
  root <- file.path(tempfile("proj_"), "Demo.soda")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  got <- iCellR:::`.ic2_soda_path_abs`(root, "Demo.soda/metadata/cell_data.tsv")
  expect_identical(
    normalizePath(got, winslash = "/", mustWork = FALSE),
    normalizePath(file.path(root, "metadata", "cell_data.tsv"), winslash = "/", mustWork = FALSE)
  )
})
