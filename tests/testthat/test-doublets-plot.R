library(iCellR)

.ic2_test_dbl_plot_obj <- function(root = tempfile("soda_dblplot_")) {
  dir.create(file.path(root, "metadata", "qc"), recursive = TRUE, showWarnings = FALSE)
  set.seed(1L)
  n <- 80L
  cd <- data.frame(
    condition_id = rep(c("A", "B"), length.out = n),
    nGenes = as.numeric(sample(400:3000, n, replace = TRUE)),
    UMIs = as.numeric(sample(800:40000, n, replace = TRUE)),
    mito.percent = runif(n, 0, 0.08),
    doublet.score = runif(n),
    doublet = ifelse(runif(n) < 0.1, "doublet", "singlet"),
    row.names = paste0("c", seq_len(n)),
    stringsAsFactors = FALSE
  )
  obj <- methods::new("iCellR")
  obj@cell_data <- cd
  obj@misc <- list(n_cells = n, initialized_modality = "rna", n_features = 0L)
  obj@storage <- list(
    root_dir = root,
    metadata_paths = list(cell_data = file.path(root, "metadata", "cell_data.tsv"))
  )
  obj@modalities <- list(
    rna = list(assays = list(counts = list()), active_assay = "counts")
  )
  obj@params <- list(qc = list())
  obj
}

test_that("doublets.plot writes png 2x2 when scores present", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggpubr")
  obj <- .ic2_test_dbl_plot_obj()
  out_dir <- file.path(tempdir(), paste0("dblplot_", as.integer(Sys.time())))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  written <- doublets.plot(
    obj,
    out.name = file.path(out_dir, "plot_doublets"),
    format = "png",
    width = 10, height = 9, dpi = 72,
    verbose = FALSE
  )
  expect_true(file.exists(written[["png"]]))
  expect_gt(file.info(written[["png"]])$size, 1000)
})

test_that("doublets.plot loads doublets.tsv when cell_data lacks scores", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggpubr")
  obj <- .ic2_test_dbl_plot_obj()
  root <- obj@storage$root_dir
  ## Strip cols; write sidecar
  obj@cell_data$doublet.score <- NULL
  obj@cell_data$doublet <- NULL
  utils::write.table(
    data.frame(
      cell_id = rownames(obj@cell_data),
      doublet.score = runif(nrow(obj@cell_data)),
      doublet = "singlet",
      stringsAsFactors = FALSE
    ),
    file = file.path(root, "metadata", "qc", "doublets.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  out_dir <- file.path(tempdir(), paste0("dblplot_tsv_", as.integer(Sys.time())))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  written <- doublets.plot(
    obj,
    out.name = file.path(out_dir, "plot_doublets"),
    format = "png",
    width = 10, height = 9, dpi = 72,
    verbose = FALSE
  )
  expect_true(file.exists(written[["png"]]))
})

test_that("doublets.plot errors without scores or tsv", {
  obj <- .ic2_test_dbl_plot_obj()
  obj@cell_data$doublet.score <- NULL
  obj@cell_data$doublet <- NULL
  expect_error(
    doublets.plot(obj, out.name = tempfile(), format = "png", verbose = FALSE),
    "Missing columns|doublets.tsv|run.doublets"
  )
})
