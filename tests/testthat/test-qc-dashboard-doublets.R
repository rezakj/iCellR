test_that("UMI box uses UMIs column and classic ylab (2x2 QC)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggpubr")

  set.seed(1L)
  n <- 120L
  cond <- rep(c("A", "B"), length.out = n)
  df <- data.frame(
    cell_id = paste0("c", seq_len(n)),
    condition_id = factor(cond, levels = c("A", "B")),
    nGenes = as.numeric(sample(500:4000, n, replace = TRUE)),
    UMIs = as.numeric(sample(1000:50000, n, replace = TRUE)),
    mito.percent = runif(n, 0, 0.1),
    stringsAsFactors = FALSE
  )

  ink <- "#1F1F1F"
  mute <- "#6E6E6E"
  theme_qc <- iCellR:::`.ic2_qc_dash_theme`(ink, mute, n_cond = 2L)

  box_u <- iCellR:::`.ic2_qc_dash_box`(
    df, yvar = "UMIs", ylab = "number of UMIs per cell",
    title = "UMIs / cell", cut = NULL, theme_qc = theme_qc, ink = ink, n_cond = 2L
  )
  expect_true(inherits(box_u, "ggplot"))
  expect_identical(box_u$labels$y, "number of UMIs per cell")
  built_u <- ggplot2::ggplot_build(box_u)
  y_rng <- range(built_u$data[[1]]$y, na.rm = TRUE)
  expect_gt(diff(y_rng), 0)
  ## Mapped values must track UMIs, not nGenes
  expect_equal(y_rng, range(df$UMIs, na.rm = TRUE), tolerance = 1e-6)
  expect_false(isTRUE(all.equal(y_rng, range(df$nGenes, na.rm = TRUE))))
})

test_that("qc.dashboard static write is classic 2x2 even if doublet cols present", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggpubr")

  set.seed(2L)
  n <- 80L
  df <- data.frame(
    cell_id = paste0("c", seq_len(n)),
    condition_id = factor(rep(c("X", "Y"), length.out = n), levels = c("X", "Y")),
    nGenes = as.numeric(sample(400:3000, n, replace = TRUE)),
    UMIs = as.numeric(sample(800:40000, n, replace = TRUE)),
    mito.percent = runif(n, 0, 0.08),
    doublet.score = runif(n),
    doublet = ifelse(runif(n) < 0.1, "doublet", "singlet"),
    stringsAsFactors = FALSE
  )
  filters <- list(
    min_genes = 200, min_umis = 500, max_mito = 0.1
  )
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  iCellR:::`.ic2_qc_dash_write_static`(
    df, filters, file = tmp, format = "png",
    width = 10, height = 8, dpi = 72
  )
  expect_true(file.exists(tmp))
  expect_gt(file.info(tmp)$size, 1000)
})
