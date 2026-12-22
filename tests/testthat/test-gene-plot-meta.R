library(iCellR)

test_that("gene.plot resolves meta: and auto cell_data matches", {
  meta <- data.frame(
    nGenes = c(100, 200, 300),
    UMIs = c(1000, 2000, 3000),
    mito.percent = c(0.01, 0.02, 0.03),
    doublet.score = c(0.1, 0.5, 0.9),
    doublet = c("singlet", "doublet", "singlet"),
    cluster_id = c("1", "2", "1"),
    row.names = paste0("c", 1:3),
    stringsAsFactors = FALSE
  )

  spec <- iCellR:::`.ic2_gene_plot_resolve_ids`(
    c("meta:nGenes", "UMIs", "mito.percent", "meta:doublet.score", "CD3D"),
    meta
  )
  expect_identical(spec$source, c("meta", "meta", "meta", "meta", "assay"))
  expect_identical(spec$key, c("nGenes", "UMIs", "mito.percent", "doublet.score", "CD3D"))
  expect_false(any(spec$discrete[1:4]))
  expect_false(spec$discrete[5])

  spec_d <- iCellR:::`.ic2_gene_plot_resolve_ids`("meta:doublet", meta)
  expect_true(spec_d$discrete[1])
  expect_identical(spec_d$label[1], "doublet")

  ## Auto: exact column match preferred over gene
  spec_auto <- iCellR:::`.ic2_gene_plot_resolve_ids`("nGenes", meta)
  expect_identical(spec_auto$source[1], "meta")
})

test_that("forced meta: missing column errors clearly", {
  meta <- data.frame(nGenes = 1:3, row.names = paste0("c", 1:3))
  expect_error(
    iCellR:::`.ic2_gene_plot_resolve_ids`("meta:not_a_column", meta),
    "not found in cell_data"
  )
})

test_that("discrete + continuous mix is rejected by resolve rules used in gene.plot", {
  meta <- data.frame(
    nGenes = 1:3,
    doublet = c("singlet", "doublet", "singlet"),
    row.names = paste0("c", 1:3),
    stringsAsFactors = FALSE
  )
  spec <- iCellR:::`.ic2_gene_plot_resolve_ids`(c("nGenes", "doublet"), meta)
  expect_true(any(spec$discrete) && any(!spec$discrete))
})
