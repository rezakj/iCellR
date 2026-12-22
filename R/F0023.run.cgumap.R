#' Cluster-guided UMAP (cgUMAP)
#'
#' PCA dims + \code{cluster_id}  ->  UMAP layout. Stores as \code{cgumap},
#' or \code{aligned_cgumap} when the source PCA is aligned (same
#' \code{use} / out naming as \code{\link{run.knetl}}).
#' Plot with \code{cluster.plot(x, plot.type = "cgumap")} or
#' \code{plot.type = "aligned_cgumap"}.
#'
#' @inheritParams .ic2_run_cgmap
#' @param use Which PCA to guide from. \code{"auto"} (default) uses
#'   \code{aligned_pca} when present, otherwise \code{pca}. Pass
#'   \code{"pca"} or \code{"aligned_pca"} to force one
#'   (\code{"reductions/..."} forms accepted).
#' @param dims PCA dimensions. Default \code{1:3}.
#' @param ... Passed to \code{\link{.ic2_run_cgmap}} (uwot knobs, sketch, etc.).
#'
#' @return Updated \code{iCellR} with a \code{cgumap} or
#'   \code{aligned_cgumap} reduction.
#'
#' @examples
#' \dontrun{
#' obj <- run.cgumap(obj)
#' obj <- run.cgumap(obj, use = "aligned_pca")
#' cluster.plot(obj, plot.type = "cgumap")
#' cluster.plot(obj, plot.type = "aligned_cgumap")
#' }
#'
#' @export
run.cgumap <- function(
    x,
    modality = "rna",
    use = "auto",
    dims = 1:3,
    scale = TRUE,
    cluster.weight = 1,
    cluster.col = "cluster_id",
    center = TRUE,
    verbose = TRUE,
    ...
) {
  .ic2_run_cgmap(
    x,
    modality = modality,
    input = "pca",
    use = use,
    dims = dims,
    method = "umap",
    scale = scale,
    cluster.weight = cluster.weight,
    cluster.col = cluster.col,
    center = center,
    reduction.name = "cgumap",
    verbose = verbose,
    ...
  )
}
