#' Reorder / relabel clusters
#'
#' Relabels \code{cluster_id} either randomly or by hierarchical clustering
#' of per-cluster average expression (pseudotime-ish order along the
#' dendrogram). For \code{how.to.order = "distance"}, averages only
#' \code{gene.model} / HVG features (from \code{\link{make.gene.model}}) so
#' large SODAs stay fast.
#'
#' @param x An \code{iCellR} object with \code{cluster_id}.
#' @param gene.model Feature set for distance ordering. \code{TRUE}
#'   (default) uses \code{x@modalities[[modality]]$gene.model} /
#'   \code{x@misc$gene.model} (or the SODA gene-model table). A character
#'   vector of feature ids is also accepted.
#' @param clust.method \code{hclust} method. Default \code{"complete"}.
#' @param dist.method Distance for cluster-average profiles.
#' @param how.to.order \code{"distance"} (default) or \code{"random"}.
#' @param modality Modality for averages / metadata. Default \code{"rna"}.
#' @param assay.name Assay for averages; default active assay.
#' @param chunk.size Cells per HDF5 read when averaging. Default
#'   \code{200000}.
#' @param verbose Progress style.
#'
#' @return Updated \code{iCellR} with remapped \code{cluster_id}.
#'
#' @examples
#' \dontrun{
#' obj <- make.gene.model(obj)
#' obj <- clust.ord(obj)                          # HVGs from gene.model
#' obj <- clust.ord(obj, gene.model = my_genes)
#' }
#'
#' @export
clust.ord <- function(
    x = NULL,
    gene.model = TRUE,
    dist.method = "euclidean",
    clust.method = "complete",
    how.to.order = c("distance", "random"),
    modality = "rna",
    assay.name = NULL,
    chunk.size = 200000L,
    verbose = TRUE
) {
  .ic2_require_object(x)
  how.to.order <- match.arg(how.to.order)
  modality <- tolower(modality)
  chunk.size <- as.integer(chunk.size)

  if (!"cluster_id" %in% colnames(x@cell_data)) {
    stop("No 'cluster_id' in cell_data. Run run.clustering() first.")
  }

  rep <- .ic2_new_reporter("clust.ord", verbose, soda_root = x@storage$root_dir)
  old <- as.integer(x@cell_data$cluster_id)
  if (anyNA(old)) stop("'cluster_id' contains NA.")
  if (!is.numeric(old)) stop("Clusters must be numeric.")

  uniq <- sort(unique(old))
  rep <- .ic2_banner_start(rep, c(
    paste0("Clusters: ", length(uniq), "   |   order: ", how.to.order),
    paste0("Cells: ", .ic2_fmt_num(length(old)))
  ))

  .ic2_step(rep, "[1/2] Computing new label order")
  features_used <- NULL
  if (identical(how.to.order, "random")) {
    set.seed(1)
    BestOrd <- sample(uniq)
  } else {
    features_used <- .ic2_clust_ord_resolve_genes(x, modality, gene.model)
    .ic2_step(rep, paste0(
      "  Averaging ", .ic2_fmt_num(length(features_used)),
      " gene.model features (not all genes)"
    ))
    avg <- .ic2_clust_avg_means(
      x = x,
      modality = modality,
      assay.name = assay.name,
      features = features_used,
      low.cell.filt = 1L,
      chunk.size = chunk.size,
      rep = NULL
    )
    mat <- avg$mean_mat
    cl_nums <- avg$clusters
    ## Restrict to clusters present in the object labels
    keep_cl <- cl_nums %in% uniq
    mat <- mat[, keep_cl, drop = FALSE]
    cl_nums <- cl_nums[keep_cl]
    if (ncol(mat) < 2L) {
      BestOrd <- if (length(cl_nums)) cl_nums else uniq
    } else {
      d <- stats::dist(scale(t(mat)), method = dist.method)
      hc <- stats::hclust(d, method = clust.method)
      BestOrd <- cl_nums[hc$order]
    }
  }
  rep <- .ic2_progress_bar(rep, 1L, 2L, prefix = "  order")

  .ic2_step(rep, "[2/2] Remapping cluster_id")
  ## map old label -> new 1..K in BestOrd sequence
  new_map <- setNames(seq_along(BestOrd), as.character(BestOrd))
  ## also map any leftover labels not in BestOrd
  leftover <- setdiff(uniq, BestOrd)
  if (length(leftover)) {
    new_map <- c(new_map, setNames(
      length(BestOrd) + seq_along(leftover),
      as.character(leftover)
    ))
  }
  new_id <- as.integer(new_map[as.character(old)])
  x@cell_data$cluster_id <- new_id
  .ic2_persist_cell_data(x)

  best <- data.frame(
    clusters = new_id,
    row.names = rownames(x@cell_data),
    stringsAsFactors = FALSE
  )
  x@misc$best.clust <- best

  cl_dir <- file.path(x@storage$root_dir, "metadata", "clustering")
  dir.create(cl_dir, recursive = TRUE, showWarnings = FALSE)
  cl_stem <- file.path(cl_dir, paste0(modality, "_cluster_id"))
  cl_df <- data.frame(
    cell_id = rownames(x@cell_data),
    cluster_id = as.character(new_id),
    stringsAsFactors = FALSE
  )
  cl_path <- .ic2_soda_write_table(cl_df, cl_stem)
  if (is.null(x@storage$metadata_paths)) x@storage$metadata_paths <- list()
  x@storage$metadata_paths$clustering <- cl_path

  ## Invalidate stale averages (labels changed)
  x@misc$clust.avg <- NULL
  x@modalities[[modality]]$clust.avg <- NULL

  x <- .ic2_log_command(
    x, "clust.ord",
    arguments = list(
      how.to.order = how.to.order,
      gene.model = if (is.character(gene.model)) {
        paste0("character(", length(gene.model), ")")
      } else {
        gene.model
      },
      n_features = length(features_used),
      dist.method = dist.method,
      clust.method = clust.method
    ),
    outputs = list(
      order = BestOrd,
      n_clusters = length(unique(new_id)),
      path = cl_path
    )
  )

  rep <- .ic2_progress_bar(rep, 2L, 2L, prefix = "  remap")
  if (!is.null(x@storage$root_dir)) {
    rep <- .ic2_add_output(rep, "Archive", x@storage$root_dir)
  }
  .ic2_finish(rep, extra_lines = paste0(
    "New order: ", paste(BestOrd, collapse = "  ->  ")
  ))
  x
}

#' Resolve gene.model / HVG ids for clust.ord distance ordering.
#' @keywords internal
.ic2_clust_ord_resolve_genes <- function(x, modality, gene.model) {
  if (is.character(gene.model)) {
    features <- unique(as.character(gene.model))
    features <- features[nzchar(features)]
    if (length(features) < 2L) {
      stop("'gene.model' character vector needs at least 2 feature ids.")
    }
    return(features)
  }
  if (!(isTRUE(gene.model) || isFALSE(gene.model) || is.null(gene.model))) {
    stop(
      "'gene.model' must be TRUE (use object gene.model) or a character ",
      "vector of feature ids."
    )
  }
  if (isFALSE(gene.model) || is.null(gene.model)) {
    stop(
      "'gene.model = FALSE' is not supported; pass TRUE or a character ",
      "vector of HVGs. Run make.gene.model() first."
    )
  }

  features <- x@modalities[[modality]]$gene.model %||% x@misc$gene.model
  features <- as.character(features)
  if (is.null(features) || length(features) < 2L) {
    gm_tsv <- file.path(
      x@storage$root_dir, "metadata", paste0(modality, "_gene_model.tsv")
    )
    gm_rds <- file.path(
      x@storage$root_dir, "metadata", paste0(modality, "_gene_model.rds")
    )
    if (file.exists(gm_tsv)) {
      tab <- utils::read.delim(gm_tsv, sep = "\t", stringsAsFactors = FALSE)
      col <- if ("feature_id" %in% names(tab)) "feature_id" else names(tab)[[1L]]
      features <- as.character(tab[[col]])
    } else if (file.exists(gm_rds)) {
      features <- as.character(readRDS(gm_rds))
    }
  }
  features <- unique(as.character(features))
  features <- features[nzchar(features)]
  if (length(features) < 2L) {
    stop(
      "No gene.model found. Run make.gene.model() or pass ",
      "gene.model = c(...)."
    )
  }
  features
}
