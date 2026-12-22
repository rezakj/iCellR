#' Average expression per cluster (chunked, on-disk)
#'
#' Streams the chosen assay from SODA and computes per-gene means for each
#' \code{cluster_id} without loading the full matrix into memory.
#'
#' @param x An \code{iCellR} object with \code{cluster_id} in
#'   \code{cell_data} (from \code{\link{run.clustering}}).
#' @param modality Modality. Default \code{"rna"}.
#' @param assay.name Assay to average; default active assay.
#' @param features Optional gene / feature ids to average. Default
#'   \code{NULL} (all genes in the assay). Restricting features (e.g. to
#'   \code{gene.model}) is much faster on large SODAs.
#' @param conds.to.avg Optional character vector of \code{condition_id}
#'   values to include. Default \code{NULL} (all cells).
#' @param low.cell.filt Drop clusters with fewer than this many cells.
#'   Default \code{5}.
#' @param rounding.digits Digits when \code{round.num = TRUE}.
#' @param round.num Round means. Default \code{FALSE}.
#' @param chunk.size Cells per HDF5 read. Default \code{200000}.
#' @param verbose Progress style.
#'
#' @return Updated \code{iCellR} with cluster averages in
#'   \code{x@misc$clust.avg} and SODA metadata.
#'
#' @examples
#' \dontrun{
#' obj <- clust.avg.exp(obj)
#' obj <- clust.avg.exp(obj, features = obj@misc$gene.model)
#' head(obj@misc$clust.avg)
#' }
#'
#' @export
clust.avg.exp <- function(
    x = NULL,
    modality = "rna",
    assay.name = NULL,
    features = NULL,
    conds.to.avg = NULL,
    low.cell.filt = 5L,
    rounding.digits = 4L,
    round.num = FALSE,
    chunk.size = 200000L,
    verbose = TRUE
) {
  .ic2_require_object(x)
  modality <- tolower(modality)
  assay.name <- .ic2_resolve_assay_name(x, modality, assay.name)
  chunk.size <- as.integer(chunk.size)
  low.cell.filt <- as.integer(low.cell.filt)

  if (!"cluster_id" %in% colnames(x@cell_data)) {
    stop("No 'cluster_id' in cell_data. Run run.clustering() first.")
  }

  rep <- .ic2_new_reporter("clust.avg.exp", verbose, soda_root = x@storage$root_dir)

  avg <- .ic2_clust_avg_means(
    x = x,
    modality = modality,
    assay.name = assay.name,
    features = features,
    conds.to.avg = conds.to.avg,
    low.cell.filt = low.cell.filt,
    chunk.size = chunk.size,
    round.num = round.num,
    rounding.digits = rounding.digits,
    rep = rep,
    progress_prefix = "  avg"
  )

  genes <- avg$genes
  mean_mat <- avg$mean_mat
  count_vec <- avg$count_vec
  n_cl <- ncol(mean_mat)
  n_feat <- length(genes)

  out <- data.frame(
    gene = genes,
    mean_mat,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  avg_dir <- file.path(x@storage$root_dir, "metadata", "clustering")
  dir.create(avg_dir, recursive = TRUE, showWarnings = FALSE)
  avg_stem <- file.path(avg_dir, paste0(modality, "_clust_avg"))
  avg_path <- .ic2_soda_write_table(out, avg_stem)

  x@misc$clust.avg <- out
  x@modalities[[modality]]$clust.avg <- list(
    path = avg_path,
    assay.name = assay.name,
    n_clusters = n_cl,
    n_genes = n_feat,
    cluster_sizes = setNames(as.integer(count_vec), colnames(mean_mat))
  )
  if (is.null(x@storage$metadata_paths)) x@storage$metadata_paths <- list()
  x@storage$metadata_paths$clust_avg <- avg_path

  x <- .ic2_log_command(
    x, "clust.avg.exp",
    arguments = list(
      modality = modality, assay.name = assay.name,
      low.cell.filt = low.cell.filt,
      conds.to.avg = conds.to.avg,
      n_features = n_feat
    ),
    outputs = list(
      n_clusters = n_cl, n_genes = n_feat, path = avg_path
    )
  )

  if (!is.null(x@storage$root_dir)) {
    rep <- .ic2_add_output(rep, "Archive", x@storage$root_dir)
  }
  rep <- .ic2_add_output(rep, "Cluster avg", avg_path)
  .ic2_finish(rep, extra_lines = paste0(
    "Means: ", .ic2_fmt_num(n_feat), " genes x ", n_cl, " clusters"
  ))
  x
}

#' Resolve cluster / cell filters for cluster averages.
#' @keywords internal
.ic2_clust_avg_meta <- function(x, conds.to.avg = NULL, low.cell.filt = 5L, rep = NULL) {
  meta <- x@cell_data
  keep <- !is.na(meta$cluster_id)
  if (!is.null(conds.to.avg)) {
    if (!"condition_id" %in% colnames(meta)) {
      stop("'conds.to.avg' set but no 'condition_id' in cell_data.")
    }
    keep <- keep & meta$condition_id %in% conds.to.avg
  }
  meta <- meta[keep, , drop = FALSE]
  if (nrow(meta) < 1L) stop("No cells left after filtering.")

  tab <- table(meta$cluster_id)
  drop_cl <- as.integer(names(tab)[as.integer(tab) < as.integer(low.cell.filt)])
  if (length(drop_cl)) {
    if (!is.null(rep)) {
      .ic2_step(rep, paste0(
        "  Excluding ", length(drop_cl), " cluster(s) with <",
        low.cell.filt, " cells: ", paste(drop_cl, collapse = ",")
      ))
    }
    meta <- meta[!meta$cluster_id %in% drop_cl, , drop = FALSE]
  }
  clusters <- sort(unique(as.integer(meta$cluster_id)))
  if (length(clusters) < 1L) stop("No clusters remaining after low.cell.filt.")
  list(
    meta = meta,
    clusters = clusters,
    cell_to_cl = setNames(as.integer(meta$cluster_id), rownames(meta))
  )
}

#' Chunked per-cluster means for selected (or all) features.
#'
#' @return List with \code{genes}, \code{mean_mat}, \code{count_vec},
#'   \code{clusters}.
#' @keywords internal
.ic2_clust_avg_means <- function(
    x,
    modality = "rna",
    assay.name = NULL,
    features = NULL,
    conds.to.avg = NULL,
    low.cell.filt = 5L,
    chunk.size = 200000L,
    round.num = FALSE,
    rounding.digits = 4L,
    rep = NULL,
    progress_prefix = "  avg"
) {
  assay.name <- .ic2_resolve_assay_name(x, modality, assay.name)
  chunk.size <- as.integer(chunk.size)
  prep <- .ic2_clust_avg_meta(
    x, conds.to.avg = conds.to.avg, low.cell.filt = low.cell.filt, rep = rep
  )
  clusters <- prep$clusters
  cell_to_cl <- prep$cell_to_cl
  n_cl <- length(clusters)

  handles <- .ic2_get_assay_handles(x, modality, assay.name)
  h0 <- .ic2_enrich_handle(handles[[1]], load_dimnames = TRUE)
  all_genes <- as.character(h0$feature_ids)
  if (length(all_genes) < 1L) stop("Assay has no features.")

  if (is.null(features)) {
    genes <- all_genes
  } else {
    features <- unique(as.character(features))
    features <- features[nzchar(features)]
    genes <- intersect(features, all_genes)
    if (length(genes) < 1L) {
      stop("None of the requested features were found in assay '", assay.name, "'.")
    }
    if (length(genes) < length(features) && !is.null(rep)) {
      .ic2_step(rep, paste0(
        "  Features present in assay: ", .ic2_fmt_num(length(genes)),
        " / ", .ic2_fmt_num(length(features))
      ))
    }
  }
  n_feat <- length(genes)

  sum_mat <- matrix(0, nrow = n_feat, ncol = n_cl)
  count_vec <- integer(n_cl)
  colnames(sum_mat) <- paste0("cluster_", clusters)

  if (!is.null(rep)) {
    rep <- .ic2_banner_start(rep, c(
      paste0("Assay: ", assay.name, "   |   modality: ", modality),
      paste0(
        "Clusters: ", n_cl,
        "   |   cells: ", .ic2_fmt_num(nrow(prep$meta)),
        "   |   genes: ", .ic2_fmt_num(n_feat),
        if (!is.null(conds.to.avg)) {
          paste0("   |   conditions: ", paste(conds.to.avg, collapse = ","))
        } else ""
      )
    ))
    .ic2_step(rep, "[1/2] Streaming assay and accumulating cluster sums")
  }

  total_cells_plan <- nrow(prep$meta)
  done_cells <- 0L

  for (hi in seq_along(handles)) {
    handle <- .ic2_enrich_handle(handles[[hi]], load_dimnames = TRUE)
    row_idx <- match(genes, handle$feature_ids)
    if (anyNA(row_idx)) {
      miss <- genes[is.na(row_idx)]
      stop(
        "Feature(s) missing from an assay handle: ",
        paste(utils::head(miss, 5L), collapse = ", "),
        if (length(miss) > 5L) ", ..." else "",
        "."
      )
    }

    idx <- which(handle$cell_ids %in% names(cell_to_cl))
    if (length(idx) < 1L) next
    runs <- .ic2_contig_runs(sort(idx))

    for (run in runs) {
      starts <- seq.int(1L, length(run), by = chunk.size)
      for (s in starts) {
        e <- min(s + chunk.size - 1L, length(run))
        cols <- run[s:e]
        block <- .ic2_read_cols(handle, cols)
        block <- block[row_idx, , drop = FALSE]
        cids <- handle$cell_ids[cols]
        cl <- cell_to_cl[cids]
        jj <- match(cl, clusters)
        ok <- !is.na(jj)
        if (!all(ok)) {
          block <- block[, ok, drop = FALSE]
          jj <- jj[ok]
        }
        n_block <- length(jj)
        if (n_block < 1L) next
        ## genes x clusters in one multiply (selected features only)
        Z <- Matrix::sparseMatrix(
          i = seq_len(n_block),
          j = jj,
          x = 1,
          dims = c(n_block, n_cl)
        )
        sum_mat <- sum_mat + as.matrix(block %*% Z)
        count_vec <- count_vec + as.integer(Matrix::colSums(Z))
        done_cells <- done_cells + length(cols)
        if (!is.null(rep)) {
          rep <- .ic2_progress_bar(
            rep, done_cells, total_cells_plan, prefix = progress_prefix
          )
        }
      }
    }
  }

  if (any(count_vec == 0L)) {
    warning("Some clusters had zero accumulated cells; check assay cell ids.")
  }
  mean_mat <- sweep(sum_mat, 2L, pmax(count_vec, 1L), `/`)
  if (isTRUE(round.num)) {
    mean_mat <- round(mean_mat, digits = as.integer(rounding.digits))
  }
  rownames(mean_mat) <- genes
  list(
    genes = genes,
    mean_mat = mean_mat,
    count_vec = count_vec,
    clusters = clusters
  )
}
