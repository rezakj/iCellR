#' Remove cells in selected clusters
#'
#' Drops cells whose \code{cluster_id} is in \code{clust.to.rm} from
#' cell metadata, from UMAP and other dimension reductions, and from
#' on-disk SODA assays, including counts and normalized data.
#' Assay rewrites are chunked. The call signature matches classical
#' \code{clust.rm()}.
#'
#' @param x An \code{iCellR} object with \code{cluster_id}.
#' @param clust.to.rm Cluster label(s) to remove.
#' @param modality Modality for clustering sidecar. Default \code{"rna"}.
#' @param verbose Progress style.
#'
#' @return Updated \code{iCellR} with the selected clusters removed.
#'
#' @examples
#' \dontrun{
#' obj <- clust.rm(obj, clust.to.rm = c(8, 12))
#' }
#'
#' @export
clust.rm <- function(
    x,
    clust.to.rm = NULL,
    modality = "rna",
    verbose = TRUE
) {
  .ic2_require_object(x)
  modality <- tolower(modality)
  rep <- .ic2_new_reporter("clust.rm", verbose, soda_root = x@storage$root_dir)
  chunk.size <- 200000L

  if (!"cluster_id" %in% colnames(x@cell_data)) {
    stop("No 'cluster_id' in cell_data. Run iclust() / run.clustering() first.")
  }
  if (is.null(clust.to.rm) || length(clust.to.rm) < 1L ||
      identical(clust.to.rm, "numeric")) {
    stop("Provide cluster label(s) in 'clust.to.rm'.")
  }

  n0 <- nrow(x@cell_data)
  drop_lab <- as.character(clust.to.rm)
  keep <- !as.character(x@cell_data$cluster_id) %in% drop_lab
  n_drop <- sum(!keep)
  if (n_drop < 1L) {
    warning("No cells matched clust.to.rm = ", paste(drop_lab, collapse = ", "))
    .ic2_finish(rep, extra_lines = "No cells removed")
    return(x)
  }
  if (sum(keep) < 2L) {
    stop("Removing these clusters would leave fewer than 2 cells.")
  }
  keep_ids <- rownames(x@cell_data)[keep]

  .ic2_step(rep, paste0(
    "Dropping ", .ic2_fmt_num(n_drop), " cells in cluster(s) ",
    paste(drop_lab, collapse = ", ")
  ))

  x <- .ic2_clust_rm_subset_assays(x, keep_ids, chunk.size, rep)
  x <- .ic2_clust_rm_subset_reductions(x, keep_ids, rep)

  ## Snapshot original labels for the kept cells only (aligned)
  if (!is.null(x@misc$cluster_id_original)) {
    orig <- x@misc$cluster_id_original
    nm <- names(orig)
    if (!is.null(nm)) {
      x@misc$cluster_id_original <- orig[keep_ids]
    } else if (length(orig) == n0) {
      x@misc$cluster_id_original <- orig[keep]
      names(x@misc$cluster_id_original) <- keep_ids
    }
  }

  x@cell_data <- x@cell_data[keep_ids, , drop = FALSE]
  x@misc$n_cells <- length(keep_ids)
  x <- .ic2_persist_cell_data(x)
  x@misc$clust.avg <- NULL
  x@my.freq <- data.frame()
  for (mod in names(x@modalities)) {
    if (!is.null(x@modalities[[mod]]$clust.avg)) {
      x@modalities[[mod]]$clust.avg <- NULL
    }
  }
  x <- .ic2_sync_cluster_id(x, modality = modality)

  x <- .ic2_log_command(
    x, "clust.rm",
    arguments = list(clust.to.rm = drop_lab, modality = modality),
    outputs = list(
      n_removed = n_drop,
      n_cells = nrow(x@cell_data)
    )
  )
  .ic2_finish(rep, extra_lines = paste0(
    "Removed: ", .ic2_fmt_num(n_drop),
    "   |   remaining: ", .ic2_fmt_num(nrow(x@cell_data)),
    "   |   metadata, reductions, and assays"
  ))
  x
}

#' TRUE when path is the SODA root or a file inside it
#' @keywords internal
.ic2_clust_rm_inside_soda <- function(path, root) {
  if (is.null(path) || is.null(root)) return(FALSE)
  path <- as.character(path)[1L]
  root <- as.character(root)[1L]
  if (!nzchar(path) || !nzchar(root)) return(FALSE)
  path_n <- normalizePath(path.expand(path), winslash = "/", mustWork = FALSE)
  root_n <- normalizePath(path.expand(root), winslash = "/", mustWork = FALSE)
  identical(path_n, root_n) || startsWith(path_n, paste0(root_n, "/"))
}

#' SODA file that should hold the subset assay
#'
#' Counts stored with \code{copy.raw = FALSE} point at the original 10x
#' HDF5. The subset is written inside the SODA, and that external file
#' is left unchanged.
#' @keywords internal
.ic2_clust_rm_assay_dest <- function(x, modality, assay.name, handle) {
  src <- handle$path
  root <- x@storage$root_dir
  if (!is.null(src) && nzchar(as.character(src)[1L]) &&
      .ic2_clust_rm_inside_soda(src, root)) {
    return(normalizePath(src, winslash = "/", mustWork = FALSE))
  }
  if (is.null(root) || !nzchar(as.character(root)[1L])) {
    stop("clust.rm() needs a SODA archive to store the subset assay.")
  }
  sid <- handle$sample_id
  if (!is.null(sid)) sid <- as.character(sid)[1L]
  if (is.null(sid) || !nzchar(sid)) sid <- NULL
  .ic2_soda_assay_path(x, modality, assay.name, sample_id = sid, ext = ".h5")
}

#' Writable directory for a new subset file
#' @keywords internal
.ic2_clust_rm_writable_dir <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1L])) return(FALSE)
  path <- as.character(path)[1L]
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  isTRUE(dir.exists(path)) && isTRUE(unname(file.access(path, 2L)) == 0L)
}

#' Drop 10x sidecars so reopen reads the rewritten CSC assay
#' @keywords internal
.ic2_clust_rm_drop_tenx_sidecars <- function(dest, handle) {
  dirs <- dirname(dest)
  meta <- handle$meta_path
  if (!is.null(meta) && nzchar(as.character(meta)[1L])) {
    dirs <- c(dirs, dirname(as.character(meta)[1L]))
  }
  dirs <- unique(dirs[dir.exists(dirs)])
  for (d in dirs) {
    unlink(
      c(
        file.path(d, "tenx_pointer.json"),
        file.path(d, "tenx_pointer.rds"),
        file.path(d, "tenx_meta.json"),
        file.path(d, "tenx_meta.rds")
      ),
      force = TRUE
    )
  }
  invisible(dest)
}

#' Replace dest with a completed temporary file
#' @keywords internal
.ic2_clust_rm_replace_file <- function(tmp, dest) {
  if (!file.exists(tmp)) {
    stop("Temporary subset file was not written: ", tmp)
  }
  if (file.exists(dest)) unlink(dest, force = TRUE)
  ok <- file.rename(tmp, dest)
  if (!isTRUE(ok) || !file.exists(dest)) {
    copied <- file.copy(tmp, dest, overwrite = TRUE)
    unlink(tmp, force = TRUE)
    if (!isTRUE(copied) || !file.exists(dest)) {
      stop("Could not replace '", dest, "' with the subset file.")
    }
  }
  dest
}

#' Subset every registered assay to the kept cell ids
#' @keywords internal
.ic2_clust_rm_subset_assays <- function(x, keep_ids, chunk.size, rep) {
  mods <- names(x@modalities)
  if (is.null(mods) || !length(mods)) return(x)
  for (mod in mods) {
    assays <- x@modalities[[mod]]$assays
    if (is.null(assays) || !length(assays)) next
    assay_names <- names(assays)
    physical <- assay_names[!vapply(assay_names, function(nm) {
      .ic2_assay_is_lazy_norm(x, mod, nm)
    }, logical(1))]
    lazy <- setdiff(assay_names, physical)
    for (assay.name in c(physical, lazy)) {
      .ic2_step(rep, paste0("Subsetting assay ", mod, "/", assay.name))
      if (assay.name %in% lazy) {
        x <- .ic2_clust_rm_subset_lazy(x, mod, assay.name, keep_ids)
      } else {
        x <- .ic2_clust_rm_subset_physical_assay(
          x, mod, assay.name, keep_ids, chunk.size
        )
      }
    }
  }
  x
}

#' Rewrite one physical assay without the removed cells
#' @keywords internal
.ic2_clust_rm_subset_physical_assay <- function(
    x, modality, assay.name, keep_ids, chunk.size) {
  handles <- .ic2_get_assay_handles(x, modality, assay.name)
  is_virtual <- .ic2_assay_is_virtual(x, modality, assay.name)
  new_handles <- list()
  for (i in seq_along(handles)) {
    h <- .ic2_enrich_handle(handles[[i]], load_dimnames = TRUE)
    local_keep <- intersect(keep_ids, h$cell_ids)
    if (length(local_keep) < 1L) {
      if (is_virtual) next
      stop(
        "Assay '", modality, "/", assay.name,
        "' has no cells left after clust.rm()."
      )
    }
    src <- h$path
    if (is.null(src) || !nzchar(src) || !file.exists(src)) {
      stop("Assay file is missing for '", modality, "/", assay.name, "'.")
    }
    dest <- .ic2_clust_rm_assay_dest(x, modality, assay.name, h)
    dest_dir <- dirname(dest)
    if (!.ic2_clust_rm_writable_dir(dest_dir)) {
      stop(
        "Cannot write the subset assay for '", modality, "/", assay.name,
        "' inside the SODA: ", dest_dir
      )
    }
    ## Create the new HDF5 in the SODA assay directory. Writing beside an
    ## external counts file fails when that directory cannot accept a new
    ## file, and a successful write would replace the original matrix.
    tmp <- tempfile(pattern = "clust-rm-", tmpdir = dest_dir, fileext = ".h5")
    ## CSC assays are stored under group "counts". A 10x handle uses
    ## group "matrix"; keeping that name makes open.soda() treat the
    ## rewritten file as 10x HDF5.
    grp <- "counts"
    new_h <- .ic2_subset_handle_cells(
      handle = h,
      keep_cell_ids = local_keep,
      dest_path = tmp,
      group = grp,
      chunk.size = chunk.size
    )
    .ic2_clust_rm_replace_file(tmp, dest)
    .ic2_clust_rm_drop_tenx_sidecars(dest, h)
    new_h$path <- dest
    new_h$backend <- "hdf5_sparse"
    new_h$group <- grp
    new_h$meta_path <- NULL
    new_h$sample_id <- h$sample_id
    new_h$modality <- modality
    new_h$feature_ids <- NULL
    new_h$cell_ids <- NULL
    new_handles[[length(new_handles) + 1L]] <- new_h
  }
  if (!length(new_handles)) {
    stop("Assay '", modality, "/", assay.name, "' has no cells left after clust.rm().")
  }
  active <- identical(x@modalities[[modality]]$active_assay, assay.name)
  feature_universe <- NULL
  if (is_virtual) {
    feature_universe <- x@modalities[[modality]]$assays[[assay.name]]$feature_universe
  }
  .ic2_assign_assay(
    x,
    modality = modality,
    assay.name = assay.name,
    handles = new_handles,
    virtual = is_virtual,
    feature_universe = feature_universe,
    set.active = active
  )
}

#' Drop removed cells from a lazy normalized assay
#' @keywords internal
.ic2_clust_rm_subset_lazy <- function(x, modality, assay.name, keep_ids) {
  ref <- x@modalities[[modality]]$assays[[assay.name]]
  path <- ref$size_factors_path %||%
    x@params$normalization[[modality]]$size_factors_path
  sf <- .ic2_read_size_factors(path)
  if (!is.null(sf) && !is.null(path) && file.exists(path)) {
    keep_sf <- intersect(keep_ids, names(sf))
    sf <- sf[keep_sf]
    utils::write.table(
      data.frame(
        cell_id = names(sf),
        size_factor = as.numeric(sf),
        stringsAsFactors = FALSE
      ),
      file = path, sep = "\t", quote = FALSE, row.names = FALSE
    )
    ref$n_cells <- length(sf)
  } else {
    ref$n_cells <- length(keep_ids)
  }
  x@modalities[[modality]]$assays[[assay.name]] <- ref
  assay_json <- file.path(dirname(path), "assay.json")
  if (!is.null(path) && file.exists(assay_json)) {
    meta <- .ic2_soda_read_meta(assay_json)
    if (is.list(meta)) {
      meta$n_cells <- as.integer(ref$n_cells)
      .ic2_soda_write_json(meta, assay_json)
    }
  }
  x
}

#' Subset UMAP and other reduction embeddings to the kept cells
#' @keywords internal
.ic2_clust_rm_subset_reductions <- function(x, keep_ids, rep) {
  mods <- names(x@modalities)
  if (!is.null(mods)) {
    for (mod in mods) {
      reds <- x@modalities[[mod]]$reductions
      if (is.null(reds) || !length(reds)) next
      for (nm in names(reds)) {
        ref <- reds[[nm]]
        if (is.null(ref)) next
        .ic2_step(rep, paste0("Subsetting reduction ", mod, "/", nm))
        x@modalities[[mod]]$reductions[[nm]] <- .ic2_clust_rm_subset_reduction(
          ref, keep_ids, label = paste0(mod, "/", nm)
        )
      }
    }
  }
  if (length(x@reductions)) {
    for (nm in names(x@reductions)) {
      ref <- x@reductions[[nm]]
      if (is.matrix(ref) || is.data.frame(ref)) {
        ids <- rownames(ref)
        if (!is.null(ids)) {
          x@reductions[[nm]] <- ref[intersect(ids, keep_ids), , drop = FALSE]
        }
      }
    }
  }
  x
}

#' Rewrite one reduction embedding without the removed cells
#' @keywords internal
.ic2_clust_rm_subset_reduction <- function(ref, keep_ids, label) {
  path <- ref$cell_embeddings
  if ((is.null(path) || !nzchar(as.character(path)[1L])) &&
      !is.null(ref$meta_path)) {
    meta <- .ic2_soda_read_meta(ref$meta_path)
    path <- meta$paths$embeddings %||% meta$cell_embeddings
  }
  if (is.null(path) || !nzchar(as.character(path)[1L])) return(ref)
  path <- as.character(path)[1L]
  if (!file.exists(path)) {
    stop("Reduction embedding file is missing for ", label, ": ", path)
  }
  emb <- if (grepl("\\.(h5|hdf5)$", path, ignore.case = TRUE)) {
    .ic2_h5_read_dense(path)
  } else {
    as.matrix(readRDS(path))
  }
  ids <- rownames(emb)
  if (is.null(ids) || !length(ids)) {
    stop("Reduction ", label, " has no cell ids, so clust.rm() cannot drop cells from it.")
  }
  keep_rows <- ids %in% keep_ids
  if (!any(keep_rows)) {
    stop("Reduction ", label, " has no cells left after clust.rm().")
  }
  emb <- emb[keep_rows, , drop = FALSE]
  emb_dir <- dirname(path)
  if (!.ic2_clust_rm_writable_dir(emb_dir)) {
    stop("Cannot write the subset reduction for ", label, ": ", emb_dir)
  }
  tmp_ext <- if (grepl("\\.(h5|hdf5)$", path, ignore.case = TRUE)) ".h5" else ".rds"
  tmp <- tempfile(pattern = "clust-rm-", tmpdir = emb_dir, fileext = tmp_ext)
  if (grepl("\\.(h5|hdf5)$", path, ignore.case = TRUE)) {
    .ic2_h5_write_dense(emb, tmp)
  } else {
    saveRDS(emb, tmp)
  }
  .ic2_clust_rm_replace_file(tmp, path)
  ref$cell_embeddings <- path
  meta_path <- ref$meta_path
  if (is.null(meta_path) || !file.exists(meta_path)) {
    sibling <- file.path(dirname(path), "reduction.json")
    if (file.exists(sibling)) meta_path <- sibling
  }
  if (!is.null(meta_path) && file.exists(meta_path)) {
    meta <- .ic2_soda_read_meta(meta_path)
    if (is.list(meta)) {
      meta$n_cells <- nrow(emb)
      .ic2_soda_write_json(meta, meta_path)
      ref$meta_path <- meta_path
    }
  }
  ref
}
