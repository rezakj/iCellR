#' Detect doublets with artificial-pair kNN scoring (scalable)
#'
#' Production doublet caller after \code{\link{qc.stats}}. Artificial
#' doublets are sums of random (or abundance-weighted) cell pairs in count
#' space. Real and artificial profiles are library-normalized on a feature
#' subset, PCA is fit on real cells only, artificials are projected, and
#' each real cell is scored as the fraction of its joint-PCA neighbors that
#' are artificial. Cells in the top \code{expected.doublet.rate} by score
#' are called doublets.
#'
#' \strong{Sketch vs all cells:} mean-rank HVG selection (when no
#' \code{gene.model} / gene.stats) defaults to \strong{all cells}
#' (\code{sketch = FALSE}). Optional \code{sketch = TRUE} /
#' \code{sketch.cells} speeds HVG ranking on atlases only; it does not
#' change PCA fit, projection, artificial doublets, or kNN scores, which
#' always use every cell in \code{cell_data}. Million-cell speed comes from
#' sparse loaders, streamed PCA, and chunked FNN  -  not from default HVG
#' sketching.
#'
#' Designed for atlas scale: HVG/feature subset only (no dense gene x cell),
#' sparse loaders, streamed covariance PCA (\code{.ic2_pca_cov_stream}),
#' chunked artificial projection, and chunked \pkg{FNN} queries.
#'
#' Writes \code{doublet.score} and \code{doublet} into \code{x@cell_data}
#' so \code{\link{stats.plot}} / \code{\link{qc.dashboard}} and
#' \code{cluster.plot(..., col.by = "doublet.score")} can show them.
#'
#' @param x An \code{iCellR} object (run \code{\link{qc.stats}} first).
#' @param modality Modality. Default \code{"rna"}.
#' @param assay.name Count assay. Default \code{"counts"} (falls back to
#'   active).
#' @param expected.doublet.rate User prior for the fraction of doublets.
#'   Top-scoring cells at this rate are labeled \code{"doublet"}.
#'   Default \code{0.05}.
#' @param sim.doublet.ratio Artificial doublets per real cell. Default
#'   \code{1}.
#' @param n.neighbors k for kNN scoring. Default \code{30}.
#' @param npcs PCA dimensions. Default \code{30}.
#' @param n.features Features when selecting by rank / gene.model size
#'   cap. Default \code{2000}.
#' @param method Feature selection: \code{"auto"} (gene.model if present,
#'   else mean-rank), \code{"gene.model"}, \code{"base.mean.rank"}, or
#'   \code{"features"}.
#' @param features Explicit feature ids when \code{method = "features"}.
#' @param pairing Pair sampling: \code{"random"} (default) or
#'   \code{"abundance"} (sample parents proportional to UMI depth).
#' @param scale.factor Target library size for CPM-style norm before
#'   \code{log2(x+1)}. Default \code{1e4}.
#' @param sketch If \code{FALSE} (default), mean-rank HVG uses all cells.
#'   Set \code{TRUE} to rank HVGs on a cell sketch (\code{sketch.cells}).
#'   Does not affect PCA or scoring (always all cells).
#' @param sketch.cells Cells used to rank features when \code{sketch = TRUE}.
#'   Default \code{50000}. Ignored when \code{sketch = FALSE}. \code{NULL}
#'   / \code{Inf} force all-cell ranking even if \code{sketch = TRUE}.
#' @param chunk.size Cells per assay / projection chunk.
#' @param knn.chunk Query rows per FNN chunk. Default \code{50000}.
#' @param seed RNG seed.
#' @param update.object Update \code{x@cell_data}. Default \code{TRUE}.
#' @param verbose Progress style.
#'
#' @return Updated \code{iCellR} (or a data.frame of scores when
#'   \code{update.object = FALSE}).
#'
#' @examples
#' \dontrun{
#' obj <- qc.stats(obj)
#' obj <- run.doublets(obj, expected.doublet.rate = 0.06, seed = 1)
#' ## Optional faster HVG ranking on atlases (PCA + scores still all cells):
#' obj <- run.doublets(obj, sketch = TRUE, sketch.cells = 50000L)
#' table(obj@cell_data$doublet)
#' stats.plot(obj, out.name = "plot1_QC")
#' }
#'
#' @seealso \code{\link{qc.stats}}, \code{\link{stats.plot}},
#'   \code{\link{doublets.plot}}, \code{\link{cell.filter}}
#'
#' @export
run.doublets <- function(
    x,
    modality = "rna",
    assay.name = "counts",
    expected.doublet.rate = 0.05,
    sim.doublet.ratio = 1,
    n.neighbors = 30L,
    npcs = 30L,
    n.features = 2000L,
    method = c("auto", "gene.model", "base.mean.rank", "features"),
    features = NULL,
    pairing = c("random", "abundance"),
    scale.factor = 1e4,
    sketch = FALSE,
    sketch.cells = 50000L,
    chunk.size = 200000L,
    knn.chunk = 50000L,
    seed = 1,
    update.object = TRUE,
    verbose = TRUE
) {
  .ic2_require_object(x)
  method <- match.arg(method)
  pairing <- match.arg(pairing)
  modality <- tolower(modality)
  chunk.size <- as.integer(chunk.size)
  knn.chunk <- as.integer(knn.chunk)
  n.neighbors <- as.integer(n.neighbors)
  npcs <- as.integer(npcs)
  n.features <- as.integer(n.features)
  sketch <- isTRUE(sketch)
  sketch.cells <- .ic2_doublets_resolve_sketch_cells(sketch, sketch.cells)
  expected.doublet.rate <- as.numeric(expected.doublet.rate)[1L]
  sim.doublet.ratio <- as.numeric(sim.doublet.ratio)[1L]
  scale.factor <- as.numeric(scale.factor)[1L]
  seed <- as.integer(seed)[1L]

  if (!is.finite(expected.doublet.rate) ||
      expected.doublet.rate <= 0 || expected.doublet.rate >= 1) {
    stop("'expected.doublet.rate' must be in (0, 1).")
  }
  if (!is.finite(sim.doublet.ratio) || sim.doublet.ratio <= 0) {
    stop("'sim.doublet.ratio' must be > 0.")
  }
  if (!is.finite(n.neighbors) || n.neighbors < 2L) {
    stop("'n.neighbors' must be >= 2.")
  }
  if (!is.finite(npcs) || npcs < 2L) stop("'npcs' must be >= 2.")
  if (!is.finite(scale.factor) || scale.factor <= 0) {
    stop("'scale.factor' must be > 0.")
  }
  if (!requireNamespace("FNN", quietly = TRUE)) {
    stop("Package 'FNN' is required for run.doublets().")
  }

  ## Prefer counts; fall back to active / resolved name
  assay.names <- names(x@modalities[[modality]]$assays %||% list())
  if (is.null(assay.name) || !nzchar(as.character(assay.name)[1L])) {
    assay.name <- if ("counts" %in% assay.names) "counts" else NULL
  }
  if (!is.null(assay.name) && nzchar(assay.name) &&
      assay.name %in% assay.names) {
    assay.name <- as.character(assay.name)[1L]
  } else {
    assay.name <- .ic2_resolve_assay_name(x, modality, assay.name)
  }

  rep <- .ic2_new_reporter("run.doublets", verbose, soda_root = x@storage$root_dir)
  handles <- .ic2_get_assay_handles(x, modality, assay.name)
  if (!length(handles)) {
    stop("Could not resolve on-disk assay handles for doublet detection.")
  }
  rep <- .ic2_register_assay_inputs(
    rep, x, modality, assay.name, label = paste0("Assay[", assay.name, "]")
  )

  cell_ids <- character(0)
  for (h in handles) {
    h2 <- .ic2_enrich_handle(h, load_dimnames = TRUE)
    cell_ids <- union(cell_ids, as.character(h2$cell_ids))
  }
  cd_ids <- rownames(x@cell_data)
  if (!is.null(cd_ids) && length(cd_ids)) {
    cell_ids <- intersect(cell_ids, cd_ids)
  }
  cell_ids <- as.character(cell_ids)
  n_cells <- length(cell_ids)
  if (n_cells < 50L) {
    stop("Need at least 50 cells in cell_data intersecting the assay.")
  }

  umis <- .ic2_doublets_library_sizes(x, cell_ids)
  size_factors <- umis / scale.factor
  size_factors[!is.finite(size_factors) | size_factors <= 0] <- 1

  features <- .ic2_doublets_resolve_features(
    x = x,
    modality = modality,
    handles = handles,
    cell_ids = cell_ids,
    method = method,
    features = features,
    n.features = n.features,
    sketch.cells = sketch.cells,
    chunk.size = chunk.size,
    seed = seed,
    rep = rep
  )
  ## Note: sketch.cells only affects mean-rank HVG selection above.
  ## PCA / project / artificials / kNN below always use all cell_ids.
  if (length(features) < 10L) {
    stop("Fewer than 10 features available for doublet PCA.")
  }

  n_sim <- max(10L, as.integer(round(n_cells * sim.doublet.ratio)))
  kk <- as.integer(min(n.neighbors, n_cells + n_sim - 2L))
  if (kk < 2L) stop("Not enough cells/artificials for kNN scoring.")

  rep <- .ic2_banner_start(rep, c(
    paste0("Modality: ", modality, " | Assay: ", assay.name),
    paste0(
      "Cells: ", .ic2_fmt_num(n_cells),
      " | Features: ", .ic2_fmt_num(length(features)),
      " | Artificial: ", .ic2_fmt_num(n_sim),
      " | pairing: ", pairing
    ),
    paste0(
      "npcs: ", npcs, " | k: ", kk,
      " | expected.doublet.rate: ", expected.doublet.rate,
      " | seed: ", seed
    )
  ))

  set.seed(seed)
  pairs <- .ic2_doublets_sample_pairs(
    n_cells = n_cells,
    n_sim = n_sim,
    umis = umis,
    pairing = pairing
  )

  .ic2_step(rep, "[1/4] PCA on real cells (streamed covariance)")
  pca_fit <- .ic2_pca_cov_stream(
    handles = handles,
    features = features,
    cell_ids = cell_ids,
    npcs = npcs,
    center = TRUE,
    scale. = TRUE,
    transform = "log2p1",
    chunk.size = chunk.size,
    size_factors = size_factors,
    progress = function(cur, tot, phase = NULL) {
      rep <<- .ic2_progress_bar(
        rep, cur, tot,
        prefix = paste0("  PCA ", if (is.null(phase)) "" else phase)
      )
    }
  )
  features <- rownames(pca_fit$rotation)
  rotation <- pca_fit$rotation
  center_vec <- pca_fit$center
  scale_vec <- pca_fit$scale
  npcs_use <- ncol(rotation)

  .ic2_step(rep, "[2/4] Project real cells")
  emb_real <- .ic2_pca_project(
    handles = handles,
    features = features,
    cell_ids = cell_ids,
    rotation = rotation,
    center = center_vec,
    scale = scale_vec,
    transform = "log2p1",
    chunk.size = chunk.size,
    size_factors = size_factors,
    progress = function(cur, tot) {
      rep <<- .ic2_progress_bar(rep, cur, tot, prefix = "  project real")
    }
  )

  .ic2_step(rep, "[3/4] Build + project artificial doublets")
  emb_art <- .ic2_doublets_project_artificial(
    handles = handles,
    features = features,
    cell_ids = cell_ids,
    pair1 = pairs$i1,
    pair2 = pairs$i2,
    umis = umis,
    rotation = rotation,
    center = center_vec,
    scale = scale_vec,
    scale.factor = scale.factor,
    chunk.size = min(as.integer(chunk.size), 20000L),
    progress = function(cur, tot) {
      rep <<- .ic2_progress_bar(rep, cur, tot, prefix = "  project art")
    }
  )

  .ic2_step(rep, "[4/4] Joint PCA kNN scores (FNN)")
  scores <- .ic2_doublets_knn_scores(
    emb_real = emb_real,
    emb_art = emb_art,
    k = kk,
    knn.chunk = knn.chunk,
    progress = function(cur, tot) {
      rep <<- .ic2_progress_bar(rep, cur, tot, prefix = "  kNN score")
    }
  )
  names(scores) <- cell_ids

  n_call <- max(1L, as.integer(round(n_cells * expected.doublet.rate)))
  ord <- order(scores, decreasing = TRUE, na.last = TRUE)
  thr <- scores[ord[[n_call]]]
  if (!is.finite(thr)) thr <- max(scores, na.rm = TRUE)
  ## Top fraction: ties at threshold included
  is_doublet <- scores >= thr
  ## Exact top-n when many ties at threshold
  if (sum(is_doublet) > n_call * 2L) {
    is_doublet <- rep(FALSE, n_cells)
    is_doublet[ord[seq_len(n_call)]] <- TRUE
    thr <- scores[ord[[n_call]]]
  }
  calls <- ifelse(is_doublet, "doublet", "singlet")
  names(calls) <- cell_ids

  stats.df <- data.frame(
    cell_id = cell_ids,
    doublet.score = as.numeric(scores),
    doublet = as.character(calls),
    stringsAsFactors = FALSE,
    row.names = cell_ids
  )

  if (!isTRUE(update.object)) {
    .ic2_finish(rep)
    return(stats.df)
  }

  x@cell_data$doublet.score <- NA_real_
  x@cell_data$doublet <- NA_character_
  x@cell_data[cell_ids, "doublet.score"] <- stats.df[cell_ids, "doublet.score"]
  x@cell_data[cell_ids, "doublet"] <- stats.df[cell_ids, "doublet"]
  x <- .ic2_persist_cell_data(x)

  ## Optional sidecar table under metadata/qc
  if (!is.null(x@storage$root_dir) && nzchar(x@storage$root_dir)) {
    qc_dir <- file.path(x@storage$root_dir, "metadata", "qc")
    dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
    out_tsv <- file.path(qc_dir, "doublets.tsv")
    utils::write.table(
      data.frame(
        cell_id = cell_ids,
        doublet.score = as.numeric(scores[cell_ids]),
        doublet = as.character(calls[cell_ids]),
        stringsAsFactors = FALSE
      ),
      file = out_tsv, sep = "\t", quote = FALSE, row.names = FALSE
    )
  } else {
    out_tsv <- NULL
  }

  x@params$qc$doublets <- list(
    modality = modality,
    assay.name = assay.name,
    expected.doublet.rate = expected.doublet.rate,
    sim.doublet.ratio = sim.doublet.ratio,
    n.neighbors = kk,
    npcs = npcs_use,
    n.features = length(features),
    method = method,
    pairing = pairing,
    scale.factor = scale.factor,
    sketch = sketch,
    sketch.cells = if (is.finite(sketch.cells)) as.numeric(sketch.cells) else NA_real_,
    sketch_scope = "hvg_mean_rank_only",
    seed = seed,
    threshold = as.numeric(thr),
    n_doublets = as.integer(sum(is_doublet)),
    n_cells = n_cells,
    n_artificial = n_sim
  )

  x <- .ic2_log_command(
    x, "run.doublets",
    arguments = list(
      modality = modality,
      assay.name = assay.name,
      expected.doublet.rate = expected.doublet.rate,
      sim.doublet.ratio = sim.doublet.ratio,
      n.neighbors = kk,
      npcs = npcs_use,
      pairing = pairing,
      sketch = sketch,
      sketch.cells = if (is.finite(sketch.cells)) as.numeric(sketch.cells) else NA_real_,
      seed = seed
    ),
    outputs = list(
      doublet.score = "cell_data$doublet.score",
      doublet = "cell_data$doublet",
      table = out_tsv,
      n_doublets = as.integer(sum(is_doublet)),
      threshold = as.numeric(thr)
    )
  )

  if (!is.null(x@storage$root_dir)) {
    rep <- .ic2_add_output(rep, "Archive", x@storage$root_dir)
  }
  rep <- .ic2_add_output(
    rep, "QC cols",
    "doublet.score, doublet  ->  cell_data"
  )
  if (!is.null(out_tsv)) {
    rep <- .ic2_add_output(rep, "Saved", out_tsv)
  }
  rep <- .ic2_add_scale(rep, c(
    "Mode:     HVG subset + streamed PCA + chunked FNN (no full gene x cell)",
    paste0(
      "Called:   ", .ic2_fmt_num(sum(is_doublet)), " / ",
      .ic2_fmt_num(n_cells), " doublets (rate=",
      signif(expected.doublet.rate, 3), ", thr=", signif(thr, 4), ")"
    )
  ))
  .ic2_finish(rep)
  x
}

#' Path to SODA \code{metadata/qc/doublets.tsv} when present
#' @keywords internal
.ic2_doublets_tsv_path <- function(x) {
  root <- tryCatch(x@storage$root_dir, error = function(e) NULL)
  if (is.null(root) || !nzchar(as.character(root)[1L])) {
    return(NA_character_)
  }
  p <- file.path(as.character(root)[1L], "metadata", "qc", "doublets.tsv")
  if (file.exists(p)) {
    normalizePath(p, winslash = "/", mustWork = FALSE)
  } else {
    NA_character_
  }
}

#' Merge \code{doublet.score} / \code{doublet} from \code{doublets.tsv} into cell_data
#'
#' Used when columns are missing from \code{cell_data} but
#' \code{metadata/qc/doublets.tsv} exists (e.g. after \code{open.soda} when
#' an older \code{cell_data.tsv} was loaded). Optionally persists the merged
#' table to the canonical SODA \code{metadata/cell_data.tsv}.
#'
#' @keywords internal
.ic2_ensure_doublet_cols <- function(x, persist = TRUE) {
  cd <- x@cell_data
  if (is.null(cd) || !is.data.frame(cd) || nrow(cd) < 1L) {
    return(list(x = x, loaded = FALSE, path = NA_character_))
  }
  has_score <- "doublet.score" %in% colnames(cd)
  has_call <- "doublet" %in% colnames(cd)
  if (isTRUE(has_score) && isTRUE(has_call)) {
    return(list(x = x, loaded = FALSE, path = NA_character_))
  }

  path <- .ic2_doublets_tsv_path(x)
  if (is.na(path)) {
    return(list(x = x, loaded = FALSE, path = NA_character_))
  }

  tab <- utils::read.delim(
    path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE
  )
  if (!"cell_id" %in% names(tab)) {
    stop("doublets.tsv is missing a 'cell_id' column: ", path)
  }
  ids <- as.character(tab$cell_id)
  rn <- rownames(cd)
  if (is.null(rn) || !length(rn)) {
    if ("cell_id" %in% colnames(cd)) {
      rn <- as.character(cd$cell_id)
      rownames(cd) <- rn
    } else {
      stop("cell_data has no rownames / cell_id; cannot merge doublets.tsv.")
    }
  }
  idx <- match(as.character(rn), ids)
  n_hit <- sum(!is.na(idx))
  if (n_hit < 1L) {
    stop(
      "No cell_id overlap between cell_data and doublets.tsv (", path, ")."
    )
  }

  if (!has_score) {
    if (!"doublet.score" %in% names(tab)) {
      stop("doublets.tsv is missing 'doublet.score': ", path)
    }
    cd[["doublet.score"]] <- NA_real_
    ok <- !is.na(idx)
    cd[["doublet.score"]][ok] <- as.numeric(tab[["doublet.score"]][idx[ok]])
  }
  if (!has_call) {
    if (!"doublet" %in% names(tab)) {
      stop("doublets.tsv is missing 'doublet': ", path)
    }
    cd[["doublet"]] <- NA_character_
    ok <- !is.na(idx)
    cd[["doublet"]][ok] <- as.character(tab[["doublet"]][idx[ok]])
  }

  x@cell_data <- cd
  if (isTRUE(persist)) {
    root <- tryCatch(x@storage$root_dir, error = function(e) NULL)
    if (!is.null(root) && nzchar(as.character(root)[1L])) {
      canon <- file.path(as.character(root)[1L], "metadata", "cell_data.tsv")
      ## Always refresh the canonical table open.soda loads.
      if (is.null(x@storage$metadata_paths) || !is.list(x@storage$metadata_paths)) {
        x@storage$metadata_paths <- list()
      }
      x@storage$metadata_paths$cell_data <- canon
    }
    x <- .ic2_persist_cell_data(x)
  }
  list(x = x, loaded = TRUE, path = path)
}


#' Alias for \code{\link{run.doublets}}
#' @inheritParams run.doublets
#' @export
i.doublets <- function(
    x,
    modality = "rna",
    assay.name = "counts",
    expected.doublet.rate = 0.05,
    sim.doublet.ratio = 1,
    n.neighbors = 30L,
    npcs = 30L,
    n.features = 2000L,
    method = c("auto", "gene.model", "base.mean.rank", "features"),
    features = NULL,
    pairing = c("random", "abundance"),
    scale.factor = 1e4,
    sketch = FALSE,
    sketch.cells = 50000L,
    chunk.size = 200000L,
    knn.chunk = 50000L,
    seed = 1,
    update.object = TRUE,
    verbose = TRUE
) {
  run.doublets(
    x = x,
    modality = modality,
    assay.name = assay.name,
    expected.doublet.rate = expected.doublet.rate,
    sim.doublet.ratio = sim.doublet.ratio,
    n.neighbors = n.neighbors,
    npcs = npcs,
    n.features = n.features,
    method = method,
    features = features,
    pairing = pairing,
    scale.factor = scale.factor,
    sketch = sketch,
    sketch.cells = sketch.cells,
    chunk.size = chunk.size,
    knn.chunk = knn.chunk,
    seed = seed,
    update.object = update.object,
    verbose = verbose
  )
}


#' Resolve sketch.cells for mean-rank HVG selection only
#'
#' Returns \code{Inf} when ranking should use all cells
#' (\code{sketch = FALSE}, \code{sketch.cells = NULL}, or non-finite).
#'
#' @keywords internal
.ic2_doublets_resolve_sketch_cells <- function(sketch, sketch.cells) {
  if (isFALSE(sketch)) return(Inf)
  if (is.null(sketch.cells)) return(Inf)
  if (is.logical(sketch.cells) && length(sketch.cells) == 1L) {
    ## sketch.cells = FALSE  ->  all cells; TRUE keeps default size
    if (isFALSE(sketch.cells)) return(Inf)
    return(50000)
  }
  sc <- suppressWarnings(as.numeric(sketch.cells)[1L])
  if (!is.finite(sc) || sc <= 0) return(Inf)
  sc
}


#' Library sizes for doublet norm (prefer qc.stats UMIs)
#' @keywords internal
.ic2_doublets_library_sizes <- function(x, cell_ids) {
  cell_ids <- as.character(cell_ids)
  umis <- rep(NA_real_, length(cell_ids))
  names(umis) <- cell_ids
  if ("UMIs" %in% colnames(x@cell_data)) {
    umis[] <- as.numeric(x@cell_data[cell_ids, "UMIs"])
  }
  if (any(!is.finite(umis) | umis <= 0)) {
    stop(
      "Missing/non-positive UMIs for ",
      sum(!is.finite(umis) | umis <= 0),
      " cells. Run qc.stats() before run.doublets()."
    )
  }
  umis
}


#' Resolve doublet feature set
#' @keywords internal
.ic2_doublets_resolve_features <- function(
    x,
    modality,
    handles,
    cell_ids,
    method,
    features,
    n.features,
    sketch.cells,
    chunk.size,
    seed,
    rep
) {
  gene_model <- x@modalities[[modality]]$gene.model %||% x@misc$gene.model
  if (identical(method, "auto")) {
    method <- if (!is.null(gene_model) && length(gene_model) >= 10L) {
      "gene.model"
    } else {
      "base.mean.rank"
    }
  }

  if (identical(method, "features")) {
    features <- unique(as.character(features))
    if (length(features) < 10L) {
      stop("method='features' needs at least 10 feature ids.")
    }
    .ic2_step(rep, paste0("Features: explicit (", .ic2_fmt_num(length(features)), ")"))
    return(features)
  }

  if (identical(method, "gene.model")) {
    features <- as.character(gene_model)
    if (is.null(features) || length(features) < 10L) {
      ## Portable SODA gene model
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
    if (is.null(features) || length(features) < 10L) {
      stop("No gene.model found. Run make.gene.model() or use method='base.mean.rank'.")
    }
    if (length(features) > n.features) {
      features <- features[seq_len(n.features)]
    }
    .ic2_step(rep, paste0(
      "Features: gene.model (", .ic2_fmt_num(length(features)), ")"
    ))
    return(unique(as.character(features)))
  }

  ## base.mean.rank: prefer gene.data / gene_stats, else sketch means
  gd <- x@modalities[[modality]]$gene.data
  if (is.null(gd)) {
    sp <- x@storage$metadata_paths$gene_stats
    cands <- c(
      sp,
      file.path(x@storage$root_dir, "metadata", paste0(modality, "_gene_stats.tsv")),
      file.path(x@storage$root_dir, "metadata", paste0(modality, "_gene_stats.rds"))
    )
    for (p in unique(cands[!vapply(
      cands,
      function(z) is.null(z) || !nzchar(as.character(z)[1L]),
      logical(1)
    )])) {
      if (!file.exists(p)) next
      gd <- tryCatch({
        if (grepl("\\.rds$", p, ignore.case = TRUE)) {
          readRDS(p)
        } else {
          .ic2_soda_read_table(p)
        }
      }, error = function(e) NULL)
      if (is.data.frame(gd) && nrow(gd) > 0L) break
    }
  }
  if (is.data.frame(gd) && nrow(gd) > 0L) {
    id_col <- if ("feature_id" %in% names(gd)) {
      "feature_id"
    } else if ("gene" %in% names(gd)) {
      "gene"
    } else {
      names(gd)[[1L]]
    }
    mean_col <- if ("mean" %in% names(gd)) {
      "mean"
    } else if ("avg" %in% names(gd)) {
      "avg"
    } else if ("baseMean" %in% names(gd)) {
      "baseMean"
    } else {
      NULL
    }
    if (!is.null(mean_col)) {
      ord <- order(as.numeric(gd[[mean_col]]), decreasing = TRUE, na.last = TRUE)
      features <- as.character(gd[[id_col]])[ord]
      features <- features[is.finite(as.numeric(gd[[mean_col]])[ord])]
      features <- unique(features)
      features <- features[seq_len(min(n.features, length(features)))]
      .ic2_step(rep, paste0(
        "Features: gene.stats mean-rank (", .ic2_fmt_num(length(features)), ")"
      ))
      return(features)
    }
  }

  n_cells <- length(cell_ids)
  use_all <- !is.finite(sketch.cells) || sketch.cells >= n_cells
  if (isTRUE(use_all)) {
    .ic2_step(rep, paste0(
      "Features: mean-rank HVG on all ", .ic2_fmt_num(n_cells),
      " cells (default; PCA fit + doublet scores always use all cells)"
    ))
  } else {
    .ic2_step(rep, paste0(
      "Features: mean-rank HVG on sketch of ",
      .ic2_fmt_num(min(as.integer(sketch.cells), n_cells)),
      " / ", .ic2_fmt_num(n_cells),
      " cells (opt-in sketch=TRUE; PCA fit + doublet scores still use all cells)"
    ))
  }
  .ic2_doublets_sketch_mean_rank(
    handles = handles,
    cell_ids = cell_ids,
    n.features = n.features,
    sketch.cells = sketch.cells,
    chunk.size = chunk.size,
    seed = seed
  )
}


#' Rank features by mean on a cell sketch or all cells (sparse rowSums)
#'
#' Used only for HVG / feature selection. Downstream PCA and doublet scores
#' always use the full cell set.
#'
#' @keywords internal
.ic2_doublets_sketch_mean_rank <- function(
    handles,
    cell_ids,
    n.features,
    sketch.cells,
    chunk.size,
    seed
) {
  set.seed(as.integer(seed))
  n_cells <- length(cell_ids)
  if (!is.finite(sketch.cells) || sketch.cells >= n_cells) {
    n_sk <- n_cells
    sk <- cell_ids
  } else {
    n_sk <- max(1L, as.integer(sketch.cells))
    sk <- cell_ids[sample.int(n_cells, n_sk)]
  }

  ## Feature universe from first handle (aligned across samples via union)
  all_features <- character(0)
  for (h in handles) {
    h2 <- .ic2_enrich_handle(h, load_dimnames = TRUE)
    all_features <- union(all_features, as.character(h2$feature_ids))
  }
  p <- length(all_features)
  if (p < 10L) stop("Assay has fewer than 10 features.")
  sum_g <- numeric(p)
  names(sum_g) <- all_features
  n_seen <- 0L
  remaining <- sk

  for (h in handles) {
    if (!length(remaining)) break
    h <- .ic2_enrich_handle(h, load_dimnames = TRUE)
    local <- intersect(remaining, h$cell_ids)
    if (!length(local)) next
    col_idx <- match(local, h$cell_ids)
    ord <- order(col_idx)
    local <- local[ord]
    col_idx <- col_idx[ord]
    starts <- seq.int(1L, length(col_idx), by = as.integer(chunk.size))
    for (s in starts) {
      e <- min(s + as.integer(chunk.size) - 1L, length(col_idx))
      cols <- col_idx[s:e]
      block <- .ic2_read_cols(h, cols)
      block <- .ic2_to_dgCMatrix(block)
      rs <- as.numeric(Matrix::rowSums(block))
      names(rs) <- h$feature_ids
      m <- match(names(rs), names(sum_g))
      ok <- which(!is.na(m))
      sum_g[m[ok]] <- sum_g[m[ok]] + rs[ok]
      n_seen <- n_seen + length(cols)
      rm(block)
    }
    remaining <- setdiff(remaining, local)
  }
  if (n_seen < 1L) stop("Sketch mean-rank saw 0 cells.")
  means <- sum_g / as.numeric(n_seen)
  ord <- order(means, decreasing = TRUE, na.last = TRUE)
  features <- names(means)[ord]
  features <- features[is.finite(means[ord]) & means[ord] > 0]
  features <- features[seq_len(min(as.integer(n.features), length(features)))]
  if (length(features) < 10L) {
    stop("Sketch mean-rank produced fewer than 10 features.")
  }
  features
}


#' Sample artificial doublet parent indices
#' @keywords internal
.ic2_doublets_sample_pairs <- function(n_cells, n_sim, umis, pairing) {
  n_cells <- as.integer(n_cells)
  n_sim <- as.integer(n_sim)
  if (identical(pairing, "abundance")) {
    w <- as.numeric(umis)
    w[!is.finite(w) | w < 0] <- 0
    if (sum(w) <= 0) w <- rep(1, n_cells)
    i1 <- sample.int(n_cells, n_sim, replace = TRUE, prob = w)
    i2 <- sample.int(n_cells, n_sim, replace = TRUE, prob = w)
  } else {
    i1 <- sample.int(n_cells, n_sim, replace = TRUE)
    i2 <- sample.int(n_cells, n_sim, replace = TRUE)
  }
  ## Avoid identical parents when possible
  same <- i1 == i2
  if (any(same) && n_cells > 1L) {
    i2[same] <- ((i1[same]) %% n_cells) + 1L
  }
  list(i1 = as.integer(i1), i2 = as.integer(i2))
}


#' Project artificial doublets into real-cell PCA space (chunked)
#'
#' Loads only parent cells needed per chunk (HVG rows), sums pairs in count
#' space, library-normalizes with UMI1+UMI2, log2p1, then projects.
#'
#' @keywords internal
.ic2_doublets_project_artificial <- function(
    handles,
    features,
    cell_ids,
    pair1,
    pair2,
    umis,
    rotation,
    center,
    scale,
    scale.factor,
    chunk.size = 20000L,
    progress = NULL
) {
  features <- as.character(features)
  cell_ids <- as.character(cell_ids)
  n_sim <- length(pair1)
  npcs <- ncol(rotation)
  out <- matrix(
    0, nrow = n_sim, ncol = npcs,
    dimnames = list(paste0("ART", seq_len(n_sim)), colnames(rotation))
  )

  center <- as.numeric(center)
  scale <- as.numeric(scale)
  scale[!is.finite(scale) | scale < 1e-8] <- 1
  R2 <- rotation / scale
  offset <- as.numeric(crossprod(center / scale, rotation))

  chunk.size <- as.integer(chunk.size)
  if (!is.finite(chunk.size) || chunk.size < 1L) chunk.size <- 20000L
  starts <- seq.int(1L, n_sim, by = chunk.size)

  for (si in seq_along(starts)) {
    s <- starts[[si]]
    e <- min(s + chunk.size - 1L, n_sim)
    idx <- s:e
    p1 <- pair1[idx]
    p2 <- pair2[idx]
    parents <- unique(c(p1, p2))
    parent_ids <- cell_ids[parents]

    ## features x parents (sparse)
    mat <- .ic2_load_cells_by_features_sparse(
      handles = handles,
      features = features,
      cell_ids = parent_ids,
      chunk.size = max(chunk.size, 50000L),
      transform = "none",
      size_factors = NULL
    )
    ## cells x features -> features x cells for column ops
    mat <- Matrix::t(mat)
    ## Align to parent order
    mat <- mat[, parent_ids, drop = FALSE]

    ## Map pair indices into parent columns
    map <- match(cell_ids[p1], parent_ids)
    map2 <- match(cell_ids[p2], parent_ids)
    ## Sum pairs (features x chunk)
    art <- mat[, map, drop = FALSE] + mat[, map2, drop = FALSE]
    sf <- (as.numeric(umis[p1]) + as.numeric(umis[p2])) / scale.factor
    sf[!is.finite(sf) | sf <= 0] <- 1
    colnames(art) <- paste0("ART", idx)
    art <- .ic2_scale_cols_by_sf(art, stats::setNames(sf, colnames(art)))
    art <- .ic2_assay_transform_block(art, transform = "log2p1")
    if (inherits(art, "Matrix")) {
      emb <- as.matrix(Matrix::crossprod(art, R2))
    } else {
      emb <- crossprod(as.matrix(art), R2)
    }
    emb <- sweep(emb, 2L, offset, "-")
    rownames(emb) <- colnames(art)
    out[idx, ] <- emb
    rm(mat, art, emb)
    if (is.function(progress)) progress(e, n_sim)
  }
  if (any(!is.finite(out))) out[!is.finite(out)] <- 0
  if (is.function(progress)) progress(n_sim, n_sim)
  out
}


#' Fraction of artificial neighbors in joint PCA space (chunked FNN)
#' @keywords internal
.ic2_doublets_knn_scores <- function(
    emb_real,
    emb_art,
    k = 30L,
    knn.chunk = 50000L,
    progress = NULL
) {
  n_real <- nrow(emb_real)
  n_art <- nrow(emb_art)
  k <- as.integer(k)
  ## Include self in the reference; query with k+1 and drop self hits
  joint <- rbind(emb_real, emb_art)
  kk <- min(as.integer(k) + 1L, nrow(joint) - 1L)
  if (kk < 2L) stop("Joint embedding too small for kNN.")

  scores <- numeric(n_real)
  knn.chunk <- as.integer(knn.chunk)
  if (!is.finite(knn.chunk) || knn.chunk < 1L) knn.chunk <- 50000L
  starts <- seq.int(1L, n_real, by = knn.chunk)
  for (si in seq_along(starts)) {
    s <- starts[[si]]
    e <- min(s + knn.chunk - 1L, n_real)
    kn <- FNN::get.knnx(
      data = joint,
      query = emb_real[s:e, , drop = FALSE],
      k = kk
    )
    idx <- kn$nn.index
    own <- s:e
    ## Query points sit in `joint`, so self (dist 0) is usually column 1.
    ## Drop it vectorized; fall back per-row only for rare non-self first hits.
    if (ncol(idx) > 1L) {
      first_self <- idx[, 1L] == own
      nbr <- idx[, -1L, drop = FALSE]
      frac <- rowMeans(nbr > n_real)
      if (!all(first_self)) {
        bad <- which(!first_self)
        for (r in bad) {
          hit <- idx[r, ]
          hit <- hit[hit != own[[r]]]
          if (length(hit) > k) hit <- hit[seq_len(k)]
          frac[[r]] <- if (length(hit)) mean(hit > n_real) else 0
        }
      }
      scores[s:e] <- frac
    } else {
      scores[s:e] <- as.numeric(idx[, 1L] > n_real)
    }
    if (is.function(progress)) progress(e, n_real)
  }
  if (is.function(progress)) progress(n_real, n_real)
  scores
}
