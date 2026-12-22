#' Doublet diagnostic multi-panel plot
#'
#' Static (and optional HTML) publication-style figure for
#' \code{\link{run.doublets}} results. When \code{doublet.score} /
#' \code{doublet} are missing from \code{cell_data} but
#' \code{metadata/qc/doublets.tsv} exists, columns are auto-merged (same
#' behaviour as \code{\link{cell.filter}}).
#'
#' Layout (2 x 2), styled like classic \code{\link{stats.plot}}:
#' \enumerate{
#'   \item Detected genes x log10(UMI), colour = doublet.score (gray to red;
#'         auto-binned mean score for large n; called doublets outlined)
#'   \item Doublet score violin/box by \code{group.by}, with call threshold
#'   \item UMIs x nGenes, colour = doublet.score (called doublets outlined)
#'   \item Score histogram with call-threshold line and %% called
#' }
#'
#' The call threshold is inferred as the minimum \code{doublet.score} among
#' cells labelled \code{doublet} (the quantile cut from
#' \code{expected.doublet.rate} in \code{\link{run.doublets}}). When
#' \code{x@params$qc$doublets$threshold} is present it is preferred.
#'
#' @param x An \code{iCellR} object.
#' @param out.name Output path prefix (no extension). Default
#'   \code{"doublets_plot"}.
#' @param format Character vector: \code{"png"}, \code{"pdf"}, \code{"svg"},
#'   and/or \code{"html"}. Default \code{c("png", "html")}.
#' @param group.by Metadata column for the score box panel. Default
#'   \code{"condition_id"}.
#' @param max.cells Max cells drawn / embedded. Default \code{500000}.
#' @param bins Hex / 2d bin count when auto-binning the genes x log10(UMI)
#'   panel. Default \code{60}.
#' @param width,height Device size in inches for static exports.
#' @param dpi PNG resolution. Default \code{300}.
#' @param seed RNG seed when downsampling.
#' @param verbose Progress reporter style.
#'
#' @return Invisibly, a named character vector of files written. When
#'   columns are merged from \code{doublets.tsv}, they are persisted into
#'   the SODA \code{cell_data} table when possible.
#'
#' @examples
#' \dontrun{
#' obj <- run.doublets(obj)
#' doublets.plot(obj, out.name = "plot_doublets")
#' doublets.plot(obj, out.name = "plot_doublets", format = "png")
#' }
#'
#' @seealso \code{\link{run.doublets}}, \code{\link{stats.plot}},
#'   \code{\link{cell.filter}}
#'
#' @export
doublets.plot <- function(
    x,
    out.name = "doublets_plot",
    format = c("png", "html"),
    group.by = "condition_id",
    max.cells = 500000L,
    bins = 60L,
    width = 12,
    height = 10,
    dpi = 300,
    seed = 1L,
    verbose = TRUE
) {
  .ic2_require_object(x)
  rep <- .ic2_new_reporter("doublets.plot", verbose, soda_root = x@storage$root_dir)

  format <- unique(tolower(as.character(format)))
  ok_fmt <- c("html", "pdf", "png", "svg")
  bad <- setdiff(format, ok_fmt)
  if (length(bad)) {
    stop(
      "Unknown format(s): ", paste(bad, collapse = ", "),
      ". Use: ", paste(ok_fmt, collapse = ", ")
    )
  }
  if (!length(format)) format <- c("png", "html")

  ## Ensure doublet columns (sidecar TSV or cell_data).
  merged <- .ic2_ensure_doublet_cols(x, persist = TRUE)
  x <- merged$x
  if (isTRUE(merged$loaded)) {
    .ic2_step(rep, paste0(
      "Loaded doublet calls from metadata/qc/", basename(merged$path)
    ))
  }
  cd <- x@cell_data
  if (is.null(cd) || !is.data.frame(cd) || nrow(cd) < 1L) {
    stop("'x@cell_data' is empty.")
  }
  if (!all(c("doublet.score", "nGenes", "UMIs") %in% colnames(cd))) {
    miss <- setdiff(c("doublet.score", "nGenes", "UMIs"), colnames(cd))
    stop(
      "Missing columns in cell_data: ", paste(miss, collapse = ", "),
      ". Run qc.stats() and run.doublets() (or keep metadata/qc/doublets.tsv)."
    )
  }
  if (!"doublet" %in% colnames(cd)) {
    cd$doublet <- NA_character_
  }
  if (!group.by %in% colnames(cd)) {
    cd[[group.by]] <- "all"
  }
  cond <- as.character(cd[[group.by]])
  cond[is.na(cond) | !nzchar(cond)] <- "all"

  qc_num <- function(z) {
    if (is.factor(z)) z <- as.character(z)
    as.numeric(z)
  }
  df <- data.frame(
    cell_id = as.character(rownames(cd)),
    condition_id = cond,
    nGenes = qc_num(cd[["nGenes"]]),
    UMIs = qc_num(cd[["UMIs"]]),
    doublet.score = pmin(pmax(qc_num(cd[["doublet.score"]]), 0), 1),
    doublet = as.character(cd[["doublet"]]),
    stringsAsFactors = FALSE
  )
  df$doublet[!df$doublet %in% c("singlet", "doublet")] <- NA_character_
  df$log10_UMI <- log10(pmax(df$UMIs, 1))

  n_all <- nrow(df)
  max.cells <- as.integer(max.cells)
  if (is.finite(max.cells) && n_all > max.cells) {
    set.seed(as.integer(seed))
    df <- df[sample.int(n_all, max.cells), , drop = FALSE]
    .ic2_step(rep, paste0(
      "Downsampled ", .ic2_fmt_num(n_all), "  ->  ",
      .ic2_fmt_num(nrow(df)), " cells"
    ))
  }

  thr_param <- tryCatch(
    as.numeric(x@params$qc$doublets$threshold)[1L],
    error = function(e) NA_real_
  )
  call_stats <- .ic2_dbl_plot_call_stats(df, thr = thr_param)
  .ic2_step(rep, paste0(
    "Call: thr",
    if (is.finite(call_stats$thr)) paste0("=", signif(call_stats$thr, 3)) else " = NA",
    "  |  called ", .ic2_fmt_num(call_stats$n_call),
    " (", sprintf("%.1f", call_stats$pct), "%)"
  ))

  out_stem <- .ic2_doublets_plot_stem(out.name)
  written <- character()

  static_formats <- intersect(format, c("pdf", "png", "svg"))
  if (length(static_formats)) {
    .ic2_step(rep, paste0(
      "Writing static export(s): ", paste(static_formats, collapse = ", ")
    ))
    for (fmt in static_formats) {
      fpath <- paste0(out_stem, ".", fmt)
      .ic2_doublets_plot_write_static(
        df,
        file = fpath,
        format = fmt,
        bins = bins,
        width = width,
        height = height,
        dpi = dpi,
        call_stats = call_stats
      )
      written <- c(written, stats::setNames(fpath, fmt))
    }
  }

  if ("html" %in% format) {
    .ic2_step(rep, "Writing interactive HTML")
    fhtml <- paste0(out_stem, ".html")
    .ic2_doublets_plot_write_html(
      df, fhtml, bins = bins, call_stats = call_stats
    )
    written <- c(written, html = fhtml)
  }

  .ic2_finish(rep, extra_lines = paste0(
    "Wrote: ", paste(basename(written), collapse = ", ")
  ))
  invisible(written)
}

#' Output stem for doublets.plot (directory-safe).
#' @keywords internal
.ic2_doublets_plot_stem <- function(out.name) {
  out.name <- path.expand(as.character(out.name)[1L])
  if (dir.exists(out.name) || grepl("[/\\\\]$", out.name)) {
    dir.create(out.name, recursive = TRUE, showWarnings = FALSE)
    return(file.path(sub("[/\\\\]$", "", out.name), "doublets_plot"))
  }
  parent <- dirname(out.name)
  if (!identical(parent, ".") && !dir.exists(parent)) {
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  }
  sub("\\.(html|pdf|png|svg)$", "", out.name, ignore.case = TRUE)
}

#' Gray -> red continuous score palette (same family as mito% QC scatter).
#' @keywords internal
.ic2_dbl_plot_score_cols <- function() {
  c("#E8E8E8", "#F4A582", "#B2182B")
}

#' Called-doublet highlight colour (outline / hist fill accent).
#' @keywords internal
.ic2_dbl_plot_call_col <- function() {
  "#1B1B1B"
}

#' @keywords internal
.ic2_dbl_plot_bin_threshold <- function(n) {
  n <- as.integer(n)[1L]
  if (!is.finite(n) || n < 1L) return(50000L)
  if (n >= 2e5) return(25000L)
  if (n >= 1e5) return(40000L)
  50000L
}

#' Infer call threshold and %% called from labels (or stored thr).
#' @keywords internal
.ic2_dbl_plot_call_stats <- function(df, thr = NA_real_) {
  n <- nrow(df)
  called <- !is.na(df$doublet) & df$doublet == "doublet"
  n_call <- sum(called, na.rm = TRUE)
  pct <- if (is.finite(n) && n > 0L) 100 * n_call / n else NA_real_
  thr <- as.numeric(thr)[1L]
  if (!is.finite(thr) && n_call > 0L) {
    thr <- suppressWarnings(min(df$doublet.score[called], na.rm = TRUE))
  }
  if (!is.finite(thr)) thr <- NA_real_
  list(
    n = as.integer(n),
    n_call = as.integer(n_call),
    pct = as.numeric(pct),
    thr = as.numeric(thr),
    called = called
  )
}

#' Compact thr / %% annotation for titles and HTML.
#' @keywords internal
.ic2_dbl_plot_call_label <- function(call_stats) {
  thr <- call_stats$thr
  pct <- call_stats$pct
  n_call <- call_stats$n_call
  thr_txt <- if (is.finite(thr)) {
    paste0("thr~", format(signif(thr, 3), trim = TRUE, scientific = FALSE))
  } else {
    "thr=NA"
  }
  pct_txt <- if (is.finite(pct)) {
    paste0(
      "~", format(round(pct, 1), nsmall = 1, trim = TRUE),
      "% called (", format(n_call, big.mark = ","), ")"
    )
  } else {
    "called=NA"
  }
  paste(thr_txt, pct_txt, sep = "  |  ")
}

#' @keywords internal
.ic2_dbl_plot_log10_labels <- function(x) {
  x <- as.numeric(x)
  out <- rep(NA_character_, length(x))
  ok <- is.finite(x)
  if (any(ok)) {
    xr <- round(x[ok], 2)
    out[ok] <- ifelse(
      abs(xr - round(xr)) < 1e-8,
      format(as.integer(round(xr)), trim = TRUE),
      format(xr, trim = TRUE, scientific = FALSE)
    )
  }
  out
}

#' Overlay called doublets as open circles (clear vs score colour).
#' @keywords internal
.ic2_dbl_plot_add_called <- function(p, df, xvar, yvar, ink = "#1F1F1F") {
  dbl <- df[!is.na(df$doublet) & df$doublet == "doublet", , drop = FALSE]
  if (nrow(dbl) < 1L) return(p)
  ## Cap overlay for readability on huge objects
  if (nrow(dbl) > 25000L) {
    set.seed(1L)
    dbl <- dbl[sample.int(nrow(dbl), 25000L), , drop = FALSE]
  }
  p +
    ggplot2::geom_point(
      data = dbl,
      ggplot2::aes(.data[[xvar]], .data[[yvar]]),
      inherit.aes = FALSE,
      shape = 21, fill = NA, colour = ink,
      size = 1.35, stroke = 0.45, alpha = 0.95
    )
}

#' Build the four ggplot panels for doublets.plot
#' @keywords internal
.ic2_doublets_plot_panels <- function(df, bins = 60L, call_stats = NULL) {
  if (is.null(call_stats)) {
    call_stats <- .ic2_dbl_plot_call_stats(df)
  }
  cond_levels <- .ic2_qc_dash_cond_levels(df$condition_id)
  df$condition_id <- factor(as.character(df$condition_id), levels = cond_levels)
  n_cond <- length(cond_levels)
  ink <- "#1F1F1F"
  mute <- "#6E6E6E"
  theme_qc <- .ic2_qc_dash_theme(ink, mute, n_cond = n_cond)
  score_cols <- .ic2_dbl_plot_score_cols()
  call_col <- .ic2_dbl_plot_call_col()
  n <- nrow(df)
  thr_bin <- .ic2_dbl_plot_bin_threshold(n)
  use_bin <- n >= thr_bin
  call_lab <- .ic2_dbl_plot_call_label(call_stats)
  thr <- call_stats$thr

  lim_log <- range(df$log10_UMI[is.finite(df$log10_UMI)], na.rm = TRUE)
  if (!all(is.finite(lim_log))) lim_log <- c(2, 5)
  pad <- diff(lim_log)
  if (!is.finite(pad) || pad <= 0) pad <- 1
  lim_log <- c(lim_log[1] - 0.04 * pad, lim_log[2] + 0.04 * pad)
  log_breaks <- pretty(lim_log, n = 5)
  log_breaks <- log_breaks[is.finite(log_breaks)]

  ## Panel 1: genes x log10(UMI) coloured by score (+ called outlines)
  if (isTRUE(use_bin) && requireNamespace("hexbin", quietly = TRUE)) {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$log10_UMI, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_hex(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub1 <- paste0("Hex mean doublet.score; black rings = called  |  ", call_lab)
  } else if (isTRUE(use_bin)) {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$log10_UMI, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_2d(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub1 <- paste0("Binned mean doublet.score; black rings = called  |  ", call_lab)
  } else {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$log10_UMI, colour = .data$doublet.score)
    ) +
      ggplot2::geom_point(size = 0.55, alpha = 0.75, stroke = 0) +
      ggplot2::scale_colour_gradientn(
        colours = score_cols, name = "score",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub1 <- paste0("Colour = doublet.score; black rings = called  |  ", call_lab)
  }
  p1 <- .ic2_dbl_plot_add_called(p1, df, "nGenes", "log10_UMI", ink = call_col)
  p1 <- p1 +
    ggplot2::scale_y_continuous(
      breaks = log_breaks,
      labels = .ic2_dbl_plot_log10_labels
    ) +
    ggplot2::coord_cartesian(ylim = lim_log) +
    ggplot2::labs(
      title = "Detected genes  x  log10(UMI)",
      subtitle = sub1,
      x = "nGenes", y = expression(log[10](UMIs))
    ) +
    theme_qc +
    ggplot2::theme(legend.position = "right")

  ## Panel 2: score by condition + threshold line
  p2 <- .ic2_qc_dash_box(
    df, yvar = "doublet.score", ylab = "doublet.score",
    title = "Doublet score / cell",
    cut = NULL, theme_qc = theme_qc, ink = ink, n_cond = n_cond
  ) +
    ggplot2::coord_cartesian(ylim = c(0, 1))
  if (is.finite(thr)) {
    p2 <- p2 +
      ggplot2::geom_hline(
        yintercept = thr, colour = call_col, linetype = "dashed", linewidth = 0.55
      ) +
      ggplot2::annotate(
        "text",
        x = Inf, y = thr,
        label = paste0(" thr=", format(signif(thr, 3), trim = TRUE)),
        hjust = 1.05, vjust = -0.4, size = 3.1, colour = call_col
      )
  }
  p2 <- p2 + ggplot2::labs(subtitle = call_lab)

  ## Panel 3: UMIs x nGenes coloured by score (+ called outlines)
  lim_g <- range(df$nGenes, na.rm = TRUE)
  lim_u <- range(df$UMIs, na.rm = TRUE)
  pad_r <- function(r, p = 0.04) {
    d <- diff(r)
    if (!is.finite(d) || d <= 0) d <- 1
    c(r[1] - p * d, r[2] + p * d)
  }
  lim_g <- pad_r(lim_g)
  lim_u <- pad_r(lim_u)
  umi_breaks <- pretty(lim_u, n = 5)
  umi_breaks <- umi_breaks[is.finite(umi_breaks)]

  if (isTRUE(use_bin) && requireNamespace("hexbin", quietly = TRUE)) {
    p3 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$UMIs, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_hex(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub3 <- "Hex mean doublet.score; black rings = called"
  } else if (isTRUE(use_bin)) {
    p3 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$UMIs, z = .data$doublet.score)
    ) +
      ggplot2::stat_summary_2d(fun = mean, bins = as.integer(bins)) +
      ggplot2::scale_fill_gradientn(
        colours = score_cols, name = "mean\nscore",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub3 <- "Binned mean doublet.score; black rings = called"
  } else {
    p3 <- ggplot2::ggplot(
      df,
      ggplot2::aes(.data$nGenes, .data$UMIs, colour = .data$doublet.score)
    ) +
      ggplot2::geom_point(size = 0.5, alpha = 0.75, stroke = 0) +
      ggplot2::scale_colour_gradientn(
        colours = score_cols, name = "score",
        limits = c(0, 1), na.value = "#EEEEEE"
      )
    sub3 <- "Colour = doublet.score; black rings = called"
  }
  p3 <- .ic2_dbl_plot_add_called(p3, df, "nGenes", "UMIs", ink = call_col)
  p3 <- p3 +
    ggplot2::scale_y_continuous(
      breaks = umi_breaks,
      labels = .ic2_qc_umi_labels
    ) +
    ggplot2::coord_cartesian(xlim = lim_g, ylim = lim_u, expand = FALSE) +
    ggplot2::labs(
      title = "UMI  x  genes",
      subtitle = sub3,
      x = "nGenes", y = "UMIs"
    ) +
    theme_qc +
    ggplot2::theme(legend.position = "right")

  ## Panel 4: score histogram + threshold
  df$call_bin <- ifelse(
    !is.na(df$doublet) & df$doublet == "doublet",
    "called doublet",
    "singlet / other"
  )
  df$call_bin <- factor(
    df$call_bin,
    levels = c("singlet / other", "called doublet")
  )
  fill_map <- c(
    "singlet / other" = "#BDBDBD",
    "called doublet" = "#B2182B"
  )
  p4 <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$doublet.score, fill = .data$call_bin)
  ) +
    ggplot2::geom_histogram(
      bins = 40L, boundary = 0, closed = "right",
      colour = "#FFFFFF", linewidth = 0.15, alpha = 0.95
    ) +
    ggplot2::scale_fill_manual(values = fill_map, name = NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::labs(
      title = "Doublet score distribution",
      subtitle = call_lab,
      x = "doublet.score", y = "cells"
    ) +
    theme_qc +
    ggplot2::theme(
      legend.position = "bottom",
      legend.direction = "horizontal"
    )
  if (is.finite(thr)) {
    p4 <- p4 +
      ggplot2::geom_vline(
        xintercept = thr, colour = call_col, linetype = "dashed", linewidth = 0.6
      ) +
      ggplot2::annotate(
        "text",
        x = thr, y = Inf,
        label = paste0(" thr=", format(signif(thr, 3), trim = TRUE), " "),
        hjust = -0.05, vjust = 1.4, size = 3.1, colour = call_col
      )
  }

  list(
    genes_logumi = p1,
    score_box = p2,
    umi_genes = p3,
    score_hist = p4,
    n_cond = n_cond,
    ink = ink,
    n = n,
    call_stats = call_stats,
    call_lab = call_lab
  )
}

#' @keywords internal
.ic2_doublets_plot_write_static <- function(
    df, file, format, bins = 60L, width = 12, height = 10, dpi = 300,
    call_stats = NULL
) {
  panels <- .ic2_doublets_plot_panels(df, bins = bins, call_stats = call_stats)
  n_cond <- panels$n_cond
  ink <- panels$ink
  header <- sprintf(
    "Doublet diagnostics    |    %s cells    |    %s sample%s    |    %s",
    format(panels$n, big.mark = ","),
    n_cond,
    if (n_cond == 1L) "" else "s",
    panels$call_lab
  )
  width <- max(as.numeric(width), 11 + 0.25 * max(0, n_cond - 4))
  height <- max(as.numeric(height), 9.5)

  if (requireNamespace("ggpubr", quietly = TRUE)) {
    grob <- ggpubr::ggarrange(
      panels$genes_logumi, panels$score_box,
      panels$umi_genes, panels$score_hist,
      ncol = 2, nrow = 2,
      align = "none"
    )
    grob <- ggpubr::annotate_figure(
      grob,
      top = ggpubr::text_grob(
        header, face = "bold", size = 11, color = ink, hjust = 0, x = 0.01
      )
    )
  } else {
    main <- grid::textGrob(
      header,
      gp = grid::gpar(fontsize = 11, col = ink, fontface = "bold"),
      x = 0.01, hjust = 0
    )
    grob <- gridExtra::arrangeGrob(
      panels$genes_logumi, panels$score_box,
      panels$umi_genes, panels$score_hist,
      ncol = 2, top = main
    )
  }

  format <- tolower(format)
  if (identical(format, "pdf")) {
    ggplot2::ggsave(file, grob, width = width, height = height, device = grDevices::pdf)
  } else if (identical(format, "svg")) {
    ggplot2::ggsave(file, grob, width = width, height = height, device = grDevices::svg)
  } else if (identical(format, "png")) {
    ggplot2::ggsave(file, grob, width = width, height = height, dpi = dpi, device = "png")
  } else {
    stop("Unsupported static format: ", format)
  }
  invisible(file)
}

#' Lightweight Plotly HTML for doublets.plot
#' @keywords internal
.ic2_doublets_plot_write_html <- function(
    df, file, bins = 60L, call_stats = NULL
) {
  if (is.null(call_stats)) {
    call_stats <- .ic2_dbl_plot_call_stats(df)
  }
  payload <- list(
    qc = df[, c(
      "cell_id", "condition_id", "nGenes", "UMIs",
      "doublet.score", "doublet"
    ), drop = FALSE],
    condition_order = as.list(.ic2_qc_dash_cond_levels(df$condition_id)),
    bins = as.integer(bins),
    score_cols = list(
      list(0, "#E8E8E8"), list(0.5, "#F4A582"), list(1, "#B2182B")
    ),
    thr = if (is.finite(call_stats$thr)) call_stats$thr else NULL,
    n_call = call_stats$n_call,
    pct_call = call_stats$pct,
    call_label = .ic2_dbl_plot_call_label(call_stats)
  )
  json <- jsonlite::toJSON(
    payload, dataframe = "rows", auto_unbox = TRUE, digits = 6, null = "null"
  )
  html <- paste0(
'<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Doublet diagnostics</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<style>
  body{font-family:Avenir Next,Segoe UI,Helvetica Neue,Arial,sans-serif;margin:0;background:#fafafa;color:#1f1f1f}
  header{padding:18px 22px 8px;border-bottom:1px solid #e5e5e5;background:#fff}
  h1{font-size:18px;margin:0 0 4px}
  .lede{color:#6e6e6e;font-size:13px;margin:0}
  .grid{display:grid;grid-template-columns:1fr 1fr;gap:14px;padding:16px 22px 28px}
  .card{background:#fff;border:1px solid #e8e8e8;border-radius:8px;padding:8px 8px 4px;min-height:360px}
  .plot{width:100%;height:340px}
  @media (max-width:960px){.grid{grid-template-columns:1fr}}
</style></head><body>
<header>
  <h1>Doublet diagnostics</h1>
  <p class="lede" id="lede">genes x log10(UMI) - score by sample - UMI x genes - score hist</p>
</header>
<div class="grid">
  <div class="card"><div class="plot" id="p1"></div></div>
  <div class="card"><div class="plot" id="p2"></div></div>
  <div class="card"><div class="plot" id="p3"></div></div>
  <div class="card"><div class="plot" id="p4"></div></div>
</div>
<script>
const D=', json, ';
(function(){
  const qc=D.qc||[];
  const order=(D.condition_order||[]).map(String);
  const cols=["#4C78A8","#F58518","#54A24B","#E45756","#72B7B2","#B279A2","#FF9DA6","#9D755D"];
  const scoreCols=D.score_cols||[[0,"#E8E8E8"],[0.5,"#F4A582"],[1,"#B2182B"]];
  const n=qc.length;
  const thr=(D.thr==null||D.thr===undefined)?null:+D.thr;
  const callLab=D.call_label||"";
  document.getElementById("lede").textContent=
    "n="+n.toLocaleString()+" cells  |  gray->red = doublet.score  |  black rings = called  |  "+callLab;
  const ngenes=qc.map(r=>+r.nGenes);
  const umis=qc.map(r=>+r.UMIs);
  const logu=qc.map(r=>Math.log10(Math.max(+r.UMIs,1)));
  const score=qc.map(r=>+r["doublet.score"]);
  const call=qc.map(r=>String(r.doublet||""));
  const isDbl=call.map(c=>c==="doublet");
  const thrBin=n>=2e5?25000:n>=1e5?40000:50000;
  const useBin=n>=thrBin;
  const layoutBase={
    paper_bgcolor:"#fff", plot_bgcolor:"#fff",
    font:{family:"Avenir Next, Segoe UI, Helvetica Neue, Arial, sans-serif", size:12, color:"#1f1f1f"},
    margin:{l:58,r:70,t:42,b:48}
  };
  const cfg={responsive:true, displaylogo:false};
  const thrShapeY=thr==null?[]:[{type:"line", xref:"paper", x0:0, x1:1, y0:thr, y1:thr,
    line:{color:"#1B1B1B", width:1.4, dash:"dash"}}];
  const thrShapeX=thr==null?[]:[{type:"line", yref:"paper", y0:0, y1:1, x0:thr, x1:thr,
    line:{color:"#1B1B1B", width:1.4, dash:"dash"}}];
  function calledOverlay(xs, ys){
    const xd=[], yd=[];
    for(let i=0;i<isDbl.length;i++){
      if(isDbl[i]){ xd.push(xs[i]); yd.push(ys[i]); }
    }
    if(!xd.length || xd.length>25000) return null;
    return {type:"scattergl", mode:"markers", name:"called doublet",
      x:xd, y:yd, marker:{size:7, color:"rgba(0,0,0,0)", line:{width:1.1, color:"#1B1B1B"}},
      hoverinfo:"skip"};
  }

  if(useBin){
    const t1=[{
      type:"histogram2d", x:ngenes, y:logu, z:score, histfunc:"avg",
      nbinsx:D.bins||60, nbinsy:D.bins||60,
      colorscale:scoreCols, zmin:0, zmax:1,
      colorbar:{title:"mean score", thickness:12, len:0.55}
    }];
    const o1=calledOverlay(ngenes, logu); if(o1) t1.push(o1);
    Plotly.newPlot("p1", t1, Object.assign({}, layoutBase, {
      title:{text:"Detected genes x log10(UMI)  |  mean score + called", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"log10(UMIs)"},
      legend:{orientation:"h", y:1.12}
    }), cfg);
    const t3=[{
      type:"histogram2d", x:ngenes, y:umis, z:score, histfunc:"avg",
      nbinsx:D.bins||60, nbinsy:D.bins||60,
      colorscale:scoreCols, zmin:0, zmax:1,
      colorbar:{title:"mean score", thickness:12, len:0.55}
    }];
    const o3=calledOverlay(ngenes, umis); if(o3) t3.push(o3);
    Plotly.newPlot("p3", t3, Object.assign({}, layoutBase, {
      title:{text:"UMI x genes  |  mean score + called", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"UMIs", separatethousands:true},
      legend:{orientation:"h", y:1.12}
    }), cfg);
  } else {
    const t1=[{
      type:"scattergl", mode:"markers", name:"cells",
      x:ngenes, y:logu, customdata:score,
      marker:{size:4, opacity:0.75, color:score, colorscale:scoreCols, cmin:0, cmax:1,
        colorbar:{title:"score", thickness:12, len:0.55}, line:{width:0}},
      hovertemplate:"nGenes=%{x}<br>log10(UMI)=%{y:.2f}<br>score=%{customdata:.3f}<extra></extra>"
    }];
    const o1=calledOverlay(ngenes, logu); if(o1) t1.push(o1);
    Plotly.newPlot("p1", t1, Object.assign({}, layoutBase, {
      title:{text:"Detected genes x log10(UMI)  |  doublet.score", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"log10(UMIs)"},
      legend:{orientation:"h", y:1.12}
    }), cfg);
    const t3=[{
      type:"scattergl", mode:"markers", name:"cells",
      x:ngenes, y:umis, customdata:score,
      marker:{size:4, opacity:0.75, color:score, colorscale:scoreCols, cmin:0, cmax:1,
        colorbar:{title:"score", thickness:12, len:0.55}, line:{width:0}},
      hovertemplate:"nGenes=%{x}<br>UMIs=%{y}<br>score=%{customdata:.3f}<extra></extra>"
    }];
    const o3=calledOverlay(ngenes, umis); if(o3) t3.push(o3);
    Plotly.newPlot("p3", t3, Object.assign({}, layoutBase, {
      title:{text:"UMI x genes  |  doublet.score", font:{size:14}, x:0, xanchor:"left"},
      xaxis:{title:"nGenes"}, yaxis:{title:"UMIs", separatethousands:true},
      legend:{orientation:"h", y:1.12}
    }), cfg);
  }

  const violins=order.map((cond,i)=>{
    const vals=qc.filter(r=>String(r.condition_id)===String(cond)).map(r=>+r["doublet.score"]);
    const col=cols[i%cols.length];
    return {
      type:"violin", name:cond, x:vals.map(()=>cond), y:vals,
      points:"all", jitter:0.08, pointpos:0, scalemode:"width", spanmode:"hard",
      fillcolor:col, opacity:0.35, line:{color:"#1f1f1f", width:0.9},
      marker:{size:3, opacity:0.45, color:col},
      box:{visible:true, width:0.25, fillcolor:"#fff", line:{color:"#1f1f1f", width:1}},
      meanline:{visible:false}, side:"both"
    };
  });
  Plotly.newPlot("p2", violins, Object.assign({}, layoutBase, {
    title:{text:"Doublet score / cell  |  by sample  |  "+callLab, font:{size:14}, x:0, xanchor:"left"},
    showlegend:false, violinmode:"group",
    yaxis:{title:"doublet.score", range:[0,1]},
    xaxis:{type:"category", categoryorder:"array", categoryarray:order},
    shapes:thrShapeY
  }), cfg);

  const scoreSing=score.filter((_,i)=>!isDbl[i]);
  const scoreDbl=score.filter((_,i)=>isDbl[i]);
  const histTraces=[];
  if(scoreSing.length){
    histTraces.push({
      type:"histogram", name:"singlet / other", x:scoreSing,
      xbins:{start:0, end:1.0000001, size:0.025},
      marker:{color:"#BDBDBD", line:{color:"#fff", width:0.5}},
      opacity:0.95
    });
  }
  if(scoreDbl.length){
    histTraces.push({
      type:"histogram", name:"called doublet", x:scoreDbl,
      xbins:{start:0, end:1.0000001, size:0.025},
      marker:{color:"#B2182B", line:{color:"#fff", width:0.5}},
      opacity:0.95
    });
  }
  Plotly.newPlot("p4", histTraces, Object.assign({}, layoutBase, {
    title:{text:"Doublet score distribution  |  "+callLab, font:{size:14}, x:0, xanchor:"left"},
    barmode:"overlay",
    xaxis:{title:"doublet.score", range:[0,1]},
    yaxis:{title:"cells"},
    legend:{orientation:"h", y:1.12},
    shapes:thrShapeX
  }), cfg);
})();
</script></body></html>'
  )
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}
