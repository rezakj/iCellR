# iCellR 2.0.37

* `clust.rm()` writes the remaining cells into the SODA assay files.
  Counts stored as an external 10x pointer are subset inside the archive,
  and the original HDF5 file is left unchanged. The call signature is
  unchanged.
* Package version is `2.0.37`. `library(iCellR)` and `iCellR --version`
  report `iCellR 2.0.37`.

# iCellR 2.0.36

* Package version is `2.0.36`. `library(iCellR)` and `iCellR --version`
  report `iCellR 2.0.36`.
* DESCRIPTION URL is https://rezakj.github.io/iCellR/.
  BugReports remains https://github.com/rezakj/iCellR/issues.

# iCellR 2.0.35

* Package version is `2.0.35`. `library(iCellR)` and `iCellR --version`
  report `iCellR 2.0.35`.
* Public home is https://github.com/rezakj/iCellR and
  https://rezakj.github.io/iCellR/. Issues:
  https://github.com/rezakj/iCellR/issues.

# iCellR 2.0.33

* Package name is now `iCellR` (was `iCellR2`). Load with `library(iCellR)`.
  The bash CLI is `iCellR`; `iCellR --version` reports `iCellR 2.0.33`.
  GitHub repo and Pages URLs stay `rezakj/iCellR2`.
  New objects have class `iCellR`. Saved objects whose class is `iCellR2`
  still print and run without loading the former package name.
* `clust.ord`: drop `top.rank`; order by distance on `gene.model` HVGs
  (or a character gene vector). Averages only those features (fast on
  large SODAs). `clust.avg.exp` gains optional `features=`.
* `clust.rm`: remove the selected cells from cell metadata, UMAP and
  other reductions, and on-disk SODA assays, including counts and
  normalized data. The call signature is unchanged.

# iCellR 2.0.32

* `doublets.plot`: annotate call threshold and % called (from labels /
  stored `params$qc$doublets$threshold`); outline called doublets on
  scatter/hex panels; replace score-vs-UMIs with a score histogram +
  threshold line (png/html).

# iCellR 2.0.31

* ASCII-clean tip R sources (CRAN Non-ASCII check).
* Declare Suggests: hexbin (optional hex heatmaps in doublets.plot /
  large-n QC panels).

# iCellR 2.0.30

* New `doublets.plot()`: 2x2 doublet diagnostics (genes x log10(UMI) score
  heatmap gray->red, score box by sample, UMI x genes score map, score vs
  UMIs). Auto-loads `metadata/qc/doublets.tsv` like `cell.filter`. Writes
  png/pdf/svg/html via `out.name` / `format` (stats.plot-style). CLI
  `iCellR doublets.plot` added.

# iCellR 2.0.29

* `cell.filter` / `open.soda`: if `doublet.score` / `doublet` are missing
  from `cell_data` but `metadata/qc/doublets.tsv` exists, auto-merge those
  columns (and persist into canonical `metadata/cell_data.tsv` on filter).
* Fix SODA relative `metadata_paths` that re-prefix the archive folder name
  (avoid nested `Project.soda/Project.soda/metadata/...` on persist).

# iCellR 2.0.28

* `stats.plot` / `qc.dashboard`: restore classic F0005 2x2 QC only (UMI x
  genes, genes/cell, UMIs/cell, mito%/cell). Doublet diagnostic panels are
  no longer appended when `doublet.score` exists; filter doublets with
  `cell.filter` / `gene.plot(meta:...)` after `run.doublets`. Keep integer /
  comma UMI y labels and independent scales (`align = "none"`).

# iCellR 2.0.27

* `stats.plot` / `qc.dashboard`: harden UMI y-axis integer/comma labels;
  fix log10(UMI) tick range/labels on the doublet genesxUMI panel; score
  heatmap palette is gray->red (same family as the mito UMI x genes plot).

# iCellR 2.0.26

* `gene.plot`: plot `cell_data` metadata via `gene = "meta:COL"` (e.g.
  `meta:nGenes`, `meta:UMIs`, `meta:mito.percent`, `meta:doublet.score`)
  or a plain name that exactly matches a column (metadata preferred over
  gene). Numeric -> continuous scale; character/factor -> discrete colours
  on embeddings. Works with embedding / violin / boxplot / barplot.
  Clear error if a forced `meta:` column is missing.

# iCellR 2.0.25

* `cell.filter`: optional `max.doublet.score` and
  `remove.called.doublets` (defaults `NULL` / `FALSE` - no change for
  existing workflows; `run.doublets` not required unless these are set).
  Score gate keeps `doublet.score <=` threshold; call gate drops
  case-insensitive `"doublet"`. Both AND with mito / genes / UMI gates.
  Clear errors if the needed columns are missing. CLI flags added.

# iCellR 2.0.24

* `stats.plot` / `qc.dashboard`: when `doublet.score` is present, append
  nGenes vs log10(UMI) coloured by continuous score (default heatmap
  gray -> white -> red; auto hex/bin mean-score for large n; called
  doublets outlined) and a stats.plot-style score violin/box by
  `group.by` / `condition_id`.
* Fix UMI boxplot mapping/scale/labels: y = `UMIs` (not nGenes), ylab
  `"number of UMIs per cell"` (classic stats.plot), independent y-scale
  (no ggpubr axis sync with nGenes/mito), comma-formatted count labels.
  Core 2x2 layout unchanged when doublet columns are absent.

# iCellR 2.0.23

* `stats.plot` / `qc.dashboard`: when `doublet.score` is present, append
  doublet diagnostics (log10(UMI) vs mito coloured by continuous score
  with called-doublet outlines; auto hex/bin mean-score map for large n;
  score density by singlet/doublet call). Original QC panels/layout
  unchanged when doublet columns are absent.

# iCellR 2.0.22

* `run.doublets`: default `sketch = FALSE` (all-cell HVG ranking).
  Optional `sketch = TRUE` / `sketch.cells` still available for faster
  HVG ranking; PCA and scores always use all cells. Atlas speed from
  sparse loaders, streamed PCA, and chunked FNN.
* `stats.plot` / `qc.dashboard`: keep the original QC layout; append a
  doublet-score panel only when `doublet.score` is present.

# iCellR 2.0.21

* `run.doublets`: clarify that cell sketch (when enabled) is only for
  mean-rank HVG selection; PCA fit and doublet scores always use all
  cells.

# iCellR 2.0.20

* `iclust` / `run.clustering`: choose embeddings with `use=` only
  (`auto`, `pca`, `aligned_pca`, `umap`, `aligned_umap`, `tsne`,
  `aligned_tsne`, `knetl`, `aligned_knetl`). Deprecated `reduction=`
  maps to `use=` with a warning; classic `data.type=` remains an alias
  for `use=`. CLI help aligned.

# iCellR 2.0.19

* Add `run.doublets` / `i.doublets`: scalable artificial-pair doublet
  finder (count-space pair sums, normalize, HVG, PCA on real cells,
  project artificials, kNN artificial-neighbor fraction). Calls the top
  `expected.doublet.rate` as doublets. Writes `doublet.score` and
  `doublet` into `cell_data` (and `metadata/qc/doublets.tsv`) for
  `stats.plot` / `qc.dashboard` and `cluster.plot(col.by =
  "doublet.score")`. Optional `pairing = "abundance"` (UMI-weighted
  parents). CLI: `iCellR run.doublets`. Intended after `qc.stats`.

# iCellR 2.0.18

* `gene.plot` matches `cluster.plot`: choose embeddings with `plot.type`
  (`umap`, `aligned_umap`, `pca`, `aligned_pca`, `tsne`, `aligned_tsne`,
  `knetl`, `aligned_knetl`, `cgumap`, `aligned_cgumap`, or `auto`) and
  distribution charts with `plot.type = "violin"|"boxplot"|"barplot"`.
  Deprecated `reduction=` still maps to `plot.type` with a warning.

# iCellR 2.0.17

* `cluster.plot` / `gene.plot` scatter reductions include `aligned_cgumap`
  alongside umap / pca / tsne / knetl (and their `aligned_*` forms), with
  clear missing-reduction errors from `.ic2_get_plot_embedding`.
* `run.cgumap(use = ...)` follows knetl naming: `cgumap` vs
  `aligned_cgumap` from `pca` / `aligned_pca` via `.ic2_resolve_use` /
  `.ic2_aligned_out_name`.
* `iclust` / `run.clustering` `use` accepts umap, aligned_umap, pca,
  aligned_pca, tsne, aligned_tsne, knetl, aligned_knetl (families via
  extended `.ic2_resolve_use`).

# iCellR 2.0.16

* Fix `run.knetl`: knn SODA sidecars are keyed by source reduction
  (`graphs/knetl/pca` vs `graphs/knetl/aligned_pca`) and reuse requires a
  matching `source` in `knetl.json`. Previously both paths shared
  `graphs/knetl/` and only checked n/k/joint, so `use = "aligned_pca"`
  could reuse a prior `pca` graph and write an identical `aligned_knetl`
  map. Classic neighbor / layout math is unchanged.

# iCellR 2.0.15

* CRAN resubmit: cite Nature paper Damani-Yokota, et al (2026)
  <doi:10.1038/s41586-026-11060-y> as the main method reference (keep
  preprint DOI); set DESCRIPTION URL to https://rezakj.github.io/iCellR2/.

# iCellR 2.0.14

* CRAN resubmit: set `License: GPL-3` and remove the MIT-style LICENSE file;
  add primary methods DOI
  `Khodadadi-Jamayran, et al (2020) <doi:10.1101/2020.03.31.019109>` to
  Description.

# iCellR 2.0.13

* CRAN pretest NOTES: register `merge.peaks` as an S3 `merge` method with a
  matching signature; rewrite Rd titles that used raw `<...>`; keep
  `License: GPL-3 + file LICENSE` but replace the full GPL text with a short
  YEAR/COPYRIGHT HOLDER file; drop the dead iCellPy GitHub URL from README;
  fix `\keyword` noise on an internal SODA helper; remove stray `.R` copies
  from `man/`; drop unused `LazyData`.

# iCellR 2.0.12

* CRAN readiness: Non-ASCII cleared in R sources, `License: GPL-3 + file LICENSE`,
  and `@my.freq` documented on the `iCellR` class (merged from 2.0.8 CRAN fixes).
* Includes tip features from 2.0.8--2.0.11: atlas-scale `run.knetl` speedups,
  honor `zoom` as-is on the large-n path, classic KNetL math with same-algorithm
  speedups, and KNetL as a first-class `gene.plot` / plotter reduction.

# iCellR 2.0.11

* Make KNetL a first-class `gene.plot` reduction.

# iCellR 2.0.10

* Restore classic KNetL math with same-algorithm speedups.

# iCellR 2.0.9

* Honor `zoom` as-is on the large-n knetl path (no auto-cap / force.zoom).

# iCellR 2.0.8

* Atlas-scale `run.knetl` speedups; CRAN packaging fixes (ASCII, License, Rd slots).

# iCellR 2.0.7

* Stream + `n_threads` tip merges.
