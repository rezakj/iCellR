# iCellR

Tools for large-scale single-cell and spatial omics analysis in R. Built around **SODA** archives (HDF5 assays/embeddings, TSV tables, JSON meta) with an R frontend and a C++ core for on-disk sparse storage, chunked HDF5 I/O, and multithreading.

Supports scRNA-seq, scATAC-seq, multiome, scVDJ-seq, CITE-seq/ADT, Visium, Xenium, and related modalities — import, QC, filtering, normalization, dimensionality reduction, clustering, markers, batch correction, annotation, pseudotime, and multimodal integration.

Python companion **iCellPy** shares the same SODA layout (mix R and Python on one archive).

## Install

From CRAN:

```r
install.packages("iCellR")
```

Or from GitHub:

```r
# install.packages("remotes")  # if needed
remotes::install_github("rezakj/iCellR2")
```

## Quick start

```r
library(iCellR)

obj <- load10x("sample1")          # or open an existing .soda
obj <- qc.stats(obj)
obj <- cell.filter(obj, max.mito = 0.1, min.genes = 200)
obj <- norm.data(obj)
obj <- gene.stats(obj)
obj <- make.gene.model(obj)
obj <- run.pca(obj)
obj <- run.umap(obj)
obj <- iclust(obj)
obj <- findMarkers(obj)
cluster.plot(obj)
```

## Bash CLI

```bash
# after install, or from the source tree:
./exec/iCellR --version
./exec/iCellR help
```

## License

GPL-3 — see https://www.gnu.org/licenses/gpl-3.0.txt.

## Links

- Homepage / dashboard: https://rezakj.github.io/iCellR2/
- Issues: https://github.com/rezakj/iCellR2/issues
- Source: https://github.com/rezakj/iCellR2
- iCellPy (PyPI): https://pypi.org/project/icellpy/
- iCellPy (source): https://github.com/rezakj/iCellPy
