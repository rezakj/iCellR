# Keep tip CRAN-clean

Before tagging or submitting tip:

1. `Rscript tools/cran-ascii-scan.R` — Non-ASCII in `R/`, `License: ... + file LICENSE`, `my.freq` in class Rd.
2. `R CMD build --no-manual --no-build-vignettes .`
3. `R CMD check --as-cran --no-manual iCellR_*.tar.gz` — require **0 WARNINGs**.

Habits: ASCII (or `\uxxxx`) in R sources; never drop `+ file LICENSE`; when adding S4 slots, document them in `man/iCellR-class.Rd`; bump `NEWS.md` with the tip version.
