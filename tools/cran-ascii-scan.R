#!/usr/bin/env Rscript
# Lightweight pre-flight: fail if R/ has Non-ASCII (CRAN WARNING under --as-cran).
# Usage from package root: Rscript tools/cran-ascii-scan.R
files <- list.files("R", pattern = "[.][Rr]$", full.names = TRUE)
bad <- character()
for (f in files) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  hit <- grepl("[^\x01-\x7F]", lines, perl = TRUE)
  if (any(hit)) {
    idx <- which(hit)
    bad <- c(bad, sprintf("%s:%d:%s", f, idx, lines[idx]))
  }
}
lic <- read.dcf("DESCRIPTION")[, "License"]
if (!grepl("file LICENSE", lic, fixed = TRUE)) {
  bad <- c(bad, sprintf("DESCRIPTION License missing '+ file LICENSE': %s", lic))
}
if (!any(grepl("my\\.freq", readLines("man/iCellR-class.Rd", warn = FALSE)))) {
  bad <- c(bad, "man/iCellR-class.Rd: missing @my.freq / my.freq slot docs")
}
if (length(bad)) {
  message("CRAN-clean scan FAILED:\n", paste(bad, collapse = "\n"))
  quit(status = 1)
}
message("CRAN-clean scan OK (R/ ASCII, License file, my.freq Rd).")
