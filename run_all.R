#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# run_all.R — reproduce every table and figure for the Metallomics rebuttal.
#   Usage:  Rscript run_all.R            (from the repo root)
# ---------------------------------------------------------------------------
ROOT <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else normalizePath(getwd())
}, error = function(e) getwd())

dir.create(file.path(ROOT, "outputs/figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "outputs/tables"),  recursive = TRUE, showWarnings = FALSE)

steps <- c("R/01_diagnostics.R", "R/02_normality.R",
           "R/03_group_tests.R", "R/04_blanks_lod.R")
for (s in steps) {
  cat("\n=====", s, "=====\n")
  source(file.path(ROOT, s), local = new.env())
}
cat("\nAll outputs written to outputs/figures and outputs/tables.\n")
