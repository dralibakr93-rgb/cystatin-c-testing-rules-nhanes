# Shared setup: packages and paths. Sourced by run_all.R and the download and verification scripts.
# Run every script from the repository root.

required_packages <- c("survey", "survival", "mice", "haven", "digest")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

paths <- list(
  raw          = "data/raw",
  reference    = "data/reference",
  derived      = "data/derived",
  analytic     = "data/analytic",
  dictionary   = "data/dictionary",
  tables       = "results/tables",
  figures      = "results/figures",
  verification = "results/verification"
)
invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))
