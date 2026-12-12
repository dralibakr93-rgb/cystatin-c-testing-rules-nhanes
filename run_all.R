# Runs the complete analysis from the raw public files to every result table and figure.
# Usage, from the repository root:  Rscript run_all.R
# Stages, in order: download raw files (skipped when present), extract NHANES III variables, build the analytic
# cohorts, analyses, figures, verification.
# Requires R (survey, survival, mice, haven, digest) and Python 3 (pandas, numpy, matplotlib) on the path.

source("code/00_setup.R")
step <- function(cmd, args) {
  cat("\n>>", cmd, paste(args, collapse = " "), "\n")
  started <- Sys.time()
  status <- system2(cmd, args)
  if (status != 0) stop("Stage failed: ", paste(args, collapse = " "))
  cat(sprintf("   done in %.0f s\n", as.numeric(difftime(Sys.time(), started, units = "secs"))))
}
started_all <- Sys.time()
step("Rscript", "code/01_download_nhanes.R")
step("python3", c("code/02_extract_nhanes3.py", "data/raw/n3", paths$derived))
step("Rscript", c("code/03_build_cohorts.R", paths$raw, paths$derived, paths$derived))
file.copy(file.path(paths$derived, "flow.csv"), file.path(paths$tables, "flow.csv"), overwrite = TRUE)
step("Rscript", c("code/04_export_analytic_data.R", paths$derived, paths$analytic))
for (f in sort(list.files("code/analysis", pattern = "[.]R$", full.names = TRUE))) {
  args <- if (grepl("11_dxa", f)) c(f, paths$derived, "data/raw/dxa", paths$tables) else c(f, paths$derived, paths$tables)
  step("Rscript", args)
}
step("python3", c("code/figures/supplement_figures.py", paths$tables, paths$figures))
step("python3", c("code/figures/main_figures.py", paths$tables, paths$figures))
step("Rscript", "code/99_verify_outputs.R")

## Session record of the packages the analysis scripts load, without machine-specific library paths or
## time zone, followed by the Python and Python package versions used by the extraction and figure scripts.
suppressPackageStartupMessages({library(survey); library(survival); library(mice); library(haven)})
si <- c(capture.output(sessionInfo()), "",
        system2("python3", c("-c", shQuote("import sys,pandas,numpy,matplotlib; print('Python', sys.version.split()[0]); print('pandas', pandas.__version__, '; numpy', numpy.__version__, '; matplotlib', matplotlib.__version__)")), stdout = TRUE))
writeLines(si[!grepl("^(BLAS|LAPACK):|^time zone|^tzcode", si)], "environment/sessionInfo.txt")
cat(sprintf("\nAll stages complete in %.1f minutes.\n", as.numeric(difftime(Sys.time(), started_all, units = "mins"))))
