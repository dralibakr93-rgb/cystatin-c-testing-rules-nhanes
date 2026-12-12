# Download the 38 public files used by the analysis, as listed in data/reference/raw_file_inventory.csv:
# NHANES 1999-2000 and 2001-2002 (demographics, examination, laboratory, questionnaire, surplus-serum
# cystatin C and whole-body DXA files), NHANES III 1988-1994 (adult, examination and laboratory files with
# their SAS layouts, and the surplus-serum cystatin C file) and the 2019 public-use linked mortality files.
# Files already present in data/raw/<folder>/ are skipped; every file is checked against the SHA-256
# checksum in the inventory. The mortality files are saved under the short names used by the code.

source("code/00_setup.R")

inventory <- read.csv(file.path(paths$reference, "raw_file_inventory.csv"))
options(timeout = 1800)
for (i in seq_len(nrow(inventory))) {
  f <- inventory[i, ]
  dir.create(file.path(paths$raw, f$folder), showWarnings = FALSE, recursive = TRUE)
  dest <- file.path(paths$raw, f$folder, f$file)
  if (!file.exists(dest)) {
    cat("Downloading", f$source_url, "\n")
    download.file(f$source_url, dest, mode = "wb", quiet = TRUE)
  }
}
files <- file.path(paths$raw, inventory$folder, inventory$file)
checksum <- vapply(files, function(p) if (file.exists(p)) digest::digest(file = p, algo = "sha256") else NA_character_, "")
ok <- !is.na(checksum) & checksum == inventory$sha256
if (any(!ok)) {
  warning("Checksum differs from the inventory (the CDC may have re-released the file): ",
          paste(inventory$file[!ok], collapse = ", "))
}
cat("Raw files present:", sum(file.exists(files)), "of", nrow(inventory), "; checksum matches:", sum(ok), "\n")
