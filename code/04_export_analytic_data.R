# Export the analytic records: every participant with a positive surplus-serum cystatin C weight, in the
# columns described in data/dictionary/data_dictionary.csv. The survey designs in the analysis scripts are
# built on all of these records, and the analytic sample is the domain column.
# Args: directory holding analysis_cohorts.rds, output directory.
args <- commandArgs(trailingOnly = TRUE); WK <- args[1]; OUT <- args[2]
co <- readRDS(file.path(WK, 'analysis_cohorts.rds'))
cols <- read.csv('data/dictionary/data_dictionary.csv')$variable
files <- c(ref = 'Analytic_NHANES_1999_2002.csv', ext = 'Analytic_NHANES_III.csv')
for (k in names(files)) {
  z <- co[[k]]; z <- z[!is.na(z$wt) & z$wt > 0, cols]
  write.csv(z, file.path(OUT, files[[k]]), row.names = FALSE, na = '')
  cat(files[[k]], nrow(z), 'records,', sum(z$domain, na.rm = TRUE), 'in the analytic sample\n')
}
