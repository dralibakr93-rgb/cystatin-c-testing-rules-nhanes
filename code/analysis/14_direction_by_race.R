# Unweighted counts of CKD-status changes by direction and race and ethnicity. Args: work dir, out dir.
args <- commandArgs(trailingOnly = TRUE); co <- readRDS(file.path(args[1], 'analysis_cohorts.rds')); out <- list()
for (cn in c('ref', 'ext')) { a <- co[[cn]]; a <- a[a$domain %in% TRUE & !is.na(a$wt) & a$wt > 0, ]; A1 <- a$ac == 1
  c1 <- a$egfrcr < 60 | !A1; c2 <- a$egfrcys_cr < 60 | !A1
  for (r in unique(a$race)) { k <- a$race == r
    out[[length(out) + 1]] <- data.frame(cohort = a$survey[1], race = r, n = sum(k), newly = sum(k & !c1 & c2), nolonger = sum(k & c1 & !c2)) } }
write.csv(do.call(rbind, out), file.path(args[2], 'S2_direction_by_race.csv'), row.names = FALSE)
