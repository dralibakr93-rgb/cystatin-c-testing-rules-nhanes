# Sensitivity and table helpers: (a) weighted standardized mean differences for Table 1
# (each changed group vs unchanged); (b) Peralta score cut point from 15 to 19 points (point estimates).
# Args: work dir, out dir.
suppressPackageStartupMessages({library(survey)})
args <- commandArgs(trailingOnly = TRUE); WK <- args[1]; OUT <- args[2]
co <- readRDS(file.path(WK, 'analysis_cohorts.rds'))
peralta_points <- function(a) {
  ag <- cut(a$age, c(45, 50, 60, 70, 80, 90, Inf), right = FALSE, labels = FALSE); pa <- c(0, 1, 3, 6, 9, 11)[ag]
  eg <- cut(a$egfrcr, c(60, 70, 75, 90, 100, 110.0001, Inf), right = FALSE, labels = FALSE); pe <- c(14, 12, 8, 4, 2, 0)[eg]
  bm <- cut(a$bmi, c(-Inf, 22, 30, 40, Inf), right = FALSE, labels = FALSE); pb <- c(0, 1, 3, 8)[bm]
  ps <- ifelse(a$smoker, ifelse(a$race == 'Non-Hispanic Black', 2, 3), 0)
  pa + pe + pb + a$diabetes + a$hypertension + a$cvd + ps
}
smd <- list(); pc <- list()
for (cn in c('ref', 'ext')) {
  z <- co[[cn]]; a <- z[z$domain %in% TRUE & !is.na(z$wt) & z$wt > 0, ]; w <- a$wt; cohort <- a$survey[1]
  e1 <- a$egfrcr; e2 <- a$egfrcys_cr; A1 <- a$ac == 1
  ckd1 <- e1 < 60 | !A1; ckd2 <- e2 < 60 | !A1
  grp <- ifelse(!ckd1 & ckd2, 'newly', ifelse(ckd1 & !ckd2, 'nolonger', 'unchanged'))
  vars <- list(age = a$age, female = a$female, nh_black = a$race == 'Non-Hispanic Black', bmi = a$bmi, diabetes = a$diabetes,
    hypertension = a$hypertension, cvd = a$cvd, smoker = a$smoker, egfrcr = e1, egfrcys_cr = e2, log_uacr = log(a$uacr))
  for (g in c('newly', 'nolonger')) for (v in names(vars)) {
    x <- as.numeric(vars[[v]]); k1 <- grp == g & is.finite(x); k0 <- grp == 'unchanged' & is.finite(x)
    m1 <- weighted.mean(x[k1], w[k1]); m0 <- weighted.mean(x[k0], w[k0])
    v1 <- weighted.mean((x[k1] - m1)^2, w[k1]); v0 <- weighted.mean((x[k0] - m0)^2, w[k0])
    smd[[length(smd) + 1]] <- data.frame(cohort, group = g, variable = v, smd = (m1 - m0) / sqrt((v1 + v0) / 2))
  }
  chg <- ckd1 != ckd2; pel <- a$age >= 45 & e1 > 60 & is.finite(a$bmi); pts <- ifelse(pel, peralta_points(a), NA)
  for (cp in 15:19) { t <- pel & pts >= cp
    pc[[length(pc) + 1]] <- data.frame(cohort, cut_points = cp, n_tested = sum(t), tested_pct = 100 * sum(w[t]) / sum(w),
      share_eligible_tested = 100 * sum(w[t]) / sum(w[pel]), found_pct = 100 * sum(w[t & chg]) / sum(w[chg]),
      tests_per_change = sum(w[t]) / sum(w[t & chg])) }
}
write.csv(do.call(rbind, smd), file.path(OUT, 'T1b_smd.csv'), row.names = FALSE)
write.csv(do.call(rbind, pc), file.path(OUT, 'S1_peralta_cutpoints.csv'), row.names = FALSE)
print(do.call(rbind, pc), digits = 3)
