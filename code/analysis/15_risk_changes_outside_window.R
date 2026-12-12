# Where KDIGO risk-category changes fall that the combined window (eGFRcr 45-74, UACR <30) does not test.
# Weighted share of all risk-category changes, by reason outside the window. Args: work dir, out dir.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(trailingOnly = TRUE); WK <- args[1]; OUT <- args[2]; options(survey.lonely.psu = 'adjust')
co <- readRDS(file.path(WK, 'analysis_cohorts.rds'))
risk <- function(e, ac) { g <- cut(e, c(-Inf, 30, 45, 60, Inf), right = FALSE, labels = FALSE)
  pmin(ifelse(g == 4, ac, ifelse(g == 3, ac + 1, ifelse(g == 2, ac + 2, 4))), 4) }
res <- list()
for (cn in c('ref', 'ext')) {
  z <- co[[cn]]; z <- z[!is.na(z$wt) & z$wt > 0 & !is.na(z$psu), ]
  dd <- subset(svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = z), domain); a <- dd$variables; w <- weights(dd)
  chg <- risk(a$egfrcr, a$ac) != risk(a$egfrcys_cr, a$ac); e1 <- a$egfrcr
  grp <- ifelse(a$ac == 1 & e1 >= 45 & e1 < 75, 'In window', ifelse(a$ac > 1, 'UACR 30 or higher',
    ifelse(e1 < 45, 'eGFRcr below 45, UACR <30', 'eGFRcr 75 or higher, UACR <30')))
  for (g in c('In window', 'UACR 30 or higher', 'eGFRcr below 45, UACR <30', 'eGFRcr 75 or higher, UACR <30')) {
    k <- chg & grp == g
    res[[length(res) + 1]] <- data.frame(cohort = z$survey[1], group = g, n = sum(k), pct_of_risk_changes = 100 * sum(w[k]) / sum(w[chg])) }
}
R <- do.call(rbind, res); write.csv(R, file.path(OUT, 'S3_risk_changes_by_window.csv'), row.names = FALSE); print(R, digits = 3)
