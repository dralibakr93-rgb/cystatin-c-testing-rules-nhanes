# KDIGO G x A risk category (low, moderately increased, high, very high) under eGFRcr and under
# eGFRcr-cys, cross-classified within each testing strategy. UACR category is the same under both equations.
# Weighted percentages of adults each strategy tests, with unweighted counts. Args: work dir, out dir.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(trailingOnly = TRUE); WK <- args[1]; OUT <- args[2]
options(survey.lonely.psu = 'adjust'); svrVar <- survey:::svrVar; set.seed(20261207); NREP <- 500
ci_logit <- function(th, thr, b) {
  crit <- qt(.975, b$df)
  if (th > 0 && th < 1 && all(is.finite(thr)) && all(thr > 0 & thr < 1)) {
    sz <- sqrt(svrVar(matrix(qlogis(thr), ncol = 1), b$scale, b$rscales, mse = TRUE, coef = qlogis(th))[1, 1])
    plogis(qlogis(th) + c(-1, 1) * crit * sz)
  } else as.numeric(quantile(thr, c(.025, .975), na.rm = TRUE))
}
co <- readRDS(file.path(WK, 'analysis_cohorts.rds'))
peralta_points <- function(a) {
  ag <- cut(a$age, c(45, 50, 60, 70, 80, 90, Inf), right = FALSE, labels = FALSE); pa <- c(0, 1, 3, 6, 9, 11)[ag]
  eg <- cut(a$egfrcr, c(60, 70, 75, 90, 100, 110.0001, Inf), right = FALSE, labels = FALSE); pe <- c(14, 12, 8, 4, 2, 0)[eg]
  bm <- cut(a$bmi, c(-Inf, 22, 30, 40, Inf), right = FALSE, labels = FALSE); pb <- c(0, 1, 3, 8)[bm]
  ps <- ifelse(a$smoker, ifelse(a$race == 'Non-Hispanic Black', 2, 3), 0)
  pa + pe + pb + a$diabetes + a$hypertension + a$cvd + ps
}
risk <- function(e, ac) {
  g <- cut(e, c(-Inf, 30, 45, 60, Inf), right = FALSE, labels = FALSE)   # 1 G4-G5, 2 G3b, 3 G3a, 4 G1-G2
  r <- ifelse(g == 4, ac, ifelse(g == 3, ac + 1, ifelse(g == 2, ac + 2, 4)))
  factor(c('Low', 'Moderately increased', 'High', 'Very high')[pmin(r, 4)], levels = c('Low', 'Moderately increased', 'High', 'Very high'))
}
out <- list(); found <- list()
for (cn in c('ref', 'ext')) {
  z <- co[[cn]]; z <- z[!is.na(z$wt) & z$wt > 0 & !is.na(z$psu), ]; cohort <- z$survey[1]
  ds <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = z); dd <- subset(ds, domain); a <- dd$variables; w <- weights(dd)
  rd <- subset(as.svrepdesign(ds, type = 'subbootstrap', replicates = NREP, mse = TRUE), domain)
  stopifnot(identical(rd$variables$SEQN, a$SEQN))
  RW <- weights(rd, type = 'analysis'); b <- list(scale = rd$scale, rscales = rd$rscales, df = degf(rd))
  e1 <- a$egfrcr; A1 <- a$ac == 1
  pel <- a$age >= 45 & e1 > 60 & is.finite(a$bmi); pts <- ifelse(pel, peralta_points(a), NA)
  rules <- list(NICE = A1 & e1 >= 45 & e1 < 60, Shlipak = A1 & e1 >= 60 & e1 < 75, Lees = a$age > 65 & e1 >= 45 & e1 < 75,
    Peralta = pel & pts >= 17, Union = A1 & e1 >= 45 & e1 < 75, Everyone = rep(TRUE, nrow(a)))
  r1 <- risk(a$egfrcr, a$ac); r2 <- risk(a$egfrcys_cr, a$ac)
  for (s in names(rules)) { t <- rules[[s]]
    for (i in levels(r1)) for (j in levels(r2)) { k <- t & r1 == i & r2 == j
      out[[length(out) + 1]] <- data.frame(cohort, short = s, risk_cr = i, risk_crcys = j, n = sum(k),
        pct_of_tested = 100 * sum(w[k]) / sum(w[t]), pct_of_row = ifelse(sum(w[t & r1 == i]) > 0, 100 * sum(w[k]) / sum(w[t & r1 == i]), NA)) }
    up <- t & as.integer(r2) > as.integer(r1); dn <- t & as.integer(r2) < as.integer(r1)
    out[[length(out) + 1]] <- data.frame(cohort, short = s, risk_cr = 'ANY', risk_crcys = c('Up', 'Down'), n = c(sum(up), sum(dn)),
      pct_of_tested = 100 * c(sum(w[up]), sum(w[dn])) / sum(w[t]), pct_of_row = NA)
    chg <- r1 != r2
    th <- sum(w[t & chg]) / sum(w[chg]); thr <- colSums(RW * (t & chg)) / colSums(RW * chg); ci <- 100 * ci_logit(th, thr, b)
    tp <- sum(w[t]) / sum(w[t & chg]); tpr <- colSums(RW * t) / colSums(RW * (t & chg))
    tsz <- sqrt(svrVar(matrix(log(tpr), ncol = 1), b$scale, b$rscales, mse = TRUE, coef = log(tp))[1, 1])
    tci <- exp(log(tp) + c(-1, 1) * qt(.975, b$df) * tsz)
    found[[length(found) + 1]] <- data.frame(cohort, short = s, n_tested = sum(t), n_risk_changes = sum(chg), n_found = sum(t & chg),
      found_pct = 100 * th, found_lo = ci[1], found_hi = ci[2], tests_per_change = tp, tpc_lo = tci[1], tpc_hi = tci[2],
      risk_change_prev_pct = 100 * sum(w[chg]) / sum(w))
  }
}
R <- do.call(rbind, out); write.csv(R, file.path(OUT, 'R5b_kdigo_risk_reclassification.csv'), row.names = FALSE)
F <- do.call(rbind, found); write.csv(F, file.path(OUT, 'R5c_kdigo_risk_change_found.csv'), row.names = FALSE); print(F, digits = 3)
