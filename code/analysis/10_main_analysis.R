# Head-to-head replication of fixed, published cystatin C testing rules
# in two independent US national surveys (NHANES 1999-2002 main; NHANES III second survey).
# Analyses of public data. Args: work dir (analysis_cohorts.rds), output dir.
suppressPackageStartupMessages({library(survey); library(survival); library(splines)})
args <- commandArgs(trailingOnly = TRUE); WK <- args[1]; OUT <- args[2]
options(survey.lonely.psu = 'adjust')
svrVar <- survey:::svrVar
set.seed(20261207); NREP <- 500
co <- readRDS(file.path(WK, 'analysis_cohorts.rds'))
chk <- data.frame(check = character(), pass = logical())
ck <- function(n, x) chk[nrow(chk) + 1, ] <<- list(n, isTRUE(x))

ci_logit <- function(th, thr, b) {
  crit <- qt(.975, b$df)
  if (!is.finite(th)) return(c(NA, NA))
  if (th > 0 && th < 1 && all(is.finite(thr)) && all(thr > 0 & thr < 1)) {
    sz <- sqrt(svrVar(matrix(qlogis(thr), ncol = 1), b$scale, b$rscales, mse = TRUE, coef = qlogis(th))[1, 1])
    plogis(qlogis(th) + c(-1, 1) * crit * sz)
  } else as.numeric(quantile(thr, c(.025, .975), na.rm = TRUE))
}
nchs <- function(n, lo, hi) {               # NCHS presentation screen applied to the bootstrap interval
  w <- hi - lo; rel <- ifelse(pmin(lo, hi) > 0, w / ((lo + hi) / 2), Inf)
  ifelse(n < 30 | w >= 0.30 | (w > 0.05 & rel > 1.30), 'SUPPRESS', 'PRESENT')
}
make_design <- function(z) svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = z)
ADJ <- 'ns(age,3)+female+race+egfrcr+log(uacr)+diabetes+hypertension+cvd+smoker+bmi'
gcat <- function(e) cut(e, c(-Inf, 15, 30, 45, 60, 90, Inf), right = FALSE, labels = c('G5', 'G4', 'G3b', 'G3a', 'G2', 'G1'))

peralta_points <- function(a) {
  ag <- cut(a$age, c(45, 50, 60, 70, 80, 90, Inf), right = FALSE, labels = FALSE); pa <- c(0, 1, 3, 6, 9, 11)[ag]
  eg <- cut(a$egfrcr, c(60, 70, 75, 90, 100, 110.0001, Inf), right = FALSE, labels = FALSE); pe <- c(14, 12, 8, 4, 2, 0)[eg]
  bm <- cut(a$bmi, c(-Inf, 22, 30, 40, Inf), right = FALSE, labels = FALSE); pb <- c(0, 1, 3, 8)[bm]
  ps <- ifelse(a$smoker, ifelse(a$race == 'Non-Hispanic Black', 2, 3), 0)
  pa + pe + pb + a$diabetes + a$hypertension + a$cvd + ps
}

res <- list(); hrs <- list(); dirm <- list(); gxa <- list(); imp <- list(); sub <- list(); band <- list(); t1 <- list(); per <- list()
for (cn in c('ref', 'ext')) {
  z <- co[[cn]]; z <- z[!is.na(z$wt) & z$wt > 0 & !is.na(z$psu), ]; cohort <- z$survey[1]   # design on all positive-weight cystatin C records
  ds <- make_design(z); dd <- subset(ds, domain); a <- dd$variables; w <- weights(dd)
  e1 <- a$egfrcr; e2 <- a$egfrcys_cr; A1 <- a$ac == 1
  ckd1 <- e1 < 60 | !A1; ckd2 <- e2 < 60 | !A1
  chg <- ckd1 != ckd2; newly <- !ckd1 & ckd2; nolong <- ckd1 & !ckd2
  rep <- as.svrepdesign(ds, type = 'subbootstrap', replicates = NREP, mse = TRUE); rd <- subset(rep, domain)
  ck(paste('replicate order', cn), identical(rd$variables$SEQN, a$SEQN))
  RW <- weights(rd, type = 'analysis'); b <- list(scale = rd$scale, rscales = rd$rscales, df = degf(rd))
  stat <- function(num, den) { th <- sum(w * num) / sum(w * den); thr <- colSums(RW * num) / colSums(RW * den); c(th, ci_logit(th, thr, b)) }

  # Peralta 2015 score: adults aged >=45 with eGFRcr >60; operating point = top 22% of eligible adults (published example)
  pel <- a$age >= 45 & e1 > 60 & is.finite(a$bmi)
  pts <- ifelse(pel, peralta_points(a), NA)
  cand <- sort(unique(pts[pel])); share <- sapply(cand, function(s) sum(w[pel & pts >= s]) / sum(w[pel]))
  cut_p <- cand[which.min(abs(share - 0.22))]
  per[[cn]] <- data.frame(cohort, n_eligible = sum(pel), n_eligible_missing_bmi = sum(a$age >= 45 & e1 > 60 & !is.finite(a$bmi)),
    cut_points = cut_p, share_eligible_tested = share[cand == cut_p],
    median_points = median(pts[pel]), max_points = max(pts[pel]))
  per_rule <- pel & pts >= cut_p

  rules <- list(`NICE NG203 / KDIGO 2012: eGFRcr 45-59, UACR <30` = A1 & e1 >= 45 & e1 < 60,
                `Shlipak 2013: eGFRcr 60-74, UACR <30` = A1 & e1 >= 60 & e1 < 75,
                `Lees and Shlipak 2022: age >65, eGFRcr 45-74` = a$age > 65 & e1 >= 45 & e1 < 75,
                `Peralta 2015 risk score: age >=45, eGFRcr >60, top 22%` = per_rule,
                `Union of NICE and Shlipak: eGFRcr 45-74, UACR <30` = A1 & e1 >= 45 & e1 < 75,
                `Test everyone` = rep(TRUE, nrow(a)))
  short <- c('NICE', 'Shlipak', 'Lees', 'Peralta', 'Union', 'Everyone')
  P <- rep(TRUE, nrow(a))
  prev <- stat(chg, P)
  for (i in seq_along(rules)) {
    t <- rules[[i]]; rn <- names(rules)[i]
    tested <- stat(t, P); f_all <- stat(t & chg, chg); f_new <- stat(t & newly, newly); f_old <- stat(t & nolong, nolong); pr <- stat(t & chg, t)
    res[[length(res) + 1]] <- data.frame(cohort, rule = rn, short = short[i], n_adults = nrow(a), n_changes = sum(chg),
      n_newly = sum(newly), n_nolonger = sum(nolong), change_prev_pct = 100 * prev[1], change_prev_lo = 100 * prev[2], change_prev_hi = 100 * prev[3],
      n_tested = sum(t), n_found = sum(t & chg), n_found_newly = sum(t & newly), n_found_nolonger = sum(t & nolong),
      tested_pct = 100 * tested[1], tested_lo = 100 * tested[2], tested_hi = 100 * tested[3],
      found_pct = 100 * f_all[1], found_lo = 100 * f_all[2], found_hi = 100 * f_all[3],
      found_newly_pct = 100 * f_new[1], found_newly_lo = 100 * f_new[2], found_newly_hi = 100 * f_new[3],
      found_nolonger_pct = 100 * f_old[1], found_nolonger_lo = 100 * f_old[2], found_nolonger_hi = 100 * f_old[3],
      changes_per100 = 100 * pr[1], per100_lo = 100 * pr[2], per100_hi = 100 * pr[3],
      tpc = 1 / pr[1], tpc_lo = 1 / pr[3], tpc_hi = 1 / pr[2],
      nchs_found = nchs(sum(chg), f_all[2], f_all[3]))

    # KDIGO G category reclassification within the tested group (G by eGFRcr vs G by eGFRcr-cys), weighted
    g1 <- gcat(e1); g2 <- gcat(e2)
    tb <- tapply(w[t], list(g1[t], g2[t]), sum); tb[is.na(tb)] <- 0
    nb <- table(g1[t], g2[t])
    for (r1 in rownames(tb)) for (c2 in colnames(tb))
      gxa[[length(gxa) + 1]] <- data.frame(cohort, short = short[i], g_cr = r1, g_crcys = c2,
        pct_of_tested = 100 * tb[r1, c2] / sum(tb), pct_of_row = ifelse(sum(tb[r1, ]) > 0, 100 * tb[r1, c2] / sum(tb[r1, ]), NA), n = nb[r1, c2])

    # Within-rule prognosis: eGFRcr-cys <60 vs >=60, adjusted (all-cause; cardiovascular cause-specific)
    if (short[i] != 'Everyone') {
      dm <- update(dd, lowcys = as.numeric(e2 < 60), tt = t)
      dsub <- subset(dm, linked & cc & tt); v <- dsub$variables
      for (oc in c('death', 'death_cvd', 'death_kid')) {
        ev_low <- sum(v[[oc]][v$lowcys == 1]); ev_high <- sum(v[[oc]][v$lowcys == 0])
        row <- data.frame(cohort, short = short[i], outcome = oc, n = nrow(v), n_low = sum(v$lowcys), n_high = sum(1 - v$lowcys),
                          events_low = ev_low, events_high = ev_high, HR = NA, lo = NA, hi = NA, p = NA)
        if (ev_low >= 15 && ev_high >= 15) {
          m <- svycoxph(as.formula(paste0('Surv(time,', oc, ')~lowcys+', ADJ)), design = dsub)
          cf <- coef(m)['lowcys']; se <- sqrt(vcov(m)['lowcys', 'lowcys']); crit <- qt(.975, degf(dsub))
          row$HR <- exp(cf); row$lo <- exp(cf - crit * se); row$hi <- exp(cf + crit * se); row$p <- 2 * pt(-abs(cf / se), degf(dsub))
        }
        hrs[[length(hrs) + 1]] <- row
      }
    }
  }

  # Direction-specific prognosis
  dirs <- list(list(lab = 'Newly met vs not, eGFRcr 60-74 with UACR <30', dom = A1 & e1 >= 60 & e1 < 75, x = newly),
               list(lab = 'No longer met vs still met, eGFRcr 45-59 with UACR <30', dom = A1 & e1 >= 45 & e1 < 60, x = nolong))
  for (dx in dirs) {
    dm <- update(dd, xg = as.numeric(dx$x), dg = dx$dom); dsub <- subset(dm, linked & cc & dg); v <- dsub$variables
    for (oc in c('death', 'death_cvd')) {
      row <- data.frame(cohort, contrast = dx$lab, outcome = oc, n = nrow(v), n_group = sum(v$xg), events_group = sum(v[[oc]][v$xg == 1]),
                        events_other = sum(v[[oc]][v$xg == 0]), HR = NA, lo = NA, hi = NA)
      if (row$events_group >= 15) {
        m <- svycoxph(as.formula(paste0('Surv(time,', oc, ')~xg+', ADJ)), design = dsub)
        cf <- coef(m)['xg']; se <- sqrt(vcov(m)['xg', 'xg']); crit <- qt(.975, degf(dsub))
        row$HR <- exp(cf); row$lo <- exp(cf - crit * se); row$hi <- exp(cf + crit * se)
      }
      dirm[[length(dirm) + 1]] <- row
    }
  }

  # Potential clinical impact: decisions that may change when eGFRcr-cys replaces eGFRcr (UACR held fixed)
  sg <- function(e) e >= 20 & ((a$diabetes & (e < 60 | !A1)) | a$uacr >= 200 | a$chf) | (e >= 20 & e < 45 & a$uacr < 200)
  met <- function(e) cut(e, c(-Inf, 30, 45, Inf), right = FALSE, labels = FALSE)
  decisions <- list(
    `CKD diagnosis (eGFR <60 or UACR >=30)` = list(pop = P, x = chg, up = newly),
    `Metformin dose step, adults with diabetes (eGFR 45 and 30)` = list(pop = a$diabetes, x = a$diabetes & met(e1) != met(e2), up = a$diabetes & met(e2) < met(e1)),
    `SGLT2 inhibitor indication (KDIGO 2024 Rec 3.7.1-3.7.3)` = list(pop = P, x = sg(e1) != sg(e2), up = sg(e2) & !sg(e1)),
    `eGFR <30 nephrology referral criterion` = list(pop = P, x = (e1 < 30) != (e2 < 30), up = e2 < 30 & e1 >= 30))
  for (dn in names(decisions)) {
    D <- decisions[[dn]]; pp <- stat(D$x & D$pop, D$pop)
    row <- data.frame(cohort, decision = dn, n_pop = sum(D$pop), n_change = sum(D$x & D$pop), n_change_toward_more_disease = sum(D$up & D$pop),
                      pct_change = 100 * pp[1], lo = 100 * pp[2], hi = 100 * pp[3])
    for (i in seq_along(rules)) {
      k <- D$x & D$pop; f <- if (sum(k) > 0) stat(rules[[i]] & k, k) else c(NA, NA, NA)
      row[[paste0('found_', short[i])]] <- 100 * f[1]; row[[paste0('found_', short[i], '_lo')]] <- 100 * f[2]
      row[[paste0('found_', short[i], '_hi')]] <- 100 * f[3]; row[[paste0('n_found_', short[i])]] <- sum(rules[[i]] & k)
      row[[paste0('nchs_', short[i])]] <- if (sum(k) > 0) nchs(sum(k), f[2], f[3]) else NA
    }
    imp[[length(imp) + 1]] <- row
  }

  # Subgroups: share of CKD-status changes found and tests per change
  sgs <- list(`Age 20-64` = a$age < 65, `Age 65+` = a$age >= 65, Men = !a$female, Women = a$female,
              `Non-Hispanic White` = a$race == 'Non-Hispanic White', `Non-Hispanic Black` = a$race == 'Non-Hispanic Black',
              `Mexican American` = a$race == 'Mexican American', `Other race or ethnicity` = a$race == 'Other')
  for (sn in names(sgs)) { S <- sgs[[sn]]
    for (i in seq_along(rules)[-6]) { t <- rules[[i]]
      if (sum(chg & S) < 5 || sum(t & S) < 5) next
      fa <- stat(t & chg & S, chg & S); pr <- stat(t & chg & S, t & S)
      sub[[length(sub) + 1]] <- data.frame(cohort, subgroup = sn, short = short[i], n_subgroup = sum(S), n_changes = sum(chg & S), n_tested = sum(t & S),
        tested_pct = 100 * sum(w * (t & S)) / sum(w * S), found_pct = 100 * fa[1], found_lo = 100 * fa[2], found_hi = 100 * fa[3],
        tpc = 1 / pr[1], tpc_lo = 1 / pr[3], tpc_hi = 1 / pr[2], nchs_found = nchs(sum(chg & S), fa[2], fa[3]))
    }
    pe <- stat(chg & S, S)
    sub[[length(sub) + 1]] <- data.frame(cohort, subgroup = sn, short = 'Everyone', n_subgroup = sum(S), n_changes = sum(chg & S), n_tested = sum(S),
      tested_pct = 100, found_pct = 100, found_lo = NA, found_hi = NA, tpc = 1 / pe[1], tpc_lo = 1 / pe[3], tpc_hi = 1 / pe[2], nchs_found = NA)
  }

  # Threshold map: share of adults with UACR <30 whose CKD status changes, by eGFRcr band and direction
  bands <- cut(e1, c(15, 30, 45, 50, 55, 60, 65, 70, 75, 80, 90, Inf), right = FALSE)
  for (bl in levels(bands)) { B <- A1 & bands == bl & !is.na(bands)
    if (sum(B) == 0) next
    pn <- stat(newly & B, B); po <- stat(nolong & B, B)
    band <- c(band, list(data.frame(cohort, band = bl, n = sum(B), n_newly = sum(newly & B), n_nolonger = sum(nolong & B),
      newly_pct = 100 * pn[1], newly_lo = 100 * pn[2], newly_hi = 100 * pn[3], nolonger_pct = 100 * po[1], nolonger_lo = 100 * po[2], nolonger_hi = 100 * po[3],
      pct_of_adults = 100 * sum(w[B]) / sum(w)))) }

  # Table 1: all adults, newly met, no longer met, unchanged
  grp <- list(All = P, `CKD criteria newly met` = newly, `CKD criteria no longer met` = nolong, Unchanged = !chg)
  wm <- function(x, g) { k <- g & is.finite(x); sum(w[k] * x[k]) / sum(w[k]) }
  wp <- function(x, g) 100 * sum(w[g & x %in% TRUE]) / sum(w[g])
  wq <- function(x, g, q) { k <- g & is.finite(x); o <- order(x[k]); cw <- cumsum(w[k][o]) / sum(w[k]); x[k][o][which(cw >= q)[1]] }
  for (gn in names(grp)) { g <- grp[[gn]]
    t1[[length(t1) + 1]] <- data.frame(cohort, group = gn, n = sum(g), age = wm(a$age, g), female = wp(a$female, g),
      nh_white = wp(a$race == 'Non-Hispanic White', g), nh_black = wp(a$race == 'Non-Hispanic Black', g),
      mexican = wp(a$race == 'Mexican American', g), other = wp(a$race == 'Other', g),
      bmi = wm(a$bmi, g), obese = wp(a$bmi >= 30, g), diabetes = wp(a$diabetes, g), hypertension = wp(a$hypertension, g),
      cvd = wp(a$cvd, g), smoker = wp(a$smoker, g), egfrcr = wm(e1, g), egfrcys_cr = wm(e2, g), egfrcys = wm(a$egfrcys, g),
      uacr_median = wq(a$uacr, g, .5), uacr_ge30 = wp(a$uacr >= 30, g), crp_median = wq(a$crp, g, .5),
      deaths = sum(a$death[g & a$linked]), n_linked = sum(g & a$linked), fu_median_y = wq(a$time / 12, g & a$linked, .5)) }

  # reproduction checks against the earlier (Mac) results, Blueprint v2 Route A
  old <- if (cn == 'ref') c(NICE = 45.7, Shlipak = 47.0, Lees = 51.0, Union = 92.7) else c(NICE = 55.9, Shlipak = 39.2, Lees = 65.8, Union = 95.1)
  cur <- sapply(res[sapply(res, function(x) x$cohort == cohort & x$short %in% names(old))], function(x) setNames(x$found_pct, x$short))
  for (k in names(old)) ck(sprintf('%s %s found within 2 points of %.1f (now %.1f)', cohort, k, old[k], cur[k]), abs(cur[k] - old[k]) < 2)
}
W <- function(x, f) write.csv(do.call(rbind, x), file.path(OUT, f), row.names = FALSE, na = '')
W(res, 'R1_rules_head_to_head.csv'); W(hrs, 'R2_within_rule_mortality.csv'); W(dirm, 'R2b_direction_mortality.csv')
W(gxa, 'R5_kdigo_G_reclassification.csv'); W(imp, 'R6_clinical_impact.csv'); W(sub, 'R7_subgroups.csv')
W(band, 'R8_threshold_map.csv'); W(t1, 'T1_characteristics.csv'); W(per, 'R9_peralta_operating_point.csv')
write.csv(chk, file.path(OUT, 'checks_main.csv'), row.names = FALSE)
print(chk)
x <- do.call(rbind, res); print(x[c('cohort', 'short', 'n_changes', 'tested_pct', 'found_pct', 'found_lo', 'found_hi', 'found_newly_pct', 'found_nolonger_pct', 'tpc', 'tpc_lo', 'tpc_hi')], digits = 3)
print(do.call(rbind, hrs), digits = 3); print(do.call(rbind, per))
