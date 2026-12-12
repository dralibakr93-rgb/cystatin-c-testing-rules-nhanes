# Secondary "fat or filtration?" check, NHANES 1999-2002 whole-body DXA (5 imputed records, DXX, DXX_B).
# ALMI and FMI (kg/m2), sex-specific weighted z-scores. Rubin's rules with Barnard-Rubin df.
suppressPackageStartupMessages({library(survey); library(haven); library(splines); library(survival)})
args <- commandArgs(trailingOnly = TRUE); WK <- args[1]; DXADIR <- args[2]; OUT <- args[3]
options(survey.lonely.psu = 'adjust')
co <- readRDS(file.path(WK, 'analysis_cohorts.rds')); z <- co$ref; z <- z[!is.na(z$wt) & z$wt > 0 & !is.na(z$psu), ]
make_design <- function(z) svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = z)
dx <- rbind(as.data.frame(read_xpt(file.path(DXADIR, 'dxx.xpt'))), as.data.frame(read_xpt(file.path(DXADIR, 'dxx_b.xpt'))))
names(dx)[names(dx) == '_MULT_'] <- 'MULT'
dx$alm <- (dx$DXDLALE + dx$DXDRALE + dx$DXDLLLE + dx$DXDRLLE) / 1000; dx$fat <- dx$DXDTOFAT / 1000
z$height_m <- z$height_cm / 100
e1 <- z$egfrcr; e2 <- z$egfrcys_cr; A1 <- z$ac %in% 1
z$newly <- A1 & e1 >= 60 & e2 < 60; z$nolong <- A1 & e1 < 60 & e2 >= 60; z$delta <- e2 - e1
z$win_shlipak <- A1 & e1 >= 60 & e1 < 75; z$win_nice <- A1 & e1 >= 45 & e1 < 60
z$lowcys <- as.numeric(e2 < 60)
ADJ <- 'ns(age,3)+female+race+egfrcr+log(uacr)+diabetes+hypertension+cvd+smoker+bmi'
specs <- list(list(name = 'All adults: eGFRcr-cys minus eGFRcr per 1 SD', type = 'linear', dom = 'domain'),
  list(name = 'eGFRcr 60-74, UACR <30: newly met vs not', type = 'group', dom = 'win_shlipak', y = 'newly'),
  list(name = 'eGFRcr 45-59, UACR <30: no longer met vs still met', type = 'group', dom = 'win_nice', y = 'nolong'))
est <- list(); mest <- list(); nobs <- list()
for (m in 1:5) {
  d <- dx[dx$MULT == m, c('SEQN', 'alm', 'fat')]; zz <- z; i <- match(zz$SEQN, d$SEQN)
  zz$almi <- d$alm[i] / zz$height_m^2; zz$fmi <- d$fat[i] / zz$height_m^2; zz$hasdxa <- is.finite(zz$almi) & is.finite(zz$fmi)
  for (s in c(TRUE, FALSE)) { k <- zz$domain & zz$hasdxa & zz$female == s
    for (v in c('almi', 'fmi')) { mu <- weighted.mean(zz[[v]][k], zz$wt[k]); sdv <- sqrt(weighted.mean((zz[[v]][k] - mu)^2, zz$wt[k]))
      zz[[paste0(v, '_z')]][zz$female == s] <- (zz[[v]][zz$female == s] - mu) / sdv } }
  ds <- make_design(zz)
  for (sp in specs) {
    dd <- subset(ds, get(sp$dom) & domain & hasdxa)
    if (sp$type == 'linear') {
      f <- svyglm(delta ~ almi_z + fmi_z + ns(age, 3) + female, design = dd)
      est[[length(est) + 1]] <- data.frame(analysis = sp$name, term = c('ALMI', 'FMI'), m = m, b = coef(f)[c('almi_z', 'fmi_z')], v = diag(vcov(f))[c('almi_z', 'fmi_z')], df = degf(dd))
    } else for (v in c('almi_z', 'fmi_z')) {
      f <- svyglm(as.formula(paste0(v, '~', sp$y, '+ns(age,3)+female')), design = dd); nm <- paste0(sp$y, 'TRUE')
      est[[length(est) + 1]] <- data.frame(analysis = sp$name, term = ifelse(v == 'almi_z', 'ALMI', 'FMI'), m = m, b = coef(f)[nm], v = vcov(f)[nm, nm], df = degf(dd))
    }
    if (m == 1) nobs[[length(nobs) + 1]] <- data.frame(analysis = sp$name, n = nrow(dd$variables), n_group = if (sp$type == 'group') sum(dd$variables[[sp$y]]) else NA,
      n_without_dxa = sum(zz[[sp$dom]] & zz$domain & !zz$hasdxa))
  }
  dd <- subset(ds, domain & win_shlipak & hasdxa & linked & cc)
  for (spec in list(c('Adjusted, DXA sample', ADJ), c('Adjusted plus ALMI z and FMI z', paste0(ADJ, '+almi_z+fmi_z')))) {
    f <- svycoxph(as.formula(paste0('Surv(time,death)~lowcys+', spec[2])), design = dd)
    mest[[length(mest) + 1]] <- data.frame(model = spec[1], m = m, b = coef(f)['lowcys'], v = vcov(f)['lowcys', 'lowcys'], df = degf(dd), n = nrow(dd$variables), deaths = sum(dd$variables$death))
  }
}
rubin <- function(x) { qbar <- mean(x$b); ubar <- mean(x$v); bvar <- var(x$b); tv <- ubar + 1.2 * bvar
  r <- 1.2 * bvar / max(ubar, 1e-12); dfm <- if (bvar > 0) 4 * (1 + 1 / r)^2 else Inf; dfc <- 1 / (1 / dfm + 1 / x$df[1]); crit <- qt(.975, dfc)
  c(est = qbar, lo = qbar - crit * sqrt(tv), hi = qbar + crit * sqrt(tv), p = 2 * pt(-abs(qbar / sqrt(tv)), dfc), df = dfc, fmi = (1.2 * bvar) / tv) }
E <- do.call(rbind, est)
pool <- do.call(rbind, lapply(split(E, list(E$analysis, E$term), drop = TRUE), function(x) data.frame(analysis = x$analysis[1], term = x$term[1], t(rubin(x)))))
M <- do.call(rbind, mest)
mp <- do.call(rbind, lapply(split(M, M$model), function(x) { r <- rubin(x); data.frame(model = x$model[1], n = x$n[1], deaths = x$deaths[1], HR = exp(r['est']), lo = exp(r['lo']), hi = exp(r['hi'])) }))
write.csv(pool, file.path(OUT, 'R3_dxa_fat_or_filtration.csv'), row.names = FALSE)
write.csv(do.call(rbind, nobs), file.path(OUT, 'R3_dxa_counts.csv'), row.names = FALSE)
write.csv(mp, file.path(OUT, 'R4_dxa_adjusted_mortality.csv'), row.names = FALSE)
print(pool, digits = 3); print(do.call(rbind, nobs)); print(mp, digits = 3)
