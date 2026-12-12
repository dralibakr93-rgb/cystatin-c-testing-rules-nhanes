# Build analytic cohorts from CDC public files.
# Main survey: NHANES 1999-2002 surplus-sera cystatin C (weight WTSCY4YR).
# Second survey: NHANES III 1988-1994 surplus-sera cystatin C (weight WTCYPEX6).
# Calibration equations (Selvin 2013, Selvin 2007):
#   cystatin C NHANES III: 1.12 * (0.022 + 0.800 * original); 1999-2002: 1.12 * (original - 0.12)
#   creatinine NHANES III: 0.960 * Cr - 0.184; 1999-2000: 1.013 * Cr + 0.147; 2001-2002: as released
# Equations: CKD-EPI 2021 race-free eGFRcr and eGFRcr-cys (Inker 2021); CKD-EPI 2012 eGFRcys.
# Args: raw directory, work directory (NHANES III csv extracts), output directory
suppressPackageStartupMessages({library(haven)})
args <- commandArgs(trailingOnly = TRUE); RAW <- args[1]; WK <- args[2]; OUT <- args[3]
rx <- function(f) as.data.frame(read_xpt(file.path(RAW, f)))
num <- function(x) suppressWarnings(as.numeric(x))

egfr_cr <- function(scr, age, fem) {
  k <- ifelse(fem, 0.7, 0.9); a <- ifelse(fem, -0.241, -0.302)
  142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^-1.200 * 0.9938^age * ifelse(fem, 1.012, 1)
}
egfr_crcys <- function(scr, cys, age, fem) {
  k <- ifelse(fem, 0.7, 0.9); a <- ifelse(fem, -0.219, -0.144)
  135 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^-0.544 * pmin(cys / 0.8, 1)^-0.323 * pmax(cys / 0.8, 1)^-0.778 *
    0.9961^age * ifelse(fem, 0.963, 1)
}
egfr_cys <- function(cys, age, fem) 133 * pmin(cys / 0.8, 1)^-0.499 * pmax(cys / 0.8, 1)^-1.328 * 0.996^age * ifelse(fem, 0.932, 1)

read_mort <- function(f, n3 = FALSE) {
  L <- readLines(file.path(RAW, 'mort', f))
  data.frame(SEQN = as.integer(substr(L, 1, if (n3) 5 else 6)),
             eligstat = num(substr(L, 15, 15)), mortstat = num(substr(L, 16, 16)),
             ucod = num(substr(L, 17, 19)), permth_exm = num(substr(L, 46, 48)))
}

## ---------- NHANES 1999-2002 ----------
cyc <- function(dir, sfx, crfile, crvar, crcal) {
  d <- rx(file.path(dir, paste0('DEMO', sfx, '.xpt')))[c('SEQN', 'RIDAGEYR', 'RIAGENDR', 'RIDRETH1', 'RIDEXPRG', 'SDMVPSU', 'SDMVSTRA', 'WTMEC4YR')]
  m <- function(f, v) { x <- rx(file.path(dir, f)); x[c('SEQN', intersect(v, names(x)))] }
  for (p in list(m(crfile, crvar), m(paste0(ifelse(sfx == '', 'LAB16', 'L16_B'), '.xpt'), c('URXUMA', 'URXUCR')),
                 m(paste0('SSCYST', ifelse(sfx == '', '_A', '_B'), '.xpt'), c('SSCYPC', 'WTSCY4YR')),
                 m(paste0(ifelse(sfx == '', 'LAB10', 'L10_B'), '.xpt'), 'LBXGH'),
                 m(paste0(ifelse(sfx == '', 'LAB10AM', 'L10AM_B'), '.xpt'), 'LBXGLU'),
                 m(paste0(ifelse(sfx == '', 'LAB11', 'L11_B'), '.xpt'), 'LBXCRP'),
                 m(paste0('BMX', sfx, '.xpt'), c('BMXBMI', 'BMXHT')),
                 m(paste0('BPX', sfx, '.xpt'), c(paste0('BPXSY', 1:4), paste0('BPXDI', 1:4))),
                 m(paste0('BPQ', sfx, '.xpt'), c('BPQ020', 'BPQ050A')),
                 m(paste0('DIQ', sfx, '.xpt'), c('DIQ010', 'DIQ050', 'DIQ070')),
                 m(paste0('MCQ', sfx, '.xpt'), c('MCQ160B', 'MCQ160C', 'MCQ160E', 'MCQ160F')),
                 m(paste0('SMQ', sfx, '.xpt'), c('SMQ020', 'SMQ040'))))
    d <- merge(d, p, by = 'SEQN', all.x = TRUE)
  d$scr_raw <- d[[crvar]]; d$scr <- crcal(d$scr_raw)
  d
}
a <- cyc('c1999', '', 'LAB18.xpt', 'LBXSCR', function(x) 1.013 * x + 0.147)
b <- cyc('c2001', '_B', 'L40_B.xpt', 'LBDSCR', function(x) x)
r <- rbind(a[intersect(names(a), names(b))], b[intersect(names(a), names(b))])
sy <- r[paste0('BPXSY', 1:4)]; di <- r[paste0('BPXDI', 1:4)]; di[di == 0] <- NA
ref <- data.frame(SEQN = r$SEQN, survey = 'NHANES 1999-2002', age = r$RIDAGEYR, female = r$RIAGENDR == 2,
  race = factor(c('Mexican American', 'Other', 'Non-Hispanic White', 'Non-Hispanic Black', 'Other')[r$RIDRETH1],
                levels = c('Non-Hispanic White', 'Non-Hispanic Black', 'Mexican American', 'Other')),
  pregnant = r$RIDEXPRG %in% 1, psu = r$SDMVPSU, strata = r$SDMVSTRA, wt = r$WTSCY4YR,
  scr = r$scr, cys_raw = r$SSCYPC, cys = 1.12 * (r$SSCYPC - 0.12),
  uacr = 100 * r$URXUMA / r$URXUCR, bmi = r$BMXBMI, height_cm = r$BMXHT,
  sbp = rowMeans(sy, na.rm = TRUE), dbp = rowMeans(di, na.rm = TRUE),
  hba1c = r$LBXGH, glu = r$LBXGLU, crp = r$LBXCRP,
  dm_self = r$DIQ010 %in% 1, dm_med = r$DIQ050 %in% 1 | r$DIQ070 %in% 1,
  htn_self = r$BPQ020 %in% 1, htn_med = r$BPQ050A %in% 1,
  chf = r$MCQ160B %in% 1, chd = r$MCQ160C %in% 1, mi = r$MCQ160E %in% 1, stroke = r$MCQ160F %in% 1,
  smoker = r$SMQ040 %in% c(1, 2), smk_known = !is.na(r$SMQ020) & r$SMQ020 %in% c(1, 2))
mo <- rbind(read_mort('NHANES_1999_2000.dat'), read_mort('NHANES_2001_2002.dat'))
ref <- merge(ref, mo, by = 'SEQN', all.x = TRUE)

## ---------- NHANES III ----------
na8 <- function(x) { x <- num(x); x[!is.na(x) & grepl('^8+(\\.8+)?$|^8+8$', format(x, scientific = FALSE, trim = TRUE))] <- NA; x }
lab <- read.csv(file.path(WK, 'n3_lab.csv'), colClasses = 'character')
exm <- read.csv(file.path(WK, 'n3_exam.csv'), colClasses = 'character')
adl <- read.csv(file.path(WK, 'n3_adult.csv'), colClasses = 'character')
n3 <- merge(merge(lab, exm, by = 'SEQN', all.x = TRUE), adl, by = 'SEQN', all.x = TRUE)
n3$SEQN <- as.integer(n3$SEQN)
cs <- rx('n3/SSCYSTAT.xpt'); n3 <- merge(n3, cs[c('SEQN', 'SSCYSTAT', 'WTCYPEX6')], by = 'SEQN', all.x = TRUE)
miss <- function(x, codes) { x <- num(x); x[x %in% codes] <- NA; x }
cep <- miss(n3$CEP, 8888); urp <- miss(n3$URP, 88888); ubp <- miss(n3$UBP, 888888)
bmi <- miss(n3$BMPBMI, 8888); ht <- miss(n3$BMPHT, 88888); sb <- miss(n3$PEPMNK1R, 888); db <- miss(n3$PEPMNK5R, 888)
db[db == 0] <- NA
ext <- data.frame(SEQN = n3$SEQN, survey = 'NHANES III 1988-1994', age = num(n3$HSAGEIR), female = n3$HSSEX == '2',
  race = factor(ifelse(n3$DMARETHN == '1', 'Non-Hispanic White', ifelse(n3$DMARETHN == '2', 'Non-Hispanic Black',
                ifelse(n3$DMARETHN == '3', 'Mexican American', 'Other'))),
                levels = c('Non-Hispanic White', 'Non-Hispanic Black', 'Mexican American', 'Other')),
  pregnant = n3$MAPF12R == '1', psu = num(n3$SDPPSU6), strata = num(n3$SDPSTRA6), wt = n3$WTCYPEX6,
  scr = 0.960 * cep - 0.184, cys_raw = n3$SSCYSTAT, cys = 1.12 * (0.022 + 0.800 * n3$SSCYSTAT),
  uacr = 100 * ubp / urp, bmi = bmi, height_cm = ht, sbp = sb, dbp = db,
  hba1c = miss(n3$GHP, 8888), glu = miss(n3$SGP, 888), crp = miss(n3$CRP, 8888),
  dm_self = n3$HAD1 == '1' & !(n3$HAD3 == '1' & n3$HAD4 != '1'), dm_med = n3$HAD6 == '1' | n3$HAD10 == '1',
  htn_self = n3$HAE2 == '1', htn_med = n3$HAE5A == '1',
  chf = n3$HAC1C == '1', chd = FALSE, mi = n3$HAF10 == '1', stroke = n3$HAC1D == '1',
  smoker = n3$HAR3 == '1', smk_known = n3$HAR1 %in% c('1', '2'),
  fast_h = miss(n3$PHPFAST, 88888))
mo3 <- read_mort('NHANES_III.dat', n3 = TRUE)
ext <- merge(ext, mo3, by = 'SEQN', all.x = TRUE)
ref$fast_h <- NA

## ---------- derived variables, both surveys ----------
derive <- function(z) {
  z$egfrcr <- egfr_cr(z$scr, z$age, z$female)
  z$egfrcys_cr <- egfr_crcys(z$scr, z$cys, z$age, z$female)
  z$egfrcys <- egfr_cys(z$cys, z$age, z$female)
  z$diabetes <- z$dm_self | z$dm_med | (!is.na(z$hba1c) & z$hba1c >= 6.5)
  z$hypertension <- z$htn_med | (!is.na(z$sbp) & z$sbp >= 140) | (!is.na(z$dbp) & z$dbp >= 90)
  z$cvd <- z$chf | z$chd | z$mi | z$stroke
  z$ac <- cut(z$uacr, c(-Inf, 30, 300, Inf), right = FALSE, labels = FALSE)
  z
}
ref <- derive(ref); ext <- derive(ext)

## ---------- analytic domain ----------
flow <- list()
mk_domain <- function(z, nm) {
  steps <- list(
    `Cystatin C measured in surplus serum, positive weight` = !is.na(z$cys) & !is.na(z$wt) & z$wt > 0,
    `Aged 20 years or older` = z$age >= 20,
    `Not pregnant` = !z$pregnant,
    `Serum creatinine and urine albumin-creatinine ratio available` = is.finite(z$scr) & z$scr > 0 & is.finite(z$uacr),
    `eGFRcr 15 mL/min/1.73 m2 or higher` = z$egfrcr >= 15)
  keep <- rep(TRUE, nrow(z)); fl <- data.frame()
  for (s in names(steps)) { keep <- keep & (steps[[s]] %in% TRUE); fl <- rbind(fl, data.frame(survey = nm, step = s, n = sum(keep))) }
  z$domain <- keep
  z$cc <- is.finite(z$bmi) & (is.finite(z$sbp) | z$htn_med) & z$smk_known   # complete covariates for Cox models
  z$linked <- z$domain & z$eligstat %in% 1 & is.finite(z$permth_exm)
  z$time <- pmax(z$permth_exm, 0.5); z$death <- as.numeric(z$mortstat %in% 1)
  # NCHS UCOD_LEADING: 001 heart disease, 005 cerebrovascular disease, 009 nephritis, nephrotic syndrome and nephrosis
  z$death_cvd <- as.numeric(z$death == 1 & z$ucod %in% c(1, 5))
  z$death_kid <- as.numeric(z$death == 1 & z$ucod %in% 9)
  fl <- rbind(fl, data.frame(survey = nm, step = 'Eligible for mortality linkage', n = sum(z$linked)))
  fl <- rbind(fl, data.frame(survey = nm, step = 'Linked with complete covariates (survival models)', n = sum(z$linked & z$cc)))
  list(z = z, flow = fl)
}
R <- mk_domain(ref, 'NHANES 1999-2002'); E <- mk_domain(ext, 'NHANES III 1988-1994')
co <- list(ref = R$z, ext = E$z)
saveRDS(co, file.path(OUT, 'analysis_cohorts.rds'))
fl <- rbind(R$flow, E$flow)
write.csv(fl, file.path(OUT, 'flow.csv'), row.names = FALSE)
print(fl)
for (k in names(co)) { z <- co[[k]][co[[k]]$domain, ]
  cat(k, 'deaths', sum(z$death[z$linked]), 'cvd', sum(z$death_cvd[z$linked]), 'kidney', sum(z$death_kid[z$linked]),
      'max follow-up months', max(z$time[z$linked], na.rm = TRUE), '\n') }
