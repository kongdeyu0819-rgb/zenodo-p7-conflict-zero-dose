













suppressPackageStartupMessages(library(haven))

BASE <- Sys.getenv("STUDY_ROOT", ".")
DTA <- Sys.getenv("DHS_DTA_DIR", "data/dhs")
TMP <- Sys.getenv("STUDY_WORK_DIR", "work")
dir.create(TMP, showWarnings = FALSE, recursive = TRUE)

WAVES <- data.frame(
  cc   = c("BF","CM","CD","CD","ET","ET","KE","ML","ML","MZ","NG"),
  dta  = c("BFKR81FL.DTA","CMKR71FL.DTA","CDKR61FL.DTA","CDKR81FL.dta",
           "ETKR71FL.DTA","ETKR8AFL.dta","KEKR8CFL.DTA","MLKR7AFL.DTA",
           "MLKR8AFL.dta","MZKR82FL.dta","NGKR7BFL.DTA"),
  year = c(2021,2018,2013,2023,2016,2024,2022,2018,2023,2022,2018),
  ethcal = c(0,0,0,0,1,0,0,0,0,0,0),
  stringsAsFactors = FALSE
)


panel <- read.csv(file.path(BASE,"results","panel_unit_month_exposure.csv"),
                  fileEncoding="UTF-8-BOM", stringsAsFactors = FALSE)
panel$key <- (as.integer(substr(panel$ym,1,4)) - 2005L) * 12L +
             (as.integer(substr(panel$ym,6,7)) - 1L) + 1L
cells <- unique(panel[, c("dhs_dta","analysis_unit_id")])
cells$cell <- seq_len(nrow(cells))
NM <- 252L
Mev <- matrix(0, nrow = nrow(cells), ncol = NM)
Mde <- matrix(0, nrow = nrow(cells), ncol = NM)
idx <- match(paste(panel$dhs_dta, panel$analysis_unit_id),
             paste(cells$dhs_dta, cells$analysis_unit_id))
Mev[cbind(idx, panel$key)] <- panel$events
Mde[cbind(idx, panel$key)] <- panel$deaths
flatEv <- as.vector(Mev)
flatDe <- as.vector(Mde)


umap <- do.call(rbind, lapply(c("BF","CM","CD","ET","KE","ML","MZ","NG"), function(cc){
  f <- file.path(BASE,"results", sprintf("admin1_map_%s_final.csv", cc))
  d <- read.csv(f, fileEncoding="UTF-8-BOM", stringsAsFactors = FALSE)
  d <- d[d$unmatched_flag == "" | is.na(d$unmatched_flag), c("dhs_dta","dhs_code","analysis_unit_id")]
  unique(d)
}))
umap$k <- paste(umap$dhs_dta, umap$dhs_code)


asnum <- function(x) as.numeric(unclass(x))
vacc <- function(x){ v <- asnum(x); out <- ifelse(v %in% c(1,2,3), 1L,
                   ifelse(v == 0L, 0L, NA_integer_)); out }
pick  <- function(d, v){ if (v %in% names(d)) asnum(d[[v]]) else rep(NA_real_, nrow(d)) }

all <- vector("list", nrow(WAVES))
for (i in seq_len(nrow(WAVES))) {
  w <- WAVES[i, ]
  d <- haven::read_dta(file.path(DTA, w$dta))
  n <- nrow(d)
  g <- data.frame(
    cc = w$cc, dta = w$dta, survey_year = w$year,
    v024 = pick(d,"v024"),
    b3   = pick(d,"b3"),   v008 = pick(d,"v008"),
    b19  = pick(d,"b19"),  b4 = pick(d,"b4"), b5 = pick(d,"b5"),
    bord = pick(d,"bord"),
    v005 = pick(d,"v005"), v021 = pick(d,"v021"), v022 = pick(d,"v022"),
    v025 = pick(d,"v025"), v190 = pick(d,"v190"), v106 = pick(d,"v106"),
    v501 = pick(d,"v501"), v013 = pick(d,"v013"),
    b1 = pick(d,"b1"), b2 = pick(d,"b2"), v006 = pick(d,"v006"), v007 = pick(d,"v007"),
    h2 = vacc(d$h2), h3 = vacc(d$h3), h7 = vacc(d$h7), h9 = vacc(d$h9),
    stringsAsFactors = FALSE
  )

  if (w$ethcal == 1) { g$b3 <- g$b3 + 92; g$v008 <- g$v008 + 92 }

  age <- g$b19
  a2  <- g$v008 - g$b3
  a3  <- (g$v007 - g$b2) * 12 + (g$v006 - g$b1)
  age[is.na(age) | age < 0] <- a2[is.na(age) | age < 0]
  age[is.na(age) | age < 0] <- a3[is.na(age) | age < 0]
  g$age_m <- age
  g$b3_ym  <- g$b3
  g$int_ym <- g$v008

  g$zero_dose  <- ifelse(is.na(g$h3), NA_integer_, as.integer(g$h3 == 0))
  g$strict_zd  <- ifelse(is.na(g$h2) | is.na(g$h3) | is.na(g$h9), NA_integer_,
                         as.integer(g$h2 == 0 & g$h3 == 0 & g$h9 == 0))
  g$dtp3_drop  <- ifelse(is.na(g$h7), NA_integer_, as.integer(g$h7 == 0))

  g$analysis_unit_id <- umap$analysis_unit_id[match(paste(g$dta, g$v024), umap$k)]
  g$cell <- cells$cell[match(paste(g$dta, g$analysis_unit_id),
                             paste(cells$dhs_dta, cells$analysis_unit_id))]
  all[[i]] <- g
  cat(sprintf("%-14s n=%6d  unit_mapped=%5d  zd_nonNA=%6d  age_nonNA=%6d\n",
              w$dta, n, sum(!is.na(g$cell)), sum(!is.na(g$zero_dose)), sum(!is.na(g$age_m))))
}
dat <- do.call(rbind, all)



CMC_MIN <- 1261L; CMC_MAX <- 1261L + NM - 1L
bk <- dat$b3_ym
dat$b3_key <- ifelse(is.na(bk) | bk < CMC_MIN | bk > CMC_MAX, NA, bk - (CMC_MIN - 1L))
dat$ev12_pre <- NA_real_
dat$de12_pre <- NA_real_
base <- (dat$cell - 1) * NM
for (t in -11:0) {
  v <- flatEv[base + dat$b3_key + t]
  dat$ev12_pre <- ifelse(is.na(dat$ev12_pre), 0, dat$ev12_pre) + ifelse(is.na(v), 0, v)
  vd <- flatDe[base + dat$b3_key + t]
  dat$de12_pre <- ifelse(is.na(dat$de12_pre), 0, dat$de12_pre) + ifelse(is.na(vd), 0, vd)
}
dat$ev12_pre[is.na(dat$cell) | is.na(dat$b3_key)] <- NA_real_
dat$de12_pre[is.na(dat$cell) | is.na(dat$b3_key)] <- NA_real_
dat$any_pre <- as.integer(dat$ev12_pre > 0)


for (t in -12:12) {
  j <- sprintf("ev_t%+03d", t)
  dat[[j]] <- flatEv[base + dat$b3_key + t]
  dat[[j]][is.na(dat$cell) | is.na(dat$b3_key)] <- NA
}

cat("\n窗口期可算 ev12_pre 的儿童数:", sum(!is.na(dat$ev12_pre)), "\n")


keep <- c("cc","dta","survey_year","analysis_unit_id","cell","v024","b3_ym","int_ym","age_m",
          "zero_dose","strict_zd","dtp3_drop","h2","h3","h7","h9",
          "ev12_pre","de12_pre","any_pre",
          grep("^ev_t", names(dat), value = TRUE),
          "b4","b5","bord","v005","v021","v022","v025","v190","v106","v501","v013")
out <- dat[, keep]
write.csv(out, file.path(TMP, "child_analysis.csv"), row.names = FALSE, fileEncoding = "UTF-8")


sm <- do.call(rbind, lapply(split(out, out$dta), function(x){
  v <- x[!is.na(x$zero_dose) & !is.na(x$ev12_pre), ]
  data.frame(cc = x$cc[1], dta = x$dta[1], survey_year = x$survey_year[1],
             n_kr = nrow(x),
             n_zd_valid = sum(!is.na(x$zero_dose)),
             n_analysis = nrow(v),
             n_unit = length(unique(x$analysis_unit_id[!is.na(x$analysis_unit_id)])),
             zd_rate = round(mean(v$zero_dose), 4),
             ev12_mean = round(mean(v$ev12_pre), 3),
             ev12_sd = round(sd(v$ev12_pre), 3),
             ev12_p50 = round(median(v$ev12_pre), 1),
             ev12_p90 = round(quantile(v$ev12_pre, .9), 1),
             ev12_max = max(v$ev12_pre),
             pct_any_conflict = round(100*mean(v$ev12_pre > 0), 2),
             age_mean = round(mean(v$age_m, na.rm = TRUE), 1),
             stringsAsFactors = FALSE)
}))
sm <- sm[order(sm$cc, sm$survey_year), ]
write.csv(sm, file.path(BASE,"results","panel_child_sample_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8-BOM")
cat("\n=== 逐波次样本摘要 ===\n"); print(sm)
cat("\n总分析样本:", sum(sm$n_analysis), " zero-dose 均值:",
    round(mean(out$zero_dose, na.rm = TRUE), 4), "\n")
