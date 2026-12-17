






suppressPackageStartupMessages({library(haven); library(data.table)})

DTA <- Sys.getenv("DHS_DTA_DIR", "data/dhs")
OUT <- "data/dhs"

WAVES <- data.table(
  dta  = c("BFKR81FL.DTA","CMKR71FL.DTA","CDKR61FL.DTA","CDKR81FL.dta","ETKR71FL.DTA",
           "ETKR8AFL.dta","KEKR8CFL.DTA","MLKR7AFL.DTA","MLKR8AFL.dta","MZKR82FL.dta",
           "NGKR7BFL.DTA"),
  cc   = c("BF","CM","CD","CD","ET","ET","KE","ML","ML","MZ","NG"),
  eyear= c("2021","2018","2013-14","2023-24","2016","2024-25","2022","2018","2023-24","2022-23","2018"),
  ethio_cal = c(FALSE,FALSE,FALSE,FALSE,TRUE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE)
)

num <- function(x) { x <- zap_labels(x); suppressWarnings(as.numeric(x)) }
chr <- function(x) { x <- zap_labels(x); as.character(x) }

one <- function(i) {
  f <- WAVES$dta[i]
  d <- haven::read_dta(file.path(DTA, f))
  nms <- names(d)
  g <- function(v) if (v %in% nms) d[[v]] else rep(NA_real_, nrow(d))
  out <- data.table(
    dhs_dta = f, cc = WAVES$cc[i], eyear = WAVES$eyear[i],
    ethio_calendar = WAVES$ethio_cal[i],
    caseid = chr(g("caseid")),
    v024 = num(g("v024")),
    b3 = num(g("b3")),
    v008 = num(g("v008")),
    v011 = num(g("v011")),
    b19 = if ("b19" %in% nms) num(d$b19) else NA_real_,
    h2 = num(g("h2")), h3 = num(g("h3")), h7 = num(g("h7")), h9 = num(g("h9")),
    b4 = num(g("b4")), bord = num(g("bord")),
    v106 = num(g("v106")), v190 = num(g("v190")), v025 = num(g("v025")),
    v501 = num(g("v501")), v013 = num(g("v013")),
    v021 = num(g("v021")), v022 = num(g("v022")),
    w = num(g("v005")) / 1e6
  )

  bad <- function(x) x %in% c(9997, 9998, 9999, 97, 98, 99)
  out[b3 %in% c(9997, 9998, 9999), b3 := NA]
  out[v008 %in% c(9997, 9998, 9999), v008 := NA]
  out[, age_m := v008 - b3]
  out[age_m < 0 | age_m > 59, age_m := NA]

  out[, b3_greg := b3 + fifelse(ethio_calendar, 92, 0)]
  out[, b3_year := 1900 + (b3_greg - 1) %/% 12]
  out[, b3_month := (b3_greg - 1) %% 12 + 1]
  out[, b3_ym := b3_year * 12 + (b3_month - 1)]

  out[, zero_dose := fifelse(h3 %in% c(0,1,2,3), fifelse(h3 == 0, 1, 0), NA_real_)]
  out[, dtp3_zero := fifelse(h7 %in% c(0,1,2,3), fifelse(h7 == 0, 1, 0), NA_real_)]
  out[, bcg_zero  := fifelse(h2 %in% c(0,1,2,3), fifelse(h2 == 0, 1, 0), NA_real_)]
  out[, meas_zero := fifelse(h9 %in% c(0,1,2,3), fifelse(h9 == 0, 1, 0), NA_real_)]

  allok <- function(x) x %in% c(1,2,3)
  anyno <- function(x) x %in% 0
  out[, chain_incomplete := fifelse(
        is.na(h2) | is.na(h3) | is.na(h7) | is.na(h9), NA_real_,
        fifelse(anyno(h2) | anyno(h3) | anyno(h7) | anyno(h9), 1,
                fifelse(allok(h2) & allok(h3) & allok(h7) & allok(h9), 0, NA_real_)))]

  out[v106 %in% c(8,9), v106 := NA]
  out[v501 %in% c(9), v501 := NA]
  out[v025 %in% c(9), v025 := NA]
  out[b4 %in% c(9), b4 := NA]
  out[bord %in% c(98,99), bord := NA]
  out[v190 %in% c(9), v190 := NA]
  out[, mat_age_birth := fifelse(!is.na(v011), (b3 - v011)/12, NA_real_)]
  out[mat_age_birth < 12 | mat_age_birth > 55, mat_age_birth := NA]
  out[, unit_code := fifelse(is.na(v024), NA_character_, sprintf("%d", as.integer(v024)))]

  keep <- c("dhs_dta","cc","eyear","ethio_calendar","caseid","unit_code","v024",
            "b3","b3_greg","b3_year","b3_month","b3_ym","v008","age_m",
            "zero_dose","dtp3_zero","bcg_zero","meas_zero","chain_incomplete",
            "b4","bord","v106","v190","v025","v501","v013","mat_age_birth",
            "v021","v022","w")
  out <- out[, ..keep]
  cat(sprintf("%-16s rows=%6d  b3可用=%6d  h3有效=%6d  zero-dose=%6d (%.2f%%)  age12-59=%6d\n",
              f, nrow(out), sum(!is.na(out$b3_ym)), sum(!is.na(out$zero_dose)),
              sum(out$zero_dose == 1, na.rm = TRUE),
              100*mean(out$zero_dose, na.rm = TRUE),
              sum(out$age_m >= 12 & out$age_m <= 59, na.rm = TRUE)))
  out
}

res <- rbindlist(lapply(seq_len(nrow(WAVES)), one), use.names = TRUE, fill = TRUE)
fwrite(res, file.path(OUT, "child_base.csv"))

s <- res[, .(n_rows = .N,
             n_b3 = sum(!is.na(b3_ym)),
             n_h3_valid = sum(!is.na(zero_dose)),
             zero_dose_n = sum(zero_dose == 1, na.rm = TRUE),
             p_zero_dose = round(mean(zero_dose, na.rm = TRUE), 5),
             n_age12_59 = sum(age_m >= 12 & age_m <= 59, na.rm = TRUE),
             n_zero_valid_age12_59 = sum(!is.na(zero_dose) & age_m >= 12 & age_m <= 59, na.rm = TRUE),
             n_clusters = uniqueN(v021[!is.na(v021)]),
             n_units_code = uniqueN(unit_code[!is.na(unit_code)])), by = .(cc, dhs_dta, eyear)]
fwrite(s, file.path(OUT, "wave_summary.csv"))
cat("\n总行数:", nrow(res), " 输出:", file.path(OUT, "child_base.csv"), "\n")
print(s)
