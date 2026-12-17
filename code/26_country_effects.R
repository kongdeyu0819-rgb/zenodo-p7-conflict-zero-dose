





suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p26.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

CSV <- Sys.getenv("CHILD_ANALYSIS_CSV", "work/child_analysis.csv")
COVS <- "age_m + factor(b4) + bord + factor(v106) + factor(v190) + factor(v025) + factor(v501) + mat_age_birth"

dt <- fread(CSV, encoding = "UTF-8")
dt[, cluster := paste(dhs_dta, v021, sep = "_")]
dt[, unit := factor(analysis_unit_id)][, bym := factor(birth_ym)]
dt <- dt[!is.na(zero_dose)]
say("全样本:", nrow(dt), " 国:", uniqueN(dt$cc))

rows <- list()
for (k in sort(unique(dt$cc))) {
  d <- dt[cc == k]
  d[, unit := factor(analysis_unit_id)][, bym := factor(birth_ym)]
  nunit <- uniqueN(d$unit); nbym <- uniqueN(d$bym); nclus <- uniqueN(d$cluster)
  f <- as.formula(paste0("zero_dose ~ ev_pm24 + ", COVS, " | unit + bym | 0 | cluster"))
  m <- tryCatch(felm(f, data = d), error = function(e) NULL)
  if (is.null(m)) { say(k, "拟合失败"); next }
  b <- coef(m)["ev_pm24"]; se <- sqrt(diag(m$clustervcv))["ev_pm24"]
  p <- 2 * pnorm(-abs(b / se))
  sdx <- sd(d$ev_pm24); my <- mean(d$zero_dose)
  say(sprintf("%s: coef=%.4g se=%.4g p=%.4f n=%d 单元=%d sd_x=%.1f mean_y=%.3f",
              k, b, se, p, nrow(d), nunit, sdx, my))
  rows[[length(rows) + 1]] <- data.table(
    cc = k, coef = as.numeric(b), se = as.numeric(se), t = as.numeric(b / se), p = as.numeric(p),
    ci_lo = as.numeric(b - 1.96 * se), ci_hi = as.numeric(b + 1.96 * se),
    n_obs = nrow(d), n_units = nunit, n_birth_ym = nbym, n_clusters = nclus,
    sd_x = sdx, mean_y = my, effect_per_sd_pp = as.numeric(b) * sdx * 100,
    spec = "unit FE + birth_ym FE + 8 covs, PSU cluster, unweighted")
  flush.console()
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(RES, "ident_country_effects.csv"))
say("\n分国表："); print(out[, .(cc, coef, se, p, n_obs, n_units, mean_y, effect_per_sd_pp)])
say("DONE"); sink(); close(con)
