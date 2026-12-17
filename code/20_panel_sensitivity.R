





suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p20sens.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

CSV <- Sys.getenv("CHILD_ANALYSIS_CSV", "work/child_analysis.csv")
RES <- Sys.getenv("RESULTS_DIR", "results")
COVS <- "age_m + factor(b4) + bord + factor(v106) + factor(v190) + factor(v025) + factor(v501) + mat_age_birth"

dt <- fread(CSV, encoding = "UTF-8")
dt[, cluster := paste(dhs_dta, v021, sep = "_")]
dt[, unit := factor(analysis_unit_id)]
dt[, unit_id := as.integer(unit)]
dt[, bym := factor(birth_ym)]
dt <- dt[!is.na(zero_dose)]
say("样本:", nrow(dt))

fit1 <- function(x, cl = "cluster") {
  f <- as.formula(paste0("zero_dose ~ ", x, " + ", COVS, " | unit + bym | 0 | ", cl))
  felm(f, data = dt)
}
tid1 <- function(m, x) {
  b <- coef(m)[x]; se <- sqrt(diag(m$clustervcv))[x]
  t <- b / se
  list(coef = as.numeric(b), se = as.numeric(se), p = 2 * pnorm(-abs(t)),
       ci_lo = as.numeric(b - 1.96 * se), ci_hi = as.numeric(b + 1.96 * se), n = m$N)
}

win <- list(
  list(id = "base_0",  x = "ev_pm24",    lab = "[b-12, b+11]（主口径）"),
  list(id = "plus_1",  x = "ev_pm24_p1", lab = "[b-11, b+12]（整体后移 1 月）"),
  list(id = "minus_1", x = "ev_pm24_m1", lab = "[b-13, b+10]（整体前移 1 月）")
)

out <- rbindlist(lapply(win, function(w) {
  r_psu <- tid1(fit1(w$x, "cluster"), w$x)
  r_uni <- tid1(fit1(w$x, "unit_id"), w$x)
  sdx <- sd(dt[[w$x]]); my <- mean(dt$zero_dose)
  say(w$id, " PSU: coef=", signif(r_psu$coef, 4), " se=", signif(r_psu$se, 4),
      " p=", signif(r_psu$p, 4), " | unit: se=", signif(r_uni$se, 4), " p=", signif(r_uni$p, 4))
  data.table(boundary = w$id, window = w$lab, exposure = w$x,
             coef = r_psu$coef, se_psu = r_psu$se, p_psu = r_psu$p,
             ci_lo_psu = r_psu$ci_lo, ci_hi_psu = r_psu$ci_hi,
             se_unit = r_uni$se, p_unit = r_uni$p,
             sd_x = sdx, effect_per_sd_pp = r_psu$coef * sdx * 100,
             mean_y = my, n_obs = r_psu$n,
             n_units = uniqueN(dt$unit), n_clusters = uniqueN(dt$cluster))
}))
fwrite(out, file.path(RES, "panel_sensitivity_boundary_pm1.csv"))


sign_same <- length(unique(sign(out$coef))) == 1
sig_same <- length(unique(out$p_psu < 0.05)) == 1
say("\n符号一致=", sign_same, " 显著性状态一致=", sig_same)
print(out[, .(boundary, coef, se_psu, p_psu, effect_per_sd_pp)])
say("DONE")
sink(); close(con)
