



suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p25.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

COVS <- "age_m + factor(b4) + bord + factor(v106) + factor(v190) + factor(v025) + factor(v501) + mat_age_birth"
dt <- fread("data/dhs/child_analysis.csv", encoding = "UTF-8")
dt[, cluster := paste(dhs_dta, v021, sep = "_")]
dt[, unit := factor(analysis_unit_id)][, bym := factor(birth_ym)]
dt <- dt[!is.na(zero_dose)]

one <- function(d, lab) {
  m <- felm(as.formula(paste0("zero_dose ~ ev_pm24 + ", COVS, " | unit + bym | 0 | cluster")), data = d)
  b <- coef(m)["ev_pm24"]; se <- sqrt(diag(m$clustercv))["ev_pm24"]
  se <- sqrt(diag(m$clustervcv))["ev_pm24"]
  say(sprintf("%-34s coef=%.4e se=%.4e p=%.4f n=%d 单元=%d",
              lab, b, se, 2 * pnorm(-abs(b / se)), m$N, uniqueN(d$unit)))
  data.table(variant = lab, coef = as.numeric(b), se = as.numeric(se),
             p = 2 * pnorm(-abs(as.numeric(b / se))), n_obs = m$N,
             n_units = uniqueN(d$unit), n_clusters = uniqueN(d$cluster))
}

out <- rbind(
  one(dt, "全样本（基准）"),
  one(dt[dhs_dta != "ETKR71FL.DTA"], "剔除 ET 2016（埃塞历换算波）"),
  one(dt[dhs_dta != "ETKR8AFL.dta"], "剔除 ET 2024-25（公历波）"),
  one(dt[cc == "ET"], "仅 ET 两波"),
  one(dt[cc != "ET"], "剔除 ET 两波（=LOO ET）")
)
fwrite(out, file.path("data/dhs/out", "ident_et_decomposition.csv"))
print(out)
say("DONE"); sink(); close(con)
