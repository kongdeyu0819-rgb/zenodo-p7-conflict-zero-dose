


suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p22.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

CSV <- Sys.getenv("CHILD_ANALYSIS_CSV", "work/child_analysis.csv")
RES <- Sys.getenv("RESULTS_DIR", "results")
COVS <- "age_m + factor(b4) + bord + factor(v106) + factor(v190) + factor(v025) + factor(v501) + mat_age_birth"
OUTF <- file.path(RES, "robustness_swap.csv")

dt0 <- fread(CSV, encoding = "UTF-8")
dt0[, cluster := paste(dhs_dta, v021, sep = "_")]
dt0[, unit := factor(analysis_unit_id)]
dt0[, unit_id := as.integer(unit)]
dt0[, bym := factor(birth_ym)]
dt0 <- dt0[!is.na(zero_dose)]
dt0[, de_pm24_sd := de_pm24 / sd(de_pm24)]
dt0[, ev_pm24_sd := ev_pm24 / sd(ev_pm24)]
say("全样本:", nrow(dt0), " 簇:", uniqueN(dt0$cluster), " 国家:", paste(sort(unique(dt0$cc)), collapse = ","))

run <- function(data, y, x, cl = "cluster") {
  f <- as.formula(paste0(y, " ~ ", x, " + ", COVS, " | unit + bym | 0 | ", cl))
  m <- felm(f, data = data)
  b <- coef(m)[x]; se <- sqrt(diag(m$clustervcv))[x]
  sdx <- sd(data[[x]]); my <- mean(data[[y]], na.rm = TRUE)
  list(coef = as.numeric(b), se = as.numeric(se), p = 2 * pnorm(-abs(b / se)),
       n = m$N, sdx = sdx, mean_y = my,
       n_clu = if (cl == "cluster") uniqueN(data$cluster) else uniqueN(data$unit))
}

rows <- list()
flush <- function() if (length(rows)) fwrite(rbindlist(rows, fill = TRUE), OUTF)
add <- function(family, variant, data, y, x, cl = "cluster", note = "", scale = "per_event") {
  r <- run(data, y, x, cl)
  eff <- if (scale == "per_sd") r$coef * r$sdx * 100 else r$coef * 100
  say(sprintf("%-8s %-26s coef=%.4g se=%.4g p=%.4g n=%d", family, variant, r$coef, r$se, r$p, r$n))
  rows[[length(rows) + 1]] <<- data.table(
    family = family, variant = variant, exposure = x, outcome = y,
    cluster = cl, coef = r$coef, se = r$se, p = r$p,
    effect_pp = eff, effect_scale = scale, mean_y = r$mean_y,
    n_obs = r$n, n_clusters = r$n_clu, note = note)
  flush()
}


add("基准", "主口径 LPM", dt0, "zero_dose", "ev_pm24")


add("换暴露", "死亡人数（每+1SD）", dt0, "zero_dose", "de_pm24_sd", scale = "per_sd")
add("换暴露", "二元：24 月内有无冲突", dt0, "zero_dose", "any_pm24", scale = "binary")
add("换暴露", "仅出生后 12 月事件数", dt0, "zero_dose", "ev_post12")
add("换暴露", "仅孕期 12 月事件数", dt0, "zero_dose", "ev_pre12")


add("换结局", "DTP3 未接种", dt0, "dtp3_zero", "ev_pm24")
add("换结局", "BCG 未接种", dt0, "bcg_zero", "ev_pm24")
add("换结局", "麻疹未接种", dt0, "meas_zero", "ev_pm24")
add("换结局", "接种链不完整", dt0, "chain_incomplete", "ev_pm24")


dt_hi <- dt0[unmatched_flag == ""]
say("剔除未匹配（HIGH 风险）单元后:", nrow(dt_hi), "（剔除", nrow(dt0) - nrow(dt_hi), "行）")
add("换样本", "剔除 HIGH 风险未匹配单元", dt_hi, "zero_dose", "ev_pm24")
add("换样本", "剔除尼日利亚（zone 级识别）", dt0[cc != "NG"], "zero_dose", "ev_pm24")
for (k in sort(unique(dt0$cc))) {
  add("换样本", paste0("逐国剔除：", k), dt0[cc != k], "zero_dose", "ev_pm24", note = "leave-one-country-out")
}





rows[[length(rows) + 1]] <- data.table(
  family = "换方法", variant = "logit（未跑，原因登记）", exposure = "ev_pm24",
  outcome = "zero_dose", cluster = NA_character_, coef = NA_real_, se = NA_real_, p = NA_real_,
  effect_pp = NA_real_, effect_scale = "not_run", mean_y = NA_real_,
  n_obs = NA_integer_, n_clusters = NA_integer_,
  note = "本机无 fixest；单元+出生月 FE 的细胞级 logit 设计矩阵秩亏，聚类稳健 se 不可用；不以更粗 FE 冒名替代")

out <- rbindlist(rows, fill = TRUE)
out <- out[!duplicated(out, by = c("n_obs", "coef", "se"))]
fwrite(out, OUTF)
say("\n稳健性汇总："); print(out[, .(family, variant, coef, se, p, effect_pp, n_obs)])
say("DONE"); sink(); close(con)
