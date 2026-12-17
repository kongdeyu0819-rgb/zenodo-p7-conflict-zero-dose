







suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p21a.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

CSV <- Sys.getenv("CHILD_ANALYSIS_CSV", "work/child_analysis.csv")
RES <- Sys.getenv("RESULTS_DIR", "results")
dir.create(RES, showWarnings = FALSE)

T <- -12:12
old <- paste0("ev_t", ifelse(T >= 0, paste0("+", T), as.character(T)))
new <- ifelse(T < 0, paste0("m", abs(T)), paste0("p", T))
lead_terms <- new[T < 0]

COVS <- "age_m + factor(b4) + bord + factor(v106) + factor(v190) + factor(v025) + factor(v501) + mat_age_birth"

dt <- fread(CSV, encoding = "UTF-8")
setnames(dt, old, new)
dt[, cluster := paste(dhs_dta, v021, sep = "_")]
dt[, unit := factor(analysis_unit_id)]
dt[, unit_id := as.integer(unit)]
dt[, bym := factor(birth_ym)]
dt[, bin := cut(ev_pm24, c(-Inf, 0, 9, 49, 199, Inf),
                labels = c("0", "1-9", "10-49", "50-199", "200+"))]
dt[, bin_ord := as.integer(bin) - 1L]
dt <- dt[!is.na(zero_dose)]
dt[, ev_pm24_sd := ev_pm24 / sd(ev_pm24)]
dt[, de_pm24_sd := de_pm24 / sd(de_pm24)]
sd_ev <- sd(dt$ev_pm24); mean_y <- mean(dt$zero_dose)
say("估计样本:", nrow(dt), " 单元:", uniqueN(dt$unit), " 出生月:", uniqueN(dt$bym),
    " 单元×月格:", uniqueN(paste(dt$unit, dt$bym)), " PSU 簇:", uniqueN(dt$cluster))
say("mean(zero_dose)=", round(mean_y, 4), " sd(ev_pm24)=", round(sd_ev, 2),
    " sd(de_pm24)=", round(sd(dt$de_pm24), 2))

fit <- function(y, xs, data = dt, cl = "cluster", w = NULL) {
  f <- as.formula(paste0(y, " ~ ", paste(xs, collapse = " + "), " | unit + bym | 0 | ", cl))
  if (is.null(w)) felm(f, data = data) else felm(f, data = data, weights = data[[w]])
}
tid <- function(m, terms) {
  b <- coef(m); V <- m$clustervcv
  se <- sqrt(diag(V))[terms]; b <- b[terms]
  t <- b / se
  data.table(term = terms, coef = as.numeric(b), se = as.numeric(se), t = as.numeric(t),
             p = 2 * pnorm(-abs(as.numeric(t))),
             ci_lo = as.numeric(b - 1.96 * se), ci_hi = as.numeric(b + 1.96 * se))
}

wald_test <- function(m, terms) {
  b <- coef(m)[terms]; V <- m$clustervcv[terms, terms, drop = FALSE]
  ok <- !is.na(b) & !is.na(diag(V))
  if (sum(ok) == 0) return(list(chi2 = NA, df = 0L, p = NA, rank = 0L, kappa = NA,
                                dropped = paste(terms, collapse = ",")))
  b <- b[ok]; V <- V[ok, ok, drop = FALSE]
  ev <- eigen(V, symmetric = TRUE); ev$values[ev$values < 0] <- 0
  pos <- ev$values[ev$values > 0]
  kappa <- if (length(pos)) max(ev$values) / min(pos) else Inf
  keep <- (ev$values / max(ev$values)) > 1e-8
  U <- ev$vectors[, keep, drop = FALSE]; lam <- ev$values[keep]
  chi2 <- sum(as.numeric(t(U) %*% b)^2 / lam)
  list(chi2 = chi2, df = sum(keep), p = pchisq(chi2, sum(keep), lower.tail = FALSE),
       rank = sum(keep), kappa = kappa, dropped = paste(terms[!ok], collapse = ","))
}


say("== 1. 事件研究 ==")
xs <- new
m_es <- fit("zero_dose", c(xs, COVS)); say("拟合完成")
es <- tid(m_es, xs)
es[, rel_month := T][, role := ifelse(T < 0, "lead(出生前)", "lag(出生后)")]
es[, coef_pp_per_100ev := coef * 100 * 100]
celln <- rbindlist(lapply(seq_along(T), function(i) {
  v <- dt[[new[i]]]
  data.table(term = new[i], n_children_exposed = sum(v > 0),
             n_cells_nz = uniqueN(paste(dt$unit, dt$bym)[v > 0]),
             n_units_nz = uniqueN(dt$unit[v > 0]), sum_events = sum(v))
}))
es <- merge(es, celln, by = "term", sort = FALSE)
setorder(es, rel_month)
es[, n_obs := m_es$N][, cluster_level := "PSU"]
fwrite(es, file.path(RES, "ident_event_study.csv")); say("事件研究落盘")

w_psu <- wald_test(m_es, lead_terms)
say("lead Wald (PSU): chi2=", round(w_psu$chi2, 3), " df=", w_psu$df, " p=", signif(w_psu$p, 4))
m_es_u <- fit("zero_dose", c(xs, COVS), cl = "unit_id")
w_unit <- wald_test(m_es_u, lead_terms)
say("lead Wald (unit): chi2=", round(w_unit$chi2, 3), " df=", w_unit$df, " p=", signif(w_unit$p, 4))

w_psu6 <- wald_test(m_es, new[T < 0 & T >= -6])
w_unit6 <- wald_test(m_es_u, new[T < 0 & T >= -6])
avg_lead <- function(m, terms) {
  b <- coef(m)[terms]; V <- m$clustervcv[terms, terms, drop = FALSE]
  w <- rep(1 / length(b), length(b))
  est <- sum(w * b); se <- sqrt(as.numeric(t(w) %*% V %*% w))
  list(est = est, se = se, p = 2 * pnorm(-abs(est / se)))
}
av <- avg_lead(m_es, lead_terms); av_u <- avg_lead(m_es_u, lead_terms)

m_plac <- fit("zero_dose", c("ev_plac12", COVS)); plac <- tid(m_plac, "ev_plac12"); say("安慰剂完成")
m_both <- fit("zero_dose", c("ev_pm24", "ev_plac12", COVS)); both <- tid(m_both, c("ev_pm24", "ev_plac12"))

est <- rbind(
  data.table(test = "lead 联合 Wald（t=-12…-1，PSU 聚类，主报）", stat = w_psu$chi2, df = w_psu$df,
             p = w_psu$p, note = sprintf("有效秩=%d；VCV 条件数=%.3g；aliased=%s",
                                         w_psu$rank, w_psu$kappa, w_psu$dropped)),
  data.table(test = "lead 联合 Wald（t=-12…-1，单元级聚类，保守参照）", stat = w_unit$chi2, df = w_unit$df,
             p = w_unit$p, note = sprintf("有效秩=%d；VCV 条件数=%.3g", w_unit$rank, w_unit$kappa)),
  data.table(test = "lead 联合 Wald（t=-6…-1，PSU）", stat = w_psu6$chi2, df = w_psu6$df,
             p = w_psu6$p, note = sprintf("近端 6 期；有效秩=%d", w_psu6$rank)),
  data.table(test = "lead 联合 Wald（t=-6…-1，单元级）", stat = w_unit6$chi2, df = w_unit6$df,
             p = w_unit6$p, note = sprintf("有效秩=%d", w_unit6$rank)),
  data.table(test = "平均 lead（12 期等权均值，PSU）", stat = av$est, df = NA, p = av$p,
             note = sprintf("se=%.6f", av$se)),
  data.table(test = "平均 lead（12 期等权均值，单元级）", stat = av_u$est, df = NA, p = av_u$p,
             note = sprintf("se=%.6f", av_u$se)),
  data.table(test = "安慰剂暴露 ev_plac12（出生前 24-13 月，单独入模）", stat = plac$coef[1],
             df = NA, p = plac$p[1], note = sprintf("se=%.6f", plac$se[1])),
  data.table(test = "安慰剂 + 时窗同模：ev_plac12", stat = both$coef[2], df = NA,
             p = both$p[2], note = sprintf("se=%.6f", both$se[2])),
  data.table(test = "安慰剂 + 时窗同模：ev_pm24", stat = both$coef[1], df = NA,
             p = both$p[1], note = sprintf("se=%.6f", both$se[1]))
)
fwrite(est, file.path(RES, "ident_event_study_test.csv")); say("前趋势检验落盘")


say("== 2. 双向 FE DID ==")
specs <- list(
  list(id = "D0_main_ev_pm24", x = "ev_pm24", cl = "cluster", w = NULL, lab = "主口径：24 月事件数（每起事件）"),
  list(id = "D0_main_ev_pm24_unitcl", x = "ev_pm24", cl = "unit_id", w = NULL, lab = "主口径，单元级聚类"),
  list(id = "D0_main_ev_pm24_wt", x = "ev_pm24", cl = "cluster", w = "w", lab = "主口径，DHS 权重"),
  list(id = "D1_ev_sd", x = "ev_pm24_sd", cl = "cluster", w = NULL, lab = "主口径标准化（每 +1SD）"),
  list(id = "D2_binary", x = "any_pm24", cl = "cluster", w = NULL, lab = "二元：24 月内有无冲突"),
  list(id = "D3_pre12", x = "ev_pre12", cl = "cluster", w = NULL, lab = "仅孕期 12 月（出生前）"),
  list(id = "D4_post12", x = "ev_post12", cl = "cluster", w = NULL, lab = "仅出生后 12 月")
)
did <- rbindlist(lapply(specs, function(s) {
  m <- fit("zero_dose", c(s$x, COVS), cl = s$cl, w = s$w)
  r <- tid(m, s$x)
  sdx <- sd(dt[[s$x]])
  r[, spec := s$id][, label := s$lab][, outcome := "zero_dose"][, exposure := s$x][, cluster := s$cl]
  r[, weighted := !is.null(s$w)][, n_obs := m$N][, sd_x := sdx]
  r[, effect_per_sd_pp := coef * sdx * 100][, mean_y := mean_y][, n_units := uniqueN(dt$unit)]
  r[, n_clusters := if (s$cl == "cluster") uniqueN(dt$cluster) else uniqueN(dt$unit)]
  say("DID ", s$id, ": coef=", signif(r$coef, 4), " se=", signif(r$se, 4), " p=", signif(r$p, 4))
  r
}))
fwrite(did, file.path(RES, "ident_did.csv")); say("DID 落盘")


say("== 3. 剂量反应 ==")
m_binf <- fit("zero_dose", c("factor(bin)", COVS)); say("4 档模型完成")
bterms <- c("factor(bin)1-9", "factor(bin)10-49", "factor(bin)50-199", "factor(bin)200+")
lab_bins <- c("1-9", "10-49", "50-199", "200+")
dr <- tid(m_binf, bterms)
dr[, bin := lab_bins][, model := "categorical"]
dr[, n_bin := sapply(lab_bins, function(b) sum(dt$bin == b))]
dr[, mean_ev := sapply(lab_bins, function(b) mean(dt[bin == b]$ev_pm24))]
dr[, p_zero := sapply(lab_bins, function(b) mean(dt[bin == b]$zero_dose))]
m_lin <- fit("zero_dose", c("bin_ord", COVS))
dl <- tid(m_lin, "bin_ord")
dl[, bin := "linear_trend"][, model := "linear"][, n_bin := NA_integer_][, mean_ev := NA_real_][, p_zero := NA_real_]
m_sd <- fit("zero_dose", c("ev_pm24_sd", COVS)); ds <- tid(m_sd, "ev_pm24_sd")
ds[, bin := "continuous_1sd"][, model := "continuous"][, n_bin := NA_integer_][, mean_ev := NA_real_][, p_zero := NA_real_]
dr <- rbind(dr, dl, ds, fill = TRUE)
fwrite(dr, file.path(RES, "ident_dose_response.csv")); say("剂量反应落盘")
say("DONE"); sink(); close(con)
