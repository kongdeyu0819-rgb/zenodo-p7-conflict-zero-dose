





suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p23d.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

CSV <- Sys.getenv("CHILD_ANALYSIS_CSV", "work/child_analysis.csv")
B <- 299L; set.seed(20261209)
T <- -12:12
old <- paste0("ev_t", ifelse(T >= 0, paste0("+", T), as.character(T)))
new <- ifelse(T < 0, paste0("m", abs(T)), paste0("p", T))
lead_terms <- new[T < 0]

dt <- fread(CSV, encoding = "UTF-8"); setnames(dt, old, new)
dt <- dt[!is.na(zero_dose)]
dt[, lead_avg := rowMeans(.SD), .SDcols = lead_terms]
dt[, unit := factor(analysis_unit_id)][, bym := factor(birth_ym)]

cell <- dt[, .(n = .N, nz = sum(zero_dose == 1),
               ev_pm24 = ev_pm24[1], lead_avg = lead_avg[1]),
           by = .(au = analysis_unit_id, bym0 = birth_ym)]
cell[, p := nz / n][, unit := factor(au)][, bym := factor(bym0)][, unit_id := as.integer(unit)]
say("细胞数:", nrow(cell), " 单元:", uniqueN(cell$unit), " 出生月:", uniqueN(cell$bym))

FE <- "| unit + bym | 0 | unit_id"

wcb <- function(rhs_r, rhs_f, lhs, term, data, label) {
  fr <- as.formula(paste(lhs, "~", rhs_r, FE))
  fu <- as.formula(paste(lhs, "~", rhs_f, FE))
  mr <- felm(fr, data = data, weights = data$n)
  fit_r <- fitted(mr); res_r <- residuals(mr)
  mu <- felm(fu, data = data, weights = data$n)
  b_obs <- coef(mu)[term]; se_obs <- sqrt(diag(mu$clustervcv))[term]; t_obs <- b_obs / se_obs
  clvec <- data$unit_id; nclus <- max(clvec); ts <- rep(NA_real_, B)
  fb <- as.formula(paste("ystar ~", rhs_f, FE))
  for (b in seq_len(B)) {
    w <- sample(c(-1, 1), nclus, replace = TRUE)[clvec]
    d2 <- data.table::copy(data)
    d2[, ystar := fit_r + res_r * w]
    m2 <- tryCatch(felm(fb, data = d2, weights = d2$n), error = function(e) NULL)
    if (!is.null(m2)) {
      cc <- coef(m2); bb <- cc[term]; vv <- sqrt(diag(m2$clustervcv))[term]
      if (is.finite(bb) && is.finite(vv) && vv > 0) ts[b] <- bb / vv
    }
  }
  p_wcb <- mean(abs(ts) >= abs(t_obs), na.rm = TRUE)
  say(sprintf("%s: b=%.6g se=%.6g t=%.3f | WCB p=%.4f (B=%d 有效 %d) q025=%.2f q975=%.2f",
              label, b_obs, se_obs, t_obs, p_wcb, B, sum(!is.na(ts)),
              quantile(ts, .025, na.rm = TRUE), quantile(ts, .975, na.rm = TRUE)))
  data.table(test = label, coef = b_obs, se_analytic = se_obs, t = t_obs,
             p_analytic = 2 * pnorm(-abs(t_obs)), p_wcb = p_wcb, B = B,
             B_valid = sum(!is.na(ts)), q025 = quantile(ts, .025, na.rm = TRUE),
             q975 = quantile(ts, .975, na.rm = TRUE),
             note = "细胞级加权等价模型；单元层 Rademacher 权重；受限/非受限模型均含 unit_id 聚类；重估公式由字符串重建（不用 update）")
}

out <- rbind(
  wcb("ev_pm24", "lead_avg + ev_pm24", "p", "lead_avg", cell, "前趋势：平均 lead（12 期等权均值）"),
  wcb("1",       "ev_pm24",            "p", "ev_pm24",  cell, "主效应：ev_pm24")
)
fwrite(out, file.path(RES, "ident_wild_bootstrap_scalar.csv"))
print(out[, .(test, coef, se_analytic, p_analytic, p_wcb, B_valid, q025, q975)])
say("DONE"); sink(); close(con)
