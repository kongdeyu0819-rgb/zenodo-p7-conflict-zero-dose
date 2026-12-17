




suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p23c.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

RES <- Sys.getenv("RESULTS_DIR", "results")
T <- -12:12
old <- paste0("ev_t", ifelse(T >= 0, paste0("+", T), as.character(T)))
new <- ifelse(T < 0, paste0("m", abs(T)), paste0("p", T))
leads <- new[T < 0]; lags <- new[T >= 0]

dt <- fread("data/dhs/child_analysis.csv", encoding = "UTF-8"); setnames(dt, old, new)
dt <- dt[!is.na(zero_dose)]
cell <- dt[, c(list(n = .N, nz = sum(zero_dose == 1)), lapply(.SD, function(z) z[1])),
           .SDcols = c(new, "ev_pm24"), by = .(au = analysis_unit_id, bm = birth_ym)]
cell[, p := nz / n]
cell[, `:=`(unit = factor(au), bym = factor(bm), unit_id = as.integer(factor(au)))]
say("细胞:", nrow(cell), " 单元:", uniqueN(cell$unit), " 儿童:", sum(cell$n))

F_U <- as.formula(paste0("p ~ ", paste(new, collapse = " + "), " | unit + bym | 0 | unit_id"))
F_R <- as.formula(paste0("p ~ ", paste(lags, collapse = " + "), " | unit + bym | 0 | unit_id"))

chi2_leads <- function(m) {
  b <- coef(m)[leads]; V <- m$clustervcv[leads, leads, drop = FALSE]
  ok <- is.finite(b) & is.finite(diag(V))
  b <- b[ok]; V <- V[ok, ok, drop = FALSE]
  as.numeric(t(b) %*% solve(V) %*% b)
}

m_u <- felm(F_U, data = cell, weights = cell$n)
m_r <- felm(F_R, data = cell, weights = cell$n)
chi2_obs <- chi2_leads(m_u)
say("观测 chi2(12df)=", round(chi2_obs, 3), " 解析 p=", signif(pchisq(chi2_obs, 12, lower.tail = FALSE), 4))

fit_r <- fitted(m_r); res_r <- residuals(m_r)
clv <- cell$unit_id; G <- max(clv); ch <- rep(NA_real_, B)
for (k in seq_len(B)) {
  w <- sample(c(-1, 1), G, replace = TRUE)[clv]
  d2 <- copy(cell); d2[, p_star := fit_r + res_r * w]
  f2 <- as.formula(paste0("p_star ~ ", paste(new, collapse = " + "), " | unit + bym | 0 | unit_id"))
  m2 <- tryCatch(felm(f2, data = d2, weights = d2$n), error = function(e) NULL)
  if (!is.null(m2)) ch[k] <- tryCatch(chi2_leads(m2), error = function(e) NA_real_)
  if (k %% 50 == 0) say("  rep ", k, " 完成")
}
p_wcb <- mean(ch >= chi2_obs, na.rm = TRUE)
say(sprintf("WCB（单元层 Rademacher，restricted null）: chi2_obs=%.3f, p_wcb=%.4f, B=%d 有效 %d, 分位 50/90/95/99 = %.2f/%.2f/%.2f/%.2f",
            chi2_obs, p_wcb, B, sum(!is.na(ch)),
            quantile(ch, .5, na.rm = TRUE), quantile(ch, .9, na.rm = TRUE),
            quantile(ch, .95, na.rm = TRUE), quantile(ch, .99, na.rm = TRUE)))

out <- data.table(test = "单元级聚类 lead 联合 Wald（12 df，前趋势）",
                  chi2_obs = chi2_obs, df = 12L,
                  p_analytic = pchisq(chi2_obs, 12, lower.tail = FALSE),
                  p_wcb = p_wcb, B = B, B_valid = sum(!is.na(ch)),
                  boot_q50 = quantile(ch, .5, na.rm = TRUE), boot_q95 = quantile(ch, .95, na.rm = TRUE),
                  note = "细胞级等价模型；单元层 Rademacher 权重；restricted null 去掉 12 个 lead")
fwrite(out, file.path(RES, "ident_wild_bootstrap.csv"))
print(out)
say("DONE"); sink(); close(con)
