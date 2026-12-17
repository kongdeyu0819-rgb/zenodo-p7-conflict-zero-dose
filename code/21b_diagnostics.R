





suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p21b.log"
con <- file(LOG, open = "wt", encoding = "UTF-8"); sink(con, split = TRUE)
say <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n"); flush.console() }

CSV <- Sys.getenv("CHILD_ANALYSIS_CSV", "work/child_analysis.csv")
T <- -12:12
old <- paste0("ev_t", ifelse(T >= 0, paste0("+", T), as.character(T)))
new <- ifelse(T < 0, paste0("m", abs(T)), paste0("p", T))
COVS <- "age_m + factor(b4) + bord + factor(v106) + factor(v190) + factor(v025) + factor(v501) + mat_age_birth"

dt <- fread(CSV, encoding = "UTF-8"); setnames(dt, old, new)
dt[, cluster := paste(dhs_dta, v021, sep = "_")]
dt[, unit := factor(analysis_unit_id)][, unit_id := as.integer(unit)]
dt[, bym := factor(birth_ym)]
dt[, bin := cut(ev_pm24, c(-Inf, 0, 9, 49, 199, Inf), labels = c("0", "1-9", "10-49", "50-199", "200+"))]
dt[, bin_ord := as.integer(bin) - 1L]
dt <- dt[!is.na(zero_dose)]

fit <- function(y, xs, cl = "cluster") {
  f <- as.formula(paste0(y, " ~ ", paste(xs, collapse = " + "), " | unit + bym | 0 | ", cl))
  felm(f, data = dt)
}
r2f <- function(m) { v <- tryCatch(summary(m)$r2[1], error = function(e) NA_real_); as.numeric(v) }


rowmean_by <- function(X, g) {
  idx <- as.integer(g); G <- max(idx); n <- nrow(X)
  cs <- rowsum(X, idx); grp <- as.integer(rownames(cs))
  cnt <- tabulate(idx, nbins = G)[grp]
  Mg <- cs / cnt
  out <- matrix(0, G, ncol(X)); out[grp, ] <- Mg
  out[idx, , drop = FALSE]
}
demean2 <- function(X, g1, g2, iter = 100, tol = 1e-10) {
  X <- as.matrix(X)
  for (k in seq_len(iter)) {
    before <- X
    X <- X - rowmean_by(X, g1); X <- X - rowmean_by(X, g2)
    if (max(abs(X - before)) < tol) break
  }
  attr(X, "iter") <- k; X
}
xs <- c(new[T < 0], new[T >= 0])
Xm <- demean2(dt[, ..xs], dt$unit, dt$bym)
kappa_es <- kappa(Xm, exact = TRUE)
cm <- cor(Xm); maxcor <- max(abs(cm[upper.tri(cm)]))
say("条件数=", round(kappa_es, 1), " 最大两两相关=", round(maxcor, 3), " 迭代=", attr(Xm, "iter"))

say("拟合 did / did_unit / dose ...")
m_did <- fit("zero_dose", c("ev_pm24", COVS))
m_did_u <- fit("zero_dose", c("ev_pm24", COVS), cl = "unit_id")
m_binf <- fit("zero_dose", c("factor(bin)", COVS))
m_lin <- fit("zero_dose", c("bin_ord", COVS))

dg <- data.table(
  spec = c("event_study", "did_main", "did_main_unitcl", "dose_categorical", "dose_linear"),
  n_obs = c(NA_integer_, m_did$N, m_did_u$N, m_binf$N, m_lin$N),
  n_units = uniqueN(dt$unit), n_bym = uniqueN(dt$bym),
  n_cells = uniqueN(paste(dt$unit, dt$bym)),
  n_psu_clusters = uniqueN(dt$cluster),
  n_coef_aliased = c(NA_integer_, sum(is.na(coef(m_did))), sum(is.na(coef(m_did_u))),
                     sum(is.na(coef(m_binf))), sum(is.na(coef(m_lin)))),
  n_covars_expected = c(25L + 8L, 1L + 8L, 1L + 8L, 4L + 8L, 1L + 8L),
  fe_rank_expected = uniqueN(dt$unit) + uniqueN(dt$bym) - 1L,
  cond_number_demeaned = c(kappa_es, NA, NA, NA, NA),
  max_abs_pairwise_corr = c(maxcor, NA, NA, NA, NA),
  r2_within = c(NA, r2f(m_did), r2f(m_did_u), r2f(m_binf), r2f(m_lin))
)
fwrite(dg, file.path(RES, "ident_diagnostics.csv")); say("diagnostics 落盘")
print(dg)
say("DONE"); sink(); close(con)
