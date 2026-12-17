

suppressPackageStartupMessages({library(data.table); library(lfe)})
options(warn = -1)
LOG <- "data/dhs/p24.log"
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
dt <- dt[!is.na(zero_dose)]
xs <- new

f <- as.formula(paste0("zero_dose ~ ", paste(xs, collapse = " + "), " + ", COVS,
                       " | unit + bym | 0 | cluster"))
m_psu <- felm(f, data = dt); say("PSU 版完成")
f2 <- as.formula(paste0("zero_dose ~ ", paste(xs, collapse = " + "), " + ", COVS,
                        " | unit + bym | 0 | unit_id"))
m_uni <- felm(f2, data = dt); say("单元级版完成")

cmp <- data.table(term = xs, rel_month = T,
                  coef = as.numeric(coef(m_psu)[xs]),
                  se_psu = sqrt(diag(m_psu$clustervcv))[xs],
                  se_unit = sqrt(diag(m_uni$clustervcv))[xs])
cmp[, ratio_psu_over_unit := se_psu / se_unit]
cmp[, p_psu := 2 * pnorm(-abs(coef / se_psu))]
cmp[, p_unit := 2 * pnorm(-abs(coef / se_unit))]
fwrite(cmp, file.path(RES, "ident_event_study_cluster_compare.csv"))
say("逐系数对照落盘；se 比值中位数=", round(median(cmp$ratio_psu_over_unit), 3))


dt[, b1 := rowSums(.SD), .SDcols = c("m12", "m11", "m10", "m9")]
dt[, b2 := rowSums(.SD), .SDcols = c("m8", "m7", "m6", "m5")]
dt[, b3 := rowSums(.SD), .SDcols = c("m4", "m3", "m2", "m1")]
dt[, b4 := rowSums(.SD), .SDcols = c("p0", "p1", "p2", "p3")]
dt[, b5 := rowSums(.SD), .SDcols = c("p4", "p5", "p6", "p7")]
dt[, b6 := rowSums(.SD), .SDcols = c("p8", "p9", "p10", "p11")]
dt[, b7 := p12]
bx <- paste0("b", 1:7)
f3 <- as.formula(paste0("zero_dose ~ ", paste(bx, collapse = " + "), " + ", COVS,
                        " | unit + bym | 0 | cluster"))
m_bin <- felm(f3, data = dt); say("粗分箱版完成")
bs <- data.table(term = bx,
                 window = c("[-12,-9]", "[-8,-5]", "[-4,-1]", "[0,3]", "[4,7]", "[8,11]", "[12,12]"),
                 coef = as.numeric(coef(m_bin)[bx]),
                 se = sqrt(diag(m_bin$clustervcv))[bx])
bs[, p := 2 * pnorm(-abs(coef / se))]
bs[, effect_pp_per_10ev := coef * 10 * 100]
fwrite(bs, file.path(RES, "ident_event_study_binned.csv"))


b3t <- bx[1:3]
bb <- coef(m_bin)[b3t]; V <- m_bin$clustervcv[b3t, b3t]
chi2 <- as.numeric(t(bb) %*% solve(V) %*% bb); pj <- pchisq(chi2, 3, lower.tail = FALSE)
say("粗分箱前趋势（-12…-1 三箱）: chi2=", round(chi2, 3), " df=3 p=", signif(pj, 4))
print(bs)
say("DONE"); sink(); close(con)
