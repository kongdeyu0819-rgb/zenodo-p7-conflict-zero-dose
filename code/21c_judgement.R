






suppressPackageStartupMessages({library(data.table)})
options(warn = -1)
RES <- Sys.getenv("RESULTS_DIR", "results")
es_t <- fread(file.path(RES, "ident_event_study_test.csv"), encoding = "UTF-8")
did  <- fread(file.path(RES, "ident_did.csv"), encoding = "UTF-8")
dr   <- fread(file.path(RES, "ident_dose_response.csv"), encoding = "UTF-8")

w_psu  <- es_t[1]
w_unit <- es_t[2]
main <- did[spec == "D0_main_ev_pm24"]; main_u <- did[spec == "D0_main_ev_pm24_unitcl"]
bins <- dr[model == "categorical"][order(match(bin, c("1-9", "10-49", "50-199", "200+")))]
mono <- all(bins$coef >= 0) && all(diff(bins$coef) >= 0)
lin <- dr[model == "linear"]

crit <- data.table(
  criterion = c("① 前趋势 lead 联合 p>0.05（PSU 为主报）",
                "② 主效应方向一致（冲突↑→zero-dose↑）",
                "③ 剂量反应单调（0 为参照，4 档非递减且均 ≥0）",
                "附1 单元级聚类 lead 联合（口径分歧，单列不入判据）",
                "附2 主效应 5% 显著（判据未要求，供如实表述）"),
  value = c(sprintf("chi2=%.3f, df=%d, p=%.4f", w_psu$stat, w_psu$df, w_psu$p),
            sprintf("每起事件 coef=%.4e (se=%.4e, p=%.4f)；每+1SD=%.3fpp (se=%.3fpp)",
                    main$coef, main$se, main$p, main$effect_per_sd_pp, main$se * main$sd_x * 100),
            sprintf("4 档 %s；线性趋势 coef=%.4f (p=%.4f)；单调=%s",
                    paste(sprintf("%.4f", bins$coef), collapse = "/"), lin$coef, lin$p, mono),
            sprintf("chi2=%.3f, df=%d, p=%.3g", w_unit$stat, w_unit$df, w_unit$p),
            sprintf("p=%.4f；二元暴露 p=%.4f；出生后 12 月 p=%.4f",
                    main$p, did[spec == "D2_binary"]$p, did[spec == "D4_post12"]$p)),
  pass = c(w_psu$p > 0.05, main$coef > 0, mono, w_unit$p > 0.05, main$p < 0.05)
)
crit[, all_pass_3 := all(pass[1:3])]
fwrite(crit, file.path(RES, "ident_judgement.csv"))
print(crit)
