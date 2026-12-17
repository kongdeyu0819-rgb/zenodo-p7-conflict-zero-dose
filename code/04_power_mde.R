
suppressPackageStartupMessages(library(haven))
DTADIR <- "work/kr/dta"
OUT    <- "work/kr/power_mde.csv"
df <- haven::read_dta(file.path(DTADIR,"SNKR8SFL.DTA"))
v <- as.numeric(as.character(df$h3))
n_all <- nrow(df)
n_valid <- sum(v %in% c(0,1,2,3))
n_zd <- sum(v==0, na.rm=TRUE)
p0 <- n_zd/n_valid
sd_zd <- sqrt(p0*(1-p0))
alpha<-0.05; power<-0.80
z_a<-qnorm(1-alpha/2); z_b<-qnorm(power)
mde_abs<-function(n,p0){ d<-0.001; for(i in 1:5000){p1<-p0-d; if(p1<=0){d<-d*0.9;next}; req<-(z_a+z_b)^2*(p0*(1-p0)+p1*(1-p1))/d^2; if(req<=n)break; d<-d*1.005}; d*100}
odds0<-p0/(1-p0); p1_sato<-0.55*odds0/(1+0.55*odds0); d_sato<-(p0-p1_sato)*100
res<-data.frame(
  metric=c("kr_file","n_children_total","n_dtp1_valid","n_zero_dose","zero_dose_prevalence","sd_zero_dose",
           "coding_rule","anchor_sato_OR_abs_pp","anchor_wang_lo_pp","anchor_wang_hi_pp",
           "alpha","power","MDE_pp_N5884","MDE_pp_N20000","MDE_pp_N50000"),
  value=c("SNKR8SFL.DTA",n_all,n_valid,n_zd,round(p0,5),round(sd_zd,5),
          "h3: 0=no(zero-dose),1/2/3=vaccinated,8=DK excluded",round(d_sato,3),0.73,1.80,
          alpha,power,round(mde_abs(n_valid,p0),3),round(mde_abs(20000,p0),3),round(mde_abs(50000,p0),3)))
write.csv(res,OUT,row.names=FALSE,fileEncoding="UTF-8")
print(res)
cat("CSV ->",OUT,"\n")
