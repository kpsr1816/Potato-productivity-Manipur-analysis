pkgs <- c("dplyr","tidyr","readr","ggplot2","trend","Kendall",
          "modifiedmk","purrr","tibble","stringr")
new <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(new)) install.packages(new, dependencies=TRUE)
invisible(lapply(pkgs, library, character.only=TRUE))

input_file <- "Potato_Data.csv"
outdir <- "Potato_Analysis_Outputs"
dir.create(outdir, showWarnings=FALSE)
districts <- c("Senapati","Ukhrul","Thoubal","Imphal West","Bishnupur",
               "Churachandpur","Chandel","Imphal East","Tamenglong")

#Import and validate
raw <- read_csv(input_file, show_col_types=FALSE)
needed <- c("Year","District","Area","Production","Yield")
if(length(setdiff(needed,names(raw)))) stop("CSV must contain: ",paste(needed,collapse=", "))
d <- raw %>% transmute(
  Year=as.integer(Year), District=str_squish(as.character(District)),
  Area=as.numeric(Area), Production=as.numeric(Production),
  Yield_reported=as.numeric(Yield)
)
d$District[d$District=="Imphal_east"] <- "Imphal East"
d$District[d$District=="Imphal_west"] <- "Imphal West"
if(anyNA(d)) stop("Missing/non-numeric data: resolve in Potato_Data.csv.")
if(any(d$Area<=0) || any(d$Production<0) || any(d$Yield_reported<0))
  stop("Area must be >0; production and yield must be non-negative.")
if(any(!d$Year %in% 2000:2020)) stop("Years must be 2000-2020.")
if(any(!d$District %in% districts)) stop("Unexpected district name.")
if(anyDuplicated(d[c("Year","District")])) stop("Duplicate year-district records.")
grid <- tidyr::expand_grid(Year=2000:2020,District=districts)
if(nrow(anti_join(grid,d,by=c("Year","District")))>0 || nrow(d)!=189)
  stop("Expected a complete 9 x 21 panel (189 rows).")

# Yield calculation and consistency audit
d <- d %>% mutate(Yield_calculated=Production/Area,
                  Yield_difference=Yield_reported-Yield_calculated,
                  Yield=Yield_reported)
write_csv(d,file.path(outdir,"00_Yield_validation_by_record.csv"))
write_csv(d %>% summarise(
  n=n(), mean_abs_difference=mean(abs(Yield_difference)),
  max_abs_difference=max(abs(Yield_difference)),
  correlation=cor(Yield_reported,Yield_calculated)),
  file.path(outdir,"00_Yield_validation_summary.csv"))

# Annual state productivity: total production / total area
state <- d %>% group_by(Year) %>% summarise(
  Total_Area=sum(Area), Total_Production=sum(Production),
  State_Yield=Total_Production/Total_Area,.groups="drop")

# Helpers
cagr <- function(a,b,n) ifelse(a>0 && b>=0 && n>0,((b/a)^(1/n)-1)*100,NA_real_)
sen <- function(x,y) {
  ij <- combn(seq_along(x),2)
  median((y[ij[2,]]-y[ij[1,]])/(x[ij[2,]]-x[ij[1,]]),na.rm=TRUE)
}
sen_int <- function(x,y,s) median(y-s*x,na.rm=TRUE)
mkp <- function(y) as.numeric(Kendall::MannKendall(y)$sl)
mmk <- function(y) {
  z <- modifiedmk::mmkh(y,ci=0.95)
  c(p=as.numeric(z[["new P-value"]]),
    z=as.numeric(z[["Corrected Zc"]]),
    tau=as.numeric(z[["Tau"]]))
}
trend_stats <- function(x,y) {
  s <- sen(x,y); a <- sen_int(x,y,s)
  resid <- y-(a+s*x)
  acf1 <- as.numeric(acf(resid,plot=FALSE,lag.max=1)$acf[2])
  lb <- Box.test(resid,lag=1,type="Ljung-Box")$p.value
  m <- mmk(y)
  tibble(Sen_slope=s,Conventional_MK_p=mkp(y),
         Modified_MK_p=m["p"],Modified_MK_Z=m["z"],Kendall_tau=m["tau"],
         Detrended_ACF1=acf1,Ljung_Box_p=lb,
         Residual_autocorrelation_detected=lb<0.05)
}

# District and state descriptive statistics
district_desc <- d %>% group_by(District) %>% arrange(Year,.by_group=TRUE) %>%
  summarise(Mean_yield=mean(Yield),SD=sd(Yield),Minimum=min(Yield),
    Maximum=max(Yield),Range=Maximum-Minimum,CV_percent=SD/Mean_yield*100,
    CAGR_percent=cagr(first(Yield),last(Yield),last(Year)-first(Year)),
    .groups="drop")
state_desc <- state %>% summarise(Mean_yield=mean(State_Yield),SD=sd(State_Yield),
  Minimum=min(State_Yield),Maximum=max(State_Yield),Range=Maximum-Minimum,
  CV_percent=SD/Mean_yield*100,
  CAGR_percent=cagr(first(State_Yield),last(State_Yield),20))
write_csv(district_desc,file.path(outdir,"01_District_descriptive.csv"))
write_csv(state_desc,file.path(outdir,"01_State_descriptive.csv"))

# Period-wise state productivity statistics
periods <- tibble(Period=c("2000-2005","2006-2010","2011-2015","2016-2020"),
                  Start=c(2000,2006,2011,2016),End=c(2005,2010,2015,2020))
period_stats <- pmap_dfr(periods,function(Period,Start,End) {
  x <- filter(state,Year>=Start,Year<=End) %>% arrange(Year)
  tibble(Period=Period,Mean_yield=mean(x$State_Yield),SD=sd(x$State_Yield),
    CV_percent=sd(x$State_Yield)/mean(x$State_Yield)*100,
    Minimum=min(x$State_Yield),Maximum=max(x$State_Yield),
    Range=max(x$State_Yield)-min(x$State_Yield),
    CAGR_percent=cagr(first(x$State_Yield),last(x$State_Yield),
                      last(x$Year)-first(x$Year)))
})
write_csv(period_stats,file.path(outdir,"02_Table1_period_statistics.csv"))

# State trend
state_trend <- trend_stats(state$Year,state$State_Yield)
write_csv(state_trend,file.path(outdir,"03_State_trend.csv"))

# District trends; Holm adjustment across nine modified-MK p-values
district_trends <- d %>% arrange(District,Year) %>% group_by(District) %>%
  group_modify(~trend_stats(.x$Year,.x$Yield)) %>% ungroup() %>%
  mutate(Holm_adjusted_p=p.adjust(Modified_MK_p,method="holm"),
         Significant_after_Holm=Holm_adjusted_p<0.05,
         Trend_direction=case_when(Sen_slope>0~"Increasing",
                                   Sen_slope<0~"Decreasing",TRUE~"No change"))
table2 <- district_desc %>% left_join(district_trends,by="District")
write_csv(table2,file.path(outdir,"04_Table2_district_trends.csv"))

# Annual unweighted inter-district CV (sample SD, as in R sd())
cv_u <- d %>% group_by(Year) %>% summarise(
  Mean_District_Yield=mean(Yield),SD_District_Yield=sd(Yield),
  CV_percent=SD_District_Yield/Mean_District_Yield*100,
  Minimum_District_Yield=min(Yield),Maximum_District_Yield=max(Yield),
  Range_t_ha=Maximum_District_Yield-Minimum_District_Yield,.groups="drop")
trend_u <- trend_stats(cv_u$Year,cv_u$CV_percent)

# Annual area-weighted CV: weighted population SD / weighted mean
cv_w <- d %>% group_by(Year) %>% summarise(
  Weighted_mean=sum(Area*Yield)/sum(Area),
  Weighted_SD=sqrt(sum(Area*(Yield-Weighted_mean)^2)/sum(Area)),
  Weighted_CV_percent=Weighted_SD/Weighted_mean*100,.groups="drop")
trend_w <- trend_stats(cv_w$Year,cv_w$Weighted_CV_percent)
cv_compare <- tibble(
  Indicator=c("Unweighted CV","Area-weighted CV"),
  Mean_CV=c(mean(cv_u$CV_percent),mean(cv_w$Weighted_CV_percent)),
  CV_2000=c(first(cv_u$CV_percent),first(cv_w$Weighted_CV_percent)),
  CV_2020=c(last(cv_u$CV_percent),last(cv_w$Weighted_CV_percent)),
  Conventional_MK_p=c(trend_u$Conventional_MK_p,trend_w$Conventional_MK_p),
  Modified_MK_p=c(trend_u$Modified_MK_p,trend_w$Modified_MK_p),
  Sen_slope=c(trend_u$Sen_slope,trend_w$Sen_slope))
write_csv(cv_u,file.path(outdir,"05_Annual_unweighted_CV.csv"))
write_csv(cv_w,file.path(outdir,"05_Annual_area_weighted_CV.csv"))
write_csv(cv_compare,file.path(outdir,"05_Supplementary_Table_A1.csv"))

# Productivity-stability classification
p0 <- median(district_desc$Mean_yield)
cv0 <- median(district_desc$CV_percent)
classify <- function(x,pt,ct) x %>% mutate(
  Productivity_group=if_else(Mean_yield>=pt,"HP","LP"),
  Stability_group=if_else(CV_percent<=ct,"HS","LS"),
  Classification=paste(Productivity_group,Stability_group,sep="-"))
baseline <- classify(district_desc,p0,cv0)
write_csv(baseline,file.path(outdir,"06_Baseline_classes.csv"))

# Threshold sensitivity
scenarios <- expand_grid(dp=c(-.10,-.05,0,.05,.10),
                         dc=c(-.10,-.05,0,.05,.10))
sens_long <- pmap_dfr(scenarios,function(dp,dc) {
  classify(district_desc,p0*(1+dp),cv0*(1+dc)) %>%
    transmute(District,dp,dc,Classification)
})
class_counts <- sens_long %>% count(dp,dc,Classification) %>%
  pivot_wider(names_from=Classification,values_from=n,values_fill=0)
for(nm in c("HP-HS","HP-LS","LP-HS","LP-LS"))
  if(!nm %in% names(class_counts)) class_counts[[nm]] <- 0L
class_counts <- class_counts %>% rename(HP_HS=`HP-HS`,HP_LS=`HP-LS`,
                                        LP_HS=`LP-HS`,LP_LS=`LP-LS`)
base_lookup <- baseline %>% select(District,Baseline_class=Classification)
robustness <- sens_long %>% left_join(base_lookup,by="District") %>%
  group_by(District,Baseline_class) %>% summarise(
    Agreement_percent=100*mean(Classification==Baseline_class),
    Changed_scenarios_percent=100-Agreement_percent,.groups="drop")
overall_agreement <- mean(sens_long$Classification ==
  base_lookup$Baseline_class[match(sens_long$District,base_lookup$District)])*100
write_csv(class_counts,file.path(outdir,"06_Supplementary_Table_A2.csv"))
write_csv(robustness,file.path(outdir,"06_Supplementary_Table_A3.csv"))
writeLines(paste("Overall agreement (%)",overall_agreement),
           file.path(outdir,"06_Overall_threshold_agreement.txt"))

# IQR outlier screening (flag only; do not automatically delete)
iqr_flags <- d %>% group_by(District) %>% mutate(
  Q1=quantile(Yield,.25),Q3=quantile(Yield,.75),IQR_value=IQR(Yield),
  Lower_fence=Q1-1.5*IQR_value,Upper_fence=Q3+1.5*IQR_value,
  Potential_outlier=Yield<Lower_fence | Yield>Upper_fence) %>% ungroup()
write_csv(filter(iqr_flags,Potential_outlier),
          file.path(outdir,"07_IQR_potential_outliers.csv"))

# Sensitivity excluding 2014
no2014 <- filter(d,Year!=2014) %>% group_by(District) %>% summarise(
  Mean_without_2014=mean(Yield),CV_without_2014=sd(Yield)/mean(Yield)*100,
  .groups="drop")
sens2014 <- no2014 %>% left_join(
  district_desc %>% select(District,Mean_yield,CV_percent),by="District")
rho_mean <- cor(sens2014$Mean_without_2014,sens2014$Mean_yield,
                method="spearman")
rho_cv <- cor(sens2014$CV_without_2014,sens2014$CV_percent,
              method="spearman")
write_csv(sens2014,file.path(outdir,"07_2014_exclusion_sensitivity.csv"))
writeLines(c(paste("Spearman rho mean yield:",rho_mean),
             paste("Spearman rho CV:",rho_cv)),
           file.path(outdir,"07_2014_exclusion_correlations.txt"))

